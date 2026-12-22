/**
 * part of LukasNalbach/Move-r
 *
 * MIT License
 *
 * Copyright (c) Lukas Nalbach
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in all
 * copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 * SOFTWARE.
 */

/**
 * @file kmer_context_table.hpp
 * @brief a table of the counting contexts of all DNA strings up to length k, for the MEM queries
 */

#ifndef MOVE_R_MOVE_R_MEMS_KMER_CONTEXT_TABLE_HPP
#define MOVE_R_MOVE_R_MEMS_KMER_CONTEXT_TABLE_HPP

#include <array>
#include <bit>
#include <cstdint>
#include <istream>
#include <limits>
#include <data_structures/uint_bytes_array.hpp>
#include <misc/query_support.hpp>
#include <misc/fasta.hpp>
#include <misc/utils.hpp>
#include <misc/files.hpp>
#include <omp.h>
#include <ostream>
#include <vector>

// the number of bits of the code of a symbol in a key of kmer_context_table; the symbols are the DNA bases, in the
// order of their codes (see dna_bases)
inline constexpr uint64_t kmer_code_bits = std::bit_width(dna_bases.size() - 1);

// the largest k for which the number of entries of kmer_context_table fits into 64 bits
inline constexpr uint64_t max_kmer_length = 8 * sizeof(uint64_t) / kmer_code_bits - 2;

/**
 * @brief a table of the counting contexts of all strings of length 1 to k over A, C, G and T, used by the MEM queries
 *        (see report_long_mems); the entry of a string stores its suffix array intervals in T and T^R and the input
 *        intervals of both M_LF containing their limits. The entry is addressed by the length of the string and its
 *        key, the concatenation of the 2-bit codes of its symbols (A = 0, C = 1, G = 2, T = 3; the first symbol in the
 *        most significant bits), so a lookup reads one entry of 32 or 64 bytes.
 *
 * Unlike the context tables of move_rb (see context_tables), the table stores an entry for every string over ACGT
 * (also those that do not occur), is not compressed (no rank queries for a lookup), stores no suffix array samples
 * (counting contexts only), is limited to ACGT, and is not part of the index (it is stored in a separate file).
 * @tparam index_t a move_rb index type that extends to the left and maintains the interval in T^R
 */
template <typename index_t>
class kmer_context_table {
public:
    // ############################# TYPES AND CONSTANTS #############################

    // the key of a string that contains a symbol other than A, C, G and T
    static constexpr uint64_t no_key = std::numeric_limits<uint64_t>::max();

    // the code of a symbol other than A, C, G and T
    static constexpr uint8_t no_code = dna_bases.size();

protected:
    // the mask of the code of a symbol
    static constexpr uint64_t code_mask = (uint64_t { 1 } << kmer_code_bits) - 1;
    /* the number of bits of a position or a width in an entry_t; entry_t is used only if n - 1 < max_narrow_value and
       both M_LF have at most max_short_value input intervals, else wide_entry_t with 64-bit fields (see
       needs_wide_entries) */
    static constexpr uint64_t value_bits = 8 * sizeof(uint40_t);
    static constexpr uint64_t mask_value = (uint64_t { 1 } << value_bits) - 1;
    // the number of bits of the index of an input interval
    static constexpr uint64_t interval_bits = 8 * sizeof(uint32_t);
    static constexpr uint64_t mask_interval = (uint64_t { 1 } << interval_bits) - 1;
    // the numbers of the low bits of b_ and e_ stored above the first two values, and of the remaining high bits
    static constexpr uint64_t low_bits = 8 * sizeof(uint64_t) - value_bits;
    static constexpr uint64_t high_bits = interval_bits - low_bits;
    static constexpr uint64_t mask_low = (uint64_t { 1 } << low_bits) - 1;
    static constexpr uint64_t mask_high = (uint64_t { 1 } << high_bits) - 1;

    /* the context of a string, if n - 1 < max_narrow_value and both M_LF have at most max_short_value input intervals;
       [b, e] is its suffix array interval in T, b_ and e_ the input intervals of M_LF containing b and e, b_R the
       start of the interval of the reversed string in T^R, and b_R_ and e_R_ the input intervals of M_LF^R containing
       the limits of that interval */
    struct entry_t {
        uint64_t b;           // bits [0, value_bits): b; above: the low low_bits bits of b_
        uint64_t width;       // bits [0, value_bits): e - b + 1 (0 <=> the string does not occur); above: the low
                              // low_bits bits of e_
        uint64_t b_R;         // bits [0, value_bits): b_R; above: the high high_bits bits of b_, then those of e_
        uint64_t intervals_R; // bits [0, interval_bits): b_R_; above: e_R_
    };

    static_assert(sizeof(entry_t) == 4 * sizeof(uint64_t));

    // the context of a string, if the values do not fit into an entry_t (see entry_t)
    struct alignas(8 * sizeof(uint64_t)) wide_entry_t {
        uint64_t b;
        uint64_t width;
        uint64_t b_R;
        uint64_t b_;
        uint64_t e_;
        uint64_t b_R_;
        uint64_t e_R_;
    };

    static_assert(sizeof(wide_entry_t) == alignof(wide_entry_t));

    // ############################# DATA MEMBERS #############################

    const index_t* _index = nullptr;
    uint64_t _k = 0; // k, the maximum length of the strings
    std::array<uint8_t, 256> _codes; // [0..255] the code of byte c (A, C, G, T), or no_code
    /* the entries of the strings of length 1 to k: [0..offset(k + 1) - 1] the entry of the string of length l with
       key key is at offset(l) + key; one of the two vectors is empty (wide_entries iff needs_wide_entries) */
    no_init_vector<entry_t> _entries;
    no_init_vector<wide_entry_t> _wide_entries;

    // ############################# INTERNAL METHODS #############################

    /**
     * @brief sets _index and _codes for an index
     * @return false <=> the index does not have a byte alphabet with A, C, G and T
     */
    bool set_index(const index_t& idx)
    {
        _index = &idx;
        _codes.fill(no_code);
        const auto& fwd = idx.forward_index();
        if (!fwd.byte_alphabet) return false;

        for (uint8_t c = 0; c < dna_bases.size(); c++) {
            if (fwd.map_symbol(dna_bases[c]) == 0) return false;
            _codes[uint8_t(dna_bases[c])] = c;
        }

        return true;
    }

    // returns whether the entries of the table of an index are wide_entry_t
    static bool needs_wide_entries(const index_t& idx)
    {
        static_assert(max_narrow_value <= mask_value && max_short_value <= mask_interval);

        return idx.forward_index().input_size() >= max_narrow_value
            || std::max(idx.forward_index().M_LF().num_intervals(), idx.backward_index().M_LF().num_intervals())
                > max_short_value;
    }

    // resizes _entries or _wide_entries (not initialized) to the strings of length 1 to _k
    void resize_entries()
    {
        if (needs_wide_entries(*_index)) resize_no_init(_wide_entries, offset(_k + 1));
        else resize_no_init(_entries, offset(_k + 1));
    }

    // returns values that identify the index (its input size and the numbers of input intervals of both M_LF)
    static std::array<uint64_t, 3> fingerprint(const index_t& idx)
    {
        return { idx.forward_index().input_size(), idx.forward_index().M_LF().num_intervals(),
            idx.backward_index().M_LF().num_intervals() };
    }

    // returns the index of the entry of the first string of length l (the number of strings of lengths 1 to l - 1)
    static inline uint64_t offset(uint64_t l)
    { return ((uint64_t { 1 } << (kmer_code_bits * l)) - dna_bases.size()) / (dna_bases.size() - 1); }

    /**
     * @brief stores the entry of a string
     * @param ctx its context
     * @param occurs whether it occurs in the text
     * @param l its length
     * @param key its key
     */
    template <typename context_t>
    void store_entry(context_t& ctx, bool occurs, uint64_t l, uint64_t key)
    {
        if (!occurs) {
            if (!_wide_entries.empty()) _wide_entries[offset(l) + key] = {};
            else _entries[offset(l) + key] = { .b = 0, .width = 0, .b_R = 0, .intervals_R = 0 };
            return;
        }

        const auto [b, e] = ctx.template sa_interval<LEFT>();
        const auto [b_R, e_R] = ctx.template sa_interval<RIGHT>();
        const auto [b_, e_, b_R_, e_R_] = ctx.input_intervals();

        if (!_wide_entries.empty()) {
            _wide_entries[offset(l) + key] = {
                .b = b, .width = e - b + 1, .b_R = b_R, .b_ = b_, .e_ = e_, .b_R_ = b_R_, .e_R_ = e_R_ };
            return;
        }

        _entries[offset(l) + key] = { .b = b | (b_ & mask_low) << value_bits, .width = (e - b + 1) | (e_ & mask_low) << value_bits,
            .b_R = b_R | (b_ >> low_bits) << value_bits | (e_ >> low_bits) << (value_bits + high_bits),
            .intervals_R = b_R_ | (e_R_ << interval_bits) };
    }

    /**
     * @brief stores the entries of all strings of length depth to _k with a suffix of length depth
     * @param ctx the context of the suffix
     * @param occurs whether the suffix occurs in the text
     * @param key the key of the suffix
     * @param depth the length of the suffix
     */
    template <typename context_t>
    void store_extensions(context_t& ctx, bool occurs, uint64_t key, uint64_t depth)
    {
        store_entry(ctx, occurs, depth, key);
        if (depth == _k) return;

        for (uint64_t c = 0; c < dna_bases.size(); c++) {
            const uint64_t child = key | (c << (kmer_code_bits * depth));

            if (!occurs) {
                store_extensions(ctx, false, child, depth + 1);
                continue;
            }

            auto [next, found] = ctx.template extend<LEFT>(dna_bases[c]);
            store_extensions(next, found, child, depth + 1);
        }
    }

public:
    // ############################# CONSTRUCTORS #############################

    kmer_context_table() = default;

    /**
     * @brief builds the contexts of all strings of length 1 to k; the table stays empty if the index does not have a
     *        byte alphabet with A, C, G and T
     * @param index the index
     * @param k the maximum length of the strings (the table has (4^(k + 1) - 4) / 3 entries of entry_size(index)
     *        bytes)
     * @param num_threads the number of threads
     */
    kmer_context_table(const index_t& index, uint64_t k, uint64_t num_threads)
    {
        if (!set_index(index) || k == 0) return;
        _k = k;
        resize_entries();

        // the strings with a suffix of length parallel_length are stored in parallel, one task per suffix (at least as
        // many tasks as threads); the shorter strings are stored by the first task with their suffix
        uint64_t parallel_length = 1;
        while (parallel_length < k && (uint64_t { 1 } << (kmer_code_bits * parallel_length)) < num_threads) parallel_length++;

        #pragma omp parallel for schedule(dynamic, 1) num_threads(num_threads)
        for (uint64_t t = 0; t < (uint64_t { 1 } << (kmer_code_bits * parallel_length)); t++) {
            auto ctx = index.template empty_context<COUNT>();
            bool occurs = true;

            // the symbol of depth i of the suffix is prepended i-th
            for (uint64_t i = 0; i < parallel_length; i++) {

                if (occurs) {
                    auto [next, found] = ctx.template extend<LEFT>(dna_bases[(t >> (kmer_code_bits * i)) & code_mask]);
                    occurs = found;
                    if (found) ctx = std::move(next);
                }

                // the suffix of length i + 1 < parallel_length is stored by the first t with this suffix
                if (i + 1 < parallel_length && t >> (kmer_code_bits * (i + 1)) == 0) store_entry(ctx, occurs, i + 1, t);
            }

            store_extensions(ctx, occurs, t, parallel_length);
        }
    }

    // ############################# MISC PUBLIC METHODS #############################

    // returns whether the table is empty
    inline bool empty() const { return _entries.empty() && _wide_entries.empty(); }

    // returns the maximum length of the strings
    inline uint64_t k() const { return _k; }

    // returns the size of the table in bytes
    inline uint64_t size_in_bytes() const
    { return _entries.size() * sizeof(entry_t) + _wide_entries.size() * sizeof(wide_entry_t); }

    // returns the size in bytes of an entry of the table of an index: 32, if n - 1 < max_narrow_value and both M_LF
    // have at most max_short_value input intervals, else 64
    static inline uint64_t entry_size(const index_t& idx)
    { return needs_wide_entries(idx) ? sizeof(wide_entry_t) : sizeof(entry_t); }

    // returns the size in bytes of the table for an index and the strings of length at most k
    static inline uint64_t size_in_bytes(const index_t& idx, uint64_t k) { return offset(k + 1) * entry_size(idx); }

    // returns the largest k <= max_k for which the table for an index has a size of at most budget bytes
    static inline uint64_t largest_k(const index_t& idx, uint64_t budget, uint64_t max_k)
    {
        uint64_t k = 0;
        while (k < max_k && size_in_bytes(idx, k + 1) <= budget) k++;
        return k;
    }

    // ############################# ACCESS METHODS #############################

    // returns the code of a symbol (no_code if it is not A, C, G or T)
    inline uint8_t code(uint8_t sym) const { return _codes[sym]; }

    /**
     * @brief returns the key of P[i - l + 1..i] (l <= i + 1), or no_key if it contains a symbol other than A, C, G
     *        and T
     * @tparam pattern_t container type of the pattern
     * @param P the pattern
     * @param i the last position of the string in P
     * @param l the length of the string
     */
    template <typename pattern_t>
    inline uint64_t key_ending_at(const pattern_t& P, uint64_t i, uint64_t l) const
    {
        uint64_t key = 0;
        uint8_t invalid = 0;

        for (uint64_t j = i + 1 - l; j <= i; j++) {
            const uint8_t c = _codes[uint8_t(P[j])];
            invalid |= c;
            key = (key << kmer_code_bits) | (c & code_mask);
        }

        return invalid & no_code ? no_key : key;
    }

    /**
     * @brief returns the key of P[i..i + l - 1], or no_key if it contains a symbol other than A, C, G and T
     * @tparam pattern_t container type of the pattern
     * @param P the pattern
     * @param i the first position of the string in P
     * @param l the length of the string
     */
    template <typename pattern_t>
    inline uint64_t key_starting_at(const pattern_t& P, uint64_t i, uint64_t l) const
    { return key_ending_at(P, i + l - 1, l); }

    // ############################# QUERY METHODS #############################

    // prefetches the entry of the string of length l with a key
    inline void prefetch(uint64_t l, uint64_t key) const
    {
        if (!_wide_entries.empty()) [[unlikely]] {
            __builtin_prefetch(_wide_entries.data() + offset(l) + key);
            return;
        }

        const char* entry = reinterpret_cast<const char*>(_entries.data() + offset(l) + key);
        __builtin_prefetch(entry);
        __builtin_prefetch(entry + sizeof(entry_t) - 1);
    }

    // returns whether the string of length l with a key occurs in the text
    inline bool occurs(uint64_t l, uint64_t key) const { return count(l, key) != 0; }

    // returns the number of occurrences of the string of length l with a key in the text
    inline uint64_t count(uint64_t l, uint64_t key) const
    {
        if (!_wide_entries.empty()) [[unlikely]] return _wide_entries[offset(l) + key].width;
        return _entries[offset(l) + key].width & mask_value;
    }

    // returns the counting context of the string of length l with a key (it must occur)
    inline auto context(uint64_t l, uint64_t key) const
    {
        if (!_wide_entries.empty()) [[unlikely]] {
            const wide_entry_t& en = _wide_entries[offset(l) + key];
            return _index->count_context(l, en.b, en.b + en.width - 1, en.b_R, en.b_, en.e_, en.b_R_, en.e_R_);
        }

        const entry_t& en = _entries[offset(l) + key];
        const uint64_t b = en.b & mask_value;
        const uint64_t b_ = (en.b >> value_bits) | ((en.b_R >> value_bits) & mask_high) << low_bits;
        const uint64_t e_ = (en.width >> value_bits) | (en.b_R >> (value_bits + high_bits)) << low_bits;
        return _index->count_context(l, b, b + (en.width & mask_value) - 1, en.b_R & mask_value, b_, e_,
            en.intervals_R & mask_interval, en.intervals_R >> interval_bits);
    }

    // ############################# SERIALIZATION METHODS #############################

    /**
     * @brief writes the table to an output stream
     * @param out the output stream
     */
    void serialize(std::ostream& out) const
    {
        const std::array<uint64_t, 3> fp = fingerprint(*_index);
        out.write((const char*) fp.data(), sizeof(fp));
        out.write((const char*) &_k, sizeof(uint64_t));
        write_in_chunks(out, (const char*) _entries.data(), _entries.size() * sizeof(entry_t));
        write_in_chunks(out, (const char*) _wide_entries.data(), _wide_entries.size() * sizeof(wide_entry_t));
    }

    /**
     * @brief reads a table written by serialize for an index
     * @param in the input stream
     * @param index the index
     * @return false <=> the table was not computed for the index, or the stream ends before the end of the table
     */
    bool load(std::istream& in, const index_t& index)
    {
        _entries.clear();
        _wide_entries.clear();
        _k = 0;
        std::array<uint64_t, 3> fp;
        uint64_t k;
        in.read((char*) fp.data(), sizeof(fp));
        in.read((char*) &k, sizeof(uint64_t));
        if (!in.good() || fp != fingerprint(index) || k == 0 || k > max_kmer_length || !set_index(index)) return false;
        _k = k;
        resize_entries();
        read_in_chunks(in, (char*) _entries.data(), _entries.size() * sizeof(entry_t));
        read_in_chunks(in, (char*) _wide_entries.data(), _wide_entries.size() * sizeof(wide_entry_t));

        if (!in) {
            _entries.clear();
            _wide_entries.clear();
            _k = 0;
            return false;
        }

        return true;
    }
};

#endif // MOVE_R_MOVE_R_MEMS_KMER_CONTEXT_TABLE_HPP
