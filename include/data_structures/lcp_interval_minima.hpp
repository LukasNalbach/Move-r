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
 * @file lcp_interval_minima.hpp
 * @brief the minima of the LCP array in the input intervals of M_LF
 */

#ifndef MOVE_R_DATA_STRUCTURES_LCP_INTERVAL_MINIMA_HPP
#define MOVE_R_DATA_STRUCTURES_LCP_INTERVAL_MINIMA_HPP

#include <algorithm>
#include <array>
#include <cstdint>
#include <data_structures/interleaved_bit_aligned_vectors.hpp>
#include <data_structures/min_tree.hpp>
#include <istream>
#include <limits>
#include <misc/utils.hpp>
#include <move_data_structure/move_cache_lines/move_cache_lines.hpp>
#include <ostream>
#include <utility>
#include <vector>

/**
 * @brief the minima of the LCP array in the input intervals of M_LF, stored partly in the extra rows of M_LF
 *
 * For an input interval x = [p_x, p_{x+1} - 1] of M_LF, let top(x) = LCP[p_x] and min(x) = min LCP[p_x..p_{x+1} - 1].
 * 1. The pairs of x: an offset o in [1, p_{x+1} - p_x - 1] with v = LCP[p_x + o] is stored as the pair (o, v) if v is
 *    smaller than LCP[p_x] and than LCP[p_x + o'] for all 1 <= o' < o (a prefix minimum), or if v is smaller than
 *    LCP[p_{x+1}] and than LCP[p_x + o'] for all o < o' < p_{x+1} - p_x (a suffix minimum).
 * 2. M_LF stores L'[x], min(x), top(x) - min(x) and the number of pairs of x in its extra rows 0 to 3, and the index
 *    of the first pair of the first input interval of each line in the header value of the line (see
 *    move_input_cache_lines::record_reader); this class stores the pairs.
 * 3. An input interval whose values do not fit into the rows is an exception: its row "number of pairs" is all ones,
 *    its rows min(x) and top(x) - min(x) are all ones if the values do not fit (then min(x) is at least the value of
 *    the row), and its values and pairs are stored in exceptions and exception_pairs.
 */
class lcp_interval_minima {
public:
    // ############################# TYPES AND PARAMETERS #############################

    // the widths (in bits) of the extra rows 1 to 3 of M_LF
    struct widths_t {
        uint8_t min = 1; // min(x)
        uint8_t top_minus_min = 1; // top(x) - min(x)
        uint8_t num_pairs = 1; // the number of pairs
    };

    using record_reader = move_input_cache_lines::record_reader;

    /**
     * @brief the minima of the pairs of an input interval x before and after an offset o: min(LCP[p_x], prefix)
     *        = min LCP[p_x..p_x + o] and min(suffix, LCP[p_{x+1}]) = min LCP[p_x + o + 1..p_{x+1}]
     */
    struct interior_t {
        uint64_t prefix = std::numeric_limits<uint64_t>::max();
        uint64_t suffix = std::numeric_limits<uint64_t>::max();
    };

    /**
     * @brief reads the LCP values of the input intervals; an input interval is addressed by its line B and record j
     *        in M_LF, and e denotes its extra rows (see move_input_cache_lines::record_reader::extras)
     */
    struct reader {
        const lcp_interval_minima* minima; // the LCP values
        uint64_t mask_L; // mask of L'[x]
        uint64_t mask_min; // mask of min(x)
        uint64_t mask_diff; // mask of top(x) - min(x)
        uint64_t mask_count; // mask of the number of pairs
        uint8_t min_bit; // position of the first bit of min(x) in the extra rows
        uint8_t diff_bit; // position of the first bit of top(x) - min(x) in the extra rows
        uint8_t count_bit; // position of the first bit of the number of pairs in the extra rows

        // returns L'[x]
        inline uint64_t sym(uint64_t e) const { return e & mask_L; }

        // returns the row min(x); if it is mask_min, min(x) is at least mask_min
        inline uint64_t min_field(uint64_t e) const { return (e >> min_bit) & mask_min; }

        // returns true <=> the input interval is an exception
        inline bool is_exception(uint64_t e) const { return ((e >> count_bit) & mask_count) == mask_count; }

        // returns true <=> the input interval has pairs, or is an exception
        inline bool has_pairs(uint64_t e) const { return ((e >> count_bit) & mask_count) != 0; }

        // returns min(x)
        inline uint64_t minimum(const record_reader& mlf, const uint64_t* B, uint64_t j, uint64_t e) const
        {
            const uint64_t m = min_field(e);
            if (m == mask_min) [[unlikely]] return exception_value<0>(mlf, B, j);
            return m;
        }

        // returns top(x)
        inline uint64_t top(const record_reader& mlf, const uint64_t* B, uint64_t j, uint64_t e) const
        {
            if (is_exception(e)) [[unlikely]] return exception_value<1>(mlf, B, j);
            return min_field(e) + ((e >> diff_bit) & mask_diff);
        }

        // returns min(top(x), bound); the rows of an exception give a lower bound of top(x), which suffices if it is at
        // least the bound
        inline uint64_t bounded_top(const record_reader& mlf, const uint64_t* B, uint64_t j, uint64_t e, uint64_t bound) const
        {
            const uint64_t lower = min_field(e) + ((e >> diff_bit) & mask_diff);
            if (is_exception(e) && lower < bound) [[unlikely]] return std::min(exception_value<1>(mlf, B, j), bound);
            return std::min(lower, bound);
        }

        // returns the field I of the exception (0: min(x), 1: top(x), 2: index of its first pair, 3: its number of pairs)
        template <uint8_t I>
        [[gnu::noinline, gnu::cold]] uint64_t exception_value(const record_reader& mlf, const uint64_t* B, uint64_t j) const
        {
            return minima->exceptions.template get<I, uint64_t>(exception_index(mlf, B, j));
        }

        // returns the index of the exception in exceptions
        inline uint64_t exception_index(const record_reader& mlf, const uint64_t* B, uint64_t j) const;

        // returns the index in pairs of the first pair of the input interval, which is no exception
        inline uint64_t first_pair_index(const record_reader& mlf, const uint64_t* B, uint64_t j) const;

        /**
         * @brief fetches the pairs of an input interval into the cache, if it has pairs that can be smaller than bound
         *        and is no exception
         * @param bound an LCP value (e.g., the length of the current match)
         * @param begin is set to the index of its first pair, if the pairs are fetched
         * @return whether the pairs are fetched
         */
        inline bool prefetch_pairs(const record_reader& mlf, const uint64_t* B, uint64_t j, uint64_t e, uint64_t bound, uint64_t& begin) const;

        /**
         * @brief returns the minima of the pairs of an input interval x before and after an offset (see interior_t)
         * @param o an offset in the input interval
         */
        [[gnu::noinline]] inline interior_t interior_minima(const record_reader& mlf, const uint64_t* B, uint64_t j,
            uint64_t e, uint64_t o) const;

        /**
         * @brief returns the minima of the pairs of an input interval x before and after an offset (see interior_t)
         * @param begin the index of its first pair (see first_pair_index)
         * @param e its extra rows; it is no exception
         * @param o an offset in the input interval
         */
        inline interior_t pairs_minima(uint64_t begin, uint64_t e, uint64_t o) const;

        // returns the number of input intervals of a group of group_minima
        inline uint64_t group_size() const { return uint64_t { 1 } << minima->log_group_size; }

        // returns the smallest min(x) of the input intervals of the groups first, ..., last
        inline uint64_t group_minimum(uint64_t first, uint64_t last) const
        { return minima->group_minima.range_min(first, last); }
    };

protected:
    // ############################# VARIABLES #############################

    widths_t row_widths; // the widths of the extra rows 1 to 3 of M_LF

    /* the pairs of the input intervals that are no exceptions: [0..number of their pairs - 1] grouped by input
       interval in interval order, each group in increasing order of the offsets; field 0 is the offset o, field 1 is
       LCP[p_x + o]; the group of x starts at the header value of the line of x in M_LF plus the numbers of pairs of
       the earlier input intervals of the line that are no exceptions */
    interleaved_bit_aligned_vectors pairs;

    /* the exceptions: [0..number of exceptions - 1] in interval order; fields min(x), top(x), the index of the first
       pair in exception_pairs and the number of pairs */
    interleaved_bit_aligned_vectors exceptions;

    // the pairs of the exceptions (as pairs; the group of an exception starts at its field 2)
    interleaved_bit_aligned_vectors exception_pairs;

    /* the first exception of each line of M_LF: [0..number of lines - 1] field 0 is the index in exceptions of the
       first exception in line b of M_LF (the number of exceptions in the lines before b) */
    interleaved_bit_aligned_vectors first_exception_of_line;

    uint8_t log_group_size = 0; // log2 of the number of input intervals of a group of group_minima

    /* the minima of the groups of 2^log_group_size consecutive input intervals: [0..ceil(k' / 2^log_group_size) - 1]
       entry g is the smallest min(x) of the input intervals of group g (k', the number of input intervals of M_LF) */
    min_tree<> group_minima;

    // ############################# INTERNAL METHODS #############################

    // returns true <=> the values of an input interval do not fit into the rows with the given widths
    static inline bool is_exception(widths_t widths, uint64_t top, uint64_t minimum, uint64_t count)
    {
        return minimum >= low_bits_mask(widths.min) || top - minimum >= low_bits_mask(widths.top_minus_min) || count >= low_bits_mask(widths.num_pairs);
    }

    // returns the largest number of pairs that are scanned (see scan_limit)
    static inline uint64_t scan_limit_of(const interleaved_bit_aligned_vectors& pairs)
    { return 8 * cache_aligned_no_init_allocator<uint64_t>::alignment / (pairs.width_of(0) + pairs.width_of(1)); }

    // returns the minima of the pairs [begin, end) of an input interval before and after an offset o (see interior_t)
    static inline interior_t minima_of(const interleaved_bit_aligned_vectors& pairs, uint64_t begin, uint64_t end, uint64_t o);

public:
    // ############################# CONSTRUCTORS #############################

    lcp_interval_minima() = default;

    /**
     * @brief stores the exceptions and the pairs
     * @param values see choose_widths
     * @param all_pairs the pairs of all input intervals, interval by interval and each in increasing order of the
     *        offsets (field 0: offset, field 1: value)
     * @param widths the widths of the extra rows 1 to 3 of M_LF
     * @param intervals_per_line the number of input intervals per line of M_LF
     * @param num_lines the number of lines of M_LF
     * @param group_size the number of input intervals of a group of group_minima (a power of two)
     * @param line_pairs is set to the index of the first pair of the first input interval of each line of M_LF
     * @param num_threads the number of threads
     */
    lcp_interval_minima(const interleaved_bit_aligned_vectors& values, const interleaved_bit_aligned_vectors& all_pairs,
        widths_t widths, uint64_t intervals_per_line, uint64_t num_lines, uint64_t group_size,
        no_init_vector<uint64_t>& line_pairs, uint64_t num_threads);

    // ############################# MISC PUBLIC METHODS #############################

    // returns the number of pairs
    inline uint64_t num_pairs() const { return pairs.size() + exception_pairs.size(); }

    // returns the number of exceptions
    inline uint64_t num_exceptions() const { return exceptions.size(); }

    /* returns the largest number of pairs of an input interval that are scanned (those of one cache line); the minima
       of more pairs are found by binary search */
    inline uint64_t scan_limit() const { return scan_limit_of(pairs); }

    // returns the widths of the extra rows 1 to 3 of M_LF
    inline widths_t widths() const { return row_widths; }

    // returns the size in bytes (without M_LF)
    inline uint64_t size_in_bytes() const
    {
        return pairs.size_in_bytes() + exceptions.size_in_bytes() + exception_pairs.size_in_bytes()
            + first_exception_of_line.size_in_bytes() + group_minima.size_in_bytes();
    }

    // ############################# ACCESS METHODS #############################

    /**
     * @brief returns a reader of the LCP values
     * @param width_L the width (in bits) of the extra row 0 of M_LF (L')
     */
    reader get_reader(uint8_t width_L) const;

    // ############################# CONSTRUCTION METHODS #############################

    /**
     * @brief chooses the widths of the extra rows 1 to 3 of M_LF that minimize the size of M_LF and of the
     *        exceptions, with at most one in min_intervals_per_exception input intervals as exceptions
     * @tparam size_fnc_t type of mlf_bytes
     * @param values for each input interval x: field 0 top(x), field 1 min(x), field 2 its number of pairs
     * @param max_bits the maximum total width (in bits) of the rows
     * @param mlf_bytes mlf_bytes(bits) returns the size (in bytes) of M_LF with rows of total width bits
     * @param min_intervals_per_exception see move_r_params::lcp_minima_min_intervals_per_exception
     * @param num_threads the number of threads
     */
    template <typename size_fnc_t>
    static widths_t choose_widths(const interleaved_bit_aligned_vectors& values, uint8_t max_bits, size_fnc_t mlf_bytes,
        uint64_t min_intervals_per_exception, uint64_t num_threads);

    /**
     * @brief returns the extra rows 1 to 3 of M_LF of an input interval
     * @param widths the widths of the rows
     * @param top top(x)
     * @param minimum min(x)
     * @param count its number of pairs
     */
    static inline std::array<uint64_t, 3> rows_of(widths_t widths, uint64_t top, uint64_t minimum, uint64_t count)
    {
        const bool exception = is_exception(widths, top, minimum, count);
        return { std::min(minimum, low_bits_mask(widths.min)), std::min(top - minimum, low_bits_mask(widths.top_minus_min)),
            exception ? low_bits_mask(widths.num_pairs) : count };
    }

    // ############################# SERIALIZATION METHODS #############################

    /**
     * @brief writes the LCP values to an output stream
     * @param out the output stream
     */
    void serialize(std::ostream& out) const;

    /**
     * @brief reads LCP values written by serialize
     * @param in the input stream
     */
    void load(std::istream& in);
};

#include "lcp_interval_minima.tpp"

#endif // MOVE_R_DATA_STRUCTURES_LCP_INTERVAL_MINIMA_HPP
