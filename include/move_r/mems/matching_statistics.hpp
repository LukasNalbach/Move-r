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
 * @file matching_statistics.hpp
 * @brief matching statistics with a move_r index with LCP minima
 */

#ifndef MOVE_R_MOVE_R_MEMS_MATCHING_STATISTICS_HPP
#define MOVE_R_MOVE_R_MEMS_MATCHING_STATISTICS_HPP

#include <algorithm>
#include <array>
#include <cstdint>
#include <data_structures/lcp_interval_minima.hpp>
#include <limits>
#include <misc/utils.hpp>
#include <move_data_structure/move_cache_lines/move_cache_lines.hpp>
#include <move_r/mems/kmer_filter.hpp>
#include <move_r/move_r.hpp>
#include <vector>

/**
 * @brief computes matching statistics with a move_r index with LCP minima (see move_r::has_lcp_minima): ms[i] is the
 *        length of the longest prefix of P[i..] that occurs in the text
 *
 * A pattern is processed from right to left with one LF step per symbol on a single suffix array position q of the
 * current match. If the symbol does not precede q, q is set to the last position of the closest input interval of M_LF
 * with that symbol before the input interval of q (up), or to the first position of the closest one after it (down),
 * whichever suffix shares the longer prefix with the suffix at q; the match is shortened to that prefix. The closest
 * input intervals are found by scanning the neighboring input intervals, whose LCP values (see lcp_interval_minima) give
 * the length of the shared prefix; if the scan does not find them, they are found with PSO_L'. With an index that
 * supports locate (_locate_one_lcp), occ[i] is an occurrence of the match P[i..i + ms[i] - 1] in the text: SA[q] is the
 * suffix array sample at the run boundary to which q was set last, minus the number of LF steps since then.
 * @tparam index_t a move_r index type with LCP minima
 */
template <typename index_t>
class move_r_matching_statistics {
public:
    // true <=> the index supports locate, and the occurrences of the matches can be computed
    static constexpr bool supports_locate = index_t::supports_locate;

protected:
    // ############################# TYPES AND CONSTANTS #############################

    /* the entries of occ while the occurrences of a pattern are computed (see state_t::occ); occ_none if ms[i] = 0 */
    static constexpr uint64_t occ_none = std::numeric_limits<uint64_t>::max();
    static constexpr uint64_t occ_sample_bit = uint64_t { 1 } << (8 * sizeof(uint64_t) - 1); // the highest bit
    // the source of a sample: x for the sample at the start of the input interval x, occ_run_end_bit | x for the one at
    // its end
    static constexpr uint64_t occ_run_end_bit = occ_sample_bit >> 1;

    // number of input intervals that reposition scans in each direction before it uses PSO_L'
    static constexpr uint64_t max_scanned_intervals = ms_max_scanned_intervals;
    // number of input intervals before the image of a move query whose records are prefetched for a reposition (with
    // the prefetch depth 1, see advance)
    static constexpr uint64_t num_prefetched_records = 4;
    // number of advances that compute_batch times per part of the patterns to choose the prefetch depth
    static constexpr uint64_t num_calibration_visits = uint64_t { 1 } << 19;

    using mlf_reader_t = move_input_cache_lines::record_reader;
    using lcp_reader_t = lcp_interval_minima::reader;

    // what the computation for a pattern does next
    enum phase_t : uint8_t {
        _check, // compare the next symbol with the symbol of the input interval of the current match
        _move, // finish the move query of the current match (see record_reader::finish_move)
        _reposition_with_pairs // reposition the current match; the pairs of its input interval have been prefetched
    };

    // the state of the computation for one pattern
    struct state_t {
        const void* pattern; // the symbols of the pattern
        uint64_t* ms; // the matching statistics of the pattern: [0..length-1]
        /* the occurrences of the matches, or nullptr: [0..length-1]; while the pattern is processed, occ[i] is
           occ_none if ms[i] = 0, occ_sample_bit | sample_source if the match was moved to a sample at i, else the
           number of LF steps since then (see resolve_occurrences) */
        uint64_t* occ;
        uint64_t length; // the length of the pattern
        uint64_t remaining; // number of positions of the pattern still to process
        uint64_t len; // length of the current match
        const uint64_t* B; // the line of M_LF with the input interval x of the current match (not in phase _move)
        uint64_t j; // the index of x in the line; in phase _move, the slot of idx(x)
        uint64_t o; // offset of the current match in x; in phase _move, see record_reader::start_move
        uint64_t record; // the record of x in M_LF (not in phase _move)
        uint64_t pairs_idx; // in phase _reposition_with_pairs, the index of the first pair of x (see lcp_interval_minima)
        uint64_t sample_source; // the source of the suffix array sample of the current match (see occ_run_end_bit)
        uint64_t steps_since_sample; // the number of LF steps since the current match was moved to the sample
        phase_t phase;
    };

    // the data read by a step; compute_single and compute_batch copy it into a local variable
    struct step_data_t {
        mlf_reader_t mlf; // reader of M_LF
        lcp_reader_t lcp; // reader of the LCP values in the records of M_LF
        uint64_t num_intervals; // the number of input intervals of M_LF
        const uint8_t* internal_symbols; // [0..255] the internal symbol of each byte, or nullptr (no byte alphabet)
        const index_t* index; // the index
    };

    // ############################# DATA MEMBERS #############################

    step_data_t _step_data; // the data read by a step
    std::array<uint8_t, 256> _internal_symbols {}; // [0..255] the internal symbol of byte c (byte alphabet only)

    // ############################# INTERNAL METHODS #############################

    /**
     * @brief returns the internal symbol of a symbol (0, the internal symbol of the terminator, if the symbol does not
     *        occur in the text)
     * @tparam sym_t symbol type
     * @param data the step data
     * @param sym a symbol
     */
    template <typename sym_t>
    static inline uint64_t internal_symbol(const step_data_t& data, sym_t sym)
    {
        if constexpr (sizeof(sym_t) == 1) if (data.internal_symbols != nullptr) [[likely]] return data.internal_symbols[uint8_t(sym)];
        return data.index->map_symbol(sym);
    }

    /**
     * @brief returns the state of the computation for a pattern before its first step
     * @param data the step data
     * @param pattern the symbols of the pattern
     * @param length the length of the pattern
     * @param ms the matching statistics of the pattern (length entries)
     * @param occ the occurrences of the matches (length entries), or nullptr
     */
    static state_t initial_state(const step_data_t& data, const void* pattern, uint64_t length, uint64_t* ms, uint64_t* occ);

    /**
     * @brief computes the matching statistics of a pattern (see compute)
     * @tparam locate whether the occurrences of the matches are computed
     */
    template <bool locate, typename pattern_t>
    void compute_single(const pattern_t& pattern, no_init_vector<uint64_t>& ms, no_init_vector<uint64_t>* occ) const;

    /**
     * @brief computes the matching statistics of patterns, num_interleaved of them alternately (see compute)
     * @tparam locate whether the occurrences of the matches are computed
     * @tparam output_t type of output
     * @param patterns the patterns
     * @param output output(j) returns the arrays (ms, occ) of patterns[j] (occ is nullptr if !locate)
     * @param num_interleaved the number of patterns processed alternately
     */
    template <bool locate, typename pattern_t, typename output_t>
    void compute_batch(const std::vector<pattern_t>& patterns, output_t output, uint64_t num_interleaved) const;

    /**
     * @brief allocates one array for the values of all positions of patterns, with huge pages
     * @tparam pattern_t container type of a pattern
     * @param patterns the patterns
     * @param values the array
     * @param offsets is set to the offset of each pattern in the array (and the size of the array)
     */
    template <typename pattern_t>
    static void allocate_concatenated(const std::vector<pattern_t>& patterns, no_init_vector<uint64_t>& values,
        no_init_vector<uint64_t>& offsets);

    /**
     * @brief replaces the entries of occ, which are written by advance (see state_t::occ), by the occurrences
     * @param data the step data
     * @param occ the entries of a pattern
     * @param length the length of the pattern
     */
    static void resolve_occurrences(const step_data_t& data, uint64_t* occ, uint64_t length) requires(supports_locate);

    /**
     * @brief advances the computation for a pattern until the pattern is processed or the next step reads memory that
     *        has to be prefetched first
     * @tparam prefetch the depth of prefetching: 0 none; 1 the lines of M_LF the move query reads and the line
     *         before them if the image is one of the first num_prefetched_records records of its line; 2 the line
     *         before them and two lines after the line of the image
     * @tparam locate whether the occurrences of the matches are computed
     * @tparam sym_t symbol type of the pattern
     * @param data the step data
     * @param st the state of the computation for the pattern
     */
    template <uint8_t prefetch, bool locate, typename sym_t>
    [[gnu::always_inline]] static inline void advance(const step_data_t& data, state_t& st);

    /**
     * @brief moves the current match to the closest input interval before or after with the symbol c whose suffix
     *        shares the longer prefix with it, and shortens the match to that prefix
     * @tparam locate whether the occurrences of the matches are computed
     * @param data the step data
     * @param c a symbol that occurs in the text, but not in the input interval of st
     * @param st the state of the computation for a pattern
     */
    template <bool locate>
    [[gnu::always_inline]] static inline void reposition(const step_data_t& data, uint64_t c, state_t& st);

    /**
     * @brief returns the minimum of bound and of min(x) (see lcp_interval_minima) over the input intervals in [from, to)
     * @param data the step data
     * @param from the first input interval
     * @param to the input interval after the last one
     * @param bound an LCP value, the largest result
     */
    [[gnu::noinline, gnu::cold]] static uint64_t lcp_minimum_between(const step_data_t& data, uint64_t from, uint64_t to, uint64_t bound);

    /**
     * @brief finds the last input interval before y with a symbol c whose groups PSO_L' stores, if there is one
     * @param data the step data
     * @param c a symbol
     * @param y an input interval (y > 0)
     * @param x is set to the input interval
     * @return whether there is such an input interval
     */
    static bool prev_with_symbol_in_groups(const step_data_t& data, uint64_t c, uint64_t y, uint64_t& x);

    /**
     * @brief finds the first input interval after y with a symbol c whose groups PSO_L' stores, if there is one
     * @param data the step data
     * @param c a symbol
     * @param y an input interval (y + 1 < the number of input intervals)
     * @param x is set to the input interval
     * @return whether there is such an input interval
     */
    static bool next_with_symbol_in_groups(const step_data_t& data, uint64_t c, uint64_t y, uint64_t& x);

    /**
     * @brief finds the last input interval before y with the symbol c, if there is one, with PSO_L'
     * @param data the step data
     * @param c a symbol
     * @param y an input interval
     * @param x_up is set to the input interval
     * @param len is set to the minimum of len and min(x) of the input intervals between it and y
     * @return whether there is such an input interval
     */
    [[gnu::noinline, gnu::cold]] static bool prev_with_symbol(const step_data_t& data, uint64_t c, uint64_t y,
        uint64_t& x_up, uint64_t& len);

    /**
     * @brief finds the first input interval after y with the symbol c, if there is one, with PSO_L'
     * @param data the step data
     * @param c a symbol
     * @param y an input interval
     * @param x_down is set to the input interval
     * @param len is set to the minimum of len, min(x) of the input intervals between y and it, and its top(x)
     * @return whether there is such an input interval
     */
    [[gnu::noinline, gnu::cold]] static bool next_with_symbol(const step_data_t& data, uint64_t c, uint64_t y,
        uint64_t& x_down, uint64_t& len);

public:
    // ############################# CONSTRUCTORS #############################

    /**
     * @brief constructs the computation for an index
     * @param index the index
     */
    move_r_matching_statistics(const index_t& index);

    // ############################# QUERY METHODS #############################

    /**
     * @brief computes the matching statistics of a pattern
     * @tparam pattern_t container type of the pattern
     * @param pattern the pattern
     * @param ms is set to the matching statistics of the pattern
     */
    template <typename pattern_t>
    void compute(const pattern_t& pattern, no_init_vector<uint64_t>& ms) const
    {
        compute_single<false>(pattern, ms, nullptr);
    }

    /**
     * @brief computes the matching statistics of a pattern and one occurrence of each match
     * @tparam pattern_t container type of the pattern
     * @param pattern the pattern
     * @param ms is set to the matching statistics of the pattern
     * @param occ occ[i] is set to an occurrence of P[i..i + ms[i] - 1] in the text (0 if ms[i] = 0)
     */
    template <typename pattern_t>
    void compute(const pattern_t& pattern, no_init_vector<uint64_t>& ms, no_init_vector<uint64_t>& occ) const
        requires(supports_locate) { compute_single<true>(pattern, ms, &occ); }

    /**
     * @brief computes the matching statistics of patterns, num_interleaved of them round-robin: the computation for a
     *        pattern advances until its next step reads memory; this memory is prefetched, and the computation continues
     *        with the next pattern
     * @tparam pattern_t container type of a pattern
     * @param patterns the patterns
     * @param ms ms[j] is set to the matching statistics of patterns[j]
     * @param num_interleaved the number of patterns processed alternately
     */
    template <typename pattern_t>
    void compute(const std::vector<pattern_t>& patterns, std::vector<no_init_vector<uint64_t>>& ms,
        uint64_t num_interleaved) const;

    /**
     * @brief computes the matching statistics of patterns and one occurrence of each match, num_interleaved patterns
     *        alternately (see compute)
     * @tparam pattern_t container type of a pattern
     * @param patterns the patterns
     * @param ms ms[j] is set to the matching statistics of patterns[j]
     * @param occ occ[j] is set to one occurrence of each match of patterns[j]
     * @param num_interleaved the number of patterns processed alternately
     */
    template <typename pattern_t>
    void compute(const std::vector<pattern_t>& patterns, std::vector<no_init_vector<uint64_t>>& ms,
        std::vector<no_init_vector<uint64_t>>& occ, uint64_t num_interleaved) const requires(supports_locate);

    /**
     * @brief computes the matching statistics of patterns, num_interleaved of them alternately, into one array, which is
     *        allocated with huge pages
     * @tparam pattern_t container type of a pattern
     * @param patterns the patterns
     * @param ms ms[offsets[j]..offsets[j + 1] - 1] is set to the matching statistics of patterns[j]
     * @param offsets is set to the offsets of the patterns in ms
     * @param num_interleaved the number of patterns processed alternately
     */
    template <typename pattern_t>
    void compute(const std::vector<pattern_t>& patterns, no_init_vector<uint64_t>& ms,
        no_init_vector<uint64_t>& offsets, uint64_t num_interleaved) const;

    /**
     * @brief computes the matching statistics of patterns and one occurrence of each match into one array each (see
     *        compute)
     * @tparam pattern_t container type of a pattern
     * @param patterns the patterns
     * @param ms ms[offsets[j]..offsets[j + 1] - 1] is set to the matching statistics of patterns[j]
     * @param occ occ[offsets[j]..offsets[j + 1] - 1] is set to one occurrence of each match of patterns[j]
     * @param offsets is set to the offsets of the patterns in ms and occ
     * @param num_interleaved the number of patterns processed alternately
     */
    template <typename pattern_t>
    void compute(const std::vector<pattern_t>& patterns, no_init_vector<uint64_t>& ms, no_init_vector<uint64_t>& occ,
        no_init_vector<uint64_t>& offsets, uint64_t num_interleaved) const requires(supports_locate);

    /** @brief a maximal match and its inclusive suffix array interval [b, e] */
    struct mem_interval_t {
        uint64_t position;
        uint64_t length;
        uint64_t b;
        uint64_t e;
    };

    /**
     * @brief finds the maximal substrings that occur at least min_occ times in the text
     * @param pattern the pattern
     * @param ms the matching statistics of the pattern
     * @param min_length minimum length of a match in symbols
     * @param min_occ minimum number of occurrences in the text
     * @param matches receives the matches in increasing order of their positions in the pattern
     */
    template <typename pattern_t>
    void mem_intervals(const pattern_t& pattern, const uint64_t* ms, uint64_t min_length, uint64_t min_occ,
        std::vector<mem_interval_t>& matches) const;

    /**
     * @brief reports the maximal exact matches of at least min_length symbols between a pattern and the text, given the
     *        matching statistics of the pattern (a MEM starts at i iff ms[i] >= min_length and i = 0 or
     *        ms[i - 1] <= ms[i])
     * @tparam report_t type of the report function
     * @param ms [0..m-1] the matching statistics of the pattern
     * @param m the length of the pattern
     * @param min_length minimum length of a reported MEM
     * @param report called as report(position in the pattern, length) in increasing order of the positions
     */
    template <typename report_t>
    static void for_each_mem(const uint64_t* ms, uint64_t m, uint64_t min_length, report_t report)
    {
        min_length = std::max<uint64_t>(min_length, 1);
        for (uint64_t i = 0; i < m; i++) if (ms[i] >= min_length && (i == 0 || ms[i - 1] <= ms[i])) report(i, ms[i]);
    }

    /**
     * @brief reports the maximal exact matches of at least min_length symbols between a pattern and the text (see
     *        for_each_mem)
     * @tparam pattern_t container type of the pattern
     * @tparam report_t type of the report function
     * @param pattern the pattern
     * @param min_length minimum length of a reported MEM
     * @param report called as report(position in the pattern, length) in increasing order of the positions
     */
    template <typename pattern_t, typename report_t>
    void report_mems(const pattern_t& pattern, uint64_t min_length, report_t report) const;

    /**
     * @brief reports the same maximal exact matches as report_mems; only the fragments of the pattern (see
     *        kmer_filter::fragmenter) are searched
     * @tparam pattern_t container type of the pattern
     * @tparam report_t type of the report function
     * @param fragmenter a fragmenter of a filter over the k-mers of the text (k <= min_length)
     * @param pattern the pattern
     * @param min_length minimum length of a reported MEM
     * @param report called as report(position in the pattern, length) in increasing order of the positions
     */
    template <typename pattern_t, typename report_t>
    void report_mems(kmer_filter::fragmenter& fragmenter, const pattern_t& pattern, uint64_t min_length,
        report_t report) const;

    /**
     * @brief reports the maximal exact matches of at least min_length symbols between a pattern and the text, and one
     *        occurrence of each (see report_mems)
     * @tparam pattern_t container type of the pattern
     * @tparam report_t type of the report function
     * @param pattern the pattern
     * @param min_length minimum length of a reported MEM
     * @param report called as report(position in the pattern, length, occurrence in the text) in increasing order of
     *        the positions
     */
    template <typename pattern_t, typename report_t>
    void locate_mems(const pattern_t& pattern, uint64_t min_length, report_t report) const requires(supports_locate);

    /**
     * @brief reports the same maximal exact matches as locate_mems; only the fragments of the pattern (see
     *        kmer_filter::fragmenter) are searched
     * @tparam pattern_t container type of the pattern
     * @tparam report_t type of the report function
     * @param fragmenter a fragmenter of a filter over the k-mers of the text (k <= min_length)
     * @param pattern the pattern
     * @param min_length minimum length of a reported MEM
     * @param report called as report(position in the pattern, length, occurrence in the text) in increasing order of
     *        the positions
     */
    template <typename pattern_t, typename report_t>
    void locate_mems(kmer_filter::fragmenter& fragmenter, const pattern_t& pattern, uint64_t min_length,
        report_t report) const requires(supports_locate);
};

#include "matching_statistics.tpp"

#endif // MOVE_R_MOVE_R_MEMS_MATCHING_STATISTICS_HPP
