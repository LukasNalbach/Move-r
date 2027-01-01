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
 * @file mems.hpp
 * @brief maximal exact matches (MEMs) of a pattern with the indexed text, also long MEMs and MEMs of fragments of reads
 */

#ifndef MOVE_R_MOVE_R_MEMS_MEMS_HPP
#define MOVE_R_MOVE_R_MEMS_MEMS_HPP

#include <algorithm>
#include <move_r/mems/kmer_context_table.hpp>
#include <move_r/mems/kmer_filter.hpp>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <libsais.h>
#include <limits>
#include <misc/query_support.hpp>
#include <misc/utils.hpp>
#include <stdexcept>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

// no kmer_context_table for report_long_mems (a plain nullptr does not deduce the index type)
template <typename index_t>
inline constexpr const kmer_context_table<index_t>* no_kmer_table = nullptr;

/**
 * @brief the loop over the candidate end positions of report_long_mems: for a candidate end position x, the longest
 *        string P[s..x] that occurs is found by extending to the left. If it is shorter than min_length, no MEM of
 *        length at least min_length ends before s + min_length - 1, and the next candidate is that position; otherwise
 *        extend_right extends P[s..x] to a MEM P[s..e] and reports it, and the next candidate is e + 1.
 * @tparam pattern_t container type of the pattern
 * @tparam empty_context_t type of make_empty_context
 * @tparam extend_right_t type of extend_right
 * @param pattern the pattern
 * @param min_length minimum length of a reported MEM
 * @param make_empty_context returns the search context of the empty string
 * @param extend_right called as extend_right(s, x, ctx) with the search context ctx of P[s..x]; returns e
 */
template <typename pattern_t, typename empty_context_t, typename extend_right_t>
void for_each_long_mem(const pattern_t& pattern, uint64_t min_length, empty_context_t make_empty_context,
    extend_right_t extend_right);

/**
 * @brief reports all maximal exact matches (MEMs) of at least min_length symbols between a pattern and the indexed
 *        text, using extensions only (see for_each_long_mem): a candidate P[s..x] is extended to the right as far as it
 *        occurs
 * @tparam query_support whether the occurrences of the reported contexts can be located
 * @tparam index_t a compatible move_rb index type
 * @tparam pattern_t container type of the pattern
 * @tparam report_t type of the report function
 * @param index a compatible move_rb index
 * @param pattern the query pattern
 * @param min_length minimum length of a reported MEM
 * @param report called as report(pattern_position, length, search_context)
 */
template <query_support_t query_support = LOCATE, typename index_t, typename pattern_t,
          typename report_t>
void report_long_mems(
    const index_t& index, const pattern_t& pattern, uint64_t min_length, report_t report);

/**
 * @brief reports all maximal exact matches (MEMs) of at least min_length symbols between patterns and the indexed text
 *        (see report_long_mems), num_interleaved patterns round-robin: per turn, one step (an extension or a lookup in
 *        kmer_table) is performed for a pattern, and the data of its next step is prefetched (see
 *        search_context_t::prefetch_extend). With kmer_table, the first extension of a candidate position x starts with
 *        the longest string of length at most k that ends (dir == LEFT) or starts (dir == RIGHT) at x and occurs, and
 *        a match shorter than k is extended in the other direction by lookups as well.
 * @tparam query_support whether the occurrences of the reported contexts can be located
 * @tparam dir LEFT: a candidate is an end position, whose match is extended to the left and then to the right, and the
 *         patterns are processed from left to right; RIGHT: mirrored (a candidate is a starting position, whose match
 *         is extended to the right and then to the left, from right to left)
 * @tparam index_t a compatible move_rb index type
 * @tparam pattern_t container type of a pattern
 * @tparam report_t type of the report function
 * @tparam done_t type of the done function
 * @param index a compatible move_rb index
 * @param patterns the query patterns
 * @param min_length minimum length of a reported MEM
 * @param report called as report(index of the pattern, pattern_position, length, search_context); the MEMs of a
 *        pattern are reported in increasing (dir == LEFT) or decreasing (dir == RIGHT) order of their positions
 * @param done called as done(index of the pattern) after the last MEM of a pattern has been reported
 * @param num_interleaved the number of patterns processed alternately
 * @param kmer_table the contexts of the short strings, or nullptr (only used with COUNT)
 * @param report_position if not nullptr, called as report_position(index of the pattern, i, length, count, context)
 *        for every position i of a candidate and every position a match is extended to in the second phase; with
 *        min_length = 1, these are all positions of a pattern, in the processing order, and length is the length of the
 *        longest string that ends (dir == LEFT) or starts (dir == RIGHT) at i and occurs in the text; count is its
 *        number of occurrences (that of the empty string for length = 0), and context is a pointer to its context, or
 *        nullptr (if it was read from kmer_table or if length = 0)
 * @param min_occ a match is a string that occurs at least min_occ times in the text; with min_occ > 1, the reported
 *        matches are the k-MEMs for k = min_occ: they occur at least k times and cannot be extended in either direction
 *        without occurring fewer than k times
 */
template <query_support_t query_support = LOCATE, direction_t dir = LEFT, typename index_t, typename pattern_t,
          typename report_t, typename done_t, typename report_position_t = std::nullptr_t>
void report_long_mems(
    const index_t& index, const std::vector<pattern_t>& patterns, uint64_t min_length, report_t report,
    done_t done, uint64_t num_interleaved, const kmer_context_table<index_t>* kmer_table = nullptr,
    report_position_t report_position = nullptr, uint64_t min_occ = 1);

/**
 * @brief reports all maximal exact matches (MEMs) of at least min_length symbols between a pattern and the indexed
 *        text; only the fragments of the pattern (see kmer_filter::fragmenter) are searched, with report_long_mems
 * @tparam query_support whether the occurrences of the reported contexts can be located
 * @tparam index_t a compatible move_rb index type
 * @tparam pattern_t container type of the pattern
 * @tparam report_t type of the report function
 * @param index a compatible move_rb index
 * @param fragmenter a fragmenter of a filter over the k-mers of the indexed text (k <= min_length)
 * @param pattern the query pattern
 * @param min_length minimum length of a reported MEM
 * @param report called as report(pattern_position, length, search_context)
 */
template <query_support_t query_support = LOCATE, typename index_t, typename pattern_t,
          typename report_t>
void report_long_mems(
    const index_t& index, kmer_filter::fragmenter& fragmenter, const pattern_t& pattern,
    uint64_t min_length, report_t report)
{
    search_fragments(fragmenter, pattern, min_length, [&](const auto& part, auto report_in_fragment) {
        report_long_mems<query_support>(index, part, min_length, report_in_fragment);
    }, report);
}

/**
 * @brief computes, for each position i of a pattern, the length of the longest common prefix of the suffix
 *        starting at i and any other suffix of the pattern; a substring starting at i occurs only once in
 *        the pattern iff it is longer
 * @tparam pattern_t container type of the pattern (one byte per symbol)
 * @param pattern the query pattern
 * @return [0..m-1] the lengths, where m is the length of the pattern
 */
template <typename pattern_t>
no_init_vector<uint64_t> max_lcp_with_other_suffixes(const pattern_t& pattern);

/**
 * @brief reports the maximal unique matches (MUMs) between a pattern and the indexed text
 *
 * A MUM is a MEM that occurs exactly once in the indexed text and, unless unique_in_text_only is set, exactly
 * once in the pattern (see max_lcp_with_other_suffixes). The MEMs are computed with report_long_mems.
 *
 * @tparam query_support whether the occurrences of the reported contexts can be located
 * @tparam index_t a compatible move_rb index type
 * @tparam pattern_t container type of the pattern
 * @tparam report_t type of the report function
 * @param index a compatible move_rb index
 * @param pattern the query pattern (one byte per symbol, unless unique_in_text_only)
 * @param min_length minimum length of a reported MUM
 * @param report called as report(pattern_position, length, search_context)
 * @param unique_in_text_only whether uniqueness is required only in the indexed text
 */
template <query_support_t query_support = LOCATE, typename index_t, typename pattern_t,
          typename report_t>
void report_mums(
    const index_t& index,
    const pattern_t& pattern,
    uint64_t min_length,
    report_t report,
    bool unique_in_text_only = false);

#include <move_r/mems/mems.tpp>

#endif // MOVE_R_MOVE_R_MEMS_MEMS_HPP
