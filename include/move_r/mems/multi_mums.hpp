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
 * @file multi_mums.hpp
 * @brief the multi-MUMs of the documents of a text, in one pass over (a range of) the suffix array
 */

#ifndef MOVE_R_MOVE_R_MEMS_MULTI_MUMS_HPP
#define MOVE_R_MOVE_R_MEMS_MULTI_MUMS_HPP

#include <algorithm>
#include <cstdint>
#include <data_structures/documents/document_structures.hpp>
#include <deque>
#include <exception>
#include <filesystem>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include <misc/files.hpp>
#include <misc/log.hpp>

// the position of a multi-MUM in a document in which it does not occur (see find_multi_mums)
inline constexpr uint64_t no_multi_mum_position = std::numeric_limits<uint64_t>::max();

/**
 * @brief finds the multi-MUMs of length at least min_length in one pass over the suffix array: the strings that occur
 *        exactly once in each of at least k = min(min_docs, d) of the d documents, in no other document, and can be
 *        extended in neither direction. These are the suffix array intervals [b, e] of k to d suffixes of different
 *        documents that are not all preceded by the same symbol, and whose suffixes share a prefix of length
 *        w = min(LCP[b + 1..e]) > max(LCP[b], LCP[e + 1]); the prefix cannot be extended to the right (w is the length
 *        of the longest common prefix) nor to the left (the preceding symbols differ). With k < d, a multi-MUM can
 *        contain another one that occurs in fewer documents. When LCP[e + 1] is read, the intervals ending at e are
 *        found among the positions x_1 < x_2 < ... < x_m = e of [e - d + 1, e] with LCP[x] < LCP[y] for every y in
 *        (x, e]: [x_{j-1}, e] is such an interval with w = LCP[x_j] iff LCP[x_j] > LCP[e + 1].
 * @tparam stream_t type of stream
 * @tparam report_t type of report
 * @param documents the documents of the text
 * @param stream function called as stream(report); it has to call report(SA[i], LCP[i], BWT[i]) for i = start,
 *        start + 1, ..., up to n - 1 (if to_text_end) or at least up to last + 1; LCP[start] is only read if
 *        first = start (LCP[0] = 0)
 * @param min_length the minimum length of a reported multi-MUM
 * @param min_docs the minimum number of documents in which a reported multi-MUM occurs (at least 2)
 * @param report function called as report(length, positions) for each multi-MUM, in increasing order of the ends of
 *        their suffix array intervals, and those with the same end in increasing order of their sizes;
 *        positions[j] is the starting position of its occurrence in document j, or no_multi_mum_position if it does
 *        not occur in document j
 * @param start the first suffix array position of the stream
 * @param first the multi-MUMs whose suffix array intervals end in [first, last] are reported (first = start, or
 *        first >= start + d, so that the intervals start after start)
 * @param last see first
 * @param to_text_end whether the stream ends with position n - 1
 */
template <typename stream_t, typename report_t>
void find_multi_mums(const document_map& documents, stream_t&& stream, uint64_t min_length, uint64_t min_docs,
    report_t&& report, uint64_t start = 0, uint64_t first = 0, uint64_t last = std::numeric_limits<uint64_t>::max(),
    bool to_text_end = true)
{
    const uint64_t d = documents.num_documents();
    if (d < 2) return;
    const uint64_t k = std::min(min_docs, d);

    // the last d positions read, as circular buffers: the entries at slot_of(i) are SA[i] and the document of SA[i]
    std::vector<uint64_t> sa(d);
    std::vector<uint64_t> doc(d);
    auto slot_of = [&](uint64_t i) { return i % d; };

    // c is the number of positions read; the positions below are counted from start (position i is SA position start + i)
    uint64_t c = 0;
    // [0..d-1] one more than the last position read with a suffix of document j, 0 if there is none
    std::vector<uint64_t> after_last_in_document(d, 0);
    // the smallest position f such that the suffixes at the positions f, ..., c - 1 belong to different documents
    uint64_t first_distinct = 0;
    // the last position i in (0, c) with BWT[i] != BWT[i - 1], 0 if there is none
    uint64_t last_bwt_change = 0;
    uint64_t last_bwt = 0; // BWT[c - 1]
    /* (x, LCP[x]) for each position x in [c - d, c) with LCP[x] < LCP[y] for every position y in (x, c); both components
       increase from front to back */
    std::deque<std::pair<uint64_t, uint64_t>> lcp_minima;
    // [0..d-1] the starting position of the reported multi-MUM in document j
    std::vector<uint64_t> positions(d, no_multi_mum_position);

    /* reports the multi-MUMs whose suffix array intervals end at e = c - 1, where LCP[c] = lcp_after; going from the
       back of lcp_minima to the front, the intervals [b, e] grow and w decreases */
    auto report_multi_mums = [&](uint64_t lcp_after) {
        if (c == 0 || start + c - 1 < first || start + c - 1 > last) return;
        const uint64_t e = c - 1;

        for (uint64_t j = lcp_minima.size() - 1; j > 0 && lcp_minima[j].second > lcp_after; j--) {
            const uint64_t b = lcp_minima[j - 1].first;
            const uint64_t w = lcp_minima[j].second;
            if (w < min_length || b < first_distinct) break;
            if (e - b + 1 < k || last_bwt_change <= b) continue;
            for (uint64_t i = b; i <= e; i++) positions[doc[slot_of(i)]] = sa[slot_of(i)];
            report(w, positions);
            for (uint64_t i = b; i <= e; i++) positions[doc[slot_of(i)]] = no_multi_mum_position;
        }
    };

    stream([&](uint64_t sa_i, uint64_t lcp_i, uint64_t bwt_i) {
        report_multi_mums(lcp_i);
        const uint64_t slot = slot_of(c);
        sa[slot] = sa_i;
        doc[slot] = documents.document_of(sa_i);
        first_distinct = std::max(first_distinct, after_last_in_document[doc[slot]]);
        after_last_in_document[doc[slot]] = c + 1;
        if (c > 0 && bwt_i != last_bwt) last_bwt_change = c;
        last_bwt = bwt_i;

        while (!lcp_minima.empty() && lcp_minima.back().second >= lcp_i) lcp_minima.pop_back();
        lcp_minima.emplace_back(c, lcp_i);
        c++;
        // the intervals ending at c - 1 start at positions >= c - d
        while (lcp_minima.front().first + d < c) lcp_minima.pop_front();
    });

    if (to_text_end) report_multi_mums(0);
}

/**
 * @brief writes the multi-MUMs of length at least min_length that occur in at least min_docs documents (see
 *        find_multi_mums) to a file, one line "<length>\t<position in document 1>,<position in document 2>,..." each,
 *        with an empty position for each document in which the multi-MUM does not occur, in the order of
 *        find_multi_mums; the suffix array is split into ranges, which p threads scan in parallel
 * @tparam stream_range_t type of stream_range
 * @param documents the documents of the text
 * @param file the file to write
 * @param min_length the minimum length of a multi-MUM
 * @param min_docs the minimum number of documents in which a multi-MUM occurs (at least 2)
 * @param range_starts [0..k-1] the suffix array positions at which the ranges start, increasing, with range_starts[0] = 0
 * @param n the length of the suffix array
 * @param p the number of threads
 * @param log whether the number of multi-MUMs is logged
 * @param stream_range function called as stream_range(t, end, report) by the thread of range t; it has to call
 *        report(SA[i], LCP[i], BWT[i]) for i = range_starts[t], ..., end - 1 (LCP[range_starts[t]] is only read for
 *        t = 0)
 * @throws std::invalid_argument if min_docs < 2
 * @throws std::runtime_error if the file cannot be written
 */
template <typename stream_range_t>
void write_multi_mums(const document_map& documents, const std::string& file, uint64_t min_length, uint64_t min_docs,
    const std::vector<uint64_t>& range_starts, uint64_t n, uint64_t p, bool log, stream_range_t&& stream_range)
{
    if (min_docs < 2) throw std::invalid_argument("a multi-MUM occurs in at least 2 documents");
    const uint64_t num_ranges = range_starts.size();
    const uint64_t d = documents.num_documents();
    std::vector<std::string> part_files(num_ranges); // [0..num_ranges-1] the multi-MUMs of range t
    std::vector<uint64_t> num_found(num_ranges, 0);
    std::vector<std::exception_ptr> errors(num_ranges);

    /* range t starts at position beg_t = range_starts[t] and reports the multi-MUMs whose suffix array intervals end in
       [beg_t + d, beg_t+1 + d) (range 0 also those that end before d, the last range those up to n - 1); an interval of
       at most d positions that ends there starts after beg_t, and the range reads the LCP value after its end */
    #pragma omp parallel for num_threads(p) schedule(dynamic, 1)
    for (uint64_t t = 0; t < num_ranges; t++) {
        try {
            const uint64_t beg = range_starts[t];
            const uint64_t first = t == 0 ? 0 : beg + d;
            const uint64_t last = t + 1 < num_ranges ? range_starts[t + 1] + d - 1 : n - 1;
            const uint64_t end = std::min(n, last + 2);
            part_files[t] = file + ".part" + std::to_string(t);
            direct_ofstream out(part_files[t]);
            if (!out.good()) throw std::runtime_error("cannot write " + part_files[t]);

            find_multi_mums(documents, [&](auto&& report) { stream_range(t, end, report); }, min_length, min_docs,
                [&](uint64_t length, const std::vector<uint64_t>& positions) {
                    out << length << '\t';

                    for (uint64_t j = 0; j < positions.size(); j++) {
                        if (j != 0) out << ',';
                        if (positions[j] != no_multi_mum_position) out << positions[j];
                    }

                    out << '\n';
                    num_found[t]++;
                }, beg, first, last, end == n);
            out.close();
            if (!out.good()) throw std::runtime_error("cannot write " + part_files[t]);
        } catch (...) {
            errors[t] = std::current_exception();
        }
    }

    // the parts are concatenated in the order of the ranges, which is the order of find_multi_mums
    auto remove_parts = [&]() { for (const std::string& part : part_files) if (!part.empty()) std::filesystem::remove(part); };

    for (const std::exception_ptr& error : errors) {
        if (error) {
            remove_parts();
            std::rethrow_exception(error);
        }
    }

    direct_ofstream out(file);
    if (!out.good()) throw std::runtime_error("cannot write " + file);
    std::vector<char> buffer(uint64_t { 1 } << 20);

    for (const std::string& part : part_files) {
        std::ifstream in(part, std::ios::binary);

        while (in) {
            in.read(buffer.data(), std::streamsize(buffer.size()));
            out.write(buffer.data(), in.gcount());
        }
    }

    out.close();
    remove_parts();
    if (!out.good()) throw std::runtime_error("cannot write " + file);
    uint64_t num = 0;
    for (uint64_t k : num_found) num += k;
    log_note(log, "wrote " + format_count(num, "multi-MUM") + " to " + file);
}

#endif // MOVE_R_MOVE_R_MEMS_MULTI_MUMS_HPP
