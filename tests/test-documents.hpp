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
 * @file test-documents.hpp
 * @brief random documents of a text, the parameters of the documents of an index, and the checks of the document
 *        queries and the multi-MUMs against naive ones
 */

#ifndef MOVE_R_TESTS_TEST_DOCUMENTS_HPP
#define MOVE_R_TESTS_TEST_DOCUMENTS_HPP

#include <algorithm>
#include <cstdint>
#include <fstream>
#include <limits>
#include <map>
#include <random>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include <data_structures/documents/document_structures.hpp>
#include <misc/temp_files.hpp>
#include <move_r/documents/documents.hpp>
#include <move_r/mems/multi_mums.hpp>
#include <move_r/move_r.hpp>
#include "test-inputs.hpp"
#include "test-parameters.hpp"
#include "test-patterns.hpp"
#include "test-references.hpp"

/**
 * @brief returns random documents of a text of length n (including the sentinel): the positions are split into
 *        ranges of random lengths, and each range is assigned to one of at most as many documents as there are ranges;
 *        document d is named "d<d>"
 * @param n the number of positions (>= 1)
 * @param max_num_ranges the maximum number of ranges (>= 1)
 * @param gen random number generator
 */
template <typename gen_t>
inline document_map random_documents(uint64_t n, uint64_t max_num_ranges, gen_t& gen)
{
    const uint64_t num_ranges = random_log_uniform_size(1, std::min(n, max_num_ranges), gen);

    // the starting positions of the ranges, starting with 0
    std::set<uint64_t> start_set { 0 };
    while (start_set.size() < num_ranges) start_set.insert(std::uniform_int_distribution<uint64_t>(1, n - 1)(gen));
    std::vector<uint64_t> starts(start_set.begin(), start_set.end());

    // [0..num_ranges-1] documents[x] = document of the x-th range
    const uint64_t num_documents = random_log_uniform_size(1, num_ranges, gen);
    std::vector<uint32_t> documents(num_ranges);
    for (uint32_t& document : documents) document = uint32_t(gen() % num_documents);

    std::vector<std::string> names;
    for (uint64_t d = 0; d < num_documents; d++) names.push_back("d" + std::to_string(d));
    return document_map(std::move(starts), std::move(documents), std::move(names));
}

/**
 * @brief draws random documents of a text and the parameters of the multi-MUMs (see move_r_params::documents)
 * @param n the length of the text (without the sentinel)
 * @param documents is set to the documents; it must outlive the construction
 * @param params the parameters to set; multi_mums_file is set to a new temporary file
 * @param gen random number generator
 */
template <typename gen_t>
inline void draw_documents(uint64_t n, document_map& documents, move_r_params& params, gen_t& gen)
{
    documents = random_documents(n + 1, max_document_ranges, gen);
    params.documents = &documents;
    params.multi_mums_file = temporary_file_path("move-r-test-mums-");
    params.multi_mums_min_length = random_log_uniform_size(1, max_document_pattern_length, gen);
    // every document, or at least 2 to d documents
    const uint64_t d = documents.num_documents();
    params.multi_mums_min_docs = gen() % 2 == 0 ? move_r_params().multi_mums_min_docs
        : 2 + gen() % (std::max<uint64_t>(d, 2) - 1);
}

// returns the parameters draw_documents sets, for the failure messages
inline std::string document_params_label(const move_r_params& params)
{
    return ", " + std::to_string(params.documents->num_documents()) + " documents in "
        + std::to_string(params.documents->num_ranges()) + " ranges"
        + ", multi-MUMs of length at least " + std::to_string(params.multi_mums_min_length)
        + (params.multi_mums_min_docs == move_r_params().multi_mums_min_docs ? " in every document"
            : " in at least " + std::to_string(params.multi_mums_min_docs) + " documents");
}

/**
 * @brief verifies the documents of an index, the document queries and the multi-MUMs against naive ones
 * @tparam index_t type of the index
 * @tparam inp_t the container type of the input
 * @tparam text_t sequence type of the text
 * @param index the move_r index the documents are queried with (for a move_rb, its forward index)
 * @param docs the documents of the index
 * @param input the input of the index
 * @param text the input in the internal alphabet of the index
 * @param SA [0..n] the suffix array of text with the sentinel (n = |input|)
 * @param map the documents the index was built with
 * @param multi_mums_file the file the construction wrote the multi-MUMs to (empty: they are not checked)
 * @param multi_mums_min_length the minimum length of a multi-MUM the construction was given
 * @param multi_mums_min_docs the minimum number of documents of a multi-MUM the construction was given
 * @param label description of the index for the failure messages
 * @param gen random number generator
 */
template <typename index_t, typename inp_t, typename text_t, typename gen_t>
void verify_documents(const index_t& index, const document_structures& docs, const inp_t& input, const text_t& text,
    const std::vector<int64_t>& SA, const document_map& map, const std::string& multi_mums_file,
    uint64_t multi_mums_min_length, uint64_t multi_mums_min_docs, const std::string& label, gen_t& gen)
{
    const uint64_t n = input.size();
    // the number of suffixes (including the one of the terminator)
    const uint64_t num_suffixes = n + 1;
    // the stored documents: their ranges and names
    const document_map& stored = docs.documents();
    ASSERT_EQ(docs.num_documents(), map.num_documents()) << label;
    ASSERT_EQ(stored.num_ranges(), map.num_ranges()) << label;

    for (uint64_t k = 0; k < map.num_ranges(); k++) {
        ASSERT_EQ(stored.range_start(k), map.range_start(k)) << "start of range " << k << ", " << label;
        ASSERT_EQ(stored.range_document(k), map.range_document(k)) << "document of range " << k << ", " << label;
    }

    for (uint64_t d = 0; d < map.num_documents(); d++)
        ASSERT_EQ(stored.name(d), map.name(d)) << "name of document " << d << ", " << label;

    // [0..n+1] the LCP array, and lcp[n+1] = 0
    std::vector<uint64_t> lcp = compute_reference_lcp(text, SA);
    lcp.push_back(0);

    /* the multi-MUMs: the suffix array intervals [b, e] of k = min(multi_mums_min_docs, d) to d suffixes of different
       documents, not all preceded by the same symbol, whose common prefix is longer than the LCP values at both ends; in
       increasing order of e, and those with the same e in increasing order of their sizes */
    if (!multi_mums_file.empty()) {
        const uint64_t d = map.num_documents();
        const uint64_t k = std::min(multi_mums_min_docs, d);
        // the multi-MUMs as pairs (length, [0..d-1] the starting position of the multi-MUM in each document)
        std::vector<std::pair<uint64_t, std::vector<uint64_t>>> expected;
        auto preceding = [&](uint64_t j) { return SA[j] == 0 ? -1 : int64_t(text[SA[j] - 1]); };

        for (uint64_t e = 0; d >= 2 && e < num_suffixes; e++) {
            uint64_t w = std::numeric_limits<uint64_t>::max(); // min(lcp[b + 1..e])

            for (uint64_t b = e; b-- > 0 && e - b < d;) {
                w = std::min(w, lcp[b + 1]);
                if (e - b + 1 < k || w < multi_mums_min_length || w <= lcp[b] || w <= lcp[e + 1]) continue;
                // [0..d-1] positions[x] = the suffix of document x in SA[b..e], no_multi_mum_position if there is none
                std::vector<uint64_t> positions(d, no_multi_mum_position);
                bool distinct = true;
                bool left_maximal = false;

                for (uint64_t i = b; i <= e; i++) {
                    const uint64_t document = map.document_of(uint64_t(SA[i]));
                    distinct &= positions[document] == no_multi_mum_position;
                    positions[document] = uint64_t(SA[i]);
                    if (i > b && preceding(i) != preceding(i - 1)) left_maximal = true;
                }

                if (distinct && left_maximal) expected.emplace_back(w, positions);
            }
        }

        // the multi-MUMs in the file: one per line, its length, a tab and its positions separated by commas (empty if
        // the multi-MUM does not occur in the document)
        std::vector<std::pair<uint64_t, std::vector<uint64_t>>> written;
        std::ifstream in(multi_mums_file);
        std::string line;

        while (std::getline(in, line)) {
            const uint64_t tab = line.find('\t');
            std::vector<uint64_t> positions;

            for (uint64_t from = tab + 1;;) {
                const uint64_t comma = std::min(line.find(',', from), line.size());
                positions.push_back(comma == from ? no_multi_mum_position : std::stoull(line.substr(from, comma - from)));
                if (comma == line.size()) break;
                from = comma + 1;
            }

            written.emplace_back(std::stoull(line.substr(0, tab)), positions);
        }

        EXPECT_EQ(written, expected) << "multi-MUMs, " << label;
    }

    // the documents of a pattern are computed from its located occurrences
    if constexpr (index_t::supports_multiple_locate) {
        std::mt19937_64 gen_query(gen());
        document_query query(docs);
        // the symbols the edits of the patterns draw from
        const std::vector<typename inp_t::value_type> symbols = edit_symbols(input);

        for (uint64_t q = 0; q < num_document_queries; q++) {
            const inp_t pattern = random_pattern(input, max_document_pattern_length, 0, symbols, {}, gen_query);
            const uint64_t m = pattern.size();

            // the number of occurrences of the pattern in each document that contains it
            std::map<uint64_t, uint64_t> frequency;

            for (uint64_t p = 0; p + m <= n; p++) {
                if (std::equal(pattern.begin(), pattern.end(), input.begin() + p)) frequency[map.document_of(p)]++;
            }

            // the documents that contain the pattern
            std::set<uint64_t> expected;
            for (const auto& [document, freq] : frequency) expected.insert(document);

            auto ctx = index.query();
            bool occurs = true;
            for (uint64_t i = m; occurs && i-- > 0;) occurs = ctx.prepend(pattern[i]);
            ASSERT_EQ(occurs, !frequency.empty()) << "pattern occurrence, " << label;
            if (!occurs) continue;

            // the documents of the located occurrences
            auto source = [&](auto&& report) {
                // locate reports the occurrences not reported yet, so each pass locates with a copy
                auto pass = ctx;
                pass.locate([&](uint64_t, uint64_t sa) { report(map.document_of(sa)); });
            };

            std::set<uint64_t> listed;
            query.list_from(source, [&](uint64_t document) { listed.insert(document); });
            EXPECT_EQ(listed, expected) << "list_from, " << label;
            EXPECT_EQ(query.count_from(source), frequency.size()) << "count_from, " << label;
            std::map<uint64_t, uint64_t> listed_frequency;
            query.list_with_frequencies_from(source, [&](uint64_t document, uint64_t freq) {
                listed_frequency[document] = freq; });
            EXPECT_EQ(listed_frequency, frequency) << "list_with_frequencies_from, " << label;

            // the top k by decreasing frequency, ties by the smaller document
            std::vector<std::pair<uint64_t, uint64_t>> ranked;
            for (const auto& [document, freq] : frequency) ranked.emplace_back(freq, document);
            std::sort(ranked.begin(), ranked.end(), [](const auto& x, const auto& y) {
                return x.first != y.first ? x.first > y.first : x.second < y.second; });
            const uint64_t k = 1 + gen_query() % frequency.size();
            std::vector<std::pair<uint64_t, uint64_t>> top;
            query.top_k_from(source, k, [&](uint64_t document, uint64_t freq) { top.emplace_back(freq, document); });
            ranked.resize(std::min<uint64_t>(k, ranked.size()));
            EXPECT_EQ(top, ranked) << "top_k_from, " << label;
        }
    }
}

#endif // MOVE_R_TESTS_TEST_DOCUMENTS_HPP
