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
 * @file documents.hpp
 * @brief document listing: the documents containing a pattern, from its located occurrences
 */

#ifndef MOVE_R_MOVE_R_DOCUMENTS_DOCUMENTS_HPP
#define MOVE_R_MOVE_R_DOCUMENTS_DOCUMENTS_HPP

#include <algorithm>
#include <cstdint>
#include <data_structures/documents/document_structures.hpp>
#include <utility>
#include <vector>

/**
 * @brief finds the documents containing a pattern from a source: a function called as source(report), which calls
 *        report(document) for the document of each occurrence of the pattern (e.g., report(documents().document_of(
 *        occ)) for each located occurrence occ)
 */
class document_query {
protected:
    const document_structures& docs; // the documents of the text
    /* [0..number of occurrences - 1] the document of each occurrence in the last query, in increasing order; without
       duplicates after collect_unique */
    std::vector<uint64_t> collected_docs;
    /* the documents of top_k_from: [0..number of documents - 1] (frequency, document); the first k are sorted by
       decreasing frequency (ties by increasing document) */
    std::vector<std::pair<uint64_t, uint64_t>> frequencies;

    // writes the documents of a source into collected_docs and sorts them
    template <typename source_t>
    void collect_sorted(source_t& source)
    {
        collected_docs.clear();
        source([&](uint64_t document) { collected_docs.push_back(document); });
        std::sort(collected_docs.begin(), collected_docs.end());
    }

    // writes the documents of a source into collected_docs and removes the duplicates
    template <typename source_t>
    void collect_unique(source_t& source)
    {
        collect_sorted(source);
        collected_docs.erase(std::unique(collected_docs.begin(), collected_docs.end()), collected_docs.end());
    }

public:
    /**
     * @brief prepares the queries
     * @param docs the documents of the text
     */
    explicit document_query(const document_structures& docs) : docs(docs) {}

    // returns the documents of the text
    inline const document_structures& documents() const { return docs; }

    /**
     * @brief reports the documents in which a pattern occurs, each once, in increasing order
     * @tparam source_t type of source
     * @tparam fnc_t type of report
     * @param source a source of the document of each occurrence (see document_query)
     * @param report function called as report(document)
     */
    template <typename source_t, typename fnc_t>
    void list_from(source_t source, fnc_t report)
    {
        collect_unique(source);
        for (uint64_t document : collected_docs) report(document);
    }

    // returns the number of documents in which a pattern occurs (see list_from)
    template <typename source_t>
    uint64_t count_from(source_t source)
    {
        collect_unique(source);
        return collected_docs.size();
    }

    /**
     * @brief reports each document in which a pattern occurs and how often it occurs there, in increasing order of the
     *        documents
     * @tparam source_t type of source
     * @tparam fnc_t type of report
     * @param source a source of the document of each occurrence (see document_query)
     * @param report function called as report(document, frequency)
     */
    template <typename source_t, typename fnc_t>
    void list_with_frequencies_from(source_t source, fnc_t report)
    {
        collect_sorted(source);

        for (uint64_t i = 0; i < collected_docs.size();) {
            uint64_t j = i + 1;
            while (j < collected_docs.size() && collected_docs[j] == collected_docs[i]) j++;
            report(collected_docs[i], j - i);
            i = j;
        }
    }

    /**
     * @brief reports the k documents with the most occurrences of a pattern (ties are broken by the smaller document),
     *        in decreasing order of their frequencies
     * @tparam source_t type of source
     * @tparam fnc_t type of report
     * @param source a source of the document of each occurrence (see document_query)
     * @param k the number of documents
     * @param report function called as report(document, frequency)
     */
    template <typename source_t, typename fnc_t>
    void top_k_from(source_t source, uint64_t k, fnc_t report)
    {
        frequencies.clear();
        list_with_frequencies_from(source, [&](uint64_t document, uint64_t frequency) {
            frequencies.emplace_back(frequency, document); });
        k = std::min<uint64_t>(k, frequencies.size());

        std::partial_sort(frequencies.begin(), frequencies.begin() + k, frequencies.end(),
            [](const auto& x, const auto& y) { return x.first != y.first ? x.first > y.first : x.second < y.second; });

        for (uint64_t i = 0; i < k; i++) report(frequencies[i].second, frequencies[i].first);
    }
};

#endif // MOVE_R_MOVE_R_DOCUMENTS_DOCUMENTS_HPP
