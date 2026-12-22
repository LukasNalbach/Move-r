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
 * @file documents_cli.hpp
 * @brief the documents of a FASTA input, one per record or one per input file (see document_map), for the build and
 *        the query modes; the lists of document names in the output of the query modes
 */

#ifndef MOVE_R_MOVE_R_DOCUMENTS_DOCUMENTS_CLI_HPP
#define MOVE_R_MOVE_R_DOCUMENTS_DOCUMENTS_CLI_HPP

#include <algorithm>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

#include <data_structures/documents/document_structures.hpp>
#include <data_structures/fasta_sequence_data.hpp>
#include <misc/cli_help.hpp>
#include <misc/log.hpp>

/**
 * @brief returns the documents of a FASTA input whose records are assigned to documents; record k covers the
 *        text positions from the separator before it to the position before the separator of record k + 1
 * @param data the sequences (records) of the input
 * @param record_document the document of each record: [0..data.num_sequences()-1] record_document[k] is the document
 *        of record k
 * @param names the names of the documents
 */
inline document_map document_map_of_records(const fasta_sequence_data& data,
    const std::vector<uint32_t>& record_document, std::vector<std::string> names)
{
    // the ranges of consecutive records of the same document: starts[x] is the text position at which range x
    // starts (starts[0] = 0, increasing), documents[x] is its document
    std::vector<uint64_t> starts;
    std::vector<uint32_t> documents;

    for (uint64_t k = 0; k < data.num_sequences(); k++) {
        if (!documents.empty() && documents.back() == record_document[k]) continue;
        starts.push_back(k == 0 ? 0 : data.sequence_start(k) - 1);
        documents.push_back(record_document[k]);
    }

    return document_map(std::move(starts), std::move(documents), std::move(names));
}

/**
 * @brief returns the documents of a FASTA input: one document per record
 * @param data the sequences (records) of the input
 * @throws std::invalid_argument if the input has no record or too many records
 */
inline document_map records_document_map(const fasta_sequence_data& data)
{
    const uint64_t num_records = data.num_sequences();
    if (num_records == 0) throw std::invalid_argument("the documents need a FASTA input with at least one record");
    document_map::check_num_ids(num_records, "documents");
    // the document of each record: [0..num_records-1] record_document[k] is the document of record k
    std::vector<uint32_t> record_document(num_records);
    std::vector<std::string> names; // [0..num_records-1] the name of document k

    for (uint64_t k = 0; k < num_records; k++) {
        record_document[k] = uint32_t(k);
        names.push_back(data.sequence_name(k));
    }

    return document_map_of_records(data, record_document, std::move(names));
}

/**
 * @brief returns the documents of a FASTA input: one document per input file (-docs-per-file), named by its path
 * @param data the sequences (records) of the input
 * @param files the input files, in the order in which they are concatenated
 * @param file_num_sequences [0..files.size()-1] the number of records of each file (may be empty for one file)
 * @throws std::invalid_argument if a file has no record
 */
inline document_map files_document_map(const fasta_sequence_data& data, const std::vector<std::string>& files,
    const std::vector<uint64_t>& file_num_sequences)
{
    const uint64_t num_records = data.num_sequences();
    if (num_records == 0) throw std::invalid_argument("the documents need a FASTA input with at least one record");
    document_map::check_num_ids(files.size(), "documents");
    // the document of each record: [0..num_records-1] record_document[k] is the document of record k
    std::vector<uint32_t> record_document(num_records, 0);

    if (files.size() > 1) {
        if (file_num_sequences.size() != files.size())
            throw std::logic_error("files_document_map: the number of records of each file is not known");
        uint64_t k = 0;

        for (uint64_t file = 0; file < files.size(); file++) {
            if (file_num_sequences[file] == 0)
                throw std::invalid_argument("-docs-per-file: " + files[file] + " has no record");
            std::fill_n(record_document.begin() + k, file_num_sequences[file], uint32_t(file));
            k += file_num_sequences[file];
        }

        if (k != num_records) throw std::logic_error("files_document_map: the files have " + std::to_string(k)
            + " records, the text has " + std::to_string(num_records));
    }

    return document_map_of_records(data, record_document, files);
}

/**
 * @brief returns the documents of a FASTA input: one per input file (see files_document_map) or one per record (see
 *        records_document_map)
 * @param per_file whether every input file is one document (-docs-per-file)
 * @param data the sequences (records) of the input
 * @param files the input files, in the order in which they are concatenated
 * @param file_num_sequences [0..files.size()-1] the number of records of each file (may be empty for one file)
 */
inline document_map input_document_map(bool per_file, const fasta_sequence_data& data,
    const std::vector<std::string>& files, const std::vector<uint64_t>& file_num_sequences)
{
    return per_file ? files_document_map(data, files, file_num_sequences) : records_document_map(data);
}

/**
 * @brief prints the option -docs-per-file of the build modes
 * @param h the help printer
 * @param uses what uses the documents (the end of the description)
 */
inline void print_documents_per_file_option(help_printer& h, const std::string& uses)
{
    h.option("-docs-per-file", "", "in the FASTA mode: every input file is one document, named by its path, instead of "
        "every record; " + uses);
}

/**
 * @brief returns the documents of the queries: those stored with the index (see -docs-per-file), else one document per
 *        record of its FASTA input
 * @param stored the documents stored with the index (empty: none)
 * @param data the sequences (records) of the input of the index
 * @param path_index_file the path of the index file (in error messages)
 * @param owned where the documents of the records are stored
 * @return the documents
 * @throws std::runtime_error if the index stores no documents and was not built from a FASTA file
 */
inline const document_structures& query_documents(const document_structures& stored, const fasta_sequence_data& data,
    const std::string& path_index_file, document_structures& owned)
{
    if (!stored.empty()) return stored;
    if (!data.has_sequences())
        throw std::runtime_error(path_index_file + " has no documents: it was not built from a FASTA file");
    owned = document_structures(records_document_map(data));
    return owned;
}

/**
 * @brief appends the names of documents, separated by commas
 * @tparam appender_t type of out (an output stream or string_appender)
 * @tparam documents_t type of a range of document numbers
 * @param out where the names are appended
 * @param map the documents of the text
 * @param documents the numbers of the documents
 */
template <typename appender_t, typename documents_t>
void append_document_names(appender_t& out, const document_map& map, const documents_t& documents)
{
    bool first = true;

    for (const auto document : documents) {
        if (!first) out << ',';
        out << map.name(document);
        first = false;
    }
}

#endif // MOVE_R_MOVE_R_DOCUMENTS_DOCUMENTS_CLI_HPP
