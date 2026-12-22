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
 * @file mems_cli.hpp
 * @brief the mode mems of move-r and move-rb: its options, their help and the reports of the matches of a patterns
 *        file
 */

#ifndef MOVE_R_MOVE_R_MEMS_MEMS_CLI_HPP
#define MOVE_R_MOVE_R_MEMS_MEMS_CLI_HPP

#include <algorithm>
#include <cstdint>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

#include <ips2ra.hpp>

#include <move_r/documents/documents.hpp>
#include <move_r/mems/mems.hpp>
#include <misc/cli_help.hpp>
#include <move_r/documents/documents_cli.hpp>
#include <cli/index_cli.hpp>
#include <misc/memory.hpp>
#include <cli/parallel_patterns.hpp>
#include <cli/pattern_reader.hpp>
#include <cli/query_cli.hpp>

// ############################# OPTIONS #############################

// the types of matches that are reported (see move_r/mems/mems.hpp)
enum class match_type_t { mems, mums };

// what is reported about the documents of the matches (-docs or -docs-counts)
enum class document_report_t { none, count, list };

/** @brief the options of the mode mems */
struct mems_cli_t {
    match_type_t match_type = match_type_t::mems; // -type
    uint64_t min_length = 1; // -min-length: the minimum length of a reported match
    uint64_t min_occ = 1; // -min-occ: the minimum number of occurrences of a match (k-MEMs)
    bool unique_in_text = false; // -unique-in-text: a MUM must be unique only in the text
    bool locate_all = false; // -locate: the occurrences of every match are located (else only counted)
    document_report_t document_report = document_report_t::none; // -docs or -docs-counts
};

// the files and the names of the mems queries of a patterns file
struct mems_query_run_t {
    query_options_t& options; // -p, -o, -m, -batch-size, -revcompl
    std::ofstream& output_file; // -o
    const std::string& path_index_file;
    const std::string& path_patterns_file;
    std::string built_with; // the build mode of the index, e.g. "move-rb build"
    std::string measurement_name; // the name of the index in the measurement file (algo = <mems|mums>_<name>)
    uint64_t num_interleaved = 1; // the number of patterns a thread searches at the same time
};

// returns the name of the matches in the RESULT line, "mems" or "mums"
inline std::string_view match_type_name(match_type_t type)
{
    return type == match_type_t::mums ? "mums" : "mems";
}

// returns the name of a document report in the RESULT line
inline std::string_view document_report_name(document_report_t report);

// ############################# HELP #############################

/**
 * @brief prints the options -type, -min-length, -min-occ, -unique-in-text, -locate, -docs and -docs-counts
 * @param h the help printer
 * @param tool the name of the tool, e.g. move-rb
 */
inline void print_mems_options(help_printer& h, const std::string& tool);

/**
 * @brief prints the option -o of the mode mems
 * @param h the help printer
 */
inline void print_mems_output_option(help_printer& h)
{
    h.option("-o <file>", "a path", "write one line \"<name>\\t<pos>\\t<length>\\t<occurrences>\" per match, where "
        "<pos> is the position of the match in the pattern, followed by the number of documents (-docs-counts) or the "
        "number of documents and their names (-docs) and the occurrences in ascending order (-locate)");
}

// ############################# READING THE OPTIONS #############################

/**
 * @brief reads an option of the mode mems
 * @param args the arguments, positioned after the option
 * @param option the option
 * @param mems the options of the mode mems
 * @return whether option is one of them
 * @throws usage_error if the value of the option is invalid
 */
inline bool read_mems_option(cli_arguments& args, const std::string& option, mems_cli_t& mems);

/**
 * @brief checks that the options of the mode mems fit together
 * @param mems the options of the mode mems
 * @throws usage_error if they do not
 */
inline void check_mems_options(const mems_cli_t& mems)
{
    if (mems.unique_in_text && mems.match_type != match_type_t::mums) throw usage_error("-unique-in-text needs -type mums");
}

// ############################# QUERIES #############################

/**
 * @brief returns the documents of the queries with -docs or -docs-counts (see query_documents); empty without these
 *        options
 * @tparam index_t type of the index (a move_r or a move_rb)
 * @param mems the options of the mode mems
 * @param index the index
 * @param run the files and the names of the queries
 * @param owned where the documents of the records are stored
 */
template <typename index_t>
const document_structures& mems_documents(const mems_cli_t& mems, const index_t& index, const mems_query_run_t& run,
    document_structures& owned);

/**
 * @brief returns the length of the text of an index
 * @tparam index_t type of the index (a move_r or a move_rb)
 * @param index the index
 */
template <typename index_t>
uint64_t mems_text_length(const index_t& index);

/**
 * @brief returns whether the occurrences of the matches are located: with -locate, -docs and -docs-counts (the
 *        documents of a match are those of its located occurrences)
 * @param mems the options of the mode mems
 */
inline bool mems_locate_occurrences(const mems_cli_t& mems)
{
    return mems.locate_all || mems.document_report != document_report_t::none;
}

/**
 * @brief reports the matches of the patterns of the patterns file, writes them and prints the summary
 * @tparam query_support LOCATE if the occurrences of the matches are located (see mems_locate_occurrences), else COUNT
 * @tparam index_t type of the index (a move_r or a move_rb)
 * @tparam search_fnc_t type of search
 * @tparam locate_fnc_t type of locate
 * @tparam log_sizes_fnc_t type of log_sizes
 * @param index the index
 * @param docs the documents of the text (see mems_documents)
 * @param mems the options of the mode mems
 * @param run the files and the names of the queries
 * @param search called as search(patterns, report, done) for the patterns of a chunk (patterns[j] = pattern P_j); it
 *        calls report(j, pos, len, ctx) for every match P_j[pos..pos+len-1] of length at least mems.min_length that
 *        occurs at least mems.min_occ times and cannot be extended in either direction, in increasing order of the
 *        positions, with a search context ctx of the match, and done(j) after the last match of P_j
 * @param locate called as locate(ctx, occ) with query_support == LOCATE; sets occ (a std::vector<uint48_t>) to the
 *        text positions of the occurrences of the match of the search context ctx
 * @param log_sizes called as log_sizes(measurement_file) to append the sizes of the data structures to the measurement
 *        line
 */
template <query_support_t query_support, typename index_t, typename search_fnc_t, typename locate_fnc_t,
    typename log_sizes_fnc_t>
void run_mems_queries(const index_t& index, const document_structures& docs, const mems_cli_t& mems,
    const mems_query_run_t& run, search_fnc_t search, locate_fnc_t locate, log_sizes_fnc_t log_sizes);

#include <move_r/mems/mems_cli.tpp>

#endif // MOVE_R_MOVE_R_MEMS_MEMS_CLI_HPP
