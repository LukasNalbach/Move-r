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
 * @file query_command_cli.hpp
 * @brief the command line of the query modes that answer several queries with one loaded index (count and locate of move-rb)
 */

#ifndef MOVE_R_CLI_QUERY_COMMAND_CLI_HPP
#define MOVE_R_CLI_QUERY_COMMAND_CLI_HPP

#include <cstdint>
#include <deque>
#include <filesystem>
#include <fstream>
#include <future>
#include <iomanip>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <omp.h>

#include <cli/index_cli.hpp>
#include <cli/query_cli.hpp>
#include <misc/cli_help.hpp>
#include <misc/files.hpp>
#include <misc/platform.hpp>

/** @brief what every query of a command has; the query types of the modes are derived from it */
struct command_query_t {
    std::string path_patterns_file; // <patterns_file>
    std::string path_output_file; // -o
    std::ofstream output_file; // -o
    std::string arguments; // its own options and its patterns file, separated by spaces
    std::string command_line; // the command line with this query only (for the program line of a SAM or BAM file)
};

/**
 * @brief the command line [options] <index_file> [[options] <patterns_file>]... of a query mode: a query consists of options and ends with
 *        its patterns file; the options before the index file apply to every query
 * @tparam query_t the type of a query, derived from command_query_t
 */
template <typename query_t>
struct query_command_t {
    query_options_t options; // -p, -m
    std::string path_index_file; // <index_file>
    std::deque<query_t> queries; // empty: the queries are read from stdin
    std::vector<std::string> options_given; // the options before the index file that apply to the queries

    /**
     * @brief reads the command line
     * @tparam read_option_fnc_t type of the function read_option
     * @param tool the name of the tool, e.g. "move-rb"
     * @param argc the number of command-line arguments
     * @param argv the command-line arguments; argv[0] is the name of the mode
     * @param read_option read_option(args, option, query) reads an option of a query other than -o; it throws usage_error if the option is
     *        unknown or if its value is invalid
     * @throws usage_error if the arguments are invalid; std::runtime_error if the file of -queries or a patterns file does not exist
     */
    template <typename read_option_fnc_t>
    query_command_t(const std::string& tool, int argc, char** argv, read_option_fnc_t read_option);

    // returns the options that are ignored if the queries are read from stdin, separated by commas
    std::string ignored_options() const
    {
        std::string options;
        for (const std::string& option : options_given) options += (options.empty() ? "" : ", ") + option;
        return options;
    }
};

// arguments that are not those of the program, e.g. the words of a line
class argument_list {
protected:
    std::vector<std::string> _arguments; // _arguments[0] is not read (see cli_arguments)
    std::vector<char*> _pointers;

public:
    explicit argument_list(const std::vector<std::string>& arguments) : _arguments(arguments)
    {
        _arguments.insert(_arguments.begin(), "");
        for (std::string& argument : _arguments) _pointers.emplace_back(argument.data());
    }

    argument_list(const argument_list&) = delete;
    argument_list& operator=(const argument_list&) = delete;

    // returns the reader of the arguments; it is valid as long as the list exists
    cli_arguments reader() { return cli_arguments(int(_pointers.size()), _pointers.data()); }
};

// returns the words of a line, which are separated by whitespace; a word in double quotes can contain whitespace
inline std::vector<std::string> words_of(const std::string& line)
{
    std::istringstream in(line);
    std::vector<std::string> words;
    std::string word;
    while (in >> std::quoted(word)) words.emplace_back(word);
    return words;
}

/**
 * @brief prints how several queries are given (see query_command_t)
 * @param h the help printer
 * @param index_file the name of the index file, e.g. "index file"
 */
inline void print_several_queries_text(help_printer& h, const std::string& index_file)
{
    h.text("Several queries can follow the " + index_file + ", which is loaded only once. Each query consists of options and ends with its "
        "patterns file. The options before the " + index_file + " apply to all queries; -queries, -p and -m can only be given there.");
}

/**
 * @brief prints the option -queries <file> (see query_command_t)
 * @param h the help printer
 */
inline void print_queries_option(help_printer& h)
{
    h.option("-queries <file>", "a path", "also answer the queries of this file, one per line in the form [options] <patterns_file>; empty "
        "lines and lines starting with '#' are skipped, and an argument with spaces is written in double quotes");
}

/**
 * @brief opens the files of -o, after it has checked that no two outputs of the queries are written to the same file
 * @tparam query_t the type of a query, derived from command_query_t
 * @tparam paths_fnc_t type of the function paths_of
 * @param queries the queries
 * @param paths_of paths_of(query) returns the paths of the other output files of a query; empty paths are ignored
 * @throws usage_error if two outputs are written to the same file; std::runtime_error if a file cannot be created
 */
template <typename query_t, typename paths_fnc_t>
void open_output_files(std::deque<query_t>& queries, paths_fnc_t paths_of);

/**
 * @brief runs queries one after the other and closes their files of -o; each query runs on new threads, so that it does not use memory
 *        that an earlier query has allocated for its threads
 * @tparam query_t the type of a query, derived from command_query_t
 * @tparam run_fnc_t type of the function run
 * @param queries the queries; if there are several, each is printed before it is run
 * @param run run(query) runs a query
 */
template <typename query_t, typename run_fnc_t>
void run_each_query(std::deque<query_t>& queries, run_fnc_t run);

#include "query_command_cli.tpp"

#endif // MOVE_R_CLI_QUERY_COMMAND_CLI_HPP
