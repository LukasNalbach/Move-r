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
 * @file query_command_cli.tpp
 * @brief reading and running the queries of a command (see query_command_cli.hpp)
 */

#ifndef MOVE_R_CLI_QUERY_COMMAND_CLI_TPP
#define MOVE_R_CLI_QUERY_COMMAND_CLI_TPP

#include <cli/query_command_cli.hpp>

template <typename query_t>
template <typename read_option_fnc_t>
query_command_t<query_t>::query_command_t(const std::string& tool, int argc, char** argv, read_option_fnc_t read_option)
{
    const std::vector<std::string> arguments(argv + 1, argv + argc);
    argument_list list(arguments);
    cli_arguments args = list.reader();
    std::vector<std::string> common; // the options (with their values) that apply to every query
    std::string common_line = tool + ' ' + argv[0]; // the command line up to the index file, without -queries
    std::string path_queries_file;
    query_t unused; // checks the options in common also without a query

    auto read_query_option = [&](cli_arguments& option_args, const std::string& option, query_t& query) {
        if (option == "-o") query.path_output_file = option_args.value(option);
        else read_option(option_args, option, query);
    };

    while (args.at_option()) {
        const auto beg = arguments.end() - args.remaining();
        const std::string option = args.next();
        if (option == "-queries") { path_queries_file = args.value(option); continue; }

        if (!::read_query_option(args, option, options, _option_threads | _option_measurement)) {
            read_query_option(args, option, unused);
            options_given.emplace_back(option);
            common.insert(common.end(), beg, arguments.end() - args.remaining());
        }

        for (auto it = beg; it != arguments.end() - args.remaining(); it++) common_line += ' ' + *it;
    }

    if (args.empty()) throw usage_error("expected <index_file>");
    path_index_file = args.next();
    common_line += ' ' + path_index_file;

    // reads the next query of some arguments
    auto read_query = [&](cli_arguments& query_args, const std::vector<std::string>& words) {
        query_t& query = queries.emplace_back();
        argument_list common_list(common);
        cli_arguments common_args = common_list.reader();
        while (!common_args.empty()) read_query_option(common_args, common_args.next(), query);
        auto it = words.end() - query_args.remaining();
        while (query_args.at_option()) read_query_option(query_args, query_args.next(), query);
        if (query_args.empty()) throw usage_error("a query must end with its <patterns_file>");
        query.path_patterns_file = query_args.next();
        for (; it != words.end() - query_args.remaining(); it++) query.arguments += (query.arguments.empty() ? "" : " ") + *it;
        query.command_line = common_line + ' ' + query.arguments;

        // the patterns file is not opened yet, since it can be a pipe
        if (query.path_patterns_file != "-" && !std::filesystem::exists(query.path_patterns_file))
            throw std::runtime_error("cannot read " + query.path_patterns_file);
    };

    while (!args.empty()) read_query(args, arguments);
    if (path_queries_file.empty()) return;
    std::ifstream queries_file(path_queries_file);
    require_readable(queries_file, path_queries_file);
    std::string line;

    for (uint64_t line_number = 1; std::getline(queries_file, line); line_number++) {
        const std::vector<std::string> words = words_of(line);
        if (words.empty() || words[0].starts_with('#')) continue;
        argument_list line_list(words);
        cli_arguments line_args = line_list.reader();

        try {
            read_query(line_args, words);
            if (!line_args.empty()) throw usage_error("a line has one query, which ends with its <patterns_file>");
        } catch (const usage_error& error) {
            throw usage_error(path_queries_file + ", line " + std::to_string(line_number) + ": " + error.what());
        }
    }

    if (queries.empty()) throw usage_error(path_queries_file + " contains no queries");
}

template <typename query_t, typename paths_fnc_t>
void open_output_files(std::deque<query_t>& queries, paths_fnc_t paths_of)
{
    std::set<std::string> distinct;

    for (const query_t& query : queries) {
        std::vector<std::string> paths = paths_of(query);
        paths.emplace_back(query.path_output_file);

        for (const std::string& path : paths) {
            // several outputs can be written to a device, e.g. /dev/null
            if (path.empty() || (std::filesystem::exists(path) && !std::filesystem::is_regular_file(path))) continue;
            if (!distinct.insert(path).second) throw usage_error("two outputs are written to " + path);
        }
    }

    for (query_t& query : queries) open_output_file(query.output_file, query.path_output_file);
}

template <typename query_t, typename run_fnc_t>
void run_each_query(std::deque<query_t>& queries, run_fnc_t run)
{
    for (uint64_t i = 0; i < queries.size(); i++) {
        if (queries.size() > 1) {
            std::cout << "\nquery " << format_number(i + 1) << " of " << format_number(queries.size()) << ": " << queries[i].arguments << std::endl;
        }

        std::packaged_task<void()> task([&] {
            run(queries[i]);
            close_output_file(queries[i].output_file, queries[i].path_output_file);
            omp_pause_resource_all(omp_pause_hard); // ends the threads that the query has started
        });

        std::future<void> result = task.get_future();
        platform::thread(std::move(task)).join();
        result.get();
    }
}

#endif // MOVE_R_CLI_QUERY_COMMAND_CLI_TPP
