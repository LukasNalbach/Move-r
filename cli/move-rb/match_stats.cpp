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
 * @file match_stats.cpp
 * @brief the mode match-stats of move-rb
 */

#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include <move_r/mems/mems.hpp>
#include <misc/cli_help.hpp>
#include <cli/index_cli.hpp>
#include <misc/memory.hpp>
#include <cli/move_rb_cli.hpp>
#include <cli/parallel_patterns.hpp>
#include <cli/pattern_reader.hpp>
#include <cli/query_cli.hpp>
#include <move_rb/move_rb.hpp>

#include "modes.hpp"

namespace {

/** @brief the options of move-rb match-stats */
struct match_stats_cli_t {
    query_options_t options; // -p, -o, -m, -batch-size, -revcompl
    std::string path_index_file;
    std::string path_patterns_file;
    std::ofstream output_file; // -o
} cli;

/**
 * @brief prints the help of move-rb match-stats
 * @param out the stream to print to
 */
void print_help(std::ostream& out)
{
    help_printer h(out);
    h.intro("move-rb match-stats: computes the matching statistics of patterns P, MS[i] = the length of the longest "
        "substring of P ending at P[i] that occurs in the text, and the number of occurrences of this substring.",
        "move-rb match-stats [options] <index_file> <patterns_file>");
    h.group("arguments");
    h.option("<index_file>", "", "an index built with move-rb build");
    h.option("<patterns_file>", "", patterns_file_help);
    h.group("input");
    print_reverse_complement_patterns_option(h);
    h.group("output");
    h.option("-o <file>", "a path", "write one line \"<name>\\t<pos>\\t<length>\\t<occurrences>\" per position i of a "
        "pattern, where <pos> = i - MS[i] + 1 is the position of the match in the pattern and <length> = MS[i]");
    h.group("execution");
    h.option_threads();
    print_interleaved_option(h);
    h.group("measurement");
    h.option_measurement();
}

/**
 * @brief reads an option of move-rb match-stats
 * @param args the arguments, positioned after the option
 * @param option the option
 * @throws usage_error if the option is unknown or its value is invalid
 */
void read_option(cli_arguments& args, const std::string& option)
{
    if (!read_query_option(args, option, cli.options,
        _option_threads | _option_output | _option_measurement | _option_interleaved | _option_reverse_complements))
        throw unknown_option(option);
}

/**
 * @brief computes the matching statistics of all patterns and prints the summary
 * @tparam support the locate support of the index
 * @param index the index
 * @param reader the reader of the patterns
 */
template <move_r_support support>
void run_queries(const move_rb<support>& index, pattern_reader& reader)
{
    using index_t = move_rb<support>;
    const uint64_t threads = cli.options.threads;
    const uint64_t num_interleaved = cli.options.num_interleaved;

    const uint64_t baseline_alloc = malloc_count_current();
    malloc_count_reset_peak();

    // the counters and buffers of a thread
    struct alignas(cache_line_bytes) thread_state_t {
        uint64_t num_nonzero = 0; // the number of values MS[i] > 0
        uint64_t sum_lengths = 0; // the sum of the values MS[i]
        uint64_t num_occurrences = 0; // the number of occurrences summed over the matches
        uint64_t checksum = 0;
        uint64_t time_query = 0;
        std::vector<std::string_view> sequences; // [0..c-1] pattern j of the current chunk of c patterns
    };

    std::vector<thread_state_t> states(threads);
    pattern_processing_t processing { .threads = threads, .num_interleaved = num_interleaved,
        .reverse_complements = cli.options.reverse_complements, .upper_case = index.seq_data().has_sequences(),
        .outputs = { cli.output_file.is_open() ? &cli.output_file : nullptr } };

    const pattern_totals_t totals = process_patterns(reader, processing,
        [&](const pattern_chunk& chunk, uint64_t thread) {
            thread_state_t& st = states[thread];
            st.sequences.clear();
            for (uint64_t j = 0; j < chunk.size(); j++) st.sequences.emplace_back(chunk.pattern(j).seq);

            // reports MS[i] = len of pattern P_j with its number of occurrences count; the match is
            // P_j[i - len + 1..i]
            auto report_value = [&](uint64_t j, uint64_t i, uint64_t len, uint64_t count, const auto*) {
                const uint64_t pos = i + 1 - len;
                st.num_nonzero += len != 0;
                st.sum_lengths += len;
                st.num_occurrences += count;
                st.checksum ^= len + (count << (pos & 7));

                if (cli.output_file.is_open()) {
                    string_appender out(chunk.out(j));
                    out << chunk.pattern(j).name << '\t' << pos << '\t' << len << '\t' << count << '\n';
                }
            };

            auto start = now();
            report_long_mems<COUNT>(index, st.sequences, 1, [](uint64_t, uint64_t, uint64_t, auto&) {},
                [](uint64_t) {}, num_interleaved, no_kmer_table<index_t>, report_value);
            st.time_query += time_diff_ns(start, now());
        });

    const uint64_t num_patterns = totals.patterns;
    const uint64_t num_symbols = totals.symbols; // the number of values MS[i]
    const uint64_t pattern_length = num_patterns == 0 ? 0 : num_symbols / num_patterns;
    uint64_t num_nonzero = 0;
    uint64_t sum_lengths = 0;
    uint64_t num_occurrences = 0;
    uint64_t checksum = 0;
    uint64_t time_query = 0;

    for (const thread_state_t& st : states) {
        num_nonzero += st.num_nonzero;
        sum_lengths += st.sum_lengths;
        num_occurrences += st.num_occurrences;
        checksum ^= st.checksum;
        time_query += st.time_query;
    }

    print_query_summary(totals, threads, query_summary_t {
        .results = {
            "matching statistics: " + format_number(num_symbols) + " values (" + format_number(num_nonzero)
                + " nonzero), sum " + format_number(sum_lengths) + " symbols (average "
                + format_ratio(num_symbols == 0 ? 0.0 : double(sum_lengths) / double(num_symbols)) + ")",
            format_count_line("occurrences of the matches", num_occurrences, num_patterns) }, .time_query = time_query,
        .additional_memory = is_malloc_count_linked ? malloc_count_peak() - baseline_alloc : 0 });

    if (cli.options.measurement_file.is_open()) {
        result_line line(cli.options.measurement_file);
        line("algo", "match_stats_move_rb")
            ("text", cli.options.text_name)
            ("n", index.forward_index().input_size())
            ("pattern_length", pattern_length)
            ("num_patterns", num_patterns)
            ("num_statistics", num_symbols)
            ("num_nonempty", num_nonzero)
            ("total_length", sum_lengths)
            ("total_occurrences", num_occurrences)
            ("num_in_flight", num_interleaved)
            ("num_threads", threads)
            ("time_query", time_query)
            ("time_wall", totals.time_wall)
            ("checksum", checksum);
        index.log_data_structure_sizes(cli.options.measurement_file);
    }
}

} // namespace

int move_rb_match_stats(int argc, char** argv)
{
    return run_cli(argc, argv, print_help, [&] {
        cli_arguments args(argc, argv);
        while (args.at_option()) read_option(args, args.next());
        if (args.remaining() != 2) throw usage_error("expected <index_file> and <patterns_file>");
        cli.path_index_file = args.next();
        cli.path_patterns_file = args.next();
        set_default_query_threads(cli.options);
        direct_ifstream index_file(cli.path_index_file);
        require_readable(index_file, cli.path_index_file);
        pattern_reader reader(cli.path_patterns_file);
        require_readable(reader, cli.path_patterns_file);

        if (!cli.options.path_output_file.empty()) {
            cli.output_file.open(cli.options.path_output_file);
            require_created(cli.output_file, cli.options.path_output_file);
        }

        const move_r_support index_support = read_move_rb_support(index_file);

        const bool known = dispatch_move_rb_index(index_support, [&]<move_r_support support>() {
            using index_t = move_rb<support>;
            index_t index;
            load_index_with_progress(index, index_file, "move-rb");
            index_file.close();
            drop_from_page_cache(cli.path_index_file, true);
            run_queries(index, reader);
        });

        if (!known) throw std::runtime_error(cli.path_index_file + " is not an index built with move-rb build");
        close_output_file(cli.output_file, cli.options.path_output_file);
    });
}
