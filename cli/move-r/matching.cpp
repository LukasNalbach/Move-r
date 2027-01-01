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
 * @file matching.cpp
 * @brief the modes mems and match-stats of move-r (see move_r/mems/matching_statistics.hpp)
 */

#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include <move_r/mems/matching_statistics.hpp>
#include <move_r/mems/mems_cli.hpp>
#include <misc/cli_help.hpp>
#include <misc/files.hpp>
#include <cli/index_cli.hpp>
#include <cli/move_r_cli.hpp>
#include <misc/memory.hpp>
#include <cli/parallel_patterns.hpp>
#include <cli/pattern_reader.hpp>
#include <cli/query_cli.hpp>
#include <move_r/move_r.hpp>

#include "modes.hpp"

namespace {

/** @brief the options and files of move-r mems and move-r match-stats */
struct matching_cli_t {
    bool mems = false; // true <=> move-r mems
    mems_cli_t matches;
    query_options_t options; // -p, -o, -m, -batch-size, -revcompl
    std::string path_index_file;
    std::string path_patterns_file;
    direct_ifstream index_file;
    std::ofstream output_file;
} cli;

/**
 * @brief prints the help of move-r mems or move-r match-stats (cli.mems)
 * @param out the stream to print to
 */
void print_help(std::ostream& out)
{
    help_printer h(out);

    if (cli.mems) {
        h.intro("move-r mems: computes the maximal exact matches (MEMs) of patterns with the text, i.e., the "
            "substrings of a pattern that occur in the text and cannot be extended in either direction.",
            "move-r mems [options] <index_file> <patterns_file>");
    } else {
        h.intro("move-r match-stats: computes the matching statistics MS of patterns P[0..m-1]: MS[i] = the length of "
            "the longest prefix of P[i..m-1] that occurs in the text.",
            "move-r match-stats [options] <index_file> <patterns_file>");
    }

    h.group("arguments");
    h.option("<index_file>", "", std::string("an index built with move-r build and a support ending in -lcp")
        + (cli.mems ? " (-locate, -docs and -docs-counts: locate-move-lcp or locate-rlzsa-lcp)" : ""));
    h.option("<patterns_file>", "", patterns_file_help);
    h.group("input");
    print_reverse_complement_patterns_option(h);

    if (cli.mems) {
        h.group("what is computed");
        print_mems_options(h, "move-r");
        h.text("Without -type mums, -min-occ, -locate, -docs and -docs-counts, the MEMs are read off the matching "
            "statistics; otherwise, the suffix array interval of each MEM is computed with a backward search over the "
            "MEM.");
    }

    h.group("output");

    if (cli.mems) {
        h.option("-o <file>", "a path", "write one line \"<name>\\t<position>\\t<length>\" per match; with -type "
            "mums, -min-occ, -locate, -docs or -docs-counts, one line "
            "\"<name>\\t<position>\\t<length>\\t<occurrences>\" per match instead, followed by the number of "
            "documents (-docs-counts), the number of documents and their names (-docs) and the occurrences in "
            "ascending order (-locate)");
    } else {
        h.option("-o <file>", "a path", "write one line \"<name>\\t<MS[0]> <MS[1]> ...\" per pattern");
    }

    h.group("execution");
    h.option_threads();
    print_interleaved_option(h);
    h.group("measurement");
    h.option_measurement();
}

// returns whether the MEMs need their suffix array intervals (-type mums, -min-occ, -locate, -docs, -docs-counts)
bool needs_mem_intervals()
{
    return cli.matches.match_type == match_type_t::mums || cli.matches.min_occ > 1 || cli.matches.locate_all
        || cli.matches.document_report != document_report_t::none;
}

/**
 * @brief computes the MEMs with their suffix array intervals (see needs_mem_intervals), writes them and prints the
 *        summary (see run_mems_queries)
 * @tparam support a support with LCP minima
 * @param index the index
 */
template <move_r_support support>
void run_mem_interval_queries(const move_r<support>& index)
{
    using index_t = move_r<support>;
    using computation_t = move_r_matching_statistics<index_t>;
    const computation_t computation(index);
    mems_query_run_t run { .options = cli.options, .output_file = cli.output_file,
        .path_index_file = cli.path_index_file, .path_patterns_file = cli.path_patterns_file,
        .built_with = "move-r build", .measurement_name = "move_r_" + std::string(move_r_support_name(support)),
        .num_interleaved = cli.options.num_interleaved };
    document_structures owned; // the documents of the records, if the index stores none
    const document_structures& docs = mems_documents(cli.matches, index, run, owned);
    // true <=> the occurrences of the matches are located (the documents of a match are those of its occurrences)
    const bool locating = mems_locate_occurrences(cli.matches);

    if (locating && !index_t::supports_multiple_locate) {
        throw std::runtime_error(cli.path_index_file + " cannot locate (it was built with -s count-lcp): -locate, "
            "-docs and -docs-counts need -s locate-move-lcp or locate-rlzsa-lcp");
    }

    // a match P[pos..pos+len-1] of a pattern P with its suffix array interval [b, e]
    struct match_context_t {
        std::string_view match;
        uint64_t b;
        uint64_t e;
        uint64_t num_occ() const { return e - b + 1; }
        std::pair<uint64_t, uint64_t> forward_sa_interval() const { return { b, e }; }
    };

    // the buffers of a thread
    struct thread_buffers_t {
        no_init_vector<uint64_t> ms; // the matching statistics of the patterns of the chunk, concatenated
        no_init_vector<uint64_t> offsets; // offsets[j] = the start of the matching statistics of pattern j in ms
        std::vector<typename computation_t::mem_interval_t> matches;
    };

    // reports the matches of all patterns with the given query support
    auto report_matches = [&]<query_support_t query_support>() {
        run_mems_queries<query_support>(index, docs, cli.matches, run,
            [&](const std::vector<std::string_view>& patterns, auto& report, auto& done) {
                thread_local thread_buffers_t buf;
                computation.compute(patterns, buf.ms, buf.offsets, cli.options.num_interleaved);

                for (uint64_t j = 0; j < patterns.size(); j++) {
                    computation.mem_intervals(patterns[j], buf.ms.data() + buf.offsets[j], cli.matches.min_length,
                        cli.matches.min_occ, buf.matches);

                    for (const auto& match : buf.matches) {
                        report(j, match.position, match.length, match_context_t {
                            .match = patterns[j].substr(match.position, match.length), .b = match.b, .e = match.e });
                    }

                    done(j);
                }
            },
            [&](const match_context_t& ctx, std::vector<uint48_t>& occ) {
                if constexpr (index_t::supports_multiple_locate) {
                    if constexpr (query_support == LOCATE) occ = index.locate(ctx.match);
                }
            },
            [&](std::ostream& out) { index.log_data_structure_sizes(out); });
    };

    if (!locating) {
        report_matches.template operator()<COUNT>();
    } else if constexpr (index_t::supports_multiple_locate) {
        report_matches.template operator()<LOCATE>();
    }
}

/**
 * @brief computes the MEMs or the matching statistics of the patterns of the patterns file, writes them and prints
 *        the summary
 * @tparam support a support with LCP minima
 * @param index the index
 */
template <move_r_support support>
void run_queries(const move_r<support>& index)
{
    using index_t = move_r<support>;
    pattern_reader reader(cli.path_patterns_file);
    require_readable(reader, cli.path_patterns_file);
    const move_r_matching_statistics<index_t> computation(index);
    const uint64_t num_interleaved = cli.options.num_interleaved;

    // the counters and buffers of a thread
    struct alignas(cache_line_bytes) thread_state_t {
        uint64_t num_mems = 0;
        uint64_t sum = 0; // the sum of the lengths of the MEMs (mems) or of the matching statistics (match-stats)
        uint64_t time_query = 0;
        // [0..chunk.size()-1]: views[j] = pattern j of the current chunk
        std::vector<std::string_view> views;
        // matching statistics of all patterns of the chunk, concatenated; ms[offsets[j] + i] = MS[i] of pattern j
        no_init_vector<uint64_t> ms;
        // [0..chunk.size()]: offsets[j] = start of the values of pattern j in ms; offsets[chunk.size()] = ms.size()
        no_init_vector<uint64_t> offsets;
        no_init_vector<uint64_t> cur_ms; // (-batch-size 1) the matching statistics of the current pattern
    };

    std::vector<thread_state_t> states(cli.options.threads);
    pattern_processing_t processing { .threads = cli.options.threads, .num_interleaved = num_interleaved,
        .reverse_complements = cli.options.reverse_complements, .upper_case = index.seq_data().has_sequences(),
        .outputs = { cli.output_file.is_open() ? &cli.output_file : nullptr } };

    const pattern_totals_t totals = process_patterns(reader, processing, [&](const pattern_chunk& chunk, uint64_t thread) {
        thread_state_t& st = states[thread];
        st.views.clear();
        for (uint64_t j = 0; j < chunk.size(); j++) st.views.emplace_back(chunk.pattern(j).seq);
        auto start = now();

        if (num_interleaved == 1) {
            st.ms.clear();
            st.offsets.assign(1, 0);

            for (const std::string_view& view : st.views) {
                computation.compute(view, st.cur_ms);
                st.ms.insert(st.ms.end(), st.cur_ms.begin(), st.cur_ms.end());
                st.offsets.push_back(st.ms.size());
            }
        } else {
            computation.compute(st.views, st.ms, st.offsets, num_interleaved);
        }

        st.time_query += time_diff_ns(start, now());

        for (uint64_t j = 0; j < chunk.size(); j++) {
            const uint64_t* ms_j = st.ms.data() + st.offsets[j];
            const uint64_t m = st.offsets[j + 1] - st.offsets[j];
            const std::string& name = chunk.pattern(j).name;
            string_appender line(chunk.out(j));

            if (cli.mems) {
                computation.for_each_mem(ms_j, m, cli.matches.min_length, [&](uint64_t i, uint64_t length) {
                    st.num_mems++;
                    st.sum += length;
                    if (!cli.output_file.is_open()) return;
                    line << name << '\t' << i << '\t' << length << '\n';
                });
            } else {
                for (uint64_t i = 0; i < m; i++) st.sum += ms_j[i];
                if (!cli.output_file.is_open()) continue;
                line << name << '\t';
                for (uint64_t i = 0; i < m; i++) line << (i == 0 ? "" : " ") << ms_j[i];
                line << '\n';
            }
        }
    });

    const uint64_t num_patterns = totals.patterns;
    const uint64_t num_symbols = totals.symbols;
    uint64_t num_mems = 0;
    uint64_t sum = 0;
    uint64_t time_query = 0;

    for (const thread_state_t& st : states) {
        num_mems += st.num_mems;
        sum += st.sum;
        time_query += st.time_query;
    }

    const std::string result = cli.mems
        ? format_count_line("MEMs", num_mems, num_patterns, "sum of the lengths " + format_number(sum) + " symbols")
        : "sum of the matching statistics: " + format_number(sum) + " (average "
            + format_ratio(num_symbols == 0 ? 0.0 : double(sum) / double(num_symbols)) + " symbols)";
    print_query_summary(totals, cli.options.threads, { .results = { result }, .time_query = time_query });
    direct_ofstream& measurement_file = cli.options.measurement_file;

    if (measurement_file.is_open()) {
        {
            result_line line(measurement_file);
            line("algo", std::string(cli.mems ? "mems" : "match_stats") + "_move_r_" + std::string(move_r_support_name(support)))
                ("text", cli.options.text_name)
                ("n", index.input_size())
                ("num_patterns", num_patterns)
                ("num_symbols", num_symbols)
                ("batch", num_interleaved)
                ("num_threads", cli.options.threads)
                ("time_query", time_query)
                ("time_wall", totals.time_wall)
                ("sum", sum);
            if (cli.mems) line("min_length", cli.matches.min_length)("num_mems", num_mems);

            index.log_data_structure_sizes(measurement_file);
        }

        measurement_file.close();
    }
}

/**
 * @brief runs move-r mems or move-r match-stats
 * @param argc the number of command-line arguments
 * @param argv the command-line arguments
 * @param mems true <=> move-r mems
 * @return the exit code
 */
int run_matching(int argc, char** argv, bool mems)
{
    cli.mems = mems;

    return run_cli(argc, argv, print_help, [&] {
        cli_arguments args(argc, argv);

        while (args.at_option()) {
            const std::string s = args.next();

            if (read_query_option(args, s, cli.options, _option_threads | _option_output | _option_measurement
                    | _option_interleaved | _option_reverse_complements)) continue;

            if (mems && read_mems_option(args, s, cli.matches)) continue;
            throw unknown_option(s);
        }

        check_mems_options(cli.matches);
        if (cli.matches.match_type == match_type_t::mums && cli.matches.min_occ > 1)
            throw usage_error("-type mums needs -min-occ 1");
        if (args.remaining() != 2) throw usage_error("expected <index_file> and <patterns_file>");
        set_default_query_threads(cli.options);
        cli.path_index_file = args.next();
        cli.path_patterns_file = args.next();
        cli.index_file.open(cli.path_index_file);
        require_readable(cli.index_file, cli.path_index_file);
        if (cli.path_patterns_file != "-") require_readable(std::ifstream(cli.path_patterns_file), cli.path_patterns_file);

        if (!cli.options.path_output_file.empty()) {
            cli.output_file.open(cli.options.path_output_file, std::ios::binary);
            require_created(cli.output_file, cli.options.path_output_file);
        }

        // loads the index and runs the queries
        auto run = [&]<move_r_support support>() {
            move_r<support> index;
            load_index_with_progress(index, cli.index_file);
            cli.index_file.close();
            drop_from_page_cache(cli.path_index_file, true);
            if (cli.mems && needs_mem_intervals()) run_mem_interval_queries(index);
            else run_queries(index);
        };

        const move_r_support support = move_r<>::peek_support(cli.index_file);
        const bool known = move_r_support_info_of(support).lcp_minima
            && dispatch_move_r_index(support, [&]<move_r_support supp>() {
                if constexpr (move_r<supp>::has_lcp_minima) run.template operator()<supp>();
            });

        if (!known) {
            throw std::runtime_error(cli.path_index_file + " is not an index built with move-r build and a support "
                "ending in -lcp");
        }
    });
}

} // namespace

int move_r_mems(int argc, char** argv) { return run_matching(argc, argv, true); }

int move_r_match_stats(int argc, char** argv) { return run_matching(argc, argv, false); }
