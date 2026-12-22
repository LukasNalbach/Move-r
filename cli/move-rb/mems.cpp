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
 * @file mems.cpp
 * @brief the mode mems of move-rb
 */

#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include <move_r/documents/documents.hpp>
#include <move_r/mems/mems.hpp>
#include <misc/cli_help.hpp>
#include <cli/index_cli.hpp>
#include <move_r/mems/mems_cli.hpp>
#include <cli/move_rb_cli.hpp>
#include <cli/query_cli.hpp>
#include <move_rb/move_rb.hpp>

#include "modes.hpp"

namespace {

/** @brief the options of move-rb mems */
struct mems_mode_cli_t {
    query_options_t options; // -p, -o, -m, -batch-size, -revcompl
    // -type, -min-length, -min-occ, -unique-in-text, -locate, -docs, -docs-counts
    mems_cli_t mems;
    std::string path_index_file;
    std::string path_patterns_file;
    std::ofstream output_file; // -o
} cli;

/**
 * @brief prints the help of move-rb mems
 * @param out the stream to print to
 */
void print_help(std::ostream& out)
{
    help_printer h(out);
    h.intro(std::string("move-rb mems: ") + move_rb_mems_description + ".",
        "move-rb mems [options] <index_file> <patterns_file>");
    h.group("arguments");
    h.option("<index_file>", "", "an index built with move-rb build (-locate, -docs and -docs-counts: not with -s "
        "count)");
    h.option("<patterns_file>", "", patterns_file_help);
    h.group("input");
    print_reverse_complement_patterns_option(h);
    h.group("what is computed");
    print_mems_options(h, "move-rb");
    h.group("output");
    print_mems_output_option(h);
    h.group("execution");
    h.option_threads();
    print_interleaved_option(h);
    h.group("measurement");
    h.option_measurement();
}

/**
 * @brief reads an option of move-rb mems
 * @param args the arguments, positioned after the option
 * @param option the option
 * @throws usage_error if the option is unknown or its value is invalid
 */
void read_option(cli_arguments& args, const std::string& option)
{
    if (read_query_option(args, option, cli.options,
        _option_threads | _option_output | _option_measurement | _option_interleaved | _option_reverse_complements))
        return;

    if (!read_mems_option(args, option, cli.mems)) throw unknown_option(option);
}

/**
 * @brief loads the index, computes the MEMs of the patterns of the patterns file, writes them and prints the summary
 *        (see run_mems_queries)
 * @tparam support the support type of the index
 * @param index_file the opened index file
 */
template <move_r_support support>
void run_queries(direct_ifstream& index_file)
{
    using index_t = move_rb<support>;
    index_t index;
    load_index_with_progress(index, index_file, "move-rb");
    index_file.close();
    drop_from_page_cache(cli.path_index_file, true);
    mems_query_run_t run { .options = cli.options, .output_file = cli.output_file,
        .path_index_file = cli.path_index_file, .path_patterns_file = cli.path_patterns_file,
        .built_with = "move-rb build", .measurement_name = "move_rb_" + std::string(move_r_support_name(support)),
        .num_interleaved = cli.options.num_interleaved };
    document_structures owned; // the documents of the records, if the index stores none
    const document_structures& docs = mems_documents(cli.mems, index, run, owned);
    // true <=> the occurrences of the matches are located (the documents of a match are those of its occurrences)
    const bool locating = mems_locate_occurrences(cli.mems);

    if (locating && !index_t::supports_multiple_locate) {
        throw std::runtime_error(cli.path_index_file + " cannot locate (it was built with -s count): -locate, -docs "
            "and -docs-counts need -s locate-move or locate-rlzsa");
    }

    // reports the matches of all patterns with the given query support
    auto report_matches = [&]<query_support_t query_support>() {
        run_mems_queries<query_support>(index, docs, cli.mems, run,
            [&](const std::vector<std::string_view>& patterns, auto& report, auto& done) {
                report_long_mems<query_support>(index, patterns, cli.mems.min_length, report, done,
                    cli.options.num_interleaved, no_kmer_table<index_t>, nullptr, cli.mems.min_occ);
            },
            [](const auto& ctx, std::vector<uint48_t>& occ) {
                if constexpr (query_support == LOCATE) occ = ctx.locate_phase().locate();
            },
            [&](std::ostream& out) { index.log_data_structure_sizes(out); });
    };

    if (!locating) {
        report_matches.template operator()<COUNT>();
    } else if constexpr (index_t::supports_multiple_locate) {
        report_matches.template operator()<LOCATE>();
    }
}

} // namespace

int move_rb_mems(int argc, char** argv)
{
    return run_cli(argc, argv, print_help, [&] {
        cli_arguments args(argc, argv);
        while (args.at_option()) read_option(args, args.next());
        if (args.remaining() != 2) throw usage_error("expected <index_file> and <patterns_file>");
        cli.path_index_file = args.next();
        cli.path_patterns_file = args.next();
        check_mems_options(cli.mems);
        if (cli.mems.match_type == match_type_t::mums && cli.mems.min_occ > 1)
            throw usage_error("-type mums needs -min-occ 1");
        set_default_query_threads(cli.options);
        direct_ifstream index_file(cli.path_index_file);
        require_readable(index_file, cli.path_index_file);

        if (!cli.options.path_output_file.empty()) {
            cli.output_file.open(cli.options.path_output_file);
            require_created(cli.output_file, cli.options.path_output_file);
        }

        const bool known = dispatch_move_rb_index(read_move_rb_support(index_file),
            [&]<move_r_support support>() { run_queries<support>(index_file); });

        if (!known) throw std::runtime_error(cli.path_index_file + " is not an index built with move-rb build");
        close_output_file(cli.output_file, cli.options.path_output_file);
    });
}
