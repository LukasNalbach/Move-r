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
 * @file build.cpp
 * @brief the mode build of move-r
 */

#include <iostream>
#include <optional>
#include <string>

#include <move_r/documents/documents_cli.hpp>
#include <cli/build_cli.hpp>
#include <misc/cli_help.hpp>
#include <misc/fasta.hpp>
#include <cli/move_r_cli.hpp>
#include <move_r/move_r.hpp>

#include "modes.hpp"

namespace {

// the options of move-r build and move-r multi-mums
struct move_r_build_cli_t : build_cli_t {
    move_r_support support = _locate_move; // -s
    double context_table_share = move_r_params().context_table_share; // -context-tables (see build_context_table)
    bool documents_per_file = false; // -docs-per-file: every input file is one document (else every record)
    // (multi-mums) -o: the file the multi-MUMs are written to (default: <input_file>.multi-mums)
    std::string multi_mums_file;
    uint64_t multi_mums_min_length = move_r_params().multi_mums_min_length; // (multi-mums) -min-length
    uint64_t multi_mums_min_docs = move_r_params().multi_mums_min_docs; // (multi-mums) -min-docs
} cli;

/**
 * @brief prints the help of move-r build
 * @param out the stream to print to
 */
void print_help(std::ostream& out)
{
    help_printer h(out);
    h.intro("move-r build: builds a move-r index of a text.", "move-r build [options] <input_file>...");
    h.group("arguments");
    h.option("<input_file>...", "", "the text; in the FASTA mode one or more FASTA files, which are concatenated; "
        + compressed_input_help);
    h.group("input");
    print_fasta_options(h, "FASTA mode: replace each header line and each run of characters that are not printable with one "
        "separator symbol, which cannot be matched, and convert the sequences to upper case");
    h.option("-keep-order", "", "map the symbols in their order in the input (default: by decreasing frequency); "
        "then extract-sa, extract-bwt and extract-rlbwt write the arrays in the lexicographic order of the input");
    h.group("what is stored");
    h.option("-s <support>", "count | locate-move | locate-rlzsa, each also with the suffix -lcp (default: "
        "locate-move)",
        "count: counting\n"
        "locate-move: all occurrences, with the suffix array in move data structures\n"
        "locate-rlzsa: all occurrences, with the suffix array compressed with relative Lempel-Ziv\n"
        "-lcp: also the minima of the LCP array, for matching statistics and MEMs (see move-r match-stats and move-r "
        "mems); with a locate support, move-r mems -locate also locates the occurrences of each match");
    h.option("-context-tables <share>", "number >= 0 (default: " + help_value(move_r_params().context_table_share)
        + ")", "the maximum size of the table of the search states of all strings of one length, with which a search "
        "starts at the end of a pattern, as a fraction of the index size; 0: no table");
    print_documents_per_file_option(h, "the documents are stored with the index for move-r docs and move-r mems -docs "
        "and -docs-counts (only with locate-move, locate-rlzsa and their variants ending in -lcp)");
    h.group("output");
    h.option("-o <base_name>", "a path (default: <input_file>)",
        "the index is written to <base_name>.move-r-<support>, with <support> = count, count-lcp, locate (for -s "
        "locate-move), locate-move-lcp, rlzsa or rlzsa-lcp");
    h.group("execution");
    print_execution_options(h, "the BWT is built with the prefix-free parsing (pfp-rlbwt) and stored in "
        "<input_file>.bwt-run-data, which is reused by later builds without being checked against the input");
    h.group("measurement");
    print_build_measurement_options(h, true);
}

/**
 * @brief reads an option of move-r build
 * @param args the arguments, positioned after the option
 * @param option the option
 * @throws usage_error if the option is unknown or its value is missing or invalid
 */
void read_option(cli_arguments& args, const std::string& option)
{
    if (read_build_option(args, option, cli, true)) return;

    if (option == "-s") {
        if (!parse_move_r_support(args.value(option), cli.support))
            throw usage_error("-s expects count, locate-move or locate-rlzsa, each also with the suffix -lcp");
    } else if (option == "-context-tables") {
        cli.context_table_share = read_nonnegative_number(args, option);
    } else if (option == "-docs-per-file") {
        cli.documents_per_file = true;
    } else {
        throw unknown_option(option);
    }
}

// checks the combinations of the options that concern the documents
void check_document_options()
{
    if (!cli.documents_per_file) return;
    if (!cli.fasta_mode) throw usage_error("-docs-per-file needs the FASTA mode (-fasta)");
    const move_r_support_info& info = move_r_support_info_of(cli.support);

    // the documents of a pattern are computed from its located occurrences
    if (!info.locate) {
        throw usage_error("-docs-per-file needs a support that locates all occurrences (locate-move, locate-rlzsa or "
            "their variants ending in -lcp)");
    }
}

/**
 * @brief builds an index of the input files
 * @tparam support the support type of the index
 * @param fasta the input (see fasta_cli_t)
 * @param documents the documents of the input (nullptr: none)
 * @param construction_mode the construction mode
 * @return the index
 */
template <move_r_support support>
move_r<support> construct(fasta_cli_t& fasta, const document_map* documents,
    move_r_construction_mode construction_mode)
{
    // true <=> the construction reads the FASTA file itself (only the prefix-free parsing with a single file)
    const bool fasta_direct = cli.fasta_mode && cli.path_input_files.size() == 1 && construction_mode == _pfp;
    std::string build_file = fasta.construction_input_file(fasta_direct);

    return move_r<support>(build_file, {
        .input_file = build_file,
        .mode = construction_mode,
        .num_threads = cli.num_threads,
        .a = cli.balancing_parameter,
        .reorder_alphabet = cli.reorder_alphabet,
        .log = true,
        .measurement_file = cli.measurement(),
        .mf_mds = cli.measurement_mds(),
        .text_name = cli.text_name,
        .fasta = fasta.fasta_input(fasta_direct, construction_mode),
        .context_table_share = cli.context_table_share,
        .documents = documents,
        .multi_mums_file = cli.multi_mums_file,
        .multi_mums_min_length = cli.multi_mums_min_length,
        .multi_mums_min_docs = cli.multi_mums_min_docs
    });
}

/**
 * @brief builds the index and writes it to disk
 * @tparam support the support type of the index
 */
template <move_r_support support>
void build()
{
    fasta_cli_t fasta(cli);
    // the documents (-docs-per-file) are read from the sequences before the construction
    fasta.scan(!cli.documents_per_file);
    document_map documents; // the documents of the input (-docs-per-file)

    if (cli.documents_per_file) {
        documents = input_document_map(cli.documents_per_file, fasta.data, cli.path_input_files,
            fasta.file_num_sequences);
    }

    const document_map* stored_documents = cli.documents_per_file ? &documents : nullptr;

    move_r<support> index = build_with_fallback(cli.mode, cli.construction_mode_given, fasta.input_length(),
        [&](move_r_construction_mode mode) { return construct<support>(fasta, stored_documents, mode); });
    fasta.finish_scan();

    if (cli.fasta_mode) {
        // stores the names and the boundaries of the FASTA sequences (for SAM, BED and PAF output)
        index.set_fasta_sequence_data(std::move(fasta.data));
        fasta.remove_preprocessed_copy();
    }

    write_index(index, cli);
}

/**
 * @brief finds the multi-MUMs of the input files and writes them to cli.multi_mums_file: the construction of a
 *        count-lcp index reads the suffix array and the LCP array once (see build_move_r_documents); the index is not
 *        stored
 */
void find_multi_mums()
{
    fasta_cli_t fasta(cli);
    fasta.scan();
    // the documents whose multi-MUMs are found: the records, or the input files (-docs-per-file)
    const document_map documents = input_document_map(cli.documents_per_file, fasta.data, cli.path_input_files,
        fasta.file_num_sequences);
    // the index is not stored, so the construction builds no context table
    cli.context_table_share = 0;
    build_with_fallback(cli.mode, cli.construction_mode_given, fasta.input_length(),
        [&](move_r_construction_mode mode) { return construct<_count_lcp>(fasta, &documents, mode); });
    fasta.finish_scan();
    if (cli.fasta_mode) fasta.remove_preprocessed_copy();
}

/**
 * @brief prints the help of move-r multi-mums
 * @param out the stream to print to
 */
void print_multi_mums_help(std::ostream& out)
{
    help_printer h(out);
    h.intro("move-r multi-mums: finds the multi-MUMs of the documents of a FASTA text (its records, or its input files "
        "with -docs-per-file): the strings that occur exactly once in every document (with -min-docs, in at least k "
        "documents and in no other) and cannot be extended in either direction. No index is written.",
        "move-r multi-mums [options] <input_file>...");
    h.group("arguments");
    h.option("<input_file>...", "", "the text: one or more FASTA files, which are concatenated; "
        + compressed_input_help);
    h.group("input");
    print_fasta_options(h, "FASTA mode: replace each header line and each run of characters that are not printable with one "
        "separator symbol, which cannot be matched, and convert the sequences to upper case");
    h.group("what is computed");
    print_documents_per_file_option(h, "a multi-MUM then occurs exactly once in every input file, in any of its "
        "records");
    h.option("-min-length <length>", "integer >= 1 (default: "
        + std::to_string(move_r_build_cli_t().multi_mums_min_length) + ")", "the minimum length of a multi-MUM in "
        "symbols");
    h.option("-min-docs <k>", "integer >= 2 (default: all documents)", "also report the strings that occur exactly "
        "once in each of at least k documents and in no other document; such a multi-MUM can contain another one that "
        "occurs in fewer documents");
    h.group("output");
    h.option("-o <file>", "a path (default: <input_file>.multi-mums)", "one line \"<length>\\t<position 1>,"
        "<position 2>,...\" per multi-MUM, where <position j> is the starting position in the text of its occurrence "
        "in document j, empty if it does not occur there");
    h.group("execution");
    print_execution_options(h, "the BWT is built with the prefix-free parsing (pfp-rlbwt) and stored in "
        "<input_file>.bwt-run-data, which is reused by later builds without being checked against the input");
    h.group("measurement");
    print_build_measurement_options(h, false);
}

} // namespace

int move_r_build(int argc, char** argv)
{
    return run_cli(argc, argv, print_help, [&] {
        cli_arguments args(argc, argv);
        while (args.at_option()) read_option(args, args.next());
        read_input_files(args, cli);
        check_document_options();

        cli.path_index_file = move_r_index_file_name(cli.index_base_name, cli.support);
        begin_build(cli, "move-r", "s = " + move_r_support_option_name(cli.support) + ", a = "
            + std::to_string(cli.balancing_parameter));

        // the RESULT line of the measurement file; the construction appends its measurements to it
        std::optional<result_line> measurement;

        if (cli.measurement_file.is_open()) {
            measurement.emplace(cli.measurement_file);
            (*measurement)
                ("algo", std::string("build_move_r_") + std::string(move_r_support_name(cli.support)))
                ("text", cli.text_name)
                ("num_threads", cli.num_threads)
                ("a", cli.balancing_parameter);
        }

        dispatch_move_r_index(cli.support, []<move_r_support support>() { build<support>(); });
        // ends the RESULT line
        measurement.reset();
    });
}

int move_r_multi_mums(int argc, char** argv)
{
    return run_cli(argc, argv, print_multi_mums_help, [&] {
        cli_arguments args(argc, argv);

        while (args.at_option()) {
            const std::string option = args.next();
            if (option == "-o") cli.multi_mums_file = args.value(option);
            else if (read_build_option(args, option, cli, false)) continue;
            else if (option == "-min-length") cli.multi_mums_min_length = args.integer(option, 1);
            else if (option == "-min-docs") cli.multi_mums_min_docs = args.integer(option, 2);
            else if (option == "-docs-per-file") cli.documents_per_file = true;
            else throw unknown_option(option);
        }

        read_input_files(args, cli);
        if (!cli.fasta_mode) throw usage_error("the input needs the FASTA mode (-fasta)");
        if (cli.multi_mums_file.empty()) cli.multi_mums_file = cli.path_input_files[0] + ".multi-mums";
        const bool all_documents = cli.multi_mums_min_docs == move_r_params().multi_mums_min_docs;
        begin_run(cli, "finding the multi-MUMs of", "l = " + std::to_string(cli.multi_mums_min_length)
            + (all_documents ? "" : ", at least " + std::to_string(cli.multi_mums_min_docs) + " documents"),
            cli.multi_mums_file);

        // the RESULT line of the measurement file; the construction appends its measurements to it
        std::optional<result_line> measurement;

        if (cli.measurement_file.is_open()) {
            measurement.emplace(cli.measurement_file);
            (*measurement)
                ("algo", std::string("multi_mums_move_r"))
                ("text", cli.text_name)
                ("num_threads", cli.num_threads)
                ("l", cli.multi_mums_min_length);
            if (!all_documents) (*measurement)("min_docs", cli.multi_mums_min_docs);
        }

        find_multi_mums();
        measurement.reset();
    });
}
