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
 * @file build_cli.hpp
 * @brief the options, the input files, the FASTA preprocessing and the log of the build modes of move-r and
 *        move-rb
 */

#ifndef MOVE_R_CLI_BUILD_CLI_HPP
#define MOVE_R_CLI_BUILD_CLI_HPP

#include <omp.h>
#include <misc/threads.hpp>

#include <algorithm>
#include <array>
#include <bit>
#include <filesystem>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include <data_structures/fasta_sequence_data.hpp>
#include <misc/cli_help.hpp>
#include <misc/fasta.hpp>
#include <misc/files.hpp>
#include <misc/input_reader.hpp>
#include <misc/log.hpp>
#include <misc/parse.hpp>
#include <misc/temp_files.hpp>
#include <move_r/move_r.hpp>

// ############################# OPTIONS #############################

// the construction mode of the build modes if -c is not given
inline constexpr move_r_construction_mode default_construction_mode = _pfp;

// the options shared by the build modes; a build mode derives its options from it
struct build_cli_t {
    uint64_t balancing_parameter = move_r_params().a; // -balance
    uint64_t num_threads = num_allowed_cpus(); // -p
    move_r_construction_mode mode = default_construction_mode; // -c
    bool construction_mode_given = false; // whether -c was given (see build_with_fallback)
    fasta_option fasta = fasta_option::detect; // -fasta
    bool fasta_mode = false; // whether the input files are read in the FASTA mode (see read_input_files)
    std::string fasta_alphabet = std::string(fasta_default_alphabet); // -alphabet
    agc_samples samples; // -agc-samples, -agc-exclude
    bool reorder_alphabet = true; // false <=> -keep-order (see move_r_params::reorder_alphabet)
    std::string index_base_name; // -o (default: the first input file)
    // the input files; more than one only in the FASTA mode, then they are concatenated
    std::vector<std::string> path_input_files;
    std::string text_name; // the <name> of -m (default: the file name of the first input file)
    direct_ofstream measurement_file; // -m
    direct_ofstream measurement_file_mds; // -m-mds
    std::string path_index_file; // the file the index is written to
    direct_ofstream index_file; // the stream of path_index_file
    uint64_t input_bytes = 0; // the total (uncompressed) size of the input files in bytes

    // returns the measurement file of -m (nullptr if -m is not given)
    std::ostream* measurement() { return measurement_file.is_open() ? &measurement_file : nullptr; }

    // returns the measurement file of -m-mds (nullptr if -m-mds is not given)
    std::ostream* measurement_mds() { return measurement_file_mds.is_open() ? &measurement_file_mds : nullptr; }
};

/**
 * @brief reads the value of an option as a decimal number >= 0 (see parse_double)
 * @param args the arguments, positioned after the option
 * @param option the option (for the error message)
 * @throws usage_error "<option> expects a number >= 0"
 */
inline double read_nonnegative_number(cli_arguments& args, const std::string& option)
{
    double value = 0;
    if (!parse_double(args.value(option), value) || !(value >= 0)) throw usage_error(option + " expects a number >= 0");
    return value;
}

/**
 * @brief reads one of the options -o, -p, -balance, -c, -m, -m-mds, -fasta, -alphabet, -agc-samples, -agc-exclude and
 *        -keep-order
 * @param args the arguments, positioned after the option
 * @param option the option
 * @param cli the options
 * @param with_mds_measurement whether the mode has the option -m-mds
 * @return whether option is one of these options
 */
inline bool read_build_option(cli_arguments& args, const std::string& option, build_cli_t& cli,
    bool with_mds_measurement)
{
    if (option == "-o") {
        cli.index_base_name = args.value(option);
    } else if (option == "-p") {
        cli.num_threads = args.integer(option, 1, num_allowed_cpus());
    } else if (option == "-balance") {
        cli.balancing_parameter = args.integer(option, min_balancing_parameter);
    } else if (option == "-c") {
        const std::string mode = args.value(option);
        if (mode == "pfp") cli.mode = _pfp;
        else if (mode == "sa") cli.mode = _suffix_array;
        else if (mode == "sa-space") cli.mode = _suffix_array_space;
        else throw usage_error("-c expects pfp, sa or sa-space");
        cli.construction_mode_given = true;
    } else if (option == "-m") {
        read_measurement_option(args, cli.measurement_file, cli.text_name);
    } else if (option == "-m-mds" && with_mds_measurement) {
        const std::string path = args.value(option);
        if (!open_measurement_file(cli.measurement_file_mds, path))
            throw std::runtime_error("cannot open or create " + path);
    } else if (option == "-fasta") {
        cli.fasta = read_fasta_option(args);
    } else if (option == "-alphabet") {
        cli.fasta_alphabet = args.value(option);
    } else if (option == "-keep-order") {
        cli.reorder_alphabet = false;
    } else {
        return read_agc_option(args, option, cli.samples);
    }

    return true;
}

/**
 * @brief reads the input files (the remaining arguments) and sets fasta_mode (with -fasta auto: whether all input files
 *        start like FASTA files, see starts_like_fasta), index_base_name (if -o is not given), text_name (if -m is not
 *        given) and input_bytes; the reading of compressed files is prepared (see prepare_input)
 * @param args the arguments, positioned at the first input file
 * @param cli the options
 * @throws usage_error if there is no input file, or several outside the FASTA mode; std::runtime_error
 *         "cannot read <path>"
 */
inline void read_input_files(cli_arguments& args, build_cli_t& cli)
{
    while (!args.empty()) cli.path_input_files.push_back(args.next());
    if (cli.path_input_files.empty()) throw usage_error("expected <input_file>");

    for (const std::string& file : cli.path_input_files) {
        if (!std::filesystem::is_regular_file(file)) throw std::runtime_error("cannot read " + file);
        choose_agc_samples(file, cli.samples);
        cli.input_bytes += prepare_input(file, cli.num_threads);
    }

    cli.fasta_mode = std::all_of(cli.path_input_files.begin(), cli.path_input_files.end(),
        [&](const std::string& file) { return uses_fasta_mode(cli.fasta, file); });
    if (!cli.fasta_mode && cli.path_input_files.size() > 1) throw usage_error("several input files need -fasta on");

    if (cli.index_base_name.empty()) cli.index_base_name = cli.path_input_files[0];
    if (cli.text_name.empty()) cli.text_name = std::filesystem::path(cli.path_input_files[0]).filename().string();
}

// ############################# HELP #############################

/**
 * @brief prints the option -alphabet <symbols> of the FASTA mode
 * @param h the help printer
 * @param default_alphabet the alphabet if the option is not given
 */
inline void print_alphabet_option(help_printer& h, std::string_view default_alphabet = fasta_default_alphabet)
{
    h.option("-alphabet <symbols>", "a string of symbols (default: " + (default_alphabet == fasta_default_alphabet
        ? std::string("every printable character") : std::string(default_alphabet)) + ")",
        "in the FASTA mode: the symbols kept verbatim");
}

/**
 * @brief prints the options -fasta, -alphabet, -agc-samples and -agc-exclude
 * @param h the help printer
 * @param fasta_explanation the explanation of -fasta
 */
inline void print_fasta_options(help_printer& h, const std::string& fasta_explanation)
{
    h.option_fasta(fasta_explanation);
    print_alphabet_option(h);
    h.option_agc_samples();
}

/**
 * @brief prints the options -c, -p and -balance
 * @param h the help printer
 * @param pfp_explanation the explanation of the construction mode pfp
 */
inline void print_execution_options(help_printer& h, const std::string& pfp_explanation)
{
    // the limits of the modes in input symbols: 2^sa_bits - 1 for sa and sa-space, 2^48 - 2 for pfp
    const std::string sa_bits = std::to_string(std::bit_width(move_r_max_input_length_sa));
    h.option("-c <mode>", "pfp | sa | sa-space (default: pfp)", "pfp: " + pfp_explanation
        + "; inputs of at most 2^" + std::to_string(std::bit_width(move_r_max_input_length)) + " - 2 symbols\n"
        "sa: in memory with the suffix array; inputs of at most 2^" + sa_bits + " - 1 symbols\n"
        "sa-space: like sa, with idle data structures written to disk\n"
        "without -c, a failed pfp construction is repeated with sa-space if the input has at most 2^" + sa_bits
        + " - 1 symbols");
    h.option_threads();
    h.option("-balance <a>", "integer >= " + std::to_string(min_balancing_parameter) + " (default: "
        + std::to_string(move_r_params().a) + ")",
        "the balancing parameter of the move data structures");
}

/**
 * @brief prints the options -m and -m-mds
 * @param h the help printer
 * @param with_mds_measurement whether the mode has the option -m-mds
 */
inline void print_build_measurement_options(help_printer& h, bool with_mds_measurement)
{
    h.option_measurement();

    if (with_mds_measurement) {
        h.option("-m-mds <file>", "a path", "append measurement data of the construction of the move data "
            "structures to this file");
    }
}

// ############################# LOG #############################

/**
 * @brief limits the number of threads to max(1, n / move_r_min_symbols_per_thread) and logs the start of a run over
 *        the input files (see log_run_start); n is not known before the construction, its upper bound input_bytes + 1
 *        is used
 * @param cli the options
 * @param action what is done to the input files, e.g. "building move-r of"
 * @param parameters the parameters of the run, e.g. "s = locate-move, balance = 8"
 * @param path_output the path of the output file
 */
inline void begin_run(build_cli_t& cli, const std::string& action, const std::string& parameters,
    const std::string& path_output)
{
    const uint64_t max_input_length = cli.input_bytes + 1;

    if (cli.num_threads > 1 && move_r_min_symbols_per_thread * cli.num_threads > max_input_length) {
        const uint64_t num_threads = std::max<uint64_t>(1, max_input_length / move_r_min_symbols_per_thread);
        log_out() << "warning: using " << format_threads(num_threads) << " instead of "
                  << format_number(cli.num_threads) << " (at most n/" << move_r_min_symbols_per_thread
                  << " threads, here n <= " << format_number(max_input_length) << ")" << std::endl;
        cli.num_threads = num_threads;
    }

    // real numbers are logged with 4 significant digits
    log_out() << std::setprecision(4);
    const uint64_t more_files = cli.path_input_files.size() - 1;
    const std::string input = cli.path_input_files[0] + (more_files == 0 ? "" : " and "
        + format_number(more_files) + (more_files == 1 ? " more file" : " more files"));
    log_run_start(action, input, cli.input_bytes, cli.num_threads, parameters + (cli.fasta_mode ? ", fasta = on" : ""), path_output);
}

/**
 * @brief opens the index file and logs the start of the build (see begin_run)
 * @param cli the options; path_index_file must be set
 * @param what what is built, e.g. "move-r"
 * @param parameters the parameters of the build, e.g. "s = locate-move, balance = 8"
 * @throws std::runtime_error "cannot create <path>"
 */
inline void begin_build(build_cli_t& cli, const std::string& what, const std::string& parameters)
{
    cli.index_file.open(cli.path_index_file);
    require_created(cli.index_file, cli.path_index_file);
    begin_run(cli, "building " + what + " of", parameters, cli.path_index_file);
}

/**
 * @brief writes the index to cli.path_index_file in a logged phase with its progress (its size is logged by the
 *        construction, before the sizes of its data structures)
 * @tparam index_t type of the index
 * @param index the index
 * @param cli the options
 * @param name the name of the index in the log
 */
template <typename index_t>
void write_index(const index_t& index, build_cli_t& cli, const std::string& name = "the index")
{
    auto time = now();
    // separated from the summary of the construction (see log_empty_line)
    log_empty_line(true);
    log_phase_start(true, time, "storing " + name);
    phase_progress progress(true, index.size_in_bytes());

    {
        progress_ostream out(cli.index_file, progress);
        index.serialize(out);
    }

    progress.finish();
    cli.index_file.close();
    log_phase_end(true, time, cli.measurement(), "time_serialize_index");
}

/**
 * @brief builds the index; if the construction with the prefix-free parsing fails, the construction mode has not
 *        been chosen with -c and the input is short enough for sa-space (see move_r_max_input_length_sa), the index
 *        is built with the construction mode sa-space
 * @tparam build_t type of build
 * @param mode the construction mode
 * @param construction_mode_given whether the construction mode has been chosen with -c
 * @param input_length the number of input symbols (see fasta_cli_t::input_length)
 * @param build build(mode) builds the index with the construction mode mode
 * @return the result of build
 */
template <typename build_t>
decltype(auto) build_with_fallback(move_r_construction_mode mode, bool construction_mode_given,
    uint64_t input_length, build_t build)
{
    try {
        return build(mode);
    } catch (const std::runtime_error& error) {
        if (mode != _pfp || construction_mode_given || input_length > move_r_max_input_length_sa) throw;
        end_phase_line();
        log_out() << error.what() << std::endl
                  << "falling back to the construction mode sa-space" << std::endl;
        return build(_suffix_array_space);
    }
}

// ############################# FASTA INPUT #############################

/**
 * @brief the FASTA input of a build: its sequences, scanned once (see scan); a construction reads a single FASTA
 *        file itself, several FASTA files are concatenated into a temporary file that stores the preprocessed text
 *        (see construction_input_file)
 */
struct fasta_cli_t {
    build_cli_t& cli; // the options
    fasta_sequence_data data; // the names and the boundaries of the sequences
    // [0..f-1] the number of sequences of the i-th of the f input files (empty if there is only one input file, whose
    // sequences may have been read from the pfp cache or by a construction that reads the file once)
    std::vector<uint64_t> file_num_sequences;
    // the frequencies of the bytes in the text: [0..255] freq[c] = number of occurrences of the byte c
    std::array<uint64_t, 256> freq {};
    uint64_t text_size = 0; // length of the text
    // sampled text positions with their offsets in the FASTA file (see pfp_rlbwt::fasta_sample)
    std::vector<pfp_rlbwt::fasta_sample> samples;
    std::string path_text; // path of the preprocessed text file (empty if none has been written)
    bool scanned = false; // false <=> freq and samples are not known (see scan)
    // the construction reads the single FASTA file once and scans it (see scan and fasta_input_t::read_once)
    bool reads_once = false;
    fasta_scan_t read_once_scan; // the scan of the construction that reads the FASTA file once

    explicit fasta_cli_t(build_cli_t& cli) : cli(cli) {}

    /**
     * @brief scans the FASTA file(s) (does nothing outside the FASTA mode); a single FASTA file whose cache of the pfp
     *        output stores its sequences is not scanned (see pfp_cache_fasta_section), nor one that the construction
     *        mode pfp reads once (see finish_scan)
     * @param read_once whether the construction may read a single FASTA file once (the sequences are known only after
     *        the construction)
     */
    void scan(bool read_once = false)
    {
        if (!cli.fasta_mode) return;

        if (move_r_builds_runs_file(cli.mode) && cli.path_input_files.size() == 1) {
            const std::string cache = move_r<>::pfp_cache_path(cli.path_input_files[0], cli.mode);

            if (read_fasta_from_pfp_cache(cache, text_size, data)) {
                log_out() << format_count(data.num_sequences(), "sequence") << " from the PFP cache" << std::endl;
                return;
            }

            // the parsing renames the symbols after it has read the file, so each of them must be at least min_symbol
            const bool can_read_once = std::ranges::all_of(cli.fasta_alphabet, [](char c) {
                return std::bit_cast<uint8_t>(c) >= pfp_rlbwt::min_symbol; });

            if (read_once && can_read_once && cli.mode == _pfp) {
                reads_once = true;
                return;
            }
        }

        scan_files();
    }

    // takes the scan from the construction that has read the FASTA file once, or scans it now if it has not (a
    // construction with another mode, see build_with_fallback)
    void finish_scan()
    {
        if (!reads_once || scanned) return;

        if (read_once_scan.text_size == 0 && read_once_scan.data.num_sequences() == 0) {
            scan_files();
            return;
        }

        data = std::move(read_once_scan.data);
        freq = read_once_scan.freq;
        text_size = read_once_scan.text_size;
        samples = std::move(read_once_scan.samples);
        scanned = true;
    }

    // scans the FASTA file(s): the sequences, the symbol frequencies, the length and the samples of the text
    void scan_files()
    {
        auto time = now();
        log_phase_start(true, time, cli.path_input_files.size() == 1 ? "scanning the FASTA file" : "scanning the FASTA files");
        phase_progress progress(true, cli.input_bytes);
        fasta_scan_t scan = scan_fasta(cli.path_input_files, cli.fasta_alphabet, fasta_separator_symbol, true,
            cli.num_threads, &progress);
        progress.finish();
        log_phase_end(true, time, cli.measurement(), "time_scan_fasta");
        data = std::move(scan.data);
        if (cli.path_input_files.size() > 1) file_num_sequences = std::move(scan.file_num_sequences);
        freq = scan.freq;
        text_size = scan.text_size;
        samples = std::move(scan.samples);
        scanned = true;
        log_out() << format_count(data.num_sequences(), "sequence") << " in "
                  << format_count(cli.path_input_files.size(), "file") << std::endl;
    }

    /**
     * @brief returns the path of the file to build the index from; writes the preprocessed text to a temporary file
     *        if the construction does not read the FASTA file itself
     * @param direct whether the construction reads the FASTA file itself
     */
    std::string construction_input_file(bool direct)
    {
        if (!cli.fasta_mode || direct) return cli.path_input_files[0];

        if (path_text.empty()) {
            path_text = temporary_file_path("move-r_fasta_", cli.path_input_files[0]);
            auto time = now();
            log_phase_start(true, time, "storing the FASTA text");
            process_fasta(cli.path_input_files, path_text, cli.fasta_alphabet, fasta_separator_symbol, true, cli.num_threads);
            log_phase_end(true, time, cli.measurement(), "time_preprocess_fasta");
        }

        return path_text;
    }

    /**
     * @brief returns the description of the FASTA input for the construction; scans a FASTA file that the mode pfp reads
     *        once if the construction has another mode (see build_with_fallback)
     * @param direct whether the construction reads the FASTA file itself (else the result is empty)
     * @param mode the construction mode
     */
    fasta_input_t fasta_input(bool direct, move_r_construction_mode mode)
    {
        if (!cli.fasta_mode || !direct) return fasta_input_t {};

        if (reads_once && !scanned) {
            if (mode == _pfp) {
                return fasta_input_t {
                    .separator = (uint8_t) fasta_separator_symbol,
                    .alphabet = cli.fasta_alphabet,
                    .read_once = &read_once_scan };
            }

            scan_files();
        }

        return fasta_input_t {
            .text_len = text_size,
            .byte_freqs = scanned ? freq.data() : nullptr,
            .separator = (uint8_t) fasta_separator_symbol,
            .alphabet = cli.fasta_alphabet,
            .index_samples = scanned ? samples.data() : nullptr,
            .num_index_samples = samples.size(),
            .sequences = &data };
    }

    /* returns the number of input symbols: the length of the FASTA text in the FASTA mode (known after scan, or until
       finish_scan the size of the file if the construction reads it once), else the size of the input file */
    uint64_t input_length() const { return cli.fasta_mode && !(reads_once && !scanned) ? text_size : cli.input_bytes; }

    // deletes the preprocessed text file (if one has been written)
    void remove_preprocessed_copy()
    {
        if (!path_text.empty()) std::filesystem::remove(path_text);
    }
};

#endif // MOVE_R_CLI_BUILD_CLI_HPP
