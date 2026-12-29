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
 * @file kmer_cli.hpp
 * @brief the options -kmers and -kmer-file of the modes that search with kmer_context_table
 */

#ifndef MOVE_R_MOVE_R_MEMS_KMER_CLI_HPP
#define MOVE_R_MOVE_R_MEMS_KMER_CLI_HPP

#include <algorithm>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>

#include <move_r/mems/kmer_context_table.hpp>
#include <misc/cli_help.hpp>
#include <misc/fasta.hpp>
#include <misc/files.hpp>
#include <misc/input_reader.hpp>
#include <cli/index_cli.hpp>
#include <misc/log.hpp>
#include <misc/utils.hpp>

// the value of -kmers if it is not given
inline constexpr uint64_t kmers_auto = std::numeric_limits<uint64_t>::max();

// without -kmers, the table is computed only if the patterns file has at least this many bytes per entry of the table
inline constexpr uint64_t kmer_pattern_bytes_per_entry = 16;

// returns the size of a patterns file in bytes (the largest value if it is unknown, e.g., for a pipe)
inline uint64_t pattern_file_bytes(const std::string& path)
{
    std::error_code error;
    const uint64_t bytes = std::filesystem::is_regular_file(path, error) ? input_file_size(path) : 0;
    return error || bytes == 0 ? std::numeric_limits<uint64_t>::max() : bytes;
}

/**
 * @brief prints the options -kmers and -kmer-file
 * @param h the help printer
 * @param condition when the table is used, e.g. "without -a"
 */
inline void print_kmer_help(help_printer& h, const std::string& condition)
{
    h.option("-kmers <k>", "integer in [0, " + std::to_string(max_kmer_length) + "] (default: the largest k whose "
        "table is at most as large as the index, if the patterns file has at least "
        + std::to_string(kmer_pattern_bytes_per_entry) + " bytes per entry of the table, else 0)", condition
        + ": first compute the contexts of all strings over A, C, G and T of length at most k ((4^(k+1)-4)/3 entries "
        "of 32 bytes, or of 64 bytes for an input of 2^40 - 1 or more symbols or an M_LF with more than 2^32 - 1 "
        "input intervals), with which the search of a match starts; 0: none");
    h.option("-kmer-file <file>", "a path", "read the table of -kmers from this file; if it does not exist, write the "
        "computed table to it");
}

/**
 * @brief returns whether the text of an index has a byte alphabet that contains A, C, G and T (else the table of
 *        kmer_context_table stays empty)
 * @tparam index_t the index type
 * @param index the index
 */
template <typename index_t>
bool has_dna_bases(const index_t& index)
{
    const auto& fwd = index.forward_index();
    return fwd.byte_alphabet && std::all_of(dna_bases.begin(), dna_bases.end(),
        [&](char base) { return fwd.map_symbol(base) != 0; });
}

/**
 * @brief returns the contexts of the short strings for the options -kmers and -kmer-file: read from file, if it exists,
 *        else computed (and written to file, if it is not empty); reading, computing and writing are logged as phases
 * @tparam index_t the index type
 * @param index the index
 * @param k the value of -kmers (kmers_auto: the largest k whose table is at most as large as the index; 0: none)
 * @param file the value of -kmer-file (empty if it is not given)
 * @param index_bytes the size of the index in bytes
 * @param pattern_bytes the size of the patterns file in bytes (see kmer_pattern_bytes_per_entry)
 * @param threads the number of threads to compute the table with
 * @throws std::runtime_error if file cannot be read or does not store a table of this index
 */
template <typename index_t>
kmer_context_table<index_t> kmer_contexts_of_cli(const index_t& index, uint64_t k, const std::string& file,
    uint64_t index_bytes, uint64_t pattern_bytes, uint64_t threads)
{
    using table_t = kmer_context_table<index_t>;
    table_t kmers;
    auto time = now();

    if (!file.empty() && std::filesystem::exists(file)) {
        direct_ifstream in(file);
        require_readable(in, file);
        const uint64_t file_bytes = std::filesystem::file_size(file);
        log_phase_start(true, time, "reading the k-mer table from " + file);
        index_load_progress_streambuf buffer(in.rdbuf(), file_bytes);
        std::istream monitored(&buffer);
        const bool loaded = kmers.load(monitored, index);
        buffer.finish();

        if (!loaded) {
            end_phase_line();
            throw std::runtime_error(file + " does not store a k-mer table of this index");
        }

        log_phase_end(true, time);
        return kmers;
    }

    if (!has_dna_bases(index)) return kmers;

    if (k == kmers_auto) {
        k = table_t::largest_k(index, index_bytes, max_kmer_length);
        const uint64_t entries = table_t::size_in_bytes(index, k) / table_t::entry_size(index);

        if (k != 0 && pattern_bytes / kmer_pattern_bytes_per_entry < entries) {
            log_out() << "not building the k-mer table for k = " << k << " ("
                      << format_size(table_t::size_in_bytes(index, k)) << ") for " << format_size(pattern_bytes)
                      << " of patterns (see -kmers)" << std::endl;
            k = 0;
        }
    }

    if (k == 0) return kmers;
    log_phase_start(true, time, "building the k-mer table for k = " + std::to_string(k));
    kmers = table_t(index, k, std::max<uint64_t>(1, threads));
    log_phase_end(true, time);

    if (!file.empty()) {
        log_phase_start(true, time, "storing the k-mer table in " + file);
        direct_ofstream out(file);
        require_created(out, file);
        kmers.serialize(out);
        out.close();
        if (!out.good()) throw std::runtime_error("cannot write " + file);
        log_phase_end(true, time);
    }

    return kmers;
}

#endif // MOVE_R_MOVE_R_MEMS_KMER_CLI_HPP
