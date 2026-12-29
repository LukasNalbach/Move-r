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
 * @file test-parameters.hpp
 * @brief test parameters shared by several test files
 */

#ifndef MOVE_R_TESTS_TEST_PARAMETERS_HPP
#define MOVE_R_TESTS_TEST_PARAMETERS_HPP

#include <algorithm>
#include <array>
#include <cstdint>
#include <filesystem>
#include <limits>
#include <random>
#include <string>
#include <string_view>
#include <vector>

#include <data_structures/fasta_sequence_data.hpp>
#include <misc/memory.hpp>
#include <misc/temp_files.hpp>
#include <move_data_structure/move_data_structure.hpp>
#include <move_r/construction/text_alphabet.hpp>
#include "test-compressed-input.hpp"
#include "test-fasta.hpp"
#include "test-inputs.hpp"

// the number of byte values
inline constexpr uint64_t byte_alphabet_size = uint64_t { std::numeric_limits<uint8_t>::max() } + 1;

// a small random byte alphabet has at most as many bytes as A, C, G, T and N (see random_byte_alphabet)
inline constexpr uint64_t max_small_byte_alphabet_size = std::string_view("ACGTN").size();

// the alphabet of a random byte input (see random_byte_alphabet); it may contain the byte 0 and all 256 byte values
struct random_input_alphabet {
    std::vector<uint8_t> bytes; // the distinct bytes of the alphabet in random order

    template <typename gen_t>
    explicit random_input_alphabet(gen_t& gen) : bytes(random_byte_alphabet(max_small_byte_alphabet_size, gen)) { }

    // returns a random text over the alphabet with a length in [min_size, max_size] (see random_text)
    template <typename inp_t, typename gen_t>
    inp_t input(uint64_t min_size, uint64_t max_size, gen_t& gen) const
    {
        return random_text<inp_t>(min_size, max_size, bytes.size(), bytes, gen);
    }

    // removes the byte c from the alphabet; if it is the only byte, it is replaced by another one
    void remove(uint8_t c)
    {
        if (bytes == std::vector<uint8_t> { c }) bytes[0] = uint8_t(c + 1);
        else bytes.erase(std::remove(bytes.begin(), bytes.end(), c), bytes.end());
    }

    // returns a byte that is not in the alphabet (one that is, if the alphabet has all byte values)
    uint8_t absent() const
    {
        std::array<bool, byte_alphabet_size> in_alphabet {};
        for (uint8_t c : bytes) in_alphabet[c] = true;
        const uint64_t c = std::find(in_alphabet.begin(), in_alphabet.end(), false) - in_alphabet.begin();
        return c < byte_alphabet_size ? uint8_t(c) : bytes[0];
    }
};

/**
 * @brief splits a text into a random number of sequences (also empty ones) at random positions: fasta_separator_symbol
 *        is inserted before each sequence (with probability 1/2 not before the first one), as in the text of a FASTA
 *        file (see fasta_sequence_data); the text must not contain the separator
 * @tparam inp_t container of the text
 * @tparam gen_t random number generator type
 * @param text the text, to which the separators are added
 * @param gen random number generator
 * @return the starting positions of the sequences in the text, in increasing order
 */
template <typename inp_t, typename gen_t>
inline std::vector<uint64_t> split_into_sequences(inp_t& text, gen_t& gen)
{
    const uint64_t n = text.size();
    // [0..num_sequences] the sequences are text[cuts[j]..cuts[j + 1] - 1]
    std::vector<uint64_t> cuts { 0, n };
    for (uint64_t j = random_log_uniform_size(1, n + 1, gen); j > 1; j--) cuts.push_back(std::uniform_int_distribution<uint64_t>(0, n)(gen));
    std::sort(cuts.begin(), cuts.end());
    const bool separator_first = std::bernoulli_distribution()(gen);
    inp_t result;
    std::vector<uint64_t> starts;

    for (uint64_t j = 0; j + 1 < cuts.size(); j++) {
        if (j > 0 || separator_first) result.push_back(typename inp_t::value_type(fasta_separator_symbol));
        starts.push_back(result.size());
        result.insert(result.end(), text.begin() + cuts[j], text.begin() + cuts[j + 1]);
    }

    text = std::move(result);
    return starts;
}

/* a byte input is the text of a random FASTA file (see random_fasta_input), from which the index is built in the FASTA
   mode, with probability 1 / fasta_inverse_probability */
inline constexpr uint64_t fasta_inverse_probability = 8;

// a random FASTA file whose text is the input of an index (see random_fasta_input)
struct fasta_input_file {
    std::string path; // the temporary file (empty: none)
    std::string alphabet; // the alphabet of the transformation of the file into its text (see random_fasta_alphabet)
    std::string text; // the text of the file (see reference_fasta_text)
};

/**
 * @brief writes a random FASTA file of at most max_n bytes of sequences (see write_random_fasta_file) to a new temporary
 *        file, if its text with a random alphabet (see random_fasta_alphabet) has at least min_n symbols and a byte
 *        alphabet (see byte_alphabet_fits), else returns no file
 * @param min_n the smallest length of the text
 * @param max_n the largest length of the sequences
 * @param gen random number generator
 */
template <typename gen_t>
inline fasta_input_file random_fasta_input(uint64_t min_n, uint64_t max_n, gen_t& gen)
{
    fasta_input_file fasta;
    fasta.alphabet = random_fasta_alphabet(gen);
    fasta.path = temporary_file_path("move-r-test-fasta-");
    const std::string file = write_random_fasta_file(fasta.path, max_n, num_byte_values - 1, gen);
    fasta.text = reference_fasta_text(file, fasta_transform(fasta.alphabet, fasta_separator_symbol));
    std::vector<bool> occurs(num_byte_values, false);
    for (char c : fasta.text) occurs[uint8_t(c)] = true;
    const uint64_t sigma = std::count(occurs.begin(), occurs.end(), true);

    if (fasta.text.size() < std::max<uint64_t>(min_n, 1) || sigma > num_byte_values - move_r_min_mapped_symbol_pfp) {
        forget_input(fasta.path);
        std::filesystem::remove(fasta.path);
        return {};
    }

    return fasta;
}

// the largest balancing parameter a random index is built with (the largest int16_t)
inline constexpr uint64_t max_balancing_parameter = std::numeric_limits<int16_t>::max();
// a random balancing parameter is min_balancing_parameter plus a log-normal value with these parameters (capped at
// max_balancing_parameter)
inline constexpr double balancing_parameter_log_mean = 2.0;
inline constexpr double balancing_parameter_log_deviation = 3.0;

// the smallest input that is built with the prefix-free parsing (_pfp)
inline constexpr uint64_t min_pfp_input_size = 60;
// an input of at least min_pfp_input_size symbols is built with _pfp with probability 1 / pfp_inverse_probability
inline constexpr uint64_t pfp_inverse_probability = 8;

// an index is built with random documents (see draw_documents) with probability 1 / documents_inverse_probability
inline constexpr uint64_t documents_inverse_probability = 4;

// the values of move_r_params::context_table_share a random index is built with (0: no context tables)
inline constexpr std::array<double, 3> context_table_shares { 0.0, 0.1, 0.9 };

// the maximum number of ranges of random documents (see random_documents)
inline constexpr uint64_t max_document_ranges = 40;
// the number of patterns a document check queries
inline constexpr uint64_t num_document_queries = 64;
// the largest length of a pattern of a document check, and the largest minimum length of a multi-MUM
inline constexpr uint64_t max_document_pattern_length = 100;

#endif
