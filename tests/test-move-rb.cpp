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
 * @file test-move-rb.cpp
 * @brief fuzz tests of move_rb: one index per iteration, checked with every operation it supports (see
 *        build_and_verify_move_rb; the instantiations are compiled in tests/test-move-rb-instantiations.cpp), and of
 *        the BAM output of move-rb locate
 */

#include "test-move-rb-common.hpp"
#include "test-bam-output.hpp"

// TEST(test_move_rb, large_inputs): the number of inputs, two per support
inline constexpr uint64_t num_large_inputs = 2 * num_supports;
// the number of input types (see cycle_input_types)
inline constexpr uint64_t num_input_types = 5;

// every support and input type in turn (see cycle_profiles)
TEST(test_move_rb, index)
{
    run_fuzz("move-rb", { { "index", [](uint64_t i) { seed_iteration(i); cycle_profiles(i); }, true } }, fuzz_iterations(),
        &max_input_size, min_fuzz_input_size);
}

/* inputs that run_fuzz does not reach, since it reduces their length to its time limit: the construction uses p threads
   only for at least move_r_min_symbols_per_thread symbols per thread (see move_r::construction::limit_num_threads), a
   position in the text exceeds 16 bits only in a text of more than long_text_min_length symbols, and an integer alphabet
   has move_r_params::min_sigma_L_prev_min symbols only in an input of at least large_alphabet_symbol_occurrences times as
   many symbols; the input x has the support x mod num_supports and the input type x mod num_input_types, with
   input_symbols_per_thread symbols per thread, but at least long_text_min_length + 1 and
   large_alphabet_symbol_occurrences * move_r_params::min_sigma_L_prev_min symbols (serial: the checks are run on all
   threads) */
TEST(test_move_rb, large_inputs)
{
    const uint64_t n = std::max({ input_symbols_per_thread * max_num_threads, long_text_min_length + 1,
        large_alphabet_symbol_occurrences * move_r_params {}.min_sigma_L_prev_min });
    // the first input (if the time limit ends the test early, other inputs are left out each run)
    const uint64_t first_input = gen() % num_large_inputs;

    run_fuzz("move-rb", { { "large-inputs", [&](uint64_t j) {
        const uint64_t x = (first_input + j) % num_large_inputs;
        // the iteration of cycle_input_types with the input type x mod num_input_types
        const uint64_t i = iterations_per_input_type * (x % num_input_types);

        switch (x % num_supports) {
            case 0: cycle_input_types<_locate_move>(i, n, n); break;
            case 1: cycle_input_types<_locate_rlzsa>(i, n, n); break;
            case 2: cycle_input_types<_count>(i, n, n); break;
            case 3: cycle_input_types<_locate_one>(i, n, n); break;
        }
    } } }, fuzz_iterations(num_large_inputs), nullptr, 0);
}

// the BAM output of random occurrences with and without CIGARs, compared with their SAM output, and the compression of records
TEST(test_move_rb, bam_output)
{
    run_fuzz("move-rb", { { "bam-output", [](uint64_t i) {
        if (i % 2 == 0) verify_bam_output<CIGAR>(gen);
        else verify_bam_output<NO_CIGAR>(gen);
        verify_record_deflater(gen);
    } } });
}
