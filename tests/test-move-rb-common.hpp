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
 * @file test-move-rb-common.hpp
 * @brief fuzz tests of move_rb (see test-move-rb.cpp)
 */

#ifndef MOVE_R_TESTS_TEST_MOVE_RB_COMMON_HPP
#define MOVE_R_TESTS_TEST_MOVE_RB_COMMON_HPP

#include <filesystem>
#include <fstream>
#include <map>
#include <numeric>
#include <optional>
#include <set>
#include <span>
#include <sstream>

#include <gtest/gtest.h>
#include <gtl/phmap.hpp>
#include <move_rb/move_rb.hpp>
#include <move_r/documents/documents.hpp>
#include <move_r/mems/mems.hpp>
#include <move_rb/apm/query.hpp>
#include <move_rb/apm/query_cli.hpp>
#include <move_rb/apm/model/label_band.hpp>
#include <move_rb/apm/model/plan.hpp>
#include <misc/fasta.hpp>
#include <ips2ra.hpp>
#include "test-references.hpp"
#include "test-patterns.hpp"
#include "test-fuzz.hpp"
#include "test-inputs.hpp"
#include "test-documents.hpp"
#include "test-index-references.hpp"
#include "test-parameters.hpp"
#include "test-revert.hpp"

// one generator per thread (run_fuzz runs parallel functionalities on all threads)
inline thread_local std::mt19937_64 gen(test_seed() + omp_get_thread_num());
inline uint64_t max_num_threads = omp_get_max_threads();

// returns the number of threads of a construction: 1 in a parallel functionality (run_fuzz runs it on all threads),
// else a random number in [1..max_num_threads]
inline uint64_t random_num_threads()
{
    return omp_in_parallel() ? 1 : std::uniform_int_distribution<uint64_t>(1, max_num_threads)(gen);
}

// the smallest and the largest length of a random input (run_fuzz reduces max_input_size)
inline uint64_t min_input_size = 1;
inline uint64_t max_input_size = 3000;
// the smallest value run_fuzz reduces max_input_size to
inline constexpr uint64_t min_fuzz_input_size = 256;
// the balancing parameter a of a random index is min_balancing_parameter + a value drawn from a_distrib, at most
// max_balancing_parameter
inline thread_local std::lognormal_distribution<double> a_distrib(balancing_parameter_log_mean,
    balancing_parameter_log_deviation);

// seeds the generators of the thread for an iteration of run_fuzz, so that the input of the iteration depends only on test_seed()
inline void seed_iteration(uint64_t iteration)
{
    gen.seed(test_seed() + iteration);
    a_distrib.reset();
}

/* a byte input has planted copies of a guide (see planted_guide_text) with probability 1 /
   planted_guide_inverse_probability, and then half of its edit queries with an error model are CRISPR-like (see
   random_crispr_query) */
inline constexpr uint64_t planted_guide_inverse_probability = 4;
// a byte input is split into sequences (see split_into_sequences) with probability 1 / sequences_inverse_probability
inline constexpr uint64_t sequences_inverse_probability = 4;
/* an integer input of at least large_alphabet_symbol_occurrences * move_r_params::min_sigma_L_prev_min symbols has an
   alphabet of at least move_r_params::min_sigma_L_prev_min symbols (L_prev_min is built) */
inline constexpr uint64_t large_alphabet_symbol_occurrences = 4;
/* TEST(test_move_rb, large_inputs): the inputs have at least input_symbols_per_thread symbols per thread of the
   construction, which then uses all of its threads (see move_r::construction::limit_num_threads), and more than
   long_text_min_length symbols, so that a position in the text exceeds 16 bits; the largest input has twice as many */
inline constexpr uint64_t input_symbols_per_thread = 2 * move_r_min_symbols_per_thread;
inline constexpr uint64_t long_text_min_length = uint64_t(1) << std::numeric_limits<uint16_t>::digits;

// the largest length of a random pattern
inline constexpr uint64_t max_pattern_length = 100;
/* a pattern of an approximate-matching check without an error model is nearly the whole text with probability 1 /
   whole_text_inverse_probability (see random_pattern) if n * min(n, n / r) <= max_whole_text_pattern_steps for a text
   with n symbols and r BWT runs: the search follows each path with an error along a repeat of the text, which has about
   n / r symbols, so it visits about m * min(m, n / r) contexts for m = n */
inline constexpr uint64_t whole_text_inverse_probability = 8;
inline constexpr uint64_t max_whole_text_pattern_steps = uint64_t(1) << 18;
// the largest number of errors k of an approximate-matching query
inline constexpr uint64_t max_query_errors = 10;
/* on a text with more than max_exhaustive_query_input_size symbols, an approximate-matching query has at most one
   error per pattern_symbols_per_query_error symbols of its pattern (with an error model, a cost bound of at most one
   per pattern_symbols_per_query_error symbols); with more errors, nearly every substring of the text is an occurrence,
   and the search visits all of them */
inline constexpr uint64_t pattern_symbols_per_query_error = 8;
inline constexpr uint64_t max_exhaustive_query_input_size = 128;
// a random option of an error model or a search scheme is changed (see randomly_changed_value) with probability
// 1 / changed_option_inverse_probability
inline constexpr uint64_t changed_option_inverse_probability = 8;
// the k of the search scheme of a query with an error model is smaller than the one the model needs (see
// apm_costs_t::max_errors) with probability 1 / too_few_errors_inverse_probability
inline constexpr uint64_t too_few_errors_inverse_probability = 8;
// the error model of eligible Hamming and edit queries is a score with probability 1 / score_inverse_probability
inline constexpr uint64_t score_inverse_probability = 4;
// the largest cost bound of a query with a score of the insertions and the deletions (see random_score)
inline constexpr uint64_t max_gapped_score_bound = 3;
// a query with a score of the insertions and the deletions also has counters of both with probability 1 /
// score_counters_inverse_probability
inline constexpr uint64_t score_counters_inverse_probability = 2;
// the largest number of bulges of -crispr in verify_crispr_options
inline constexpr uint64_t max_crispr_option_bulges = 2;
// the value of -crispr is malformed with probability 1 / malformed_crispr_inverse_probability (see
// verify_crispr_options)
inline constexpr uint64_t malformed_crispr_inverse_probability = 4;
// the value of -min-score in verify_crispr_options is a multiple of 1 / min_score_steps in (0, 1]
inline constexpr uint64_t min_score_steps = 100;
// the largest number of windows of a query with an error model that are searched with apm_label_band (see
// verify_label_band)
inline constexpr uint64_t band_windows_per_query = 64;
// the number of windows of a query with an error model and the edit distance that are aligned (see verify_alignments)
inline constexpr uint64_t alignment_windows_per_query = 8;

// the number of consecutive fuzz iterations with the same support, and with the same input type (see cycle_profiles
// and cycle_input_types)
inline constexpr uint64_t iterations_per_support = 2;
inline constexpr uint64_t iterations_per_input_type = 4;

// verify_context_tables checks context_check_num_patterns patterns whose lengths are in [len, max(len,
// min(context_check_max_length_factor * len, context_check_max_length))] for the longest stored context length len
inline constexpr uint64_t context_check_num_patterns = 64;
inline constexpr uint64_t context_check_max_length_factor = 3;
inline constexpr uint64_t context_check_max_length = 40;

// verify_extend runs n / input_symbols_per_sequence sequences, at most max_reference_symbols / n (the naive references
// read about n symbols per extension), in [min_num_sequences, max_num_sequences] (not thorough:
// num_sequences_not_thorough), of num_ops_per_sequence extensions each
inline constexpr uint64_t input_symbols_per_sequence = 8;
inline constexpr uint64_t min_num_sequences = 4;
inline constexpr uint64_t max_num_sequences = 200;
inline constexpr uint64_t num_sequences_not_thorough = 8;
inline constexpr uint64_t num_ops_per_sequence = 32;

/* verify_queries runs n / input_symbols_per_query queries of each kind (see query_kind_t), at most max_reference_symbols
   / r for a kind whose naive reference reads about r symbols per query (with the Hamming distance n, with the edit
   distance n * max_pattern_length), in [min_num_queries, max_num_queries] (not thorough:
   num_queries_not_thorough); the reference of a query with an error model reads about n * max_pattern_length symbols,
   and there are at most max_model_reference_symbols / (n * max_pattern_length) of them, also none */
inline constexpr uint64_t input_symbols_per_query = 4;
inline constexpr uint64_t max_reference_symbols = uint64_t(1) << 22;
inline constexpr uint64_t max_model_reference_symbols = uint64_t(1) << 18;
inline constexpr uint64_t min_num_queries = 16;
inline constexpr uint64_t max_num_queries = 1'500;
inline constexpr uint64_t num_queries_not_thorough = 8;

// the largest min_occ (the k of the k-MEMs) verify_report_long_mems checks (see report_long_mems)
inline constexpr uint64_t max_kmem_min_occ = 4;

/* verify_report_long_mems checks at most mems_num_patterns patterns (at most max_reference_symbols / (n *
   max_pattern_length), also none: its naive references read about n symbols per position of a pattern) with a minimum
   MEM length of at most mems_max_min_length, processes at most mems_max_num_interleaved patterns alternately and builds
   context tables of k at most mems_max_kmer_length */
inline constexpr uint64_t mems_num_patterns = 32;
inline constexpr uint64_t mems_max_min_length = 6;
inline constexpr uint64_t mems_max_num_interleaved = 12;
inline constexpr uint64_t mems_max_kmer_length = 6;

// symbol type of an input container
template <typename inp_t>
using sym_of = typename inp_t::value_type;

// the kinds of the queries of an index (see verify_queries)
enum query_kind_t : uint64_t {
    // count_hamming_dist, count_hamming_dist_histogram, locate and locate<CIGAR> with the Hamming distance
    _hamming_query,
    // count_edit_dist, count_edit_dist_histogram, locate and locate<CIGAR> with the edit distance
    _edit_query,
    // _hamming_query with a random error model (see random_error_model)
    _hamming_model_query,
    // _edit_query with a random error model
    _edit_model_query,
    _num_query_kinds
};

// returns the symbols of a container of 1-byte symbols as bytes
template <typename inp_t>
inline std::span<const uint8_t> byte_span(const inp_t& container)
{
    static_assert(sizeof(sym_of<inp_t>) == 1);
    return { reinterpret_cast<const uint8_t*>(container.data()), container.size() };
}

/* returns random apm_params_t (the seeding, the lowering of the bounds and the anchored search must not change the
   result, with the edit distance its coverage of the naive occurrences, see verify_edit_occurrences) */
inline apm_params_t random_apm_params(std::mt19937_64& gen_query)
{
    return {
        .start_at_part_contexts = gen_query() % 2 == 0,
        .anchored_search = gen_query() % 2 == 0
    };
}

// returns a copy of index made by serializing and loading it
template <typename idx_t>
inline idx_t serialize_and_load(const idx_t& index)
{
    std::stringstream stream;
    index.serialize(stream);
    idx_t loaded;
    loaded.load(stream);
    return loaded;
}

/* the naive references of one index; the text is stored in the internal alphabet of the index, such that its
   suffixes are ordered as in the index */
struct naive_reference {
    std::vector<int32_t> text; // [0..n-1] the input in the internal alphabet of the index
    std::vector<int32_t> text_rev; // [0..n-1] text_rev[i] = text[n-1-i]
    std::vector<int64_t> SA; // [0..n] the suffix array of text (including the terminator)
    std::vector<int64_t> SA_rev; // [0..n] the suffix array of text_rev
    // [0..alphabet_size()] input_symbol[s] = the input symbol of the internal symbol s (see move_r::unmap_symbol)
    std::vector<uint64_t> input_symbol;
    // the internal symbol of each input symbol that occurs in the input
    std::map<uint64_t, uint64_t> internal_symbol;
};

// returns the naive references for an index built from input
template <typename idx_t, typename inp_t>
naive_reference build_naive_reference(const idx_t& index, const inp_t& input)
{
    uint64_t n = input.size();
    naive_reference ref;
    resize_for_overwrite(ref.text, n);

    #pragma omp parallel for num_threads(max_num_threads)
    for (uint64_t i = 0; i < n; i++) ref.text[i] = int32_t(index.map_symbol(input[i]));

    ref.SA = compute_reference_sa<int32_t, std::vector<int32_t>>(ref.text, n, max_num_threads);

    ref.text_rev.assign(ref.text.rbegin(), ref.text.rend());
    ref.SA_rev = compute_reference_sa<int32_t, std::vector<int32_t>>(ref.text_rev, n, max_num_threads);

    // the mappings between the internal symbols and the input symbols
    ref.input_symbol.resize(index.alphabet_size() + 1);
    for (uint64_t s = 0; s < ref.input_symbol.size(); s++) ref.input_symbol[s] = index.unmap_symbol(s);
    for (uint64_t i = 0; i < n; i++) ref.internal_symbol[ref.input_symbol[uint64_t(ref.text[i])]] = uint64_t(ref.text[i]);

    return ref;
}

// ############################# CONSTRUCTION #############################

// verifies the data structures of an index, the reverted text and the suffix array against the naive references
template <typename inp_t, move_r_support support>
void verify_construction(
    const move_rb<support>& index, const inp_t& input, const naive_reference& ref, const std::string& label)
{
    using idx_t = move_rb<support>;
    uint64_t n = input.size();

    // the index of T^R stores no M_Phi, no M_Phi_inv and no rlz encoding of SA^d
    using bwd_t = std::remove_cvref_t<decltype(index.backward_index())>;
    static_assert(!bwd_t::has_mphi);
    static_assert(!bwd_t::has_locate_move);
    static_assert(!bwd_t::has_SA_rlz);

    // a locating index stores the SA samples of the index of T^R
    if constexpr (idx_t::supports_locate) {
        const auto& bwd = index.backward_index();
        uint64_t num_intervals = bwd.M_LF().num_intervals();

        // the SA samples are stored at the run boundaries only (see move_r::run_starts_at)
        for (uint64_t x = 0; x < num_intervals; x++) {
            if (bwd.run_starts_at(x)) { EXPECT_LE(bwd.SA_run_start(x), n); }
            if (bwd.run_ends_at(x)) { EXPECT_LE(bwd.SA_run_end(x), n); }
        }
    }

    // the index stores PSB_L' for every alphabet size
    EXPECT_TRUE(index.has_PSB_L_()) << "sigma = " << index.alphabet_size() + 1;

    // PSO_L' is always built
    EXPECT_FALSE(index.forward_index().PSO_L_().empty());

    // container type the text is reverted to; the width of its symbols must be the width of the input symbols
    // (see move_r::symbol_idx)
    using out_t = std::vector<std::make_unsigned_t<sym_of<inp_t>>>;

    auto verify_revert = [&](const auto& idx, bool reversed) {
        using usym_t = std::make_unsigned_t<sym_of<inp_t>>;

        // the index reverts to unsigned symbols, so a signed input symbol is reinterpreted as unsigned
        auto expected = [&](uint64_t i) {
            sym_of<inp_t> symbol = reversed ? input[n - 1 - i] : input[i];
            usym_t as_unsigned;
            std::memcpy(&as_unsigned, &symbol, sizeof(symbol));
            return uint64_t(as_unsigned);
        };

        verify_parallel_revert<usym_t>(n, expected,
            [&](uint64_t p, uint64_t k) { return idx.template revert<out_t>(p, k); },
            [&](const std::string& file, uint64_t p, uint64_t k) { idx.template revert<usym_t>(file, p, k); },
            std::string(reversed ? "T^R, " : "T, ") + label);
    };

    verify_revert(index.forward_index(), false);
    verify_revert(index.backward_index(), true);

    // the suffix array
    if constexpr (idx_t::supports_multiple_locate) {
        auto sa = index.forward_index().SA_range({ .num_threads = max_num_threads });
        ASSERT_EQ((uint64_t) sa.size(), n + 1);

        for (uint64_t i = 0; i <= n; i++)
            EXPECT_EQ(uint64_t(sa[i]), uint64_t(ref.SA[i])) << "SA[" << i << "], " << label;
    }
}

// ############################# INDEX OPERATIONS #############################

/* returns the input symbols the pattern with the suffix array interval [interval.first, interval.second] and the length
   len can be extended with in the direction dir, each with its number of occurrences (the terminator is not counted) */
inline std::map<uint64_t, uint64_t> reference_extensions(
    const naive_reference& ref, direction_t dir, std::pair<int64_t, int64_t> interval, uint64_t len)
{
    uint64_t n = ref.text.size();
    std::map<uint64_t, uint64_t> extensions;

    for (int64_t i = interval.first; i <= interval.second; i++) {
        uint64_t sa = uint64_t(ref.SA[i]);

        if (dir == LEFT) {
            if (sa == 0) continue; // the terminator is not reported
            extensions[ref.input_symbol[uint64_t(ref.text[sa - 1])]]++;
        } else {
            if (sa + len >= n) continue;
            extensions[ref.input_symbol[uint64_t(ref.text[sa + len])]]++;
        }
    }

    return extensions;
}

// verifies the enumeration of the symbols a pattern can be extended with in the direction dir, with
// for_each_extension() and with prepare_extend_all()/extend_next(); returns false <=> a check failed
template <direction_t dir, typename ctx_t>
bool verify_extensions(
    const naive_reference& ref, ctx_t& ctx, std::pair<int64_t, int64_t> interval, uint64_t len,
    const std::string& op, const std::string& label)
{
    std::map<uint64_t, uint64_t> correct = reference_extensions(ref, dir, interval, len);
    // the symbols reported by for_each_extension with their numbers of occurrences
    std::map<uint64_t, uint64_t> reported;
    // the symbols in the order for_each_extension reports them
    std::vector<uint64_t> order;

    ctx.template for_each_extension<dir, NO_TERM>([&](uint64_t sym, const auto& extended) {
        reported[sym] = extended.num_occ();
        order.emplace_back(sym);
        return true;
    });

    if (reported != correct) {
        ADD_FAILURE() << op << ": for_each_extension<" << (dir == LEFT ? "LEFT" : "RIGHT")
            << "> reported " << reported.size() << " symbols, " << correct.size() << " occur"
            << " (m = " << len << ", " << label << ")";
        return false;
    }

    // the same enumeration with prepare_extend_all() and extend_next()
    std::map<uint64_t, uint64_t> prepared;
    auto extending = ctx.extend_phase();
    extending.template prepare_extend_all<NO_TERM>(dir);

    while (extending.can_extend()) {
        uint64_t sym = extending.next_symbol();
        prepared[sym] = extending.extend_next().num_occ();
    }

    if (prepared != correct) {
        ADD_FAILURE() << op << ": the prepared enumeration in direction "
            << (dir == LEFT ? "LEFT" : "RIGHT") << " differs from for_each_extension"
            << " (m = " << len << ", " << label << ")";
        return false;
    }

    // the symbols must be reported in ascending order of the internal alphabet
    for (uint64_t i = 1; i < order.size(); i++) {
        auto rank_of = [&](uint64_t sym) {
            auto it = ref.internal_symbol.find(sym);
            return it == ref.internal_symbol.end() ? 0 : it->second;
        };

        if (rank_of(order[i - 1]) >= rank_of(order[i])) {
            ADD_FAILURE() << op << ": the extensions are not in the order of the internal alphabet"
                << " (m = " << len << ", " << label << ")";
            return false;
        }
    }

    return true;
}

// verifies the context tables: context_of() must return the context that is reached by extending symbol by symbol, for
// patterns that are longer than the longest stored context
template <typename inp_t, move_r_support support>
void verify_context_tables(
    const move_rb<support>& index, const inp_t& input, const std::string& label)
{
    uint64_t n = input.size();
    // the length of the longest stored context
    uint64_t len = index.context_tables_max_length();
    // no context tables are stored, or the input is too short
    if (!index.has_context_tables() || len == 0 || n < len + 2) return;

    std::uniform_int_distribution<uint64_t> length_distrib(len,
        std::max<uint64_t>(len, std::min<uint64_t>(context_check_max_length_factor * len, context_check_max_length)));

    for (uint64_t q = 0; q < context_check_num_patterns; q++) {
        uint64_t m = std::min<uint64_t>(length_distrib(gen), n);
        std::uniform_int_distribution<uint64_t> pos_distrib(0, n - m);
        uint64_t pos = pos_distrib(gen);
        inp_t P(input.begin() + pos, input.begin() + pos + m);

        // the context of P, computed by extending symbol by symbol
        auto slow = index.template empty_context<COUNT>();
        bool occurs = true;

        for (uint64_t i = P.size(); i > 0 && occurs; i--) {
            auto [next, ok] = slow.template extend<LEFT>(P[i - 1]);
            occurs = ok;
            if (ok) slow = std::move(next);
        }

        ASSERT_TRUE(occurs) << "a substring of the input does not occur in it, " << label;

        // the context of P, computed with context_of() (uses the context tables, see move_rb::context_of)
        auto [fast, found] = index.template context_of<COUNT>(P);
        ASSERT_TRUE(found) << "context_of() missed a substring of the input, " << label;
        ASSERT_EQ(fast.num_occ(), slow.num_occ()) << "context_of() returned the context of another pattern";
        ASSERT_EQ(fast.pattern_length(), P.size());
    }
}

/**
 * @brief performs random sequences of extensions to the left and to the right over the substrings of the input; after
 *        every extension, the suffix array intervals of the matched pattern in T and T^R, its occurrences and the
 *        symbols it can be extended with are verified against the naive references
 * @param absent a symbol that does not occur in the input
 * @param thorough false <=> the index was loaded from a stream or built from a cache (fewer sequences are performed)
 */
template <typename inp_t, move_r_support support>
void verify_extend(const move_rb<support>& index, const inp_t& input,
    const naive_reference& ref, sym_of<inp_t> absent, const std::string& label, bool thorough)
{
    // the operations of a sequence
    enum operation_t : uint64_t { _extend_left, _extend_right };

    using idx_t = move_rb<support>;
    static constexpr query_support_t query_support = idx_t::supports_locate ? LOCATE : COUNT;
    uint64_t n = input.size();

    uint64_t num_sequences = thorough ? std::clamp<uint64_t>(std::min(n / input_symbols_per_sequence,
        max_reference_symbols / (n * num_ops_per_sequence)), min_num_sequences, max_num_sequences)
        : num_sequences_not_thorough;

    // [0..num_sequences-1] the seed of the random number generator of each sequence
    std::vector<uint64_t> seeds(num_sequences);
    for (uint64_t& seed : seeds) seed = gen();

    #pragma omp parallel for num_threads(max_num_threads), schedule(dynamic,1)
    for (uint64_t cur_sequence = 0; cur_sequence < num_sequences; cur_sequence++) {
        std::mt19937_64 gen_sequence(seeds[cur_sequence]);
        std::uniform_int_distribution<uint64_t> pos_distrib(0, n - 1);
        std::uniform_int_distribution<uint64_t> op_distrib(_extend_left, _extend_right);

        // the currently matched pattern is always the substring input[pos, pos + len), so every extension
        // succeeds
        uint64_t pos = pos_distrib(gen_sequence);
        uint64_t len = 0;
        auto ctx = index.template empty_context<query_support>();

        // verifies the context of the matched pattern; returns false <=> a check failed
        auto verify = [&](const std::string& op) {
            std::vector<int32_t> P(ref.text.begin() + pos, ref.text.begin() + pos + len);
            std::vector<int32_t> P_rev(P.rbegin(), P.rend());
            auto [b, e] = ctx.forward_sa_interval();
            auto [b_R, e_R] = ctx.backward_sa_interval();
            auto [b_ref, e_ref] = reference_sa_interval(ref.SA, ref.text, P);
            auto [b_R_ref, e_R_ref] = reference_sa_interval(ref.SA_rev, ref.text_rev, P_rev);

            bool correct_intervals =
                (int64_t) ctx.pattern_length() == (int64_t) len &&
                (int64_t) b == b_ref && (int64_t) e == e_ref &&
                (int64_t) b_R == b_R_ref && (int64_t) e_R == e_R_ref;
            EXPECT_TRUE(correct_intervals) << op << ": [" << b << "," << e << "] vs ["
                << b_ref << "," << e_ref << "], reverse [" << b_R << "," << e_R << "] vs [" << b_R_ref << "," << e_R_ref << "]" << " (" << label << ")";
            if (!correct_intervals) return false;

            // the symbols the pattern can be extended with
            if (!verify_extensions<LEFT>(ref, ctx, { b_ref, e_ref }, len, op, label)) return false;
            if (!verify_extensions<RIGHT>(ref, ctx, { b_ref, e_ref }, len, op, label)) return false;

            // the pattern cannot be extended with a symbol that does not occur in the input
            if (!ref.internal_symbol.contains(symbol_bit_pattern(absent))) {
                auto [ctx_absent, occurs_absent] = ctx.template extend<LEFT>(absent);
                EXPECT_FALSE(occurs_absent) << op << ": extend<LEFT> by a symbol that does not occur, " << label;
                if (occurs_absent) return false;

                auto [ctx_r, occurs_r] = ctx.template extend<RIGHT>(absent);
                EXPECT_FALSE(occurs_r) << op << ": extend<RIGHT> by a symbol that does not occur, " << label;
                if (occurs_r) return false;
            }

            // the occurrences (the empty pattern occurs at every position and is skipped)
            if constexpr (query_support == LOCATE) {
                if (len != 0) {
                    if constexpr (idx_t::supports_multiple_locate) {
                        auto reported = ctx.locate_phase().locate();
                        std::vector<uint64_t> occ(reported.begin(), reported.end());
                        std::vector<uint64_t> correct;

                        for (int64_t i = b_ref; i <= e_ref; i++) correct.emplace_back(ref.SA[i]);
                        std::sort(occ.begin(), occ.end());
                        std::sort(correct.begin(), correct.end());
                        EXPECT_EQ(occ, correct) << op;
                        if (occ != correct) return false;
                    } else {
                        // sampled_occ() must report one of the occurrences
                        uint64_t occ = ctx.locate_phase().sampled_occ();
                        bool is_occurrence = false;

                        for (int64_t i = b_ref; i <= e_ref; i++)
                            if (uint64_t(ref.SA[i]) == occ) is_occurrence = true;

                        EXPECT_TRUE(is_occurrence) << op << ": " << occ
                            << " is not an occurrence of the matched pattern, " << label;
                        if (!is_occurrence) return false;
                    }
                }
            }

            return true;
        };

        for (uint64_t cur_op = 0; cur_op < num_ops_per_sequence; cur_op++) {
            bool valid = true;

            switch (operation_t(op_distrib(gen_sequence))) {
                case _extend_left: {
                    if (pos == 0) continue;
                    pos--; len++;
                    auto [ctx_ext, occurs] = ctx.template extend<LEFT>(input[pos]);
                    EXPECT_TRUE(occurs) << "extend<LEFT> at " << pos << ", " << label;
                    if (!occurs) { valid = false; break; }
                    ctx = ctx_ext;
                    valid = verify("extend<LEFT>");
                    break;
                }
                case _extend_right: {
                    if (pos + len == n) continue;
                    len++;
                    auto [ctx_ext, occurs] = ctx.template extend<RIGHT>(input[pos + len - 1]);
                    EXPECT_TRUE(occurs) << "extend<RIGHT> at " << (pos + len - 1) << ", " << label;
                    if (!occurs) { valid = false; break; }
                    ctx = ctx_ext;
                    valid = verify("extend<RIGHT>");
                    break;
                }
            }

            if (!valid) break;
        }
    }

    if (thorough) verify_context_tables(index, input, label);
}

// ############################# APPROXIMATE PATTERN MATCHING #############################

/**
 * @brief checks the text form of a search scheme: parse_search_scheme returns the scheme; with probability 1 /
 *        changed_option_inverse_probability, also a randomly changed scheme (see randomly_changed_scheme), which is
 *        parsed iff it satisfies the rules of parse_search_scheme, else std::runtime_error is thrown
 * @param scheme the search scheme
 * @param gen_query random number generator
 */
inline void verify_search_scheme_text(const search_scheme_t& scheme, std::mt19937_64& gen_query)
{
    const std::string text = search_scheme_text(scheme);
    EXPECT_TRUE(equal_search_schemes(parse_search_scheme(text), scheme)) << "parse_search_scheme of\n" << text;
    if (gen_query() % changed_option_inverse_probability != 0) return;
    const search_scheme_t changed = randomly_changed_scheme(scheme, gen_query);
    const std::string changed_text = search_scheme_text(changed);

    if (satisfies_scheme_rules(changed)) {
        EXPECT_TRUE(equal_search_schemes(parse_search_scheme(changed_text), changed))
            << "parse_search_scheme of\n" << changed_text;
    } else {
        EXPECT_THROW(parse_search_scheme(changed_text), std::runtime_error) << "parse_search_scheme of\n" << changed_text;
    }
}

/**
 * @brief checks that the rules of an error model are parsed into the model they were written from (see
 *        random_model_t::options and parse_model_options)
 * @param parsed the parsed model
 * @param model the model
 * @param m the pattern length
 */
inline void verify_parsed_model(const apm_model_t& parsed, const random_model_t& model, uint64_t m)
{
    // the number of rules of each kind parsed so far
    uint64_t num_costs = 0, num_counters = 0, num_classes = 0;
    EXPECT_EQ(parsed.iupac, model.iupac);
    EXPECT_EQ(parsed.quality, model.quality);
    EXPECT_EQ(parsed.tau, model.tau);

    for (const model_rule_t& rule : model.rules) {
        const std::string what = rule.option() + " " + rule.text();
        apm_range_t range;

        if (rule.kind == model_rule_t::_cost) {
            ASSERT_LT(num_costs, parsed.costs.size()) << what;
            const apm_cost_rule_t& cost = parsed.costs[num_costs++];
            EXPECT_TRUE(cost.ops == rule.ops && cost.cost == rule.value && cost.from == rule.from && cost.to == rule.to) << what;
            range = cost.range;
        } else if (rule.kind == model_rule_t::_counter) {
            ASSERT_LT(num_counters, parsed.counters.size()) << what;
            const apm_counter_t& counter = parsed.counters[num_counters++];
            EXPECT_TRUE(counter.ops == rule.ops && counter.max == rule.value && counter.from == rule.from && counter.to == rule.to) << what;
            range = counter.range;
        } else {
            ASSERT_LT(num_classes, parsed.classes.size()) << what;
            const apm_class_t& symbol_class = parsed.classes[num_classes++];
            EXPECT_TRUE(symbol_class.from == rule.from && symbol_class.to == rule.to) << what;
            range = symbol_class.range;
        }

        EXPECT_EQ(range.absolute(m), rule.range.positions(m)) << what << ", m = " << m;
    }

    EXPECT_EQ(num_costs, parsed.costs.size());
    EXPECT_EQ(num_counters, parsed.counters.size());
    EXPECT_EQ(num_classes, parsed.classes.size());
}

/**
 * @brief checks that two compiled models are the same: their pattern, bound, metric, ranks, classes, the costs and the
 *        counters of every operation at every position, the bounds of the counters and the values derived from them
 * @param a the first model
 * @param b the second model
 * @param what the models, for the failure messages
 */
inline void expect_equal_compiled_models(const apm_costs_t& a, const apm_costs_t& b, const std::string& what)
{
    ASSERT_EQ(a.length(), b.length()) << what;
    ASSERT_EQ(a.num_ranks(), b.num_ranks()) << what;
    ASSERT_EQ(a.num_counters(), b.num_counters()) << what;
    ASSERT_EQ(a.counter_words(), b.counter_words()) << what;
    const uint64_t m = a.length(), num_ranks = a.num_ranks();
    EXPECT_TRUE(a.bound() == b.bound() && a.metric() == b.metric() && a.tau() == b.tau()) << what;
    EXPECT_TRUE(a.max_errors() == b.max_errors() && a.max_indels() == b.max_indels()) << what;
    EXPECT_TRUE(a.exact_first() == b.exact_first() && a.exact_last() == b.exact_last()) << what;
    EXPECT_TRUE(a.scores() == b.scores() && a.is_affine() == b.is_affine() && a.opens_at_gap_end() == b.opens_at_gap_end())
        << what;
    EXPECT_TRUE(a.uniform_cost() == b.uniform_cost() && a.has_exact_labels() == b.has_exact_labels()) << what;
    for (uint64_t c = 0; c < num_byte_values; c++) EXPECT_EQ(a.rank(uint8_t(c)), b.rank(uint8_t(c))) << "rank of " << c << ", " << what;
    for (uint64_t j = 0; j < a.num_counters(); j++) EXPECT_EQ(a.counter_bound(j), b.counter_bound(j)) << "counter " << j << ", " << what;

    for (uint64_t i = 0; i < m; i++) {
        const std::string at = "P[" + std::to_string(i) + "], " + what;
        EXPECT_TRUE(a.symbol(i) == b.symbol(i) && a.ins(i) == b.ins(i) && a.ins_open(i) == b.ins_open(i)) << at;

        for (uint64_t r = 0; r < num_ranks; r++) {
            EXPECT_TRUE(a.matches(i, r) == b.matches(i, r) && a.sub(i, r) == b.sub(i, r)) << "rank " << r << ", " << at;
        }
    }

    for (uint64_t x = 0; x <= m; x++) {
        const std::string at = "boundary " + std::to_string(x) + ", " + what;
        EXPECT_TRUE(a.del(x) == b.del(x) && a.del_open(x) == b.del_open(x)) << at;
        for (uint64_t r = 0; r < num_ranks; r++) EXPECT_EQ(a.del(x, r), b.del(x, r)) << "rank " << r << ", " << at;
    }

    a.with_counters([&]<typename counters_t>() {
        for (uint64_t i = 0; i < m; i++) {
            EXPECT_TRUE(a.template sub_count<counters_t>(i) == b.template sub_count<counters_t>(i)
                && a.template ins_count<counters_t>(i) == b.template ins_count<counters_t>(i)
                && a.template ins_open_count<counters_t>(i) == b.template ins_open_count<counters_t>(i))
                << "the counters of P[" << i << "], " << what;
        }

        for (uint64_t x = 0; x <= m; x++) {
            EXPECT_TRUE(a.template del_count<counters_t>(x) == b.template del_count<counters_t>(x)
                && a.template del_open_count<counters_t>(x) == b.template del_open_count<counters_t>(x))
                << "the counters of boundary " << x << ", " << what;
        }
    });
}

/**
 * @brief checks the options of a CRISPR query, read as from the command line: -crispr <s>[,<b>] (malformed with
 *        probability 1 / malformed_crispr_inverse_probability), -score cfd or mit and -min-score, and with probability
 *        1/2 each -pam with a random PAM (see random_crispr_query) and -pam-first, in random order, for count or
 *        locate; they throw usage_error iff the value of -crispr is malformed or there are bulges with count or with
 *        mit; otherwise k is s + b and the distance is the edit distance iff b > 0, the guide is extended by the PAM, and
 *        the model compiled for a random guide on a random strand equals the one compiled from the equivalent rules of
 *        random_crispr_query (-iupac, no error in the PAM and, with bulges, counters of s substitutions, b insertions
 *        and b deletions) with the same score (the score is checked against naive_score_t, see verify_alignments)
 * @param gen random number generator
 */
inline void verify_crispr_options(std::mt19937_64& gen)
{
    auto uniform = [&](uint64_t min, uint64_t max) { return std::uniform_int_distribution<uint64_t>(min, max)(gen); };
    const uint64_t mismatches = uniform(0, max_query_errors);
    const uint64_t bulges = uniform(0, max_crispr_option_bulges);
    const bool mit = gen() % 2 == 0;
    const bool malformed = gen() % malformed_crispr_inverse_probability == 0;
    const bool pam_given = gen() % 2 == 0;
    const bool pam_first = gen() % 2 == 0;
    std::string pam = crispr_options_t().pam;

    if (pam_given) {
        pam.assign(uniform(1, max_random_pam_length), pam_run_base);
        for (char& c : pam) if (gen() % 2 == 0) c = iupac_symbols[uniform(0, iupac_symbols.size() - 1)];
    }

    apm_query_cli_t apm;
    apm.locate = gen() % 2 == 0;
    std::string limits = std::to_string(mismatches);
    if (bulges > 0 || gen() % 2 == 0) limits += "," + std::to_string(bulges);
    if (malformed) limits += ',';
    const std::string name = mit ? "mit" : "cfd";
    const std::string minimum = std::to_string(double(uniform(1, min_score_steps)) / min_score_steps);
    // the options with their values (none: empty)
    std::vector<std::pair<std::string, std::string>> options { {"-crispr", limits}, {"-score", name}, {"-min-score", minimum} };
    if (pam_given) options.emplace_back("-pam", pam);
    if (pam_first) options.emplace_back("-pam-first", "");
    std::shuffle(options.begin(), options.end(), gen);
    // the command and the options with their values
    std::vector<std::string> words { apm.locate ? "locate" : "count" };
    std::string command = words[0];

    for (const auto& [option, value] : options) {
        words.push_back(option);
        command += " " + option;
        if (value.empty()) continue;
        words.push_back(value);
        command += " " + value;
    }

    std::vector<char*> argv;
    for (std::string& word : words) argv.push_back(word.data());

    auto read = [&] {
        cli_arguments args(int(argv.size()), argv.data());
        while (!args.empty()) EXPECT_TRUE(read_apm_query_option(args, args.next(), apm));
        check_apm_query_options(apm);
    };

    SCOPED_TRACE(command);

    if (malformed || (bulges > 0 && (mit || !apm.locate))) {
        EXPECT_THROW(read(), usage_error);
        return;
    }

    ASSERT_NO_THROW(read());
    const distance_metric_t metric = bulges == 0 ? HAMMING_DISTANCE : EDIT_DISTANCE;
    EXPECT_EQ(apm.max_errors, mismatches + bulges);
    EXPECT_EQ(apm.metric, metric);
    EXPECT_EQ(apm.apm_model.score.kind, mit ? APM_SCORE_MIT : APM_SCORE_CFD);
    EXPECT_EQ(apm.err_kind("guide"), ERR_NUM_ERRORS);

    // the rules of the options (see random_crispr_query)
    random_model_t rules;
    rules.iupac = true;
    rules.rules.push_back({ .kind = model_rule_t::_cost, .ops = APM_SUB | APM_INS | APM_DEL, .value = apm_forbidden,
        .range = pam_range_of(pam.size(), pam_first) });

    if (bulges > 0) {
        rules.rules.push_back({ .kind = model_rule_t::_counter, .ops = APM_SUB, .value = mismatches });
        rules.rules.push_back({ .kind = model_rule_t::_counter, .ops = APM_INS, .value = bulges });
        rules.rules.push_back({ .kind = model_rule_t::_counter, .ops = APM_DEL, .value = bulges });
    }

    apm_model_t equivalent = parse_model_options(rules.options());
    equivalent.score = apm.apm_model.score;

    constexpr std::string_view bases = "ACGT";
    std::vector<uint8_t> alphabet(num_byte_values, 0);
    for (uint64_t r = 0; r < bases.size(); r++) alphabet[uint8_t(bases[r])] = uint8_t(r + 1);
    std::string guide(uniform(1, apm_score_tables::guide_length + 1), 'A');
    for (char& base : guide) base = bases[uniform(0, bases.size() - 1)];
    const std::string read_of_guide = pam_first ? pam + guide : guide + pam;
    EXPECT_EQ(apm.pattern_prefix + guide + apm.pattern_suffix, read_of_guide);
    const bool reverse = gen() % 2 == 0;
    const std::string pattern = reverse ? reverse_complement(read_of_guide) : read_of_guide;
    const uint16_t bound = uint16_t(mismatches + bulges);
    const std::string what = "guide " + guide + (reverse ? ", reverse strand" : "");

    // compiles a model for the pattern (none: compiling throws std::invalid_argument)
    auto compiled = [&](const apm_model_t& model) {
        std::optional<apm_costs_t> costs;
        try { costs.emplace(model, pattern, "", reverse, bound, metric, alphabet); } catch (const std::invalid_argument&) {}
        return costs;
    };

    const std::optional<apm_costs_t> of_options = compiled(apm.apm_model), of_rules = compiled(equivalent);
    ASSERT_EQ(of_options.has_value(), of_rules.has_value()) << "compiling throws, " << what;
    if (of_options) expect_equal_compiled_models(*of_options, *of_rules, what);
}

/**
 * @brief checks the dynamic program of the search (see apm_label_band) on up to band_windows_per_query random windows of the text
 *        with a valid alignment. A window W is searched as the text is: P is split into the parts of the scheme at random positions,
 *        and a random search of the scheme reads them. Each step continues the strings W[i, j) against which the steps before it
 *        align their range of P (those that an alignment of P against W can contain); the strings with the same end opposite to
 *        the direction of the step are continued by one dynamic program, which starts with the shortest one and takes over each
 *        longer one in its row. The smallest cost after the last step is at most the reference cost of the window, and equal to it
 *        with exact labels (see apm_costs_t::has_exact_labels). A second band computes its rows up to random rows as the search
 *        does up to a row with an alignment of the whole part (see apm_edit::extend_by_part): every row that it computes or sets
 *        after rows that it skips (see apm_label_band::skip_matches) has the labels of the row that the first band computes from
 *        the row before it, apart from labels that dominate each other
 * @tparam counters_t the type of the packed counters (see apm_costs_t::counter_words)
 * @param costs the compiled model
 * @param T the text
 * @param reference the reference costs of the windows of T (see reference_model_costs)
 * @param scheme the search scheme of the query
 * @param gen random number generator
 * @param what the query, for the failure messages
 */
template <typename counters_t>
void verify_label_band(const apm_costs_t& costs, std::span<const uint8_t> T, const std::vector<std::vector<uint64_t>>& reference,
    const search_scheme_t& scheme, std::mt19937_64& gen, const std::string& what)
{
    using label_t = apm_label_t<counters_t>;

    // the labels of the alignments of the range of P that a search has read against the string W[beg, end) of a window W
    struct context_t {
        uint64_t beg, end;
        std::vector<label_t> labels;
        uint64_t length() const { return end - beg; }
    };

    std::vector<std::pair<uint64_t, uint64_t>> windows; // the windows (start, length) with a valid alignment

    for (uint64_t s = 0; s < reference.size(); s++) {
        for (uint64_t len = 1; len < reference[s].size(); len++) {
            if (reference[s][len] <= costs.bound()) windows.emplace_back(s, len);
        }
    }

    std::shuffle(windows.begin(), windows.end(), gen);
    windows.resize(std::min<uint64_t>(windows.size(), band_windows_per_query));
    const uint64_t m = costs.length(), p = scheme.p;
    const label_t empty = apm_label_band<counters_t>::empty_label(costs);
    apm_label_band<counters_t> band, skipping; // the band with every row computed, and the one with skipped rows
    apm_part_operations_t<counters_t> operations;
    std::vector<uint64_t> bounds; // [0..p] part x is P[bounds[x], bounds[x + 1])
    std::vector<context_t> contexts, next_contexts; // the strings before and after a step
    std::vector<uint8_t> symbols; // symbols[i]: the text symbol of row i
    std::vector<std::span<const label_t>> further; // further[i]: the labels of the string that is taken over in row i

    for (auto [s, len] : windows) {
        const std::span<const uint8_t> W = T.subspan(s, len);
        bounds.resize(m - 1);
        std::iota(bounds.begin(), bounds.end(), 1);
        std::shuffle(bounds.begin(), bounds.end(), gen);
        bounds.resize(p - 1);
        bounds.insert(bounds.end(), {0, m});
        std::sort(bounds.begin(), bounds.end());
        const search_t& S = scheme.S[std::uniform_int_distribution<uint64_t>(0, scheme.S.size() - 1)(gen)];
        const std::vector<direction_t> dirs = apm_step_directions(S);
        std::string where = "the window at " + std::to_string(s) + " of length " + std::to_string(len) + ", parts";
        for (uint64_t bound : bounds) where += " " + std::to_string(bound);
        where += ", search";
        for (const search_step_t& step : S) where += " " + std::to_string(step.part);
        where += ", " + what;

        /* returns whether an alignment of P against W can contain an alignment of P[b, e) against W[i, j): the symbols of P before
           and after the range are aligned against the text symbols before and after the string with at most max_indels() insertions
           and deletions, and no text symbol is deleted before the first or after the last symbol of P */
        auto fits_window = [&](uint64_t b, uint64_t e, uint64_t i, uint64_t j) {
            auto fits = [&](uint64_t num_symbols, uint64_t num_text) {
                if (num_symbols == 0) return num_text == 0;
                return std::max(num_symbols, num_text) - std::min(num_symbols, num_text) <= costs.max_indels();
            };

            return fits(b, i) && fits(m - e, W.size() - j);
        };

        // the search has read P[range_beg, range_end)
        uint64_t range_beg = bounds[S[0].part + (dirs[0] == RIGHT ? 0 : 1)], range_end = range_beg;
        contexts.clear();
        for (uint64_t i = 0; i <= len; i++) if (fits_window(range_beg, range_end, i, i)) contexts.push_back({i, i, {empty}});

        for (uint64_t x = 0; x < p; x++) {
            const uint64_t part = S[x].part;
            const direction_t dir = dirs[x];
            const apm_part_rank_t rank = x == 0 ? APM_FIRST_PART : APM_LATER_PART;
            operations.set(costs, bounds[part], bounds[part + 1], dir);
            band.set_part(costs, operations, rank, costs.max_errors());
            skipping.set_part(costs, operations, rank, costs.max_errors());
            range_beg = std::min(range_beg, bounds[part]);
            range_end = std::max(range_end, bounds[part + 1]);
            // the strings with the same end opposite to the direction of the step follow each other, the shortest one first
            auto fixed_end = [&](const context_t& context) { return dir == RIGHT ? context.beg : context.end; };

            std::sort(contexts.begin(), contexts.end(), [&](const context_t& a, const context_t& b) {
                return fixed_end(a) != fixed_end(b) ? fixed_end(a) < fixed_end(b) : a.length() < b.length();
            });

            next_contexts.clear();

            for (uint64_t first = 0, last = 0; first < contexts.size(); first = last) {
                while (last < contexts.size() && fixed_end(contexts[last]) == fixed_end(contexts[first])) last++;
                const context_t& start = contexts[first];
                const uint64_t depth = contexts[last - 1].length() - start.length();
                band.start(start.labels, depth);
                skipping.start(start.labels, depth);
                // the rows after row 0: one per text symbol that the step can read after the shortest string
                const uint64_t num_rows = std::min(band.num_rows() - 1, dir == RIGHT ? len - start.end : start.beg);
                symbols.resize(num_rows + 1);
                for (uint64_t i = 1; i <= num_rows; i++) symbols[i] = W[dir == RIGHT ? start.end + i - 1 : start.beg - i];
                further.assign(num_rows + 1, {});
                for (uint64_t c = first + 1; c < last; c++) further[contexts[c].length() - start.length()] = contexts[c].labels;
                for (uint64_t i = 1; i <= num_rows; i++) band.compute_row(i, symbols[i], further[i]);
                uint64_t num_computed = 0; // the last row that the band with skipped rows has

                for (uint64_t row = 1; row <= num_rows; row++) {
                    if (row < num_rows && std::bernoulli_distribution()(gen)) continue;

                    while (num_computed < row) {
                        // the first row after num_computed in which a string is taken over is not skipped
                        uint64_t skip_end = row + 1;
                        for (uint64_t y = row; y > num_computed; y--) if (!further[y].empty()) skip_end = y;
                        const uint64_t next = skipping.skip_matches(num_computed, symbols, skip_end);
                        ASSERT_LT(next, skip_end) << "apm_label_band skips row " << skip_end << " after row " << num_computed
                            << " for " << where;
                        if (next == num_computed) skipping.compute_row(next + 1, symbols[next + 1], further[next + 1]);
                        num_computed = std::max(next, num_computed + 1);
                        EXPECT_TRUE(skipping.dominates_row(num_computed, band) && band.dominates_row(num_computed, skipping))
                            << "apm_label_band has other labels in row " << num_computed << " of step " << x
                            << " with skipped rows for " << where;
                    }
                }

                for (uint64_t i = 0; i <= num_rows; i++) {
                    const std::span<const label_t> labels = band.final_labels(i);
                    const uint64_t beg = dir == RIGHT ? start.beg : start.beg - i, end = dir == RIGHT ? start.end + i : start.end;
                    if (labels.empty() || !fits_window(range_beg, range_end, beg, end)) continue;
                    next_contexts.push_back({beg, end, std::vector<label_t>(labels.begin(), labels.end())});
                }
            }

            contexts.swap(next_contexts);
        }

        uint64_t cost = apm_forbidden;
        for (const context_t& context : contexts) for (const label_t& label : context.labels) cost = std::min<uint64_t>(cost, label.cost);
        const uint64_t c = reference[s][len];
        EXPECT_LE(cost, c) << "the smallest cost of apm_label_band exceeds the cost of " << where;
        if (costs.has_exact_labels()) { EXPECT_EQ(cost, c) << "the smallest cost of apm_label_band is not the cost of " << where; }
    }
}

/**
 * @brief checks align_reusing of a model compiled for the edit distance against the reference on a chain of
 *        alignment_windows_per_query windows: the first is a random substring of a sequence of the text, each further
 *        one differs from the one before by one inserted symbol of a sequence or one deleted symbol and reuses the
 *        columns of their common
 *        prefix; the cost and the length of the cheapest valid alignment against a prefix of a window and against the
 *        whole window (see apm_window_part_t) are those of the reference, and the CIGAR of the alignment has its cost
 *        and, with a score, reaches the threshold; on the reverse strand, the reference aligns the read against the
 *        reverse complement of each prefix, under the rules as given
 * @param costs the compiled model
 * @param text the text
 * @param read the read: P, or on the reverse strand the reverse complement of P
 * @param reverse_strand whether P is the reverse complement of the read
 * @param model_costs the naive model of the read (see naive_model)
 * @param score the naive score of the read (nullptr: the model has no score)
 * @param gen random number generator
 * @param what the query, for the failure messages
 */
inline void verify_alignments(const apm_costs_t& costs, const apm_text_t& text, std::span<const uint8_t> read,
    bool reverse_strand, const naive_model_costs& model_costs, const naive_score_t* score, std::mt19937_64& gen,
    const std::string& what)
{
    auto uniform = [&](uint64_t min, uint64_t max) { return std::uniform_int_distribution<uint64_t>(min, max)(gen); };
    const uint64_t bound = model_costs.bound, none = bound + 1;
    const uint64_t n = text.T.size();
    // the symbols of the sequences of the text (without their separators)
    std::vector<uint8_t> symbols;
    for (uint64_t i = 0; i < n; i++) if (text.in_one_sequence(i, 1)) symbols.push_back(text.T[i]);
    symbols = distinct_symbols(symbols);
    const uint64_t first = uniform(0, n - 1);
    if (!text.in_one_sequence(first, 1)) return;

    /* returns the reference costs of the read against the prefixes of the window M: [0..|M|] the cost of the cheapest
       valid alignment against M[0, len), or none (also for len = 0) */
    auto reference_of = [&](const std::vector<uint8_t>& M) {
        std::vector<uint64_t> result(M.size() + 1, none);
        const std::vector<uint8_t> target = reverse_strand ? reverse_complement_bytes(M) : M;
        const apm_text_t window(target, false, 0);

        // the reference costs of the windows of target that start at s (see reference_model_costs)
        std::vector<std::vector<uint64_t>> windows;
        if (score == nullptr) windows = reference_model_costs(window, read, model_costs, EDIT_DISTANCE);

        auto costs_from = [&](uint64_t s) {
            return score != nullptr ? reference_scored_prefixes(read, window.T.subspan(s), model_costs, *score) : windows[s];
        };

        if (!reverse_strand) {
            const std::vector<uint64_t> prefixes = costs_from(0);
            for (uint64_t len = 1; len < std::min(prefixes.size(), result.size()); len++) result[len] = prefixes[len];
        } else {
            // M[0, len) is aligned as the window of target of length len that starts at |M| - len
            for (uint64_t len = 1; len <= M.size(); len++) {
                const std::vector<uint64_t> prefixes = costs_from(M.size() - len);
                if (len < prefixes.size()) result[len] = prefixes[len];
            }
        }

        return result;
    };

    // checks that the CIGAR of P against M[0, len) is an alignment with the given cost
    auto verify_cigar = [&](const std::vector<uint8_t>& M, uint64_t len, uint64_t cost, const cigar_t<uint8_t>& cigar,
        const std::string& where) {
        const std::vector<uint8_t> target = reverse_strand ? reverse_complement_bytes(M) : M;
        const apm_text_t window(target, false, 0);
        const cigar_t<uint8_t> read_cigar = reverse_strand ? reverse_complement_cigar(cigar) : cigar;
        EXPECT_EQ(model_cigar_cost(window, read, reverse_strand ? M.size() - len : 0, len, read_cigar, model_costs), cost)
            << "the CIGAR of " << where;
        if (score != nullptr) { EXPECT_TRUE(score->reaches(read_cigar)) << "the score of the CIGAR of " << where; }
    };

    std::vector<uint8_t> M(text.T.begin() + first,
        text.T.begin() + first + uniform(1, std::min(text.sequence_rest(first), costs.length() + bound)));
    std::vector<uint8_t> previous;

    for (uint64_t w = 0; w < alignment_windows_per_query; w++) {
        if (w > 0) {
            previous = M;
            const uint64_t pos = uniform(0, M.size());

            if (pos == M.size() || M.size() == 1 || gen() % 2 == 0) {
                M.insert(M.begin() + pos, symbols[uniform(0, symbols.size() - 1)]);
            } else {
                M.erase(M.begin() + pos);
            }
        }

        const uint64_t reuse = std::ranges::mismatch(previous, M).in2 - M.begin();
        const std::vector<uint64_t> reference = reference_of(M);
        const auto best = std::min_element(reference.begin(), reference.end());
        const std::string where = "the window " + std::to_string(w) + " of length " + std::to_string(M.size())
            + " (prefix " + std::to_string(reuse) + " reused), " + what;
        cigar_t<uint8_t> cigar;
        const auto prefix = costs.align_reusing(M, &cigar, reuse);
        EXPECT_EQ(prefix, (std::pair<uint64_t, uint64_t>{ *best, uint64_t(best - reference.begin()) })) << where;
        if (prefix.first <= bound && prefix.first == *best) verify_cigar(M, prefix.second, prefix.first, cigar, where);

        // the whole window, reusing all of its columns
        const uint64_t whole_cost = reference.back();
        const auto whole = costs.align_reusing(M, &cigar, M.size(), APM_WHOLE_WINDOW);
        EXPECT_EQ(whole, (std::pair<uint64_t, uint64_t>{ whole_cost, whole_cost <= bound ? M.size() : 0 }))
            << "whole window, " << where;
        if (whole.first <= bound && whole.first == whole_cost) verify_cigar(M, M.size(), whole.first, cigar, "whole " + where);
    }
}

/**
 * @brief checks the approximate-matching queries of one pattern against the naive references: with the Hamming distance
 *        count_hamming_dist, count_hamming_dist_histogram, locate, locate<CIGAR> (the occurrences and every CIGAR) and
 *        locate_strand, with which move-rb writes its alignments, with the edit distance count_edit_dist,
 *        count_edit_dist_histogram, locate or locate<CIGAR> and locate_strand (see verify_edit_occurrences, or with an
 *        error model: every occurrence is a valid alignment with the reported cost and lies in one sequence, every
 *        valid alignment that starts at p has an occurrence in its sequence with at most its cost that starts at most
 *        2 * max_errors() + 1 positions away, and no position is reported twice, or, if no error is possible at the
 *        last symbol of P (see apm_costs_t::exact_last), exactly one occurrence ends at every end of a valid alignment,
 *        with the smallest cost of these alignments, and no other one is reported, else, if none is possible at its
 *        first symbol, the same for the starts; on the reverse strand, the cost of an alignment is that of the read
 *        against the reverse complement of the window, under the rules as given; see also verify_label_band); the
 *        queries must throw std::invalid_argument if the pattern is too short for the search scheme (see
 *        fits_search_scheme; without an error model only for k > 0, the exact search does not use the scheme), if the
 *        k of the scheme is smaller than the one the error model needs, or if the index has no byte alphabet and the
 *        query uses the edit distance or a model
 *
 * Let e = max_query_errors, or min(max_query_errors, m / pattern_symbols_per_query_error) on a text with more than
 * max_exhaustive_query_input_size symbols. Without an error model, k is drawn from [0, min(m, e)]. With an error model
 * (see random_error_model), its options are parsed (see verify_parsed_model; with probability 1 /
 * changed_option_inverse_probability, one value is changed instead, and parsing must throw std::invalid_argument iff
 * the value is invalid, see is_valid_model_value), compiled for the pattern on a random strand with a random quality
 * and a random cost bound in [0, e * max_model_cost], or in [0, e] on a text with more than
 * max_exhaustive_query_input_size symbols (compiling must throw std::invalid_argument iff a rule has symbols for
 * operations that do not allow them or there are too many counters), and k is the largest number of errors of the model
 * (with probability 1 / too_few_errors_inverse_probability less). With probability 1/2, the cost bound is instead the
 * cost of the cheapest alignment of the pattern against the window of the text from which the pattern was drawn or, if
 * this cost exceeds the largest cost bound, that of a random window with a valid alignment. With probability 1 /
 * score_inverse_probability,
 * eligible Hamming and short edit queries use a random score instead (see random_score, naive_score_t), the edit
 * queries with rules of gap openings in ranges (see random_opening_rules) and with factors of the insertions and the
 * deletions relative to a guide, which only restrict the alignments, or to P, which set their costs. On a text with planted copies of a guide,
 * half of the edit queries with an error model are CRISPR-like queries of the guide instead (see random_crispr_query),
 * whose PAM must be exact (see apm_costs_t::exact_first). The search scheme is drawn for k (see random_search_scheme,
 * verify_search_scheme_text); with probability 1/2, a query with an error model also has a scheme drawn for each smaller
 * number of errors (see apm_params_t::core_schemes).
 *
 * @param index the index
 * @param text the text of the index
 * @param P the pattern (a CRISPR-like query replaces it)
 * @param window the window of the text from which P was drawn (see pattern_of_window)
 * @param planted_guide the guide whose copies are planted in the text (see planted_guide_text), or empty
 * @param metric the distance metric
 * @param with_model whether the query has a random error model
 * @param gen_query random number generator
 * @param label the parameters of the index, for the failure messages
 */
template <typename idx_t>
void verify_apm_query(const idx_t& index, const apm_text_t& text, std::span<const uint8_t> P,
    text_window_t window, const std::string& planted_guide, distance_metric_t metric, bool with_model, std::mt19937_64& gen_query,
    const std::string& label)
{
    auto uniform = [&](uint64_t min, uint64_t max) { return std::uniform_int_distribution<uint64_t>(min, max)(gen_query); };
    // whether P is the reverse complement of the read
    const bool reverse_strand = with_model && gen_query() % 2 == 0;
    // a CRISPR-like query of the planted guide
    std::optional<crispr_query_t> crispr;
    if (with_model && metric == EDIT_DISTANCE && !planted_guide.empty() && gen_query() % 2 == 0)
        crispr = random_crispr_query(planted_guide, reverse_strand, gen_query);
    if (crispr) P = byte_span(crispr->pattern);
    const uint64_t m = P.size();
    const std::vector<uint8_t> pattern(P.begin(), P.end());
    /* the read and the text the reference aligns it against: on the reverse strand, P is the reverse complement of the
       read, and the reference aligns the read against the reverse complement of the text under the rules as given, so
       that it does not depend on how apm_costs_t::compile mirrors them; the window of P at pos of length len is the
       reverse complement of the window of read_text at read_pos(pos, len), and read_cigar turns the CIGAR of P against
       a window into the CIGAR of the read against the reverse complement of the window */
    const std::vector<uint8_t> read = reverse_strand ? reverse_complement_bytes(P) : pattern;
    const std::vector<uint8_t> text_rc = reverse_strand ? reverse_complement_bytes(text.T) : std::vector<uint8_t>();
    const apm_text_t read_text = reverse_strand ? text.reverse_complemented(text_rc) : text;
    auto read_pos = [&](uint64_t pos, uint64_t len) { return reverse_strand ? text.T.size() - pos - len : pos; };
    auto read_cigar = [&](const cigar_t<uint8_t>& cigar) {
        return reverse_strand ? reverse_complement_cigar(cigar) : cigar;
    };
    apm_params_t params = random_apm_params(gen_query);
    const bool byte_alphabet = index.forward_index().byte_alphabet;
    // the error model, its cost bound and the quality of the read
    apm_model_t parsed;
    uint64_t bound = 0;
    std::string quality;
    std::optional<apm_costs_t> costs;
    naive_model_costs model_costs;
    std::optional<naive_score_t> score;
    std::string model_text; // the options of the model, for the failure messages
    // the largest number of errors of the query (see pattern_symbols_per_query_error)
    const bool exhaustive_allowed = text.T.size() <= max_exhaustive_query_input_size;
    const uint64_t max_k = exhaustive_allowed ? max_query_errors : std::min(max_query_errors, m / pattern_symbols_per_query_error);
    // the k of the search scheme, and the smallest one the query accepts
    uint64_t k = uniform(0, std::min(m, max_k));
    uint64_t required_k = 0;

    const bool gapped_score = metric == EDIT_DISTANCE && exhaustive_allowed && 0 < m && m <= apm_score_tables::guide_length
        && std::ranges::find(P, uint8_t('-')) == P.end();

    if (with_model && !crispr && (metric == HAMMING_DISTANCE || gapped_score) && byte_alphabet
        && gen_query() % score_inverse_probability == 0) {
        random_model_t model;
        model.iupac = gen_query() % 2 == 0;
        if (gapped_score) model.rules = random_opening_rules(m, gen_query);

        if (gapped_score && gen_query() % score_counters_inverse_probability == 0) {
            for (const apm_op_t op : { APM_INS, APM_DEL })
                model.rules.push_back({ .kind = model_rule_t::_counter, .ops = op, .value = uniform(0, max_model_counter) });
        }
        // the factors of the insertions and the deletions are relative to a guide or (with probability 1/2) to P
        const score_gaps_t gaps = !gapped_score ? _gaps_none : gen_query() % 2 == 0 ? _gaps_guide : _gaps_pattern;
        parsed = parse_model_options(model.options());
        parsed.score = random_score(std::string(read.begin(), read.end()), distinct_symbols(read_text.T), gen_query, gaps);
        bound = gaps == _gaps_guide ? uniform(1, std::min(max_gapped_score_bound, m))
            : set_apm_min_score(parsed, parsed.score.min_score, metric);
        model_costs = naive_model(model, read, quality, bound, metric);
        score.emplace(parsed.score, read, read_text.T);

        for (uint64_t i = 0; i < m; i++) {
            for (uint64_t c = 0; c < num_byte_values; c++) {
                if (!model_costs.matches[i][c]) model_costs.sub[i][c] = gaps == _gaps_guide ? 1 : parsed.score.cost_of(score->factors[i][c]);
            }
        }

        // relative to P, an insertion and a deletion have the costs of their factors, unless a counter forbids them
        if (gaps == _gaps_pattern) {
            model_costs.del_of_symbol.assign(m + 1, {});

            for (uint64_t i = 0; i < m; i++) {
                if (model_costs.ins[i] != apm_forbidden) model_costs.ins[i] = parsed.score.cost_of(score->insertions[i]);
            }

            for (uint64_t x = 0; x <= m; x++) {
                for (uint64_t c = 0; c < num_byte_values; c++) {
                    model_costs.del_of_symbol[x][c] = model_costs.del[x] == apm_forbidden ? apm_forbidden
                        : parsed.score.cost_of(score->deletions[x][c]);
                }
            }
        }
    } else if (with_model) {
        // the symbols of the symbol sets of the rules: the symbols of the text and of P, without the syntax of the rules
        std::string symbols;
        for (uint8_t c : distinct_symbols(read_text.T)) symbols += char(c);
        for (uint8_t c : distinct_symbols(read)) if (symbols.find(char(c)) == std::string::npos) symbols += char(c);
        std::erase_if(symbols, [](char c) { return model_syntax_symbols.find(c) != std::string_view::npos; });
        const random_model_t model = crispr ? crispr->model : random_error_model(symbols, m, gen_query);
        std::vector<std::pair<std::string, std::string>> options = model.options();
        for (const auto& [option, value] : options) model_text += " " + option + " " + value;

        if (!crispr && gen_query() % changed_option_inverse_probability == 0) {
            verify_crispr_options(gen_query);
            auto& [option, value] = options[uniform(0, options.size() - 1)];
            value = randomly_changed_value(value, gen_query);

            if (is_valid_model_value(option, value)) {
                EXPECT_NO_THROW(parse_model_options(options)) << option << " " << value;
            } else {
                EXPECT_THROW(parse_model_options(options), std::invalid_argument) << option << " " << value;
            }

            return;
        }

        parsed = parse_model_options(options);
        ASSERT_NO_FATAL_FAILURE(verify_parsed_model(parsed, model, m));
        quality = random_quality(m, gen_query);
        const uint64_t max_bound = exhaustive_allowed ? max_k * max_model_cost : max_k;
        bound = crispr ? crispr->bound : uniform(0, max_bound);

        if (!byte_alphabet || model.has_disallowed_symbols() || model.has_too_many_counters()) {
            EXPECT_THROW(apm_costs_t(parsed, pattern, quality, reverse_strand, bound, metric,
                index.forward_index().map_int()), std::invalid_argument) << label;
            return;
        }

        model_costs = naive_model(model, read, quality, bound, metric);

        /* with probability 1/2, the bound is the cost of the cheapest alignment of P against the window from which P was drawn or,
           if this cost exceeds the largest bound, that of the cheapest valid alignment of a random window that has one */
        if (!crispr && gen_query() % 2 == 0) {
            const naive_model_costs widest = naive_model(model, read, quality, max_bound, metric);
            const std::vector<std::vector<uint64_t>> costs_of_windows = reference_model_costs(read_text, read, widest, metric);
            const uint64_t pos = read_pos(window.pos, window.length);
            std::vector<uint64_t> valid_costs; // the cost of the cheapest alignment of each window that has one within bound

            for (const std::vector<uint64_t>& costs_of_window : costs_of_windows) {
                const uint64_t cost = costs_of_window.empty() ? bound + 1
                    : *std::min_element(costs_of_window.begin(), costs_of_window.end());
                if (cost <= bound) valid_costs.push_back(cost);
            }

            if (pos < costs_of_windows.size() && window.length < costs_of_windows[pos].size()
                && costs_of_windows[pos][window.length] <= max_bound) {
                bound = costs_of_windows[pos][window.length];
            } else if (!valid_costs.empty()) {
                bound = valid_costs[uniform(0, valid_costs.size() - 1)];
            }

            model_costs = naive_model(model, read, quality, bound, metric);
        }
    }

    if (with_model) {
        costs.emplace(parsed, pattern, quality, reverse_strand, bound, metric, index.forward_index().map_int());
        if (crispr) { EXPECT_TRUE(crispr->pam_last ? costs->exact_last() : costs->exact_first()) << "the PAM is not exact, " << label; }
        // the searches of a model with more errors take too long
        if (costs->max_errors() > max_query_errors) return;
        params.costs = &*costs;
        required_k = costs->max_errors();
        k = required_k > 0 && gen_query() % too_few_errors_inverse_probability == 0 ? uniform(0, required_k - 1)
            : required_k;
    }

    const search_scheme_t scheme = random_search_scheme(k, gen_query);
    ASSERT_NO_FATAL_FAILURE(verify_search_scheme_text(scheme, gen_query));
    // the search schemes for fewer errors of a query with an error model (see apm_params_t::core_schemes)
    std::vector<search_scheme_t> core_schemes;
    std::vector<const search_scheme_t*> core_scheme_pointers;

    if (with_model && gen_query() % 2 == 0) {
        for (uint64_t errors = 0; errors < k; errors++) core_schemes.emplace_back(random_search_scheme(errors, gen_query));
        for (const search_scheme_t& core : core_schemes) core_scheme_pointers.emplace_back(&core);
        params.core_schemes = core_scheme_pointers;
    }

    const bool throws = (!fits_search_scheme(m, scheme) && (k > 0 || with_model)) || k < required_k
        || (metric == EDIT_DISTANCE && !byte_alphabet);
    const std::string what = std::string(metric == HAMMING_DISTANCE ? "Hamming" : "edit") + " distance, m = "
        + std::to_string(m) + ", k = " + std::to_string(k) + ", p = " + std::to_string(scheme.p)
        + (with_model ? ", bound " + std::to_string(model_costs.bound) + "," + model_text : "")
        + (reverse_strand ? ", reverse strand" : "") + ", " + label;

    // returns the reference costs of the windows of the text from those of the windows of read_text
    auto reference_of_windows = [&](const std::vector<std::vector<uint64_t>>& costs) {
        return reverse_strand ? costs_of_reverse_complements(costs, model_costs.bound + 1) : costs;
    };

    // checks that the CIGAR of each occurrence in one sequence is an alignment with its cost (reports the first that is not)
    auto verify_cigars = [&](const std::vector<aprx_occ_t<CIGAR>>& occ, const std::vector<cigar_t<uint8_t>>& cigars) {
        for (const auto& o : occ) {
            if (!text.in_one_sequence(o.pos(), o.len())) continue; // reported with the occurrences
            const uint64_t cost = with_model ? model_cigar_cost(read_text, read, read_pos(o.pos(), o.len()), o.len(),
                read_cigar(cigars[o.cig_idx]), model_costs)
                : num_cigar_edits(P.data(), m, text.T.data() + o.pos(), o.len(), cigars[o.cig_idx]);

            if (cost != o.err()) {
                ADD_FAILURE() << "the CIGAR of the occurrence at " << o.pos() << " of length " << o.len() << " has cost "
                    << cost << ", not " << o.err() << ", " << what;
                return;
            }
            if (metric == EDIT_DISTANCE && score) {
                EXPECT_TRUE(score->reaches(read_cigar(cigars[o.cig_idx]))) << "score of the alignment at " << o.pos() << ", " << what;
            }
        }
    };

    /* returns the occurrences of P as move-rb writes them with -sam, -bam, -paf, -bed or -strings (see locate_strand); the
       rules of the error model are those of all patterns or (with probability 1/2, and always if the model has none,
       since the rules of all patterns are then no error model, for which the search scheme was drawn) those of P
       (-rules) */
    auto locate_as_cli = [&] {
        std::vector<aprx_occ_t<>> occ;

        if constexpr (idx_t::supports_multiple_locate) {
            apm_query_cli_t apm;
            apm.metric = metric;
            apm.max_errors = with_model ? bound : k;
            apm.apm_model = parsed;
            use_search_scheme(apm, scheme);

            if (with_model && (parsed.is_default() || gen_query() % 2 == 0)) {
                apm_model_t& rules = apm.pattern_models["P"];
                std::swap(rules.costs, apm.apm_model.costs);
                std::swap(rules.counters, apm.apm_model.counters);
                std::swap(rules.classes, apm.apm_model.classes);
            }

            strand_occurrences_t<CIGAR> strand;
            locate_strand<CIGAR>(apm, index, "P", std::string(P.begin(), P.end()), quality, reverse_strand, strand);
            verify_cigars(strand.occurrences, strand.cigars);
            for (const auto& o : strand.occurrences) {
                occ.emplace_back(o.pos(), o.len(), o.err());
                if (strand.err_kind == ERR_NUM_ERRORS) { EXPECT_EQ(o.err(), num_errors(strand.cigars[o.cig_idx])) << what; }
            }

            EXPECT_EQ(strand.scores.size(), score ? strand.cigars.size() : 0) << what;

            for (uint64_t c = 0; c < strand.scores.size(); c++)
                EXPECT_FLOAT_EQ(strand.scores[c], float(score->score_of(read_cigar(strand.cigars[c])))) << what;
        }

        return occ;
    };

    // checks that query() throws std::invalid_argument iff throws, and returns whether it does not throw
    auto runs = [&](auto query) {
        if (!throws) return true;
        EXPECT_THROW(query(), std::invalid_argument) << what;
        return false;
    };

    if (metric == HAMMING_DISTANCE) {
        // the occurrences of the reference, in increasing order of their positions
        std::vector<aprx_occ_t<>> correct;

        if (!with_model) {
            correct = reference_hamming_occurrences(text, P, k);
        } else if (!throws) {
            const auto reference = reference_of_windows(reference_model_costs(read_text, read, model_costs, metric));

            for (uint64_t s = 0; s + m <= text.T.size(); s++) {
                if (m >= reference[s].size() || reference[s][m] > model_costs.bound) continue;
                if (score && !score->reaches(read_text.T.subspan(read_pos(s, m), m), model_costs)) continue;
                correct.emplace_back(s, m, reference[s][m]);
            }
        }

        // [0..k] (with a model [0..bound]) histogram[e] = the number of occurrences with e errors
        std::vector<uint64_t> histogram((with_model ? model_costs.bound : k) + 1, 0);
        for (const aprx_occ_t<>& o : correct) histogram[o.err()]++;

        if (runs([&] { index.count_hamming_dist(pattern, scheme, params); }))
            EXPECT_EQ(index.count_hamming_dist(pattern, scheme, params), correct.size()) << what;
        if (runs([&] { index.count_hamming_dist_histogram(pattern, scheme, params); }))
            EXPECT_EQ(index.count_hamming_dist_histogram(pattern, scheme, params), histogram) << what;

        if constexpr (idx_t::supports_multiple_locate) {
            if (runs([&] { index.locate(pattern, scheme, HAMMING_DISTANCE, params); })) {
                auto occ = index.locate(pattern, scheme, HAMMING_DISTANCE, params);
                std::sort(occ.begin(), occ.end());
                EXPECT_EQ(occ, correct) << what;
            }

            std::vector<aprx_occ_t<CIGAR>> occ_cigar;

            if (runs([&] { index.template locate<CIGAR>(pattern, scheme, HAMMING_DISTANCE, occ_cigar, params); })) {
                const auto cigars = index.template locate<CIGAR>(pattern, scheme, HAMMING_DISTANCE, occ_cigar, params);
                verify_cigars(occ_cigar, cigars);
                std::vector<aprx_occ_t<>> occ;
                for (const auto& o : occ_cigar) occ.emplace_back(o.pos(), o.len(), o.err());
                std::sort(occ.begin(), occ.end());
                EXPECT_EQ(occ, correct) << "with CIGARs, " << what;
                EXPECT_EQ(locate_as_cli(), correct) << "locate_strand, " << what;
            }
        }

        return;
    }

    /* count_edit_dist_histogram counts the occurrences that locate reports by their numbers of errors (compared with
       locate below); each of them is a naive occurrence with at most its errors (see reference_edit_occurrences), so
       for every e, at most as many have at most e errors as naive occurrences. It does not take an error model. */
    std::vector<aprx_occ_t<>> reference;
    std::vector<uint64_t> counted;

    if (with_model) {
        EXPECT_THROW(index.count_edit_dist(pattern, scheme, params), std::invalid_argument) << what;
    } else if (runs([&] { index.count_edit_dist_histogram(pattern, scheme, params); })) {
        counted = index.count_edit_dist_histogram(pattern, scheme, params);
        reference = reference_edit_occurrences(text, P, k);
        std::vector<uint64_t> naive(k + 1, 0);
        for (const aprx_occ_t<>& o : reference) naive[o.err()]++;
        uint64_t sum_counted = 0, sum_naive = 0;
        EXPECT_EQ(counted.size(), k + 1) << what;

        for (uint64_t e = 0; e < counted.size() && e <= k; e++) {
            sum_counted += counted[e];
            sum_naive += naive[e];
            EXPECT_LE(sum_counted, sum_naive) << "occurrences with at most " << e << " errors, " << what;
        }
        EXPECT_EQ(index.count_edit_dist(pattern, scheme, params), sum_counted) << what;
    }

    if constexpr (idx_t::supports_multiple_locate) {
        std::vector<aprx_occ_t<>> occ;
        std::vector<aprx_occ_t<CIGAR>> occ_cigar;
        std::vector<cigar_t<uint8_t>> cigars;
        const bool with_cigar = gen_query() % 2 == 0;

        if (with_cigar) {
            if (!runs([&] { index.template locate<CIGAR>(pattern, scheme, EDIT_DISTANCE, occ_cigar, params); })) return;
            cigars = index.template locate<CIGAR>(pattern, scheme, EDIT_DISTANCE, occ_cigar, params);
            for (const auto& o : occ_cigar) occ.emplace_back(o.pos(), o.len(), o.err());
        } else {
            if (!runs([&] { index.locate(pattern, scheme, EDIT_DISTANCE, params); })) return;
            occ = index.locate(pattern, scheme, EDIT_DISTANCE, params);
        }

        verify_cigars(occ_cigar, cigars);
        std::sort(occ.begin(), occ.end());

        if (!with_model) {
            // count_edit_dist_histogram counts as locate without CIGARs
            const std::vector<aprx_occ_t<>> occ_plain = with_cigar ? index.locate(pattern, scheme, EDIT_DISTANCE, params) : occ;
            std::vector<uint64_t> located(k + 1, 0);
            for (const aprx_occ_t<>& o : occ_plain) located[o.err()]++;
            EXPECT_EQ(counted, located) << "count_edit_dist_histogram, " << what;
            verify_edit_occurrences(occ, reference, P, text, k);
            verify_edit_occurrences(locate_as_cli(), reference, P, text, k);
            return;
        }

        std::vector<std::vector<uint64_t>> read_reference;

        if (score) {
            for (uint64_t s = 0; s < read_text.T.size(); s++) read_reference.push_back(reference_scored_prefixes(read,
                read_text.T.subspan(s, read_text.sequence_rest(s)), model_costs, *score));
        } else {
            read_reference = reference_model_costs(read_text, read, model_costs, metric);
        }

        const std::vector<std::vector<uint64_t>> reference = reference_of_windows(read_reference);
        // with the type of the counters of the search (see apm_edit::select_strings_model)
        auto verify_band = [&]<typename counters_t>() { verify_label_band<counters_t>(*costs, text.T, reference, scheme, gen_query, what); };
        if (costs->num_counters() == 0) verify_band.template operator()<apm_no_counters>();
        else costs->with_counters(verify_band);
        verify_alignments(*costs, text, read, reverse_strand, model_costs, score ? &*score : nullptr, gen_query, what);
        const uint64_t max_shift = 2 * costs->max_errors() + 1;
        const uint64_t none = model_costs.bound + 1;
        // the occurrences are reported by their ends or by their starts (see apm_params_t::costs)
        const bool by_end = costs->exact_last(), by_start = !by_end && costs->exact_first();
        // [0..n] best[x] = the smallest cost of a valid alignment that ends (by_end) or else starts at x, or none
        std::vector<uint64_t> best(text.T.size() + 1, none);

        for (uint64_t s = 0; s < text.T.size(); s++) {
            for (uint64_t len = 1; len < reference[s].size(); len++) {
                uint64_t& cost = best[by_end ? s + len : s];
                cost = std::min(cost, reference[s][len]);
            }
        }

        // checks the occurrences of locate or of locate_strand (source: which of the two, for the failure messages)
        auto verify_model_occurrences = [&](std::vector<aprx_occ_t<>> occ, const std::string& source) {
            std::sort(occ.begin(), occ.end());
            // with by_end or by_start: [0..n] reported[x] = the cost of the occurrence that ends or starts at x, or none
            std::vector<uint64_t> reported(text.T.size() + 1, none);

            for (uint64_t x = 0; x < occ.size(); x++) {
                const aprx_occ_t<>& o = occ[x];
                const bool valid = o.pos() < text.T.size() && o.len() < reference[o.pos()].size()
                    && reference[o.pos()][o.len()] == o.err();
                EXPECT_TRUE(valid) << "the occurrence at " << o.pos() << " of length " << o.len() << " with cost "
                    << o.err() << " is no valid alignment, " << source;

                if (!by_end && !by_start) {
                    EXPECT_FALSE(x > 0 && occ[x - 1].pos() == o.pos()) << "position " << o.pos() << " is reported twice, " << source;
                } else if (valid) {
                    const uint64_t at = by_end ? o.pos() + o.len() : o.pos();
                    EXPECT_EQ(reported[at], none) << (by_end ? "end " : "start ") << at << " is reported twice, " << source;
                    reported[at] = o.err();
                }
            }

            for (uint64_t x = 0; (by_end || by_start) && x <= text.T.size(); x++) {
                if (reported[x] == best[x]) continue;
                ADD_FAILURE() << "the cheapest valid alignment that " << (by_end ? "ends" : "starts") << " at " << x
                    << " has cost " << best[x] << ", the occurrence reported there " << reported[x] << " (" << none << ": none), " << source;
                break;
            }

            // the reported occurrences in [s - max_shift, s + max_shift] as a window over occ
            uint64_t next = 0;

            for (uint64_t s = 0; s < text.T.size(); s++) {
                const uint64_t cheapest = *std::min_element(reference[s].begin(), reference[s].end());
                if (cheapest > model_costs.bound) continue;
                while (next < occ.size() && occ[next].pos() + max_shift < s) next++;
                bool covered = false;

                for (uint64_t x = next; x < occ.size() && occ[x].pos() <= s + max_shift && !covered; x++) {
                    const uint64_t first = std::min<uint64_t>(occ[x].pos(), s), last = std::max<uint64_t>(occ[x].pos(), s);
                    covered = occ[x].err() <= cheapest && text.in_one_sequence(first, last - first + 1);
                }

                EXPECT_TRUE(covered) << "the alignment at " << s << " with cost " << cheapest << " has no occurrence in its sequence at most "
                    << max_shift << " positions away with at most its cost, " << source;
            }
        };

        verify_model_occurrences(occ, what);
        verify_model_occurrences(locate_as_cli(), "locate_strand, " + what);
    }
}

/**
 * @brief checks the approximate-matching queries of an index of a byte input with random patterns drawn from the input
 *        (see random_pattern): the queries of every kind (see query_kind_t and verify_apm_query), with an error model
 *        and the edit distance only if the index locates all occurrences; the numbers of queries are those of the
 *        constants of verify_queries
 * @param symbols the symbols the edits of the patterns draw from (see edit_symbols)
 * @param sequence_starts the starting positions of the sequences of the input (empty: the input is one sequence)
 * @param planted_guide the guide whose copies are planted in the input (see planted_guide_text), or empty
 * @param thorough false <=> the index was loaded from a stream or built from a cache (fewer queries are performed)
 */
template <typename inp_t, move_r_support support>
void verify_queries(const move_rb<support>& index, const inp_t& input,
    const std::vector<sym_of<inp_t>>& symbols, const std::vector<uint64_t>& sequence_starts,
    const std::string& planted_guide, const std::string& label, bool thorough)
{
    using idx_t = move_rb<support>;
    const uint64_t n = input.size();

    // returns the number of queries of a kind whose naive reference reads about reference_symbols symbols per query
    auto num_queries = [&](uint64_t reference_symbols) {
        return thorough ? std::clamp<uint64_t>(std::min(n / input_symbols_per_query, max_reference_symbols / reference_symbols),
            min_num_queries, max_num_queries) : num_queries_not_thorough;
    };

    if constexpr (sizeof(sym_of<inp_t>) != 1) return;
    const uint64_t num_model_queries = std::min(num_queries(n), max_model_reference_symbols / (n * max_pattern_length));
    // [0.._num_query_kinds-1] the number of queries of each kind
    std::array<uint64_t, _num_query_kinds> count {};
    count[_hamming_query] = num_queries(n);
    count[_edit_query] = num_queries(n * max_pattern_length);
    count[_hamming_model_query] = num_model_queries;
    count[_edit_model_query] = idx_t::supports_multiple_locate ? num_model_queries : 0;

    // the kind of each query, and the seed of its random number generator
    std::vector<std::pair<query_kind_t, uint64_t>> queries;

    for (uint64_t kind = 0; kind < _num_query_kinds; kind++) {
        for (uint64_t q = 0; q < count[kind]; q++) queries.emplace_back(query_kind_t(kind), gen());
    }

    if constexpr (sizeof(sym_of<inp_t>) == 1) {
        #pragma omp parallel for num_threads(max_num_threads), schedule(dynamic,1)
        for (uint64_t cur_query = 0; cur_query < queries.size(); cur_query++) {
            const auto [kind, seed] = queries[cur_query];
            std::mt19937_64 gen_query(seed);

            // an exception of a query is reported as a failure instead of leaving the parallel region
            try {
                const apm_text_t text(byte_span(input), !sequence_starts.empty(), uint8_t(fasta_separator_symbol));
                const bool with_model = kind == _hamming_model_query || kind == _edit_model_query;
                const bool whole_text_allowed = !with_model
                    && n * std::min(n, n / index.num_bwt_runs()) <= max_whole_text_pattern_steps;
                const text_window_t window = random_window(input, max_pattern_length,
                    whole_text_allowed ? whole_text_inverse_probability : 0, sequence_starts, gen_query);
                const inp_t pattern = pattern_of_window(input, window, symbols, gen_query);
                if (pattern.empty()) continue;
                const distance_metric_t metric = kind == _hamming_query || kind == _hamming_model_query
                    ? HAMMING_DISTANCE : EDIT_DISTANCE;
                verify_apm_query(index, text, byte_span(pattern), window, planted_guide, metric, with_model, gen_query, label);
            } catch (const std::exception& e) {
                ADD_FAILURE() << "a query of kind " << kind << " threw: " << e.what() << ", " << label;
            }
        }
    }
}

// a match of a pattern reported by report_long_mems: its position in the pattern, its length and its number of
// occurrences
struct reported_match_t {
    uint64_t pos = 0;
    uint64_t len = 0;
    uint64_t count = 0;
};

// [0..|patterns|-1] the matches of each pattern
using matches_t = std::vector<std::vector<reported_match_t>>;

/* report_long_mems over several patterns, in both directions and with and without kmer_context_table: its MEMs, its
   matching statistics (see the parameter report_position) and its k-MEMs must equal the naive ones, and with LOCATE, the
   sampled occurrence of the context of each MEM must be an occurrence of it */
template <typename inp_t, move_r_support support>
void verify_report_long_mems(const move_rb<support>& index, const inp_t& input,
    const std::vector<sym_of<inp_t>>& symbols, const std::string& label)
{
    using idx_t = move_rb<support>;
    uint64_t n = input.size();
    const uint64_t num_patterns = std::min(max_reference_symbols / (n * max_pattern_length), mems_num_patterns);
    std::mt19937_64 gen_query(gen());
    std::vector<inp_t> patterns(num_patterns);
    for (inp_t& pattern : patterns) pattern = random_pattern(input, max_pattern_length, 0, symbols, {}, gen_query);
    const uint64_t min_length = 1 + gen_query() % mems_max_min_length;

    const uint64_t min_occ = 2 + gen_query() % (max_kmem_min_occ - 1);
    /* [0..num_patterns-1] the references of each pattern: its MEMs; for each position i, the longest string that ends at
       i (ms_ref) and the one that starts at i (ms_rev_ref, from right to left) and occurs in the input; its k-MEMs for k
       = min_occ; the MEMs and the k-MEMs also in decreasing order of their positions */
    matches_t mems_ref(num_patterns), ms_ref(num_patterns), kmems_ref(num_patterns);
    matches_t mems_rev_ref(num_patterns), ms_rev_ref(num_patterns), kmems_rev_ref(num_patterns);

    // returns the number of occurrences of P[i..i + l - 1] in the input (the empty string is a prefix of the n + 1
    // suffixes of T$)
    auto count_of = [&](const inp_t& P, uint64_t i, uint64_t l) {
        if (l == 0) return n + 1;
        uint64_t count = 0;
        for (uint64_t p = 0; p + l <= n; p++) count += std::equal(P.begin() + i, P.begin() + i + l, input.begin() + p);
        return count;
    };

    /* sets longest[i] and longest_k[i] to the length of the longest string starting at P[i] that occurs at least once
       and at least min_occ times, and count[i] and count_k[i] to their numbers of occurrences (a MEM or a k-MEM starts at
       i iff it is not contained in the one starting at i - 1, see reference_mem_starts) */
    auto longest_occurring = [&](const inp_t& P, std::vector<uint64_t>& longest, std::vector<uint64_t>& count,
        std::vector<uint64_t>& longest_k, std::vector<uint64_t>& count_k) {
        const uint64_t m = P.size();
        longest.assign(m, 0);
        longest_k.assign(m, 0);
        count.assign(m, n + 1);
        count_k.assign(m, n + 1);

        for (uint64_t i = 0; i < m; i++) {
            // the occurrences of P[i..i + l - 1]
            std::vector<uint64_t> pos;
            for (uint64_t p = 0; p < n; p++) if (input[p] == P[i]) pos.push_back(p);

            for (uint64_t l = 1; !pos.empty(); l++) {
                if (pos.size() >= min_occ) { longest_k[i] = l; count_k[i] = pos.size(); }
                longest[i] = l;
                count[i] = pos.size();
                if (i + l == m) break;
                std::erase_if(pos, [&](uint64_t p) { return p + l == n || input[p + l] != P[i + l]; });
            }
        }
    };

    for (uint64_t j = 0; j < num_patterns; j++) {
        const inp_t& P = patterns[j];
        const uint64_t m = P.size();
        std::vector<uint64_t> longest, count, longest_k, count_k;
        longest_occurring(P, longest, count, longest_k, count_k);
        for (uint64_t i : reference_mem_starts(longest, min_length)) mems_ref[j].push_back({ i, longest[i], count[i] });
        for (uint64_t i : reference_mem_starts(longest_k, min_length)) kmems_ref[j].push_back({ i, longest_k[i], count_k[i] });
        for (uint64_t i = m; i-- > 0;) ms_rev_ref[j].push_back({ i, longest[i], count[i] });

        // the longest string that ends at e starts at the smallest s whose longest string reaches e
        for (uint64_t e = 0, s = 0; e < m; e++) {
            while (s <= e && s + longest[s] <= e) s++;
            ms_ref[j].push_back({ s, e + 1 - s, count_of(P, s, e + 1 - s) });
        }

        mems_rev_ref[j].assign(mems_ref[j].rbegin(), mems_ref[j].rend());
        kmems_rev_ref[j].assign(kmems_ref[j].rbegin(), kmems_ref[j].rend());
    }

    // compares the matches of each pattern with the references; returns false <=> they differ
    auto compare = [&](const matches_t& matches, const matches_t& ref, const std::string& variant) {
        for (uint64_t j = 0; j < num_patterns; j++) {
            EXPECT_EQ(matches[j].size(), ref[j].size()) << "pattern " << j << ", " << variant << ", " << label;
            if (matches[j].size() != ref[j].size()) return false;

            for (uint64_t i = 0; i < ref[j].size(); i++) {
                EXPECT_EQ(matches[j][i].pos, ref[j][i].pos) << "pattern " << j << ", " << variant << ", " << label;
                EXPECT_EQ(matches[j][i].len, ref[j][i].len) << "pattern " << j << ", " << variant << ", " << label;
                EXPECT_EQ(matches[j][i].count, ref[j][i].count) << "pattern " << j << ", " << variant << ", " << label;

                if (matches[j][i].pos != ref[j][i].pos || matches[j][i].len != ref[j][i].len ||
                    matches[j][i].count != ref[j][i].count) return false;
            }
        }

        return true;
    };

    const uint64_t num_interleaved = 1 + gen_query() % mems_max_num_interleaved;

    for (uint64_t k : { uint64_t { 0 }, 1 + gen_query() % mems_max_kmer_length }) {
        kmer_context_table<idx_t> kmers(index, k, 1);
        const std::string variant = "k = " + std::to_string(kmers.k()) + ", min_length = " + std::to_string(min_length)
            + ", " + std::to_string(num_interleaved) + " in flight";
        matches_t mems(num_patterns);
        matches_t ms(num_patterns);
        std::vector<uint64_t> done(num_patterns, 0);

        report_long_mems<COUNT>(index, patterns, min_length,
            [&](uint64_t j, uint64_t pos, uint64_t len, auto& ctx) { mems[j].push_back({ pos, len, ctx.num_occ() }); },
            [&](uint64_t j) { done[j]++; }, num_interleaved, kmers.empty() ? nullptr : &kmers);

        if (!compare(mems, mems_ref, "mems, " + variant)) return;
        EXPECT_EQ(done, std::vector<uint64_t>(num_patterns, 1)) << variant << ", " << label;

        report_long_mems<COUNT>(index, patterns, 1, [](uint64_t, uint64_t, uint64_t, auto&) {}, [](uint64_t) {},
            num_interleaved, kmers.empty() ? nullptr : &kmers,
            [&](uint64_t j, uint64_t i, uint64_t len, uint64_t count, const auto*) {
                ms[j].push_back({ i + 1 - len, len, count });
            });

        if (!compare(ms, ms_ref, "matching statistics, " + variant)) return;

        // mirrored: the candidates are starting positions, processed from right to left
        matches_t mems_rev(num_patterns);
        matches_t ms_rev(num_patterns);

        report_long_mems<COUNT, RIGHT>(index, patterns, min_length,
            [&](uint64_t j, uint64_t pos, uint64_t len, auto& ctx) { mems_rev[j].push_back({ pos, len, ctx.num_occ() }); },
            [](uint64_t) {}, num_interleaved, kmers.empty() ? nullptr : &kmers);

        if (!compare(mems_rev, mems_rev_ref, "mems from right to left, " + variant)) return;

        report_long_mems<COUNT, RIGHT>(index, patterns, 1, [](uint64_t, uint64_t, uint64_t, auto&) {}, [](uint64_t) {},
            num_interleaved, kmers.empty() ? nullptr : &kmers,
            [&](uint64_t j, uint64_t i, uint64_t len, uint64_t count, const auto*) { ms_rev[j].push_back({ i, len, count }); });

        if (!compare(ms_rev, ms_rev_ref, "matching statistics from right to left, " + variant)) return;

        // the k-MEMs, in both directions
        matches_t kmems(num_patterns);
        matches_t kmems_rev(num_patterns);

        report_long_mems<COUNT>(index, patterns, min_length,
            [&](uint64_t j, uint64_t pos, uint64_t len, auto& ctx) { kmems[j].push_back({ pos, len, ctx.num_occ() }); },
            [](uint64_t) {}, num_interleaved, kmers.empty() ? nullptr : &kmers, nullptr, min_occ);

        if (!compare(kmems, kmems_ref, std::to_string(min_occ) + "-mems, " + variant)) return;

        report_long_mems<COUNT, RIGHT>(index, patterns, min_length,
            [&](uint64_t j, uint64_t pos, uint64_t len, auto& ctx) { kmems_rev[j].push_back({ pos, len, ctx.num_occ() }); },
            [](uint64_t) {}, num_interleaved, kmers.empty() ? nullptr : &kmers, nullptr, min_occ);

        if (!compare(kmems_rev, kmems_rev_ref, std::to_string(min_occ) + "-mems from right to left, " + variant)) return;
    }

    if constexpr (idx_t::supports_locate) {
        matches_t mems(num_patterns);

        report_long_mems<LOCATE>(index, patterns, min_length,
            [&](uint64_t j, uint64_t pos, uint64_t len, auto& ctx) {
                mems[j].push_back({ pos, len, ctx.num_occ() });
                const uint64_t occ = ctx.locate_phase().sampled_occ();
                EXPECT_LE(occ + len, n) << label;
                if (occ + len > n) return;
                EXPECT_TRUE(std::equal(patterns[j].begin() + pos, patterns[j].begin() + pos + len, input.begin() + occ))
                    << "occurrence " << occ << " of the MEM at " << pos << " of pattern " << j << ", " << label;
            }, [](uint64_t) {}, num_interleaved);

        compare(mems, mems_ref, "mems with LOCATE");
    }
}

// ############################# TEST DRIVERS #############################

/**
 * @brief builds one random move_rb index and checks every operation it supports, also on the indexes built from the
 *        pfp cache and loaded from a stream; drawn are the input (a byte input split into sequences, with planted
 *        copies of a guide or as the text of a random FASTA file, an integer input with a large alphabet, see the
 *        constants above), random documents (see draw_documents) of an index that locates all occurrences, the
 *        construction mode, the input source (file or memory), the balancing parameter, the number of threads, the
 *        order of the alphabet, the context tables and the samples of revert; the checks are the construction (see
 *        verify_construction), extend (see verify_extend), report_long_mems (see verify_report_long_mems), the
 *        documents and the queries (see verify_queries)
 * @tparam inp_t the container type of the input
 * @param min_n the smallest length of the input
 * @param max_n the largest length of the input
 */
template <typename inp_t, move_r_support support>
void build_and_verify_move_rb(uint64_t min_n, uint64_t max_n)
{
    using sym_t = sym_of<inp_t>;
    using idx_t = move_rb<support>;
    static constexpr bool byte_input = sizeof(sym_t) == 1;

    inp_t input;
    // the starting positions of the sequences of a byte input (empty: the input is one sequence)
    std::vector<uint64_t> sequence_starts;
    // the guide whose copies are planted in the input (see planted_guide_text), or empty
    std::string planted_guide;
    // in the FASTA mode: the FASTA file the input is the text of (see random_fasta_input) and its scan (see scan_fasta)
    fasta_input_file fasta;
    fasta_scan_t fasta_scan;

    if constexpr (byte_input) {
        if (gen() % fasta_inverse_probability == 0) {
            fasta = random_fasta_input(min_n, max_n, gen);
            if (!fasta.path.empty()) input = inp_t(fasta.text.begin(), fasta.text.end());
        }

        if (fasta.path.empty()) {
            random_input_alphabet alphabet(gen);
            const bool with_sequences = gen() % sequences_inverse_probability == 0;
            if (with_sequences) alphabet.remove(uint8_t(fasta_separator_symbol));

            // the guide is used by the queries with an error model, of which an input of min_n symbols has some
            if (min_n * max_pattern_length <= max_model_reference_symbols && gen() % planted_guide_inverse_probability == 0) {
                planted_guide = random_guide(gen);
                input = planted_guide_text<inp_t>(planted_guide, random_log_uniform_size(min_n, max_n, gen), gen);
            } else {
                input = alphabet.template input<inp_t>(min_n, max_n, gen);
            }

            if (with_sequences) sequence_starts = split_into_sequences(input, gen);
        }
    } else {
        const uint64_t large_sigma = move_r_params {}.min_sigma_L_prev_min;
        const integer_alphabet<sym_t> alphabet = min_n >= large_alphabet_symbol_occurrences * large_sigma
            ? random_integer_alphabet<sym_t>(large_sigma, max_n / large_alphabet_symbol_occurrences, gen)
            : random_integer_alphabet<sym_t>(1, max_n, gen);
        input = random_text<inp_t>(min_n, max_n, alphabet.sigma, alphabet, gen);
    }

    uint64_t n = input.size();
    // the symbols the edits of the patterns draw from; the last one does not occur in the input (see edit_symbols)
    const std::vector<sym_t> symbols = edit_symbols(input);
    // a symbol that does not occur in the input (one that occurs, if a byte input contains all 256 byte values)
    const sym_t absent = symbols.back();
    // the sequences of the index
    fasta_sequence_data sequence_data;
    std::vector<std::string> sequence_names(sequence_starts.size());
    if (!sequence_starts.empty()) sequence_data.set_sequences(n + 1, sequence_starts, sequence_names, uint8_t(fasta_separator_symbol));

    move_r_params params {
        .mode = _suffix_array,
        .num_threads = random_num_threads(),
        .a = min_balancing_parameter
            + uint64_t(std::min(a_distrib(gen), double(max_balancing_parameter - min_balancing_parameter))),
        .reorder_alphabet = gen() % 2 == 0,
        .revert_start_samples = revert_start_sample_counts[gen() % revert_start_sample_counts.size()],
        .context_table_share = context_table_shares[gen() % context_table_shares.size()]
    };

    // the documents of the input (none: empty), which only an index that locates all occurrences stores
    document_map documents;

    if (idx_t::supports_multiple_locate && gen() % documents_inverse_probability == 0) {
        documents = random_documents(n + 1, max_document_ranges, gen);
        params.documents = &documents;
    }

    // use the prefix-free parsing for large enough inputs (see pfp_inverse_probability), else one of the two in-memory
    // modes
    const bool use_pfp = n >= min_pfp_input_size && gen() % pfp_inverse_probability == 0;
    if (!use_pfp) params.mode = gen() % 2 == 0 ? _suffix_array : _suffix_array_space;
    else params.mode = _pfp;

    // the index of a FASTA file is built from the file; half of the other byte inputs are written to a file (see
    // write_random_format) and the index is built from the file (the pfp cache is written only for an input file, see
    // move_r::pfp_cache_path)
    std::string input_file = fasta.path;

    if (byte_input && input_file.empty() && gen() % 2 == 0) {
        input_file = temporary_file_path("move-rb-test-");
        write_random_format(input_file, { reinterpret_cast<const char*>(input.data()), n * sizeof(sym_t) }, gen);
    }

    params.input_file = input_file;

    /* in the FASTA mode, the prefix-free parsing reads the file once with probability 1/2 and scans it (see
       fasta_input_t::read_once), else the file is scanned before (see scan_fasta) */
    if (!fasta.path.empty()) {
        params.fasta.separator = uint8_t(fasta_separator_symbol);

        if (params.mode == _pfp && gen() % 2 == 0) {
            params.fasta.read_once = &fasta_scan;
        } else {
            fasta_scan = scan_fasta({ fasta.path }, fasta_separator_symbol, true, params.num_threads);
            params.fasta.text_len = fasta_scan.text_size;
            params.fasta.byte_freqs = fasta_scan.freq.data();
            params.fasta.index_samples = fasta_scan.samples.data();
            params.fasta.num_index_samples = fasta_scan.samples.size();
            params.fasta.sequences = &fasta_scan.data;
        }
    }

    // empty container with which the symbol type is passed to the constructor if the input is read from a file
    inp_t symbol_type;

    auto make = [&]() {
        idx_t built(input_file.empty() ? input : symbol_type, params, false);
        if (sequence_data.has_sequences()) built.set_fasta_sequence_data(sequence_data);
        else if (!fasta.path.empty()) built.set_fasta_sequence_data(fasta_scan.data);
        return built;
    };

    idx_t index = make();

    // the sequences of a FASTA file (known after the construction that reads it once)
    if (!fasta.path.empty()) {
        EXPECT_EQ(fasta_scan.text_size, n) << "the length of the text of the FASTA file";
        for (uint64_t j = 0; j < fasta_scan.data.num_sequences(); j++) sequence_starts.push_back(fasta_scan.data.sequence_start(j));
    }

    naive_reference ref = build_naive_reference<idx_t>(index, input);

    // parameters of the index, appended to the failure messages
    std::string label = std::string("support ") + std::to_string(int(support))
        + ", " + std::to_string(8 * sizeof(sym_t)) + "-bit symbols"
        + ", n = " + std::to_string(n)
        + ", sigma = " + std::to_string(index.alphabet_size() + 1)
        + ", a = " + std::to_string(params.a)
        + ", mode " + (params.mode == _pfp ? "pfp"
            : (params.mode == _suffix_array ? "suffix-array" : "suffix-array-space"))
        + (!fasta.path.empty() ? (params.fasta.read_once != nullptr ? ", from a FASTA file read once" : ", from a FASTA file")
            : input_file.empty() ? ", from memory" : ", from a file")
        + ", " + std::to_string(params.num_threads) + " threads"
        + (params.reorder_alphabet ? ", reordered" : ", not reordered")
        + ", revert starts " + std::to_string(params.revert_start_samples)
        + ", context share " + std::to_string(params.context_table_share)
        + (sequence_starts.empty() ? "" : ", " + std::to_string(sequence_starts.size()) + " sequences")
        + (planted_guide.empty() ? "" : ", planted guide " + planted_guide)
        + (params.documents != nullptr ? ", " + std::to_string(documents.num_documents()) + " documents in "
            + std::to_string(documents.num_ranges()) + " ranges" : "");

    /* checks the operations of an index built from the input; not thorough (an index built from the cache or loaded
       from a stream, see verify_extend): fewer sequences of extensions and fewer queries, and not report_long_mems */
    auto verify_operations = [&](const idx_t& idx, bool thorough) {
        verify_extend(idx, input, ref, absent, label, thorough);
        if (thorough) verify_report_long_mems(idx, input, symbols, label);

        if constexpr (idx_t::supports_multiple_locate) {
            if (params.documents != nullptr) {
                verify_documents(idx.forward_index(), idx.documents(), input, ref.text, ref.SA, documents, "", 0, 0, label, gen);
            }
        }

        verify_queries(idx, input, symbols, sequence_starts, planted_guide, label, thorough);
    };

    verify_construction(index, input, ref, label);
    verify_operations(index, true);

    // build a second index from the pfp cache (the RLBWT and the SA samples) written by the first
    // construction and verify it against the references
    if (params.mode == _pfp && !input_file.empty()) {
        EXPECT_TRUE(std::filesystem::exists(move_r<>::pfp_cache_path(input_file, _pfp))) << "the cache was not written";
        EXPECT_TRUE(std::filesystem::exists(move_r<>::pfp_cache_path(input_file, _pfp, true)))
            << "the reverse cache was not written";

        // the cache stores the length and the sequences of the text of a FASTA file
        if (!fasta.path.empty()) {
            params.fasta = fasta_input_t { .text_len = fasta_scan.text_size, .separator = uint8_t(fasta_separator_symbol),
                .sequences = &fasta_scan.data };
        }

        idx_t from_cache = make();
        verify_construction(from_cache, input, ref, label + ", read back from the cache");
        verify_operations(from_cache, false);
    }

    // verify the index after a serialize/load round-trip (it is serialized to the same bytes again)
    std::stringstream stream;
    index.serialize(stream);
    const std::string serialized = stream.str();
    idx_t loaded;
    loaded.load(stream);
    std::stringstream reserialized;
    loaded.serialize(reserialized);
    EXPECT_TRUE(reserialized.str() == serialized) << "the loaded index is serialized to other bytes, " << label;
    verify_construction(loaded, input, ref, label + ", loaded from a stream");
    verify_operations(loaded, false);

    // remove the input file, its caches and the temporary files of the prefix-free parsing
    if (!input_file.empty()) remove_temporary_input(input_file);
}

/* runs build_and_verify_move_rb in the fuzz iteration i with the container type number
   (i / iterations_per_input_type) mod (number of types) of the input: std::string, std::vector<uint8_t>,
   std::vector<int8_t> (byte alphabets), std::vector<uint32_t>, std::vector<int32_t> (integer alphabets) */
template <move_r_support supp>
void cycle_input_types(uint64_t i, uint64_t min_n = min_input_size, uint64_t max_n = max_input_size)
{
    // the number of input types
    constexpr uint64_t num_input_types = 5;

    switch ((i / iterations_per_input_type) % num_input_types) {
        case 0: build_and_verify_move_rb<std::string, supp>(min_n, max_n); break;
        case 1: build_and_verify_move_rb<std::vector<uint8_t>, supp>(min_n, max_n); break;
        case 2: build_and_verify_move_rb<std::vector<int8_t>, supp>(min_n, max_n); break;
        case 3: build_and_verify_move_rb<std::vector<uint32_t>, supp>(min_n, max_n); break;
        case 4: build_and_verify_move_rb<std::vector<int32_t>, supp>(min_n, max_n); break;
    }
}

/* the instantiations of cycle_input_types, declared (prefix extern) or defined (empty prefix);
   tests/test-move-rb-instantiations.cpp is compiled once per support */
#define TEST_MOVE_RB_CYCLE_INPUT_TYPES(prefix, supp) \
    prefix template void cycle_input_types<supp>(uint64_t, uint64_t, uint64_t);
TEST_MOVE_RB_CYCLE_INPUT_TYPES(extern, _locate_move)
TEST_MOVE_RB_CYCLE_INPUT_TYPES(extern, _locate_rlzsa)
TEST_MOVE_RB_CYCLE_INPUT_TYPES(extern, _count)
TEST_MOVE_RB_CYCLE_INPUT_TYPES(extern, _locate_one)

// the number of supports (see cycle_profiles)
inline constexpr uint64_t num_supports = 4;

/**
 * @brief runs cycle_input_types in the fuzz iteration i with one of the four supports, which changes every
 *        iterations_per_support iterations
 * @param i the iteration
 * @param min_n the smallest length of the input
 * @param max_n the largest length of the input
 */
inline void cycle_profiles(uint64_t i, uint64_t min_n = min_input_size, uint64_t max_n = max_input_size)
{
    switch ((i / iterations_per_support) % num_supports) {
        case 0: cycle_input_types<_locate_move>(i, min_n, max_n); break;
        case 1: cycle_input_types<_locate_rlzsa>(i, min_n, max_n); break;
        case 2: cycle_input_types<_count>(i, min_n, max_n); break;
        case 3: cycle_input_types<_locate_one>(i, min_n, max_n); break;
    }
}

#endif // MOVE_R_TESTS_TEST_MOVE_RB_COMMON_HPP
