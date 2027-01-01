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
 * @file test-patterns.hpp
 * @brief random patterns, search schemes and error models for the tests
 */

#ifndef MOVE_R_TESTS_TEST_PATTERNS_HPP
#define MOVE_R_TESTS_TEST_PATTERNS_HPP

#include <algorithm>
#include <array>
#include <bit>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <functional>
#include <iomanip>
#include <limits>
#include <random>
#include <regex>
#include <sstream>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <move_rb/apm/model/costs.hpp>
#include <move_rb/apm/schemes/default_scheme.hpp>
#include "test-inputs.hpp"

// ############################# PATTERNS #############################

// apply_random_edits draws max_edits from [0, |pattern| / pattern_symbols_per_max_edit]
inline constexpr uint64_t pattern_symbols_per_max_edit = 2;

/**
 * @brief applies k random edits to a pattern, with k drawn from [0, max_edits] and max_edits drawn from
 *        [0, |pattern| / pattern_symbols_per_max_edit]: the substitution of one symbol, or the insertion or the
 *        deletion of a few consecutive symbols (a log-uniform number of at most the number of bits of |pattern|); the
 *        inserted and substituted symbols are consecutive symbols of input or, if symbols is not empty, with
 *        probability 1/2 drawn uniformly from symbols
 * @tparam inp_t container of the pattern and of the input (e.g. std::string or std::vector<int32_t>)
 * @tparam gen_t random number generator type
 * @param pattern the pattern, edited in place (a non-empty pattern remains non-empty)
 * @param input the input the symbols are drawn from
 * @param gen random number generator
 * @param symbols symbols an edit can insert or substitute (e.g. the distinct symbols of input and symbols that do not
 *        occur in it)
 */
template <typename inp_t, typename gen_t>
inline void apply_random_edits(inp_t& pattern, const inp_t& input, gen_t& gen,
    const std::vector<typename inp_t::value_type>& symbols = {})
{
    uint64_t input_size = input.size();
    uint64_t max_edits = std::uniform_int_distribution<uint64_t>(0, pattern.size() / pattern_symbols_per_max_edit)(gen);
    uint64_t num_edits = std::uniform_int_distribution<uint64_t>(0, max_edits)(gen);

    for (uint64_t k = 0; k < num_edits; k++) {
        auto uniform = [&](uint64_t min, uint64_t max) { return std::uniform_int_distribution<uint64_t>(min, max)(gen); };
        const uint64_t pos = uniform(0, pattern.size() - 1);
        // the number of symbols of an insertion or a deletion
        const uint64_t length = random_log_uniform_size(1, std::bit_width(pattern.size()), gen);
        const bool from_input = symbols.empty() || std::bernoulli_distribution()(gen);
        const uint64_t source = uniform(0, input_size - 1);
        // returns the x-th symbol of the edit
        auto symbol = [&](uint64_t x) { return from_input ? input[(source + x) % input_size] : symbols[uniform(0, symbols.size() - 1)]; };
        // 0: deletion, 1: insertion, 2: substitution (also if the deletion or insertion is not possible)
        const uint64_t edit_type = gen() % 3;

        if (edit_type == 0 && pattern.size() > 1) {
            const uint64_t end = std::min<uint64_t>(pos + std::min<uint64_t>(length, pattern.size() - 1), pattern.size());
            pattern.erase(pattern.begin() + pos, pattern.begin() + end);
        } else if (edit_type == 1 && pattern.size() + length <= input_size) {
            for (uint64_t x = 0; x < length; x++) pattern.insert(pattern.begin() + pos + x, symbol(x));
        } else {
            pattern[pos] = symbol(0);
        }
    }
}

/**
 * @brief returns the starting positions of the occurrences of a pattern in an input, by comparing it at every position
 * @tparam inp_t container of the input and of the pattern (e.g. std::string or std::vector<int32_t>)
 * @param input the input
 * @param pattern the pattern
 * @return the starting positions of the occurrences of pattern in input, in increasing order
 */
template <typename inp_t>
inline std::vector<uint64_t> locate_naive(const inp_t& input, const inp_t& pattern)
{
    std::vector<uint64_t> occurrences;
    uint64_t input_size = input.size();
    uint64_t pattern_length = pattern.size();

    for (uint64_t i = 0; i + pattern_length <= input_size; i++) {
        bool match = true;

        for (uint64_t j = 0; j < pattern_length; j++) {
            if (input[i + j] != pattern[j]) {
                match = false;
                break;
            }
        }

        if (match) occurrences.emplace_back(i);
    }

    return occurrences;
}

// a random pattern gets a symbol that does not occur in the text with probability 1 / absent_symbol_inverse_probability
// (see random_pattern)
inline constexpr uint64_t absent_symbol_inverse_probability = 8;

// the places of a random pattern (see random_pattern)
enum pattern_place_t : uint64_t {
    _place_random,         // a random starting position
    _place_text_start,     // the start of the text
    _place_text_end,       // the end of the text
    _place_sequence_start, // the start of a random sequence
    _place_sequence_end,   // the end of a random sequence
    _num_places
};

/**
 * @brief returns the distinct symbols of a text in increasing order
 * @tparam inp_t container of the text
 */
template <typename inp_t>
inline std::vector<typename inp_t::value_type> distinct_symbols(const inp_t& text)
{
    std::vector<typename inp_t::value_type> symbols(text.begin(), text.end());
    std::sort(symbols.begin(), symbols.end());
    symbols.erase(std::unique(symbols.begin(), symbols.end()), symbols.end());
    return symbols;
}

/**
 * @brief returns the symbols the edits of the random patterns of a text draw from (see apply_random_edits): the distinct
 *        symbols of the text in increasing order and the smallest value of the symbol type that does not occur in the
 *        text (if there is one)
 * @tparam inp_t container of the text
 */
template <typename inp_t>
inline std::vector<typename inp_t::value_type> edit_symbols(const inp_t& text)
{
    using sym_t = typename inp_t::value_type;
    std::vector<sym_t> symbols = distinct_symbols(text);
    sym_t absent = std::numeric_limits<sym_t>::min();

    for (sym_t c : symbols) {
        if (c != absent) break;
        if (absent == std::numeric_limits<sym_t>::max()) return symbols;
        absent++;
    }

    symbols.push_back(absent);
    return symbols;
}

// a substring of a text: text[pos, pos + length)
struct text_window_t {
    uint64_t pos = 0;
    uint64_t length = 0;
};

/**
 * @brief returns a random substring of a text: one of a log-uniform length in [1, max_length] (with probability 1 /
 *        whole_text_inverse_probability, the text length minus a log-uniform number in [0, max_length - 1]) at a random
 *        place (see pattern_place_t, each with the same probability; a substring at the start or at the end of a
 *        non-empty sequence lies in that sequence)
 * @tparam inp_t container of the text
 * @tparam gen_t random number generator type
 * @param text the text (|text| >= 1)
 * @param max_length the largest length of a substring, and the largest difference of the lengths of the text and of a
 *        substring that is drawn as nearly the whole text
 * @param whole_text_inverse_probability see above (0: no substring is drawn as nearly the whole text)
 * @param sequence_starts the starting positions of the sequences of the text in increasing order (empty: the text is
 *        one sequence)
 * @param gen random number generator
 */
template <typename inp_t, typename gen_t>
inline text_window_t random_window(const inp_t& text, uint64_t max_length, uint64_t whole_text_inverse_probability,
    const std::vector<uint64_t>& sequence_starts, gen_t& gen)
{
    auto uniform = [&](uint64_t min, uint64_t max) { return std::uniform_int_distribution<uint64_t>(min, max)(gen); };
    const uint64_t n = text.size();
    const uint64_t length_limit = std::max<uint64_t>(1, std::min(max_length, n));
    const bool whole_text = whole_text_inverse_probability != 0 && gen() % whole_text_inverse_probability == 0;
    uint64_t m = whole_text ? n + 1 - random_log_uniform_size(1, length_limit, gen)
        : random_log_uniform_size(1, length_limit, gen);
    const pattern_place_t place = pattern_place_t(uniform(0, _num_places - 1));
    // the sequence [beg, end) of a substring at the start or at the end of a sequence
    uint64_t beg = 0;
    uint64_t end = n;

    if ((place == _place_sequence_start || place == _place_sequence_end) && !sequence_starts.empty()) {
        const uint64_t j = uniform(0, sequence_starts.size() - 1);
        beg = sequence_starts[j];
        end = j + 1 < sequence_starts.size() ? sequence_starts[j + 1] - 1 : n;
        if (end > beg) m = std::min(m, end - beg);
    }

    switch (place) {
        case _place_random: return {uniform(0, n - m), m};
        case _place_text_start: return {0, m};
        case _place_text_end: return {n - m, m};
        case _place_sequence_start: return {std::min(beg, n - m), m};
        default: return {std::min(std::max(end, m) - m, n - m), m};
    }
}

/**
 * @brief returns a pattern drawn from a substring of a text: the substring with random edits (see apply_random_edits) with
 *        probability 1/2; with probability 1 / absent_symbol_inverse_probability, a random symbol of the pattern is
 *        replaced by the last of symbols
 * @tparam inp_t container of the text and of the pattern
 * @tparam gen_t random number generator type
 * @param text the text
 * @param window the substring
 * @param symbols the symbols an edit draws from with probability 1/2 (see apply_random_edits); the last one does not
 *        occur in the text (see edit_symbols)
 * @param gen random number generator
 */
template <typename inp_t, typename gen_t>
inline inp_t pattern_of_window(const inp_t& text, text_window_t window, const std::vector<typename inp_t::value_type>& symbols,
    gen_t& gen)
{
    auto uniform = [&](uint64_t min, uint64_t max) { return std::uniform_int_distribution<uint64_t>(min, max)(gen); };
    inp_t pattern(text.begin() + window.pos, text.begin() + window.pos + window.length);
    if (std::bernoulli_distribution()(gen)) apply_random_edits(pattern, text, gen, symbols);
    if (!symbols.empty() && gen() % absent_symbol_inverse_probability == 0) pattern[uniform(0, pattern.size() - 1)] = symbols.back();
    return pattern;
}

// returns a random pattern drawn from a text: pattern_of_window of a random substring (see random_window)
template <typename inp_t, typename gen_t>
inline inp_t random_pattern(const inp_t& text, uint64_t max_length, uint64_t whole_text_inverse_probability,
    const std::vector<typename inp_t::value_type>& symbols, const std::vector<uint64_t>& sequence_starts, gen_t& gen)
{
    return pattern_of_window(text, random_window(text, max_length, whole_text_inverse_probability, sequence_starts, gen), symbols, gen);
}

/**
 * @brief draws a random pattern from an input (see random_pattern, without sequences and without patterns that are
 *        nearly the whole input) and returns it together with the starting positions of its occurrences in the input
 * @tparam inp_t container of the input and of the pattern (e.g. std::string or std::vector<int32_t>)
 * @tparam gen_t random number generator type
 * @param input the input (|input| >= 1)
 * @param max_pattern_length the maximum length of the substring
 * @param symbols the symbols an edit draws from with probability 1/2 (see random_pattern)
 * @param gen random number generator
 * @return the pattern and the starting positions of its occurrences in input, in increasing order
 */
template <typename inp_t, typename gen_t>
inline std::pair<inp_t, std::vector<uint64_t>> random_pattern_and_occurrences(
    const inp_t& input, uint64_t max_pattern_length, const std::vector<typename inp_t::value_type>& symbols, gen_t& gen)
{
    inp_t pattern = random_pattern(input, max_pattern_length, 0, symbols, {}, gen);
    std::vector<uint64_t> occurrences = locate_naive(input, pattern);
    return { std::move(pattern), std::move(occurrences) };
}

// ############################# SEARCH SCHEMES #############################

// the largest number of errors of a random complete search scheme (see random_complete_scheme)
inline constexpr uint64_t max_random_scheme_errors = 4;

/**
 * @brief returns the text form of a search scheme (see parse_search_scheme): the header "p=<p> k=<k>" and one line
 *        "{pi} {L} {U}" per search
 * @param scheme the search scheme
 */
inline std::string search_scheme_text(const search_scheme_t& scheme)
{
    std::string text = "p=" + std::to_string(scheme.p) + " k=" + std::to_string(scheme.k) + "\n";

    for (const search_t& S : scheme.S) {
        // adds the values of a field of the steps
        auto add = [&](auto field) {
            text += "{";
            for (uint64_t j = 0; j < S.size(); j++) text += (j == 0 ? "" : ",") + std::to_string(S[j].*field);
            text += "} ";
        };

        add(&search_step_t::part);
        add(&search_step_t::k_min);
        add(&search_step_t::k_max);
        text += "\n";
    }

    return text;
}

// returns whether two search schemes have the same k, p and searches
inline bool equal_search_schemes(const search_scheme_t& a, const search_scheme_t& b)
{
    if (a.k != b.k || a.p != b.p || a.S.size() != b.S.size()) return false;

    for (uint64_t s = 0; s < a.S.size(); s++) {
        if (a.S[s].size() != b.S[s].size()) return false;

        for (uint64_t j = 0; j < a.S[s].size(); j++) {
            if (a.S[s][j].part != b.S[s][j].part || a.S[s][j].k_min != b.S[s][j].k_min
                || a.S[s][j].k_max != b.S[s][j].k_max) return false;
        }
    }

    return true;
}

/**
 * @brief returns whether a search scheme satisfies the rules of parse_search_scheme: 1 <= p <= 256, k <= 255, every
 *        search has p steps with parts in [0, p - 1] and bounds k_min <= k_max <= k, each part after the first of a
 *        search is adjacent to the parts before it, and the bounds of a step are at least those of the previous step
 * @param scheme the search scheme
 */
inline bool satisfies_scheme_rules(const search_scheme_t& scheme)
{
    if (scheme.p < 1 || scheme.p > num_byte_values) return false;

    for (const search_t& S : scheme.S) {
        if (S.size() != scheme.p) return false;
        uint64_t lo = S[0].part;
        uint64_t hi = S[0].part;

        for (uint64_t j = 0; j < S.size(); j++) {
            if (S[j].part >= scheme.p || S[j].k_min > S[j].k_max || S[j].k_max > scheme.k) return false;
            if (j == 0) continue;
            if (S[j].k_min < S[j - 1].k_min || S[j].k_max < S[j - 1].k_max) return false;

            if (S[j].part + 1 == lo) lo--;
            else if (S[j].part == hi + 1) hi++;
            else return false;
        }
    }

    return true;
}

/**
 * @brief returns whether a search accepts a distribution of errors over the parts: after each step, the number of
 *        errors of the parts matched so far lies within the bounds of the step
 * @param S the search
 * @param errors [0..p-1] errors[i] is the number of errors in part i
 */
inline bool search_accepts(const search_t& S, const std::vector<uint64_t>& errors)
{
    uint64_t sum = 0;

    for (const search_step_t& step : S) {
        sum += errors[step.part];
        if (sum < step.k_min || sum > step.k_max) return false;
    }

    return true;
}

/**
 * @brief calls report(errors) for every distribution errors[0..n-1] of at most k errors over n places
 * @param n the number of places
 * @param k the largest number of errors
 * @param report called as report(errors)
 */
template <typename fnc_t>
inline void for_each_error_distribution(uint64_t n, uint64_t k, fnc_t report)
{
    std::vector<uint64_t> errors(n, 0);

    // assigns the errors of the places from place i on, with at most remaining errors left
    std::function<void(uint64_t, uint64_t)> assign = [&](uint64_t i, uint64_t remaining) {
        if (i == n) {
            report(errors);
            return;
        }

        for (errors[i] = 0; errors[i] <= remaining; errors[i]++) assign(i + 1, remaining - errors[i]);
        errors[i] = 0;
    };

    assign(0, k);
}

/**
 * @brief returns the numbers of errors per part that a search counts for an alignment whose errors are distributed over
 *        the p parts and the p - 1 boundaries of adjacent parts (see parse_search_scheme): an error inside a part is
 *        counted in this part, a deletion at the boundary of two parts in the part that the search matches later
 * @param S the search
 * @param errors [0..2p-2] errors[i] is the number of errors inside part i for i < p, errors[p + j] the number of
 *        deletions at the boundary of the parts j and j + 1 for j < p - 1
 * @return [0..p-1] the number of errors counted in part i
 */
inline std::vector<uint64_t> counted_errors(const search_t& S, const std::vector<uint64_t>& errors)
{
    const uint64_t p = S.size();
    // [0..p-1] step_of[i] is the step of S that matches part i
    std::vector<uint64_t> step_of(p);
    for (uint64_t x = 0; x < p; x++) step_of[S[x].part] = x;
    std::vector<uint64_t> counted(errors.begin(), errors.begin() + p);
    for (uint64_t j = 0; j + 1 < p; j++) counted[step_of[j] > step_of[j + 1] ? j : j + 1] += errors[p + j];
    return counted;
}

/**
 * @brief returns a random search scheme for k errors that is complete for the edit distance (see parse_search_scheme):
 *        p is drawn from [1, zero_one_scheme(k).p], then between 1 and p random searches (each part after the first
 *        adjacent to the parts before it, non-decreasing bounds) are drawn, and for every distribution of at most k
 *        errors over the parts and their boundaries that no search accepts (see counted_errors), a search with a random
 *        order of the parts is added whose upper bounds are the numbers of errors it counts for that distribution
 * @param k the number of errors
 * @param gen random number generator
 */
template <typename gen_t>
inline search_scheme_t random_complete_scheme(uint64_t k, gen_t& gen)
{
    auto uniform = [&](uint64_t min, uint64_t max) { return std::uniform_int_distribution<uint64_t>(min, max)(gen); };
    search_scheme_t scheme { .k = uint16_t(k), .p = uniform(1, zero_one_scheme(k).p), .S = {} };
    const uint64_t p = scheme.p;

    // returns a random order of the parts, in which each part after the first is adjacent to the parts before it
    auto random_order = [&] {
        std::vector<uint64_t> order { uniform(0, p - 1) };
        uint64_t lo = order[0];
        uint64_t hi = order[0];

        while (order.size() < p) {
            const bool left = lo > 0 && (hi + 1 == p || std::bernoulli_distribution()(gen));
            order.push_back(left ? --lo : ++hi);
        }

        return order;
    };

    for (uint64_t s = uniform(1, p); s > 0; s--) {
        search_t S;
        uint64_t k_min = 0;
        uint64_t k_max = 0;

        for (uint64_t part : random_order()) {
            k_max = uniform(k_max, k);
            if (std::bernoulli_distribution()(gen)) k_min = uniform(k_min, k_max);
            S.push_back({ uint16_t(part), uint16_t(k_min), uint16_t(k_max) });
        }

        scheme.S.push_back(std::move(S));
    }

    for_each_error_distribution(2 * p - 1, k, [&](const std::vector<uint64_t>& errors) {
        for (const search_t& S : scheme.S) if (search_accepts(S, counted_errors(S, errors))) return;
        search_t S;
        for (uint64_t part : random_order()) S.push_back({ uint16_t(part), 0, 0 });
        const std::vector<uint64_t> counted = counted_errors(S, errors);
        uint64_t sum = 0;

        for (search_step_t& step : S) {
            sum += counted[step.part];
            step.k_max = uint8_t(sum);
        }

        scheme.S.push_back(std::move(S));
    });

    return with_edit_lower_bounds(std::move(scheme));
}

/**
 * @brief draws a search scheme for k errors: the default scheme, balance, pigeonhole, suffix filter, 01, the scheme for k
 *        of a random family of search_scheme_families that has one (else the default scheme) or (for k <=
 *        max_random_scheme_errors) a random complete scheme (see random_complete_scheme), each with the same
 *        probability
 * @param k the number of errors
 * @param gen random number generator
 */
template <typename gen_t>
inline search_scheme_t random_search_scheme(uint64_t k, gen_t& gen)
{
    enum scheme_kind_t : uint64_t { defaults, balance, pigeon_hole, suffix_filter, zero_one, table, random_complete, num_kinds };
    const uint64_t max_kind = k <= max_random_scheme_errors ? num_kinds - 1 : random_complete - 1;
    search_scheme_t scheme;
    // the families of search schemes given as tables with a scheme for k errors
    std::vector<const search_scheme_family_t*> families;
    for (const search_scheme_family_t& family : search_scheme_families) if (has_table_scheme(family, k)) families.push_back(&family);

    switch (scheme_kind_t(std::uniform_int_distribution<uint64_t>(0, max_kind)(gen))) {
        case defaults: scheme = default_scheme(k); break;
        case table: scheme = families.empty() ? default_scheme(k)
            : table_scheme(*families[std::uniform_int_distribution<uint64_t>(0, families.size() - 1)(gen)], k); break;
        case balance: scheme = balance_scheme(k); break;
        case pigeon_hole: scheme = pigeon_hole_scheme(k); break;
        case suffix_filter: scheme = suffix_filter_scheme(k); break;
        case zero_one: scheme = zero_one_scheme(k); break;
        default: scheme = random_complete_scheme(k, gen); break;
    }

    return scheme;
}

/**
 * @brief returns a search scheme with one search changed in one of three ways, each with probability 1/3: the order of
 *        its parts is replaced by a random permutation, the bounds of one step are swapped, or the lower or the upper
 *        bound of one step is set to a random value in [0, k]; it may violate the rules of parse_search_scheme (see
 *        satisfies_scheme_rules)
 * @param scheme the search scheme (with at least one search)
 * @param gen random number generator
 */
template <typename gen_t>
inline search_scheme_t randomly_changed_scheme(search_scheme_t scheme, gen_t& gen)
{
    enum change_t : uint64_t { permuted_parts, swapped_bounds, random_bound, num_changes };
    auto uniform = [&](uint64_t min, uint64_t max) { return std::uniform_int_distribution<uint64_t>(min, max)(gen); };
    search_t& S = scheme.S[uniform(0, scheme.S.size() - 1)];
    search_step_t& step = S[uniform(0, S.size() - 1)];

    switch (change_t(uniform(0, num_changes - 1))) {
        case permuted_parts: {
            std::vector<uint32_t> parts;
            for (const search_step_t& s : S) parts.push_back(s.part);
            std::shuffle(parts.begin(), parts.end(), gen);
            for (uint64_t j = 0; j < S.size(); j++) S[j].part = parts[j];
            break;
        }
        case swapped_bounds: std::swap(step.k_min, step.k_max); break;
        default: (std::bernoulli_distribution()(gen) ? step.k_min : step.k_max) = uint16_t(uniform(0, scheme.k)); break;
    }

    return scheme;
}

// ############################# ERROR MODELS #############################

// the largest cost of a cost rule of a random error model (other than inf)
inline constexpr uint64_t max_model_cost = 3;
// the largest bound of a counter of a random error model with few counters
inline constexpr uint64_t max_model_counter = 3;
// the largest number of cost rules, of counters and of classes of a random error model with few counters
inline constexpr uint64_t max_model_rules = 3;
/* with probability 1 / many_counters_inverse_probability, a random error model has many counters: their bounds have at
   most b bits for a random b, and there are up to twice as many as fit (see apm_max_counters_with_bound), of at most
   max_model_rules different pairs of operations and a range, since reference_model_costs distinguishes the combinations of
   their values */
inline constexpr uint64_t many_counters_inverse_probability = 8;
// the largest Phred quality of a random pattern quality
inline constexpr uint64_t max_model_quality = 5;
// the largest tau of a random error model (0: chosen per pattern)
inline constexpr uint64_t max_model_tau = 2;
// the operations of a random cost rule are forbidden with probability 1 / forbidden_rule_inverse_probability
inline constexpr uint64_t forbidden_rule_inverse_probability = 6;
// the smallest threshold of a random score is 10^-max_score_exponent
inline constexpr double max_score_exponent = 2;
// a substitution, an insertion or a deletion has no factor in a random score with probability 1 / missing_factor_inverse_probability
inline constexpr uint64_t missing_factor_inverse_probability = 8;
/* a random score whose factors set the costs of the insertions and the deletions has fewer than max_scored_gaps of them
   in a valid alignment (see random_score) */
inline constexpr uint64_t max_scored_gaps = 3;
// a random error model has the options -iupac and -qual with probability 1 / model_flag_inverse_probability each
inline constexpr uint64_t model_flag_inverse_probability = 4;
// a cost rule has symbols for operations that do not allow them with probability 1 / invalid_symbols_inverse_probability
inline constexpr uint64_t invalid_symbols_inverse_probability = 16;
// the cost rules and the counters of a random error model hold at all positions and for all symbols with probability
// 1 / plain_rules_inverse_probability
inline constexpr uint64_t plain_rules_inverse_probability = 4;
/* a random error model has a cost rule and a counter of gap openings in a range of positions with probability
   1 / opening_rule_inverse_probability each (see random_opening_rules) */
inline constexpr uint64_t opening_rule_inverse_probability = 2;

// the characters with a meaning in the rules of an error model (see parse_apm_cost_rule): they are not drawn as symbols
inline constexpr std::string_view model_syntax_symbols = ",@/";
// the characters of the rules of an error model, from which changed rules draw half of their characters
inline constexpr std::string_view model_rule_characters = "sido=@/,:-0123456789inf";

// the letters of the operations in the rules of an error model, with their operations (see parse_apm_cost_rule)
inline constexpr std::array<std::pair<std::string_view, apm_op_t>, 6> model_op_letters {
    std::pair { "s", APM_SUB }, std::pair { "i", APM_INS }, std::pair { "d", APM_DEL }, std::pair { "o", APM_OPEN },
    std::pair { "oi", APM_OPEN_INS }, std::pair { "od", APM_OPEN_DEL } };

/**
 * @brief a range of positions of P in the form of a rule of an error model (see parse_apm_range): the whole pattern
 *        (no range), a position, or an interval with an optional start and an optional end
 */
struct model_range_t {
    enum form_t : uint64_t { _whole, _position, _interval, _num_forms };

    form_t form = _whole;
    int64_t beg = 0; // the position (_position) or the start (_interval)
    int64_t end = 0; // the end (_interval)
    bool has_beg = false; // whether an interval has a start
    bool has_end = false; // whether an interval has an end

    // returns the range as it follows '@' in a rule (empty for _whole)
    std::string text() const
    {
        if (form == _whole) return "";
        if (form == _position) return std::to_string(beg);
        return (has_beg ? std::to_string(beg) : "") + ":" + (has_end ? std::to_string(end) : "");
    }

    /**
     * @brief returns the positions [b, e) of a pattern of length m that lie in the range: a negative value x is the
     *        position m + x, a position i is the interval [i, i + 1), and b and e are clamped to [0, m] with b <= e
     * @param m the pattern length
     */
    std::pair<uint64_t, uint64_t> positions(uint64_t m) const
    {
        auto clamped = [&](int64_t x) { return uint64_t(std::clamp<int64_t>(x, 0, int64_t(m))); };
        auto absolute = [&](int64_t x) { return clamped(x < 0 ? int64_t(m) + x : x); };
        if (form == _whole) return { 0, m };
        const uint64_t b = form == _position || has_beg ? absolute(beg) : 0;
        uint64_t e = m;
        if (form == _position) e = beg < 0 ? clamped(int64_t(m) + beg + 1) : clamped(beg + 1);
        else if (has_end) e = absolute(end);
        return { b, std::max(b, e) };
    }
};

/**
 * @brief a rule of an error model as the value of an option of the command line (see apm_query_cli_t::apm_model): a
 *        cost rule (-cost), a counter (-max-ops) or a symbol class (-match)
 */
struct model_rule_t {
    enum kind_t : uint64_t { _cost, _counter, _class, _num_kinds };

    kind_t kind = _cost;
    uint8_t ops = 0; // the operations of a cost rule or a counter (a mask of apm_op_t)
    uint64_t value = 0; // the cost of a cost rule (apm_forbidden: inf) or the bound of a counter
    model_range_t range {};
    std::string from {}; // the symbols of P of a cost rule, a counter or a class
    std::string to {}; // the text symbols of a cost rule, a counter or a class

    // returns the option of the rule
    std::string option() const { return kind == _cost ? "-cost" : (kind == _counter ? "-max-ops" : "-match"); }

    // returns the value of the option (see parse_apm_cost_rule, parse_apm_counter and parse_apm_class)
    std::string text() const
    {
        const std::string at = range.form == model_range_t::_whole ? "" : "@" + range.text();
        if (kind == _class) return from + "," + to + at;
        std::string letters;
        // o stands for both openings, oi and od for one of them
        const bool both_openings = (ops & APM_OPEN) == APM_OPEN;

        for (auto [letter, op] : model_op_letters) {
            if ((ops & op) != op || (both_openings && (letter == "oi" || letter == "od"))) continue;
            if (!letters.empty()) letters += ',';
            letters += letter;
        }

        const std::string symbols = kind != _class && (!from.empty() || !to.empty()) ? "/" + from + "," + to : "";
        return letters + "=" + (value == apm_forbidden ? std::string("inf") : std::to_string(value)) + at + symbols;
    }

    // returns whether the rule has symbols for operations that do not allow them (see apm_costs_t::compile)
    bool has_disallowed_symbols() const
    {
        return kind != _class && ((!to.empty() && (ops & (APM_INS | APM_OPEN_INS))) || (!from.empty() && (ops & (APM_DEL | APM_OPEN_DEL))));
    }
};

/**
 * @brief a random error model: its rules in the order of the command line, and the options -iupac, -qual and -tau
 *        (see apm_model_t)
 */
struct random_model_t {
    std::vector<model_rule_t> rules;
    bool iupac = false;
    bool quality = false;
    uint64_t tau = 0; // 0: auto

    // returns the options of the command line as pairs of an option and its value (empty for -iupac and -qual)
    std::vector<std::pair<std::string, std::string>> options() const
    {
        std::vector<std::pair<std::string, std::string>> result;
        for (const model_rule_t& rule : rules) result.emplace_back(rule.option(), rule.text());
        if (iupac) result.emplace_back("-iupac", "");
        if (quality) result.emplace_back("-qual", "");
        result.emplace_back("-tau", tau == 0 ? std::string("auto") : std::to_string(tau));
        return result;
    }

    // returns whether a rule has symbols for operations that do not allow them
    bool has_disallowed_symbols() const
    {
        return std::any_of(rules.begin(), rules.end(), [](const model_rule_t& rule) { return rule.has_disallowed_symbols(); });
    }

    // returns whether there are more counters with a bound above 0 than fit (see apm_max_counters_with_bound)
    bool has_too_many_counters() const
    {
        uint64_t largest_bound = 0, num_bounded = 0;

        for (const model_rule_t& rule : rules) {
            if (rule.kind != model_rule_t::_counter || rule.value == 0) continue;
            largest_bound = std::max(largest_bound, rule.value);
            num_bounded++;
        }

        return num_bounded > apm_max_counters_with_bound(largest_bound);
    }
};

/**
 * @brief returns a random range of positions of a pattern of length m (see model_range_t): the whole pattern with
 *        probability 1/3, else a position or an interval with values in [-(m + 1), m + 1]
 */
template <typename gen_t>
inline model_range_t random_model_range(uint64_t m, gen_t& gen)
{
    auto value = [&] {
        const int64_t x = int64_t(std::uniform_int_distribution<uint64_t>(0, m + 1)(gen));
        return std::bernoulli_distribution()(gen) ? -x : x;
    };

    model_range_t range;
    range.form = model_range_t::form_t(std::uniform_int_distribution<uint64_t>(0, model_range_t::_num_forms - 1)(gen));
    range.beg = value();
    range.end = value();
    range.has_beg = std::bernoulli_distribution()(gen);
    range.has_end = std::bernoulli_distribution()(gen);
    return range;
}

/**
 * @brief returns a random subset of symbols (empty with probability 1/2 if allow_empty)
 */
template <typename gen_t>
inline std::string random_symbol_set(const std::string& symbols, bool allow_empty, gen_t& gen)
{
    std::string set;
    if (symbols.empty() || (allow_empty && std::bernoulli_distribution()(gen))) return set;
    for (char c : symbols) if (std::bernoulli_distribution()(gen)) set += c;
    if (set.empty()) set += symbols[std::uniform_int_distribution<uint64_t>(0, symbols.size() - 1)(gen)];
    return set;
}

/**
 * @brief returns random rules of gap openings for a pattern of length m: with probability 1 /
 *        opening_rule_inverse_probability each, a cost rule with a cost in [1, max_model_cost] and a counter with a
 *        bound in [0, max_model_counter], each in a random position or interval (see random_model_range)
 * @param m the pattern length
 * @param gen random number generator
 */
template <typename gen_t>
inline std::vector<model_rule_t> random_opening_rules(uint64_t m, gen_t& gen)
{
    auto uniform = [&](uint64_t min, uint64_t max) { return std::uniform_int_distribution<uint64_t>(min, max)(gen); };
    std::vector<model_rule_t> rules;

    // returns a random position or interval
    auto random_range = [&] {
        model_range_t range = random_model_range(m, gen);
        range.form = std::bernoulli_distribution()(gen) ? model_range_t::_position : model_range_t::_interval;
        return range;
    };

    if (gen() % opening_rule_inverse_probability == 0) {
        rules.push_back({ .kind = model_rule_t::_cost, .ops = APM_OPEN, .value = uniform(1, max_model_cost),
            .range = random_range() });
    }

    if (gen() % opening_rule_inverse_probability == 0) {
        rules.push_back({ .kind = model_rule_t::_counter, .ops = APM_OPEN, .value = uniform(0, max_model_counter),
            .range = random_range() });
    }

    return rules;
}

/**
 * @brief returns a random error model for a pattern of length m: up to max_model_rules cost rules, counters (or many,
 *        see many_counters_inverse_probability) and classes with random operations, costs, bounds and ranges (see
 *        random_model_range) and symbol sets drawn from symbols, and rules of gap openings in ranges (see
 *        random_opening_rules), in random order; the symbols of a cost rule are drawn only for the operations that
 *        allow them, except with probability 1 / invalid_symbols_inverse_probability; -iupac and -qual with
 *        probability 1 / model_flag_inverse_probability each and a tau in [0, max_model_tau]
 * @param symbols the symbols the symbol sets are drawn from (without the characters of model_syntax_symbols)
 * @param m the pattern length
 * @param gen random number generator
 */
template <typename gen_t>
inline random_model_t random_error_model(const std::string& symbols, uint64_t m, gen_t& gen)
{
    auto uniform = [&](uint64_t min, uint64_t max) { return std::uniform_int_distribution<uint64_t>(min, max)(gen); };
    const uint64_t all_ops = APM_SUB | APM_INS | APM_DEL | APM_OPEN;
    random_model_t model;
    const bool many_counters = gen() % many_counters_inverse_probability == 0;
    const bool plain_rules = gen() % plain_rules_inverse_probability == 0;
    const uint64_t max_counter = many_counters ? uniform(1, apm_max_counter_bound) >> uniform(0, 15) : max_model_counter;

    for (uint64_t kind = 0; kind < model_rule_t::_num_kinds; kind++) {
        const uint64_t max_rules = kind == model_rule_t::_counter && many_counters
            ? 2 * apm_max_counters_with_bound(max_counter) : max_model_rules;
        const uint64_t first_rule = model.rules.size(); // the index of the first rule of this kind

        for (uint64_t r = uniform(0, max_rules); r > 0; r--) {
            model_rule_t rule;
            rule.kind = model_rule_t::kind_t(kind);
            rule.ops = uint8_t(uniform(1, all_ops));
            rule.range = random_model_range(m, gen);

            if (model.rules.size() - first_rule >= max_model_rules) {
                const model_rule_t& other = model.rules[first_rule + uniform(0, max_model_rules - 1)];
                rule.ops = other.ops;
                rule.range = other.range;
            }

            if (rule.kind == model_rule_t::_cost) {
                // an insertion and a deletion cost at least 1
                const uint64_t min_cost = rule.ops & (APM_INS | APM_DEL) ? 1 : 0;
                rule.value = gen() % forbidden_rule_inverse_probability == 0 ? apm_forbidden : uniform(min_cost, max_model_cost);
            } else if (rule.kind == model_rule_t::_counter) {
                rule.value = uniform(0, max_counter);
            }

            if (rule.kind != model_rule_t::_class && plain_rules) {
                rule.range = {};
            } else if (rule.kind != model_rule_t::_class) {
                const bool any_symbols = gen() % invalid_symbols_inverse_probability == 0;
                if (any_symbols || !(rule.ops & (APM_DEL | APM_OPEN_DEL))) rule.from = random_symbol_set(symbols, true, gen);
                if (any_symbols || !(rule.ops & (APM_INS | APM_OPEN_INS))) rule.to = random_symbol_set(symbols, true, gen);
            } else {
                rule.from = random_symbol_set(symbols, true, gen);
                rule.to = random_symbol_set(symbols, false, gen);
            }

            model.rules.push_back(std::move(rule));
        }
    }

    for (model_rule_t& rule : random_opening_rules(m, gen)) {
        if (plain_rules) rule.range = {};
        model.rules.push_back(std::move(rule));
    }

    std::shuffle(model.rules.begin(), model.rules.end(), gen);
    model.iupac = gen() % model_flag_inverse_probability == 0;
    model.quality = gen() % model_flag_inverse_probability == 0;
    model.tau = uniform(0, max_model_tau);
    return model;
}

// the factors of the insertions and the deletions of a random score (see random_score)
enum score_gaps_t : uint64_t {
    _gaps_none,   // no factors (the score of a Hamming distance query)
    _gaps_guide,  // factors relative to a guide at position 0, which only restrict the alignments (as with -crispr)
    _gaps_pattern // factors relative to the pattern, which set the costs of the insertions and the deletions
};

/**
 * @brief returns a random score with a random threshold in [10^-max_score_exponent, 1]: with probability 1/4 the CFD or
 *        the MIT score, else a product of random factors or such a score with the further divisors of the MIT score (see
 *        apm_score_kind_t); the random factors are at most a random largest one, and each substitution, insertion or
 *        deletion of a symbol of the read or of symbols has no factor with probability 1 /
 *        missing_factor_inverse_probability
 * @param read the pattern as it is read
 * @param symbols the text symbols
 * @param gen random number generator
 * @param gaps the factors of the insertions and the deletions (see apm_score_t::bulge_factors): with _gaps_guide, they
 *        are in [0, 1), and the score is never the CFD or the MIT score; with _gaps_pattern, the score is never the MIT
 *        score, each factor of an insertion or a deletion is below the threshold to the power of 1 / max_scored_gaps
 *        (the CFD score then has a threshold above its largest such factor to this power), and a product of random
 *        factors is read from the lines of a score file with its printable symbols (see parse_apm_score)
 */
template <typename gen_t>
inline apm_score_t random_score(std::string_view read, const std::vector<uint8_t>& symbols, gen_t& gen,
    score_gaps_t gaps = _gaps_none)
{
    auto real = [&](double max) { return std::uniform_real_distribution<double>(0, max)(gen); };
    const bool mit = std::bernoulli_distribution()(gen) && gaps != _gaps_pattern;
    auto has_factor = [&] { return gen() % missing_factor_inverse_probability != 0; };
    apm_score_t score;

    if (gaps != _gaps_guide && gen() % 4 == 0) {
        score = parse_apm_score(mit ? "mit" : "cfd");
    } else {
        score.kind = mit ? APM_SCORE_MIT : APM_SCORE_PRODUCT;
        const double largest_factor = real(1);

        for (uint64_t i = 0; i < read.size(); i++) {
            for (uint8_t c : symbols) {
                if (char(c) == read[i] || !has_factor()) continue;
                score.factors.push_back(apm_score_factor_t { i, read[i], char(c), real(largest_factor) });
            }
        }
    }

    if (gaps == _gaps_pattern && score.kind == APM_SCORE_CFD) {
        double largest_gap_factor = 0;
        for (const apm_score_factor_t& factor : score.bulge_factors) largest_gap_factor = std::max(largest_gap_factor, factor.factor);
        score.min_score = 1 - real(1 - std::pow(largest_gap_factor, max_scored_gaps));
        return score;
    }

    score.min_score = std::pow(10, -real(max_score_exponent));
    if (gaps == _gaps_none) return score;
    if (gaps == _gaps_guide) score.guide_offset = 0;
    const double largest_gap_factor = gaps == _gaps_guide ? 1 : std::pow(score.min_score, 1.0 / max_scored_gaps);

    for (uint64_t i = 0; i < read.size(); i++) {
        if (has_factor()) score.bulge_factors.push_back({i, read[i], '-', real(largest_gap_factor)});

        for (uint8_t c : symbols) {
            if (c != '-' && has_factor()) score.bulge_factors.push_back({i, '-', char(c), real(largest_gap_factor)});
        }
    }

    if (gaps != _gaps_pattern || score.kind != APM_SCORE_PRODUCT) return score;

    /* the product of the factors relative to P is read as from a file (see parse_apm_score): its lines are the factors
       whose symbols are printable, and a dash only denotes a gap */
    std::ostringstream file;
    file << std::setprecision(std::numeric_limits<double>::max_digits10);
    auto is_written = [](char c) { return std::isgraph(std::bit_cast<uint8_t>(c)) != 0; };

    for (const apm_score_factor_t& factor : score.factors) {
        if (!is_written(factor.from) || !is_written(factor.to) || factor.to == '-') continue;
        file << factor.pos << ' ' << factor.from << ' ' << factor.to << ' ' << factor.factor << '\n';
    }

    for (const apm_score_factor_t& factor : score.bulge_factors) {
        if (is_written(factor.from) && is_written(factor.to)) file << factor.pos << ' ' << factor.from << ' ' << factor.to << ' ' << factor.factor << '\n';
    }

    std::istringstream lines(file.str());
    score.bulge_factors.clear();
    score.factors.clear();
    if (!file.str().empty()) score.factors = read_apm_score_factors(lines, "the random score", &score.bulge_factors);
    return score;
}

/**
 * @brief returns a value of an option with one random change: a character replaced, removed or inserted (each with
 *        probability 1/3); a new character is one of model_rule_characters or (with probability 1/2) a random byte
 */
template <typename gen_t>
inline std::string randomly_changed_value(std::string value, gen_t& gen)
{
    auto uniform = [&](uint64_t min, uint64_t max) { return std::uniform_int_distribution<uint64_t>(min, max)(gen); };
    const char c = std::bernoulli_distribution()(gen) ? char(uniform(0, num_byte_values - 1))
        : model_rule_characters[uniform(0, model_rule_characters.size() - 1)];
    const uint64_t change = value.empty() ? 2 : uniform(0, 2); // 0: replace, 1: remove, 2: insert

    if (change == 0) value[uniform(0, value.size() - 1)] = c;
    else if (change == 1) value.erase(uniform(0, value.size() - 1), 1);
    else value.insert(value.begin() + uniform(0, value.size()), c);
    return value;
}

/**
 * @brief returns whether the value of an option of an error model is valid by the grammar of the rules (see
 *        parse_apm_cost_rule, parse_apm_counter, parse_apm_class and parse_apm_value): -cost "<ops>=<cost>[@<range>]
 *        [/<from>,<to>]" with a cost of at most apm_forbidden, -max-ops "<ops>=<bound>[@<range>]" with a bound of at most
 *        apm_max_counter_bound, -match "<from>,<to>[@<range>]" and -tau "auto", "inf" or a number
 * @param option the option
 * @param value its value
 */
inline bool is_valid_model_value(const std::string& option, const std::string& value)
{
    static const std::string range = "(-?[0-9]+|(-?[0-9]+)?:(-?[0-9]+)?)";
    static const std::string ops = "(?:s|i|d|o|oi|od)(?:,(?:s|i|d|o|oi|od))*";
    static const std::regex cost_rule("(" + ops + ")=(inf|[0-9]+)(@" + range + ")?(/[^,]*,[\\s\\S]*)?");
    static const std::regex counter("(" + ops + ")=(inf|[0-9]+)(@" + range + ")?(/[^,]*,[\\s\\S]*)?");
    static const std::regex symbol_class("[^,@]*,[^@]*(@" + range + ")?");
    static const std::regex tau("auto|inf|[0-9]+");

    // returns the value of the second group of a match (inf: apm_forbidden)
    auto number = [](const std::smatch& match) {
        return match[2] == "inf" ? uint64_t(apm_forbidden) : std::stoull(match[2].str());
    };

    std::smatch match;
    if (option == "-cost") return std::regex_match(value, match, cost_rule) && number(match) <= apm_forbidden;
    if (option == "-max-ops") return std::regex_match(value, match, counter) && number(match) <= apm_max_counter_bound;
    if (option == "-match") return std::regex_match(value, symbol_class);
    if (option == "-tau") return std::regex_match(value, tau);
    return true;
}

/**
 * @brief parses the options of an error model as move-rb reads them (see read_apm_query_option)
 * @param options pairs of an option and its value
 * @throws std::invalid_argument if a value is invalid
 */
inline apm_model_t parse_model_options(const std::vector<std::pair<std::string, std::string>>& options)
{
    apm_model_t model;

    for (const auto& [option, value] : options) {
        if (option == "-cost") model.costs.push_back(parse_apm_cost_rule(value));
        else if (option == "-max-ops") model.counters.push_back(parse_apm_counter(value));
        else if (option == "-match") model.classes.push_back(parse_apm_class(value));
        else if (option == "-tau") model.tau = value == "auto" ? 0 : uint16_t(parse_apm_value(value, "tau"));
        else if (option == "-iupac") model.iupac = true;
        else if (option == "-qual") model.quality = true;
    }

    return model;
}

/**
 * @brief returns a random Phred+33 quality string of length m with qualities in [0, max_model_quality]
 */
template <typename gen_t>
inline std::string random_quality(uint64_t m, gen_t& gen)
{
    std::string quality(m, '!');
    for (char& c : quality) c = char('!' + std::uniform_int_distribution<uint64_t>(0, max_model_quality)(gen));
    return quality;
}

// ############################# CRISPR-LIKE QUERIES #############################

// the base of the runs after the planted copies of a guide, and of half of the symbols of a random PAM
inline constexpr char pam_run_base = 'G';
// the largest length of a random PAM (see random_crispr_query)
inline constexpr uint64_t max_random_pam_length = std::string_view("NGG").size();
// the largest length of a run of pam_run_base after a planted copy of a guide
inline constexpr uint64_t max_pam_run_length = 2 * max_random_pam_length;

/**
 * @brief returns a random guide of DNA bases with a log-uniform length in [1, apm_score_tables::guide_length]
 */
template <typename gen_t>
inline std::string random_guide(gen_t& gen)
{
    std::string guide(random_log_uniform_size(1, apm_score_tables::guide_length, gen), dna_bases[0]);
    for (char& c : guide) c = dna_bases[std::uniform_int_distribution<uint64_t>(0, dna_bases.size() - 1)(gen)];
    return guide;
}

/**
 * @brief returns a text of n DNA bases with planted copies of a guide: random bases (at most as many as the guide has),
 *        then a copy of the guide with up to max_model_counter random substitutions, insertions and deletions,
 *        followed by a run of pam_run_base of a random length in [0, max_pam_run_length] (with probability 1/2, the
 *        reverse complement of the copy and the run), and so on
 * @tparam inp_t container of the text (one byte per symbol)
 * @param guide the guide
 * @param n the length of the text
 * @param gen random number generator
 */
template <typename inp_t, typename gen_t>
inline inp_t planted_guide_text(const std::string& guide, uint64_t n, gen_t& gen)
{
    auto uniform = [&](uint64_t min, uint64_t max) { return std::uniform_int_distribution<uint64_t>(min, max)(gen); };
    auto random_base = [&] { return dna_bases[uniform(0, dna_bases.size() - 1)]; };
    std::string text;

    while (text.size() < n) {
        for (uint64_t x = uniform(0, guide.size()); x > 0; x--) text += random_base();
        std::string copy = guide;

        for (uint64_t x = uniform(0, max_model_counter); x > 0; x--) {
            const uint64_t pos = uniform(0, copy.size() - 1);
            // 0: deletion, 1: insertion, 2: substitution (also if the deletion is not possible)
            const uint64_t edit_type = gen() % 3;

            if (edit_type == 0 && copy.size() > 1) copy.erase(pos, 1);
            else if (edit_type == 1)               copy.insert(copy.begin() + pos, random_base());
            else                                   copy[pos] = random_base();
        }

        copy.append(uniform(0, max_pam_run_length), pam_run_base);
        text += std::bernoulli_distribution()(gen) ? copy : reverse_complement(copy);
    }

    text.resize(n);
    return inp_t(text.begin(), text.end());
}

/**
 * @brief returns the positions of a PAM in a read of a guide and the PAM: :<length> if the PAM precedes the guide, else
 *        -<length>:
 * @param length the length of the PAM
 * @param pam_first whether the PAM precedes the guide
 */
inline model_range_t pam_range_of(uint64_t length, bool pam_first)
{
    model_range_t range;
    range.form = model_range_t::_interval;
    range.beg = pam_first ? 0 : -int64_t(length);
    range.end = int64_t(length);
    range.has_beg = !pam_first;
    range.has_end = pam_first;
    return range;
}

/**
 * @brief a CRISPR-like query (see apply_crispr_options): a read of a guide and a PAM of random IUPAC codes, the rules
 *        -iupac, no errors in the PAM, at most s substitutions, b insertions and b deletions, rules of gap openings in
 *        ranges (see random_opening_rules), and the cost bound s + b plus the cost of the cost rule of gap openings
 */
struct crispr_query_t {
    std::string pattern; // the read, or its reverse complement on the reverse strand (the pattern as it is searched)
    random_model_t model; // the rules
    uint64_t bound = 0; // s + b plus the cost of the cost rule of gap openings (0 without it)
    bool pam_last = false; // whether the PAM is at the end of pattern (else at its start)
};

/**
 * @brief returns a random CRISPR-like query of a guide: the PAM has a length in [1, max_random_pam_length], each of its
 *        symbols is pam_run_base or (with probability 1/2) a random IUPAC code, it follows the guide or (with
 *        probability 1/2) precedes it, and s and b are drawn from [0, max_model_counter]
 * @param guide the guide
 * @param reverse_strand whether the pattern is the reverse complement of the read
 * @param gen random number generator
 */
template <typename gen_t>
inline crispr_query_t random_crispr_query(const std::string& guide, bool reverse_strand, gen_t& gen)
{
    auto uniform = [&](uint64_t min, uint64_t max) { return std::uniform_int_distribution<uint64_t>(min, max)(gen); };
    std::string pam(uniform(1, max_random_pam_length), pam_run_base);
    for (char& c : pam) if (std::bernoulli_distribution()(gen)) c = iupac_symbols[uniform(0, iupac_symbols.size() - 1)];
    const bool pam_first = std::bernoulli_distribution()(gen);
    const std::string read = pam_first ? pam + guide : guide + pam;
    const uint64_t s = uniform(0, max_model_counter), b = uniform(0, max_model_counter);

    crispr_query_t query;
    query.pattern = reverse_strand ? reverse_complement(read) : read;
    query.bound = s + b;
    query.pam_last = pam_first == reverse_strand;
    query.model.iupac = true;
    query.model.rules = {
        { .kind = model_rule_t::_cost, .ops = APM_SUB | APM_INS | APM_DEL, .value = apm_forbidden,
            .range = pam_range_of(pam.size(), pam_first) },
        { .kind = model_rule_t::_counter, .ops = APM_SUB, .value = s },
        { .kind = model_rule_t::_counter, .ops = APM_INS, .value = b },
        { .kind = model_rule_t::_counter, .ops = APM_DEL, .value = b } };

    for (model_rule_t& rule : random_opening_rules(read.size(), gen)) {
        if (rule.kind == model_rule_t::_cost) query.bound += rule.value;
        query.model.rules.push_back(std::move(rule));
    }

    return query;
}

#endif // MOVE_R_TESTS_TEST_PATTERNS_HPP
