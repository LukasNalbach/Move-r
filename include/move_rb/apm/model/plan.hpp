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
 * @file plan.hpp
 * @brief the plan of a query with an error model: the parts of the pattern and the bounds of the searches (apm_model_plan),
 *        from an estimate of the number of strings that a search extends (apm_search_estimate)
 */

#ifndef MOVE_R_MOVE_RB_APM_MODEL_PLAN_HPP
#define MOVE_R_MOVE_RB_APM_MODEL_PLAN_HPP

#include <algorithm>
#include <array>
#include <bit>
#include <functional>
#include <iterator>
#include <tuple>
#include <optional>
#include <cstdint>
#include <limits>
#include <numeric>
#include <ratio>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <move_rb/apm/model/costs.hpp>

// the partition of a pattern into the parts of a search scheme (see move_rb/apm/apm.hpp)
template <typename idx_t, query_support_t query_support>
class apm_partition;

// returns the bounds of p parts of a pattern of length m with equal lengths: [0..p] part i is [bounds[i], bounds[i + 1])
inline std::vector<uint64_t> equal_part_bounds(uint64_t m, uint64_t p)
{
    std::vector<uint64_t> bounds(p + 1, 0);
    // each part contains at least one symbol
    for (uint64_t i = 1; i < p; i++) bounds[i] = std::clamp<uint64_t>((i * m) / p, bounds[i - 1] + 1, m - (p - i));
    bounds[p] = m;
    return bounds;
}

// returns the length of the text of an index and the number of runs of its BWT (the length if the index does not give it)
template <typename idx_t>
std::pair<double, double> apm_text_size(const idx_t& index);

/**
 * @brief returns the statistics of the text of an index
 * @tparam idx_t the bidirectional index type
 * @param index the index
 * @param costs a model compiled for the alphabet of the index
 */
template <typename idx_t>
apm_text_statistics_t apm_text_statistics(const idx_t& index, const apm_costs_t& costs);

/**
 * @brief returns the bounds of p parts of a range of the pattern of a compiled model with equal weights: a position without a
 *        free symbol other than its own has the weight 1, and a position with other free symbols the weight log(q) / log(q_0),
 *        where q is the probability that a random symbol of the text is free at the position and q_0 the probability that two
 *        random symbols of the text are equal. Without such positions, the parts have equal lengths (see equal_part_bounds).
 * @param costs the compiled model
 * @param text the statistics of the text
 * @param p the number of parts (at most the length of the range)
 * @param beg the range is P[beg, end)
 * @param end the end of the range, or of P if it is larger
 * @return [0..p] part i is P[bounds[i], bounds[i + 1])
 */
std::vector<uint64_t> apm_part_bounds(const apm_costs_t& costs, const apm_text_statistics_t& text, uint64_t p, uint64_t beg = 0,
    uint64_t end = std::numeric_limits<uint64_t>::max());

// returns the probability that a random symbol of a text with the given statistics is free at position i of the pattern of a compiled model
double apm_free_probability(const apm_costs_t& costs, const apm_text_statistics_t& text, uint64_t i);

/**
 * @brief estimates the number of strings that a search extends, as the expected number for a random text with the statistics
 *        of the text
 *
 * The parts are read in the order of the search. For each number of symbols read, the dynamic program counts the strings
 * that the pattern aligns to within the bounds, by their number of errors, their cost and their number of insertions and
 * deletions; each of these strings occurs with the probability min(1, d), where d is the expected number of the
 * num_strings distinct strings of the text that are equal to it.
 */
class apm_search_estimate {
public:
    // a part P[beg, end) and the largest number of errors after it
    struct part_t {
        uint64_t beg;
        uint64_t end;
        uint64_t max_errors;
    };

protected:
    // ############################# TYPES AND CONSTANTS #############################

    // the costs are rounded down to at most this many values
    static constexpr uint64_t max_cost_levels = 16;

    // the search is not followed further once the expected number of strings of one length is below this
    static constexpr double min_strings = 1e-3;

    // the text symbols whose alignment with a position has the same number of errors and the same cost
    struct symbols_t {
        double weight; // the sum of their weights (see apm_text_statistics_t)
        uint64_t errors;
        uint64_t level; // the cost level
    };

    // ############################# DATA MEMBERS #############################

    const apm_costs_t& _costs; // the compiled model
    const apm_text_statistics_t& _text; // the statistics of the text
    uint64_t _num_levels = 1; // the number of cost levels (1 if the cost of an alignment is determined by its number of errors)
    bool _counts_indels = false; // whether the number of insertions and deletions is counted
    std::vector<symbols_t> _symbols; // the text symbols that can be aligned with each position within the bound
    std::vector<uint64_t> _symbols_beg; // [0..m] the ranges of the positions in _symbols

    // returns the level of a cost of at most the bound
    uint64_t level_of(uint64_t cost) const
    { return _num_levels > _costs.bound() ? cost : cost * (_num_levels - 1) / _costs.bound(); }

public:
    // ############################# CONSTRUCTORS #############################

    // prepares the estimates for a compiled model (with its current tau) and the statistics of the text
    apm_search_estimate(const apm_costs_t& costs, const apm_text_statistics_t& text);

    // ############################# QUERY METHODS #############################

    /**
     * @brief returns the expected number of strings that a search extends, or a number above the limit if it is above the limit
     * @param parts the parts in the order of the search
     * @param first_occ the number of occurrences of the strings that the first part matches, or a negative number if it is not
     *        known (then it is the expected one)
     * @param limit the limit
     */
    double num_strings(std::span<const part_t> parts, double first_occ, double limit) const;

    /**
     * @brief returns the expected number of strings that the searches of a scheme extend, or a number above the limit if it is above
     *        the limit
     * @param scheme the search scheme
     * @param bounds [0..scheme.p] part i is P[bounds[i], bounds[i + 1])
     * @param limit the limit
     */
    double num_strings(const search_scheme_t& scheme, std::span<const uint64_t> bounds, double limit) const;

    /**
     * @brief moves the bounds of the parts of the pattern one at a time to the position with which the searches of a scheme are
     *        expected to extend the fewest strings, until no bound is moved or max_steps steps of the dynamic program are used
     * @param scheme the search scheme
     * @param bounds [0..scheme.p] part i is P[bounds[i], bounds[i + 1])
     * @param max_steps the largest number of steps of the dynamic program
     * @return the bounds
     */
    std::vector<uint64_t> moved_part_bounds(const search_scheme_t& scheme, std::vector<uint64_t> bounds, double max_steps) const;
};

/**
 * @brief the partition of a pattern and the searches of a query with an error model
 *
 * There are two kinds of alternatives, and the one that is expected to extend the fewest strings is run (see
 * apm_search_estimate):
 * 1. The searches of the given scheme over parts of equal weights (see apm_part_bounds), with upper bounds of at most the largest
 *    number of errors of a valid alignment (see restricted_searches).
 * 2. For each core, i.e., a range of P in which fewer errors are possible than in P: the searches of the scheme for this number
 *    of errors over parts of equal weights of the core, each followed by the parts of 1. outside the core from the core outwards
 *    (first on the side with more positions; a part that overlaps the core is cut at its border), with the lower bound of its
 *    last step. The cores are the anchor, i.e., the longest range of positions without possible errors
 *    and without free symbols (see apm_costs_t::anchor), which is searched exactly as one part, and for each counter of the
 *    model its range and the ranges before and after it, extended by the adjacent positions at which no error is possible, if
 *    no error is possible in the range or apm_params_t::core_schemes has a scheme for its number of errors.
 * If consecutive positions with free symbols other than their own match at least as many strings as the searches of the scheme read
 * positions (the product of their numbers of free symbols is at least the length of the pattern times the number of searches), the
 * bounds of the parts of 1. are moved to positions with which the searches are expected to extend fewer strings (see
 * apm_search_estimate::moved_part_bounds), with at most max_steps_per_string steps of the dynamic program of the estimate per string
 * that the best alternative found before is expected to extend.
 * With apm_params_t::anchored_search = false, the anchor is not a core.
 *
 * @tparam idx_t the bidirectional index type
 * @tparam query_support COUNT or LOCATE
 */
template <typename idx_t, query_support_t query_support>
class apm_model_plan {
public:
    using inp_t = typename idx_t::inp_t;
    using partition_t = apm_partition<idx_t, query_support>;

protected:
    using part_t = apm_search_estimate::part_t;

    // the largest number of steps of the dynamic program of the estimate per expected string for moving the bounds of the parts
    static constexpr double max_steps_per_string = 8;

    std::optional<partition_t> _partition; // the partition of the pattern
    search_scheme_t _scheme;               // the searches that are run, over the parts of the partition
    std::vector<uint64_t> _scheme_bounds;  // see scheme_bounds()

    /**
     * @brief returns the searches of a scheme with upper bounds of at most costs.max_errors(); a search with a lower bound above its
     *        upper bound is dropped. For the edit distance without exact labels (see apm_costs_t::has_exact_labels), all lower bounds
     *        are 0
     * @param scheme the search scheme
     * @param costs the compiled model
     */
    static search_scheme_t restricted_searches(const search_scheme_t& scheme, const apm_costs_t& costs);

public:
    /**
     * @brief plans a query with an error model
     * @param index the index to search in
     * @param P the pattern
     * @param scheme the search scheme (its k must be at least params.costs->max_errors())
     * @param params the query parameters (params.costs must be set)
     */
    apm_model_plan(const idx_t& index, const inp_t& P, const search_scheme_t& scheme, const apm_params_t& params);

    // returns the partition of the pattern
    const partition_t& partition() const { return *_partition; }

    // returns the search scheme over the parts of partition()
    const search_scheme_t& scheme() const { return _scheme; }

    // returns the bounds of the parts of the given scheme in alternative 1: [0..p] part i is P[bounds[i], bounds[i + 1])
    const std::vector<uint64_t>& scheme_bounds() const { return _scheme_bounds; }
};

#include "plan.tpp"

#endif // MOVE_R_MOVE_RB_APM_MODEL_PLAN_HPP
