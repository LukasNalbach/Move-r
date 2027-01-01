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
 * @file model.hpp
 * @brief error models of approximate pattern matching: operations, cost rules, counters and symbol classes
 */

#ifndef MOVE_R_MOVE_RB_APM_MODEL_MODEL_HPP
#define MOVE_R_MOVE_RB_APM_MODEL_MODEL_HPP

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

#include <move_rb/apm/query.hpp>
#include <move_rb/apm/model/score.hpp>
#include <misc/parse.hpp>

/**
 * @brief the operations of an alignment of a pattern P against a text window, as bits of a mask (named after the
 *        CIGAR operations)
 */
enum apm_op_t : uint8_t {
    APM_SUB = 1,  // a symbol of P aligned to a different text symbol that it does not match (X)
    APM_INS = 2,  // a symbol of P that is absent from the text (I)
    APM_DEL = 4,  // a text symbol that is absent from P (D)
    APM_OPEN_INS = 8,  // the first operation of a run of insertions (a gap of insertions)
    APM_OPEN_DEL = 16, // the first operation of a run of deletions (a gap of deletions)
    APM_OPEN = APM_OPEN_INS | APM_OPEN_DEL // the first operation of a gap
};

/**
 * @brief a range [beg, end) of positions of P; negative values are counted from the end of P (-1 is the last
 *        position), as in a Python slice
 */
struct apm_range_t {
    int64_t beg = 0;
    int64_t end = std::numeric_limits<int64_t>::max();

    /**
     * @brief returns the absolute range [beg, end) for a pattern of length m, clamped to [0, m]
     * @param m the pattern length
     */
    std::pair<uint64_t, uint64_t> absolute(uint64_t m) const;
};

/**
 * @brief a cost rule: the cost of the operations ops (a mask of apm_op_t) in a range of P
 *
 * A substitution of P[i] by the text symbol c is affected if i lies in range, P[i] is in from (or from is empty)
 * and c is in to (or to is empty); an insertion of P[i] if i lies in range and P[i] is in from (or from is empty);
 * a deletion of the text symbol c between P[b - 1] and P[b] if b lies strictly inside range (see
 * apm_costs_t::in_range) and c is in to (or to is empty); the opening of a gap if its first insertion or deletion is
 * affected in this way (also on the reverse strand, see apm_costs_t::opens_at_gap_end).
 */
struct apm_cost_rule_t {
    uint8_t ops = 0;
    uint16_t cost = 1; // apm_forbidden: the operations are not allowed
    apm_range_t range;
    std::string from; // symbols of P (substitutions, insertions and openings of gaps of insertions)
    std::string to;   // text symbols (substitutions, deletions and openings of gaps of deletions)
};

/** @brief a counter: an upper bound on the number of operations ops (a mask of apm_op_t) in a range of P that from
 *         and to affect (see apm_cost_rule_t) */
struct apm_counter_t {
    uint8_t ops = 0;
    uint16_t max = 0; // at most apm_max_counter_bound
    apm_range_t range;
    std::string from; // symbols of P (as in apm_cost_rule_t)
    std::string to;   // text symbols (as in apm_cost_rule_t)
};

/** @brief a symbol class: a symbol of P in from at a position in range also matches the text symbols in to */
struct apm_class_t {
    std::string from;
    std::string to;
    apm_range_t range;
};

/**
 * @brief an error model for approximate pattern matching: the cost of an alignment of P against a text window is the
 *        sum of the costs of its operations; the alignment is valid if its cost is at most the cost bound and no
 *        counter exceeds its upper bound
 *
 * By default, each substitution, insertion and deletion has cost 1, opening a gap has cost 0, there are no counters,
 * and a symbol only matches itself; the cost bound is the maximum number of errors k of the query. An alignment does
 * not start or end with a deletion.
 */
struct apm_model_t {
    std::vector<apm_cost_rule_t> costs; // applied in this order (an operation has the cost of the last rule that applies to it)
    std::vector<apm_counter_t> counters; // at most apm_max_counters_with_bound(the largest bound)
    std::vector<apm_class_t> classes;
    apm_score_t score; // applied before the cost rules, so that they override it
    bool iupac = false;   // an IUPAC code in P matches each of its bases and each code that stands only for such bases (see iupac_matches)
    // the cost of substituting P[i] is the Phred quality score of P[i] (before the cost rules are applied)
    bool quality = false;
    /* the smallest cost of a substitution that the search counts as an error (see apm_costs_t::tau); 0: chosen for
       each pattern (see apm_costs_t::choose_tau) */
    uint16_t tau = 0;

    // returns whether a cost rule or a quality gives an error another cost than 1 or the opening of a gap another cost than 0
    bool has_costs() const
    {
        auto changes_cost = [](const apm_cost_rule_t& rule) {
            const bool default_cost = (rule.cost == 1 && !(rule.ops & APM_OPEN)) || (rule.cost == 0 && !(rule.ops & ~APM_OPEN));
            return rule.cost != apm_forbidden && !default_cost;
        };

        return quality || std::ranges::any_of(costs, changes_cost);
    }

    // returns whether the costs of the search are those of the factors of the score (see apm_score_t)
    bool has_score_costs() const { return score.kind != APM_SCORE_NONE && !score.guide_offset; }

    // returns whether the model is the default model
    bool is_default() const
    {
        return costs.empty() && counters.empty() && classes.empty() && score.kind == APM_SCORE_NONE && !iupac &&
            !quality && tau == 0;
    }
};

/**
 * @brief parses a non-negative integer or "inf" (apm_forbidden)
 * @param str the value
 * @param what the name of the value in the error message
 */
uint64_t parse_apm_value(std::string_view str, const std::string& what);

/**
 * @brief parses a range "<beg>:<end>", "<beg>:", ":<end>" or "<pos>" (see apm_range_t)
 * @param str the range
 */
apm_range_t parse_apm_range(std::string_view str);

/**
 * @brief parses a cost rule "<ops>=<cost>[@<range>][/<from>,<to>]", where ops is a comma-separated list of the
 *        operations s, i, d, oi, od and o (substitution, insertion, deletion, opening of a gap of insertions, of a gap
 *        of deletions, of a gap of either kind) and cost is a non-negative integer or inf
 * @param str the rule
 */
apm_cost_rule_t parse_apm_cost_rule(std::string_view str);

/**
 * @brief parses a counter "<ops>=<max>[@<range>][/<from>,<to>]" (ops and symbols as in parse_apm_cost_rule)
 * @param str the counter
 */
apm_counter_t parse_apm_counter(std::string_view str);

/**
 * @brief parses a symbol class "<from>,<to>[@<range>]"
 * @param str the class
 */
apm_class_t parse_apm_class(std::string_view str);

/**
 * @brief sets the threshold of the score of a model and derives what its search needs: the scale of the costs, the
 *        cost bound and, with the MIT score, a counter of the substitutions (see apm_score_t); with the edit distance
 *        and without a guide, it throws std::invalid_argument for the MIT score, which is defined only for
 *        substitutions, and if the factor of an insertion or a deletion is so close to 1 that its cost is 0 (then a
 *        valid alignment could have any number of them)
 * @param model the model, with a score
 * @param min_score the threshold, in (0, 1]
 * @param metric the distance metric of the search
 * @return the cost bound of the search
 */
uint16_t set_apm_min_score(apm_model_t& model, double min_score, distance_metric_t metric);

#include "model.tpp"

#endif // MOVE_R_MOVE_RB_APM_MODEL_MODEL_HPP
