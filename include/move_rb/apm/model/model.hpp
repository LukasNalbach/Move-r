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
#include <tuple>
#include <optional>
#include <cstdint>
#include <limits>
#include <ratio>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <move_rb/apm/query.hpp>
#include <move_rb/apm/cigar.hpp>
#include <misc/fasta.hpp>

/**
 * @brief the operations of an alignment of a pattern P against a text window, as bits of a mask (named after the
 *        CIGAR operations)
 */
enum apm_op_t : uint8_t {
    APM_SUB = 1,  // a symbol of P aligned to a different text symbol that it does not match (X)
    APM_INS = 2,  // a symbol of P that is absent from the text (I)
    APM_DEL = 4,  // a text symbol that is absent from P (D)
    APM_OPEN = 8  // the first operation of a run of insertions or of deletions (a gap)
};

// the cost of an operation that is not allowed
static constexpr uint16_t apm_forbidden = std::numeric_limits<uint16_t>::max();

// the largest number of counters: the counters of an alignment are packed into one word, one byte lane per counter
static constexpr uint64_t apm_max_counters = sizeof(uint64_t);

/* the largest upper bound of a counter; with the bias of the lanes (see apm_costs_t::exceeds), the highest bit of a
   lane is set iff its counter exceeds its bound */
static constexpr uint64_t apm_max_counter_bound = std::numeric_limits<int8_t>::max();

/**
 * @brief returns a + b, or apm_forbidden if a + b exceeds bound (bound < apm_forbidden, so the sum also exceeds it if
 *        a summand is apm_forbidden)
 */
inline uint16_t apm_bounded_sum(uint32_t a, uint32_t b, uint64_t bound)
{ return a + b > bound ? apm_forbidden : uint16_t(a + b); }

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
 * a deletion between P[b - 1] and P[b] if b lies strictly inside range (see apm_costs_t::in_range); the opening of a
 * gap if the insertion or deletion that opens it is affected.
 */
struct apm_cost_rule_t {
    uint8_t ops = 0;
    uint16_t cost = 1; // apm_forbidden: the operations are not allowed
    apm_range_t range;
    std::string from; // symbols of P (substitutions and insertions)
    std::string to;   // text symbols (substitutions)
};

/** @brief a counter: an upper bound on the number of operations ops (a mask of apm_op_t) in a range of P (see
 *         apm_cost_rule_t) */
struct apm_counter_t {
    uint8_t ops = 0;
    uint8_t max = 0; // at most apm_max_counter_bound
    apm_range_t range;
};

/** @brief a symbol class: a symbol of P in from at a position in range also matches the text symbols in to */
struct apm_class_t {
    std::string from;
    std::string to;
    apm_range_t range;
};

/* with APM_COST_DP_AUTO, the cost DP runs if the cost bound allows at most this share of apm_costs_t::max_errors()
   errors as insertions and deletions, or as substitutions at their median cost */
using apm_cost_dp_auto_share = std::ratio<2, 3>;

/**
 * @brief whether the edit-distance search computes lower bounds on the costs of the alignments with a dynamic program
 *        next to the edit-distance matrix (see apm_cost_band)
 */
enum apm_cost_dp_t : uint8_t {
    /* if the cost bound allows at most 2/3 * apm_costs_t::max_errors() insertions and deletions, or at most that many
       substitutions at their median cost (see apm_cost_dp_auto_share): PRUNE if contexts can be discarded by their costs (see
       apm_costs_t::can_prune) and the occurrences are not written (see apm_model_t::writes_occurrences), else ON;
       otherwise OFF */
    APM_COST_DP_AUTO = 0,
    // the search computes the lower bounds and does not extend a text string once all of them exceed the cost bound
    APM_COST_DP_ON = 1,
    APM_COST_DP_OFF = 2,  // the search does not compute the costs
    // ON, and the search also discards contexts by their costs (see apm_costs_t::prunes), if possible
    APM_COST_DP_PRUNE = 3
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
    std::vector<apm_counter_t> counters; // at most apm_max_counters
    std::vector<apm_class_t> classes;
    bool iupac = false;   // an IUPAC code in P matches each of its bases (A, C, G, T)
    // the cost of substituting P[i] is the Phred quality score of P[i] (before the cost rules are applied)
    bool quality = false;
    /* the smallest cost of a substitution that the search counts as an error (see apm_costs_t::tau); 0: chosen for
       each pattern (see apm_costs_t::compile) */
    uint16_t tau = 0;
    apm_cost_dp_t cost_dp = APM_COST_DP_AUTO; // see apm_cost_dp_t
    bool writes_occurrences = false; // whether every reported occurrence is written to a file (see APM_COST_DP_AUTO)

    // returns whether the model is the default model
    bool is_default() const
    {
        return costs.empty() && counters.empty() && classes.empty() && !iupac && !quality && tau == 0 &&
            cost_dp == APM_COST_DP_AUTO;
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
 * @brief parses a cost rule "<ops>=<cost>[@<range>][/<from>,<to>]", where ops is a subset of the letters s, i, d, o
 *        (substitution, insertion, deletion, gap opening) and cost is a non-negative integer or inf
 * @param str the rule
 */
apm_cost_rule_t parse_apm_cost_rule(std::string_view str);

/**
 * @brief parses a counter "<ops>=<max>[@<range>]" (ops as in parse_apm_cost_rule)
 * @param str the counter
 */
apm_counter_t parse_apm_counter(std::string_view str);

/**
 * @brief parses a symbol class "<from>,<to>[@<range>]"
 * @param str the class
 */
apm_class_t parse_apm_class(std::string_view str);

/**
 * @brief an error model compiled for one pattern P and the alphabet of an index: the cost of every operation at every
 *        position of P, the counters incremented by each operation, and the bounds on the numbers of errors in the
 *        search derived from them
 *
 * Text symbols are addressed by their rank in the effective alphabet of the index (alph_map[c] - 1). A deletion lies
 * at a boundary b in [1, m - 1], between P[b - 1] and P[b]. The search counts every insertion and deletion and every
 * substitution with a cost of at least tau (see tau()) as an error; the other substitutions and the matches by a class
 * are free. The counters of an alignment are packed into one word with one byte lane per counter (see
 * apm_max_counters).
 */
class apm_costs_t {
protected:
    // ############################# TYPES AND CONSTANTS #############################

    static constexpr uint64_t num_byte_values = uint64_t(std::numeric_limits<uint8_t>::max()) + 1; // the number of byte values
    static constexpr uint64_t lane_bits = std::numeric_limits<uint8_t>::digits; // the width of a counter lane in bits
    // the highest bit of each lane
    static constexpr uint64_t lane_high_bits = (~uint64_t(0) / std::numeric_limits<uint8_t>::max()) << (lane_bits - 1);

    // a label of the alignment DP with counters: the cost and the counters of an alignment of P[0, i) against M[0, j)
    struct label_t {
        uint16_t cost;
        uint8_t step;     // the operation into this label (see align_reusing)
        uint8_t state;    // the last operation: 0 (match or substitution), 1 (insertion) or 2 (deletion)
        uint32_t prev;    // index of the preceding label, or no_label
        uint64_t counters; // packed counters
    };

    static constexpr uint32_t no_label = std::numeric_limits<uint32_t>::max(); // the index of a missing label

    // ############################# DATA MEMBERS #############################

    uint64_t _m = 0; // m = |P|
    uint16_t _bound = 0; // the cost bound: the largest cost of a valid alignment
    uint16_t _tau = 1; // see tau()
    distance_metric_t _metric = EDIT_DISTANCE;
    uint64_t _num_ranks = 0; // the size of the effective alphabet of the index
    std::vector<uint8_t> _pattern; // [0..m-1] P
    const std::vector<uint8_t>* _alph_map = nullptr; // the alphabet map of the last call of compile
    // [0..255] _rank[c] = the zero-based rank of byte c in the effective alphabet, or _num_ranks if c does not occur
    std::vector<uint8_t> _rank;
    // [0.._num_ranks-1] _unrank[x] = the byte of rank x
    std::vector<uint8_t> _unrank;
    // the matches: [0..m * _num_ranks - 1] _matches[i * _num_ranks + r] = 1 <=> P[i] matches the text symbol of rank r
    std::vector<uint8_t> _matches;
    /* the substitutions: [0..m * _num_ranks - 1] _sub[i * _num_ranks + r] = the cost of aligning P[i] to the text
       symbol of rank r (0 if it matches) */
    std::vector<uint16_t> _sub;
    /* the costs of the insertions, the deletions and of opening their gaps: [0..m-1] _ins[i] and _ins_open[i] of
       P[i]; [0..m] _del[b] and _del_open[b] of boundary b (_del[0] = _del[m] = apm_forbidden) */
    std::vector<uint16_t> _ins;
    std::vector<uint16_t> _del;
    std::vector<uint16_t> _ins_open;
    std::vector<uint16_t> _del_open;
    /* the packed counter increments of the operations, indexed as their costs: [0..m-1] those of a substitution of
       P[i], of an insertion of P[i] and of opening a gap of insertions at P[i]; [0..m] those of a deletion and of
       opening a gap of deletions at boundary b */
    std::vector<uint64_t> _sub_counts;
    std::vector<uint64_t> _ins_counts;
    std::vector<uint64_t> _del_counts;
    std::vector<uint64_t> _ins_open_counts;
    std::vector<uint64_t> _del_open_counts;
    /* the free bytes of all positions: [0.._free_beg[m]-1]; those of P[i] are _free_syms[_free_beg[i], _free_beg[i + 1]), P[i] first */
    std::vector<uint8_t> _free_syms;
    std::vector<uint32_t> _free_beg; // [0..m] see _free_syms
    /* [0..m-1] the cost of the cheapest error at P[i] (a counted substitution or an insertion) within the cost bound, or apm_forbidden */
    std::vector<uint16_t> _min_error_cost;
    // [0..m-1] the cost of the cheapest counted substitution of P[i] within the cost bound, or apm_forbidden
    std::vector<uint16_t> _min_sub_cost;
    // [0..m-1] 1 <=> each error at P[i] within the cost bound is counted by a counter
    std::vector<uint8_t> _all_errors_counted;
    uint64_t _num_counters = 0;
    /* the counters: [0.._num_counters-1] counter j counts the operations _counter_ops[j] (a mask of apm_op_t) in the
       range [_counter_beg[j], _counter_end[j]) of P, at most _counter_max[j] times */
    uint8_t _counter_ops[apm_max_counters] = {};
    uint64_t _counter_beg[apm_max_counters] = {};
    uint64_t _counter_end[apm_max_counters] = {};
    uint64_t _counter_max[apm_max_counters] = {};
    /* lane j: apm_max_counter_bound - _counter_max[j]; after adding it, the highest bit of lane j is set iff counter j
       exceeds its bound */
    uint64_t _counter_bias = 0;
    bool _affine = false; // see is_affine
    bool _bounds_costs = false; // see bounds_costs
    bool _prunes = false; // see prunes
    uint16_t _prune_slack = 0; // see prune_slack
    uint16_t _uniform_cost = 0; // see uniform_cost
    uint64_t _max_errors = 0; // max_errors(0, m)
    uint64_t _max_indels = 0; // max_num_errors(0, m, true)

    // ############################# INTERNAL METHODS #############################

    /**
     * @brief returns an upper bound on the number of errors (or, if indels_only, of insertions and deletions) of a
     *        valid alignment in the range [beg, end) of P, counting the deletions at the boundaries strictly inside it;
     *        the counters are taken into account unless counters is false
     */
    uint64_t max_num_errors(uint64_t beg, uint64_t end, bool indels_only, bool counters = true) const;

    // sets tau and computes the free symbols, the cheapest errors and the bounds of the search that depend on it
    void set_tau(uint16_t tau);

    /* chooses whether the edit-distance search computes the costs of the alignments and discards contexts by their
       costs (see apm_cost_dp_t) */
    void choose_cost_dp(const apm_model_t& model);

    /* returns the cost of each error if all substitutions, insertions and deletions have the same cost, there are no
       counters and opening a gap has cost 0 and is not counted, else 0 */
    uint16_t compute_uniform_cost() const;

    /**
     * @brief computes align_reusing without the bounds of the counters: one cost per cell and state of the dynamic
     *        program
     * @tparam str_t contiguous range type of M (one byte per symbol)
     * @param M the text window
     * @param cigar if not nullptr, the CIGAR of the alignment is written to it
     * @param counters if not nullptr, the packed counters of the alignment are written to it
     * @param reuse see align_reusing
     */
    template <std::ranges::contiguous_range str_t>
    std::pair<uint64_t, uint64_t> align_without_counters(const str_t& M, cigar_t<uint8_t>* cigar, uint64_t* counters, uint64_t reuse) const;

public:
    // ############################# CONSTRUCTORS #############################

    /**
     * @brief compiles a model for a pattern
     * @tparam pat_t contiguous range type of the pattern (one byte per symbol)
     * @param model the error model
     * @param P the pattern as it is searched
     * @param quality the Phred+33 qualities of the read P was taken from (if model.quality)
     * @param reverse_strand true <=> P is the reverse complement of the read the ranges, the qualities and the
     *        symbols of the rules refer to
     * @param bound the cost bound: the largest cost of a valid alignment (at most the largest error count that an
     *        occurrence can store, see aprx_occ_err_bits)
     * @param metric HAMMING_DISTANCE (only substitutions) or EDIT_DISTANCE
     * @param alph_map [0..255] maps a byte to its one-based rank in the effective alphabet of the index (0: absent)
     */
    template <std::ranges::contiguous_range pat_t>
    apm_costs_t(const apm_model_t& model, const pat_t& P, std::string_view quality, bool reverse_strand,
        uint16_t bound, distance_metric_t metric, const std::vector<uint8_t>& alph_map)
    { compile(model, P, quality, reverse_strand, bound, metric, alph_map); }

    apm_costs_t() = default;

    // ############################# CONSTRUCTION METHODS #############################

    /**
     * @brief compiles a model for a pattern, reusing the memory of this object (see the constructor); the ranks are
     *        recomputed only if alph_map is another vector than in the previous call. If model.tau is 0, tau is the
     *        candidate (1, or the cost of a substitution plus 1) that maximizes the number of positions without free
     *        symbols other than their own per part of a search with max_errors() + 1 parts.
     */
    template <std::ranges::contiguous_range pat_t>
    void compile(const apm_model_t& model, const pat_t& P, std::string_view quality, bool reverse_strand,
        uint16_t bound, distance_metric_t metric, const std::vector<uint8_t>& alph_map);

    // ############################# ACCESS METHODS #############################

    // returns the pattern length
    uint64_t length() const { return _m; }

    // returns P[i]
    uint8_t symbol(uint64_t i) const { return _pattern[i]; }

    // returns the cost bound: the largest cost of a valid alignment
    uint16_t bound() const { return _bound; }

    // returns the distance metric the model was compiled for
    distance_metric_t metric() const { return _metric; }

    // returns tau, the smallest cost of a substitution that the search counts as an error
    uint16_t tau() const { return _tau; }

    // returns the zero-based rank of a byte in the effective alphabet of the index (or num_ranks() if it is absent)
    uint64_t rank(uint8_t c) const { return _rank[c]; }

    // returns the size of the effective alphabet of the index
    uint64_t num_ranks() const { return _num_ranks; }

    // returns whether P[i] matches the text symbol of rank r
    bool matches(uint64_t i, uint64_t r) const { return r < _num_ranks && _matches[i * _num_ranks + r]; }

    // returns the cost of substituting P[i] by the text symbol of rank r (not a match)
    uint16_t sub(uint64_t i, uint64_t r) const { return r < _num_ranks ? _sub[i * _num_ranks + r] : apm_forbidden; }

    /* returns whether P[i] aligned to the text symbol of rank r is free in the search (a match or a substitution
       cheaper than tau) */
    bool is_free(uint64_t i, uint64_t r) const { return matches(i, r) || sub(i, r) < _tau; }

    // returns the bytes that are free at P[i] in the search, P[i] first
    std::span<const uint8_t> free_symbols(uint64_t i) const
    { return {_free_syms.data() + _free_beg[i], _free_syms.data() + _free_beg[i + 1]}; }

    // returns whether a byte other than P[i] is free at P[i]
    bool has_free(uint64_t i) const { return _free_beg[i + 1] - _free_beg[i] > 1; }

    // returns the cost of inserting P[i]
    uint16_t ins(uint64_t i) const { return _ins[i]; }

    // returns the cost of a deletion at boundary b
    uint16_t del(uint64_t b) const { return _del[b]; }

    // returns the cost of opening a gap of insertions at P[i]
    uint16_t ins_open(uint64_t i) const { return _ins_open[i]; }

    // returns the cost of opening a gap of deletions at boundary b
    uint16_t del_open(uint64_t b) const { return _del_open[b]; }

    // returns the packed counter increments of a substitution of P[i]
    uint64_t sub_count(uint64_t i) const { return _sub_counts[i]; }

    // returns the packed counter increments of an insertion of P[i]
    uint64_t ins_count(uint64_t i) const { return _ins_counts[i]; }

    // returns the packed counter increments of a deletion at boundary b
    uint64_t del_count(uint64_t b) const { return _del_counts[b]; }

    // returns the packed counter increments of opening a gap of insertions at P[i]
    uint64_t ins_open_count(uint64_t i) const { return _ins_open_counts[i]; }

    // returns the packed counter increments of opening a gap of deletions at boundary b
    uint64_t del_open_count(uint64_t b) const { return _del_open_counts[b]; }

    // returns the number of counters
    uint64_t num_counters() const { return _num_counters; }

    // returns the bound of counter j
    uint64_t counter_bound(uint64_t j) const { return _counter_max[j]; }

    // returns whether packed counters exceed the bound of a counter
    bool exceeds(uint64_t counters) const { return ((counters + _counter_bias) & lane_high_bits) != 0; }

    /* returns the lane-wise minimum of packed counters a and b that do not exceed their bounds (then the highest bit of
       each lane is 0, see exceeds) */
    static uint64_t min_counters(uint64_t a, uint64_t b)
    {
        // 1 in the lowest bit of each lane in which a is at least b
        const uint64_t a_not_less = (((a | lane_high_bits) - b) & lane_high_bits) >> (lane_bits - 1);
        const uint64_t mask = a_not_less * ((uint64_t(1) << lane_bits) - 1);
        return (b & mask) | (a & ~mask);
    }

    /* returns whether opening a gap has a cost or is counted (then the cost and the counters of an insertion or a
       deletion depend on the preceding operation) */
    bool is_affine() const { return _affine; }

    // returns whether the edit-distance search computes the costs of the alignments with apm_cost_band (see apm_cost_dp_t)
    bool bounds_costs() const { return _bounds_costs; }

    /**
     * @brief returns the cost of each error if all substitutions, insertions and deletions have the same cost (at least
     *        tau), there are no counters and opening a gap has cost 0, else 0; if it is not 0, the cost of an alignment
     *        is this cost times its number of errors (a match by a class is not an error)
     */
    uint16_t uniform_cost() const { return _uniform_cost; }

    /**
     * @brief returns whether the edit-distance search can discard contexts by their costs: the errors do not all have
     *        the same cost (else contexts are discarded by their numbers of errors), and the model does not have both
     *        affine gaps (see is_affine) and counters
     */
    bool can_prune() const { return _uniform_cost == 0 && !(_affine && _num_counters > 0); }

    /**
     * @brief returns the largest cost by which apm_cost_band can underestimate the cost of an alignment of a part
     *        compared to the cost of the whole alignment: the openings of the gaps at the two ends of the part
     *        (2 * the largest cost of opening a gap of insertions + the largest cost of opening a gap of deletions)
     */
    uint16_t prune_slack() const { return _prune_slack; }

    // returns whether the edit-distance search discards contexts by their costs (see apm_cost_dp_t and prune_slack)
    bool prunes() const { return _prunes; }

    /**
     * @brief returns an upper bound on the number of errors in the search (see the class description) of a valid
     *        alignment in the range [beg, end) of P, counting the deletions at the boundaries strictly inside it
     * @param beg first position of the range
     * @param end end of the range (exclusive)
     */
    uint64_t max_errors(uint64_t beg, uint64_t end) const { return max_num_errors(beg, end, false); }

    // returns an upper bound on the number of errors in the search of a valid alignment of P
    uint64_t max_errors() const { return _max_errors; }

    // returns an upper bound on the number of insertions and deletions of a valid alignment of P
    uint64_t max_indels() const { return _max_indels; }

    // returns whether no error is possible at P[i] and P[i] only matches itself
    bool is_literal(uint64_t i) const { return _min_error_cost[i] == apm_forbidden && !has_free(i); }

    // returns the longest range [beg, end) of literal positions of P with no possible deletion between them (the anchor)
    std::pair<uint64_t, uint64_t> anchor() const
    {
        uint64_t best_beg = 0, best_end = 0, beg = 0;

        for (uint64_t i = 0; i < _m; i++) {
            if (!is_literal(i)) { beg = i + 1; continue; }
            if (i > beg && del(i) <= bound()) beg = i;
            if (i + 1 - beg > best_end - best_beg) { best_beg = beg; best_end = i + 1; }
        }

        return {best_beg, best_end};
    }

    /**
     * @brief returns whether boundary b (between P[b - 1] and P[b]) lies in the range [beg, end) of positions, i.e.,
     *        whether beg < b < end
     */
    static bool in_range(uint64_t b, uint64_t beg, uint64_t end) { return beg < b && b < end; }

    // ############################# QUERY METHODS #############################

    /**
     * @brief computes the cheapest valid alignment of P against a prefix M[0, len) of M (len >= 1), with the shortest
     *        len among the cheapest ones
     * @tparam str_t contiguous range type of M (one byte per symbol)
     * @param M the text window
     * @param cigar if not nullptr, the CIGAR of the alignment is written to it
     * @return (cost, len), or (bound() + 1, 0) if there is no valid alignment
     */
    template <std::ranges::contiguous_range str_t>
    std::pair<uint64_t, uint64_t> align_prefix(const str_t& M, cigar_t<uint8_t>* cigar = nullptr) const
    { return align_reusing(M, cigar, 0); }

    /**
     * @brief computes align_prefix, reusing the cells of the dynamic program in the columns [0..reuse] of the previous
     *        string
     *
     * The cells are kept in thread_local storage: with reuse > 0, the previous call of align_reusing on this thread
     * must have been for this object and a string whose first reuse symbols are those of M (see locate_model, which
     * aligns the strings of the contexts in lexicographic order).
     * @tparam str_t contiguous range type of M (one byte per symbol)
     * @param M the text window
     * @param cigar if not nullptr, the CIGAR of the alignment is written to it
     * @param reuse the number of first symbols that M shares with the previous string (0: nothing is reused)
     */
    template <std::ranges::contiguous_range str_t>
    std::pair<uint64_t, uint64_t> align_reusing(const str_t& M, cigar_t<uint8_t>* cigar, uint64_t reuse) const;
};

/**
 * @brief a banded dynamic program over the costs of the alignments of a part P[beg, end) of a pattern, read in a
 *        direction, against a text that grows by one symbol per row; the costs and the counters of opening the gaps
 *        at the ends of the part are omitted, so each cell is a lower bound on the cost (in the model) of every
 *        alignment that ends in it, and with counters, it also holds a lower bound on each counter; a cell is
 *        discarded if its cost exceeds the bound or a counter exceeds its bound
 *
 * The cost of opening a gap of insertions is added at its first position: when the gap is entered (read to the right)
 * or left (read to the left). The cost of opening a gap of deletions is added at its boundary. Row i corresponds to i
 * text symbols, column c to c symbols of the part (in apm_costs_t, the rows correspond to the positions of P).
 */
class apm_cost_band {
protected:
    // ############################# DATA MEMBERS #############################

    const apm_costs_t* _costs = nullptr; // the compiled model
    uint64_t _bound = 0; // the cost bound of the model
    uint64_t _beg = 0, _len = 0; // the part is P[_beg, _beg + _len)
    uint64_t _num_ranks = 0; // costs.num_ranks() + 1 (the last rank is a symbol that does not occur in the index)
    // row i stores the columns [i - _cols_before, i + _cols_after]; _band = _cols_before + _cols_after + 1
    uint64_t _cols_before = 0, _cols_after = 0, _band = 0;
    uint64_t _states = 1; // 1, or 3 with gaps (0: match or substitution, 1: insertion, 2: deletion)
    bool _reads_right = true; // whether the part is read to the right
    /* the cells: [0..num_rows * _band * _states - 1] _rows[(i * _band + c + _cols_before - i) * _states + q] is the
       cost of cell (i, c) in state q */
    std::vector<uint16_t> _rows;
    bool _counts = false; // whether the counters of the cells are kept (see final_counters)
    bool _bounds_counters = false; // whether the cells are discarded by the smallest values of their counters
    /* the smallest value of each counter over the alignments that end in a cell, starting from the smallest values
       passed to init and restart: [0..num_rows * _band * _states - 1] _min_counters[(i * _band + c + _cols_before - i) *
       _states + q] of cell (i, c) in state q; a cell in which a counter exceeds its bound for every alignment is
       discarded */
    std::vector<uint64_t> _min_counters;
    // the counters of the cells: [0..num_rows * _band - 1] _counters[i * _band + c + _cols_before - i] of cell (i, c)
    std::vector<uint64_t> _counters;
    /* the counters of the operations on the part, by the number c of symbols of the part in reading direction:
       [0.._len * _num_ranks - 1] _sub_count_vals[c * _num_ranks + r] of aligning the c-th symbol to rank r;
       [0.._len-1] _ins_count_vals[c] of inserting the c-th symbol; [0.._len] _del_count_vals[c] of a deletion after c
       symbols */
    std::vector<uint64_t> _sub_count_vals;
    std::vector<uint64_t> _ins_count_vals;
    std::vector<uint64_t> _del_count_vals;
    // the costs of the operations on the part, indexed as the counters
    std::vector<uint16_t> _sub_vals;
    std::vector<uint16_t> _ins_vals;
    std::vector<uint16_t> _del_vals;
    std::vector<uint16_t> _ins_open_in;  // [0.._len-1] added when a gap of insertions is entered at the c-th symbol
    std::vector<uint16_t> _ins_open_out; // [0.._len] added when a gap of insertions is left after c symbols
    std::vector<uint16_t> _del_open;     // [0.._len] added when a gap of deletions is opened after c symbols
    // the counters of opening the gaps, indexed as _ins_open_in, _ins_open_out and _del_open
    std::vector<uint64_t> _ins_open_in_count_vals;
    std::vector<uint64_t> _ins_open_out_count_vals;
    std::vector<uint64_t> _del_open_count_vals;

    // ############################# INTERNAL METHODS #############################

    // returns the position of P of the c-th symbol of the part in reading direction
    uint64_t pos(uint64_t c) const { return _reads_right ? _beg + c : _beg + _len - 1 - c; }

    // returns the boundary of P after c symbols of the part in reading direction
    uint64_t boundary(uint64_t c) const { return _reads_right ? _beg + c : _beg + _len - c; }

    /**
     * @brief computes cell (i, c) with the smallest values of the counters (see _min_counters), for the rank r of the
     *        text symbol of row i; x is the index of the cell in row i, and from_above whether cell (i - 1, c) lies in
     *        the band
     */
    void compute_cell_counted(uint64_t i, uint64_t c, uint64_t x, uint64_t r, bool from_above);

    // returns a + b + c, or apm_forbidden if it exceeds the bound
    uint16_t add_bounded(uint32_t a, uint32_t b, uint32_t c = 0) const { return apm_bounded_sum(a, b + c, _bound); }

public:
    // ############################# CONSTRUCTION METHODS #############################

    /**
     * @brief starts the dynamic program
     * @param costs the compiled model
     * @param beg first position of the part
     * @param end end of the part (exclusive)
     * @param dir the direction the part is read in
     * @param cost_in the cost before the part
     * @param counters_in the packed counters of an alignment before the part with cost cost_in (see final_counters)
     * @param min_counters_in the smallest value of each counter over the alignments before the part (see
     *        final_min_counters)
     * @param num_rows the number of rows (text symbols + 1)
     * @param restart_rows the rows [1..restart_rows] can be restarted (see restart)
     */
    void init(const apm_costs_t& costs, uint64_t beg, uint64_t end, direction_t dir, uint16_t cost_in,
        uint64_t counters_in, uint64_t min_counters_in, uint64_t num_rows, uint64_t restart_rows = 0);

    /**
     * @brief computes row i from row i - 1 for the next text symbol
     * @param i [1..num_rows-1] the row
     * @param sym the text symbol
     * @return whether some cell of row i is at most the bound of the model
     */
    bool compute_row(uint64_t i, uint8_t sym);

    /**
     * @brief adds an alignment that starts in cell (i, 0) with a cost, i.e., before the part, after i text symbols
     * @param i [1..restart_rows] the row (computed)
     * @param cost the cost of the alignment in cell (i, 0)
     * @param counters the packed counters of the alignment
     * @param min_counters the smallest value of each counter over the alignments that start in cell (i, 0)
     * @return whether some cell of row i is at most the bound of the model
     */
    bool restart(uint64_t i, uint16_t cost, uint64_t counters, uint64_t min_counters);

    // ############################# QUERY METHODS #############################

    // returns the cost of the cell of row i in which the whole part is aligned, or apm_forbidden
    uint16_t final_cost(uint64_t i) const;

    /**
     * @brief returns the packed counters of an alignment with the cost of final_cost(i), if the model has counters
     *        and no gap opening (else 0): the dynamic program stores, for each cell, the counters of one of the cheapest
     *        alignments that end in it, starting from counters_in and from the counters passed to restart
     */
    uint64_t final_counters(uint64_t i) const;

    /* returns the smallest value of each counter over the alignments that end in the cell of row i in which the whole
       part is aligned (0 without counters) */
    uint64_t final_min_counters(uint64_t i) const;

    // returns the smallest cost of the cells of row i in which the part is not aligned completely, or apm_forbidden
    uint16_t min_partial_cost(uint64_t i) const;
};

// ############################# PLAN OF A QUERY #############################

// the partition of a pattern into the parts of a search scheme (see move_rb/apm/apm.hpp)
template <typename idx_t, query_support_t query_support>
class apm_partition;

/**
 * @brief the partition of a pattern and the search scheme of a query with an error model
 *
 * If the pattern has an anchor, i.e., a range of positions without possible errors and without free symbols (see
 * apm_costs_t::anchor), and the anchor occurs at most as often as the first part of each search of the scheme, the
 * anchored search is run: a single search that starts with the anchor, extends it to the end of the pattern and then to
 * its start, with lower bounds 0 and the upper bounds lowered as below. Otherwise, the searches of the given scheme are
 * run with lowered upper bounds: the upper bound of each step is lowered to the largest number of errors that a valid
 * alignment can have in the parts searched until then (see apm_costs_t::max_errors), and a search with a lower bound
 * above its upper bound is dropped. For the edit distance, all lower bounds are 0 if an upper bound is lowered or if the
 * costs are computed in the search (see apm_costs_t::bounds_costs). With apm_params_t::lower_upper_bounds = false, the
 * upper bounds are not lowered; with apm_params_t::anchored_search = false, the anchored search is not run.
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
    partition_t _partition;               // the partition of the pattern for the searches of the scheme
    std::optional<partition_t> _anchored; // the partition of the anchored search, if it is run
    search_scheme_t _scheme;              // the searches that are run, over the parts of partition()

public:
    /**
     * @brief plans a query with an error model
     * @param index the index to search in
     * @param P the pattern
     * @param scheme the search scheme (its k must be at least params.costs->max_errors())
     * @param params the query parameters (params.costs must be set)
     */
    apm_model_plan(const idx_t& index, const inp_t& P, const search_scheme_t& scheme, const apm_params_t& params)
        : _partition(index, P, scheme.p, params)
    {
        const apm_costs_t& costs = *params.costs;
        const uint64_t m = P.size();
        const uint64_t p = scheme.p;

        if (scheme.k < costs.max_errors()) {
            throw std::invalid_argument("the search scheme has fewer errors than the largest number of errors of the error model");
        }

        // the computed values of costs.max_errors(beg, end), as (beg, end, value)
        std::vector<std::tuple<uint64_t, uint64_t, uint64_t>> max_errors;

        // returns costs.max_errors(beg, end)
        auto max_errors_in = [&](uint64_t beg, uint64_t end) {
            for (auto [b, e, v] : max_errors) if (b == beg && e == end) return v;
            max_errors.emplace_back(beg, end, costs.max_errors(beg, end));
            return std::get<2>(max_errors.back());
        };

        // whether the upper bounds of the searches are lowered
        const bool lower = params.lower_upper_bounds;
        auto [a_beg, a_end] = costs.anchor();

        if (a_beg < a_end && params.anchored_search) {
            // the smallest number of occurrences of the first part of a search (a part without a context counts as
            // occurring more often than any string)
            uint64_t min_first_occ = std::numeric_limits<uint64_t>::max();
            for (const search_t& S : scheme.S) min_first_occ = std::min(min_first_occ, _partition.num_occ(S[0].part));

            /* the anchored search: the anchor, then the parts to its right, then the parts to its left, with the bounds of
               the parts of _partition outside the anchor */

            if (_partition.num_occ_of(P, a_beg, a_end) <= min_first_occ) {
                std::vector<uint64_t> bounds { 0, a_beg, a_end, m };
                for (uint64_t b : _partition.bounds()) if (b < a_beg || b > a_end) bounds.emplace_back(b);
                std::sort(bounds.begin(), bounds.end());
                bounds.erase(std::unique(bounds.begin(), bounds.end()), bounds.end());
                const uint64_t anchor_part = std::find(bounds.begin(), bounds.end(), a_beg) - bounds.begin();
                const partition_t& parts = _anchored.emplace(index, P, std::move(bounds), params);
                search_t search;
                uint64_t beg = a_beg, end = a_end; // the positions searched so far are P[beg, end)

                // appends the step that searches the part with index part
                auto add_step = [&](uint64_t part) {
                    beg = std::min(beg, parts.beg(part));
                    end = std::max(end, parts.end(part));
                    const uint64_t k_max = lower ? std::min<uint64_t>(scheme.k, max_errors_in(beg, end)) : scheme.k;
                    search.emplace_back(search_step_t{.part = uint16_t(part), .k_min = 0, .k_max = uint16_t(k_max)});
                };

                for (uint64_t part = anchor_part; part < parts.size(); part++) add_step(part);
                for (uint64_t part = anchor_part; part-- > 0;) add_step(part);

                _scheme.k = scheme.k;
                _scheme.p = parts.size();
                _scheme.S = { std::move(search) };
                return;
            }
        }

        // the searches of the scheme, with lowered upper bounds if lower
        _scheme.k = scheme.k;
        _scheme.p = p;
        _scheme.S.clear();
        bool lowered = false; // whether an upper bound is lowered

        for (const search_t& S : scheme.S) {
            search_t search = S;
            uint64_t beg = _partition.beg(S[0].part), end = _partition.end(S[0].part); // the positions searched so far
            bool feasible = true; // whether no step has a lower bound above its upper bound

            for (uint64_t j = 0; j < p; j++) {
                beg = std::min(beg, _partition.beg(S[j].part));
                end = std::max(end, _partition.end(S[j].part));
                if (lower) search[j].k_max = uint16_t(std::min<uint64_t>(S[j].k_max, max_errors_in(beg, end)));
                lowered |= search[j].k_max < S[j].k_max;
                feasible &= search[j].k_min <= search[j].k_max;
            }

            if (feasible) _scheme.S.emplace_back(std::move(search));
        }

        /* for edit distance, a valid alignment can be missed because of a lower bound if the alignment of the same text
           string with the fewest errors exceeds an upper bound or the cost bound; then the lower bounds are set to 0 */

        if (costs.metric() == EDIT_DISTANCE && (lowered || costs.bounds_costs())) {
            for (search_t& S : _scheme.S) for (search_step_t& step : S) step.k_min = 0;
        }
    }

    // returns the partition of the pattern
    const partition_t& partition() const { return _anchored ? *_anchored : _partition; }

    // returns the search scheme over the parts of partition()
    const search_scheme_t& scheme() const { return _scheme; }
};

#include "model.tpp"

#endif // MOVE_R_MOVE_RB_APM_MODEL_MODEL_HPP
