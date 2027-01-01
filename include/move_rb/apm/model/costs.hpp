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
 * @file costs.hpp
 * @brief an error model compiled for one pattern and the alphabet of an index (apm_costs_t), and the packed counters of an
 *        alignment
 */

#ifndef MOVE_R_MOVE_RB_APM_MODEL_COSTS_HPP
#define MOVE_R_MOVE_RB_APM_MODEL_COSTS_HPP

#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <functional>
#include <iterator>
#include <tuple>
#include <optional>
#include <cstdint>
#include <limits>
#include <numeric>
#include <ranges>
#include <ratio>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <move_rb/apm/query.hpp>
#include <move_rb/apm/cigar.hpp>
#include <move_rb/apm/edit_distance_matrix.hpp>
#include <move_rb/apm/model/model.hpp>
#include <misc/fasta.hpp>
#include <misc/parse.hpp>

/* the counters of an alignment are packed into words of apm_counter_word_bits bits, in lanes of the same width (see
   apm_counter_lane_bits); a lane does not cross the boundary of a word */
inline constexpr uint64_t apm_counter_word_bits = std::numeric_limits<uint64_t>::digits;

/* the number of words of the wide counters (512 bits, the width of an AVX-512 register); the counters of a query that
   fit into one word take one word (see apm_costs_t::counter_words) */
inline constexpr uint64_t apm_wide_counter_words = 8;

// the smallest width of a counter lane in bits (see apm_costs_t::add_counters)
inline constexpr uint64_t apm_min_counter_lane_bits = 3;

// the largest number of counters of a query (with bounds of at most 3)
inline constexpr uint64_t apm_max_counters = apm_wide_counter_words * (apm_counter_word_bits / apm_min_counter_lane_bits);

/**
 * @brief returns the width in bits of the counter lanes of a query whose largest counter bound is max_bound: a lane
 *        holds max_bound + 1 (a counter that exceeds its bound, see apm_costs_t::add_counters) plus the bias of
 *        apm_costs_t::exceeds without a carry into the next lane
 */
inline constexpr uint64_t apm_counter_lane_bits(uint64_t max_bound)
{ return std::max<uint64_t>(apm_min_counter_lane_bits, std::bit_width(max_bound) + 1); }

// returns the number of counter lanes in one word of a query whose largest counter bound is max_bound
inline constexpr uint64_t apm_counter_lanes_per_word(uint64_t max_bound)
{ return apm_counter_word_bits / apm_counter_lane_bits(max_bound); }

// returns the largest number of counters of a query whose largest counter bound is max_bound
inline constexpr uint64_t apm_max_counters_with_bound(uint64_t max_bound)
{ return apm_wide_counter_words * apm_counter_lanes_per_word(max_bound); }

/**
 * @brief packed counters in num_words words of apm_counter_word_bits bits; the operators work word by word, so that a
 *        carry or a borrow does not cross into the next word, and the compiler can vectorize them
 * @tparam num_words the number of words: 1, or apm_wide_counter_words (see apm_costs_t::counter_words)
 */
template <uint64_t num_words>
struct apm_counters {
    std::array<uint64_t, num_words> words {};

    // returns the first num_words words of x
    template <uint64_t other_words>
    static apm_counters first_words_of(const apm_counters<other_words>& x)
    {
        static_assert(num_words <= other_words);
        apm_counters result;
        for (uint64_t w = 0; w < num_words; w++) result.words[w] = x.words[w];
        return result;
    }

    // returns whether a bit is set
    bool any() const
    {
        uint64_t bits = 0;
        for (uint64_t w = 0; w < num_words; w++) bits |= words[w];
        return bits != 0;
    }

    // returns op(a.words[w], b.words[w]) for every word w
    template <typename op_t>
    static apm_counters word_wise(const apm_counters& a, const apm_counters& b, op_t op)
    {
        apm_counters result;
        for (uint64_t w = 0; w < num_words; w++) result.words[w] = op(a.words[w], b.words[w]);
        return result;
    }

    friend bool operator==(const apm_counters& a, const apm_counters& b) = default;
    friend apm_counters operator+(const apm_counters& a, const apm_counters& b) { return word_wise(a, b, std::plus<uint64_t>()); }
    friend apm_counters operator-(const apm_counters& a, const apm_counters& b) { return word_wise(a, b, std::minus<uint64_t>()); }
    friend apm_counters operator&(const apm_counters& a, const apm_counters& b) { return word_wise(a, b, std::bit_and<uint64_t>()); }
    friend apm_counters operator|(const apm_counters& a, const apm_counters& b) { return word_wise(a, b, std::bit_or<uint64_t>()); }
    friend apm_counters operator~(const apm_counters& a) { return word_wise(a, a, [](uint64_t x, uint64_t) { return ~x; }); }

    friend apm_counters operator<<(const apm_counters& a, uint64_t shift)
    { return word_wise(a, a, [shift](uint64_t x, uint64_t) { return x << shift; }); }

    friend apm_counters operator>>(const apm_counters& a, uint64_t shift)
    { return word_wise(a, a, [shift](uint64_t x, uint64_t) { return x >> shift; }); }

    apm_counters& operator+=(const apm_counters& b) { return *this = *this + b; }
};

// the counters of a query without counters
using apm_no_counters = apm_counters<0>;

// the counters of a query whose counters fit into one word
using apm_narrow_counters = apm_counters<1>;

// the counters of a query whose counters do not fit into one word
using apm_wide_counters = apm_counters<apm_wide_counter_words>;

/**
 * @brief returns a + b, or apm_forbidden if a + b exceeds bound (bound < apm_forbidden, so the sum also exceeds it if
 *        a summand is apm_forbidden)
 */
inline uint16_t apm_bounded_sum(uint32_t a, uint32_t b, uint64_t bound)
{ return a + b > bound ? apm_forbidden : uint16_t(a + b); }

// the largest numbers of errors in the search by their cost in a range of P (see apm_costs_t::max_errors_by_cost)
struct apm_errors_by_cost_t {
    std::vector<uint16_t> with_opening;    // [0..bound] if the opening of every gap with an error in the range has its cost
    std::vector<uint16_t> without_opening; // [0..bound] if the opening of a gap has no cost
};

// the part of a text window M that P is aligned against (see apm_costs_t::align_reusing)
enum apm_window_part_t : uint8_t {
    APM_WINDOW_PREFIX = 0, // the prefix M[0, len) (len >= 1) with the cheapest alignment, the shortest among them
    APM_WHOLE_WINDOW = 1   // all of M
};

/**
 * @brief the statistics of a text from which apm_search_estimate computes the expected number of strings of a search
 */
struct apm_text_statistics_t {
    double length = 0; // the length of the text
    double num_strings = 0; // the number of runs of its BWT, an estimate of the number of its distinct long strings of one length
    double num_symbols = 1; // 1 / the probability that two random symbols of the text are equal
    std::vector<double> weight; // [0..num_ranks-1] weight[r] = num_symbols * the relative frequency of rank r
};

/**
 * @brief an error model compiled for one pattern P and the alphabet of an index: the cost of every operation at every
 *        position of P, the counters incremented by each operation, and the bounds on the numbers of errors in the
 *        search derived from them
 *
 * Text symbols are addressed by their rank in the effective alphabet of the index (alph_map[c] - 1). A deletion lies
 * at a boundary b in [1, m - 1], between P[b - 1] and P[b]. The search counts every insertion and deletion and every
 * substitution with a cost of at least tau (see tau()) as an error; the other substitutions and the matches by a class
 * are free. The counters of an alignment are packed into one lane per counter (see apm_counter_lane_bits), in one word
 * or, if they do not fit into one word, in apm_wide_counter_words words (see counter_words).
 *
 * The cost and the counters of opening a gap of insertions belong to its first insertion in the read. On the reverse
 * strand, P is the reverse complement of the read, so they belong to the last insertion of the gap in P and are added
 * when the gap is left or the alignment ends in it (see opens_at_gap_end). A gap of deletions lies at one boundary, so
 * its opening is added when it is entered on both strands.
 */
class apm_costs_t {
protected:
    // ############################# TYPES AND CONSTANTS #############################

    static constexpr uint64_t num_byte_values = uint64_t(std::numeric_limits<uint8_t>::max()) + 1; // the number of byte values

    // a label of the alignment DP with counters: the cost and the counters of an alignment of P[0, i) against M[0, j)
    struct score_label_t {
        double product = 1;
        uint64_t first = std::numeric_limits<uint64_t>::max(), last = 0, count = 0;
    };

    struct no_score_t {};

    template <typename counters_t, bool scored>
    struct label_t {
        uint16_t cost;
        uint8_t step;     // the operation into this label (see align_reusing)
        uint8_t state;    // the last operation: 0 (match or substitution), 1 (insertion) or 2 (deletion)
        uint64_t prev;    // index of the preceding label, or no_label
        counters_t counters; // packed counters
        [[no_unique_address]] std::conditional_t<scored, score_label_t, no_score_t> score {};
    };

    static constexpr uint64_t no_label = std::numeric_limits<uint64_t>::max(); // the index of a missing label

    // ############################# DATA MEMBERS #############################

    uint64_t _m = 0; // m = |P|
    uint16_t _bound = 0; // the cost bound: the largest cost of a valid alignment
    uint16_t _tau = 1; // see tau()
    bool _tau_given = false; // whether the model gives tau
    distance_metric_t _metric = EDIT_DISTANCE;
    uint64_t _num_ranks = 0; // the size of the effective alphabet of the index
    std::vector<uint8_t> _pattern; // [0..m-1] P
    std::vector<uint8_t> _alph_map; // the alphabet map of the last call of compile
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
       P[i] (the opening of a gap of insertions whose first insertion, or last one with opens_at_gap_end(), is P[i]);
       [0..m] _del[b] and _del_open[b] of boundary b (_del[0] = _del[m] = apm_forbidden) */
    std::vector<uint16_t> _ins;
    std::vector<uint16_t> _del;
    std::vector<uint16_t> _ins_open;
    std::vector<uint16_t> _del_open;
    // the smallest cost of opening a gap of insertions at a position whose insertion is within the cost bound
    uint16_t _min_ins_open = apm_forbidden;
    /* the packed counter increments of the operations, indexed as their costs: [0..m-1] those of a substitution of
       P[i], of an insertion of P[i] and of opening a gap of insertions at P[i]; [0..m] those of a deletion and of
       opening a gap of deletions at boundary b; a query with counter_words() = 1 uses the first word */
    std::vector<apm_wide_counters> _sub_counts;
    std::vector<apm_wide_counters> _ins_counts;
    std::vector<apm_wide_counters> _del_counts;
    std::vector<apm_wide_counters> _ins_open_counts;
    std::vector<apm_wide_counters> _del_open_counts;
    /* with a counter with symbols: the counter increments of a substitution by rank r ([0..m * _num_ranks - 1]), of a
       deletion of rank r and of opening a gap of deletions with rank r ([0..(m + 1) * _num_ranks - 1]); then the
       increments above hold only the counters that count the operation for every text symbol */
    std::vector<apm_wide_counters> _sub_counts_of_rank;
    std::vector<apm_wide_counters> _del_counts_of_rank;
    std::vector<apm_wide_counters> _del_open_counts_of_rank;
    /* the free bytes of all positions: [0.._free_beg[m]-1]; those of P[i] are _free_syms[_free_beg[i], _free_beg[i + 1]), P[i] first */
    std::vector<uint8_t> _free_syms;
    std::vector<uint64_t> _free_beg; // [0..m] see _free_syms
    /* [0..m-1] the cost of the cheapest error at P[i] (a counted substitution or an insertion) within the cost bound, or apm_forbidden */
    std::vector<uint16_t> _min_error_cost;
    // [0..m-1] the cost of the cheapest counted substitution of P[i] within the cost bound, or apm_forbidden
    std::vector<uint16_t> _min_sub_cost;
    // [0..m-1] the cost of the most expensive error at P[i] (a counted substitution or an insertion) within the cost bound, or 0
    std::vector<uint16_t> _max_error_cost;
    // [0..m-1] 1 <=> each error at P[i] within the cost bound is counted by a counter
    std::vector<uint8_t> _all_errors_counted;
    uint64_t _num_counters = 0;
    uint64_t _counter_words = 1; // see counter_words
    uint64_t _lane_bits = apm_min_counter_lane_bits; // the width of a counter lane in bits (see apm_counter_lane_bits)
    apm_wide_counters _lane_high_bits; // the highest bit of each lane
    /* the counters: [0.._num_counters-1] counter j counts the operations _counter_ops[j] (a mask of apm_op_t) in the
       range [_counter_beg[j], _counter_end[j]) of P, at most _counter_max[j] times */
    uint8_t _counter_ops[apm_max_counters] = {};
    uint64_t _counter_beg[apm_max_counters] = {};
    uint64_t _counter_end[apm_max_counters] = {};
    uint64_t _counter_max[apm_max_counters] = {};
    bool _counter_any_symbol[apm_max_counters] = {}; // whether counter j counts its operations for every symbol of P and of the text
    /* lane j: 2^(_lane_bits - 1) - 1 - _counter_max[j]; after adding it, the highest bit of lane j is set iff counter j
       exceeds its bound */
    apm_wide_counters _counter_bias;
    apm_wide_counters _counter_cap; // lane j: _counter_max[j] + 1, the value of counter j once it exceeds its bound
    apm_score_kind_t _score_kind = APM_SCORE_NONE; // see apm_score_t
    double _min_score = 0; // the smallest score of a valid alignment
    // the factors of the score: [0..m * _num_ranks - 1] _score[i * _num_ranks + r] of substituting P[i] by rank r
    std::vector<double> _score;
    std::vector<double> _ins_score; // [0..m-1] _ins_score[i] is the factor of inserting P[i]
    // [0..(m + 1) * _num_ranks - 1] _del_score[b * _num_ranks + r] is the factor of deleting rank r at boundary b
    std::vector<double> _del_score;
    /* with a score without a guide or a deletion rule with text symbols: [0..(m + 1) * _num_ranks - 1]
       _del_of_rank[b * _num_ranks + r] is the cost of deleting rank r at boundary b, and _del[b] the smallest of these
       costs */
    std::vector<uint16_t> _del_of_rank;
    /* with a rule for openings of gaps of deletions with text symbols: [0..(m + 1) * _num_ranks - 1]
       _del_open_of_rank[b * _num_ranks + r] is the cost of opening a gap of deletions at boundary b whose first deleted
       symbol (see opens_at_gap_end) has rank r, and _del_open[b] the smallest of these costs */
    std::vector<uint16_t> _del_open_of_rank;
    bool _score_bulges = false; // the score has factors of the insertions and the deletions (with the edit distance)
    // the distance between the first and the last position of P a factor of the score applies to
    uint64_t _score_span = 0;
    bool _affine = false; // see is_affine
    // whether P is the reverse complement of the read (see compile): a gap opens at its end (see opens_at_gap_end), and the factor of
    // a scored deletion is the one of the position before its boundary
    bool _reverse_strand = false;
    uint16_t _uniform_cost = 0; // see uniform_cost
    bool _exact_first = false; // see exact_first
    bool _exact_last = false; // see exact_last
    uint64_t _max_errors = 0; // max_num_errors(0, m, false)
    uint64_t _max_indels = 0; // max_num_errors(0, m, true)
    uint16_t _error_unit = 0; // see error_weight
    apm_text_statistics_t _text; // the statistics of the text of the index of the last call of set_text (without weights: none)

    // ############################# INTERNAL METHODS #############################

    /**
     * @brief returns the score of an alignment (see apm_score_t)
     * @param product the product of the factors of its operations
     * @param first the position in P of its first operation with a factor
     * @param last the position in P of its last operation with a factor
     * @param count the number of these operations
     */
    double score_of(double product, uint64_t first, uint64_t last, uint64_t count) const;

    /**
     * @brief sets the factors of a score and the costs of the operations that follow from them: an operation has the cost of
     *        its factor, and one that no factor applies to is not allowed (see apm_score_t)
     * @param score the score
     * @param reverse_strand see compile
     */
    void compile_score(const apm_score_t& score, bool reverse_strand);

    // forbids the operations whose factor is below the threshold of the score
    void forbid_low_factors();

    /**
     * @brief returns an upper bound on the number of errors (or, if indels_only, of insertions and deletions) of a
     *        valid alignment in the range [beg, end) of P, counting the deletions at the boundaries strictly inside it;
     *        the bound is the smallest of three numbers of
     *        errors, each taking the cheapest errors first up to the cost bound: with one error per position and
     *        without the counters; the positions with an error that no counter counts plus the bounds of the counters
     *        that overlap the range; and with every error of every position, where each counter that counts all
     *        substitutions, all insertions, all deletions, all insertions and deletions or all errors of the range
     *        restricts their number.
     */
    uint64_t max_num_errors(uint64_t beg, uint64_t end, bool indels_only) const;

    // returns the cost of the most expensive deletion at boundary x within the cost bound, or 0
    uint16_t max_del_cost(uint64_t x) const;

    // sets tau and computes the free symbols, the cheapest errors and the bounds of the search that depend on it
    void set_tau(uint16_t tau);

    /* returns the cost of each error if all substitutions, insertions and deletions have the same cost, which does not
       depend on the deleted symbol, there are no counters and opening a gap has cost 0 and is not counted, else 0 */
    uint16_t compute_uniform_cost() const;

    /**
     * @brief computes align_reusing without the bounds of the counters: one cost per cell and state of the dynamic
     *        program
     * @tparam counters_t the type of the packed counters (see counter_words)
     * @tparam str_t contiguous range type of M (one byte per symbol)
     * @param M the text window
     * @param cigar if not nullptr, the CIGAR of the alignment is written to it
     * @param counters if not nullptr, the packed counters of the alignment are written to it
     * @param reuse see align_reusing
     * @param part see align_reusing
     */
    template <typename counters_t, std::ranges::contiguous_range str_t>
    std::pair<uint64_t, uint64_t> align_without_counters(const str_t& M, cigar_t<uint8_t>* cigar, counters_t* counters,
        uint64_t reuse, apm_window_part_t part) const;

    /**
     * @brief computes align_reusing for a model with counters
     * @tparam counters_t the type of the packed counters (see counter_words)
     * @tparam str_t contiguous range type of M (one byte per symbol)
     */
    template <typename counters_t, bool scored, std::ranges::contiguous_range str_t>
    std::pair<uint64_t, uint64_t> align_with_counters(const str_t& M, cigar_t<uint8_t>* cigar, uint64_t reuse,
        apm_window_part_t part) const;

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
     * @brief computes the statistics of the text of an index (see apm_text_statistics), unless those of the last call are of a
     *        text with the same length and the same number of BWT runs; choose_tau and apm_model_plan then use them for
     *        every pattern that is compiled for this index, instead of computing them for each pattern
     * @tparam idx_t the bidirectional index type
     * @param index the index (the model is compiled for its alphabet)
     */
    template <typename idx_t>
    void set_text(const idx_t& index);

    // returns the statistics of the text of an index if set_text has computed them, else nullptr
    template <typename idx_t>
    const apm_text_statistics_t* text_of(const idx_t& index) const;

    /**
     * @brief sets tau to the threshold with which the searches of the scheme are expected to extend the fewest strings (see
     *        apm_search_estimate), unless the model gives tau; tau is not changed if the search that starts with the anchor (see
     *        apm_model_plan) is expected to extend fewer strings than the searches of the scheme with each threshold
     * @tparam idx_t the bidirectional index type
     * @tparam scheme_fnc_t type of the function scheme_of
     * @param index the index to search in
     * @param scheme_of scheme_of(k) returns the search scheme for k errors
     */
    template <typename idx_t, typename scheme_fnc_t>
    void choose_tau(const idx_t& index, scheme_fnc_t scheme_of);

    /**
     * @brief compiles a model for a pattern, reusing the memory of this object (see the constructor); the ranks are
     *        recomputed only if alph_map is another vector than in the previous call. If model.tau is 0, tau is 1 until
     *        choose_tau is called.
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

    // returns tau, the smallest cost of a substitution that the search counts as an error: the one of the model, or the one of
    // choose_tau (1 before it is called; 0: every substitution is an error)
    uint16_t tau() const { return _tau; }

    // returns the zero-based rank of a byte in the effective alphabet of the index (or num_ranks() if it is absent)
    uint64_t rank(uint8_t c) const { return _rank[c]; }

    // returns the byte of rank r
    uint8_t unrank(uint64_t r) const { return _unrank[r]; }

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

    // returns whether a position of P has a free symbol other than its own symbol
    bool has_free() const { return _free_syms.size() > _m; }

    // returns the cost of inserting P[i]
    uint16_t ins(uint64_t i) const { return _ins[i]; }

    // returns whether a valid alignment can contain an insertion or a deletion (else the Hamming distance applies)
    bool allows_insertions_or_deletions() const;

    // returns the cost of a deletion at boundary b
    uint16_t del(uint64_t b) const { return _del[b]; }

    // returns whether the cost and the counters of a deletion do not depend on the deleted text symbol
    bool has_same_deletions() const { return !has_tables_per_symbol() && !_score_bulges; }

    // returns the cost of deleting a text symbol of rank r at boundary b
    uint16_t del(uint64_t b, uint64_t r) const
    {
        if (!_score_bulges) {
            return _del_of_rank.empty() || r >= _num_ranks || del(b) == apm_forbidden ? del(b) : _del_of_rank[b * _num_ranks + r];
        }

        if (r >= _num_ranks || _del_score[b * _num_ranks + r] < _min_score || del(b) == apm_forbidden) return apm_forbidden;
        return _del_of_rank.empty() ? del(b) : _del_of_rank[b * _num_ranks + r];
    }

    // returns the cost of opening a gap of insertions at P[i], its first insertion (its last one if opens_at_gap_end())
    uint16_t ins_open(uint64_t i) const { return _ins_open[i]; }

    // returns the cost added when a gap of insertions is entered at P[i]: ins_open(i), or 0 if opens_at_gap_end()
    uint16_t ins_open_at_entry(uint64_t i) const { return _reverse_strand ? 0 : _ins_open[i]; }

    /* returns the cost added when a gap of insertions is left after P[i] or the alignment ends with it: ins_open(i) if
       opens_at_gap_end(), else 0 */
    uint16_t ins_open_at_exit(uint64_t i) const { return _reverse_strand ? _ins_open[i] : 0; }

    // returns the smallest cost of opening a gap of deletions at boundary b
    uint16_t del_open(uint64_t b) const { return _del_open[b]; }

    // returns the cost of opening a gap of deletions at boundary b whose first deleted symbol has rank r
    uint16_t del_open(uint64_t b, uint64_t r) const
    {
        return _del_open_of_rank.empty() || r >= _num_ranks || del_open(b) == apm_forbidden ? del_open(b)
            : _del_open_of_rank[b * _num_ranks + r];
    }

    /* returns the cost added when a gap of deletions at boundary b is entered with a deletion of rank r: del_open(b, r),
       or 0 if opens_at_gap_end() */
    uint16_t del_open_at_entry(uint64_t b, uint64_t r) const { return _reverse_strand ? 0 : del_open(b, r); }

    /* returns the cost added when a gap of deletions at boundary b is left after a deletion of rank r: del_open(b, r)
       if opens_at_gap_end(), else 0 */
    uint16_t del_open_at_exit(uint64_t b, uint64_t r) const { return _reverse_strand ? del_open(b, r) : 0; }

    /* returns whether the model has costs of deletions, costs of openings of gaps of deletions or counter increments
       per text symbol; then only align_with_counters computes exact costs and counters */
    bool has_tables_per_symbol() const
    {
        return !_del_of_rank.empty() || !_del_open_of_rank.empty() || !_sub_counts_of_rank.empty();
    }

    /* returns the number of words of the packed counters: 1 if the counters fit into one word, else
       apm_wide_counter_words; a search uses the type apm_counters<counter_words()> (see with_counters) */
    uint64_t counter_words() const { return _counter_words; }

    /**
     * @brief calls fnc.template operator()<counters_t>() with the type of the packed counters of the model
     *        (apm_counters<counter_words()>) and returns its result
     */
    template <typename fnc_t>
    decltype(auto) with_counters(fnc_t&& fnc) const
    {
        if (_counter_words == 1) return fnc.template operator()<apm_narrow_counters>();
        return fnc.template operator()<apm_wide_counters>();
    }

    // returns the packed increments of the counters that count every substitution of P[i]
    template <typename counters_t = apm_narrow_counters>
    counters_t sub_count(uint64_t i) const { return counters_t::first_words_of(_sub_counts[i]); }

    // returns the packed counter increments of a substitution of P[i] by a text symbol of rank r
    template <typename counters_t = apm_narrow_counters>
    counters_t sub_count(uint64_t i, uint64_t r) const
    {
        if (_sub_counts_of_rank.empty() || r >= _num_ranks) return sub_count<counters_t>(i);
        return counters_t::first_words_of(_sub_counts_of_rank[i * _num_ranks + r]);
    }

    // returns the packed counter increments of an insertion of P[i]
    template <typename counters_t = apm_narrow_counters>
    counters_t ins_count(uint64_t i) const { return counters_t::first_words_of(_ins_counts[i]); }

    // returns the packed increments of the counters that count every deletion at boundary b
    template <typename counters_t = apm_narrow_counters>
    counters_t del_count(uint64_t b) const { return counters_t::first_words_of(_del_counts[b]); }

    // returns the packed counter increments of a deletion of a text symbol of rank r at boundary b
    template <typename counters_t = apm_narrow_counters>
    counters_t del_count(uint64_t b, uint64_t r) const
    {
        if (_del_counts_of_rank.empty() || r >= _num_ranks) return del_count<counters_t>(b);
        return counters_t::first_words_of(_del_counts_of_rank[b * _num_ranks + r]);
    }

    // returns the packed counter increments of opening a gap of insertions at P[i] (see ins_open)
    template <typename counters_t = apm_narrow_counters>
    counters_t ins_open_count(uint64_t i) const { return counters_t::first_words_of(_ins_open_counts[i]); }

    // returns the packed counter increments added when a gap of insertions is entered at P[i] (see ins_open_at_entry)
    template <typename counters_t = apm_narrow_counters>
    counters_t ins_open_count_at_entry(uint64_t i) const
    { return _reverse_strand ? counters_t {} : ins_open_count<counters_t>(i); }

    // returns the packed counter increments added when a gap of insertions is left after P[i] (see ins_open_at_exit)
    template <typename counters_t = apm_narrow_counters>
    counters_t ins_open_count_at_exit(uint64_t i) const
    { return _reverse_strand ? ins_open_count<counters_t>(i) : counters_t {}; }

    // returns the packed increments of the counters that count every opening of a gap of deletions at boundary b
    template <typename counters_t = apm_narrow_counters>
    counters_t del_open_count(uint64_t b) const { return counters_t::first_words_of(_del_open_counts[b]); }

    // returns the packed counter increments of opening a gap of deletions at boundary b with a deletion of rank r
    template <typename counters_t = apm_narrow_counters>
    counters_t del_open_count(uint64_t b, uint64_t r) const
    {
        if (_del_open_counts_of_rank.empty() || r >= _num_ranks) return del_open_count<counters_t>(b);
        return counters_t::first_words_of(_del_open_counts_of_rank[b * _num_ranks + r]);
    }

    // returns the packed counter increments added when a gap of deletions is entered (see del_open_at_entry)
    template <typename counters_t = apm_narrow_counters>
    counters_t del_open_count_at_entry(uint64_t b, uint64_t r) const
    { return _reverse_strand ? counters_t {} : del_open_count<counters_t>(b, r); }

    // returns the packed counter increments added when a gap of deletions is left (see del_open_at_exit)
    template <typename counters_t = apm_narrow_counters>
    counters_t del_open_count_at_exit(uint64_t b, uint64_t r) const
    { return _reverse_strand ? del_open_count<counters_t>(b, r) : counters_t {}; }

    // returns the number of counters
    uint64_t num_counters() const { return _num_counters; }

    // returns the bound of counter j
    uint64_t counter_bound(uint64_t j) const { return _counter_max[j]; }

    // returns the range [beg, end) of P in which counter j counts
    std::pair<uint64_t, uint64_t> counter_range(uint64_t j) const { return {_counter_beg[j], _counter_end[j]}; }

    // returns whether packed counters exceed the bound of a counter
    template <typename counters_t>
    bool exceeds(const counters_t& counters) const
    {
        return ((counters + counters_t::first_words_of(_counter_bias)) & counters_t::first_words_of(_lane_high_bits)).any();
    }

    // returns whether the packed counters a are at most the packed counters b in every lane (neither exceeds a bound)
    template <typename counters_t>
    bool counters_at_most(const counters_t& a, const counters_t& b) const
    {
        const counters_t high = counters_t::first_words_of(_lane_high_bits);
        return (((b | high) - a) & high) == high;
    }

    /**
     * @brief returns the packed counters a + b, where a counter that exceeds its bound becomes its bound plus one; a
     *        lane of a holds at most the bound plus one, and b adds at most 3 to it (an operation and the openings of
     *        two gaps), which fits into a lane of at least apm_min_counter_lane_bits bits together with the bias
     */
    template <typename counters_t>
    counters_t add_counters(const counters_t& a, const counters_t& b) const
    {
        const counters_t sum = a + b;
        // 1 in the lowest bit of each lane that exceeds its bound, and the lanes of these bits
        const counters_t exceeded = ((sum + counters_t::first_words_of(_counter_bias))
            & counters_t::first_words_of(_lane_high_bits)) >> (_lane_bits - 1);
        const counters_t mask = (exceeded << _lane_bits) - exceeded;
        return (sum & ~mask) | (counters_t::first_words_of(_counter_cap) & mask);
    }

    // returns whether the model has a score, which is checked for every alignment the search finds
    bool scores() const { return _score_kind != APM_SCORE_NONE; }

    /**
     * @brief returns whether the score of an alignment is at least the threshold (see apm_score_t)
     * @param subs the substitutions of the alignment, as pairs (position in P, text symbol), in any order
     */
    bool fits_min_score(std::span<const std::pair<uint64_t, uint8_t>> subs) const;

    // returns the score of an alignment of P that the search has found (see apm_score_t)
    double score_of(const cigar_t<uint8_t>& cigar) const;

    /* returns whether opening a gap has a cost or is counted (then the cost and the counters of an insertion or a
       deletion depend on the preceding operation) */
    bool is_affine() const { return _affine; }

    /* returns whether the cost and the counters of opening a gap of insertions are added at its last insertion in P,
       when the gap is left or the alignment ends in it, instead of at its first insertion: on the reverse strand (see
       the class description) */
    bool opens_at_gap_end() const { return _reverse_strand; }

    /**
     * @brief returns the cost of each error if all substitutions, insertions and deletions have the same cost (at least
     *        tau), there are no counters and opening a gap has cost 0, else 0; if it is not 0, the cost of an alignment
     *        is this cost times its number of errors (a match by a class is not an error)
     */
    uint16_t uniform_cost() const { return _uniform_cost; }

    /**
     * @brief returns whether the edit-distance search needs only the numbers of errors: all errors have the same cost (see
     *        uniform_cost), and the search scheme is for max_errors() errors
     * @param k the largest number of errors of the search scheme
     */
    bool is_uniform(uint64_t k) const { return _uniform_cost != 0 && _max_errors > 0 && k == _max_errors; }

    /* returns whether the labels of apm_label_band are the costs and the counters of the alignments; with a score, they do not
       decide whether an alignment is valid, and with values per text symbol, they can be smaller */
    bool has_exact_labels() const { return !scores() && !has_tables_per_symbol(); }

    /* returns whether no error is possible at P[0]: substituting P[0] by a symbol it does not match and inserting it
       cost more than the cost bound, so every valid alignment starts with a match of P[0] */
    bool exact_first() const { return _exact_first; }

    // returns whether no error is possible at P[m - 1] (see exact_first), so every valid alignment ends with a match of it
    bool exact_last() const { return _exact_last; }

    /**
     * @brief returns an upper bound on the number of errors that the search counts (see error_weight) for a valid
     *        alignment in the range [beg, end) of P, with the deletions at the boundaries strictly inside it
     * @param beg first position of the range
     * @param end end of the range (exclusive)
     */
    uint64_t max_errors(uint64_t beg, uint64_t end) const;

    // returns an upper bound on the number of errors in the search of a valid alignment of P, and on the number of its substitutions
    // of cost at least tau, insertions and deletions
    uint64_t max_errors() const { return _max_errors; }

    /* returns the number of errors that the search counts for a substitution of cost at least tau, an insertion or a deletion with
       a cost within the bound: cost / u, where u is the smallest cost of such an operation, if every valid alignment then has at most
       max_errors() errors (the bound divided by u is at most max_errors()), else 1 */
    uint16_t error_weight(uint16_t cost) const { return _error_unit == 0 || cost > _bound ? 1 : std::max<uint16_t>(1, cost / _error_unit); }

    // returns the largest number of errors that the search counts for one operation (see error_weight)
    uint16_t max_error_weight() const { return _error_unit == 0 ? 1 : _bound / _error_unit; }

    /**
     * @brief computes, for every cost b of at most the cost bound, an upper bound on the number of errors in the search in the
     *        range [beg, end) of P and at its boundaries beg and end that have a total cost of at most b, with and without the
     *        cost of opening a gap (the counters are not taken into account)
     * @param beg first position of the range
     * @param end end of the range (exclusive)
     */
    apm_errors_by_cost_t max_errors_by_cost(uint64_t beg, uint64_t end) const;

    // returns an upper bound on the number of insertions and deletions of a valid alignment of P
    uint64_t max_indels() const { return _max_indels; }

    // returns whether an error is possible at P[i]
    bool can_err(uint64_t i) const { return _min_error_cost[i] != apm_forbidden; }

    // returns the cost of the cheapest substitution of P[i] that counts as an error (see tau), or apm_forbidden if none is
    // within the cost bound
    uint16_t min_sub_cost(uint64_t i) const { return _min_sub_cost[i]; }

    // returns whether no error is possible at P[i] and P[i] only matches itself
    bool is_literal(uint64_t i) const { return !can_err(i) && !has_free(i); }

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
     * @brief computes align_prefix (with APM_WINDOW_PREFIX) or the cheapest valid alignment of P against all of M (with
     *        APM_WHOLE_WINDOW, the result is (cost, |M|) or (bound() + 1, 0)), reusing the cells of the dynamic program
     *        in the columns [0..reuse] of the previous string
     *
     * The cells are kept in thread_local storage: with reuse > 0, the previous call of align_reusing on this thread
     * must have been for this object and a string whose first reuse symbols are those of M (see apm_edit::add_aligned_strings, which
     * aligns the strings of the contexts in lexicographic order).
     * @tparam str_t contiguous range type of M (one byte per symbol)
     * @param M the text window
     * @param cigar if not nullptr, the CIGAR of the alignment is written to it
     * @param reuse the number of first symbols that M shares with the previous string (0: nothing is reused)
     * @param part the part of M that P is aligned against
     */
    template <std::ranges::contiguous_range str_t>
    std::pair<uint64_t, uint64_t> align_reusing(const str_t& M, cigar_t<uint8_t>* cigar, uint64_t reuse,
        apm_window_part_t part = APM_WINDOW_PREFIX) const;
};

#include "costs.tpp"
#include "alignment.tpp"
#include "score.tpp"

#endif // MOVE_R_MOVE_RB_APM_MODEL_COSTS_HPP
