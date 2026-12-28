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
#include <cmath>
#include <fstream>
#include <functional>
#include <iterator>
#include <sstream>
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
#include <move_rb/apm/cigar.hpp>
#include <move_rb/apm/edit_distance_matrix.hpp>
#include <move_rb/apm/model/score_tables.hpp>
#include <misc/fasta.hpp>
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

// the cost of an operation that is not allowed
static constexpr uint16_t apm_forbidden = std::numeric_limits<uint16_t>::max();

/* the counters of an alignment are packed into words of apm_counter_word_bits bits, in lanes of the same width (see
   apm_counter_lane_bits); a lane does not cross the boundary of a word */
static constexpr uint64_t apm_counter_word_bits = std::numeric_limits<uint64_t>::digits;

/* the number of words of the wide counters (512 bits, the width of an AVX-512 register); the counters of a query that
   fit into one word take one word (see apm_costs_t::counter_words) */
static constexpr uint64_t apm_wide_counter_words = 8;

// the smallest width of a counter lane in bits (see apm_costs_t::add_counters)
static constexpr uint64_t apm_min_counter_lane_bits = 3;

// the largest number of counters of a query (with bounds of at most 3)
static constexpr uint64_t apm_max_counters = apm_wide_counter_words * (apm_counter_word_bits / apm_min_counter_lane_bits);

// the largest upper bound of a counter
static constexpr uint64_t apm_max_counter_bound = std::numeric_limits<uint16_t>::max();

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

/** @brief how the factors of a score are combined into the score of an alignment (see apm_score_t) */
enum apm_score_kind_t : uint8_t {
    APM_SCORE_NONE = 0,    // the query has no score
    APM_SCORE_PRODUCT = 1, // the product of the factors of the substitutions, as in the CFD score
    /* the product of the factors, divided by the square of the number of substitutions and by (s - d) / s * 4 + 1,
       where d is the mean distance between two substitutions that follow each other and s is the distance between the
       first and the last scored position (19 for the 20 positions of a protospacer); the two divisors are 1 for fewer
       than two substitutions, as in the MIT score */
    APM_SCORE_MIT = 2,
    APM_SCORE_CFD = 3
};

/**
 * @brief a factor of a score: substituting the symbol from at position pos of P by the text symbol to multiplies the
 *        score of the alignment by factor (at most 1; 0: the substitution is not allowed); a dash in to denotes the
 *        insertion of from at position pos, and a dash in from the deletion of the text symbol to at the boundary
 *        before position pos (see apm_score_t::bulge_factors)
 */
struct apm_score_factor_t {
    uint64_t pos = 0;
    char from = 0;
    char to = 0;
    double factor = 1;
};

/**
 * @brief a score of an alignment in [0, 1]: one factor per substitution, by its position in P and its symbols, and with
 *        the edit distance one per insertion and per deletion (see bulge_factors); the alignment is valid if its score
 *        is at least min_score
 *
 * An operation that no factor applies to is not allowed, so the factors state which operations the score covers.
 * The search restricts the product of the factors, whose logarithm is a sum: a factor f has the cost
 * floor(-log10(f) * scale), and the cost bound is ceil(-log10(min_score) * scale), where scale is the largest number
 * with a cost bound of at most aprx_occ_max_err or, with the edit distance, edit_distance_max_errors (see
 * set_apm_min_score). The rounded costs also admit alignments whose score is slightly below min_score, which the exact
 * score discards (see apm_costs_t::fits_min_score); with insertions and deletions, the score of an occurrence is the
 * largest score of its alignments. With APM_SCORE_MIT, the two further divisors are at least 1, so the product of the
 * factors is an upper bound on the score, and they restrict the number of substitutions (see max_substitutions).
 */
struct apm_score_t {
    apm_score_kind_t kind = APM_SCORE_NONE;
    double min_score = 0;
    double scale = 1; // a cost is the logarithm of a factor times this
    std::vector<apm_score_factor_t> factors;
    std::optional<uint64_t> guide_offset; // with -crispr, factors are relative to the guide and do not set costs
    /* the factors of the insertions (to is a dash) and of the deletions (from is a dash); a deletion before position
       pos lies at the boundary between P[pos - 1] and P[pos] */
    std::vector<apm_score_factor_t> bulge_factors;
    uint64_t cfd_pam_length = 0; // the PAM length with the built-in CFD bulge table of the CLI

    // returns the cost of a factor in the search
    uint16_t cost_of(double factor) const;

    // returns the cost bound of the search, the cost of min_score
    uint16_t bound() const;

    // returns the largest number of substitutions of a valid alignment, or 0 if the score does not restrict it
    uint64_t max_substitutions() const;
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
    std::vector<apm_counter_t> counters; // at most apm_max_counters_with_bound(the largest bound)
    std::vector<apm_class_t> classes;
    apm_score_t score; // applied before the cost rules, so that they override it
    bool iupac = false;   // an IUPAC code in P matches each of its bases and each code that stands only for such bases (see iupac_matches)
    // the cost of substituting P[i] is the Phred quality score of P[i] (before the cost rules are applied)
    bool quality = false;
    /* the smallest cost of a substitution that the search counts as an error (see apm_costs_t::tau); 0: chosen for
       each pattern (see apm_costs_t::compile) */
    uint16_t tau = 0;
    apm_cost_dp_t cost_dp = APM_COST_DP_AUTO; // see apm_cost_dp_t
    bool writes_occurrences = false; // whether every reported occurrence is written to a file (see APM_COST_DP_AUTO)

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
            !quality && tau == 0 && cost_dp == APM_COST_DP_AUTO;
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
 * @brief parses a score "cfd", "mit" or the path of a table with one line "<position> <symbol of P> <text symbol>
 *        <factor>" per substitution, separated by white space, where a dash as the text symbol or as the symbol of P
 *        denotes an insertion or a deletion (see apm_score_t); with "cfd", the factors of the insertions and the
 *        deletions are those of Doench et al. (apm_score_tables::cfd_bulges); min_score is not set
 * @param str the name or the path
 */
apm_score_t parse_apm_score(const std::string& str);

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

// the part of a text window M that P is aligned against (see apm_costs_t::align_reusing)
enum apm_window_part_t : uint8_t {
    APM_WINDOW_PREFIX = 0, // the prefix M[0, len) (len >= 1) with the cheapest alignment, the shortest among them
    APM_WHOLE_WINDOW = 1   // all of M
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
        uint32_t prev;    // index of the preceding label, or no_label
        counters_t counters; // packed counters
        [[no_unique_address]] std::conditional_t<scored, score_label_t, no_score_t> score {};
    };

    static constexpr uint32_t no_label = std::numeric_limits<uint32_t>::max(); // the index of a missing label

    // ############################# DATA MEMBERS #############################

    uint64_t _m = 0; // m = |P|
    uint16_t _bound = 0; // the cost bound: the largest cost of a valid alignment
    uint16_t _tau = 1; // see tau()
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
       P[i] (the opening of a gap of insertions whose first insertion, or last one with _opens_at_gap_end, is P[i]);
       [0..m] _del[b] and _del_open[b] of boundary b (_del[0] = _del[m] = apm_forbidden) */
    std::vector<uint16_t> _ins;
    std::vector<uint16_t> _del;
    std::vector<uint16_t> _ins_open;
    std::vector<uint16_t> _del_open;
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
    std::vector<uint32_t> _free_beg; // [0..m] see _free_syms
    /* [0..m-1] the cost of the cheapest error at P[i] (a counted substitution or an insertion) within the cost bound, or apm_forbidden */
    std::vector<uint16_t> _min_error_cost;
    // [0..m-1] the cost of the cheapest counted substitution of P[i] within the cost bound, or apm_forbidden
    std::vector<uint16_t> _min_sub_cost;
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
    bool _score_reverse = false; // a scored deletion uses the base to the right in guide orientation
    // the distance between the first and the last position of P a factor of the score applies to
    uint64_t _score_span = 0;
    bool _affine = false; // see is_affine
    bool _opens_at_gap_end = false; // see opens_at_gap_end
    bool _bounds_costs = false; // see bounds_costs
    bool _prunes = false; // see prunes
    uint16_t _prune_slack = 0; // see prune_slack
    uint16_t _uniform_cost = 0; // see uniform_cost
    bool _exact_first = false; // see exact_first
    bool _exact_last = false; // see exact_last
    uint64_t _max_errors = 0; // max_errors(0, m)
    uint64_t _max_indels = 0; // max_num_errors(0, m, true)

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

    // returns whether a valid alignment can contain an insertion or a deletion (else the Hamming distance applies)
    bool allows_insertions_or_deletions() const;

    // returns the cost of a deletion at boundary b
    uint16_t del(uint64_t b) const { return _del[b]; }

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
    uint16_t ins_open_at_entry(uint64_t i) const { return _opens_at_gap_end ? 0 : _ins_open[i]; }

    /* returns the cost added when a gap of insertions is left after P[i] or the alignment ends with it: ins_open(i) if
       opens_at_gap_end(), else 0 */
    uint16_t ins_open_at_exit(uint64_t i) const { return _opens_at_gap_end ? _ins_open[i] : 0; }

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
    uint16_t del_open_at_entry(uint64_t b, uint64_t r) const { return _opens_at_gap_end ? 0 : del_open(b, r); }

    /* returns the cost added when a gap of deletions at boundary b is left after a deletion of rank r: del_open(b, r)
       if opens_at_gap_end(), else 0 */
    uint16_t del_open_at_exit(uint64_t b, uint64_t r) const { return _opens_at_gap_end ? del_open(b, r) : 0; }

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
    { return _opens_at_gap_end ? counters_t {} : ins_open_count<counters_t>(i); }

    // returns the packed counter increments added when a gap of insertions is left after P[i] (see ins_open_at_exit)
    template <typename counters_t = apm_narrow_counters>
    counters_t ins_open_count_at_exit(uint64_t i) const
    { return _opens_at_gap_end ? ins_open_count<counters_t>(i) : counters_t {}; }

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
    { return _opens_at_gap_end ? counters_t {} : del_open_count<counters_t>(b, r); }

    // returns the packed counter increments added when a gap of deletions is left (see del_open_at_exit)
    template <typename counters_t = apm_narrow_counters>
    counters_t del_open_count_at_exit(uint64_t b, uint64_t r) const
    { return _opens_at_gap_end ? del_open_count<counters_t>(b, r) : counters_t {}; }

    // returns the number of counters
    uint64_t num_counters() const { return _num_counters; }

    // returns the bound of counter j
    uint64_t counter_bound(uint64_t j) const { return _counter_max[j]; }

    // returns whether packed counters exceed the bound of a counter
    template <typename counters_t>
    bool exceeds(const counters_t& counters) const
    {
        return ((counters + counters_t::first_words_of(_counter_bias)) & counters_t::first_words_of(_lane_high_bits)).any();
    }

    /* returns the lane-wise minimum of packed counters a and b that do not exceed their bounds (then the highest bit of
       each lane is 0, see exceeds) */
    template <typename counters_t>
    counters_t min_counters(const counters_t& a, const counters_t& b) const
    {
        const counters_t high = counters_t::first_words_of(_lane_high_bits);
        // 1 in the lowest bit of each lane in which a is at least b, and the lanes of these bits
        const counters_t a_not_less = (((a | high) - b) & high) >> (_lane_bits - 1);
        const counters_t mask = (a_not_less << _lane_bits) - a_not_less;
        return (b & mask) | (a & ~mask);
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
    bool opens_at_gap_end() const { return _opens_at_gap_end; }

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
     *        (2 * the largest cost of opening a gap of insertions + the largest cost of opening a gap of deletions), or
     *        apm_forbidden if the cost of opening a gap of deletions depends on the deleted symbol
     */
    uint16_t prune_slack() const { return _prune_slack; }

    /* returns whether the edit-distance search discards contexts by their costs (see apm_cost_dp_t and prune_slack); it
       does not with exact_first() or exact_last() */
    bool prunes() const { return _prunes; }

    /* returns whether no error is possible at P[0]: substituting P[0] by a symbol it does not match and inserting it
       cost more than the cost bound, so every valid alignment starts with a match of P[0] */
    bool exact_first() const { return _exact_first; }

    // returns whether no error is possible at P[m - 1] (see exact_first), so every valid alignment ends with a match of it
    bool exact_last() const { return _exact_last; }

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
     * @brief computes align_prefix (with APM_WINDOW_PREFIX) or the cheapest valid alignment of P against all of M (with
     *        APM_WHOLE_WINDOW, the result is (cost, |M|) or (bound() + 1, 0)), reusing the cells of the dynamic program
     *        in the columns [0..reuse] of the previous string
     *
     * The cells are kept in thread_local storage: with reuse > 0, the previous call of align_reusing on this thread
     * must have been for this object and a string whose first reuse symbols are those of M (see locate_model, which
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

/**
 * @brief a banded dynamic program over the costs of the alignments of a part P[beg, end) of a pattern, read in a
 *        direction, against a text that grows by one symbol per row; the costs and the counters of opening the gaps
 *        at the ends of the part are omitted, so each cell is a lower bound on the cost (in the model) of every
 *        alignment that ends in it, and with counters, it also holds a lower bound on each counter; a cell is
 *        discarded if its cost exceeds the bound or a counter exceeds its bound
 *
 * The cost of opening a gap of insertions belongs to its first insertion, or to its last one with
 * apm_costs_t::opens_at_gap_end; it is added when the gap is entered if this insertion is read first, else when the gap
 * is left. The cost of opening a gap of deletions is added at its boundary. Row i corresponds to i
 * text symbols, column c to c symbols of the part (in apm_costs_t, the rows correspond to the positions of P).
 *
 * @tparam counters_t the type of the packed counters (see apm_costs_t::counter_words)
 */
template <typename counters_t>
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
    std::vector<counters_t> _min_counters;
    // the counters of the cells: [0..num_rows * _band - 1] _counters[i * _band + c + _cols_before - i] of cell (i, c)
    std::vector<counters_t> _counters;
    /* the counters of the operations on the part, by the number c of symbols of the part in reading direction:
       [0.._len * _num_ranks - 1] _sub_count_vals[c * _num_ranks + r] of aligning the c-th symbol to rank r;
       [0.._len-1] _ins_count_vals[c] of inserting the c-th symbol; [0.._len] _del_count_vals[c] of a deletion after c
       symbols */
    std::vector<counters_t> _sub_count_vals;
    std::vector<counters_t> _ins_count_vals;
    std::vector<counters_t> _del_count_vals;
    // the costs of the operations on the part, indexed as the counters
    std::vector<uint16_t> _sub_vals;
    std::vector<uint16_t> _ins_vals;
    std::vector<uint16_t> _ins_open_in;  // [0.._len-1] added when a gap of insertions is entered at the c-th symbol
    std::vector<uint16_t> _ins_open_out; // [0.._len] added when a gap of insertions is left after c symbols
    std::vector<uint16_t> _del_open;     // [0.._len] added when a gap of deletions is opened after c symbols
    // the counters of opening the gaps, indexed as _ins_open_in, _ins_open_out and _del_open
    std::vector<counters_t> _ins_open_in_count_vals;
    std::vector<counters_t> _ins_open_out_count_vals;
    std::vector<counters_t> _del_open_count_vals;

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
        const counters_t& counters_in, const counters_t& min_counters_in, uint64_t num_rows, uint64_t restart_rows = 0);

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
    bool restart(uint64_t i, uint16_t cost, const counters_t& counters, const counters_t& min_counters);

    // ############################# QUERY METHODS #############################

    // returns the cost of the cell of row i in which the whole part is aligned, or apm_forbidden
    uint16_t final_cost(uint64_t i) const;

    /**
     * @brief returns the packed counters of an alignment with the cost of final_cost(i), if the model has counters
     *        and no gap opening (else 0): the dynamic program stores, for each cell, the counters of one of the cheapest
     *        alignments that end in it, starting from counters_in and from the counters passed to restart
     */
    counters_t final_counters(uint64_t i) const;

    /* returns the smallest value of each counter over the alignments that end in the cell of row i in which the whole
       part is aligned (0 without counters) */
    counters_t final_min_counters(uint64_t i) const;

    // returns the smallest cost of the cells of row i in which the part is not aligned completely, or apm_forbidden
    uint16_t min_partial_cost(uint64_t i) const;
};

// ############################# PLAN OF A QUERY #############################

// the partition of a pattern into the parts of a search scheme (see move_rb/apm/apm.hpp)
template <typename idx_t, query_support_t query_support>
class apm_partition;

/* the anchored search is run if the anchor occurs at most apm_anchor_factor times as often as the median first part of the
   searches of the scheme if there are fewer than apm_short_part_length positions outside the anchor per part, else if it
   occurs at most 1 / apm_anchor_factor times as often; if a first part has free symbols, it is run if the anchor occurs at
   most apm_free_anchor_share times as often as all first parts together (see apm_runs_anchored_search) */
inline constexpr uint64_t apm_anchor_factor = 2;
inline constexpr uint64_t apm_short_part_length = 3;
using apm_free_anchor_share = std::ratio<3, 4>;

// the symbols that parts of a pattern match: only their own ones, or also free symbols (see apm_costs_t::has_free)
enum apm_part_symbols_t : uint8_t { OWN_SYMBOLS, FREE_SYMBOLS };

/**
 * @brief returns whether the anchored search is run instead of the searches of the scheme (see apm_model_plan), by comparing
 *        the number of occurrences of the anchor with those of the first parts of the searches: with their sum if one of
 *        them has free symbols, else with their median (for an even number of searches, the smaller one of the two middle
 *        values)
 * @param anchor_occ the number of occurrences of the anchor
 * @param first_occ the numbers of occurrences of the first parts of the searches (at least one, see apm_partition::num_occ)
 * @param num_outside the number of positions of the pattern outside the anchor
 * @param num_parts the number of parts of the scheme
 * @param first_symbols FREE_SYMBOLS if one of the first parts has free symbols
 */
inline bool apm_runs_anchored_search(uint64_t anchor_occ, std::vector<uint64_t> first_occ, uint64_t num_outside, uint64_t num_parts,
    apm_part_symbols_t first_symbols)
{
    if (first_symbols == FREE_SYMBOLS) {
        const uint64_t sum = std::accumulate(first_occ.begin(), first_occ.end(), uint64_t{0});
        return apm_free_anchor_share::den * anchor_occ <= apm_free_anchor_share::num * sum;
    }

    const auto median = first_occ.begin() + (first_occ.size() - 1) / 2;
    std::nth_element(first_occ.begin(), median, first_occ.end());
    const bool short_parts = num_outside < apm_short_part_length * num_parts;
    return short_parts ? div_ceil(anchor_occ, apm_anchor_factor) <= *median : apm_anchor_factor * anchor_occ <= *median;
}

/**
 * @brief the partition of a pattern and the search scheme of a query with an error model
 *
 * If the pattern has an anchor, i.e., a range of positions without possible errors and without free symbols (see
 * apm_costs_t::anchor), and the anchor occurs rarely enough (see apm_runs_anchored_search), the anchored search is run: a
 * single search that starts with the anchor and extends it first on the side with more positions up to the end of the
 * pattern, then on the other side, with lower bounds 0 and the upper bounds lowered as below.
 * Otherwise, the searches of the given scheme are run with lowered upper bounds: the upper bound of each step is lowered
 * to the largest number of errors that a valid alignment can have in the parts searched until then (see
 * apm_costs_t::max_errors), and a search with a lower bound above its upper bound is dropped. For the edit distance, all
 * lower bounds are 0 if an upper bound is lowered or if the costs are computed in the search (see
 * apm_costs_t::bounds_costs). With apm_params_t::lower_upper_bounds = false, the upper bounds are not lowered; with
 * apm_params_t::anchored_search = false, the anchored search is not run.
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
            std::vector<uint64_t> first_occ; // the numbers of occurrences of the first parts of the searches
            apm_part_symbols_t first_symbols = OWN_SYMBOLS;

            for (const search_t& S : scheme.S) {
                first_occ.emplace_back(_partition.num_occ(P, S[0].part));
                if (!_partition.has_context(S[0].part)) first_symbols = FREE_SYMBOLS;
            }

            /* the anchored search: the anchor, then the parts on the side of the anchor with more positions, then the parts
               on the other side, with the bounds of the parts of _partition outside the anchor; the steps on a side with few
               positions filter little, since they allow all errors */
            if (apm_runs_anchored_search(_partition.num_occ_of(P, a_beg, a_end), std::move(first_occ), m - (a_end - a_beg), p, first_symbols)) {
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

                auto add_right = [&] { for (uint64_t part = anchor_part + 1; part < parts.size(); part++) add_step(part); };
                auto add_left = [&] { for (uint64_t part = anchor_part; part-- > 0;) add_step(part); };
                add_step(anchor_part);

                if (m - a_end >= a_beg) {
                    add_right();
                    add_left();
                } else {
                    add_left();
                    add_right();
                }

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
