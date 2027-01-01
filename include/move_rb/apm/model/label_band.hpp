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
 * @file label_band.hpp
 * @brief the costs and the counters of the alignments of a part of a pattern against the strings of a search
 *        (apm_label_band)
 */

#ifndef MOVE_R_MOVE_RB_APM_MODEL_LABEL_BAND_HPP
#define MOVE_R_MOVE_RB_APM_MODEL_LABEL_BAND_HPP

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
#include <misc/memory.hpp>
#include <misc/portable_layout.hpp>
#include <misc/utils.hpp>

// whether a part is the first one of a search (see apm_label_band::set_part)
enum apm_part_rank_t : uint8_t { APM_FIRST_PART, APM_LATER_PART };

// whether opening a gap has a cost or is counted (see apm_costs_t::is_affine)
enum apm_gap_costs_t : uint8_t { APM_LINEAR_GAPS, APM_AFFINE_GAPS };

// the operation at an end of an alignment
enum apm_end_t : uint8_t {
    APM_END_NONE = 0,  // the alignment has no operation
    APM_END_MATCH = 1, // a match or a substitution, or any operation if opening a gap has no cost and is not counted
    APM_END_INS = 2,   // an insertion
    APM_END_DEL = 3    // a deletion
};

/**
 * @brief the values of an alignment of a range of the pattern P against a text string
 *
 * The cost and the counters of opening a gap of insertions belong to one of its two outer insertions: the first one, or
 * with apm_costs_t::opens_at_gap_end, the last one. If the gap touches the end of the range on the side of this insertion,
 * they are not added yet, since the gap can continue there.
 * @tparam counters_t the type of the packed counters (see apm_costs_t::counter_words)
 */
template <typename counters_t>
struct apm_label_t {
    uint16_t cost; // the cost of the alignment
    uint16_t err;  // its number of errors in the search (see apm_costs_t)
    apm_end_t left;  // its first operation
    apm_end_t right; // its last operation
    STRING_UTILS_NO_UNIQUE_ADDRESS counters_t counters; // its packed counters

    // returns the operation at the end in a direction
    apm_end_t& end(direction_t dir) { return dir == LEFT ? left : right; }
    apm_end_t end(direction_t dir) const { return dir == LEFT ? left : right; }
};

/**
 * @brief the operations on a part P[beg, end) of a pattern that is read in a direction, with the values that they add to the label
 *        of an alignment (see apm_label_band)
 * @tparam counters_t the type of the packed counters (see apm_costs_t::counter_words)
 */
template <typename counters_t>
struct apm_part_operations_t {
    // the cost, the number of errors and the counters that an operation adds
    struct increment_t {
        uint16_t cost = 0;
        uint16_t err = 0;
        counters_t counters {};
    };

    uint64_t len = 0; // the length of the part
    uint64_t num_ranks = 0; // costs.num_ranks() + 1 (the last rank is a symbol that does not occur in the index)
    direction_t dir = RIGHT; // the direction in which the part is read
    bool starts_at_end = true; // whether the part starts at an end of P in reading direction
    bool ends_at_end = true; // whether the part ends at an end of P in reading direction
    /* the operations by the number c of symbols of the part before them in reading direction: [0..len * num_ranks - 1]
       sub[c * num_ranks + r] aligns the c-th symbol to rank r; [0..len - 1] ins[c] inserts the c-th symbol;
       [0..len * num_ranks - 1] del[c * num_ranks + r] deletes a text symbol of rank r after c symbols */
    std::vector<increment_t> sub;
    std::vector<increment_t> ins;
    std::vector<increment_t> del;
    // whether the opening of a gap of insertions belongs to its insertion at which the gap is entered in reading direction, else to
    // the one at which it is left
    bool opens_at_entry = true;
    // the openings of the gaps after c symbols of the part: [0..len] ins_open_in[c] is added when a gap of insertions is entered,
    // ins_open_out[c] when it is left, del_open[c] when a gap of deletions is entered
    std::vector<increment_t> ins_open_in;
    std::vector<increment_t> ins_open_out;
    std::vector<increment_t> del_open;
    /* the gaps at the end of the part, if P continues there: [0..costs.max_indels()] del_gap_after[g] deletes g text symbols and
       ins_gap_after[g] inserts the next g symbols of P; their costs are apm_forbidden if the increments depend on the symbols or on
       the positions. The former include the opening of the gap, ins_open_after is the opening of the latter. */
    std::vector<increment_t> del_gap_after;
    std::vector<increment_t> ins_gap_after;
    increment_t ins_open_after;
    bool has_same_opening = false; // whether the opening of a gap of insertions at the last symbol of the part is ins_open_after
    // whether no deletion and no opening of a gap of insertions in the part has a smaller cost or smaller counters than one after
    // the part
    bool is_cheapest_after = false;
    /* the insertions, the deletions and the openings of their gaps, if has_same_gaps, i.e., if their increments are the same at all
       positions of the part (without the deletions before its first symbol: if starts_with_same_gaps; see
       apm_label_band::skip_matches) */
    increment_t gap_ins, gap_del, gap_ins_open, gap_del_open;
    bool has_same_gaps = false;
    apm_errors_by_cost_t errors_by_cost; // the largest numbers of errors in the part by their cost (see apm_costs_t::max_errors_by_cost)
    bool starts_with_same_gaps = false;
    /* whether, at the end of the part, an alignment that ends with a match is not worse than one that deletes a text symbol and
       inserts the last symbol of the part, also if a gap of insertions continues after the part: the gap that the insertion enters
       has no opening in the part, or the same one as a gap that is entered after the part (see apm_label_band::skip_matches) */
    bool is_match_cheapest_at_end = true;

    /**
     * @brief sets the part
     * @param costs the compiled model
     * @param beg first position of the part
     * @param end end of the part (exclusive)
     * @param dir the direction the part is read in
     */
    void set(const apm_costs_t& costs, uint64_t beg, uint64_t end, direction_t dir);
};

/**
 * @brief a banded dynamic program over the alignments of a part P[beg, end) of a pattern, read in a direction, against a
 *        text that grows by one symbol per row; the alignments start with the labels of the range of P that the search
 *        covers before the part
 *
 * Cell (i, c) belongs to i text symbols and c symbols of the part. It holds the labels of the alignments that end in it, except
 * those that are dominated. A label dominates another one if its alignment can replace the other one whatever follows them: if both
 * have the same operation at the end at which the search started, and neither the cost nor the error count nor a counter of the
 * first one is larger, also after adding the opening of a gap that is open only in the second one. Labels whose cost, error
 * count or counters exceed their bounds are discarded. A deletion at the boundary between two parts is aligned when the search
 * reads the second part, so no alignment of a part ends with a deletion.
 * @tparam counters_t the type of the packed counters (see apm_costs_t::counter_words)
 */
template <typename counters_t>
class apm_label_band {
public:
    using label_t = apm_label_t<counters_t>;

protected:
    // ############################# TYPES #############################

    using part_operations_t = apm_part_operations_t<counters_t>;
    using increment_t = part_operations_t::increment_t;

    // ############################# DATA MEMBERS #############################

    const apm_costs_t* _costs = nullptr; // the compiled model
    const part_operations_t* _ops = nullptr; // the operations on the part
    uint64_t _len = 0; // the length of the part
    direction_t _dir = RIGHT; // the direction in which the part is read
    bool _is_first = true; // whether the part is the first one of the search
    uint16_t _max_err = 0; // the largest number of errors of a label
    // row i stores the columns [i - _cols_before, i + _cols_after]; _band = _cols_before + _cols_after + 1
    uint64_t _cols_before = 0, _cols_after = 0, _band = 0;
    /* the cells: the labels of cell x of the band in row i are _labels[_cell_beg[i * _band + x].._cell_beg[i * _band + x + 1] - 1],
       so the labels of a row follow those of the previous row */
    no_init_vector<label_t> _labels;
    no_init_vector<uint64_t> _cell_beg;
    // [0..num_rows()-1] _cells_with_labels[i] is a range [beg, end) of the band that contains the cells of row i with labels
    no_init_vector<std::pair<uint32_t, uint32_t>> _cells_with_labels;
    // [0..num_rows()-1] if row i has the labels of a row after matches (see skip_matches), _run_cell[i] is the cell of the diagonal of
    // the matches, else no_run_cell
    no_init_vector<uint32_t> _run_cell;
    static constexpr uint32_t no_run_cell = std::numeric_limits<uint32_t>::max();
    std::vector<label_t> _after_match; // the labels of the last call of labels_after_match
    std::vector<label_t> _after_gap; // the labels of the diagonal after gaps of deletions (see set_row_after_matches)

    // ############################# INTERNAL METHODS #############################

    // returns the labels of cell x of row i
    std::span<const label_t> cell(uint64_t i, uint64_t x) const
    { return {_labels.data() + _cell_beg[i * _band + x], _labels.data() + _cell_beg[i * _band + x + 1]}; }

    /**
     * @brief returns whether label a dominates label b (see the class description)
     * @param a, b labels of a cell
     * @param c the number of symbols of the part before the cell
     */
    bool dominates(const label_t& a, const label_t& b, uint64_t c) const
    {
        if (b.cost < a.cost || b.err < a.err || !_costs->counters_at_most(a.counters, b.counters)) return false;
        const apm_end_t front_a = a.end(_dir), front_b = b.end(_dir);
        if (front_a == front_b) return a.left == b.left && a.right == b.right;
        label_t label = a; // with the openings
        return (front_a != APM_END_INS || add(label, _ops->ins_open_out[c])) && (front_b != APM_END_INS || add(label, _ops->ins_open_in[c]))
            && (front_b != APM_END_DEL || add(label, _ops->del_open[c])) && covers(label, b);
    }

    // adds inc to a label; returns whether the label is within the bounds
    bool add(label_t& label, const increment_t& inc) const
    {
        label.cost = apm_bounded_sum(label.cost, inc.cost, _costs->bound());
        label.err += inc.err;
        label.counters += inc.counters;
        return label.cost != apm_forbidden && label.err <= _max_err && !_costs->exceeds(label.counters);
    }

    /**
     * @brief continues an alignment with an operation and adds its label to a cell, unless it exceeds a bound or a label of the cell
     *        dominates it
     * @tparam gap_costs whether opening a gap has a cost or is counted (see apm_costs_t::is_affine)
     * @param cell_beg the index of the first label of the cell in _labels
     * @param end the end of the labels of the cell in _labels
     * @param label the label of the alignment
     * @param op the operation
     * @param inc the increment of the operation
     * @param c the number of symbols of the part before the operation
     */
    template <apm_gap_costs_t gap_costs>
    void append(uint64_t cell_beg, uint64_t& end, label_t label, apm_end_t op, const increment_t& inc, uint64_t c);

    // adds a label to the labels in _labels[cell_beg, end) of a cell after c symbols of the part, unless one of them dominates it, and
    // removes those that it dominates
    void add_label(uint64_t cell_beg, uint64_t& end, const label_t& label, uint64_t c);

    // compute_row for a model with or without costs or counters of opening gaps
    template <apm_gap_costs_t gap_costs>
    bool compute_row(uint64_t i, uint64_t r, std::span<const label_t> labels);

    // returns the labels of cell x of row i after a match (they are valid until the next call)
    std::span<const label_t> labels_after_match(uint64_t i, uint64_t x);

    /**
     * @brief sets row s after matches on the diagonal of the cell x of row i in the rows (i, s]: the labels of this cell after a
     *        match, and those that follow from them by one gap (see skip_matches)
     * @param diagonal the labels of cell x of row i after a match (see labels_after_match), at least one
     */
    void set_row_after_matches(uint64_t s, uint64_t i, uint64_t x, std::span<const label_t> diagonal);

public:
    // ############################# CONSTRUCTION METHODS #############################

    /**
     * @brief sets the part
     * @param costs the compiled model
     * @param ops the operations on the part (they are not copied)
     * @param rank whether the part is the first one of the search
     * @param max_err the largest number of errors after the part
     */
    void set_part(const apm_costs_t& costs, const part_operations_t& ops, apm_part_rank_t rank, uint16_t max_err);

    /**
     * @brief starts the dynamic program
     * @param labels the labels before the part
     * @param restart_rows further labels can start in the rows [1..restart_rows] (see compute_row)
     */
    void start(std::span<const label_t> labels, uint64_t restart_rows);

    /**
     * @brief computes row i from row i - 1 for the next text symbol
     * @param i [1..num_rows()-1] the row
     * @param sym the text symbol
     * @param labels the labels of further alignments that start in cell (i, 0), i.e., before the part, after i text symbols
     * @return whether row i has a label
     */
    bool compute_row(uint64_t i, uint8_t sym, std::span<const label_t> labels = {})
    {
        const uint64_t r = _costs->rank(sym);
        return _costs->is_affine() ? compute_row<APM_AFFINE_GAPS>(i, r, labels) : compute_row<APM_LINEAR_GAPS>(i, r, labels);
    }

    /**
     * @brief skips rows in which an alignment only matches symbols: returns the last row s > i of these matches and sets the labels
     *        of row s as if the rows after i were computed; returns i if no row can be skipped
     *
     * If the next text symbols match the symbols of the part on one diagonal, no alignment in the cell of row i on this diagonal ends
     * with a deletion, and each label of another cell of row i can be replaced by a label of this cell after a match, followed by
     * one gap, then every label of a row at least g + 1 rows later follows from a label of the diagonal after a match by one gap,
     * where g is the largest number of insertions and deletions of an alignment within the upper bound of the step: a gap has the
     * same cost and the same counters everywhere in the part. After such a row, one further match suffices. Row 0 is such a row if
     * no operation precedes the part (the first part of a search, at an end of P), or if every alignment before the part ends with a
     * match in the direction of the part and has a first operation: no gap continues into the part, so an alignment with matches on
     * the diagonal of the first cell, followed by one gap, has at most the cost and the counters of any other alignment that ends in
     * the same cell. The rows of the matches end before the last column of the part if the row of this column needs an alignment
     * that ends with an insertion (see apm_part_operations_t::is_match_cheapest_at_end).
     * @param i a computed row
     * @param symbols symbols[y] is the text symbol of row y
     * @param end the first row after i that is not skipped
     */
    uint64_t skip_matches(uint64_t i, std::span<const uint8_t> symbols, uint64_t end);

    /**
     * @brief adds a label of an alignment of the whole part to the labels in result[first, result.size()), none of which dominates
     *        another one, unless one of them dominates it, and removes those that it dominates
     */
    void add_undominated(std::vector<label_t>& result, uint64_t first, const label_t& label) const;

    // ############################# QUERY METHODS #############################

    // returns the number of rows that can have a label
    uint64_t num_rows() const { return _len + _cols_before + 1; }

    // returns the largest number of errors in the part of an alignment that continues one with a label of at most the largest number
    // of errors: by the largest number of errors of a label and by the cost bound; a gap of insertions that is open in the label
    // continues without the cost of an opening
    uint64_t max_further_errors(const label_t& label) const
    {
        const apm_errors_by_cost_t& errors = _ops->errors_by_cost;
        const uint64_t cost = _costs->bound() - label.cost;
        const auto& max_errors = label.end(_dir) == APM_END_INS ? errors.without_opening : errors.with_opening;
        return std::min<uint64_t>(_max_err - label.err, max_errors[cost]);
    }

    // returns the labels of the alignments of the whole part in row i
    std::span<const label_t> final_labels(uint64_t i) const
    {
        if (_len + _cols_before < i || _len > i + _cols_after) return {};
        return cell(i, _len + _cols_before - i);
    }

    /**
     * @brief returns whether every alignment of the whole part in row i that continues an alignment with a label can be replaced by
     *        an alignment of the whole part in one of the rows [first..last], followed by deletions after the part
     * @param label the label
     * @param i the row
     * @param first the first one of consecutively computed rows
     * @param last the last one of them with an alignment of the whole part, last < i
     * @param min_err the smallest number of errors after the part
     */
    bool is_replaced_by_shorter(const label_t& label, uint64_t i, uint64_t first, uint64_t last, uint64_t min_err) const;

    /**
     * @brief returns whether every alignment of the whole part with a label can be replaced by an alignment that ends num_rows rows
     *        later and has the label longer, followed by insertions after the part, if the text symbols of these rows follow every
     *        occurrence of the shorter text string
     * @param longer a label of an alignment of the whole part
     * @param num_rows the number of rows
     * @param label a label of an alignment of the whole part
     * @param min_err the smallest number of errors after the part
     */
    bool replaces_shorter(label_t longer, uint64_t num_rows, const label_t& label, uint64_t min_err) const
    {
        if (_ops->ends_at_end || longer.err < min_err || num_rows > _cols_after) return false;
        const bool continues_gap = longer.end(_dir) == APM_END_INS;
        // a gap of insertions whose opening is added when it is left can also end at the last symbol of the part, with the opening
        // of this symbol
        if (continues_gap && !_ops->opens_at_entry && label.end(_dir) != APM_END_INS && !_ops->has_same_opening) return false;
        // the insertions can continue a gap of insertions at the end of the part: its opening is in the label if it is added when
        // the gap is entered; else both alignments add the same opening later if both end with such a gap
        const bool has_opening = continues_gap && (_ops->opens_at_entry || (label.end(_dir) == APM_END_INS && _ops->has_same_opening));
        return add(longer, _ops->ins_gap_after[num_rows]) && (has_opening || add(longer, _ops->ins_open_after)) && covers(longer, label);
    }

    /**
     * @brief returns false only if every alignment in row i that is continued to one of the whole part in a later row can be replaced
     *        by one in the rows [first..i], followed by deletions after the part
     * @param i a row with an alignment that does not end at the end of the part
     * @param first the first one of the consecutively computed rows up to row i
     * @param last the last row, at most i, with an alignment of the whole part
     * @param min_err the smallest number of errors after the part
     */
    bool can_continue(uint64_t i, uint64_t first, uint64_t last, uint64_t min_err) const;

    // returns the labels in row i of the alignments that do not end at the end of the part
    std::span<const label_t> partial_labels(uint64_t i) const
    {
        const uint64_t beg = _cell_beg[i * _band];
        return {_labels.data() + beg, _cell_beg[(i + 1) * _band] - beg - final_labels(i).size()};
    }

    // returns whether an alignment with the label a is not worse than one with the label b, whatever follows them in the direction
    // opposite to the one in which the part is read: neither its cost nor its error count nor a counter is larger, and both have the
    // same operation at the end in that direction
    bool covers(const label_t& a, const label_t& b) const
    {
        const direction_t back = _dir == LEFT ? RIGHT : LEFT;
        return a.cost <= b.cost && a.err <= b.err && a.end(back) == b.end(back) && _costs->counters_at_most(a.counters, b.counters);
    }

    // returns whether a label of each cell of row i dominates each label of the same cell of row i of other, a band of the same part
    // that was started with the same labels
    bool dominates_row(uint64_t i, const apm_label_band& other) const
    {
        for (uint64_t x = 0; x < _band; x++) {
            for (const label_t& label : other.cell(i, x)) {
                const uint64_t c = i + x - _cols_before;
                if (std::ranges::none_of(cell(i, x), [&](const label_t& own) { return dominates(own, label, c); })) return false;
            }
        }

        return true;
    }

    // returns the label of the empty alignment, with which the first part starts
    static label_t empty_label(const apm_costs_t& costs)
    { const apm_end_t end = costs.is_affine() ? APM_END_NONE : APM_END_MATCH; return {0, 0, end, end, {}}; }

    // returns the label of an alignment without errors
    static label_t matched_label() { return {0, 0, APM_END_MATCH, APM_END_MATCH, {}}; }
};

#include "label_band.tpp"

#endif // MOVE_R_MOVE_RB_APM_MODEL_LABEL_BAND_HPP
