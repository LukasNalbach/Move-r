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
 * @file label_band.tpp
 * @brief the dynamic program over the labels of the alignments of a part of a pattern (apm_label_band)
 */

#ifndef MOVE_R_MOVE_RB_APM_MODEL_LABEL_BAND_TPP
#define MOVE_R_MOVE_RB_APM_MODEL_LABEL_BAND_TPP

#include <move_rb/apm/model/label_band.hpp>

template <typename counters_t>
inline void apm_label_band<counters_t>::add_label(uint64_t cell_beg, uint64_t& end, const label_t& label, uint64_t c)
{
    uint64_t kept = cell_beg;

    // no label of the cell dominates another one, so none of them dominates a label that dominates one of them
    for (uint64_t x = cell_beg; x < end; x++) {
        if (kept == x && dominates(_labels[x], label, c)) return;
        if (dominates(label, _labels[x], c)) continue;
        if (kept != x) _labels[kept] = _labels[x];
        kept++;
    }

    if (kept == _labels.size()) resize_no_init(_labels, 2 * _labels.size() + 1);
    _labels[kept] = label;
    end = kept + 1;
}

template <typename counters_t>
template <apm_gap_costs_t gap_costs>
inline void apm_label_band<counters_t>::append(uint64_t cell_beg, uint64_t& end, label_t label, apm_end_t op, const increment_t& inc,
    uint64_t c)
{
    if (!add(label, inc)) return;

    if constexpr (gap_costs == APM_AFFINE_GAPS) {
        apm_end_t& front = label.end(_dir);
        apm_end_t& back = label.end(_dir == LEFT ? RIGHT : LEFT);

        // a gap of insertions is left (also at the end of P) or entered; one that starts the range can continue at its other
        // end, unless the range starts at an end of P
        if (front == APM_END_INS && op != APM_END_INS && !add(label, _ops->ins_open_out[c])) return;
        if (op == APM_END_INS && c + 1 == _len && _ops->ends_at_end && !add(label, _ops->ins_open_out[_len])) return;
        const bool enters = op == APM_END_INS && front != APM_END_INS && (back != APM_END_NONE || (_is_first && _ops->starts_at_end));
        if (enters && !add(label, _ops->ins_open_in[c])) return;
        if (op == APM_END_DEL && front != APM_END_DEL && !add(label, _ops->del_open[c])) return;
        // no operation follows at an end of P
        const uint64_t next = op == APM_END_DEL ? c : c + 1;
        front = next == _len && _ops->ends_at_end ? APM_END_MATCH : op;
        if (back == APM_END_NONE) back = _is_first && _ops->starts_at_end ? APM_END_MATCH : op;
        add_label(cell_beg, end, label, next);
        return;
    }

    add_label(cell_beg, end, label, op == APM_END_DEL ? c : c + 1);
}

template <typename counters_t>
void apm_part_operations_t<counters_t>::set(const apm_costs_t& costs, uint64_t beg, uint64_t end, direction_t part_dir)
{
    len = end - beg;
    num_ranks = costs.num_ranks() + 1;
    dir = part_dir;
    const uint64_t m = costs.length();
    const uint64_t max_indels = costs.max_indels();
    const uint16_t bound = costs.bound();
    const bool is_affine = costs.is_affine();
    starts_at_end = dir == RIGHT ? beg == 0 : end == m;
    ends_at_end = dir == RIGHT ? end == m : beg == 0;
    opens_at_entry = (dir == LEFT) == costs.opens_at_gap_end();

    // the position of P of the c-th symbol in reading direction from the start of the part (at least m if there is none), and the
    // boundary of P before it
    auto pos = [&](uint64_t c) { return dir == RIGHT ? beg + c : end - 1 - c; };
    auto boundary = [&](uint64_t c) { return dir == RIGHT ? beg + c : end - c; };

    // the insertion of P[p] and the opening of a gap at it, the deletion of a symbol of rank r at boundary b and the opening of its gap
    auto ins_at = [&](uint64_t p) { return increment_t {costs.ins(p), costs.error_weight(costs.ins(p)), costs.ins_count<counters_t>(p)}; };
    auto ins_open_at = [&](uint64_t p) {
        return is_affine ? increment_t {costs.ins_open(p), 0, costs.ins_open_count<counters_t>(p)} : increment_t {};
    };
    auto del_at = [&](uint64_t b, uint64_t r) {
        return increment_t {costs.del(b, r), costs.error_weight(costs.del(b, r)), costs.del_count<counters_t>(b, r)};
    };
    auto del_open_at = [&](uint64_t b) {
        return is_affine ? increment_t {costs.del_open(b), 0, costs.del_open_count<counters_t>(b)} : increment_t {};
    };
    const auto same = [](const increment_t& x, const increment_t& y) { return x.cost == y.cost && x.counters == y.counters; };
    const auto at_most = [&](const increment_t& x, const increment_t& y) {
        return x.cost <= y.cost && costs.counters_at_most(x.counters, y.counters);
    };

    sub.resize(len * num_ranks);
    ins.resize(len);
    del.resize(len * num_ranks);

    for (uint64_t c = 0; c < len; c++) {
        const uint64_t p = pos(c);
        ins[c] = ins_at(p);

        for (uint64_t r = 0; r < num_ranks; r++) {
            const uint16_t err = costs.is_free(p, r) ? 0 : costs.error_weight(costs.sub(p, r));
            if (costs.matches(p, r)) sub[c * num_ranks + r] = increment_t {};
            else sub[c * num_ranks + r] = increment_t {costs.sub(p, r), err, costs.sub_count<counters_t>(p, r)};
            del[c * num_ranks + r] = del_at(boundary(c), r);
        }
    }

    // the gaps in the part
    gap_ins = ins[0];
    gap_ins_open = ins_open_at(pos(0));
    const uint64_t inner = len > 1 ? 1 : 0; // the number of symbols before a deletion inside the part, if there is one
    gap_del = del[inner * num_ranks];
    gap_del_open = del_open_at(boundary(inner));
    starts_with_same_gaps = costs.has_same_deletions();

    for (uint64_t c = 1; c < len && starts_with_same_gaps; c++) {
        starts_with_same_gaps = same(ins[c], gap_ins) && same(ins_open_at(pos(c)), gap_ins_open) && same(del[c * num_ranks], gap_del)
            && same(del_open_at(boundary(c)), gap_del_open);
    }

    has_same_gaps = starts_with_same_gaps && same(del[0], gap_del) && same(del_open_at(boundary(0)), gap_del_open);
    errors_by_cost = costs.max_errors_by_cost(beg, end);

    // the gaps after the part
    is_cheapest_after = false;
    has_same_opening = false;

    if (!ends_at_end) {
        const uint64_t b = boundary(len);
        const uint64_t rest = dir == RIGHT ? m - end : beg; // the number of symbols of P after the part

        // sets gaps[g] to a gap of g operations, for the lengths within the bounds; returns the largest of them
        auto set_gaps = [&](std::vector<increment_t>& gaps, const increment_t& open, const increment_t& op) {
            gaps.assign(max_indels + 1, increment_t {apm_forbidden, 0, {}});
            increment_t gap = open;
            uint64_t length = 0;

            while (length < max_indels) {
                gap = {apm_bounded_sum(gap.cost, op.cost, bound), uint16_t(gap.err + op.err), gap.counters + op.counters};
                if (gap.cost == apm_forbidden || costs.exceeds(gap.counters)) break;
                gaps[++length] = gap;
            }

            return length;
        };

        ins_open_after = ins_open_at(pos(len));
        has_same_opening = same(ins_open_at(pos(len - 1)), ins_open_after);
        const increment_t ins_after = ins_at(pos(len));
        bool is_uniform = true; // whether the insertions that the replaced gaps can contain have the same increments

        for (uint64_t c = 1; c < std::min(rest, 2 * max_indels) && is_uniform; c++) {
            is_uniform = same(ins_at(pos(len + c)), ins_after) && same(ins_open_at(pos(len + c)), ins_open_after);
        }

        /* at most max_ins symbols after the part are inserted, so at least rest - max_ins of them are aligned to text symbols, and an
           alignment does not end before the text symbols of so many rows (see apm_label_band::replaces_shorter) */
        const uint64_t max_ins = set_gaps(ins_gap_after, {}, ins_after);
        const uint64_t max_length = is_uniform && rest > max_ins ? std::min(rest - max_ins, max_indels) : 0;
        for (uint64_t g = max_length + 1; g <= max_indels; g++) ins_gap_after[g].cost = apm_forbidden;
        const increment_t del_after = costs.has_same_deletions() ? del_at(b, 0) : increment_t {apm_forbidden, 1, {}};
        set_gaps(del_gap_after, del_open_at(b), del_after);
        // no deletion is possible at an end of P
        is_cheapest_after = del_after.cost != apm_forbidden;
        for (uint64_t c = starts_at_end ? 1 : 0; c < len; c++) is_cheapest_after &= at_most(del_after, del[c * num_ranks]);
    }

    is_match_cheapest_at_end = ends_at_end || !is_affine || !opens_at_entry || has_same_opening;
    if (!is_affine) return;
    ins_open_in.assign(len + 1, {});
    ins_open_out.assign(len + 1, {});
    del_open.assign(len + 1, {});

    for (uint64_t c = 0; c <= len; c++) {
        const uint64_t before = dir == RIGHT ? beg + c - 1 : end - c; // the position before the c-th symbol in reading direction
        if (opens_at_entry && pos(c) < m) ins_open_in[c] = ins_open_at(pos(c));
        if (!opens_at_entry && before < m) ins_open_out[c] = ins_open_at(before);
        del_open[c] = del_open_at(boundary(c));
    }

    for (uint64_t c = 0; c < len; c++) is_cheapest_after &= at_most(ins_open_in[len], ins_open_in[c]);
}

template <typename counters_t>
void apm_label_band<counters_t>::set_part(const apm_costs_t& costs, const part_operations_t& ops, apm_part_rank_t rank, uint16_t max_err)
{
    _costs = &costs;
    _ops = &ops;
    _len = ops.len;
    _dir = ops.dir;
    _is_first = rank == APM_FIRST_PART;
    _max_err = max_err;
    // an alignment with at most max_err errors has at most so many insertions and deletions
    _cols_after = std::min<uint64_t>(costs.max_indels(), max_err);
}

template <typename counters_t>
void apm_label_band<counters_t>::start(std::span<const label_t> labels, uint64_t restart_rows)
{
    _cols_before = _cols_after + restart_rows;
    _band = _cols_before + _cols_after + 1;
    if (_cell_beg.size() < num_rows() * _band + 1) resize_no_init(_cell_beg, num_rows() * _band + 1);
    if (_labels.size() < labels.size()) resize_no_init(_labels, labels.size());
    if (_cells_with_labels.size() < num_rows()) resize_no_init(_cells_with_labels, num_rows());
    if (_run_cell.size() < num_rows()) resize_no_init(_run_cell, num_rows());
    uint64_t end = 0;
    for (const label_t& label : labels) if (label.err <= _max_err) _labels[end++] = label;
    const direction_t back = _dir == LEFT ? RIGHT : LEFT;
    // whether no operation precedes the part, or no alignment before the part ends with a gap that can continue and each of them
    // has a first operation
    const bool is_closed = (_is_first && _ops->starts_at_end) || std::all_of(_labels.begin(), _labels.begin() + end,
        [&](const label_t& label) { return label.end(_dir) == APM_END_MATCH && label.end(back) != APM_END_NONE; });
    _run_cell[0] = is_closed ? uint32_t(_cols_before) : no_run_cell;
    std::fill_n(_cell_beg.begin(), _cols_before + 1, 0);

    for (uint64_t x = _cols_before + 1; x <= _band; x++) {
        const uint64_t c = x - _cols_before, cell_beg = end;
        _cell_beg[x] = cell_beg;
        if (x == _band || c > _len) continue;

        for (uint64_t y = _cell_beg[x - 1]; y < cell_beg; y++) {
            if (_costs->is_affine()) append<APM_AFFINE_GAPS>(cell_beg, end, _labels[y], APM_END_INS, _ops->ins[c - 1], c - 1);
            else append<APM_LINEAR_GAPS>(cell_beg, end, _labels[y], APM_END_INS, _ops->ins[c - 1], c - 1);
        }
    }

    uint32_t last = _cols_before;
    while (last < _band && _cell_beg[last] < _cell_beg[last + 1]) last++;
    _cells_with_labels[0] = {uint32_t(_cols_before), last};
}

template <typename counters_t>
template <apm_gap_costs_t gap_costs>
bool apm_label_band<counters_t>::compute_row(uint64_t i, uint64_t r, std::span<const label_t> labels)
{
    // the cells of the rows i - 1 and i
    const uint64_t* prev = _cell_beg.data() + (i - 1) * _band;
    uint64_t* cells = _cell_beg.data() + i * _band;
    const uint64_t row_beg = cells[0];
    uint64_t end = row_beg;

    /* the cells that can have a label: those next to a cell of row i - 1 with a label, the cell (i, 0) if alignments start there, and
       the cells that insertions reach from them; the cells of the band that belong to the part are [x_beg, x_end) */
    const auto [first, last] = _cells_with_labels[i - 1];
    const uint64_t x_beg = std::max<uint64_t>(!labels.empty() || first == 0 ? 0 : first - 1, _cols_before - std::min(i, _cols_before));
    const uint64_t x_end = std::min(_band, _cols_before + _len - i + 1);
    std::fill(cells, cells + x_beg, row_beg);
    uint32_t first_label = 0, last_label = 0; // the cells of row i with labels are in [first_label, last_label)
    uint64_t x = x_beg;

    for (; x < x_end; x++) {
        const uint64_t cell_beg = end;
        if (x >= last && x > x_beg && cells[x - 1] == cell_beg) break;
        cells[x] = cell_beg;
        // the cell (i, c); the cells (i - 1, c - 1) and (i - 1, c) are the cells x and x + 1 of row i - 1
        const uint64_t c = i + x - _cols_before;

        if (c == 0) {
            for (const label_t& label : labels) if (label.err <= _max_err) add_label(cell_beg, end, label, 0);
        } else {
            const increment_t& sub = _ops->sub[(c - 1) * _ops->num_ranks + r];
            for (uint64_t y = prev[x]; y < prev[x + 1]; y++) append<gap_costs>(cell_beg, end, _labels[y], APM_END_MATCH, sub, c - 1);
            // the labels of the cell (i, c - 1), if it belongs to the row
            const uint64_t left_beg = x > x_beg ? cells[x - 1] : cell_beg;
            const increment_t& ins = _ops->ins[c - 1];
            for (uint64_t y = left_beg; y < cell_beg; y++) append<gap_costs>(cell_beg, end, _labels[y], APM_END_INS, ins, c - 1);
        }

        // no deletion before the first and after the last symbol of the part (see the class description)
        if (x + 1 < _band && c < _len && !(c == 0 && _is_first)) {
            const increment_t& del = _ops->del[c * _ops->num_ranks + r];
            for (uint64_t y = prev[x + 1]; y < prev[x + 2]; y++) append<gap_costs>(cell_beg, end, _labels[y], APM_END_DEL, del, c);
        }

        if (end == cell_beg) continue;
        if (last_label == 0) first_label = x;
        last_label = x + 1;
    }

    std::fill(cells + x, cells + _band + 1, end);
    _cells_with_labels[i] = {first_label, last_label};
    _run_cell[i] = no_run_cell;
    return end != row_beg;
}

template <typename counters_t>
uint64_t apm_label_band<counters_t>::skip_matches(uint64_t i, std::span<const uint8_t> symbols, uint64_t end)
{
    if (!(_is_first ? _ops->starts_with_same_gaps : _ops->has_same_gaps)) return i;
    const bool continues = _run_cell[i] != no_run_cell; // whether row i has the labels of a row after matches
    // the number of matches after which every label of a row follows from a label of the diagonal after a match
    const uint64_t min_matches = continues ? 1 : _cols_after + 1;
    if (end <= i + min_matches) return i;
    // whether the text symbol of row y matches the c-th symbol of the part
    auto matches = [&](uint64_t y, uint64_t c) {
        const increment_t& inc = _ops->sub[c * _ops->num_ranks + _costs->rank(symbols[y])];
        return inc.cost == 0 && inc.err == 0 && !inc.counters.any();
    };

    const auto [first, last] = _cells_with_labels[i];
    const uint64_t x_beg = continues ? _run_cell[i] : first, x_end = continues ? x_beg + 1 : last;

    for (uint64_t x = x_beg; x < x_end; x++) {
        if (cell(i, x).empty()) continue;
        // the matches on the diagonal of cell x: the rows (i, y)
        const uint64_t c = i + x - _cols_before;
        const uint64_t y_end = std::min(end, i + _len - c + (_ops->is_match_cheapest_at_end ? 1 : 0));
        // the diagonals of the cells after this one are shorter
        if (y_end <= i + min_matches) break;
        // an alignment of the cell that ends with a deletion can continue its gap in the next row
        if (!continues && std::ranges::any_of(cell(i, x), [&](const label_t& label) { return label.end(_dir) == APM_END_DEL; })) continue;
        uint64_t y = i + 1;
        while (y < y_end && matches(y, c + y - i - 1)) y++;
        if (y <= i + min_matches) continue;
        const std::span<const label_t> diagonal = labels_after_match(i, x);
        if (diagonal.empty()) continue;

        // whether each label of another cell can be replaced by a label of cell x after a match, followed by a gap
        auto is_replaced = [&](uint64_t z, const label_t& label) {
            const apm_end_t gap = z > x ? APM_END_INS : APM_END_DEL;
            const apm_end_t front = label.end(_dir);
            if (_costs->is_affine() && front != APM_END_MATCH && front != gap) return false;
            const increment_t& op = z > x ? _ops->gap_ins : _ops->gap_del;
            // the opening of a gap of insertions that the alignment has not left yet can be missing in its label (see apm_label_t)
            const bool has_opening = !(front == APM_END_INS && !_ops->opens_at_entry);

            return std::ranges::any_of(diagonal, [&](label_t other) {
                if (has_opening && !add(other, z > x ? _ops->gap_ins_open : _ops->gap_del_open)) return false;
                for (uint64_t g = z > x ? z - x : x - z; g > 0; g--) if (!add(other, op)) return false;
                return covers(other, label);
            });
        };

        bool is_replaceable = true;

        for (uint64_t z = first; z < last && is_replaceable && !continues; z++) {
            if (z != x) for (const label_t& label : cell(i, z)) if (!is_replaced(z, label)) { is_replaceable = false; break; }
        }

        if (!is_replaceable) continue;
        set_row_after_matches(y - 1, i, x, diagonal);
        return y - 1;
    }

    return i;
}

template <typename counters_t>
auto apm_label_band<counters_t>::labels_after_match(uint64_t i, uint64_t x) -> std::span<const label_t>
{
    // the labels are appended after those of row i
    const uint64_t beg = _cell_beg[(i + 1) * _band];
    uint64_t end = beg;

    for (uint64_t l = _cell_beg[i * _band + x], last = _cell_beg[i * _band + x + 1]; l < last; l++) {
        if (_costs->is_affine()) append<APM_AFFINE_GAPS>(beg, end, _labels[l], APM_END_MATCH, increment_t {}, i + x - _cols_before);
        else append<APM_LINEAR_GAPS>(beg, end, _labels[l], APM_END_MATCH, increment_t {}, i + x - _cols_before);
    }

    _after_match.assign(_labels.begin() + beg, _labels.begin() + end);
    return _after_match;
}

template <typename counters_t>
void apm_label_band<counters_t>::set_row_after_matches(uint64_t s, uint64_t i, uint64_t x, std::span<const label_t> diagonal)
{
    const uint64_t beg = _cell_beg[(i + 1) * _band];
    uint64_t end = beg;
    uint64_t* cells = _cell_beg.data() + s * _band;
    const uint64_t c = s + x - _cols_before; // the cell of the diagonal in row s is (s, c)
    // the largest number of deletions after the matches: the cells (s, c - g) are in the band
    const uint64_t max_deletions = std::min<uint64_t>({x, c, _cols_after});
    std::fill_n(cells, x - max_deletions, beg);
    uint32_t first_label = uint32_t(x);

    /* the labels of the diagonal after a gap of deletions: [0..max_deletions * |diagonal| - 1] _after_gap[(g - 1) * |diagonal| + d]
       is the label d after g deletions (its err is above _max_err if the gap is not possible) */
    _after_gap.resize(max_deletions * diagonal.size());

    for (uint64_t d = 0; d < diagonal.size(); d++) {
        label_t label = diagonal[d];
        bool is_valid = add(label, _ops->gap_del_open);

        for (uint64_t g = 1; g <= max_deletions; g++) {
            is_valid = is_valid && add(label, _ops->gap_del);
            label_t& after = _after_gap[(g - 1) * diagonal.size() + d];
            after = label;
            if (!is_valid) after.err = _max_err + 1;
            else if (_costs->is_affine()) after.end(_dir) = APM_END_DEL;
        }
    }

    for (uint64_t g = max_deletions; g > 0; g--) {
        const uint64_t cell_beg = end;
        cells[x - g] = cell_beg;
        // no deletion before the first symbol of the first part
        if (c == g && _is_first) continue;

        for (uint64_t d = 0; d < diagonal.size(); d++) {
            const label_t& label = _after_gap[(g - 1) * diagonal.size() + d];
            if (label.err <= _max_err) add_label(cell_beg, end, label, c - g);
        }

        if (end != cell_beg) first_label = std::min<uint32_t>(first_label, uint32_t(x - g));
    }

    cells[x] = end;
    const uint64_t diagonal_beg = end;
    for (const label_t& label : diagonal) add_label(diagonal_beg, end, label, c);
    uint64_t z = x + 1; // the first cell after the last one with a label

    // the cells (s, c + g): g insertions after the matches
    for (; z < _band && c + (z - x) <= _len; z++) {
        const uint64_t cell_beg = end, col = c + (z - x);
        cells[z] = cell_beg;

        for (uint64_t l = cells[z - 1]; l < cell_beg; l++) {
            if (_costs->is_affine()) append<APM_AFFINE_GAPS>(cell_beg, end, _labels[l], APM_END_INS, _ops->ins[col - 1], col - 1);
            else append<APM_LINEAR_GAPS>(cell_beg, end, _labels[l], APM_END_INS, _ops->ins[col - 1], col - 1);
        }

        if (end == cell_beg) break;
    }

    std::fill(cells + z, cells + _band + 1, end);
    _cells_with_labels[s] = {first_label, uint32_t(z)};
    _run_cell[s] = uint32_t(x);
}

template <typename counters_t>
bool apm_label_band<counters_t>::is_replaced_by_shorter(const label_t& label, uint64_t i, uint64_t first, uint64_t last,
    uint64_t min_err) const
{
    if (_ops->ends_at_end || label.err < min_err) return false;
    // an alignment with at least min_err errors that is followed by g deletions has at least min_err + g errors
    first = std::max(first, i - std::min<uint64_t>({i, _cols_after, label.err - min_err}));

    for (uint64_t y = last + 1; y-- > first;) {
        if (_ops->del_gap_after[i - y].cost > label.cost) break;

        for (label_t shorter : final_labels(y)) {
            // a gap of insertions at the end of the part is left before the deletions and entered again after them
            if (shorter.err >= min_err && (shorter.end(_dir) != APM_END_INS || add(shorter, _ops->ins_open_out[_len]))
                && (label.end(_dir) != APM_END_INS || add(shorter, _ops->ins_open_in[_len]))
                && add(shorter, _ops->del_gap_after[i - y]) && covers(shorter, label)) return true;
        }
    }

    return false;
}

template <typename counters_t>
bool apm_label_band<counters_t>::can_continue(uint64_t i, uint64_t first, uint64_t last, uint64_t min_err) const
{
    if (!_ops->is_cheapest_after || last < first || last + _cols_after <= i) return true;
    const auto [beg, end] = _cells_with_labels[i];

    for (uint64_t x = beg; x < end && i + x < _cols_before + _len; x++) {
        /* without a further gap, the alignments of cell x end in row _len + _cols_before - x; an insertion in a further gap shortens the
           gap after the part, and a deletion has at least the cost and the counters of one after the part */
        const uint64_t last_row = _len + _cols_before - x;
        for (const label_t& label : cell(i, x)) if (!is_replaced_by_shorter(label, last_row, first, last, min_err)) return true;
    }

    return false;
}

template <typename counters_t>
void apm_label_band<counters_t>::add_undominated(std::vector<label_t>& result, uint64_t first, const label_t& label) const
{
    uint64_t kept = first;

    for (uint64_t x = first; x < result.size(); x++) {
        if (kept == x && dominates(result[x], label, _len)) return;
        if (dominates(label, result[x], _len)) continue;
        if (kept != x) result[kept] = result[x];
        kept++;
    }

    result.resize(kept);
    result.emplace_back(label);
}

#endif // MOVE_R_MOVE_RB_APM_MODEL_LABEL_BAND_TPP
