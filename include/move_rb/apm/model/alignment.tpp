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
 * @file alignment.tpp
 * @brief aligning a pattern against a text window under an error model (apm_costs_t)
 */

#ifndef MOVE_R_MOVE_RB_APM_MODEL_ALIGNMENT_TPP
#define MOVE_R_MOVE_RB_APM_MODEL_ALIGNMENT_TPP

#include <move_rb/apm/model/costs.hpp>

template <typename counters_t, std::ranges::contiguous_range str_t>
std::pair<uint64_t, uint64_t> apm_costs_t::align_without_counters(const str_t& M, cigar_t<uint8_t>* cigar,
    counters_t* counters, uint64_t reuse, apm_window_part_t part) const
{
    const uint64_t kb = _max_indels; // the largest number of insertions and deletions of a valid alignment
    const uint64_t n = std::min<uint64_t>(std::ranges::size(M), _m + kb); // the number of columns of M that are aligned
    const auto* T = std::ranges::data(M);
    const uint64_t states = _affine ? 3 : 1;
    const uint64_t band = 2 * kb + 1;
    const uint64_t q_ins = _affine ? 1 : 0, q_del = _affine ? 2 : 0;
    const uint64_t no_column = std::numeric_limits<uint64_t>::max();
    reuse = std::min(reuse, n);

    /* the band of the dynamic program, where row i stores the columns [i - kb, i + kb]:
       D[(i * band + j + kb - i) * states + q] is the cheapest cost of P[0, i) against M[0, j) ending in state q;
       rows_done is the number of rows computed for the last string; first_live[i] is the first column of row i with a
       cell of at most the cost bound, or no_column */
    static thread_local std::vector<uint16_t> D;
    static thread_local std::vector<uint8_t> ranks; // [0..n-1] the ranks of the symbols of M
    static thread_local std::vector<uint64_t> first_live;
    static thread_local uint64_t rows_done = 0;

    if (reuse == 0) {
        D.assign((_m + 1) * band * states, apm_forbidden);
        rows_done = 0;
    }

    first_live.resize(_m + 1);
    ranks.resize(n);
    for (uint64_t j = reuse; j < n; j++) ranks[j] = _rank[std::bit_cast<uint8_t>(T[j])];
    auto at = [&](uint64_t i, uint64_t j, uint64_t q) -> uint16_t& { return D[(i * band + (j + kb - i)) * states + q]; };
    auto in_band = [&](uint64_t i, uint64_t j) { return j + kb >= i && j <= i + kb && j <= n; };

    // the cost of a predecessor cell plus an operation, or apm_forbidden
    auto plus = [&](uint64_t v, uint64_t c) -> uint64_t { return v == apm_forbidden || c == apm_forbidden ? apm_forbidden : v + c; };

    // the sum of a cell and the cost of an operation, or apm_forbidden if it exceeds the bound
    auto sum = [&](uint32_t v, uint32_t c) -> uint16_t { return apm_bounded_sum(v, c, _bound); };

    D[kb * states] = 0;

    for (uint64_t i = 0; i <= _m; i++) {
        // the cell (i, j) has the index x = j + kb - i in row i; (i - 1, j - 1) has x, (i - 1, j) has x + 1 in row i - 1
        uint16_t* cur = D.data() + i * band * states;
        const uint16_t* prev = i > 0 ? cur - band * states : cur;
        const uint16_t* sub_row = i > 0 ? _sub.data() + (i - 1) * _num_ranks : nullptr;
        const uint32_t ins = i > 0 ? _ins[i - 1] : apm_forbidden, ins_open = i > 0 ? ins_open_at_entry(i - 1) : 0;
        const uint32_t del = _del[i], del_open = _del_open[i];
        /* the costs added when a gap of insertions is left by a match or a substitution from row i - 1 (exit_above) or
           by a deletion in row i (exit_here), see opens_at_gap_end */
        const uint32_t exit_above = i > 1 ? ins_open_at_exit(i - 2) : 0, exit_here = i > 0 ? ins_open_at_exit(i - 1) : 0;
        uint64_t j_beg = i > kb ? i - kb : 0;
        uint64_t j_end = std::min(n, i + kb);
        uint64_t j_from = std::max<uint64_t>(j_beg, i == 0 ? 1 : 0);
        uint64_t live = i == 0 ? 0 : no_column; // the first column of row i with a cell of at most the cost bound

        // the cells in the columns [j_from, reuse] are those of the last string
        if (i < rows_done && j_from <= reuse) {
            if (first_live[i] <= reuse) live = std::min(live, first_live[i]);
            j_from = reuse + 1;
        }

        for (uint64_t j = j_from; j <= j_end; j++) {
            const uint64_t x = j + kb - i;
            const uint32_t sub = i > 0 && j > 0 && ranks[j - 1] < _num_ranks ? sub_row[ranks[j - 1]] : apm_forbidden;
            const bool from_above = i > 0 && x + 1 < band, from_left = j > 0 && x > 0;

            if (states == 1) {
                uint16_t v = sum(prev[x], sub);
                if (from_above) v = std::min(v, sum(prev[x + 1], ins));
                if (from_left) v = std::min(v, sum(cur[x - 1], del));
                cur[x] = v;
                if (v != apm_forbidden) live = std::min(live, j);
                continue;
            }

            // the three states of cell (i, j) (c3) and of its diagonal (d3), upper (a3) and left (l3) neighbours
            uint16_t* c3 = cur + 3 * x;
            const uint16_t* d3 = prev + 3 * x;
            c3[0] = std::min({sum(d3[0], sub), sum(d3[1], sub + exit_above), sum(d3[2], sub)});

            if (from_above) {
                const uint16_t* a3 = prev + 3 * (x + 1);
                c3[1] = std::min({sum(a3[0], ins + ins_open), sum(a3[1], ins), sum(a3[2], ins + ins_open)});
            }

            if (from_left) {
                const uint16_t* l3 = cur + 3 * (x - 1);
                c3[2] = std::min({sum(l3[0], del + del_open), sum(l3[1], del + del_open + exit_here), sum(l3[2], del)});
            }

            if (std::min({c3[0], c3[1], c3[2]}) != apm_forbidden) live = std::min(live, j);
        }

        first_live[i] = live;

        if (live == no_column) {
            rows_done = i + 1;
            return {uint64_t(_bound) + 1, 0};
        }
    }

    rows_done = _m + 1;

    /* the cost and the counters added when an alignment of row r in state q leaves a gap of insertions (see
       opens_at_gap_end) */
    auto exit_cost = [&](uint64_t r, uint64_t q) -> uint64_t {
        return states == 3 && q == q_ins && r > 0 ? ins_open_at_exit(r - 1) : 0;
    };

    auto exit_counters = [&](uint64_t r, uint64_t q) {
        return states == 3 && q == q_ins && r > 0 ? ins_open_count_at_exit<counters_t>(r - 1) : counters_t {};
    };

    /* the cheapest cell in row m, the shortest window among them, where a gap of insertions at the end of P is left;
       with APM_WHOLE_WINDOW, the cell of column |M| */
    uint64_t best_cost = uint64_t(_bound) + 1, best_len = 0, best_q = 0;
    uint64_t j_first = std::max<uint64_t>(1, _m > kb ? _m - kb : 0), j_last = std::min(n, _m + kb);

    if (part == APM_WHOLE_WINDOW) {
        j_first = std::max<uint64_t>(j_first, std::ranges::size(M));
        j_last = std::min<uint64_t>(j_last, std::ranges::size(M));
    }

    for (uint64_t j = j_first; j <= j_last; j++) {
        for (uint64_t q = 0; q < states; q++) {
            const uint64_t cost = sum(at(_m, j, q), exit_cost(_m, q));
            if (cost < best_cost) { best_cost = cost; best_len = j; best_q = q; }
        }
    }

    if ((cigar == nullptr && counters == nullptr) || best_cost > _bound) return {best_cost, best_len};

    // trace the alignment back from the cheapest cell, collecting its operations and its counters
    static thread_local std::vector<cigar_run_t<uint8_t>> runs;
    runs.clear();
    counters_t path_counters = exit_counters(_m, best_q);
    uint64_t i = _m, j = best_len, q = best_q;

    while (i > 0 || j > 0) {
        uint64_t v = at(i, j, q);
        bool found = false;

        if (q == 0 && i > 0 && j > 0 && in_band(i - 1, j - 1)) {
            uint8_t t = std::bit_cast<uint8_t>(T[j - 1]);
            uint64_t r = _rank[t];
            uint64_t c = matches(i - 1, r) ? 0 : sub(i - 1, r);

            for (uint64_t q0 = 0; q0 < states && !found; q0++) {
                if (plus(at(i - 1, j - 1, q0), plus(c, exit_cost(i - 1, q0))) != v) continue;
                runs.emplace_back(matches(i - 1, r) ? MATCH<uint8_t>() : MISMATCH(t));
                const counters_t step_counters = matches(i - 1, r) ? counters_t {} : sub_count<counters_t>(i - 1);
                path_counters = add_counters(path_counters, step_counters + exit_counters(i - 1, q0));
                i--; j--; q = q0; found = true;
            }
        }

        if (!found && q == q_ins && i > 0 && in_band(i - 1, j)) {
            for (uint64_t q0 = 0; q0 < states && !found; q0++) {
                if (plus(at(i - 1, j, q0), plus(_ins[i - 1], q0 != q_ins ? ins_open_at_entry(i - 1) : 0)) != v) continue;
                runs.emplace_back(INS(_pattern[i - 1]));
                path_counters = add_counters(path_counters, ins_count<counters_t>(i - 1)
                    + (q0 != q_ins ? ins_open_count_at_entry<counters_t>(i - 1) : counters_t {}));
                i--; q = q0; found = true;
            }
        }

        if (!found && q == q_del && j > 0 && in_band(i, j - 1)) {
            for (uint64_t q0 = 0; q0 < states && !found; q0++) {
                const uint64_t step_cost = plus(_del[i], (q0 != q_del ? _del_open[i] : 0) + exit_cost(i, q0));
                if (plus(at(i, j - 1, q0), step_cost) != v) continue;
                runs.emplace_back(DEL(std::bit_cast<uint8_t>(T[j - 1])));
                path_counters = add_counters(path_counters, del_count<counters_t>(i)
                    + (q0 != q_del ? del_open_count<counters_t>(i) : counters_t {}) + exit_counters(i, q0));
                j--; q = q0; found = true;
            }
        }

        assert(found);
        if (!found) break;
    }

    if (counters != nullptr) *counters = path_counters;

    if (cigar != nullptr) {
        cigar->clear();
        for (auto it = runs.rbegin(); it != runs.rend(); ++it) cigar_push(*cigar, *it);
    }

    return {best_cost, best_len};
}

template <std::ranges::contiguous_range str_t>
std::pair<uint64_t, uint64_t> apm_costs_t::align_reusing(const str_t& M, cigar_t<uint8_t>* cigar, uint64_t reuse,
    apm_window_part_t part) const
{
    std::pair<uint64_t, uint64_t> result;

    if (!_score_bulges && _num_counters == 0 && !has_tables_per_symbol()) {
        result = align_without_counters<apm_narrow_counters>(M, cigar, nullptr, reuse, part);
    } else {
        result = with_counters([&]<typename counters_t>() {
            return _score_bulges ? align_with_counters<counters_t, true>(M, cigar, reuse, part)
                : align_with_counters<counters_t, false>(M, cigar, reuse, part);
        });
    }

    /* a score without factors of insertions and deletions allows none of them, so the alignment has only substitutions, and their
       score is checked here */
    if (scores() && !_score_bulges && result.first <= _bound) {
        std::vector<std::pair<uint64_t, uint8_t>> subs;
        for (uint64_t i = 0; i < result.second; i++) if (!matches(i, rank(uint8_t(M[i])))) subs.emplace_back(i, uint8_t(M[i]));
        if (!fits_min_score(subs)) result.first = uint64_t(_bound) + 1;
    }

    return result;
}

template <typename counters_t, bool scored, std::ranges::contiguous_range str_t>
std::pair<uint64_t, uint64_t> apm_costs_t::align_with_counters(const str_t& M, cigar_t<uint8_t>* cigar, uint64_t reuse,
    apm_window_part_t part) const
{
    /* without the counters, the cost is at most the cost with them; if no counter of the cheapest alignment without
       the counters exceeds its bound, it is also the cheapest alignment with them (align_without_counters knows only
       the costs and the counters that do not depend on the deleted symbol) */
    if (!scored && !has_tables_per_symbol()) {
        counters_t counters;
        auto [cost, len] = align_without_counters(M, cigar, &counters, reuse, part);
        if (cost > _bound || !exceeds(counters)) return {cost, len};
        reuse = 0;
    }

    enum : uint8_t { step_start, step_match, step_sub, step_ins, step_del };
    const auto* T = std::ranges::data(M);
    const uint64_t kb = _max_indels;
    const uint64_t n = std::min<uint64_t>(std::ranges::size(M), _m + kb);
    const uint64_t states = _affine ? 3 : 1;
    const uint64_t band = 2 * kb + 1;

    using label = label_t<counters_t, scored>;
    struct column_t {
        uint64_t label_end;
        uint64_t best;
        uint64_t best_len;
    };

    static thread_local std::vector<label> labels; // the labels of all cells in column order
    static thread_local std::vector<std::pair<uint64_t, uint64_t>> cells; // the label range of each cell and state
    static thread_local std::vector<label> tmp;
    static thread_local std::vector<column_t> columns; // label end and best alignment up to each column

    auto cell = [&](uint64_t i, uint64_t j, uint64_t q) -> std::pair<uint64_t, uint64_t>& {
        return cells[(j * band + (i + kb - j)) * states + q];
    };

    auto in_band = [&](uint64_t i, uint64_t j) { return i + kb >= j && i <= j + kb; };
    auto dominates = [&](const label& a, const label& b) {
        if (a.cost > b.cost || !counters_at_most(a.counters, b.counters)) return false;

        if constexpr (scored) {
            if (a.score.product < b.score.product) return false;
            // the MIT divisors depend on the edit count and the two extreme positions
            if (_score_kind == APM_SCORE_MIT && (a.score.count != b.score.count
                || a.score.first > b.score.first || a.score.last < b.score.last)) return false;
        }

        return true;
    };

    auto offer = [&](const label& l) {
        for (const label& t : tmp) if (dominates(t, l)) return;
        std::erase_if(tmp, [&](const label& t) { return dominates(l, t); });
        tmp.emplace_back(l);
    };

    const uint8_t q_ins = _affine ? 1 : 0, q_del = _affine ? 2 : 0;

    /* extends the labels of cell (i0, j0) by an operation into state q; leaving a gap adds the cost and the counters
       of its opening if opens_at_gap_end(), for a gap of deletions with the rank of its last deleted symbol */
    auto extend = [&](uint64_t i0, uint64_t j0, uint8_t step, uint8_t q, uint16_t cost, const counters_t& step_counters,
        uint16_t open_cost, const counters_t& open_counters, double factor, uint64_t pos) {
        if (cost == apm_forbidden) return;
        const uint16_t ins_exit_cost = i0 > 0 ? ins_open_at_exit(i0 - 1) : 0;
        const counters_t ins_exit_counters = i0 > 0 ? ins_open_count_at_exit<counters_t>(i0 - 1) : counters_t {};
        const uint64_t last_deleted = j0 > 0 ? _rank[std::bit_cast<uint8_t>(T[j0 - 1])] : _num_ranks;
        const uint16_t del_exit_cost = del_open_at_exit(i0, last_deleted);
        const counters_t del_exit_counters = del_open_count_at_exit<counters_t>(i0, last_deleted);

        for (uint64_t q0 = 0; q0 < states; q0++) {
            auto [beg, end] = cell(i0, j0, q0);
            // the labels of the cell are in state q0
            const bool opens = (step == step_ins || step == step_del) && q0 != q;
            const bool exits_ins = states == 3 && q0 == q_ins && q != q_ins;
            const bool exits_del = states == 3 && q0 == q_del && q != q_del;
            if (exits_del && del_exit_cost == apm_forbidden) continue;
            const uint64_t added_cost = uint64_t(cost) + (opens ? open_cost : 0) + (exits_ins ? ins_exit_cost : 0)
                + (exits_del ? del_exit_cost : 0);
            const counters_t added_counters = step_counters + (opens ? open_counters : counters_t {})
                + (exits_ins ? ins_exit_counters : counters_t {}) + (exits_del ? del_exit_counters : counters_t {});

            for (uint64_t x = beg; x < end; x++) {
                const label& l = labels[x];
                const uint64_t c = l.cost + added_cost;
                if (c > _bound) continue;
                const counters_t k = l.counters + added_counters;
                if (exceeds(k)) continue;

                label next{uint16_t(c), step, q, x, k};

                if constexpr (scored) {
                    next.score = l.score;

                    if (step != step_match) {
                        next.score.product *= factor;
                        next.score.first = std::min(next.score.first, pos);
                        next.score.last = std::max(next.score.last, pos);
                        next.score.count++;
                    }

                    const uint64_t count = next.score.count;
                    const double upper = _score_kind == APM_SCORE_MIT && count > 1
                        ? next.score.product / double(count * count) : next.score.product;
                    if (upper < _min_score) continue;
                }

                offer(next);
            }
        }
    };

    // returns whether the score of the alignment of a label is at least the threshold (true without a score)
    auto fits_score = [&](uint64_t x) {
        if constexpr (scored) {
            const auto& score = labels[x].score;
            return score_of(score.product, score.first, score.last, score.count) >= _min_score;
        } else {
            return true;
        }
    };

    // the cost and the counters added to a label of row m in state q_ins: a gap of insertions at the end of P is left
    const uint16_t end_exit_cost = states == 3 ? ins_open_at_exit(_m - 1) : 0;
    const counters_t end_exit_counters = states == 3 ? ins_open_count_at_exit<counters_t>(_m - 1) : counters_t {};

    // returns the cost of the alignment of a label of row m, or _bound + 1 if it is not valid
    auto final_cost = [&](uint64_t x) -> uint64_t {
        const label& l = labels[x];
        const bool exits = states == 3 && l.state == q_ins;
        const uint64_t cost = l.cost + (exits ? end_exit_cost : 0);
        const bool valid = cost <= _bound && !(exits && exceeds(l.counters + end_exit_counters)) && fits_score(x);
        return valid ? cost : uint64_t(_bound) + 1;
    };

    uint64_t first_column = 0;
    uint64_t best_len = 0;
    uint64_t best = no_label;
    uint64_t best_cost = uint64_t(_bound) + 1; // final_cost(best)

    if (reuse == 0) {
        labels.clear();
        cells.assign((n + 1) * band * states, {0, 0});
        columns.clear();
        labels.emplace_back(label{0, step_start, 0, no_label, counters_t {}});
        cell(0, 0, 0) = {0, 1};
    } else {
        const uint64_t retained = std::min(reuse, n);
        const auto prefix = columns[retained];
        labels.resize(prefix.label_end);
        best = prefix.best;
        best_len = prefix.best_len;
        if (best != no_label) best_cost = final_cost(best);
        first_column = retained + 1;
        columns.resize(first_column);
        cells.resize((n + 1) * band * states);
    }

    for (uint64_t j = first_column; j <= n; j++) {
        const uint64_t i_beg = j > kb ? j - kb : 0;
        const uint64_t i_end = std::min(_m, j + kb);
        const uint64_t r = j > 0 ? _rank[std::bit_cast<uint8_t>(T[j - 1])] : _num_ranks;

        for (uint64_t i = i_beg; i <= i_end; i++) {
            if (i == 0 && j == 0) continue;

            for (uint64_t q = 0; q < states; q++) {
                tmp.clear();

                if (q == 0 && i > 0 && j > 0) {
                    const bool match = matches(i - 1, r);
                    double factor = 1;
                    if constexpr (scored) if (!match && r < _num_ranks) factor = _score[(i - 1) * _num_ranks + r];
                    extend(i - 1, j - 1, match ? step_match : step_sub, 0, match ? 0 : sub(i - 1, r),
                        match ? counters_t {} : sub_count<counters_t>(i - 1, r), 0, counters_t {}, factor, i - 1);
                }

                if (q == q_ins && i > 0 && in_band(i - 1, j)) {
                    const double factor = scored ? _ins_score[i - 1] : 1;
                    extend(i - 1, j, step_ins, q_ins, _ins[i - 1], ins_count<counters_t>(i - 1),
                        ins_open_at_entry(i - 1), ins_open_count_at_entry<counters_t>(i - 1), factor, i - 1);
                }

                if (q == q_del && i > 0 && i < _m && j > 0 && in_band(i, j - 1)) {
                    const double factor = scored ? (r < _num_ranks ? _del_score[i * _num_ranks + r] : 0) : 1;
                    const uint64_t pos = _reverse_strand ? i - 1 : i;
                    extend(i, j - 1, step_del, q_del, del(i, r), del_count<counters_t>(i, r), del_open_at_entry(i, r),
                        del_open_count_at_entry<counters_t>(i, r), factor, pos);
                }

                const uint64_t beg = labels.size();
                labels.insert(labels.end(), tmp.begin(), tmp.end());
                cell(i, j, q) = {beg, labels.size()};

                if (i != _m || j == 0) continue;

                for (uint64_t x = beg; x < labels.size(); x++) {
                    const uint64_t cost = final_cost(x);
                    if (cost >= best_cost) continue;
                    best = x;
                    best_cost = cost;
                    best_len = j;
                }
            }
        }

        columns.emplace_back(column_t{labels.size(), best, best_len});
    }

    // with APM_WHOLE_WINDOW, the cheapest valid label of the cell (m, |M|)
    if (part == APM_WHOLE_WINDOW) {
        best = no_label;
        best_cost = uint64_t(_bound) + 1;
        best_len = 0;

        if (n == std::ranges::size(M) && n > 0 && in_band(_m, n)) {
            for (uint64_t q = 0; q < states; q++) {
                auto [beg, end] = cell(_m, n, q);

                for (uint64_t x = beg; x < end; x++) {
                    const uint64_t cost = final_cost(x);
                    if (cost >= best_cost) continue;
                    best = x;
                    best_cost = cost;
                }
            }

            if (best != no_label) best_len = n;
        }
    }

    if (cigar != nullptr && best != no_label) {
        cigar->clear();
        static thread_local std::vector<cigar_run_t<uint8_t>> runs;
        runs.clear();
        uint64_t i = _m, j = best_len;

        for (uint64_t x = best; labels[x].step != step_start; x = labels[x].prev) {
            switch (labels[x].step) {
                case step_match:
                    if (matches(i - 1, _rank[std::bit_cast<uint8_t>(T[j - 1])])) runs.emplace_back(MATCH<uint8_t>());
                    else runs.emplace_back(MISMATCH(std::bit_cast<uint8_t>(T[j - 1])));
                    i--; j--;
                    break;
                case step_sub: runs.emplace_back(MISMATCH(std::bit_cast<uint8_t>(T[j - 1]))); i--; j--; break;
                case step_ins: runs.emplace_back(INS(_pattern[i - 1])); i--; break;
                case step_del: runs.emplace_back(DEL(std::bit_cast<uint8_t>(T[j - 1]))); j--; break;
            }
        }

        for (auto it = runs.rbegin(); it != runs.rend(); ++it) cigar_push(*cigar, *it);
    }

    return {best_cost, best_len};
}

#endif // MOVE_R_MOVE_RB_APM_MODEL_ALIGNMENT_TPP
