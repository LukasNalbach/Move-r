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
 * @file costs.tpp
 * @brief compiling an error model for a pattern, and the bounds on the numbers of errors of the search that follow from it
 *        (apm_costs_t)
 */

#ifndef MOVE_R_MOVE_RB_APM_MODEL_COSTS_TPP
#define MOVE_R_MOVE_RB_APM_MODEL_COSTS_TPP

#include <move_rb/apm/model/costs.hpp>

inline bool apm_costs_t::allows_insertions_or_deletions() const
{
    for (uint64_t i = 0; i < _m; i++) if (uint32_t(_ins[i]) + _ins_open[i] <= _bound) return true;
    for (uint64_t x = 1; x < _m; x++) if (uint32_t(_del[x]) + _del_open[x] <= _bound) return true;
    return false;
}

template <std::ranges::contiguous_range pat_t>
void apm_costs_t::compile(const apm_model_t& model, const pat_t& P, std::string_view quality, bool reverse_strand,
    uint16_t bound, distance_metric_t metric, const std::vector<uint8_t>& alph_map)
{
    static_assert(sizeof(std::ranges::range_value_t<pat_t>) == 1);
    _m = std::ranges::size(P);
    _bound = bound;
    _metric = metric;
    _num_counters = 0;
    _counter_bias = {};
    _counter_cap = {};
    _score_kind = APM_SCORE_NONE;
    _score_span = 0;
    // without a guide, the insertions and the deletions of a score are not allowed without a factor (see apm_score_t)
    _score_bulges = metric == EDIT_DISTANCE && model.score.kind != APM_SCORE_NONE
        && (!model.score.guide_offset || !model.score.bulge_factors.empty());
    _reverse_strand = reverse_strand;
    _ins_score.clear();
    _del_score.clear();
    _del_of_rank.clear();
    _del_open_of_rank.clear();
    _sub_counts_of_rank.clear();
    _del_counts_of_rank.clear();
    _del_open_counts_of_rank.clear();
    _affine = false;

    if (bound >= apm_forbidden) throw std::invalid_argument("bound too large");
    if (alph_map.empty()) throw std::invalid_argument("error models are only supported for indexes with a byte alphabet (see move_r::map_int)");
    if (model.quality && quality.size() != _m) throw std::invalid_argument("the model requires one quality score per pattern symbol");

    /* the counters with a bound above 0 are packed into lanes of the same width (see apm_counter_lane_bits), in one word
       if they fit into it, else in apm_wide_counter_words words */
    uint64_t largest_bound = 0, num_lanes_needed = 0;

    for (const apm_counter_t& counter : model.counters) {
        if (counter.max == 0) continue;
        largest_bound = std::max<uint64_t>(largest_bound, counter.max);
        num_lanes_needed++;
    }

    _lane_bits = apm_counter_lane_bits(largest_bound);
    const uint64_t lanes_per_word = apm_counter_lanes_per_word(largest_bound);

    if (num_lanes_needed > apm_max_counters_with_bound(largest_bound)) throw std::invalid_argument("at most " +
        std::to_string(apm_max_counters_with_bound(largest_bound)) + " counters with bounds of at most " +
        std::to_string(largest_bound));

    _counter_words = num_lanes_needed <= lanes_per_word ? 1 : apm_wide_counter_words;
    _lane_high_bits = {};

    for (uint64_t w = 0; w < apm_wide_counter_words; w++) {
        for (uint64_t j = 0; j < lanes_per_word; j++) _lane_high_bits.words[w] |= uint64_t(1) << (_lane_bits * j + _lane_bits - 1);
    }

    // the effective alphabet of the index
    if (alph_map != _alph_map) {
        _alph_map = alph_map;
        _text = {};
        _num_ranks = 0;
        _rank.assign(num_byte_values, 0);
        for (uint64_t c = 0; c < num_byte_values; c++) _num_ranks = std::max<uint64_t>(_num_ranks, alph_map[c]);
        _unrank.assign(_num_ranks, 0);

        for (uint64_t c = 0; c < num_byte_values; c++) {
            _rank[c] = alph_map[c] == 0 ? uint8_t(_num_ranks) : uint8_t(alph_map[c] - 1);
            if (alph_map[c] != 0) _unrank[alph_map[c] - 1] = uint8_t(c);
        }
    }

    // a range and the symbols of the read, mapped to the positions of P
    auto range_of = [&](const apm_range_t& range) -> std::pair<uint64_t, uint64_t> {
        auto [b, e] = range.absolute(_m);
        if (reverse_strand) return {_m - e, _m - b};
        return {b, e};
    };

    auto symbols_of = [&](const std::string& syms) { return reverse_strand ? reverse_complement(syms) : syms; };

    // returns whether a set of symbols contains c (an empty set contains every symbol)
    auto contains = [](const std::string& set, uint8_t c) { return set.empty() || set.find(char(c)) != std::string::npos; };
    _pattern.resize(_m);
    for (uint64_t i = 0; i < _m; i++) _pattern[i] = std::bit_cast<uint8_t>(std::ranges::data(P)[i]);
    auto sym = [&](uint64_t i) { return _pattern[i]; };

    _matches.assign(_m * _num_ranks, 0);
    _sub.assign(_m * _num_ranks, 1);
    _ins.assign(_m, 1);
    _del.assign(_m + 1, 1);
    _ins_open.assign(_m, 0);
    _del_open.assign(_m + 1, 0);
    _sub_counts.assign(_m, {});
    _ins_counts.assign(_m, {});
    _del_counts.assign(_m + 1, {});
    _ins_open_counts.assign(_m, {});
    _del_open_counts.assign(_m + 1, {});

    for (uint64_t i = 0; i < _m; i++) {
        if (_rank[sym(i)] < _num_ranks) _matches[i * _num_ranks + _rank[sym(i)]] = 1;

        if (model.iupac) {
            for (char c : iupac_symbols) {
                if (iupac_matches(sym(i), uint8_t(c)) && _rank[uint8_t(c)] < _num_ranks) _matches[i * _num_ranks + _rank[uint8_t(c)]] = 1;
            }
        }

        if (model.quality) {
            uint8_t q = uint8_t(quality[reverse_strand ? _m - 1 - i : i]);
            uint16_t phred = q > '!' ? uint16_t(q - '!') : 0;
            std::fill_n(_sub.begin() + i * _num_ranks, _num_ranks, phred);
        }
    }

    for (const apm_class_t& cls : model.classes) {
        auto [b, e] = range_of(cls.range);
        std::string from = symbols_of(cls.from), to = symbols_of(cls.to);

        for (uint64_t i = b; i < e; i++) {
            if (!contains(from, sym(i))) continue;
            for (char c : to) if (_rank[uint8_t(c)] < _num_ranks) _matches[i * _num_ranks + _rank[uint8_t(c)]] = 1;
        }
    }

    if (model.score.kind != APM_SCORE_NONE) compile_score(model.score, reverse_strand);

    for (const apm_cost_rule_t& rule : model.costs) check_apm_symbols(rule.ops, rule.from, rule.to);
    for (const apm_counter_t& counter : model.counters) check_apm_symbols(counter.ops, counter.from, counter.to);

    /* a cost rule or a counter with bound 0 with text symbols for op gives the deletions or the openings of gaps of
       deletions of different text symbols different costs */
    auto by_symbol = [&](uint8_t op) {
        return std::ranges::any_of(model.costs, [&](const apm_cost_rule_t& rule) { return (rule.ops & op) && !rule.to.empty(); })
            || std::ranges::any_of(model.counters, [&](const apm_counter_t& counter) {
                return counter.max == 0 && (counter.ops & op) && !counter.to.empty();
            });
    };

    // returns a table with the costs of the boundaries for each rank
    auto per_rank = [&](const std::vector<uint16_t>& costs) {
        std::vector<uint16_t> table((_m + 1) * _num_ranks);
        for (uint64_t x = 0; x <= _m; x++) std::fill_n(table.begin() + x * _num_ranks, _num_ranks, costs[x]);
        return table;
    };

    if (by_symbol(APM_DEL) && _del_of_rank.empty()) _del_of_rank = per_rank(_del);
    if (by_symbol(APM_OPEN_DEL)) _del_open_of_rank = per_rank(_del_open);

    // sets the cost of the operation at boundary x for the ranks in to, in the table per rank if there is one
    auto set_at_boundary = [&](std::vector<uint16_t>& costs, std::vector<uint16_t>& costs_of_rank, uint64_t x,
        const std::string& to, uint16_t cost) {
        if (costs_of_rank.empty()) {
            costs[x] = cost;
            return;
        }

        for (uint64_t r = 0; r < _num_ranks; r++) if (contains(to, _unrank[r])) costs_of_rank[x * _num_ranks + r] = cost;
    };

    for (const apm_cost_rule_t& rule : model.costs) {
        auto [b, e] = range_of(rule.range);
        std::string from = symbols_of(rule.from), to = symbols_of(rule.to);

        for (uint64_t i = b; i < e; i++) {
            if (!contains(from, sym(i))) continue;

            if (rule.ops & APM_SUB) {
                for (uint64_t r = 0; r < _num_ranks; r++) if (contains(to, _unrank[r])) _sub[i * _num_ranks + r] = rule.cost;
            }

            if (rule.ops & APM_INS) _ins[i] = rule.cost;
            if (rule.ops & APM_OPEN_INS) _ins_open[i] = rule.cost;
        }

        for (uint64_t x = 1; x < _m; x++) {
            if (!in_range(x, b, e)) continue;
            if (rule.ops & APM_DEL) set_at_boundary(_del, _del_of_rank, x, to, rule.cost);
            if (rule.ops & APM_OPEN_DEL) set_at_boundary(_del_open, _del_open_of_rank, x, to, rule.cost);
        }
    }

    // a counter with bound at least 1 and with symbols counts only some operations of a kind at a position
    if (std::ranges::any_of(model.counters, [](const apm_counter_t& counter) {
        return counter.max > 0 && (!counter.from.empty() || !counter.to.empty());
    })) {
        _sub_counts_of_rank.assign(_m * _num_ranks, {});
        _del_counts_of_rank.assign((_m + 1) * _num_ranks, {});
        _del_open_counts_of_rank.assign((_m + 1) * _num_ranks, {});
    }

    // returns whether an alignment within the cost bound can exceed a counter with the range [b, e) and the symbols from and to
    auto can_exceed = [&](const apm_counter_t& counter, uint64_t b, uint64_t e, const std::string& from, const std::string& to) {
        const bool counts_openings = counter.ops & (APM_OPEN_INS | APM_OPEN_DEL);
        // an operation can be counted twice, or its cost depends on the deleted symbol
        if ((counts_openings && (counter.ops & (APM_INS | APM_DEL))) || !_del_of_rank.empty() || !_del_open_of_rank.empty()) return true;
        uint64_t min_cost = apm_forbidden; // the smallest cost of an operation that the counter counts

        for (uint64_t i = b; i < e; i++) {
            if (!contains(from, sym(i))) continue;

            if (counter.ops & (APM_INS | APM_OPEN_INS)) {
                min_cost = std::min<uint64_t>(min_cost, _ins[i] + (counts_openings ? _ins_open[i] : 0));
            }

            if (!(counter.ops & APM_SUB)) continue;

            for (uint64_t r = 0; r < _num_ranks; r++) {
                const uint64_t x = i * _num_ranks + r;
                if (!_matches[x] && contains(to, _unrank[r])) min_cost = std::min<uint64_t>(min_cost, _sub[x]);
            }
        }

        for (uint64_t x = 1; x < _m; x++) {
            if (!in_range(x, b, e) || !(counter.ops & (APM_DEL | APM_OPEN_DEL))) continue;
            min_cost = std::min<uint64_t>(min_cost, _del[x] + (counts_openings ? _del_open[x] : 0));
        }

        return (uint64_t(counter.max) + 1) * min_cost <= _bound;
    };

    // counters: the operations of a counter with bound 0 are forbidden, the other counters are packed into lanes unless they restrict
    // nothing
    for (const apm_counter_t& counter : model.counters) {
        if (counter.max > apm_max_counter_bound) throw std::invalid_argument("counter bound too large");
        auto [b, e] = range_of(counter.range);
        std::string from = symbols_of(counter.from), to = symbols_of(counter.to);

        if (counter.max == 0) {
            for (uint64_t i = b; i < e; i++) {
                if (!contains(from, sym(i))) continue;

                if (counter.ops & APM_SUB) {
                    for (uint64_t r = 0; r < _num_ranks; r++) if (contains(to, _unrank[r])) _sub[i * _num_ranks + r] = apm_forbidden;
                }

                if (counter.ops & APM_INS) _ins[i] = apm_forbidden;
                if (counter.ops & APM_OPEN_INS) _ins_open[i] = apm_forbidden;
            }

            for (uint64_t x = 1; x < _m; x++) {
                if (!in_range(x, b, e)) continue;
                if (counter.ops & APM_DEL) set_at_boundary(_del, _del_of_rank, x, to, apm_forbidden);
                if (counter.ops & APM_OPEN_DEL) set_at_boundary(_del_open, _del_open_of_rank, x, to, apm_forbidden);
            }

            continue;
        }

        if (!can_exceed(counter, b, e, from, to)) continue;
        // counter j lies in lane j % lanes_per_word of word j / lanes_per_word
        uint64_t j = _num_counters++;
        const uint64_t word = j / lanes_per_word;
        const uint64_t shift = _lane_bits * (j % lanes_per_word);
        apm_wide_counters increment; // adds 1 to counter j
        increment.words[word] = uint64_t(1) << shift;
        _counter_ops[j] = counter.ops;
        _counter_beg[j] = b;
        _counter_end[j] = e;
        _counter_max[j] = counter.max;
        _counter_any_symbol[j] = from.empty() && to.empty();
        _counter_bias.words[word] |= ((uint64_t(1) << (_lane_bits - 1)) - 1 - counter.max) << shift;
        _counter_cap.words[word] |= (uint64_t(counter.max) + 1) << shift;

        /* adds the increment at position or boundary x to the counters of every symbol (if to is empty) and to the
           counters per rank of the ranks in to */
        auto count = [&](std::vector<apm_wide_counters>& counts, std::vector<apm_wide_counters>& counts_of_rank, uint64_t x) {
            if (to.empty()) counts[x] += increment;
            if (counts_of_rank.empty()) return;
            for (uint64_t r = 0; r < _num_ranks; r++) if (contains(to, _unrank[r])) counts_of_rank[x * _num_ranks + r] += increment;
        };

        for (uint64_t i = b; i < e; i++) {
            if (!contains(from, sym(i))) continue;
            if (counter.ops & APM_SUB) count(_sub_counts, _sub_counts_of_rank, i);
            if (counter.ops & APM_INS) _ins_counts[i] += increment;
            if (counter.ops & APM_OPEN_INS) _ins_open_counts[i] += increment;
        }

        for (uint64_t x = 1; x < _m; x++) {
            if (!in_range(x, b, e)) continue;
            if (counter.ops & APM_DEL) count(_del_counts, _del_counts_of_rank, x);
            if (counter.ops & APM_OPEN_DEL) count(_del_open_counts, _del_open_counts_of_rank, x);
        }
    }

    // with costs per deleted symbol, _del[x] and _del_open[x] are the smallest of them
    auto smallest_per_boundary = [&](std::vector<uint16_t>& costs, const std::vector<uint16_t>& costs_of_rank) {
        if (costs_of_rank.empty()) return;

        for (uint64_t x = 0; x <= _m; x++) {
            auto row = std::span(costs_of_rank).subspan(x * _num_ranks, _num_ranks);
            costs[x] = row.empty() ? apm_forbidden : std::ranges::min(row);
        }
    };

    smallest_per_boundary(_del, _del_of_rank);
    smallest_per_boundary(_del_open, _del_open_of_rank);

    if (model.score.guide_offset) forbid_low_factors();

    /* aligning P[i] to a symbol it matches has cost 0. An alignment does not start or end with a deletion. With the
       Hamming distance, there are no insertions and no deletions. */
    for (uint64_t x = 0; x < _m * _num_ranks; x++) if (_matches[x]) _sub[x] = 0;
    _del[0] = _del[_m] = apm_forbidden;

    if (metric == HAMMING_DISTANCE) {
        std::fill(_ins.begin(), _ins.end(), apm_forbidden);
        std::fill(_del.begin(), _del.end(), apm_forbidden);
    }

    for (uint64_t i = 0; i < _m; i++) if (_ins[i] == 0) throw std::invalid_argument("the cost of an insertion must be at least 1");
    for (uint64_t x = 1; x < _m; x++) if (_del[x] == 0) throw std::invalid_argument("the cost of a deletion must be at least 1");

    /* with the edit distance, the insertions and deletions are forbidden as with the Hamming distance if no gap of them
       is within the cost bound (see allows_insertions_or_deletions); then tau and max_errors() are those of the Hamming
       distance */
    if (metric == EDIT_DISTANCE && !allows_insertions_or_deletions()) {
        std::fill(_ins.begin(), _ins.end(), apm_forbidden);
        std::fill(_del.begin(), _del.end(), apm_forbidden);
    }

    _min_ins_open = apm_forbidden;
    for (uint64_t i = 0; i < _m; i++) if (_ins[i] <= _bound) _min_ins_open = std::min(_min_ins_open, _ins_open[i]);
    for (uint64_t i = 0; i < _m; i++) _affine |= _ins_open[i] != 0 || _ins_open_counts[i].any();
    for (uint64_t x = 0; x <= _m; x++) _affine |= _del_open[x] != 0 || _del_open_counts[x].any();
    for (uint16_t cost : _del_open_of_rank) _affine |= cost != 0;
    for (const apm_wide_counters& counts : _del_open_counts_of_rank) _affine |= counts.any();

    // returns whether no error at P[i] is within the cost bound (see exact_first)
    auto exact_at = [&](uint64_t i) {
        if (_ins[i] <= _bound) return false;
        for (uint64_t r = 0; r < _num_ranks; r++) if (!_matches[i * _num_ranks + r] && _sub[i * _num_ranks + r] <= _bound) return false;
        return true;
    };

    _exact_first = _m > 0 && exact_at(0);
    _exact_last = _m > 0 && exact_at(_m - 1);

    _max_indels = max_num_errors(0, _m, true);
    _tau_given = model.tau != 0;
    set_tau(_tau_given ? model.tau : 1);
    const uint16_t error_cost = compute_uniform_cost();
    _uniform_cost = error_cost >= _tau ? error_cost : 0;
}

inline uint16_t apm_costs_t::compute_uniform_cost() const
{
    if (scores() || _num_counters > 0 || _affine || _m == 0 || !_del_of_rank.empty()) return 0;
    const uint16_t cost = _ins[0];
    if (cost == apm_forbidden) return 0;
    for (uint64_t i = 0; i < _m; i++) if (_ins[i] != cost) return 0;
    for (uint64_t x = 1; x < _m; x++) if (_del[x] != cost) return 0;

    for (uint64_t i = 0; i < _m; i++) {
        for (uint64_t r = 0; r < _num_ranks; r++) if (!_matches[i * _num_ranks + r] && _sub[i * _num_ranks + r] != cost) return 0;
    }

    return cost;
}

inline void apm_costs_t::set_tau(uint16_t tau)
{
    _tau = tau;
    _free_syms.clear();
    _free_beg.assign(_m + 1, 0);
    _min_error_cost.assign(_m, apm_forbidden);
    _min_sub_cost.assign(_m, apm_forbidden);
    _max_error_cost.assign(_m, 0);
    _all_errors_counted.assign(_m, 1);

    for (uint64_t i = 0; i < _m; i++) {
        _free_beg[i] = _free_syms.size();
        _free_syms.emplace_back(_pattern[i]);

        for (uint64_t r = 0; r < _num_ranks; r++) {
            uint16_t c = _sub[i * _num_ranks + r];
            if (_unrank[r] == _pattern[i]) continue;
            if (is_free(i, r)) { _free_syms.emplace_back(_unrank[r]); continue; }
            if (c > _bound) continue;
            _min_error_cost[i] = std::min(_min_error_cost[i], c);
            _min_sub_cost[i] = std::min(_min_sub_cost[i], c);
            _max_error_cost[i] = std::max(_max_error_cost[i], c);
            if (!_sub_counts[i].any()) _all_errors_counted[i] = 0;
        }

        if (_ins[i] <= _bound) {
            _min_error_cost[i] = std::min(_min_error_cost[i], _ins[i]);
            _max_error_cost[i] = std::max(_max_error_cost[i], _ins[i]);
            if (!_ins_counts[i].any()) _all_errors_counted[i] = 0;
        }
    }

    _free_beg[_m] = _free_syms.size();
    _error_unit = 0;
    _max_errors = max_num_errors(0, _m, false);
    // the cheapest and the most expensive error
    uint16_t min_cost = apm_forbidden, max_cost = 0;

    for (uint64_t i = 0; i < _m; i++) {
        min_cost = std::min(min_cost, _min_error_cost[i]);
        max_cost = std::max(max_cost, _max_error_cost[i]);
    }

    for (uint64_t x = 1; x < _m; x++) {
        if (_del[x] > _bound) continue;
        min_cost = std::min(min_cost, _del[x]);
        max_cost = std::max(max_cost, max_del_cost(x));
    }

    // the errors are counted with weights if an error then counts more than 1 and the scheme for max_errors() errors suffices
    if (0 < min_cost && min_cost <= max_cost / 2 && _bound / min_cost <= _max_errors) _error_unit = min_cost;
}

inline uint16_t apm_costs_t::max_del_cost(uint64_t x) const
{
    if (_del_of_rank.empty()) return _del[x];
    uint16_t max_cost = 0;

    for (uint64_t r = 0; r < _num_ranks; r++) {
        const uint16_t cost = _del_of_rank[x * _num_ranks + r];
        if (cost <= _bound) max_cost = std::max(max_cost, cost);
    }

    return max_cost;
}

inline uint64_t apm_costs_t::max_errors(uint64_t beg, uint64_t end) const
{
    const uint64_t num_errors = max_num_errors(beg, end, false);
    if (_error_unit == 0 || num_errors == 0) return num_errors;
    uint16_t max_cost = 0; // the cost of the most expensive error in the range
    for (uint64_t i = beg; i < end; i++) max_cost = std::max(max_cost, _max_error_cost[i]);
    for (uint64_t x = beg + 1; x < end; x++) if (_del[x] <= _bound) max_cost = std::max(max_cost, max_del_cost(x));
    // at most num_errors operations, each with at most the largest weight, and at most the cost bound in total
    return std::min<uint64_t>(_bound / _error_unit, num_errors * error_weight(max_cost));
}

inline apm_errors_by_cost_t apm_costs_t::max_errors_by_cost(uint64_t beg, uint64_t end) const
{
    static thread_local std::vector<uint16_t> error_costs, sub_costs; // the costs of the cheapest error and substitution of each position
    error_costs.clear();
    sub_costs.clear();
    uint16_t del_min = apm_forbidden; // the cost of the cheapest deletion
    uint64_t open_min = _affine ? apm_forbidden : 0; // the smallest cost of opening a gap

    for (uint64_t x = std::max<uint64_t>(beg, 1); x <= std::min(end, _m - 1); x++) {
        if (_del[x] > _bound) continue;
        del_min = std::min(del_min, _del[x]);
        if (_affine) open_min = std::min<uint64_t>(open_min, _del_open[x]);
    }

    bool has_insertion = false; // whether an insertion in the range is within the cost bound

    for (uint64_t i = beg; i < end; i++) {
        // by_cost takes only the errors that are cheaper than a deletion
        if (_min_error_cost[i] <= _bound && _min_error_cost[i] < del_min) error_costs.emplace_back(_min_error_cost[i]);
        if (_min_sub_cost[i] <= _bound) sub_costs.emplace_back(_min_sub_cost[i]);
        has_insertion |= _ins[i] <= _bound;
    }

    // a gap of insertions with an insertion in the range can be opened at a position outside the range
    if (_affine && has_insertion) open_min = std::min<uint64_t>(open_min, _min_ins_open);

    std::sort(error_costs.begin(), error_costs.end());

    /* returns, for every cost b, the largest number of errors with a total cost of at most b: at most one error per position with
       the given costs (in increasing order), the cheapest ones first, and any number of deletions with the cost repeated_cost */
    auto by_cost = [&](const std::vector<uint16_t>& costs, uint16_t repeated_cost) {
        std::vector<uint16_t> result(uint64_t(_bound) + 1);
        uint64_t taken = 0, sum = 0; // the number and the total cost of the errors of the positions that are taken

        for (uint64_t b = 0; b <= _bound; b++) {
            while (taken < costs.size() && costs[taken] < repeated_cost && sum + costs[taken] <= b) sum += costs[taken++];
            uint64_t errors = taken;
            if (repeated_cost <= b - sum) errors += (b - sum) / repeated_cost;
            result[b] = uint16_t(std::min<uint64_t>(errors, apm_forbidden));
        }

        return result;
    };

    apm_errors_by_cost_t result;
    result.without_opening = by_cost(error_costs, del_min);
    // if a gap opens without a cost, the errors without an opening include the substitutions
    if (open_min == 0) { result.with_opening = result.without_opening; return result; }
    // without an insertion and a deletion, no gap is opened
    std::sort(sub_costs.begin(), sub_costs.end());
    result.with_opening = by_cost(sub_costs, apm_forbidden);

    for (uint64_t b = open_min; b <= _bound; b++) {
        result.with_opening[b] = std::max(result.with_opening[b], result.without_opening[b - open_min]);
    }

    return result;
}

inline uint64_t apm_costs_t::max_num_errors(uint64_t beg, uint64_t end, bool indels_only) const
{
    // returns the cost of the cheapest error at position i (of an insertion if indels_only)
    auto error_cost_at = [&](uint64_t i) -> uint16_t { return indels_only ? _ins[i] : _min_error_cost[i]; };
    uint16_t del_min = apm_forbidden; // the cost of the cheapest deletion at a boundary inside the range
    for (uint64_t x = beg + 1; x < end; x++) del_min = std::min(del_min, _del[x]);

    static thread_local std::vector<uint16_t> error_costs; // the costs of the errors of most_errors

    /* returns the largest number of errors with a total cost of at most max_cost, at most one per position (with the
       cost cost_at(i) at position i), taking the cheapest errors first; a deletion with cost repeated_cost can be
       repeated at a boundary */
    auto most_errors = [&](uint64_t max_cost, auto cost_at, uint16_t repeated_cost) {
        error_costs.clear();
        uint64_t errors = 0; // the number of the errors with cost 0 so far

        for (uint64_t i = beg; i < end; i++) {
            const uint16_t cost = cost_at(i);
            if (cost == 0) errors++;
            else if (cost <= max_cost && cost < repeated_cost) error_costs.emplace_back(cost);
        }

        // at most max_cost errors with a cost above 0 have a total cost of at most max_cost, so only the cheapest ones are sorted
        if (error_costs.size() > max_cost) {
            std::nth_element(error_costs.begin(), error_costs.begin() + max_cost, error_costs.end());
            error_costs.resize(max_cost);
        }

        std::sort(error_costs.begin(), error_costs.end());

        for (const uint16_t cost : error_costs) {
            if (cost > max_cost) break;
            max_cost -= cost;
            errors++;
        }

        return repeated_cost <= max_cost ? errors + max_cost / repeated_cost : errors;
    };

    // the restrictions of the numbers of errors of most_restricted_errors
    uint64_t max_subs = _m, max_inss = _m, max_dels = _bound, max_indels = _m + _bound, max_all = _m + _bound;
    static thread_local std::vector<std::pair<uint16_t, uint8_t>> errors_by_cost; // the errors of most_restricted_errors: cost, operation

    /* returns the largest number of errors with a total cost of at most max_cost and within the restrictions above, taking the
       cheapest errors first: a substitution and (with_indels) an insertion per position and (with_indels) any number of
       deletions */
    auto most_restricted_errors = [&](uint64_t max_cost, bool with_indels) {
        errors_by_cost.clear();

        for (uint64_t i = beg; i < end; i++) {
            if (!indels_only && _min_sub_cost[i] <= max_cost) errors_by_cost.emplace_back(_min_sub_cost[i], uint8_t(APM_SUB));
            if (with_indels && _ins[i] <= max_cost) errors_by_cost.emplace_back(_ins[i], uint8_t(APM_INS));
        }

        std::sort(errors_by_cost.begin(), errors_by_cost.end());
        uint64_t subs = 0, inss = 0, dels = 0, next = 0;
        auto fits_indel = [&] { return inss + dels < max_indels && subs + inss + dels < max_all; };

        while (true) {
            // the cheapest error at a position that fits
            while (next < errors_by_cost.size() && !(errors_by_cost[next].second == APM_SUB
                ? subs < max_subs && subs + inss + dels < max_all : inss < max_inss && fits_indel())) next++;
            const uint64_t cost = next < errors_by_cost.size() ? errors_by_cost[next].first : apm_forbidden;

            if (with_indels && 0 < del_min && del_min <= std::min(cost, max_cost) && dels < max_dels && fits_indel()) {
                max_cost -= del_min;
                dels++;
            } else if (cost <= max_cost) {
                max_cost -= cost;
                (errors_by_cost[next].second == APM_SUB ? subs : inss)++;
                next++;
            } else {
                break;
            }
        }

        return subs + inss + dels;
    };

    uint64_t by_cost;
    uint64_t open_min = 0; // the smallest cost of opening a gap that an alignment of P[beg, end) with an insertion or a deletion has
    const bool whole_pattern = beg == 0 && end == _m;

    if (whole_pattern) {
        // an alignment of P with an insertion or a deletion opens at least one gap
        open_min = _min_ins_open;
        for (uint64_t x = 1; x < _m; x++) if (_del[x] <= _bound) open_min = std::min<uint64_t>(open_min, _del_open[x]);
        by_cost = open_min <= _bound ? most_errors(_bound - open_min, error_cost_at, del_min) : 0;

        if (!indels_only) {
            auto sub_at = [&](uint64_t i) { return _min_sub_cost[i]; };
            by_cost = std::max(by_cost, most_errors(_bound, sub_at, apm_forbidden));
        }

    } else {
        by_cost = most_errors(_bound, error_cost_at, del_min);
    }

    if (by_cost == 0 || _num_counters == 0) return by_cost;

    for (uint64_t j = 0; j < _num_counters; j++) {
        if (!_counter_any_symbol[j] || _counter_beg[j] > beg || end > _counter_end[j]) continue;
        const uint8_t errors = _counter_ops[j] & (indels_only ? APM_INS | APM_DEL : APM_SUB | APM_INS | APM_DEL);
        if (errors == APM_SUB) max_subs = std::min(max_subs, _counter_max[j]);
        else if (errors == APM_INS) max_inss = std::min(max_inss, _counter_max[j]);
        else if (errors == APM_DEL) max_dels = std::min(max_dels, _counter_max[j]);
        else if (errors == (APM_INS | APM_DEL)) max_indels = std::min(max_indels, _counter_max[j]);
        else if (errors == (APM_SUB | APM_INS | APM_DEL)) max_all = std::min(max_all, _counter_max[j]);
    }

    uint64_t by_both = open_min <= _bound ? most_restricted_errors(_bound - open_min, true) : 0;
    if (whole_pattern && !indels_only) by_both = std::max(by_both, most_restricted_errors(_bound, false));
    by_cost = std::min(by_cost, by_both);
    if (by_cost == 0) return 0;

    /* with the counters: the number of positions in the range with an error that is not counted, plus the bounds of the
       counters that overlap the range (unbounded if a deletion inside the range is not counted) */
    uint64_t by_counters = 0;
    bool unbounded = false;

    for (uint64_t i = beg; i < end; i++) {
        if (error_cost_at(i) > _bound) continue;
        if (indels_only ? !_ins_counts[i].any() : !_all_errors_counted[i]) by_counters++;
    }

    for (uint64_t x = beg + 1; x < end; x++) unbounded |= _del[x] <= _bound && !_del_counts[x].any();

    for (uint64_t j = 0; j < _num_counters; j++) {
        uint8_t ops = indels_only ? APM_INS | APM_DEL : APM_SUB | APM_INS | APM_DEL;
        if (_counter_beg[j] < end && beg < _counter_end[j] && (_counter_ops[j] & ops)) by_counters += _counter_max[j];
    }

    return unbounded ? by_cost : std::min(by_cost, by_counters);
}

#endif // MOVE_R_MOVE_RB_APM_MODEL_COSTS_TPP
