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
 * @file plan.tpp
 * @brief estimating the number of strings that a search extends and planning a query with an error model
 *        (apm_search_estimate, apm_model_plan), and the methods of apm_costs_t that use the estimate
 */

#ifndef MOVE_R_MOVE_RB_APM_MODEL_PLAN_TPP
#define MOVE_R_MOVE_RB_APM_MODEL_PLAN_TPP

#include <cmath>

#include <move_rb/apm/model/plan.hpp>

template <typename idx_t>
std::pair<double, double> apm_text_size(const idx_t& index)
{
    using context_t = typename idx_t::template apm_context_t<COUNT>;
    const double length = double(context_t(index).num_occ());
    if constexpr (requires { index.forward_index().num_bwt_runs(); }) return {length, double(index.forward_index().num_bwt_runs())};
    return {length, length};
}

template <typename idx_t>
apm_text_statistics_t apm_text_statistics(const idx_t& index, const apm_costs_t& costs)
{
    using context_t = typename idx_t::template apm_context_t<COUNT>;
    apm_text_statistics_t result;
    context_t root(index);
    std::tie(result.length, result.num_strings) = apm_text_size(index);
    result.weight.resize(costs.num_ranks());
    double equal = 0;

    for (uint64_t r = 0; r < costs.num_ranks(); r++) {
        auto [context, occurs] = root.extend(costs.unrank(r), RIGHT);
        result.weight[r] = occurs ? double(context.num_occ()) / result.length : 0;
        equal += result.weight[r] * result.weight[r];
    }

    result.num_symbols = 1 / equal;
    for (double& weight : result.weight) weight *= result.num_symbols;
    return result;
}

inline double apm_free_probability(const apm_costs_t& costs, const apm_text_statistics_t& text, uint64_t i)
{
    double result = 0;
    for (uint64_t r = 0; r < costs.num_ranks(); r++) if (costs.is_free(i, r)) result += text.weight[r] / text.num_symbols;
    return result;
}

inline std::vector<uint64_t> apm_part_bounds(const apm_costs_t& costs, const apm_text_statistics_t& text, uint64_t p, uint64_t beg,
    uint64_t end)
{
    end = std::min<uint64_t>(end, costs.length());
    const uint64_t m = end - beg;
    std::vector<double> weight(m + 1, 0); // [0..m] weight[i] = the weight of P[beg, beg + i)
    // the logarithm of the probability that two random symbols are equal (0 without the statistics of the text)
    const double log_equal = text.num_symbols > 0 ? -std::log(text.num_symbols) : 0;

    for (uint64_t i = 0; i < m; i++) {
        double position_weight = 1;

        // in a text with one distinct symbol, every position has the weight 1
        if (costs.has_free(beg + i) && log_equal < 0) {
            position_weight = std::clamp(std::log(apm_free_probability(costs, text, beg + i)) / log_equal, 0.0, 1.0);
        }

        weight[i + 1] = weight[i] + position_weight;
    }

    std::vector<uint64_t> bounds(p + 1, beg);

    // part i ends at the last position up to which the weight is at most i / p of the weight of the range; each part contains at
    // least one symbol
    for (uint64_t i = 1; i < p; i++) {
        const double target = weight[m] * double(i) / double(p);
        const uint64_t bound = std::upper_bound(weight.begin(), weight.end(), target) - weight.begin() - 1;
        bounds[i] = std::clamp<uint64_t>(beg + bound, bounds[i - 1] + 1, end - (p - i));
    }

    bounds[p] = end;
    return bounds;
}

inline apm_search_estimate::apm_search_estimate(const apm_costs_t& costs, const apm_text_statistics_t& text)
    : _costs(costs), _text(text)
{
    const uint64_t m = costs.length();
    std::optional<uint16_t> error_cost; // the cost of the errors seen so far, if they have the same cost
    bool same_cost = true;

    auto add = [&](uint16_t cost, bool is_error) {
        if (cost > costs.bound()) return;
        same_cost &= is_error ? !error_cost || *error_cost == cost : cost == 0;
        if (is_error) error_cost = cost;
    };

    for (uint64_t i = 0; i < m; i++) {
        for (uint64_t r = 0; r < costs.num_ranks(); r++) if (!costs.matches(i, r)) add(costs.sub(i, r), !costs.is_free(i, r));
        add(costs.ins(i), true);
        if (i > 0) add(costs.del(i), true);
    }

    if (!same_cost) _num_levels = std::min<uint64_t>(uint64_t(costs.bound()) + 1, max_cost_levels);
    _counts_indels = 0 < costs.max_indels() && costs.max_indels() < costs.max_errors();
    // a position has at most one group per rank, and at most one per number of errors and cost level
    _symbols.reserve(m * std::min<uint64_t>(costs.num_ranks(), 2 * _num_levels));
    _symbols_beg.reserve(m + 1);
    _symbols_beg.assign(1, 0);

    for (uint64_t i = 0; i < m; i++) {
        for (uint64_t r = 0; r < costs.num_ranks(); r++) {
            const uint16_t cost = costs.matches(i, r) ? 0 : costs.sub(i, r);
            if (cost > costs.bound()) continue;
            const uint64_t errors = costs.is_free(i, r) ? 0 : costs.error_weight(cost), level = _num_levels == 1 ? 0 : level_of(cost);
            auto it = std::find_if(_symbols.begin() + _symbols_beg.back(), _symbols.end(), [&](const symbols_t& s) {
                return s.errors == errors && s.level == level;
            });
            if (it == _symbols.end()) _symbols.emplace_back(symbols_t{text.weight[r], errors, level});
            else it->weight += text.weight[r];
        }
        _symbols_beg.emplace_back(_symbols.size());
    }
}

inline double apm_search_estimate::num_strings(std::span<const part_t> parts, double first_occ, double limit) const
{
    // the states: the number of errors, the number of insertions and deletions, and the cost level
    static thread_local std::vector<double> strings, next; // the number of strings of each state, before and after a position
    const uint64_t max_indels = _counts_indels ? _costs.max_indels() : 0;
    uint64_t max_errors = 0;
    for (const part_t& part : parts) max_errors = std::max(max_errors, part.max_errors);
    const uint64_t error_size = (max_indels + 1) * _num_levels; // the state (e, g, c) has the index e * error_size + g * _num_levels + c
    strings.assign((max_errors + 1) * error_size, 0);
    strings[0] = 1;

    // adds factor * from[x] to to[x] for the cost levels x of one number of errors and indels
    auto add = [&](const std::vector<double>& from, uint64_t source, uint64_t target, uint64_t level, double factor) {
        #pragma omp simd
        for (uint64_t c = 0; c < _num_levels - level; c++) next[target + level + c] += factor * from[source + c];
    };

    // a first part that matches one string without errors starts at its context
    bool starts_at_context = parts[0].max_errors == 0;
    for (uint64_t x = parts[0].beg; x < parts[0].end; x++) starts_at_context &= !_costs.has_free(x);
    double occurring = _text.num_strings; // the expected number of distinct strings of the text that are equal to a string
    double result = 0;
    uint64_t end = parts[0].end; // the end of the last position that the parts so far cover

    for (uint64_t y = 0; y < parts.size(); y++) {
        const part_t& part = parts[y];
        // the first part is read in the direction of the second one (see apm_step_directions)
        const bool reads_right = y == 0 ? parts.size() == 1 || parts[1].beg >= end : part.beg >= end;
        double num = 1; // the number of strings after the last position

        for (uint64_t z = 0; z < part.end - part.beg; z++) {
            occurring /= _text.num_symbols;
            if (y == 0 && starts_at_context) continue;
            const uint64_t i = reads_right ? part.beg + z : part.end - 1 - z;
            const std::span<const symbols_t> symbols(_symbols.data() + _symbols_beg[i], _symbols_beg[i + 1] - _symbols_beg[i]);
            const bool can_insert = _costs.ins(i) <= _costs.bound(), can_delete = i > 0 && _costs.del(i) <= _costs.bound();
            const uint64_t ins_level = _num_levels == 1 || !can_insert ? 0 : level_of(_costs.ins(i));
            const uint64_t del_level = _num_levels == 1 || !can_delete ? 0 : level_of(_costs.del(i));
            const uint64_t indel = _counts_indels ? 1 : 0;
            // the numbers of errors of the insertion and of the deletion (see apm_costs_t::error_weight)
            const uint64_t ins_errors = can_insert ? _costs.error_weight(_costs.ins(i)) : 0;
            const uint64_t del_errors = can_delete ? _costs.error_weight(_costs.del(i)) : 0;
            next.assign(strings.size(), 0);

            for (uint64_t e = 0; e <= part.max_errors; e++) {
                for (uint64_t g = 0; g <= max_indels; g++) {
                    const uint64_t state = e * error_size + g * _num_levels;

                    for (const symbols_t& s : symbols) {
                        if (e + s.errors <= part.max_errors) add(strings, state, state + s.errors * error_size, s.level, s.weight);
                    }

                    if (g + indel > max_indels) continue;
                    const uint64_t next_state = state + indel * _num_levels; // the state after an insertion or a deletion without errors

                    if (can_insert && e + ins_errors <= part.max_errors) {
                        add(strings, state, next_state + ins_errors * error_size, ins_level, 1);
                    }

                    if (can_delete && e + del_errors <= part.max_errors) {
                        add(next, state, next_state + del_errors * error_size, del_level, _text.num_symbols);
                    }
                }
            }

            num = 0;
            #pragma omp simd reduction(+ : num)
            for (uint64_t x = 0; x < (part.max_errors + 1) * error_size; x++) num += next[x];
            strings.swap(next);
            const double expected = num * std::min(1.0, occurring);
            result += expected;
            if (expected < min_strings || result > limit) return result;
        }

        // the occurrences of the strings of the first part
        if (y == 0 && first_occ >= 0) occurring = _text.num_strings * first_occ / (_text.length * std::max(num, 1.0));
        end = std::max(end, part.end);
    }

    return result;
}

inline double apm_search_estimate::num_strings(const search_scheme_t& scheme, std::span<const uint64_t> bounds, double limit) const
{
    std::vector<part_t> parts;
    double result = 0;

    for (const search_t& S : scheme.S) {
        parts.clear();
        for (const search_step_t& step : S) parts.emplace_back(part_t{bounds[step.part], bounds[step.part + 1], step.k_max});
        result += num_strings(parts, -1, limit - result);
        if (result > limit) break;
    }

    return result;
}

inline std::vector<uint64_t> apm_search_estimate::moved_part_bounds(const search_scheme_t& scheme, std::vector<uint64_t> bounds,
    double max_steps) const
{
    const uint64_t m = _costs.length();
    const uint64_t num_states = (scheme.k + 1) * (_counts_indels ? _costs.max_indels() + 1 : 1) * _num_levels;
    const double steps_per_estimate = double(scheme.S.size() * m * num_states);
    // with fewer estimates than positions, no bound is compared with every other position of it
    if (steps_per_estimate * double(m) > max_steps) return bounds;
    double best = num_strings(scheme, bounds, std::numeric_limits<double>::infinity());
    bool improved = true;

    while (improved) {
        improved = false;

        for (uint64_t i = 1; i < scheme.p; i++) {
            uint64_t best_bound = bounds[i];

            for (uint64_t bound = bounds[i - 1] + 1; bound < bounds[i + 1]; bound++) {
                max_steps -= steps_per_estimate;
                if (max_steps < 0) { bounds[i] = best_bound; return bounds; }
                bounds[i] = bound;
                const double estimate = num_strings(scheme, bounds, best);
                if (estimate < best) { best = estimate; best_bound = bound; improved = true; }
            }

            bounds[i] = best_bound;
        }
    }

    return bounds;
}

template <typename idx_t, query_support_t query_support>
apm_model_plan<idx_t, query_support>::apm_model_plan(const idx_t& index, const inp_t& P, const search_scheme_t& scheme,
    const apm_params_t& params)
{
    const apm_costs_t& costs = *params.costs;
    const uint64_t m = P.size();

    if (scheme.k < costs.max_errors()) {
        throw std::invalid_argument("the search scheme has fewer errors than the largest number of errors of the error model");
    }

    const bool has_free = costs.has_free();
    const search_scheme_t exact; // the scheme for a range in which no error is possible: the exact search of one part

    // a range P[beg, end) in which fewer errors are possible than in P (a core), and the scheme for this number of errors
    struct core_t {
        uint64_t beg;
        uint64_t end;
        const search_scheme_t* scheme;
    };

    std::vector<core_t> cores;
    const auto anchor = costs.anchor();
    if (anchor.first < anchor.second && params.anchored_search) cores.emplace_back(core_t{anchor.first, anchor.second, &exact});

    // adds the range [beg, end), extended by the adjacent positions at which no error is possible, to cores if fewer errors are
    // possible in it than in P and it has a scheme
    auto add_core = [&](uint64_t beg, uint64_t end) {
        if (beg >= end) return;
        while (beg > 0 && !costs.can_err(beg - 1) && costs.del(beg) > costs.bound()) beg--;
        while (end < m && !costs.can_err(end) && costs.del(end) > costs.bound()) end++;
        if (std::ranges::any_of(cores, [&](const core_t& core) { return core.beg == beg && core.end == end; })) return;
        const uint64_t errors = costs.max_errors(beg, end);
        if (errors >= costs.max_errors()) return;
        const search_scheme_t* core = errors == 0 ? &exact : errors < params.core_schemes.size() ? params.core_schemes[errors] : nullptr;
        if (core != nullptr && core->k >= errors && fits_search_scheme(end - beg, *core)) cores.emplace_back(core_t{beg, end, core});
    };

    for (uint64_t j = 0; j < costs.num_counters() && !params.core_schemes.empty(); j++) {
        const auto [beg, end] = costs.counter_range(j);
        add_core(beg, end);
        add_core(0, beg);
        add_core(end, m);
    }

    // the statistics of the text: those of the model (see apm_costs_t::set_text), or computed for this pattern
    apm_text_statistics_t computed;
    const apm_text_statistics_t* stored = costs.text_of(index);
    if (stored == nullptr && (has_free || !cores.empty())) computed = apm_text_statistics(index, costs);
    const apm_text_statistics_t& text = stored != nullptr ? *stored : computed;
    _partition.emplace(index, P, has_free ? apm_part_bounds(costs, text, scheme.p) : equal_part_bounds(m, scheme.p), params);
    _scheme = restricted_searches(scheme, costs);
    _scheme_bounds = _partition->bounds();

    // whether consecutive positions with free symbols other than their own match at least as many strings as the searches of the
    // scheme read positions
    bool has_run = false;
    double num_matched = 1; // the number of strings that the positions of this kind that end at the current position match

    for (uint64_t i = 0; i < m && has_free && !has_run; i++) {
        // the free symbols with which a search extends a context
        const uint64_t num_free = std::ranges::count_if(costs.free_symbols(i), [&](uint8_t sym) {
            const uint64_t r = costs.rank(sym);
            return r < costs.num_ranks() && text.weight[r] > 0 && !is_sequence_separator(index, sym);
        });

        num_matched = num_free > 1 ? num_matched * double(num_free) : 1;
        has_run = num_matched >= double(m * scheme.S.size());
    }

    if (cores.empty() && !has_run) return;
    const apm_search_estimate estimate(costs, text);
    std::vector<part_t> parts;

    // returns the expected number of strings that the searches over a partition extend, or a number above the limit
    auto num_strings = [&](const partition_t& partition, const search_scheme_t& searches, double limit) {
        double result = 0;

        for (const search_t& S : searches.S) {
            parts.clear();
            for (const search_step_t& step : S) parts.emplace_back(part_t{partition.beg(step.part), partition.end(step.part), step.k_max});
            const std::optional<uint64_t> first_occ = partition.num_occ(S[0].part);
            result += estimate.num_strings(parts, first_occ ? double(*first_occ) : -1, limit - result);
            if (result > limit) break;
        }

        return result;
    };

    // the cores are estimated first: they have fewer searches than the scheme
    double core_expected = std::numeric_limits<double>::infinity(); // the smallest estimate of a core
    std::optional<partition_t> core_partition; // the partition and the searches of the core with this estimate
    search_scheme_t core_searches;

    for (const core_t& core : cores) {
        // the parts: those of alternative 1 before the core (the last one ends at the core), the parts of the core, and those of
        // alternative 1 after the core
        std::vector<uint64_t> bounds;
        for (const uint64_t bound : _scheme_bounds) if (bound < core.beg) bounds.emplace_back(bound);
        const uint64_t first = bounds.size(); // the index of the first part of the core
        const std::vector<uint64_t> core_bounds = has_free ? apm_part_bounds(costs, text, core.scheme->p, core.beg, core.end)
            : equal_part_bounds(core.end - core.beg, core.scheme->p);
        for (const uint64_t bound : core_bounds) bounds.emplace_back(has_free ? bound : core.beg + bound);
        for (const uint64_t bound : _scheme_bounds) if (bound > core.end) bounds.emplace_back(bound);
        const uint64_t after = first + core.scheme->p; // the index of the first part after the core
        const bool after_first = m - core.end >= core.beg;
        search_scheme_t searches;
        searches.k = scheme.k;
        searches.p = bounds.size() - 1;
        searches.edit_lower_bounds = core.scheme == &exact || core.scheme->edit_lower_bounds;
        searches.S.clear();

        for (const search_t& S : core.scheme->S) {
            search_t search;
            for (search_step_t step : S) { step.part += first; search.emplace_back(step); }
            const uint16_t k_min = search.back().k_min;
            auto add_step = [&](uint64_t part) {
                search.emplace_back(search_step_t{.part = uint32_t(part), .k_min = k_min, .k_max = uint16_t(scheme.k)});
            };

            // the parts outside the core from the core outwards, first on the side with more positions
            if (after_first) for (uint64_t part = after; part < searches.p; part++) add_step(part);
            for (uint64_t part = first; part-- > 0;) add_step(part);
            if (!after_first) for (uint64_t part = after; part < searches.p; part++) add_step(part);
            searches.S.emplace_back(std::move(search));
        }

        partition_t partition(index, P, std::move(bounds), params);
        searches = restricted_searches(searches, costs);
        const double expected = num_strings(partition, searches, core_expected);

        if (expected < core_expected) {
            core_expected = expected;
            core_partition.emplace(std::move(partition));
            core_searches = std::move(searches);
        }
    }

    // the searches of the scheme, estimated up to the estimate of the best core
    double expected = num_strings(*_partition, _scheme, core_expected);

    if (has_run) {
        std::vector<uint64_t> moved = estimate.moved_part_bounds(scheme, _scheme_bounds,
            std::min(expected, core_expected) * max_steps_per_string);

        if (moved != _scheme_bounds) {
            partition_t partition(index, P, std::move(moved), params);
            const double moved_expected = num_strings(partition, _scheme, expected);

            if (moved_expected < expected) {
                expected = moved_expected;
                _partition.emplace(std::move(partition));
                _scheme_bounds = _partition->bounds();
            }
        }
    }

    if (core_expected < expected) {
        _partition.emplace(std::move(*core_partition));
        _scheme = std::move(core_searches);
    }
}

template <typename idx_t, query_support_t query_support>
search_scheme_t apm_model_plan<idx_t, query_support>::restricted_searches(const search_scheme_t& scheme, const apm_costs_t& costs)
{
    search_scheme_t result = scheme;
    for (search_t& S : result.S) for (search_step_t& step : S) step.k_max = uint16_t(std::min<uint64_t>(step.k_max, costs.max_errors()));

    std::erase_if(result.S, [](const search_t& S) {
        return std::ranges::any_of(S, [](const search_step_t& step) { return step.k_min > step.k_max; });
    });

    // the lower bounds need the numbers of errors of the alignments that replace other ones
    if (costs.metric() == EDIT_DISTANCE && !costs.is_uniform(scheme.k) && !costs.has_exact_labels()) {
        for (search_t& S : result.S) for (search_step_t& step : S) step.k_min = 0;
    }

    return result;
}

template <typename idx_t>
void apm_costs_t::set_text(const idx_t& index)
{
    if (text_of(index) == nullptr) _text = apm_text_statistics(index, *this);
}

template <typename idx_t>
const apm_text_statistics_t* apm_costs_t::text_of(const idx_t& index) const
{
    const auto [length, num_strings] = apm_text_size(index);
    return !_text.weight.empty() && _text.length == length && _text.num_strings == num_strings ? &_text : nullptr;
}

template <typename idx_t, typename scheme_fnc_t>
void apm_costs_t::choose_tau(const idx_t& index, scheme_fnc_t scheme_of)
{
    if (_tau_given || _uniform_cost != 0) return;
    static thread_local std::vector<uint16_t> costs; // the distinct costs above 0 of the substitutions, in increasing order
    costs.clear();
    bool has_free_cost = false; // whether a substitution has cost 0

    for (uint64_t x = 0; x < _sub.size(); x++) {
        has_free_cost |= _sub[x] == 0 && !_matches[x];
        if (_sub[x] == 0 || _sub[x] > _bound) continue;
        const auto it = std::lower_bound(costs.begin(), costs.end(), _sub[x]);
        if (it == costs.end() || *it != _sub[x]) costs.insert(it, _sub[x]);
    }

    if (costs.size() < 2 && !has_free_cost) return;
    set_text(index);
    const apm_text_statistics_t& text = _text;
    double best = std::numeric_limits<double>::infinity(); // the smallest estimate so far
    uint16_t best_tau = _tau; // the threshold that is chosen so far
    const uint64_t most_errors = _max_errors; // the largest number of errors with the threshold 1
    // returns whether a scheme has enough errors for the current threshold and the pattern is long enough for it
    auto fits_scheme = [&](const search_scheme_t& scheme) { return scheme.k >= _max_errors && fits_search_scheme(_m, scheme); };
    bool fits = fits_scheme(scheme_of(most_errors)); // whether the scheme of best_tau fits

    /* the estimate of the search that starts with the anchor (see apm_model_plan) is the first limit: this search reads the anchor
       and the positions around it with every threshold */
    if (const auto [beg, end] = anchor(); beg < end) {
        using part_t = apm_search_estimate::part_t;
        const typename idx_t::inp_t anchor_symbols(_pattern.begin() + beg, _pattern.begin() + end);
        const apm_partition<idx_t, COUNT> anchor_part(index, anchor_symbols, 1, apm_params_t {});
        // the anchor, then the side with more positions, then the other side
        std::vector<part_t> parts { part_t{beg, end, 0} };
        const bool after_first = _m - end >= beg;
        if (end < _m && after_first) parts.emplace_back(part_t{end, _m, most_errors});
        if (beg > 0) parts.emplace_back(part_t{0, beg, most_errors});
        if (end < _m && !after_first) parts.emplace_back(part_t{end, _m, most_errors});
        best = apm_search_estimate(*this, text).num_strings(parts, double(*anchor_part.num_occ(0)), best);
    }

    // chooses a threshold if its scheme fits and the searches of the scheme are expected to extend fewer strings than the smallest
    // estimate so far (see apm_search_estimate), or if the scheme of the threshold that is chosen so far does not fit
    auto consider = [&](uint16_t tau) {
        if (tau != _tau) set_tau(tau);
        const search_scheme_t& scheme = scheme_of(_max_errors);
        if (!fits_scheme(scheme)) return;
        const double expected = apm_search_estimate(*this, text).num_strings(scheme, apm_part_bounds(*this, text, scheme.p), best);
        if (expected < best || !fits) { best = std::min(best, expected); best_tau = tau; fits = true; }
    };

    /* the thresholds: 0 if a substitution has cost 0, then 1, then for the numbers of errors most_errors / 2, most_errors / 4,
       ..., 1 the smallest threshold with at most this number of errors */
    if (has_free_cost) consider(0);
    consider(1);

    for (uint64_t shift = 1; costs.size() >= 2 && shift < uint64_t(std::bit_width(most_errors)); shift++) {
        // the threshold after costs[x] is the smallest one
        uint64_t beg = 0, end = costs.size() - 1;

        while (beg < end) {
            const uint64_t x = beg + (end - beg) / 2;
            set_tau(costs[x] + 1);
            if (_max_errors <= most_errors >> shift) end = x;
            else beg = x + 1;
        }

        if (beg + 1 == costs.size()) continue; // no substitution counts as an error
        consider(costs[beg] + 1);
    }

    // without a scheme that fits, the other thresholds are tried
    for (uint64_t x = 0; x + 1 < costs.size() && !fits; x++) consider(costs[x] + 1);
    if (_tau != best_tau) set_tau(best_tau);
}

#endif // MOVE_R_MOVE_RB_APM_MODEL_PLAN_TPP
