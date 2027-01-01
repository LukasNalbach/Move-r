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
 * @file hamming_search.tpp
 * @brief the methods of apm_hamming for queries with an error model
 */

#ifndef MOVE_R_MOVE_RB_APM_MODEL_HAMMING_SEARCH_TPP
#define MOVE_R_MOVE_RB_APM_MODEL_HAMMING_SEARCH_TPP

#include <move_rb/apm/hamming.hpp>

template <typename idx_t>
template <query_support_t query_support>
auto apm_hamming<idx_t>::search_model(const inp_t& P, const search_scheme_t& scheme) const
    -> search_context_set_t<query_support>
{
    return _params.costs->with_counters([&]<typename counters_t>() {
        return search_model_counted<query_support, counters_t>(P, scheme);
    });
}

template <typename idx_t>
template <query_support_t query_support, typename counters_t>
auto apm_hamming<idx_t>::search_model_counted(const inp_t& P, const search_scheme_t& scheme) const
    -> search_context_set_t<query_support>
{
    const apm_costs_t& costs = *_params.costs;
    uint64_t m = P.size();
    search_context_set_t<query_support> result;
    const search_context_t<query_support> empty_ctx(_index);
    if (m == 0) { result.insert(0, empty_ctx); return result; }
    if (!fits_search_scheme(m, scheme)) throw std::invalid_argument(too_short_for_scheme("the pattern", m, scheme));

    // an entry of the stack of the depth-first search
    struct model_state_t {
        search_context_t<query_support> ctx;
        counters_t counters; // the packed counters of the path of this state (see apm_costs_t)
        uint32_t position_idx; // index in positions of the next position to match
        uint32_t added_pos; // the position at which the symbol added with this state differs from P, or no_mismatch (CIGAR mode)
        uint16_t cost; // the cost of the path of this state
        uint16_t num_errors; // the number of errors that the search counts on the path of this state (see apm_costs_t::error_weight)
        uint16_t num_path_mismatches; // the number of positions on the path of this state that differ from P (CIGAR mode)
        uint8_t added_sym; // the text symbol at added_pos (CIGAR mode)
    };

    const bool scores = costs.scores();
    _tracks_path = _computes_cigars || scores;
    if (_tracks_path) _path_mismatches.clear();
    if constexpr (query_support == LOCATE) if (_computes_cigars) _cigars.clear();

    apm_model_plan<idx_t, query_support> plan(_index, P, scheme, _params);
    const auto& partition = plan.partition();
    const uint64_t p = plan.scheme().p;

    for (const search_t& S : plan.scheme().S) {
        std::vector<search_position_t> positions = search_positions(S, partition, m);
        std::vector<model_state_t> stack;
        stack.reserve(m);
        auto push = [&](model_state_t&& child) { stack.emplace_back(std::move(child)); };
        uint64_t len_first_part = partition.length(S[0].part);

        // a first part without errors and free symbols starts at its search context
        if (_params.start_at_part_contexts && S[0].k_max == 0 && partition.has_context(S[0].part) && len_first_part < m) {
            if (!partition.occurs(S[0].part)) continue;
            stack.emplace_back(model_state_t{partition.context(S[0].part), counters_t {},
                uint32_t(len_first_part), uint32_t(no_mismatch), 0, 0, 0, 0});
        } else {
            stack.emplace_back(model_state_t{empty_ctx, counters_t {}, 0, uint32_t(no_mismatch), 0, 0, 0, 0});
        }

        while (!stack.empty()) {
            model_state_t st = std::move(stack.back());
            stack.pop_back();

            // a state with one child is continued with this child (see apm_dfs_children)
            while (true) {
                if (_tracks_path) {
                    _path_mismatches.resize(st.num_path_mismatches - (st.added_pos != no_mismatch ? 1 : 0));
                    if (st.added_pos != no_mismatch) _path_mismatches.emplace_back(st.added_pos, st.added_sym);
                }

                const search_position_t& cur = positions[st.position_idx];
                uint64_t next_position_idx = st.position_idx + 1;
                uint64_t next_step = next_position_idx == m ? p : positions[next_position_idx].step;
                uint64_t next_k_min = next_step == p ? 0 : S[next_step].k_min;
                bool part_ends = next_step != cur.step;
                apm_dfs_children<model_state_t> children;

                // adds the child of the state for the extension next_ctx, whose last added symbol is the text symbol at cur.pos
                auto add_child = [&](search_context_t<query_support>& next_ctx) {
                    uint8_t sym = next_ctx.last_added_symbol();
                    uint64_t r = costs.rank(sym);
                    uint16_t cost = st.cost;
                    counters_t counters = st.counters;
                    uint64_t num_errors = 0; // the number of errors that the substitution counts (see apm_costs_t::error_weight)

                    if (!costs.matches(cur.pos, r)) {
                        uint16_t sub_cost = costs.sub(cur.pos, r);
                        if (sub_cost > costs.bound() - cost) return;
                        cost += sub_cost;
                        counters += costs.sub_count<counters_t>(cur.pos, r);
                        if (costs.exceeds(counters)) return;
                        if (sub_cost >= costs.tau()) num_errors = costs.error_weight(sub_cost);
                    }

                    uint64_t next_num_errors = st.num_errors + num_errors;
                    if (next_num_errors > S[cur.step].k_max || (part_ends && next_num_errors < S[cur.step].k_min)) return;
                    bool differs = !costs.matches(cur.pos, r);

                    if (next_step == p) {
                        next_ctx.set_errors(cost);
                        if (_tracks_path && differs) _path_mismatches.emplace_back(cur.pos, sym);
                        if (!scores || costs.fits_min_score(_path_mismatches)) add_result<query_support>(result, next_ctx, m);
                        if (_tracks_path && differs) _path_mismatches.pop_back();
                    } else if (next_k_min <= next_num_errors + cur.num_remaining * costs.max_error_weight()) {
                        children.add(model_state_t{next_ctx, counters, uint32_t(next_position_idx),
                            uint32_t(differs ? cur.pos : no_mismatch), cost, uint16_t(next_num_errors),
                            uint16_t(st.num_path_mismatches + (differs ? 1 : 0)), differs ? sym : uint8_t(0)}, push);
                    }

                };

                // P[cur.pos] can be an error within the bounds of the step and the cost bound: extend with every symbol; else
                // with its free symbols only (never with the separator of the sequences)
                if (costs.min_sub_cost(cur.pos) <= costs.bound() - st.cost
                    && st.num_errors + costs.error_weight(costs.min_sub_cost(cur.pos)) <= S[cur.step].k_max
                    && next_k_min <= st.num_errors + (1 + cur.num_remaining) * costs.max_error_weight()) {
                    auto ext_ctx = st.ctx.extend_phase();
                    ext_ctx.template prepare_extend_all<NO_TERM>(cur.dir);

                    while (ext_ctx.can_extend()) {
                        if (next_is_separator(ext_ctx)) { ext_ctx.extend_next(); continue; }
                        auto next_ctx = ext_ctx.extend_next();
                        add_child(next_ctx);
                    }
                } else {
                    for (uint8_t c : costs.free_symbols(cur.pos)) {
                        auto [next_ctx, ok] = this->extend_with_match(st.ctx, c, cur.dir);
                        if (ok) add_child(next_ctx);
                    }
                }

                if (!children.has_one()) break;
                st = std::move(children.only());
            }
        }
    }

    return result;
}

#endif // MOVE_R_MOVE_RB_APM_MODEL_HAMMING_SEARCH_TPP
