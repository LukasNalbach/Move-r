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
 * @file edit_model.tpp
 * @brief the methods of apm_edit for queries with an error model
 */

#ifndef MOVE_R_MOVE_RB_APM_MODEL_EDIT_MODEL_TPP
#define MOVE_R_MOVE_RB_APM_MODEL_EDIT_MODEL_TPP

#include <move_rb/apm/edit.hpp>

template <typename idx_t, query_support_t query_support>
uint32_t apm_edit<idx_t, query_support>::ext_trie_child(uint32_t parent, uint8_t sym) const
{
    auto [it, added] = _ext_trie_child.try_emplace(ext_trie_key(parent, sym), uint32_t(_ext_trie_parent.size()));

    if (added) {
        _ext_trie_parent.emplace_back(parent);
        _ext_trie_symbol.emplace_back(sym);
    }

    return it->second;
}

template <typename idx_t, query_support_t query_support>
template <typename counters_t>
auto apm_edit<idx_t, query_support>::entry_of(string_map_t<counters_t>& map, const node_t& node, uint64_t err,
    uint16_t cost, bool& inserted, const counters_t& counters, const counters_t& min_counters) const
    -> model_entry_t<counters_t>&
{
    auto [b, e] = node.ctx.forward_sa_interval();
    string_key_t key{b, e, node.ctx.pattern_length()};
    auto it = map.find(key);
    inserted = it == map.end();
    if (!inserted) return it->second;
    node_t copy = node;
    commit_copy(copy);
    copy.ctx.set_errors(err);
    copy.set_match_len(0);
    model_entry_t<counters_t>& entry = map.emplace(key, model_entry_t<counters_t>{std::move(copy), cost}).first->second;
    entry.counters = counters;
    entry.min_counters = min_counters;
    return entry;
}

template <typename idx_t, query_support_t query_support>
template <typename counters_t>
uint64_t apm_edit<idx_t, query_support>::member_position(model_entry_t<counters_t>& entry, uint32_t ext, uint64_t hint) const
{
    const std::vector<model_member_t>& members = entry.members;
    if (hint < members.size() && members[hint].ext == ext) return hint;

    if (members.size() < min_indexed_members) {
        return std::find_if(members.begin(), members.end(), [&](const model_member_t& mem) { return mem.ext == ext; })
            - members.begin();
    }

    if (entry.members_id == 0) {
        entry.members_id = ++_num_indexed_lists;
        for (uint32_t x = 0; x < members.size(); x++) _member_positions.emplace(member_key(entry.members_id, members[x].ext), x);
    }

    auto it = _member_positions.find(member_key(entry.members_id, ext));
    return it == _member_positions.end() ? members.size() : it->second;
}

template <typename idx_t, query_support_t query_support>
template <typename counters_t>
uint64_t apm_edit<idx_t, query_support>::add_member(model_entry_t<counters_t>& entry, const model_member_t& mem, uint64_t hint) const
{
    std::vector<model_member_t>& members = entry.members;
    const uint64_t pos = member_position(entry, mem.ext, hint);

    if (pos == members.size()) {
        if (members.empty()) members.reserve(min_members_capacity);
        members.emplace_back(mem);
        if (entry.members_id != 0) _member_positions.emplace(member_key(entry.members_id, mem.ext), uint32_t(pos));
    } else {
        members[pos].err = std::min(members[pos].err, mem.err);
        members[pos].cost = std::min(members[pos].cost, mem.cost);
    }

    if (mem.err < entry.node.ctx.errors()) entry.node.ctx.set_errors(mem.err);
    entry.cost = std::min(entry.cost, mem.cost);
    return pos;
}

template <typename idx_t, query_support_t query_support>
template <typename counters_t>
void apm_edit<idx_t, query_support>::insert_or_lower(string_map_t<counters_t>& map, const node_t& node, uint64_t err,
    uint16_t cost, const counters_t& counters, const counters_t& min_counters) const
{
    bool inserted;
    model_entry_t<counters_t>& entry = entry_of(map, node, err, cost, inserted, counters, min_counters);
    if (inserted) return;

    if (!entry.members.empty()) {
        add_member(entry, model_member_t{0, uint16_t(err), cost});
        return;
    }

    if (err < entry.node.ctx.errors()) entry.node.ctx.set_errors(err);
    entry.min_counters = _params.costs->min_counters(entry.min_counters, min_counters);

    if (cost < entry.cost) {
        entry.cost = cost;
        entry.counters = counters;
    }
}

template <typename idx_t, query_support_t query_support>
template <typename counters_t>
void apm_edit<idx_t, query_support>::insert_members(string_map_t<counters_t>& map, const node_t& node,
    const std::vector<model_member_t>& members) const
{
    bool inserted;
    model_entry_t<counters_t>& entry = entry_of(map, node, members.front().err, members.front().cost, inserted);

    // an entry without members represents its own string; this string becomes the member with the empty extension
    if (!inserted && entry.members.empty()) {
        entry.members.reserve(min_members_capacity);
        entry.members.emplace_back(model_member_t{0, uint16_t(entry.node.ctx.errors()), entry.cost});
    }

    // the counters of the members are not kept
    entry.min_counters = {};

    uint64_t pos = 0; // the position in the entry after the previous member
    for (const model_member_t& mem : members) pos = add_member(entry, mem, pos) + 1;
}

template <typename idx_t, query_support_t query_support>
template <typename counters_t>
void apm_edit<idx_t, query_support>::narrow_to_members(string_map_t<counters_t>& map, direction_t dir) const
{
    string_map_t<counters_t> narrowed;
    clear_member_positions();
    std::vector<inp_t> exts; // the symbols of the extension of each member, in the order of the extension
    std::vector<model_member_t> members;

    for (auto& [key, entry] : map) {

        if (entry.members.empty()) {
            insert_or_lower(narrowed, entry.node, entry.node.ctx.errors(), entry.cost, entry.counters, entry.min_counters);
            continue;
        }

        exts.resize(entry.members.size());

        for (uint64_t y = 0; y < entry.members.size(); y++) {
            exts[y].clear();
            for (uint32_t x = entry.members[y].ext; x != 0; x = _ext_trie_parent[x]) exts[y].push_back(_ext_trie_symbol[x]);
            std::reverse(exts[y].begin(), exts[y].end());
        }

        // the length of the longest common prefix of the extensions
        uint64_t lcp = exts[0].size();

        for (uint64_t y = 1; y < entry.members.size(); y++) {
            lcp = std::mismatch(exts[y].begin(), exts[y].end(), exts[0].begin(), exts[0].begin() + lcp).first - exts[y].begin();
        }

        node_t node = entry.node;

        for (uint64_t x = 0; x < lcp; x++) {
            auto [ctx, ok] = node.ctx.extend(exts[0][x], dir);
            assert(ok); // the members occur
            node.ctx = ctx;
            node.set_last_piece(append_literal(node.last_piece_idx(), exts[0][x], dir));
        }

        members.clear();

        for (uint64_t y = 0; y < entry.members.size(); y++) {
            uint32_t ext = 0;
            for (uint64_t x = lcp; x < exts[y].size(); x++) ext = ext_trie_child(ext, exts[y][x]);
            members.emplace_back(model_member_t{ext, entry.members[y].err, entry.members[y].cost});
        }

        if (members.size() == 1 && members[0].ext == 0) insert_or_lower(narrowed, node, members[0].err, members[0].cost);
        else insert_members(narrowed, node, members);
    }

    map.swap(narrowed);
}

template <typename idx_t, query_support_t query_support>
template <cigar_mode_t mode, typename word_t>
void apm_edit<idx_t, query_support>::locate_at_text_ends_model(const inp_t& P, std::vector<inp_t>& windows, uint64_t first_idx,
    std::vector<aprx_occ_t<mode>>& occ) const
{
    const apm_costs_t& costs = *_params.costs;
    const uint64_t m = P.size(), k = costs.max_errors();
    const uint64_t n = _index.n - 1;
    if (m == 0 || n == 0) return;
    auto [left_beg, left, right] = text_end_windows(m, k);

    // adds the cheapest alignment of P against a prefix of a window W at position pos
    auto add = [&](uint64_t pos, const inp_t& W) {
        auto [cost, len] = costs.align_prefix(W);
        if (cost > costs.bound()) return;
        if constexpr (mode == CIGAR) occ.emplace_back(aprx_occ_t<CIGAR>{pos, len, cost, uint32_t(first_idx + windows.size())});
        else                         occ.emplace_back(aprx_occ_t<NO_CIGAR>{pos, len, cost});
        windows.emplace_back(W);
    };

    add(left_beg, left);

    /* the suffix of the last window against which P has an alignment with the fewest errors that does not end with a
       deletion: the reversed window is aligned against the reversed pattern, whose first symbol P[m - 1] is handled by
       the first column of the matrix (see edit_dist_anchored_prefix); a free symbol of P[i] is treated as equal to P[i] */
    inp_t P_rev(P.rbegin(), P.rend()), right_rev(right.rbegin(), right.rend());
    directional_substring<inp_t> P_rev_col(P_rev, 1, m - 1, RIGHT);
    static thread_local edit_distance_matrix<word_t> mat;

    mat.set_input(P_rev_col, _index.sigma, _index.forward_index().map_int(), [&](uint64_t pos, auto report_rank) {
        for (uint8_t c : costs.free_symbols(m - 1 - pos)) {
            uint8_t r = _index.forward_index().map_int()[c];
            if (r != 0) report_rank(r);
        }
    });

    const bool last_matches = !right.empty() && costs.is_free(m - 1, costs.rank(uint8_t(right.back())));
    auto [err, len] = edit_dist_anchored_prefix(mat, right_rev, m, k, last_matches);
    if (err <= k) add(n - len, inp_t(right.end() - len, right.end()));
}

template <typename idx_t, query_support_t query_support>
template <cigar_mode_t mode, typename report_fnc_t>
std::vector<cigar_t<uint8_t>> apm_edit<idx_t, query_support>::locate_model(const inp_t& P, const search_scheme_t& scheme,
    report_fnc_t& report) const
{
    const apm_costs_t& costs = *_params.costs;
    std::vector<cigar_t<uint8_t>> cigars;
    if (P.empty()) return cigars;
    const bool uniform = costs.uniform_cost() != 0 && costs.max_errors() > 0 && scheme.k == costs.max_errors();
    // the occurrences are reported by their ends if no error is possible at the last symbol of P, else by their starts
    // if none is possible at its first symbol (in both cases, uniform is false)
    const bool by_end = costs.exact_last(), by_start = !by_end && costs.exact_first();
    // the part of the string of a context that P is aligned against
    const apm_window_part_t part = by_end ? APM_WHOLE_WINDOW : APM_WINDOW_PREFIX;
    std::vector<node_t> nodes;

    if (uniform) {
        node_set_t found = search(P, scheme);
        nodes = std::move(found.contexts());
    } else {
        nodes = with_edit_distance_word(costs.max_errors(), [&]<typename word_t>() {
            return costs.with_counters([&]<typename counters_t>() { return search_model<word_t, counters_t>(P, scheme); });
        });
    }

    /* the cheapest valid alignment of P against a prefix of the text string of each context (against the whole string
       if by_end): [0..nodes.size()-1] aligned[x] is the cost and the length of the alignment for the string of
       nodes[x]; the strings are decoded one at a time in lexicographic order, which is the order of their suffix array
       intervals by starting position and then by length, and the cells of the previous string in their longest common
       prefix are reused */
    std::vector<std::pair<uint64_t, uint64_t>> aligned(nodes.size());
    {
        std::vector<uint32_t> order(nodes.size());
        std::iota(order.begin(), order.end(), 0);

        std::sort(order.begin(), order.end(), [&](uint32_t x, uint32_t y) {
            const uint64_t beg_x = std::get<0>(nodes[x].ctx.forward_sa_interval());
            const uint64_t beg_y = std::get<0>(nodes[y].ctx.forward_sa_interval());
            return beg_x != beg_y ? beg_x < beg_y : nodes[x].match_len() < nodes[y].match_len();
        });

        inp_t prev, cur;

        for (uint32_t x : order) {
            decode_matched_string(P, nodes[x].last_piece_idx(), cur);
            const uint64_t lcp = std::mismatch(cur.begin(), cur.end(), prev.begin(), prev.end()).first - cur.begin();
            aligned[x] = costs.align_reusing(cur, nullptr, lcp, part);
            std::swap(prev, cur);
        }
    }

    // the contexts with a valid alignment; in CIGAR mode, each with its index in nodes in place of a CIGAR index
    std::vector<context_ref_t<mode>> ctxts;

    for (uint64_t x = 0; x < nodes.size(); x++) {
        auto [cost, len] = aligned[x];
        if (cost > costs.bound()) continue;
        nodes[x].ctx.set_errors(cost);
        nodes[x].set_match_len(len);
        if constexpr (mode == CIGAR) ctxts.emplace_back(&nodes[x], uint32_t(x));
        else                         ctxts.emplace_back(&nodes[x]);
    }

    std::vector<aprx_occ_t<mode>> occ;
    auto collect = [&](const aprx_occ_t<mode>& o) { occ.emplace_back(o); };
    if (by_end) report_every_context<mode>(ctxts, collect);
    else        report_contexts<mode>(ctxts, collect);
    const uint64_t located = occ.size(); // the number of occurrences of the contexts (the ones at the text ends follow)
    std::vector<inp_t> windows; // the windows at the text ends with an occurrence (see locate_at_text_ends_model)

    if (uniform) {
        if constexpr (can_decode_text_ends) {
            with_edit_distance_word(costs.max_errors(), [&]<typename word_t>() {
                locate_at_text_ends_model<mode, word_t>(P, windows, nodes.size(), occ);
            });
        }
    }

    // by_end: the cheapest occurrence per end, sorted by position (select_cheapest_per_end)
    if (by_end) select_cheapest_per_end<mode>(occ);
    else ips2ra::sort(occ.begin(), occ.end(), key_of_pos {});

    // one occurrence per position, the cheapest (a position occurs twice only if it is also found at a text end)
    if (occ.size() > located) {
        uint64_t write_idx = 0;

        for (uint64_t x = 0; x < occ.size(); x++) {

            if (write_idx > 0 && occ[write_idx - 1].pos() == occ[x].pos()) {
                if (occ[x].err() < occ[write_idx - 1].err()) occ[write_idx - 1] = occ[x];
            } else {
                occ[write_idx++] = occ[x];
            }
        }

        occ.resize(write_idx);
    }

    /* by_start: report_contexts reported the cheapest occurrence per start. Otherwise, no valid alignment starting at p
       is cheaper than the occurrence located at p, so the occurrences kept by select_covering_occurrences cover all
       valid alignments, unless contexts were dropped */
    if (!by_end && !by_start) {
        if (uniform || costs.prunes()) filter_edit_distance_occurrences<mode>(occ, costs.max_errors());
        else select_covering_occurrences<mode>(occ, 2 * costs.max_errors() + 1);
    }

    if constexpr (mode == CIGAR) {
        /* [0..nodes.size() + windows.size() - 1] cigar_idx[x] is the index in cigars of the CIGAR of the string of
           nodes[x] (x < nodes.size()) or of the window x - nodes.size(), or no_cigar */
        std::vector<uint32_t> cigar_idx(nodes.size() + windows.size(), no_cigar);
        inp_t M;

        for (const aprx_occ_t<CIGAR>& o : occ) {
            uint32_t& cig = cigar_idx[o.cig_idx];

            if (cig == no_cigar) {
                const uint64_t x = o.cig_idx;

                if (x < nodes.size()) {
                    decode_matched_string(P, nodes[x].last_piece_idx(), M);
                    costs.align_reusing(M, &cigars.emplace_back(), 0, part);
                } else {
                    costs.align_prefix(windows[x - nodes.size()], &cigars.emplace_back());
                }

                cig = uint32_t(cigars.size() - 1);
            }

            report({o.pos(), o.len(), o.err(), cig});
        }
    } else {
        for (const aprx_occ_t<NO_CIGAR>& o : occ) report({o.pos(), o.len(), o.err()});
    }

    return cigars;
}

template <typename idx_t, query_support_t query_support>
template <typename matrix_word_t, typename counters_t>
auto apm_edit<idx_t, query_support>::search_model(const inp_t& P, const search_scheme_t& scheme) const -> std::vector<node_t>
{
    const apm_costs_t& costs = *_params.costs;
    const uint64_t m = P.size();
    if (!fits_search_scheme(m, scheme)) throw std::invalid_argument(too_short_for_scheme("the pattern", m, scheme));
    _piece_owner = this; _matched_pieces.clear(); _free_pieces.clear();
    _max_diagonal_shift = costs.max_errors();
    _ext_trie_parent.assign(1, 0); // extension 0: the empty extension
    _ext_trie_symbol.assign(1, 0);
    _ext_trie_child.clear();

    apm_model_plan<idx_t, query_support> plan(_index, P, scheme, _params);
    const auto& partition = plan.partition();
    const search_scheme_t& plan_scheme = plan.scheme();
    const uint64_t p = plan_scheme.p;

    std::vector<directional_substring<inp_t>> parts;
    parts.reserve(p);
    for (uint64_t part = 0; part < p; part++) parts.emplace_back(P, partition.beg(part), partition.end(part) - 1);

    // the matrices of the parts: [0..2p-1] matrices[2i] is the matrix of part i read to the right, matrices[2i + 1] read to the left
    std::vector<edit_distance_matrix<matrix_word_t>> matrices(2 * p);

    // the contexts found by the searches, the contexts reached after the previous step and after the current step
    string_map_t<counters_t> result, step_contexts, next_step_contexts;
    std::vector<model_entry_t<counters_t>*> order;
    part_buffers_t<counters_t> buffers;

    /* the dynamic program over the costs, if apm_costs_t::bounds_costs(), or with counters if every lower bound of the
       searches is 0; it discards the cells in which a counter exceeds its bound for every alignment; if
       apm_costs_t::prunes(), cells are also discarded by their costs in the last step and in the steps that collect
       members (see process_part) */
    bool no_lower_bounds = true;
    for (const search_t& S : plan_scheme.S) for (const search_step_t& step : S) no_lower_bounds &= step.k_min == 0;
    apm_cost_band<counters_t> cost_band;
    apm_cost_band<counters_t>* band = costs.bounds_costs() || (costs.num_counters() > 0 && no_lower_bounds) ? &cost_band : nullptr;
    const bool prune = band != nullptr && costs.prunes();

    for (const search_t& S : plan_scheme.S) {
        const std::vector<direction_t> dirs = apm_step_directions(S);
        for (uint64_t p_idx = 0; p_idx < p; p_idx++) parts[S[p_idx].part].set_direction(dirs[p_idx]);

        node_t root { search_context_t<query_support>(_index) };
        root.ctx.set_errors(0);
        uint64_t p_idx = 0;

        // a first part without errors and free symbols starts at its search context
        if (_params.start_at_part_contexts && S[0].k_max == 0 && partition.has_context(S[0].part)) {
            if (!partition.occurs(S[0].part)) continue;
            const auto& part = parts[S[0].part];
            root.ctx = partition.context(S[0].part);
            root.ctx.set_errors(0);
            for (uint64_t i = 0; i < part.size(); i++) append_pattern_symbol(root, part.pos(i), part.direction());
            p_idx = 1;
        }

        step_contexts.clear();
        insert_or_lower(step_contexts, root, 0, 0);
        direction_t member_dir = NO_DIR;

        for (; p_idx < p && !step_contexts.empty(); p_idx++) {
            const auto& part = parts[S[p_idx].part];
            auto& matrix = matrices[2 * S[p_idx].part + (dirs[p_idx] == LEFT ? 1 : 0)];
            if (!matrix.is_initialized()) set_matrix_input(matrix, part);
            next_step_contexts.clear();
            clear_member_positions();

            // outer: the part is at the end of P in the direction of the step, so no later step extends the string there
            bool outer = dirs[p_idx] == LEFT ? partition.beg(S[p_idx].part) == 0 : partition.end(S[p_idx].part) == m;
            const bool collect_as_members = outer && p_idx + 1 < p;
            if (collect_as_members) member_dir = dirs[p_idx];

            // the contexts in increasing order of their lengths; a longer context reached by the search from a context
            // at most depth symbols after it is continued in that search (see process_part)
            order.clear();
            for (auto& entry : step_contexts) order.emplace_back(&entry.second);

            std::sort(order.begin(), order.end(), [](const model_entry_t<counters_t>* x, const model_entry_t<counters_t>* y) {
                return x->node.ctx.pattern_length() < y->node.ctx.pattern_length();
            });

            /* depth: at most the length difference of the contexts, such that depth + k_max columns left of the main
               diagonal fit into the band of the matrix (see edit_distance_matrix::init) */
            const uint64_t depth = std::min<uint64_t>(
                2 * edit_distance_matrix<matrix_word_t>::max_supported_errors - S[p_idx].k_max,
                order.back()->node.ctx.pattern_length() - order.front()->node.ctx.pattern_length());

            for (model_entry_t<counters_t>* entry : order) {
                if (entry->covered) continue;
                process_part<matrix_word_t, counters_t>(*entry, part, partition.beg(S[p_idx].part),
                    partition.end(S[p_idx].part), dirs[p_idx], outer, collect_as_members,
                    prune && (p_idx + 1 == p || (collect_as_members && costs.num_counters() == 0)),
                    S[p_idx].k_min, S[p_idx].k_max, matrix, band, step_contexts, depth, next_step_contexts, buffers);
            }

            if (collect_as_members) narrow_to_members(next_step_contexts, member_dir);
            step_contexts.swap(next_step_contexts);
        }

        if (p_idx < p) continue;

        // the contexts of the last step and of their members
        inp_t ext;

        for (auto& [key, entry] : step_contexts) {

            if (entry.members.empty()) {
                insert_or_lower(result, entry.node, entry.node.ctx.errors(), entry.cost);
                continue;
            }

            for (const model_member_t& mem : entry.members) {
                // the symbols of the extension of the member, from the last one to the first one
                ext.clear();
                for (uint32_t x = mem.ext; x != 0; x = _ext_trie_parent[x]) ext.push_back(_ext_trie_symbol[x]);
                node_t node = entry.node;
                bool found = true;

                for (uint64_t x = ext.size(); x-- > 0 && found;) {
                    auto [ctx, ok] = node.ctx.extend(ext[x], member_dir);
                    found = ok;
                    node.ctx = ctx;
                    node.set_last_piece(append_literal(node.last_piece_idx(), ext[x], member_dir));
                }

                if (found) insert_or_lower(result, node, mem.err, mem.cost);
            }
        }
    }

    std::vector<node_t> nodes;
    nodes.reserve(result.size());
    for (auto& entry : result) nodes.emplace_back(std::move(entry.second.node));
    return nodes;
}

template <typename idx_t, query_support_t query_support>
template <typename matrix_word_t, typename counters_t>
void apm_edit<idx_t, query_support>::process_part(const model_entry_t<counters_t>& entry,
    const directional_substring<inp_t>& part, uint64_t beg, uint64_t end, direction_t dir, bool outer,
    bool collect_as_members, bool prune, uint64_t k_min, uint64_t k_max, edit_distance_matrix<matrix_word_t>& matrix,
    apm_cost_band<counters_t>* band, string_map_t<counters_t>& step_contexts, uint64_t depth,
    string_map_t<counters_t>& target, part_buffers_t<counters_t>& buffers) const
{
    const apm_costs_t& costs = *_params.costs;
    const uint64_t err_in = entry.node.ctx.errors(); // the error count of the context of entry
    std::vector<node_t>& stack = buffers.stack;
    std::vector<std::vector<path_member_t>>& member_lists = buffers.member_lists;
    std::vector<uint32_t>& stack_member_list = buffers.stack_member_list;
    std::vector<uint8_t>& stack_restarted = buffers.stack_restarted;
    std::vector<model_member_t>& cell_members = buffers.cell_members;
    assert(stack.empty() && stack_member_list.empty() && stack_restarted.empty() && buffers.path_costs.empty());
    buffers.num_member_lists = 0;
    node_t start = entry.node;
    start.set_match_len(0);

    // the list of a path that represents only the string of its node (with the error count and the cost of its cell)
    static constexpr uint32_t no_list = std::numeric_limits<uint32_t>::max();

    // appends the members of an entry to a list, relative to the cell in which their alignments start
    auto append_members = [&](const model_entry_t<counters_t>& members_entry, std::vector<path_member_t>& list) {
        const uint16_t err = members_entry.node.ctx.errors(), cost = members_entry.cost;
        if (members_entry.members.empty()) list.emplace_back(path_member_t{0, 0, 0});

        for (const model_member_t& mem : members_entry.members) {
            list.emplace_back(path_member_t{mem.ext, uint16_t(mem.err - err), uint16_t(mem.cost - cost)});
        }
    };

    // the index of the list of members of entry, or no_list if it has no members
    uint32_t root_list = no_list;

    if (!entry.members.empty()) {
        root_list = buffers.add_member_list();
        append_members(entry, member_lists[root_list]);
    }

    /* inserts the alignments that end in a cell of a path with error count err, cost cost and counters counters: of the
       string of node if list is no_list, else of the members of the list */
    auto insert_cell = [&](const node_t& node, uint32_t list, uint64_t err, uint64_t cost, const counters_t& counters,
        const counters_t& min_counters
    ) {
        auto valid = [&](uint64_t e, uint64_t c) {
            return k_min <= e && e <= k_max && c <= costs.bound();
        };

        if (list == no_list) {
            if (valid(err, band != nullptr ? cost : 0)) insert_or_lower(target, node, err, cost, counters, min_counters);
            return;
        }

        cell_members.clear();

        for (const path_member_t& mem : member_lists[list]) {
            const uint64_t mem_err = err + mem.err_offset, mem_cost = cost + mem.cost_offset;
            if (!valid(mem_err, band != nullptr ? mem_cost : 0)) continue;
            cell_members.emplace_back(model_member_t{mem.ext, uint16_t(mem_err), uint16_t(mem_cost)});
        }

        if (!cell_members.empty()) insert_members(target, node, cell_members);
    };

    /* no further error: the part is matched by free symbols only (never by the separator of the sequences), each with
       the cost of its substitution (the bounds on the cost and on the counters are checked only with the dynamic program
       over the costs) */

    if (err_in == k_max) {
        // without members, the error count stays below the lower bound of the step
        if (err_in < k_min && root_list == no_list) return;

        // an extension by a free symbol with the cost and the counters of its path (see model_entry_t)
        struct free_extension_t {
            search_context_t<query_support> ctx;
            uint16_t cost;
            counters_t counters;
            counters_t min_counters;
        };

        // the current node with the cost and the counters of its path; a node with one extension is continued with it
        // (see apm_dfs_children)
        node_t node = std::move(start);
        uint16_t cost = entry.cost;
        counters_t counters = entry.counters;
        counters_t min_counters = entry.min_counters;
        bool has_node = true;
        std::vector<uint16_t>& path_costs = buffers.path_costs;
        std::vector<counters_t>& path_counters = buffers.path_counters;
        std::vector<counters_t>& path_min_counters = buffers.path_min_counters;

        auto push = [&](free_extension_t&& ext) {
            stack.emplace_back(child_of(node, ext.ctx));
            path_costs.emplace_back(ext.cost);
            path_counters.emplace_back(ext.counters);
            path_min_counters.emplace_back(ext.min_counters);
        };

        while (has_node || !stack.empty()) {

            if (!has_node) {
                node = std::move(stack.back());
                cost = path_costs.back();
                counters = path_counters.back();
                min_counters = path_min_counters.back();
                stack.pop_back();
                path_costs.pop_back();
                path_counters.pop_back();
                path_min_counters.pop_back();
            }

            has_node = false;
            if (node.match_len() > 0) append_last_symbol(node, part, dir);

            if (node.match_len() == part.size()) {
                insert_cell(node, root_list, err_in, cost, counters, min_counters);
                continue;
            }

            uint64_t pos = part.pos(node.match_len());
            apm_dfs_children<free_extension_t> children;

            for (uint8_t c : costs.free_symbols(pos)) {
                if (this->is_separator(c)) continue;
                uint64_t r = costs.rank(c);
                const bool is_match = costs.matches(pos, r);
                uint64_t next_cost = cost + (is_match ? 0 : costs.sub(pos, r));
                const counters_t increment = is_match ? counters_t {} : costs.sub_count<counters_t>(pos, r);
                if (band != nullptr && (next_cost > costs.bound() || costs.exceeds(min_counters + increment))) continue;
                auto [next_ctx, ok] = node.ctx.extend(c, dir);
                if (!ok) continue;
                children.add(free_extension_t{next_ctx, uint16_t(std::min<uint64_t>(next_cost, apm_forbidden)),
                    costs.add_counters(counters, increment), costs.add_counters(min_counters, increment)}, push);
            }

            if (!children.has_one()) continue;
            free_extension_t& ext = children.only();
            node.ctx = std::move(ext.ctx);
            descend(node);
            cost = ext.cost;
            counters = ext.counters;
            min_counters = ext.min_counters;
            has_node = true;
        }

        return;
    }

    /* the first column starts with err_in; with depth > 0, the band contains depth + k_max columns left of the main
       diagonal, so that the matrices can be restarted at a context of the step at most depth rows below (see
       edit_distance_matrix::add_alignment_start) */
    const uint16_t first_dist = err_in;
    matrix.init(k_max, {&first_dist, 1}, depth > 0 ? depth + k_max : 0);
    if (band != nullptr) band->init(costs, beg, end, dir, entry.cost, entry.counters, entry.min_counters, matrix.num_rows(), depth);

    // the cost of the cell of a row in which the whole part is aligned (0 if the costs are not computed)
    auto final_cost = [&](uint64_t row) -> uint16_t { return band != nullptr ? band->final_cost(row) : 0; };

    // the context of the step that equals a context reached in a row in [1..depth], or nullptr
    auto context_of_step = [&](const node_t& node, uint64_t row) -> model_entry_t<counters_t>* {
        if (row > depth) return nullptr;
        auto [b, e] = node.ctx.forward_sa_interval();
        auto it = step_contexts.find(string_key_t{b, e, node.ctx.pattern_length()});
        return it == step_contexts.end() ? nullptr : &it->second;
    };

    /* with collect_as_members: the first row of the final column, the context of the path in it, and the extensions of
       the path after it: [0..num_rows-1] path_ext[row] is the extension (see _ext_trie_parent) of the path from the
       first row of the final column to row */
    const uint64_t first_final_row = std::max<int64_t>(0,
        int64_t(matrix.num_rows()) - int64_t(matrix.last_col_size()));
    node_t first_final_node = start;
    std::vector<uint32_t>& path_ext = buffers.path_ext;
    path_ext.assign(matrix.num_rows(), 0);

    /* with prune: [0..num_rows-1] best_cost[row] is the cost of the cheapest inserted cell of the final column on the
       path up to row (apm_forbidden if there is none), best_row[row] its row */
    const uint64_t max_shift = 2 * costs.max_errors() + 1; // the largest distance of a covering occurrence (see locate_model)
    std::vector<uint16_t>& best_cost = buffers.best_cost;
    std::vector<uint64_t>& best_row = buffers.best_row;
    best_cost.assign(matrix.num_rows(), apm_forbidden);
    best_row.assign(matrix.num_rows(), 0);
    const uint16_t slack = costs.prune_slack();

    // whether an inserted cell above row on its path covers the cell of row with cost cost (see prune)
    auto is_covered = [&](uint64_t row, uint16_t cost) {
        return best_cost[row] != apm_forbidden && best_cost[row] + slack <= cost
            && (dir == RIGHT || row - best_row[row] <= max_shift);
    };

    // whether cells on the path of a node with a list of members and the restart flag restarted are discarded (see prune)
    auto path_prunes = [&](uint32_t list, bool restarted) {
        return prune && list == no_list && !(restarted && costs.is_affine());
    };

    // inserts the alignments that end in the cell of a row in which the whole part is aligned
    auto insert_final = [&](const node_t& node, uint32_t list, bool restarted, uint64_t row) {
        const uint64_t err = matrix(row, part.size());
        const uint16_t cost = final_cost(row);
        const counters_t counters = band != nullptr ? band->final_counters(row) : counters_t {};
        const counters_t min_counters = band != nullptr ? band->final_min_counters(row) : counters_t {};
        if (cost == apm_forbidden || (path_prunes(list, restarted) && is_covered(row, cost))) return;

        // a cell with the empty string (all of P inserted) is no occurrence and covers no cell
        if (path_prunes(list, restarted) && k_min <= err && err <= k_max && !costs.exceeds(counters)
            && node.ctx.pattern_length() > 0) {
            best_cost[row] = cost;
            best_row[row] = row;
        }

        if (!collect_as_members) { insert_cell(node, list, err, cost, counters, min_counters); return; }
        assert(list == no_list);
        if (k_min > err || err > k_max) return;
        cell_members.assign(1, model_member_t{path_ext[row], uint16_t(err), cost});
        insert_members(target, first_final_node, cell_members);
    };

    // whether no deeper cell of the final column on the path can be inserted (see prune)
    auto is_pruned = [&](uint64_t row, uint32_t list, bool restarted) {
        return path_prunes(list, restarted) && row >= depth && best_cost[row] != apm_forbidden
            && best_cost[row] + slack <= band->min_partial_cost(row)
            && (dir == RIGHT || matrix.num_rows() - 1 - best_row[row] <= max_shift);
    };

    if (matrix.is_in_final_column(0)) insert_final(start, root_list, false, 0);

    // the current node with the list of members and the restart flag of its path; a node with one extension is
    // continued with it (see extend_node)
    node_t node = std::move(start);
    uint32_t list = root_list;
    bool restarted = false;

    auto push = [&](node_t&& child) {
        stack.emplace_back(std::move(child));
        stack_member_list.emplace_back(list);
        stack_restarted.emplace_back(restarted);
    };

    bool has_node = extend_node(node, dir, push);

    while (has_node || !stack.empty()) {

        if (!has_node) {
            node = std::move(stack.back());
            list = stack_member_list.back();
            restarted = stack_restarted.back();
            stack.pop_back();
            stack_member_list.pop_back();
            stack_restarted.pop_back();
        }

        has_node = false;
        append_last_symbol(node, part, dir);
        uint64_t row = node.match_len();
        if (row >= matrix.num_rows()) continue;
        uint8_t sym = node.ctx.last_added_symbol();

        if (collect_as_members && row == first_final_row) first_final_node = node;
        if (collect_as_members && row > first_final_row) path_ext[row] = ext_trie_child(path_ext[row - 1], sym);
        best_cost[row] = best_cost[row - 1];
        best_row[row] = best_row[row - 1];

        /* if the node is a context of the step whose error count puts its cells of this row into the band (see
           edit_distance_matrix::add_alignment_start), the matrices are restarted with it, and its members are added to
           the members of the path */
        model_entry_t<counters_t>* step_ctx = context_of_step(node, row);
        const uint64_t step_err = step_ctx != nullptr ? step_ctx->node.ctx.errors() : k_max + 1;
        const bool restart = step_err <= k_max && step_err + row >= err_in;
        bool alive = matrix.compute_row(row, sym);
        if (restart) alive = matrix.add_alignment_start(row, step_err);

        if (band != nullptr && (alive || restart)) {
            bool alive_band = band->compute_row(row, sym);
            if (restart) alive_band = band->restart(row, step_ctx->cost, step_ctx->counters, step_ctx->min_counters);
            alive &= alive_band;
        }

        if (restart) {
            step_ctx->covered = true;
            restarted = true;

            if (list != no_list || !step_ctx->members.empty()) {
                const uint32_t joined = buffers.add_member_list();
                if (list == no_list) member_lists[joined].emplace_back(path_member_t{0, 0, 0});
                else member_lists[joined] = member_lists[list];
                append_members(*step_ctx, member_lists[joined]);
                list = joined;
            }
        }

        bool terminal = !alive;

        if (!terminal && matrix.is_in_final_column(row)) {
            insert_final(node, list, restarted, row);

            /* the path ends at a pruned cell, or if only deletions remain (see
               edit_distance_matrix::only_vertical_gaps_left), except at an outer part, with the dynamic program over
               the costs (a longer text string can have a cheaper alignment than the matrix shows) and at a context of
               the step (it may be continued in a longer one) */
            terminal = (!outer && band == nullptr && step_ctx == nullptr && matrix.only_vertical_gaps_left(row))
                || is_pruned(row, list, restarted);
        }

        if (!terminal && row + 1 < matrix.num_rows()) has_node = extend_node(node, dir, push);
    }
}

#endif // MOVE_R_MOVE_RB_APM_MODEL_EDIT_MODEL_TPP
