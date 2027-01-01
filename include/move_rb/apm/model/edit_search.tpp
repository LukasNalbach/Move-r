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
 * @file edit_search.tpp
 * @brief the methods of apm_edit for queries with an error model
 */

#ifndef MOVE_R_MOVE_RB_APM_MODEL_EDIT_SEARCH_TPP
#define MOVE_R_MOVE_RB_APM_MODEL_EDIT_SEARCH_TPP

#include <move_rb/apm/edit.hpp>

template <typename idx_t, query_support_t query_support>
void apm_edit<idx_t, query_support>::select_strings_model(const inp_t& P, const search_scheme_t& scheme, strings_t& strings) const
{
    const apm_costs_t& costs = *_params.costs;

    const std::vector<node_t> nodes = with_edit_distance_word(costs.max_errors(), [&]<typename word_t>() {
        auto search = [&]<typename counters_t>() { return search_model<word_t, counters_t>(P, scheme); };
        return costs.num_counters() == 0 ? search.template operator()<apm_no_counters>() : costs.with_counters(search);
    });

    require_storable_string_indices(nodes.size());
    // the occurrences are reported by their ends if no error is possible at the last symbol of P, else by their starts if none is possible
    // at its first symbol
    const bool by_end = costs.exact_last(), by_start = !by_end && costs.exact_first();

    if (costs.has_exact_labels()) {
        inp_t text;

        for (const node_t& node : nodes) {
            if (node.occ_len() == 0) continue; // the empty string is no occurrence
            decode_matched_string(P, node.last_piece_idx(), text);
            strings.add(node.ctx, text, node.outer_left, node.occ_len(), node.ctx.errors());
        }
    } else {
        add_aligned_strings(nodes, P, by_end ? APM_WHOLE_WINDOW : APM_WINDOW_PREFIX, strings);
    }

    /* for each valid alignment, a string with an occurrence of at most its cost is found: if the occurrences are reported by their ends or
       their starts, one with the same end or start, else one that starts at most max_shift positions away */
    const uint64_t max_shift = by_end || by_start ? 0 : max_end_shift(costs, LEFT);
    const uint64_t max_dist = by_end || by_start ? std::numeric_limits<uint64_t>::max() : 2 * costs.max_errors() + 1 - max_shift;
    strings.select(by_end ? APM_SAME_END : by_start ? APM_SAME_START : APM_OVERLAP, max_dist, max_shift);
}

template <typename idx_t, query_support_t query_support>
void apm_edit<idx_t, query_support>::add_aligned_strings(const std::vector<node_t>& nodes, const inp_t& P, apm_window_part_t part,
    strings_t& strings) const
{
    const apm_costs_t& costs = *_params.costs;
    std::vector<uint32_t> order(nodes.size());
    std::iota(order.begin(), order.end(), 0);

    // in lexicographic order, which is the order of the suffix array intervals by starting position and then by length
    std::sort(order.begin(), order.end(), [&](uint32_t x, uint32_t y) {
        const uint64_t beg_x = std::get<0>(nodes[x].ctx.forward_sa_interval());
        const uint64_t beg_y = std::get<0>(nodes[y].ctx.forward_sa_interval());
        return beg_x != beg_y ? beg_x < beg_y : nodes[x].ctx.pattern_length() < nodes[y].ctx.pattern_length();
    });

    inp_t previous, text;

    for (uint32_t x : order) {
        decode_matched_string(P, nodes[x].last_piece_idx(), text);
        // the cells of the previous string in the longest common prefix are reused
        const uint64_t lcp = std::ranges::mismatch(text, previous).in1 - text.begin();
        const auto [cost, len] = costs.align_reusing(text, nullptr, lcp, part);
        if (cost <= costs.bound()) strings.add(nodes[x].ctx, text, 0, len, cost);
        std::swap(previous, text);
    }
}

template <typename idx_t, query_support_t query_support>
template <typename counters_t>
void apm_edit<idx_t, query_support>::insert_labels(labeled_contexts_t<counters_t>& contexts, const node_t& node,
    std::span<const apm_label_t<counters_t>> labels, const apm_label_band<counters_t>& band) const
{
    if (labels.empty()) return;
    std::vector<apm_label_t<counters_t>>& all = contexts.labels;
    const uint64_t beg = all.size();
    const string_key_t key = node.occ_key();
    labeled_context_t* context = contexts.contexts.find(key);

    if (context == nullptr) {
        all.insert(all.end(), labels.begin(), labels.end());
        node_t copy = with_committed_copy(node);
        copy.set_match_len(0);
        contexts.contexts.insert(key, labeled_context_t {std::move(copy), beg, all.size()});
        return;
    }

    // the labels of the context, followed by the inserted ones that they do not dominate
    for (uint64_t x = context->labels_beg; x < context->labels_end; x++) { const auto label = all[x]; all.emplace_back(label); }
    for (const auto& label : labels) band.add_undominated(all, beg, label);
    context->labels_beg = beg;
    context->labels_end = all.size();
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

    /* a search has no lower bounds from the step on that reaches the first symbol of P if text strings with other positions replace each
       other there (see moves_position). A scheme with all of its lower bounds in these steps is mirrored: its mirror has them in the
       steps from the one on that reaches the last symbol of P */
    std::optional<search_scheme_t> mirror;

    if (moves_position(costs, LEFT) && has_lower_bounds_from(scheme, 0) && !has_lower_bounds_from(scheme, scheme.p - 1)) {
        mirror = mirrored_scheme(scheme);
    }

    apm_model_plan<idx_t, query_support> plan(_index, P, mirror ? *mirror : scheme, _params);
    const auto& partition = plan.partition();
    const uint64_t p = plan.scheme().p;

    std::vector<directional_substring<inp_t>> parts;
    parts.reserve(p);
    for (uint64_t part = 0; part < p; part++) parts.emplace_back(P, partition.beg(part), partition.end(part) - 1);

    node_set_t result; // the contexts found by the searches
    // the contexts reached after the previous step and after the current step, and the buffers of the steps; the memory is kept for the
    // next query of the thread
    static thread_local labeled_contexts_t<counters_t> step_contexts, next_step_contexts;
    static thread_local std::vector<labeled_context_t*> order;
    static thread_local labeled_path_t<counters_t> path;
    static thread_local apm_label_band<counters_t> band;
    // the operations on the parts: [0..2p-1] operations[2i] are those on part i read to the right, operations[2i + 1] read to the left;
    // they are set with the matrix of the part
    static thread_local std::vector<apm_part_operations_t<counters_t>> operations;
    if (operations.size() < 2 * p) operations.resize(2 * p);
    // the matrices of the parts: [0..2p-1] matrices[2i] is the matrix of part i read to the right, matrices[2i + 1] read to the left
    std::vector<edit_distance_matrix<matrix_word_t>> matrices(2 * p);

    for (const search_t& S : plan.scheme().S) {
        const std::vector<direction_t> dirs = apm_step_directions(S);
        for (uint64_t p_idx = 0; p_idx < p; p_idx++) parts[S[p_idx].part].set_direction(dirs[p_idx]);

        node_t root { search_context_t<query_support>(_index) };
        apm_label_t<counters_t> label = band.empty_label(costs);
        uint64_t p_idx = 0;

        // a first part without errors and free symbols starts at its search context
        if (_params.start_at_part_contexts && S[0].k_max == 0 && partition.has_context(S[0].part)) {
            if (!partition.occurs(S[0].part)) continue;
            const auto& part = parts[S[0].part];
            root.ctx = partition.context(S[0].part);
            for (uint64_t i = 0; i < part.size(); i++) append_pattern_symbol(root, part.pos(i), part.direction());
            label = band.matched_label();
            p_idx = 1;
        }

        step_contexts.clear();
        insert_labels<counters_t>(step_contexts, root, {&label, 1}, band);
        // whether the steps have lower bounds: not from the step on at whose end alignments are replaced by alignments of text strings
        // with other positions (see moves_position)
        bool has_lower_bounds = true;

        for (; p_idx < p && step_contexts.contexts.size() > 0; p_idx++) {
            const uint64_t part = S[p_idx].part;
            const uint64_t part_dir = 2 * part + (dirs[p_idx] == LEFT ? 1 : 0);
            auto& matrix = matrices[part_dir];
            auto& ops = operations[part_dir];

            if (!matrix.is_initialized()) {
                set_matrix_input(matrix, parts[part]);
                ops.set(costs, partition.beg(part), partition.end(part), dirs[p_idx]);
            }

            band.set_part(costs, ops, p_idx == 0 ? APM_FIRST_PART : APM_LATER_PART, S[p_idx].k_max);
            next_step_contexts.clear();

            // the contexts in increasing order of their lengths; a longer context reached by the search from a shorter one is
            // continued in that search (see extend_by_part)
            order.clear();
            for (labeled_context_t& context : step_contexts.contexts) order.emplace_back(&context);

            std::sort(order.begin(), order.end(), [](const labeled_context_t* x, const labeled_context_t* y) {
                return x->node.ctx.pattern_length() < y->node.ctx.pattern_length();
            });

            const uint64_t max_length = order.back()->node.ctx.pattern_length();
            const bool outer = dirs[p_idx] == LEFT ? partition.beg(part) == 0 : partition.end(part) == m;
            const uint64_t max_shift = !outer ? 0 : max_end_shift(costs, dirs[p_idx]);
            has_lower_bounds &= !(outer && moves_position(costs, dirs[p_idx]));
            // a step at whose end alignments replace each other at an end of P has no lower bound either: an alignment with fewer
            // errors replaces other ones there
            const uint64_t k_min = has_lower_bounds && max_shift == 0 ? S[p_idx].k_min : 0;
            /* the lower bounds of the alignments that replace other ones at the end of the part (see min_replacing_errors_t): none
               with search_scheme_t::edit_lower_bounds. Else, the deletions after the part are counted in the next step in the
               direction of this step, so an alignment of a shorter text string is within the lower bounds of the steps before that
               step. Of a gap of insertions after the part, which has at most max_indels() insertions, at least n are counted up to
               a step up to which n positions after the part are read in this direction, or all of them */
            const bool replaces_below_bounds = plan.scheme().edit_lower_bounds || !has_lower_bounds;
            min_replacing_errors_t min_replacing {replaces_below_bounds ? 0 : k_min, replaces_below_bounds ? 0 : k_min};
            uint64_t num_after = 0; // the number of positions after the part that are read in the direction of this step

            for (uint64_t x = p_idx + 1; x < p && !replaces_below_bounds; x++) {
                if (dirs[x] == dirs[p_idx]) num_after += partition.length(S[x].part);
                if (num_after >= costs.max_indels()) break;
                if (num_after == 0) min_replacing.shorter = std::max<uint64_t>(min_replacing.shorter, S[x].k_min);
                if (S[x].k_min > num_after) min_replacing.longer = std::max<uint64_t>(min_replacing.longer, S[x].k_min - num_after);
            }

            // depth + k_max columns left of the main diagonal fit into the band of the matrix (see edit_distance_matrix::init)
            const uint64_t max_depth = 2 * edit_distance_matrix<matrix_word_t>::max_supported_errors - S[p_idx].k_max;

            for (labeled_context_t* context : order) {
                if (context->covered) continue;
                const uint64_t depth = std::min(max_depth, max_length - context->node.ctx.pattern_length());
                extend_by_part<matrix_word_t, counters_t>(*context, parts[part], dirs[p_idx], k_min, min_replacing, S[p_idx].k_max,
                    max_shift, depth, step_contexts, next_step_contexts, matrix, band, path);
            }

            step_contexts.swap(next_step_contexts);
            // the strings found by all searches are selected together (see select_strings_model)
            if (max_shift > 0 && p_idx + 1 < p) select_at_end(step_contexts, P, dirs[p_idx], max_shift, band);
        }

        if (p_idx < p) continue;

        for (labeled_context_t& context : step_contexts.contexts) {
            uint16_t cost = apm_forbidden; // the smallest cost of an alignment
            for (const auto& label : step_contexts.labels_of(context)) cost = std::min(cost, label.cost);
            const string_key_t key = context.node.occ_key();
            node_t* node = result.find(key);
            context.node.ctx.set_errors(node == nullptr ? cost : std::min<uint16_t>(cost, node->ctx.errors()));
            if (node == nullptr) result.insert(key, std::move(context.node));
            else node->ctx.set_errors(context.node.ctx.errors());
        }
    }

    // the nodes refer to the pieces of this query
    step_contexts.clear();
    next_step_contexts.clear();
    path.reset();
    return std::move(result.contexts());
}

template <typename idx_t, query_support_t query_support>
template <typename selection_t>
auto apm_edit<idx_t, query_support>::with_outer_symbols(const node_t& node, const selection_t& strings,
    const typename selection_t::selected_t& selected) const -> node_t
{
    node_t result = node;
    const auto [left, right] = strings.added_symbols(selected);
    result.ctx = selected.ctx;
    result.outer_left += left.size();
    result.outer_right += right.size();
    for (uint8_t sym : left) result.set_last_piece(append_literal(result.last_piece_idx(), sym, LEFT));
    for (uint8_t sym : right) result.set_last_piece(append_literal(result.last_piece_idx(), sym, RIGHT));
    return result;
}

template <typename idx_t, query_support_t query_support>
template <typename counters_t>
void apm_edit<idx_t, query_support>::select_at_end(labeled_contexts_t<counters_t>& contexts, const inp_t& P, direction_t dir,
    uint64_t max_shift, const apm_label_band<counters_t>& band) const
{
    // a label of a text string with len symbols, without the outer symbols
    struct value_t {
        apm_label_t<counters_t> label;
        uint64_t len;
    };

    struct order_t {
        const apm_label_band<counters_t>* band = nullptr;

        static bool precedes(const value_t& a, const value_t& b)
        {
            if (a.label.cost != b.label.cost) return a.label.cost < b.label.cost;
            if (a.label.err != b.label.err) return a.label.err < b.label.err;
            if (a.label.counters.words != b.label.counters.words) return a.label.counters.words < b.label.counters.words;
            return a.len > b.len;
        }

        // a shorter string on the same path has already replaced a longer one (see add_labels_at_end)
        bool covers(const value_t& a, const value_t& b) const { return a.len > b.len && band->covers(a.label, b.label); }
    };

    static thread_local apm_selection<search_context_t<query_support>, value_t, order_t> strings;
    static thread_local labeled_contexts_t<counters_t> selected_contexts;
    strings.clear(symbol_not_in_text());
    selected_contexts.clear();
    std::vector<const labeled_context_t*> context_of; // [0..strings.num_strings()-1] the contexts of the strings
    inp_t text;

    for (const labeled_context_t& context : contexts.contexts) {
        const auto labels = contexts.labels_of(context);
        // the empty string is not an occurrence, so its alignments replace no other ones
        if (context.node.occ_len() == 0) { insert_labels<counters_t>(selected_contexts, context.node, labels, band); continue; }
        decode_matched_string(P, context.node.last_piece_idx(), text);

        strings.add(context.node.ctx, text, context.node.outer_left, context.node.occ_len(), value_t {labels[0], context.node.occ_len()});
        for (const auto& label : labels.subspan(1)) strings.add_value(value_t {label, context.node.occ_len()});
        context_of.resize(strings.num_strings(), &context);
    }

    strings.select(dir == LEFT ? APM_SAME_END : APM_SAME_START, max_shift, 0, APM_SPLIT_MOSTLY_COVERED, order_t {&band});

    for (const auto& selected : strings.selected()) {
        insert_labels<counters_t>(selected_contexts, with_outer_symbols(context_of[selected.string]->node, strings, selected),
            {&strings.value(selected.string).label, 1}, band);
    }

    contexts.swap(selected_contexts);
    selected_contexts.clear();
}

template <typename idx_t, query_support_t query_support>
template <typename counters_t>
void apm_edit<idx_t, query_support>::insert_pending(uint64_t beg, uint64_t end, labeled_contexts_t<counters_t>& target,
    const apm_label_band<counters_t>& band, labeled_path_t<counters_t>& path) const
{
    for (uint64_t x = beg; x < end; x++) {
        const auto& [node, row, labels_beg, labels_end] = path.pending[x];
        insert_labels<counters_t>(target, node, std::span(path.labels).subspan(labels_beg, labels_end - labels_beg), band);
    }
}

template <typename idx_t, query_support_t query_support>
template <typename counters_t>
void apm_edit<idx_t, query_support>::add_final_labels(const node_t& node, uint64_t row, uint64_t k_min,
    const min_replacing_errors_t& min_replacing, labeled_contexts_t<counters_t>& target, const apm_label_band<counters_t>& band,
    labeled_path_t<counters_t>& path) const
{
    using label_t = apm_label_t<counters_t>;
    const std::span<const label_t> labels = band.final_labels(row);
    if (labels.empty()) return;

    // the alignments in this row can only replace those of the pending nodes from the first one that is at most max_indels() rows away
    // and whose occurrences are all followed by the text symbols of the rows after it, up to this row
    uint64_t first = 0;

    while (first < path.pending.size() && (path.pending[first].row + _params.costs->max_indels() < row
        || path.pending[first].node.ctx.num_occ() != node.ctx.num_occ())) first++;

    insert_pending(0, first, target, band, path);
    path.pending.erase(path.pending.begin(), path.pending.begin() + first);

    for (auto& pending : path.pending) {
        const auto beg = path.labels.begin() + pending.labels_beg, end = path.labels.begin() + pending.labels_end;

        pending.labels_end = std::remove_if(beg, end, [&](const label_t& label) {
            return std::ranges::any_of(labels, [&](const label_t& longer) {
                return band.replaces_shorter(longer, row - pending.row, label, min_replacing.longer); });
        }) - path.labels.begin();
    }

    // returns whether an alignment that ends in a previous row replaces those with a label
    auto is_replaced = [&](const label_t& label) {
        return !path.final_rows.empty()
            && band.is_replaced_by_shorter(label, row, path.first_computed(), path.final_rows.back(), min_replacing.shorter);
    };

    const uint64_t labels_beg = path.pending.empty() ? 0 : path.pending.back().labels_end;
    path.labels.resize(labels_beg);
    for (const label_t& label : labels) if (label.err >= k_min && !is_replaced(label)) path.labels.emplace_back(label);
    path.final_rows.emplace_back(row);
    if (path.labels.size() > labels_beg) path.pending.push_back({node, row, labels_beg, path.labels.size()});
}

template <typename idx_t, query_support_t query_support>
template <typename counters_t>
void apm_edit<idx_t, query_support>::add_labels_at_end(const node_t& node, uint64_t row, std::span<const apm_label_t<counters_t>> labels,
    uint64_t max_shift, labeled_contexts_t<counters_t>& target, const apm_label_band<counters_t>& band,
    labeled_path_t<counters_t>& path) const
{
    for (const auto& label : labels) {
        const bool is_replaced = std::ranges::any_of(path.kept, [&](const auto& kept) {
            return row - kept.first <= max_shift && band.covers(kept.second, label); });
        if (is_replaced) continue;
        insert_labels<counters_t>(target, node, {&label, 1}, band);
        // the empty string is not an occurrence, so its alignments replace no other ones
        if (node.occ_len() > 0) path.kept.emplace_back(row, label);
    }
}

template <typename idx_t, query_support_t query_support>
template <typename matrix_word_t, typename counters_t>
void apm_edit<idx_t, query_support>::extend_by_part(const labeled_context_t& context, const directional_substring<inp_t>& part,
    direction_t dir, uint64_t k_min, const min_replacing_errors_t& min_replacing, uint64_t k_max, uint64_t max_shift, uint64_t depth,
    labeled_contexts_t<counters_t>& step_contexts, labeled_contexts_t<counters_t>& target,
    edit_distance_matrix<matrix_word_t>& matrix, apm_label_band<counters_t>& band, labeled_path_t<counters_t>& path) const
{
    const apm_costs_t& costs = *_params.costs;
    const auto labels = step_contexts.labels_of(context);
    std::vector<node_t>& stack = path.stack;
    assert(stack.empty());
    /* returns the number of errors with which the matrix starts alignments with labels: k_max minus the largest number of further
       errors in the part that one of the labels allows (see apm_label_band::max_further_errors), or more than k_max without a
       label of at most k_max errors */
    auto start_of = [&](std::span<const apm_label_t<counters_t>> start_labels) {
        uint64_t start = k_max + 1;

        for (const auto& label : start_labels) {
            if (label.err <= k_max) start = std::min<uint64_t>(start, k_max - band.max_further_errors(label));
        }

        return start;
    };

    const uint16_t start = uint16_t(start_of(labels));
    if (start > k_max) return;
    // whether an alignment can have another error; if not, the part is matched by free symbols only
    const bool can_err = start < k_max;
    if (!can_err) depth = 0;
    matrix.init(k_max, {&start, 1}, depth > 0 ? depth + k_max : 0);
    band.start(labels, depth);
    const uint64_t num_rows = std::min<uint64_t>(matrix.num_rows(), band.num_rows());
    path.symbols.resize(num_rows);
    path.further_labels.resize(num_rows);
    path.reset();
    node_t node = context.node;
    if (max_shift > 0) add_labels_at_end(node, 0, band.final_labels(0), max_shift, target, band, path);
    else add_final_labels(node, 0, k_min, min_replacing, target, band, path);

    // extends node by one symbol (see extend_node)
    auto extend = [&] {
        auto push = [&](node_t&& child) { stack.emplace_back(std::move(child)); };
        if (can_err) return extend_node(node, dir, push);
        if (node.match_len() == part.size()) return false;
        apm_dfs_children<search_context_t<query_support>> children;

        for (uint8_t c : costs.free_symbols(part.pos(node.match_len()))) {
            auto [ctx, ok] = this->extend_with_match(node.ctx, c, dir);
            if (ok) children.add(std::move(ctx), [&](search_context_t<query_support>&& child) { push(child_of(node, child)); });
        }

        if (!children.has_one()) return false;
        node.ctx = std::move(children.only());
        descend(node);
        return true;
    };

    bool has_node = extend();
    uint64_t num_computed = 0; // the last row of band that is computed for the path to the current node

    while (has_node || !stack.empty()) {
        const bool has_siblings = !has_node;
        if (!has_node) { node = std::move(stack.back()); stack.pop_back(); }
        has_node = false;
        const uint64_t row = node.match_len();
        if (row >= num_rows) continue;

        // the rows from this one on belong to another path
        while (!path.skipped.empty() && path.first_computed() >= row) { num_computed = path.skipped.back().first; path.skipped.pop_back(); }
        num_computed = std::min(num_computed, row - 1);
        while (!path.kept.empty() && path.kept.back().first >= row) path.kept.pop_back();
        while (!path.final_rows.empty() && path.final_rows.back() >= row) path.final_rows.pop_back();

        if (has_siblings) {
            uint64_t first = path.pending.size();
            while (first > 0 && path.pending[first - 1].row >= row) first--;
            insert_pending(first, path.pending.size(), target, band, path);
            path.pending.erase(path.pending.begin() + first, path.pending.end());
        }

        path.symbols[row] = node.ctx.last_added_symbol();
        path.further_labels[row] = {};
        bool alive = matrix.compute_row(row, path.symbols[row]);

        /* if the node has the string of a context of the step whose error count puts its cells of this row into the band of
           the matrix (see edit_distance_matrix::add_alignment_start), the search continues this context */
        if (row <= depth) {
            labeled_context_t* other = step_contexts.contexts.find(node.occ_key());

            if (other != nullptr) {
                const auto further = step_contexts.labels_of(*other);
                const uint64_t other_start = start_of(further);

                if (other_start <= k_max && other_start + row >= start) {
                    matrix.add_alignment_start(row, uint16_t(other_start), alive);
                    alive = true;
                    path.further_labels[row] = further;
                    other->covered = true;
                }
            }
        }

        if (!alive) continue;
        append_last_symbol(node, part, dir);
        const bool is_final = matrix.is_in_final_column(row) && matrix(row, part.size()) <= k_max;

        // the labels are computed at the end of the part
        if (is_final) {
            bool has_label = true;

            while (num_computed < row) {
                // the first row after num_computed in which a further alignment starts is not skipped
                uint64_t skip_end = row + 1;

                for (uint64_t y = num_computed + 1; y <= std::min(row, depth); y++) {
                    if (!path.further_labels[y].empty()) { skip_end = y; break; }
                }

                const uint64_t next = band.skip_matches(num_computed, path.symbols, skip_end);

                if (next != num_computed) {
                    if (next > num_computed + 1) path.skipped.emplace_back(num_computed, next);
                    num_computed = next;
                    continue;
                }

                num_computed++;
                has_label = band.compute_row(num_computed, path.symbols[num_computed], path.further_labels[num_computed]);
            }

            if (!has_label) continue;
            if (max_shift > 0) add_labels_at_end(node, row, band.final_labels(row), max_shift, target, band, path);
            else add_final_labels(node, row, k_min, min_replacing, target, band, path);

            // whether another alignment on the path can be inserted
            const auto partial_labels = band.partial_labels(row);
            bool can_continue = !partial_labels.empty();

            if (max_shift > 0) {
                can_continue = std::ranges::any_of(partial_labels, [&](const auto& label) {
                    return std::ranges::none_of(path.kept, [&](const auto& kept) {
                        return num_rows - 1 - kept.first <= max_shift && band.covers(kept.second, label); });
                });
            } else if (can_continue && !path.final_rows.empty()) {
                can_continue = band.can_continue(row, path.first_computed(), path.final_rows.back(), min_replacing.shorter);
            }

            if (!can_continue) continue;
        }

        if (row + 1 < num_rows) has_node = extend();
    }

    insert_pending(0, path.pending.size(), target, band, path);
}

#endif // MOVE_R_MOVE_RB_APM_MODEL_EDIT_SEARCH_TPP
