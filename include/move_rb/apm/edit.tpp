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
 * @file edit.tpp
 * @brief the methods of apm_edit: the search, the errors of the found contexts and the occurrences at the text ends
 */

#ifndef MOVE_R_MOVE_RB_APM_EDIT_TPP
#define MOVE_R_MOVE_RB_APM_EDIT_TPP

#include <move_rb/apm/edit.hpp>

// ############################# CLUSTERS #############################

template <typename idx_t, query_support_t query_support>
template <typename sep_fnc_t>
void apm_edit<idx_t, query_support>::cluster_t::local_minima(std::vector<node_t>& minima, sep_fnc_t& at_sequence_end)
{
    minima.clear();

    for (uint64_t i = 0; i <= _last_cell; i++) {

        if (!_nodes[i].taken() && _dists[i] <= _k_max && is_local_min(i, at_sequence_end)) {
            minima.emplace_back(take_cell(i));
        }
    }
}

template <typename idx_t, query_support_t query_support>
template <typename sep_fnc_t>
auto apm_edit<idx_t, query_support>::cluster_t::choose_center(uint16_t k_min, std::vector<node_t>& descendants,
    std::vector<uint16_t>& init_dists, sep_fnc_t& at_sequence_end) -> std::tuple<node_t, bool>
{
    descendants.clear();
    init_dists.clear();
    node_t node;
    uint64_t i = _last_cell + 1;

    for (uint64_t j = 0; j <= _last_cell; j++) {
        if (_dists[j] < k_min || _dists[j] > _k_max) continue;
        if (is_local_min(j, at_sequence_end)) { i = j; break; }
    }

    if (i <= _last_cell) {
        // the cell is taken even if it was taken before (take_cell returns a new copy)
        node = take_cell(i);
        init_dists.emplace_back(_dists[i]);

        for (uint64_t j = i + 1; j <= _last_cell; j++) {
            descendants.emplace_back(_nodes[j]);
            init_dists.emplace_back(_dists[j]);
        }

        /* raise every local minimum x below k_min: [lo, hi] is the range of cells around x in which the distances
           decrease by 1 per cell towards x. It starts after cell 0 (the center, whose distance is the error count of
           node) and after the last cell before x with at least k_min errors whose string has an occurrence at the end
           of a sequence (see ends_at_sequence_end; this occurrence is not an occurrence of the string of x, so its
           alignment cannot be continued through x). Its distances are replaced by distances that grow by 1 per cell
           from the cells next to the range; if the range reaches the last cell, they grow from the cell left of the range */
        const uint64_t last = init_dists.size() - 1;

        for (uint64_t x = 1; x <= last; x++) {

            if (init_dists[x] < k_min && init_dists[x] <= init_dists[x - 1] && (x == last || init_dists[x] <= init_dists[x + 1])) {
                uint64_t lo = 1;
                uint64_t hi = last;

                for (uint64_t l = x; l-- > 1;) {

                    if (init_dists[l] != init_dists[l + 1] + 1
                        || (init_dists[l] >= k_min && ends_at_sequence_end(i + l, at_sequence_end))) {
                        lo = l + 1;
                        break;
                    }
                }

                for (uint64_t l = x + 1; l <= last; l++) {

                    if (init_dists[l] != init_dists[l - 1] + 1) {
                        hi = l - 1;
                        break;
                    }
                }

                if (hi != last) {
                    const uint64_t left_dist = init_dists[lo - 1];
                    const uint64_t right_dist = init_dists[hi + 1];

                    for (uint64_t l = lo; l <= hi; l++) {
                        const uint64_t from_left = left_dist + (l - (lo - 1));
                        const uint64_t from_right = right_dist + ((hi + 1) - l);
                        init_dists[l] = uint16_t(std::min(from_left, from_right));
                    }
                } else {
                    for (uint64_t l = lo; l <= last; l++) init_dists[l] = init_dists[l - 1] + 1;
                }
            }
        }

        return {node, true};
    }

    return {node, false};
}

// ############################# TEXT ENDS #############################

template <typename idx_t, query_support_t query_support>
bool apm_edit<idx_t, query_support>::is_at_text_end(const search_context_t<query_support>& ctx, direction_t dir) const
{
    if constexpr (can_navigate_text_ends) {
        const uint64_t len = ctx.pattern_length();
        text_end_t& end = _text_ends[dir == RIGHT];

        // computes the positions of the suffixes with up to len symbols
        auto extend = [&](const auto& sub) {
            while (end.positions.size() <= len) {
                uint64_t pos = end.positions.back();
                sub.M_LF().move(pos, end.interval);
                end.positions.emplace_back(pos);
            }
        };

        if (dir == RIGHT) extend(_index.forward_index());
        else extend(_index.backward_index());
        const auto [beg, last] = dir == RIGHT ? ctx.forward_sa_interval() : ctx.backward_sa_interval();
        return beg <= end.positions[len] && end.positions[len] <= last;
    } else {
        return false;
    }
}

// ############################# MATCHED STRINGS #############################

template <typename idx_t, query_support_t query_support>
void apm_edit<idx_t, query_support>::dec_ref(uint64_t idx) const
{
    while (idx != no_piece) {
        uint16_t r = _matched_pieces[idx].refs;
        if (r == UINT16_MAX) break;
        if (r > 1) { _matched_pieces[idx].refs = r - 1; break; }
        _matched_pieces[idx].refs = 0;
        uint64_t prev = _matched_pieces[idx].prev();
        _free_pieces.emplace_back(idx);
        idx = prev;
    }
}

template <typename idx_t, query_support_t query_support>
uint64_t apm_edit<idx_t, query_support>::append_literal(uint64_t prev, uint8_t sym, direction_t dir) const
{
    uint64_t i = allocate_piece();
    _matched_pieces[i] = matched_piece_t{prev, 0, 0, 0, sym, dir};
    if (prev != no_piece) inc_ref(prev);
    return i;
}

template <typename idx_t, query_support_t query_support>
uint64_t apm_edit<idx_t, query_support>::append_copy(uint64_t prev, uint64_t pos, uint64_t len, direction_t dir) const
{
    uint64_t i = allocate_piece();
    _matched_pieces[i] = matched_piece_t{prev, pos, uint32_t(len), 0, uint8_t{}, dir};
    if (prev != no_piece) inc_ref(prev);
    return i;
}

template <typename idx_t, query_support_t query_support>
void apm_edit<idx_t, query_support>::append_pattern_symbol(node_t& node, uint64_t pos, direction_t dir) const
{
    bool continues_copy = node.copy_len > 0 && node.copy_dir == dir &&
        (dir == RIGHT ? pos == node.copy_pos + node.copy_len : pos + 1 == node.copy_pos);
    if (continues_copy) { if (dir == LEFT) node.copy_pos = pos; node.copy_len++; }
    else { commit_copy(node); node.copy_pos = pos; node.copy_len = 1; node.copy_dir = dir; }
}

template <typename idx_t, query_support_t query_support>
void apm_edit<idx_t, query_support>::append_last_symbol(node_t& node, const directional_substring<inp_t>& part, direction_t dir) const
{
    uint8_t sym = node.ctx.last_added_symbol();
    const inp_t& P = part.underlying();
    const uint64_t m = P.size();

    // append sym to the pending copy if sym equals the symbol of P that continues the copy
    if (node.copy_len > 0 && node.copy_dir == dir) {
        uint64_t next_pos = dir == RIGHT ? node.copy_pos + node.copy_len : node.copy_pos - 1;
        if (next_pos < m && P[next_pos] == sym) { if (dir == LEFT) node.copy_pos = next_pos; node.copy_len++; return; }
    }

    /* diag_pos: the position of P on the diagonal of the row of the node; j: the position closest to diag_pos with
       P[j] = sym and |j - diag_pos| <= _max_diagonal_shift (diag_pos + d before diag_pos - d), or no_piece if there is
       none */
    const int64_t diag_pos = int64_t(part.pos(node.match_len() - 1));
    auto match_at = [&](int64_t x) { return x >= 0 && x < int64_t(m) && P[x] == sym; };
    uint64_t j = no_piece;

    if (match_at(diag_pos)) {
        j = uint64_t(diag_pos);
    } else {
        for (int64_t d = 1; d <= int64_t(_max_diagonal_shift) && j == no_piece; d++) {
            if (match_at(diag_pos + d)) j = uint64_t(diag_pos + d);
            else if (match_at(diag_pos - d)) j = uint64_t(diag_pos - d);
        }
    }

    commit_copy(node);
    if (j != no_piece) { node.copy_pos = j; node.copy_len = 1; node.copy_dir = dir; }
    else node.set_last_piece(append_literal(node.last_piece_idx(), sym, dir));
}

template <typename idx_t, query_support_t query_support>
void apm_edit<idx_t, query_support>::decode_matched_string(const inp_t& P, uint64_t last, inp_t& out) const
{
    // the indices of the pieces of the chain, from the last one to the first one
    static thread_local std::vector<uint64_t> pieces;
    pieces.clear();

    // total: the length of the string; n_left: the number of its symbols in prepended pieces
    uint64_t total = 0, n_left = 0;

    for (uint64_t i = last; i != no_piece; i = _matched_pieces[i].prev()) {
        const matched_piece_t& piece = _matched_pieces[i];
        pieces.emplace_back(i);
        uint64_t piece_len = piece.len > 0 ? piece.len : 1;
        total += piece_len;
        if (piece.dir == LEFT) n_left += piece_len;
    }

    // the prepended pieces fill out[0, n_left) from right to left, the appended ones out[n_left, total)
    out.resize(total);
    uint64_t lo = n_left, hi = n_left;

    for (auto it = pieces.rbegin(); it != pieces.rend(); ++it) {
        const matched_piece_t& piece = _matched_pieces[*it];

        if (piece.dir == LEFT) {
            if (piece.len > 0) { lo -= piece.len; for (uint64_t j = 0; j < piece.len; j++) out[lo + j] = P[piece.pos() + j]; }
            else out[--lo] = piece.sym;
        } else {
            if (piece.len > 0) { for (uint64_t j = 0; j < piece.len; j++) out[hi + j] = P[piece.pos() + j]; hi += piece.len; }
            else out[hi++] = piece.sym;
        }
    }
}

// ############################# REPORTING #############################

template <typename idx_t, query_support_t query_support>
template <typename word_t>
void apm_edit<idx_t, query_support>::set_align_matrices(align_matrices_t<word_t>& matrices, const inp_t& P) const
{
    set_matrix_input(matrices.whole, directional_substring<inp_t>(P, 0, P.size() - 1, RIGHT));
    set_matrix_input(matrices.without_first, directional_substring<inp_t>(P, 1, P.size() - 1, RIGHT));
}

template <typename idx_t, query_support_t query_support>
template <typename word_t>
auto apm_edit<idx_t, query_support>::align_string(align_matrices_t<word_t>& matrices, const inp_t& P, std::span<const uint8_t> string,
    uint64_t k) const -> aligned_t
{
    const uint64_t m = P.size();

    for (uint64_t first = 0;; first++) {
        const auto rest = string.subspan(first);
        const bool first_matches = !rest.empty() && matches(P, 0, rest[0]);
        const auto [err, len] = edit_dist_anchored_prefix(matrices.without_first, rest, m, k, first_matches);
        // an alignment that deletes the first symbol has at least one error, and not fewer errors than the others if this symbol matches
        if (first_matches || err <= 1 || edit_dist_prefix(matrices.whole, rest, m, k).first >= err) return {err, first, len};
    }
}

template <typename idx_t, query_support_t query_support>
template <typename word_t>
void apm_edit<idx_t, query_support>::add_strings(const std::vector<node_t>& contexts, const inp_t& P, uint64_t k, strings_t& strings) const
{
    static thread_local align_matrices_t<word_t> matrices;
    set_align_matrices(matrices, P);
    inp_t text;

    for (const node_t& node : contexts) {
        decode_matched_string(P, node.last_piece_idx(), text);
        const auto [err, first, len] = align_string(matrices, P, text, k);
        if (err <= k) strings.add(node, first, len, err * cost_of_error());
    }
}

template <typename idx_t, query_support_t query_support>
auto apm_edit<idx_t, query_support>::select_strings(const inp_t& P, const search_scheme_t& scheme) const
    -> std::pair<std::vector<node_t>, const strings_t&>
{
    static thread_local strings_t strings;
    strings.clear(symbol_not_in_text());
    if (P.empty()) return {std::vector<node_t>(), strings};
    if (_params.costs != nullptr && !_params.costs->is_uniform(scheme.k)) return {select_strings_model(P, scheme, strings), strings};
    std::vector<node_t> contexts = std::move(search(P, scheme).contexts());
    with_edit_distance_word(scheme.k, [&]<typename word_t>() { add_strings<word_t>(contexts, P, scheme.k, strings); });
    require_storable_string_indices(strings.num_strings());
    // for every alignment with at most k errors, an occurrence of a string that starts at most k positions away has at most as many errors
    strings.select(string_decoder(P), APM_OVERLAP, scheme.k + 1);
    return {std::move(contexts), strings};
}

template <typename idx_t, query_support_t query_support>
template <cigar_mode_t mode, typename align_fnc_t, typename report_fnc_t>
std::vector<cigar_t<uint8_t>> apm_edit<idx_t, query_support>::report_strings(const strings_t& strings, align_fnc_t align,
    report_fnc_t& report) const
{
    static constexpr uint32_t not_aligned = std::numeric_limits<uint32_t>::max();
    std::vector<cigar_t<uint8_t>> cigars;
    // [0..strings.num_strings()-1] the numbers of errors (or the costs) of the strings with selected occurrences, and the indices of their
    // CIGARs in cigars
    std::vector<uint32_t> num_errors(strings.num_strings(), not_aligned), cigar_idx(mode == CIGAR ? strings.num_strings() : 0);

    auto align_once = [&](uint32_t x) {
        if (num_errors[x] != not_aligned) return;
        if constexpr (mode == CIGAR) { cigar_idx[x] = uint32_t(cigars.size()); cigars.emplace_back(); }
        num_errors[x] = uint32_t(align(x, mode == CIGAR ? &cigars.back() : nullptr));
    };

    auto report_occurrence = [&](uint32_t x, uint64_t pos) {
        if constexpr (mode == CIGAR) report({pos, strings.length(x), num_errors[x], cigar_idx[x]});
        else                         report({pos, strings.length(x), num_errors[x]});
    };

    for (const auto& selected : strings.selected()) align_once(selected.string);

    for (const auto& selected : strings.selected_at_start()) {
        align_once(selected.string);
        report_occurrence(selected.string, selected.pos);
    }

    this->locate_contexts(strings.selected(), [](const auto& selected) -> const auto& { return selected.ctx; },
        [&](const auto& selected, uint64_t occ) { report_occurrence(selected.string, occ + selected.first); });

    return cigars;
}

// ############################# SEARCH #############################

template <typename idx_t, query_support_t query_support>
template <typename push_fnc_t>
bool apm_edit<idx_t, query_support>::extend_node(node_t& node, direction_t dir, push_fnc_t& push) const
{
    apm_dfs_children<search_context_t<query_support>> children;
    auto push_child = [&](search_context_t<query_support>&& ctx) { push(child_of(node, ctx)); };
    auto ext_ctx = node.ctx.extend_phase();
    ext_ctx.template prepare_extend_all<NO_TERM>(dir);

    while (ext_ctx.can_extend()) {
        if (next_is_separator(ext_ctx)) { ext_ctx.extend_next(); continue; }
        children.add(ext_ctx.extend_next(), push_child);
    }

    if (!children.has_one()) return false;
    node.ctx = std::move(children.only());
    descend(node);
    return true;
}

template <typename idx_t, query_support_t query_support>
template <typename matrix_word_t>
void apm_edit<idx_t, query_support>::set_matrix_input(edit_distance_matrix<matrix_word_t>& matrix,
    const directional_substring<inp_t>& part) const
{
    if (_params.costs == nullptr) {
        matrix.set_input(part, _index.sigma, _index.forward_index().map_int());
        return;
    }

    matrix.set_input(part, _index.sigma, _index.forward_index().map_int(), [&](uint64_t pos, auto report_rank) {
        for (uint8_t c : _params.costs->free_symbols(pos)) {
            uint8_t r = _index.forward_index().map_int()[c];
            if (r != 0) report_rank(r);
        }
    });
}

template <typename idx_t, query_support_t query_support>
template <typename matrix_word_t>
auto apm_edit<idx_t, query_support>::search(const inp_t& P, const search_scheme_t& scheme, std::vector<uint64_t> bounds) const -> node_set_t
{
    uint64_t m = P.size();
    uint64_t p = scheme.p;
    node_set_t result;
    const node_t empty_node { search_context_t<query_support>(_index) };
    if (m == 0) { result.insert(empty_node.key(), empty_node); return result; }
    _piece_owner = this; _matched_pieces.clear(); _free_pieces.clear();
    _max_diagonal_shift = scheme.k;

    std::vector<apm_search_steps> searches;
    std::vector<directional_substring<inp_t>> parts;
    searches.reserve(scheme.S.size());
    parts.reserve(p);

    // the search context of each part
    apm_partition<idx_t, query_support> partition(_index, P, std::move(bounds), _params);

    for (uint64_t part = 0; part < p; part++) {
        parts.emplace_back(directional_substring<inp_t>(P, partition.beg(part), partition.end(part) - 1));
    }

    for (uint64_t s_idx = 0; s_idx < scheme.S.size(); s_idx++) {
        searches.emplace_back(apm_search_steps(scheme, s_idx));
    }

    std::vector<std::vector<node_t>> stacks;
    stacks.resize(p);

    std::vector<edit_distance_matrix<matrix_word_t>> matrices_fwd, matrices_bwd;
    matrices_fwd.resize(p);
    matrices_bwd.resize(p);
    std::vector<step_buffers_t> buffers(p);

    for (const apm_search_steps& steps : searches) {
        search_data_t<matrix_word_t> data{steps, parts, stacks, matrices_fwd, matrices_bwd, buffers, result};

        for (uint64_t p_idx = 0; p_idx < p; p_idx++) {
            parts[steps.part(p_idx)].set_direction(steps.dir(p_idx));
        }

        node_t node = empty_node;
        uint64_t p_idx = 0;

        // the first steps without errors match their parts exactly
        if (steps.k_max(0) == 0) {
            bool match = true;

            for (; match && p_idx < parts.size(); p_idx++) {
                if (steps.k_max(p_idx) > 0) break;
                if (!partition.has_context(steps.part(p_idx))) break; // a part with free symbols is matched by its matrix
                const auto& part = parts[steps.part(p_idx)];

                // the first part starts at its search context (see apm_params_t::start_at_part_contexts)
                if (p_idx == 0 && _params.start_at_part_contexts) {
                    if (!partition.occurs(steps.part(0))) { match = false; break; }
                    node.ctx = partition.context(steps.part(0));
                    node.set_match_len(node.match_len() + part.size());
                    for (uint64_t i = 0; i < part.size(); i++) append_pattern_symbol(node, part.pos(i), part.direction());
                    continue;
                }

                for (uint64_t i = 0; match && i < part.size(); i++) {
                    auto [next_ctx, occurs] = this->extend_with_match(node.ctx, part[i], part.direction());

                    if (occurs) {
                        node.ctx = next_ctx;
                        node.set_match_len(node.match_len() + 1);
                        append_pattern_symbol(node, part.pos(i), part.direction());
                    }

                    match = occurs;
                }
            }

            if (!match) continue;
        }

        // the steps without errors matched every part (all upper bounds of the search are 0)
        if (p_idx == p) {
            add_result(result, with_committed_copy(node));
            continue;
        }

        search_part<matrix_word_t>(node, p_idx, data);
    }

    return result;
}

template <typename idx_t, query_support_t query_support>
template <typename matrix_word_t>
void apm_edit<idx_t, query_support>::search_part(node_t& node, uint64_t p_idx, search_data_t<matrix_word_t>& data,
    std::span<const node_t> descendants, std::span<const uint16_t> dists) const
{
    auto& [steps, parts, stacks, matrices_fwd, matrices_bwd, buffers, result] = data;

    const auto& part = parts[steps.part(p_idx)];
    uint64_t k_max = steps.k_max(p_idx);
    direction_t dir = steps.dir(p_idx);
    auto& stack = stacks[p_idx];
    auto& matrix = dir == RIGHT ? matrices_fwd[steps.part(p_idx)] : matrices_bwd[steps.part(p_idx)];
    const uint16_t errors = node.ctx.errors();
    if (!matrix.is_initialized()) set_matrix_input(matrix, part);
    matrix.init(k_max, dists.empty() ? std::span(&errors, 1) : dists);
    cluster_t& cluster = buffers[p_idx].cluster;
    cluster.init(matrix.last_col_size(), k_max, node.match_len());

    if (matrix.is_in_final_column(0)) {
        auto node_copy = node;
        node_copy.set_match_len(0);
        cluster.set_cell(0, with_committed_copy(node_copy), matrix(0, part.size()));
    }

    // the row of node at the start of the depth-first search (the row of the last descendant, if there is one)
    uint64_t node_row = 0;

    // the descendants are the first rows of the matrix
    if (!descendants.empty()) {
        for (uint64_t i = 0; i < descendants.size() && descendants[i].match_len() < matrix.num_rows(); i++) {
            if (branch_and_bound<matrix_word_t>(matrix, cluster, descendants[i], p_idx, data, descendants.subspan(i + 1))) return;
        }

        if (descendants.back().match_len() == uint64_t(matrix.num_rows() - 1)) return;
        node = descendants.back();
        node_row = descendants.back().match_len();
    }

    // the node is in the row node_row; without an extension, the part ends there
    node.set_match_len(node_row);
    auto push = [&](node_t&& child) { stack.emplace_back(std::move(child)); };
    bool has_node = extend_node(node, dir, push);

    if (!has_node && stack.empty() && matrix.is_in_final_column(0)) {
        flush_cluster<matrix_word_t>(cluster, p_idx, data);
        return;
    }

    /* depth-first search over the extensions: compute the row of each node and extend the nodes that are not bounded;
       a node with one extension is continued with it in place (see extend_node) */
    while (has_node || !stack.empty()) {

        if (!has_node) {
            node = std::move(stack.back());
            stack.pop_back();
        }

        append_last_symbol(node, part, dir);
        has_node = false;
        if (branch_and_bound<matrix_word_t>(matrix, cluster, node, p_idx, data)) continue;
        has_node = extend_node(node, dir, push);
    }
}

template <typename idx_t, query_support_t query_support>
void apm_edit<idx_t, query_support>::add_result(node_set_t& result, const node_t& node)
{
    const string_key_t key = node.key();
    node_t* node_old = result.find(key);

    if (node_old == nullptr) {
        result.insert(key, node);
        return;
    }

    uint16_t cur_err = node.ctx.errors();
    uint16_t old_err = node_old->ctx.errors();

    bool replace = cur_err < old_err;
    if constexpr (query_support == LOCATE) replace |= cur_err == old_err && node_old->ctx.s.d() == RIGHT && node.ctx.s.d() == LEFT;
    if (replace) *node_old = node;
}

template <typename idx_t, query_support_t query_support>
template <typename matrix_word_t>
void apm_edit<idx_t, query_support>::flush_cluster(cluster_t& cluster, uint64_t p_idx, search_data_t<matrix_word_t>& data,
    std::span<const node_t> remaining_descendants) const
{
    auto& [steps, parts, stacks, matrices_fwd, matrices_bwd, buffers, result] = data;
    std::vector<node_t>& minima = buffers[p_idx].minima;
    const uint16_t k_min = steps.k_min(p_idx);
    const direction_t dir = steps.dir(p_idx);
    auto at_sequence_end = [&](const node_t& node) {
        return this->extends_with_separator(node.ctx, dir) || is_at_text_end(node.ctx, dir); };

    // adds the local minima with at least k_min errors to the result (see add_result)
    auto report_at_end = [&]() {
        cluster.local_minima(minima, at_sequence_end);
        for (auto& node_cur : minima) if (node_cur.ctx.errors() >= k_min) add_result(data.result, node_cur);
    };

    // after the last step, at an outer part or before a direction switch, continue from each local minimum
    bool next_switches = (p_idx + 1 < parts.size()) && steps.switches_dir(p_idx + 1);

    if (steps.is_outer_part(p_idx) || next_switches) {

        if (p_idx + 1 == parts.size()) {
            report_at_end();
        } else {
            cluster.local_minima(minima, at_sequence_end);

            for (auto& node : minima) if (node.ctx.errors() >= k_min) search_part<matrix_word_t>(node, p_idx + 1, data);
        }

        return;
    }

    // else continue in the same direction from one cell, with the cells after it as descendants
    std::vector<node_t>& descendants = buffers[p_idx].descendants;
    std::vector<uint16_t>& dists = buffers[p_idx].dists;
    auto [center, found] = cluster.choose_center(k_min, descendants, dists, at_sequence_end);

    // no local minimum with at least k_min errors: the alignments on this path are found by another search
    if (!found) return;

    descendants.insert(descendants.end(), remaining_descendants.begin(), remaining_descendants.end());

    for (uint64_t i = 0; i < descendants.size(); i++) {
        descendants[i].set_match_len(i + 1);
    }

    // remove the distances above the upper bound of the next step from the end of the first column of the next matrix
    uint64_t k_max = steps.k_max(p_idx + 1);
    while (dists.back() > k_max) dists.pop_back();

    search_part<matrix_word_t>(center, p_idx + 1, data, descendants, dists);
}

template <typename idx_t, query_support_t query_support>
template <typename matrix_word_t>
bool apm_edit<idx_t, query_support>::branch_and_bound(edit_distance_matrix<matrix_word_t>& matrix, cluster_t& cluster,
    const node_t& node, uint64_t p_idx, search_data_t<matrix_word_t>& data, std::span<const node_t> remaining_descendants) const
{
    const apm_search_steps& steps = data.steps;
    uint64_t row = node.match_len();

    if (row >= matrix.num_rows()) return true;
    bool alive = matrix.compute_row(row, node.ctx.last_added_symbol());

    if (matrix.is_in_final_column(row)) {
        uint64_t cluster_idx = row - (matrix.num_rows() - cluster.size());
        cluster.set_cell(cluster_idx, with_committed_copy(node), matrix(row, matrix.num_cols() - 1));

        // the cell is terminal if no cell of its row has at most k_max errors, if only deletions remain, or if the
        // context cannot be extended (its only extension can be the separator)
        bool terminal = !alive || matrix.only_vertical_gaps_left(row);

        if (!terminal) {
            node_t node_ext = node;
            auto ext_ctx = node_ext.ctx.extend_phase();
            ext_ctx.template prepare_extend_all<NO_TERM>(steps.dir(p_idx));
            if (ext_ctx.can_extend() && next_is_separator(ext_ctx)) ext_ctx.extend_next();
            terminal = !ext_ctx.can_extend();
        }

        if (terminal) {
            flush_cluster<matrix_word_t>(cluster, p_idx, data, remaining_descendants);
            return true;
        }
    }

    return !alive;
}

// ############################# QUERY METHODS #############################

template <typename idx_t, query_support_t query_support>
template <cigar_mode_t mode, typename report_fnc_t>
std::vector<cigar_t<uint8_t>> apm_edit<idx_t, query_support>::locate(const inp_t& P, const search_scheme_t& scheme,
    report_fnc_t report) const
{
    static_assert(query_support == LOCATE, "apm_edit::locate needs the suffix array samples of the contexts (LOCATE)");
    const apm_costs_t* costs = _params.costs;
    require_storable_occurrence_length(P.size() + scheme.k);
    _piece_owner = this;
    if (costs == nullptr && scheme.k == 0) return this->template locate_exact<mode>(P, report);
    const auto contexts_and_strings = select_strings(P, scheme);
    const strings_t& strings = contexts_and_strings.second;
    auto decode = string_decoder(P);

    return report_strings<mode>(strings, [&](uint32_t x, cigar_t<uint8_t>* cigar) -> uint64_t {
        // the search with an error model discards the cheapest alignment of a string only for a string with at most the same cost that
        // starts at most max_end_shift positions away (see select_strings_model)
        if (costs != nullptr && (cigar != nullptr || strings.may_have_better_value(x))) {
            return costs->align_reusing(strings.string(x, decode(strings.node(x))), cigar, 0, APM_WHOLE_WINDOW).first;
        }

        if (cigar != nullptr) {
            *cigar = std::get<2>(edit_cigar_prefix(P, P.size(), strings.string(x, decode(strings.node(x))), strings.length(x), scheme.k));
        }

        return strings.value(x);
    }, report);
}

template <typename idx_t, query_support_t query_support>
std::vector<uint64_t> apm_edit<idx_t, query_support>::count_histogram(const inp_t& P, const search_scheme_t& scheme) const
{
    if (_params.costs != nullptr) throw std::invalid_argument("apm_edit::count_histogram: error models are not supported");
    require_storable_occurrence_length(P.size() + scheme.k);
    std::vector<uint64_t> histogram(scheme.k + 1, 0);
    if (scheme.k == 0) { histogram[0] = this->count_exact(P); return histogram; }
    const auto contexts_and_strings = select_strings(P, scheme);
    const strings_t& strings = contexts_and_strings.second;
    for (const auto& selected : strings.selected()) histogram[strings.value(selected.string)] += selected.ctx.num_occ();
    for (const auto& selected : strings.selected_at_start()) histogram[strings.value(selected.string)]++;
    return histogram;
}

#endif // MOVE_R_MOVE_RB_APM_EDIT_TPP
