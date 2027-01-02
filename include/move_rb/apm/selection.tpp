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
 * @file selection.tpp
 * @brief the methods of apm_selection
 */

#ifndef MOVE_R_MOVE_RB_APM_SELECTION_TPP
#define MOVE_R_MOVE_RB_APM_SELECTION_TPP

#include <move_rb/apm/selection.hpp>

template <typename node_t, typename value_t, typename order_t>
void apm_selection<node_t, value_t, order_t>::clear(uint8_t terminator)
{
    _terminator = terminator;
    _strings.clear();
    _values.clear();
    _selected_strings.clear();
    _outer.clear();
    _cache.clear();
    _cache_beg = 1;
    _selected.clear();
    _selected_at_start.clear();
    _lists.clear();
    _windows.clear();
}

template <typename node_t, typename value_t, typename order_t>
void apm_selection<node_t, value_t, order_t>::add(const node_t& node, uint64_t first, uint64_t len, const value_t& value)
{
    _strings.emplace_back(string_t{&node, node.ctx.num_occ(), 0, uint32_t(node.ctx.pattern_length()), uint32_t(first), uint32_t(len)});
    _values.emplace_back(value);
}

template <typename node_t, typename value_t, typename order_t>
void apm_selection<node_t, value_t, order_t>::add_value(const value_t& value)
{
    _strings.emplace_back(string_t(_strings.back()));
    _values.emplace_back(value);
}

template <typename node_t, typename value_t, typename order_t>
void apm_selection<node_t, value_t, order_t>::choose_windows(const string_t& string)
{
    const uint8_t* symbols = _text.data() + string.first;
    const uint64_t last = string.len - (_window_len + _num_choices - 1); // the last offset from which on a window is chosen
    const uint64_t beg = _relation == APM_SAME_END ? last : 0;
    const uint64_t end = _relation == APM_OVERLAP ? std::min(last, _max_dist) : beg;
    constexpr uint64_t base = 0x9E3779B97F4A7C15; // the base of the polynomial hash function
    uint64_t hash = 0, base_pow = 1; // base_pow = base^_window_len

    for (uint64_t i = beg; i < beg + _window_len; i++) {
        hash = hash * base + symbols[i] + 1;
        base_pow *= base;
    }

    _hashes.clear(); // _hashes[i] is the hash value of the substring at the offset beg + i
    _hashes.emplace_back(hash_64(hash));

    for (uint64_t offset = beg; offset + 1 < end + _num_choices; offset++) {
        hash = hash * base + symbols[offset + _window_len] + 1 - base_pow * (uint64_t(symbols[offset]) + 1);
        _hashes.emplace_back(hash_64(hash));
    }

    _chosen.clear();
    uint64_t chosen = 0; // the index in _hashes of the window chosen last

    for (uint64_t i = 0; i <= end - beg; i++) {
        // the choices are _hashes[i, i + _num_choices); if the window chosen last is one of them, only the last one is new
        const uint64_t previous = chosen;
        uint64_t j = i + _num_choices - 1;
        if (i == 0 || chosen < i) { chosen = i; j = i + 1; }
        for (; j < i + _num_choices; j++) if (_hashes[j] <= _hashes[chosen]) chosen = j;
        if (i == 0 || chosen != previous) _chosen.emplace_back(chosen_window_t{_hashes[chosen], beg + chosen});
    }
}

template <typename node_t, typename value_t, typename order_t>
auto apm_selection<node_t, value_t, order_t>::window_of(uint32_t x, uint64_t offset, uint64_t selected_beg,
    uint64_t selected_end) const -> window_t
{
    const string_t& string = _strings[x];
    uint64_t next = 0;
    const uint64_t num_next = std::min<uint64_t>(string.len - offset - _window_len, sizeof(next));
    std::memcpy(&next, _text.data() + string.first + offset + _window_len, num_next);
    return {next, x, uint32_t(offset), uint32_t(num_next), uint32_t(selected_beg), uint32_t(selected_end), no_window};
}

template <typename node_t, typename value_t, typename order_t>
void apm_selection<node_t, value_t, order_t>::add_windows(uint32_t x, uint64_t selected_beg, uint64_t selected_end)
{
    for (uint64_t i = 0; i < _chosen.size(); i++) {
        const auto [hash, offset] = _chosen[i];
        const uint32_t w = _windows.size();
        _windows.emplace_back(window_of(x, offset, selected_beg, selected_end));
        const auto [it, is_new] = _lists.try_emplace(i == 0 ? hash : ~hash, window_list_t{w, w});
        if (is_new) continue;
        _windows[it->second.last].next_window = w;
        it->second.last = w;
    }
}

template <typename node_t, typename value_t, typename order_t>
void apm_selection<node_t, value_t, order_t>::add_to_cache(string_t& string, std::span<const uint8_t> text)
{
    if (_cache.size() + text.size() > max_cached) { _cache_beg += _cache.size(); _cache.clear(); }
    string.cached_at = _cache_beg + _cache.size();
    _cache.insert(_cache.end(), text.begin(), text.end());
}

template <typename node_t, typename value_t, typename order_t>
template <typename decode_fnc_t>
bool apm_selection<node_t, value_t, order_t>::find_candidates(uint32_t x, decode_fnc_t& decode)
{
    _candidates.clear();
    _symbols.clear();
    const string_t& string = _strings[x];
    const int64_t text_len = string.text_len;
    bool covers_all = false;

    // adds a text string as a candidate if its outer symbols agree with the text string of x: it consists of the text string text, whose
    // symbols agree with it and which starts at position beg of it, and of the outer symbols of other
    auto add = [&](std::span<const uint8_t> text, int64_t beg, const selected_string_t& other, candidate_kind_t kind) {
        const int64_t end = beg + int64_t(text.size());
        const auto left = std::span<const uint8_t>(_outer).subspan(other.outer_beg, other.num_left);
        const auto right = std::span<const uint8_t>(_outer).subspan(other.outer_beg + other.num_left, other.num_right);
        // the numbers of outer symbols in the text string of x
        const int64_t num_left = std::clamp<int64_t>(beg, 0, left.size()), num_right = std::clamp<int64_t>(text_len - end, 0, right.size());
        for (int64_t i = 0; i < num_left; i++) if (_text[beg - 1 - i] != left[i]) return;
        for (int64_t i = 0; i < num_right; i++) if (_text[end + i] != right[i]) return;

        candidate_t candidate { .kind = kind };
        candidate.left_beg = _symbols.size();
        _symbols.insert(_symbols.end(), left.rbegin(), left.rend() - num_left);
        _symbols.insert(_symbols.end(), text.begin(), text.begin() + std::max<int64_t>(-beg, 0));
        candidate.left_end = candidate.right_beg = _symbols.size();
        _symbols.insert(_symbols.end(), text.end() - std::max<int64_t>(end - text_len, 0), text.end());
        _symbols.insert(_symbols.end(), right.begin() + num_right, right.end());
        candidate.right_end = _symbols.size();
        // a text string that contains another one has at most as many occurrences
        const bool contains_text = beg <= int64_t(left.size()) && text_len <= end + int64_t(right.size());
        covers_all = kind == COVERING && (candidate.overlaps_all() || (contains_text && other.num_occ == string.num_occ));
        _candidates.emplace_back(candidate);
    };

    // adds the text strings of a string with a window that has the same hash value as the one at an offset of the string of x
    auto add_text_strings = [&](const window_t& window, uint64_t offset) {
        const uint64_t dist = std::max<uint64_t>(offset, window.offset) - std::min<uint64_t>(offset, window.offset);
        const bool is_covering = dist <= _max_dist && _order.covers(_values[window.string], _values[x]);
        const bool has_better_value = dist <= _max_shift && _order.precedes(_values[window.string], _values[x]);
        if (!has_better_value && (!is_covering || window.selected_beg == window.selected_end)) return;
        string_t& other = _strings[window.string];
        if (other.cached_at < _cache_beg) add_to_cache(other, decode(*other.node));
        const auto text = std::span<const uint8_t>(_cache).subspan(other.cached_at - _cache_beg, other.text_len);
        // the text string of the other string starts at position beg of the text string of x
        const int64_t beg = int64_t(string.first + offset) - int64_t(window.offset + other.first);
        const int64_t overlap_beg = std::max<int64_t>(beg, 0), overlap_end = std::min<int64_t>(beg + other.text_len, text_len);
        if (!std::equal(_text.begin() + overlap_beg, _text.begin() + overlap_end, text.begin() + (overlap_beg - beg))) return;

        if (is_covering) {
            for (uint64_t y = window.selected_beg; y < window.selected_end && !covers_all; y++) {
                add(text, beg, _selected_strings[y], COVERING);
            }
        }

        if (has_better_value && !covers_all) add(text, beg, selected_string_t{other.num_occ, 0, 0, 0}, BETTER_VALUE);
    };

    for (uint64_t i = 0; i < _chosen.size() && !covers_all; i++) {
        const uint64_t hash = _chosen[i].hash, offset = _chosen[i].offset;
        const window_t current = window_of(x, offset);

        auto add_list = [&](uint64_t key) {
            const auto it = _lists.find(key);
            if (it == _lists.end()) return;

            for (uint32_t w = it->second.first; w != no_window && !covers_all; w = _windows[w].next_window) {
                if (_windows[w].agrees_with(current)) add_text_strings(_windows[w], offset);
            }
        };

        // one of two common windows is the first one of its string (see choose_windows)
        add_list(hash);
        if (i == 0) add_list(~hash);
    }

    return covers_all;
}

template <typename node_t, typename value_t, typename order_t>
void apm_selection<node_t, value_t, order_t>::select_all(uint32_t x, const ctx_t* ctx)
{
    const uint64_t num_occ = ctx == nullptr ? 1 : ctx->num_occ();
    _selected_strings.emplace_back(selected_string_t{num_occ, _outer.size(), uint32_t(_left.size()), uint32_t(_right.size())});
    _outer.insert(_outer.end(), _left.begin(), _left.end());
    _outer.insert(_outer.end(), _right.begin(), _right.end());
    const uint32_t first = _strings[x].first + _left.size(); // the position of the string in the text string
    // the first symbol of a text string at the start of the text is the terminator before the text
    if (ctx == nullptr) _selected_at_start.emplace_back(selected_at_start_t{x, first - 1});
    else _selected.emplace_back(selected_t{*ctx, x, first, uint32_t(_selected_strings.size() - 1)});
}

template <typename node_t, typename value_t, typename order_t>
void apm_selection<node_t, value_t, order_t>::select_uncovered(uint32_t x, ctx_t* ctx, uint64_t first_candidate)
{
    const uint64_t end = _candidates.size();
    const std::span<const candidate_t> candidates = std::span(_candidates).subspan(first_candidate);

    if (std::ranges::none_of(candidates, &candidate_t::is_covering)) {
        _strings[x].may_have_better_value |= !candidates.empty();
        select_all(x, ctx);
        return;
    }

    // extensions to the right come first: then all symbols that a candidate needs at the start of the text are on the left
    const bool to_right = std::ranges::any_of(candidates, [](const candidate_t& c) {
        return c.is_covering() && c.right_beg != c.right_end; });
    std::vector<uint8_t>& added = to_right ? _right : _left;

    // selects occurrences among those next to a symbol, which belong to the context child (nullptr: the one at the start of the text)
    auto select_next_to = [&](uint8_t sym, ctx_t* child) {
        bool covers_all = false;

        for (uint64_t y = first_candidate; y < end && !covers_all; y++) {
            candidate_t candidate = _candidates[y];
            if (to_right) { if (candidate.right_beg != candidate.right_end && _symbols[candidate.right_beg++] != sym) continue; }
            else if (candidate.left_beg != candidate.left_end && _symbols[--candidate.left_end] != sym) continue;
            covers_all = candidate.is_covering() && candidate.overlaps_all();
            _candidates.emplace_back(candidate);
        }

        if (!covers_all) {
            added.emplace_back(sym);
            select_uncovered(x, child, end);
            added.pop_back();
        }

        _candidates.resize(end);
    };

    uint64_t num_at_start = ctx->num_occ(); // the number of occurrences that no symbol precedes or follows
    auto ext_ctx = ctx->extend_phase();
    ext_ctx.template prepare_extend_all<TERM>(to_right ? RIGHT : LEFT);

    while (ext_ctx.can_extend()) {
        const uint64_t sym = ext_ctx.next_symbol();
        ctx_t child = ext_ctx.extend_next();
        num_at_start -= child.num_occ();
        select_next_to(sym == TERMINATOR_SYMBOL ? _terminator : uint8_t(sym), &child);
    }

    if (num_at_start > 0) select_next_to(_terminator, nullptr);
}

template <typename node_t, typename value_t, typename order_t>
template <typename decode_fnc_t>
void apm_selection<node_t, value_t, order_t>::select(decode_fnc_t decode, apm_relation_t relation, uint64_t max_dist, uint64_t max_shift,
    apm_split_t split, order_t order)
{
    if (_strings.empty()) return;
    _relation = relation;
    _max_dist = max_dist;
    _max_shift = max_shift;
    _order = order;
    const uint64_t min_len = std::ranges::min(_strings, {}, &string_t::len).len;
    // two occurrences that start at most max_dist positions apart have min_len - max_dist common symbols; with short strings, only those
    // with a larger overlap cover each other
    const uint64_t common_len = relation != APM_OVERLAP ? min_len : std::max((min_len + 1) / 2, min_len - std::min(min_len, max_dist));
    // with more choices, the strings have fewer but shorter windows
    _num_choices = relation != APM_OVERLAP ? 1 : 1 + std::min(max_dist, common_len / min_len_per_choice);
    _window_len = common_len - _num_choices + 1;
    // not every overlapping string is found for strings that are not much longer than max_shift: each of them may have a better value
    const bool all_may_have_better_value = max_shift > 0 && min_len < common_len + max_shift;
    if (all_may_have_better_value) _max_shift = 0;
    std::vector<uint32_t> processed(_strings.size()); // the indices of the strings in the order in which they are processed
    std::iota(processed.begin(), processed.end(), 0);

    std::ranges::sort(processed, [&](uint32_t x, uint32_t y) {
        if (_order.precedes(_values[x], _values[y])) return true;
        if (_order.precedes(_values[y], _values[x])) return false;
        return _strings[x].len != _strings[y].len ? _strings[x].len < _strings[y].len : x < y;
    });

    decode_fnc_t decode_other = decode; // for the strings that are compared with the current one

    for (uint32_t x : processed) {
        const uint64_t beg = _selected_strings.size(), num_selected = _selected.size(), num_at_start = _selected_at_start.size();
        const uint64_t num_outer = _outer.size();
        _strings[x].may_have_better_value = all_may_have_better_value;
        _text = decode(*_strings[x].node);
        choose_windows(_strings[x]);
        ctx_t ctx = _strings[x].node->ctx;
        if (!find_candidates(x, decode_other)) select_uncovered(x, &ctx, 0);

        if (split == APM_SPLIT_MOSTLY_COVERED && _selected_strings.size() > beg) {
            uint64_t num_occ = 0; // the number of selected occurrences
            for (uint64_t y = beg; y < _selected_strings.size(); y++) num_occ += _selected_strings[y].num_occ;

            if (_selected_at_start.size() > num_at_start || (num_occ < _strings[x].num_occ && 2 * num_occ >= _strings[x].num_occ)) {
                _selected_strings.erase(_selected_strings.begin() + beg, _selected_strings.end());
                _selected.erase(_selected.begin() + num_selected, _selected.end());
                _selected_at_start.erase(_selected_at_start.begin() + num_at_start, _selected_at_start.end());
                _outer.resize(num_outer);
                select_all(x, &ctx);
            }
        }

        // the windows of a string without selected occurrences are only needed for a better value
        if (_selected_strings.size() == beg && _max_shift == 0) continue;
        add_windows(x, beg, _selected_strings.size());
        add_to_cache(_strings[x], _text);
    }
}

template <typename node_t, typename value_t, typename order_t>
std::pair<std::span<const uint8_t>, std::span<const uint8_t>> apm_selection<node_t, value_t, order_t>::added_symbols(
    const selected_t& selected) const
{
    const auto& [num_occ, outer_beg, num_left, num_right] = _selected_strings[selected.text];
    const std::span<const uint8_t> outer = std::span(_outer).subspan(outer_beg, num_left + num_right);
    return {outer.first(num_left), outer.last(num_right)};
}

#endif // MOVE_R_MOVE_RB_APM_SELECTION_TPP
