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

template <typename ctx_t, typename value_t, typename order_t>
void apm_selection<ctx_t, value_t, order_t>::clear(uint8_t terminator)
{
    _terminator = terminator;
    _symbols.clear();
    _contexts.clear();
    _strings.clear();
    _values.clear();
    _selected_strings.clear();
    _selected.clear();
    _selected_at_start.clear();
    _group_of_hash.clear();
    _groups.clear();
    _windows.clear();
}

template <typename ctx_t, typename value_t, typename order_t>
void apm_selection<ctx_t, value_t, order_t>::add(const ctx_t& ctx, std::span<const uint8_t> text, uint64_t first, uint64_t len,
    const value_t& value)
{
    _strings.emplace_back(string_t{_symbols.size(), ctx.num_occ(), 0, uint32_t(text.size()), uint32_t(first), uint32_t(len)});
    _symbols.insert(_symbols.end(), text.begin(), text.end());
    _contexts.emplace_back(ctx);
    _values.emplace_back(value);
}

template <typename ctx_t, typename value_t, typename order_t>
void apm_selection<ctx_t, value_t, order_t>::add_value(const value_t& value)
{
    _strings.emplace_back(string_t(_strings.back()));
    _contexts.emplace_back(ctx_t(_contexts.back()));
    _values.emplace_back(value);
}

template <typename ctx_t, typename value_t, typename order_t>
std::pair<uint64_t, uint64_t> apm_selection<ctx_t, value_t, order_t>::windows_of(const string_t& string) const
{
    const uint64_t last = string.len - _window_len; // the offset of the last window
    const uint64_t beg = _relation == APM_SAME_END ? last : 0;
    return {beg, _relation == APM_OVERLAP ? std::min(last, _max_dist) : beg};
}

template <typename ctx_t, typename value_t, typename order_t>
uint64_t apm_selection<ctx_t, value_t, order_t>::add_groups(const string_t& string)
{
    const uint8_t* symbols = _symbols.data() + string.beg + string.first;
    const auto [beg, end] = windows_of(string);
    constexpr uint64_t base = 0x9E3779B97F4A7C15; // the base of the polynomial hash function
    uint64_t hash = 0, base_pow = 1; // base_pow = base^_window_len

    for (uint64_t i = beg; i < beg + _window_len; i++) {
        hash = hash * base + symbols[i] + 1;
        base_pow *= base;
    }

    const uint64_t groups_beg = _groups.size();
    auto add_group = [&] { _groups.emplace_back(_group_of_hash.try_emplace(hash_64(hash), 2 * _group_of_hash.size()).first->second); };
    add_group();

    for (uint64_t offset = beg; offset < end; offset++) {
        hash = hash * base + symbols[offset + _window_len] + 1 - base_pow * (uint64_t(symbols[offset]) + 1);
        add_group();
    }

    return groups_beg;
}

template <typename ctx_t, typename value_t, typename order_t>
void apm_selection<ctx_t, value_t, order_t>::build_groups()
{
    for (uint64_t x = 0; x < _strings.size(); x++) {
        const bool same_as_previous = x > 0 && _strings[x].beg == _strings[x - 1].beg; // see add_value
        _strings[x].groups_beg = same_as_previous ? _strings[x - 1].groups_beg : add_groups(_strings[x]);
    }

    _group_begs.assign(2 * _group_of_hash.size() + 1, 0);

    for (const string_t& string : _strings) {
        for_each_window(string, [&](uint64_t offset, uint64_t group) { _group_begs[group + (offset > 0) + 1]++; });
    }

    std::partial_sum(_group_begs.begin(), _group_begs.end(), _group_begs.begin());
    _group_ends = _group_begs;
    resize_no_init(_windows, _group_begs.back());
}

template <typename ctx_t, typename value_t, typename order_t>
auto apm_selection<ctx_t, value_t, order_t>::window_of(uint32_t x, uint64_t offset, uint64_t selected_beg,
    uint64_t selected_end) const -> window_t
{
    const string_t& string = _strings[x];
    uint64_t next = 0;
    const uint64_t num_next = std::min<uint64_t>(string.len - offset - _window_len, sizeof(next));
    std::memcpy(&next, _symbols.data() + string.beg + string.first + offset + _window_len, num_next);
    return {next, x, uint32_t(offset), uint32_t(num_next), uint32_t(selected_beg), uint32_t(selected_end)};
}

template <typename ctx_t, typename value_t, typename order_t>
template <typename fnc_t>
void apm_selection<ctx_t, value_t, order_t>::for_each_window(const string_t& string, fnc_t fnc) const
{
    const auto [beg, end] = windows_of(string);
    for (uint64_t offset = beg; offset <= end; offset++) fnc(offset, _groups[string.groups_beg + offset - beg]);
}

template <typename ctx_t, typename value_t, typename order_t>
bool apm_selection<ctx_t, value_t, order_t>::find_candidates(uint32_t x)
{
    _candidates.clear();
    const string_t& string = _strings[x];
    const int64_t text_len = string.text_len;
    bool covers_all = false;

    // adds a text string as a candidate if its symbols agree with those of the text string of x; it starts at position beg of it
    auto add = [&](const string_t& other, int64_t beg, candidate_kind_t kind) {
        const int64_t end = beg + other.text_len, overlap_beg = std::max<int64_t>(beg, 0), overlap_end = std::min(end, text_len);
        const auto symbols = _symbols.begin() + string.beg;
        if (!std::equal(symbols + overlap_beg, symbols + overlap_end, _symbols.begin() + other.beg + (overlap_beg - beg))) return;
        const uint64_t other_end = other.beg + other.text_len;
        const candidate_t candidate { other.beg, other.beg + uint64_t(std::max<int64_t>(-beg, 0)),
            other_end - uint64_t(std::max<int64_t>(end - text_len, 0)), other_end, kind };
        // a text string that contains another one has at most as many occurrences
        covers_all = kind == COVERING && (candidate.overlaps_all() || (beg <= 0 && text_len <= end && other.num_occ == string.num_occ));
        _candidates.emplace_back(candidate);
    };

    // adds the text strings of a string with a window that has the same hash value as the one at an offset of the string of x
    auto add_text_strings = [&](const window_t& window, uint64_t offset) {
        const uint64_t dist = std::max<uint64_t>(offset, window.offset) - std::min<uint64_t>(offset, window.offset);
        // the start of the other string in the text string of x
        const int64_t first = int64_t(string.first + offset) - int64_t(window.offset);

        if (dist <= _max_dist && _order.covers(_values[window.string], _values[x])) {
            for (uint64_t y = window.selected_beg; y < window.selected_end && !covers_all; y++) {
                add(_selected_strings[y], first - _selected_strings[y].first, COVERING);
            }
        }

        if (dist <= _max_shift && _order.precedes(_values[window.string], _values[x]) && !covers_all) {
            add(_strings[window.string], first - _strings[window.string].first, BETTER_VALUE);
        }
    };

    for_each_window(string, [&](uint64_t offset, uint64_t group) {
        const window_t current = window_of(x, offset);
        // if two occurrences overlap in at least _window_len symbols, they have the same window at the first symbol of one of them
        const uint64_t last_group = group + (_relation != APM_OVERLAP || offset == 0);

        for (uint64_t g = group; g <= last_group; g++) {
            for (uint64_t w = _group_begs[g]; w < _group_ends[g] && !covers_all; w++) {
                if (_windows[w].agrees_with(current)) add_text_strings(_windows[w], offset);
            }
        }
    });

    return covers_all;
}

template <typename ctx_t, typename value_t, typename order_t>
void apm_selection<ctx_t, value_t, order_t>::select_all(uint32_t x, const ctx_t* ctx)
{
    const string_t& string = _strings[x];
    string_t text = string;
    text.num_occ = ctx == nullptr ? 1 : ctx->num_occ();

    if (!_left.empty() || !_right.empty()) {
        text.beg = _symbols.size();
        text.text_len += _left.size() + _right.size();
        text.first += _left.size();
        _symbols.resize(text.beg + text.text_len);
        auto out = std::copy(_left.rbegin(), _left.rend(), _symbols.begin() + text.beg);
        out = std::copy_n(_symbols.begin() + string.beg, string.text_len, out);
        std::copy(_right.begin(), _right.end(), out);
    }

    _selected_strings.emplace_back(text);
    // the first symbol of a text string at the start of the text is the terminator before the text
    if (ctx == nullptr) _selected_at_start.emplace_back(selected_at_start_t{x, text.first - 1});
    else _selected.emplace_back(selected_t{*ctx, x, text.first, text.beg});
}

template <typename ctx_t, typename value_t, typename order_t>
void apm_selection<ctx_t, value_t, order_t>::select_uncovered(uint32_t x, ctx_t* ctx, uint64_t first_candidate)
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

template <typename ctx_t, typename value_t, typename order_t>
void apm_selection<ctx_t, value_t, order_t>::select(apm_relation_t relation, uint64_t max_dist, uint64_t max_shift, apm_split_t split,
    order_t order)
{
    if (_strings.empty()) return;
    _relation = relation;
    _max_dist = max_dist;
    _max_shift = max_shift;
    _order = order;
    const uint64_t min_len = std::ranges::min(_strings, {}, &string_t::len).len;
    // two occurrences that start at most max_dist positions apart have a common window of min_len - max_dist symbols; with short strings,
    // only those with a larger overlap cover each other
    _window_len = relation != APM_OVERLAP ? min_len : std::max((min_len + 1) / 2, min_len - std::min(min_len, max_dist));

    build_groups();
    // not every overlapping string is found for strings that are not much longer than max_shift: each of them may have a better value
    const bool all_may_have_better_value = max_shift > 0 && min_len < _window_len + max_shift;
    if (all_may_have_better_value) _max_shift = 0;
    std::vector<uint32_t> processed(_strings.size()); // the indices of the strings in the order in which they are processed
    std::iota(processed.begin(), processed.end(), 0);

    std::ranges::sort(processed, [&](uint32_t x, uint32_t y) {
        if (_order.precedes(_values[x], _values[y])) return true;
        if (_order.precedes(_values[y], _values[x])) return false;
        return _strings[x].len != _strings[y].len ? _strings[x].len < _strings[y].len : x < y;
    });

    for (uint32_t x : processed) {
        const uint64_t beg = _selected_strings.size(), num_selected = _selected.size(), num_at_start = _selected_at_start.size();
        const uint64_t num_symbols = _symbols.size();
        _strings[x].may_have_better_value = all_may_have_better_value;
        if (!find_candidates(x)) select_uncovered(x, &_contexts[x], 0);

        if (split == APM_SPLIT_MOSTLY_COVERED && _selected_strings.size() > beg) {
            uint64_t num_occ = 0; // the number of selected occurrences
            for (uint64_t y = beg; y < _selected_strings.size(); y++) num_occ += _selected_strings[y].num_occ;

            if (_selected_at_start.size() > num_at_start || (num_occ < _strings[x].num_occ && 2 * num_occ >= _strings[x].num_occ)) {
                _selected_strings.erase(_selected_strings.begin() + beg, _selected_strings.end());
                _selected.erase(_selected.begin() + num_selected, _selected.end());
                _selected_at_start.erase(_selected_at_start.begin() + num_at_start, _selected_at_start.end());
                _symbols.resize(num_symbols);
                select_all(x, &_contexts[x]);
            }
        }

        if (_selected_strings.size() == beg && _max_shift == 0) continue;

        for_each_window(_strings[x], [&](uint64_t offset, uint64_t group) {
            _windows[_group_ends[group + (offset > 0)]++] = window_of(x, offset, beg, _selected_strings.size());
        });
    }
}

template <typename ctx_t, typename value_t, typename order_t>
std::pair<std::vector<uint8_t>, std::vector<uint8_t>> apm_selection<ctx_t, value_t, order_t>::added_symbols(
    const selected_t& selected) const
{
    const string_t& string = _strings[selected.string];
    const auto beg = _symbols.begin() + selected.beg, end = beg + selected.ctx.pattern_length();
    const auto text_beg = beg + (selected.first - string.first); // the added text string
    return {{std::make_reverse_iterator(text_beg), std::make_reverse_iterator(beg)}, {text_beg + string.text_len, end}};
}

#endif // MOVE_R_MOVE_RB_APM_SELECTION_TPP
