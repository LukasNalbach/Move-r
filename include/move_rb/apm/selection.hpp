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
 * @file selection.hpp
 * @brief selects occurrences of text strings that cover all others (apm_selection)
 */

#ifndef MOVE_R_MOVE_RB_APM_SELECTION_HPP
#define MOVE_R_MOVE_RB_APM_SELECTION_HPP

#include <algorithm>
#include <bit>
#include <cstdint>
#include <cstring>
#include <numeric>
#include <span>
#include <utility>
#include <vector>

#include <gtl/phmap.hpp>

#include <misc/query_support.hpp>
#include <misc/utils.hpp>

// the relation between two occurrences of which one can cover the other (see apm_selection)
enum apm_relation_t : uint8_t {
    APM_SAME_START, // they start at the same position
    APM_SAME_END,   // they end at the same position
    APM_OVERLAP     // they overlap
};

// when apm_selection selects only some of the occurrences of a string
enum apm_split_t : uint8_t {
    APM_SPLIT_ALWAYS,        // if some of them are covered
    APM_SPLIT_MOSTLY_COVERED // if most of them are covered; else all are selected, also if one of them is at the start of the text
};

// the order of numbers of errors (or of costs) for apm_selection
struct apm_error_order {
    // returns whether strings with a errors are processed before those with b errors
    static bool precedes(uint32_t a, uint32_t b) { return a < b; }
    // returns whether an occurrence with a errors can cover one with b errors
    static bool covers(uint32_t a, uint32_t b) { return a <= b; }
};

/**
 * @brief selects occurrences of text strings such that a selected occurrence covers every occurrence that is not selected: each string has
 *        a value, and an occurrence covers another one if its value is not worse, if they have a relation (see apm_relation_t) and if
 *        their starts are at most a maximum distance apart
 *
 * The occurrences are selected without computing their positions: the strings are processed in the order of their values, and from the
 * occurrences of each string, those are selected that no occurrence selected before covers. An occurrence selected before covers them if
 * certain symbols precede and follow them, so the context of the string is extended by all symbols until each extension contains only
 * covered or only uncovered occurrences. So each selected occurrence is an occurrence of a string in those of a text string that contains
 * it; the other symbols of the text string are called outer symbols.
 * @tparam ctx_t type of the search contexts of the text strings
 * @tparam value_t type of the value of a string
 * @tparam order_t type of the order of the values (see apm_error_order); if covers(a, b) holds for a != b, precedes(a, b) holds as well
 */
template <typename ctx_t, typename value_t = uint32_t, typename order_t = apm_error_order>
class apm_selection {
public:
    // ############################# TYPES #############################

    // selected occurrences of a string: those in the occurrences of a text string
    struct selected_t {
        ctx_t ctx;       // the context of the text string
        uint32_t string; // the index of the string (see add)
        uint32_t first;  // the position of the string in the text string
        uint64_t beg;    // the text string is _symbols[beg, beg + ctx.pattern_length())
    };

    // a selected occurrence at the start of the text, or after outer symbols at the start of the text
    struct selected_at_start_t {
        uint32_t string; // the index of the string (see add)
        uint32_t pos;    // its position in the text
    };

protected:
    // the text string _symbols[beg, beg + text_len) with the string _symbols[beg + first, beg + first + len)
    struct string_t {
        uint64_t beg;
        uint64_t num_occ; // the number of occurrences of the text string
        uint64_t groups_beg = 0; // the groups of its windows in _groups start here (see add_groups)
        uint32_t text_len;
        uint32_t first;
        uint32_t len;
        bool may_have_better_value = false; // see may_have_better_value()
    };

    // what a candidate (see candidate_t) tells about the occurrences that it overlaps
    enum candidate_kind_t : uint8_t {
        COVERING,    // it has selected occurrences, which cover them
        BETTER_VALUE // it has a better value, and its occurrences are not all selected
    };

    // a text string that overlaps those occurrences of the current text string that follow the symbols _symbols[left_beg, left_end) and
    // are followed by the symbols _symbols[right_beg, right_end)
    struct candidate_t {
        uint64_t left_beg, left_end;
        uint64_t right_beg, right_end;
        candidate_kind_t kind;

        bool is_covering() const { return kind == COVERING; }
        bool overlaps_all() const { return left_beg == left_end && right_beg == right_end; }
    };

    // a window of a processed string
    struct window_t {
        uint64_t next; // the first symbols of the string after the window, the first one in the lowest byte
        uint32_t string; // the index of the string
        uint32_t offset : 24; // the position of the window in the string (at most max_dist or the difference of two lengths)
        uint32_t num_next : 8; // the number of symbols in next (the other bytes are 0)
        uint32_t selected_beg, selected_end; // the selected text strings of the string are _selected_strings[selected_beg, selected_end)

        // returns whether the symbols after two windows agree, as far as both are stored
        bool agrees_with(const window_t& other) const
        { return uint64_t(std::countr_zero(next ^ other.next)) >= 8 * std::min<uint64_t>(num_next, other.num_next); }
    };

    // ############################# DATA MEMBERS #############################

    order_t _order;
    apm_relation_t _relation; // see select
    uint64_t _max_dist;       // see select
    uint64_t _max_shift;      // see may_have_better_value
    uint64_t _window_len;     // the length of the windows
    uint8_t _terminator; // stands for the ends of the text in the text strings

    std::vector<uint8_t> _symbols; // the symbols of the added and of the selected text strings
    std::vector<ctx_t> _contexts;  // the contexts of the added text strings
    std::vector<string_t> _strings; // the added strings
    std::vector<value_t> _values;   // the values of the added strings
    std::vector<string_t> _selected_strings; // the text strings of the elements of _selected and _selected_at_start
    std::vector<selected_t> _selected;
    std::vector<selected_at_start_t> _selected_at_start;
    std::vector<candidate_t> _candidates; // a stack: those of the current text string are the last ones (see select_uncovered)
    std::vector<uint8_t> _left, _right; // the symbols that extend the current string to the left (in reverse order) and to the right
    /* the windows with the same hash value form two groups: group 2i contains those at the starts of the strings, group 2i + 1 the other
       ones. The windows of the processed strings in group g are _windows[_group_begs[g], _group_ends[g]), in the order of processing */
    gtl::flat_hash_map<uint64_t, uint64_t> _group_of_hash; // the first group of each hash value
    std::vector<uint64_t> _groups; // the first groups of the hash values of the windows of the added strings
    std::vector<uint64_t> _group_begs, _group_ends;
    no_init_vector<window_t> _windows;

    // ############################# INTERNAL METHODS #############################

    // returns the offsets [beg, end] of the windows of a string by which the occurrences that can cover it are found
    std::pair<uint64_t, uint64_t> windows_of(const string_t& string) const;

    // appends the groups of the windows of a string to _groups and returns the index of the first one
    uint64_t add_groups(const string_t& string);

    // computes the groups of the windows of all added strings and reserves space for these windows in _windows
    void build_groups();

    // returns the window at an offset of string x with the selected text strings _selected_strings[selected_beg, selected_end)
    window_t window_of(uint32_t x, uint64_t offset, uint64_t selected_beg = 0, uint64_t selected_end = 0) const;

    // calls fnc(offset, group) for the windows of a string, where group is the first group of the hash value of the window
    template <typename fnc_t>
    void for_each_window(const string_t& string, fnc_t fnc) const;

    /**
     * @brief sets _candidates to the text strings with selected occurrences that cover occurrences of a string, and to those of the
     *        processed strings with a better value whose occurrences can start at most _max_shift positions before or after one of it
     * @param x the index of the string
     * @return whether the former cover all of its occurrences
     */
    bool find_candidates(uint32_t x);

    /**
     * @brief selects those occurrences of a string in the occurrences of a text string that no candidate covers
     * @param x the index of the string
     * @param ctx the context of the text string, or nullptr for an occurrence at the start of the text
     * @param first_candidate the candidates are _candidates[first_candidate, _candidates.size())
     */
    void select_uncovered(uint32_t x, ctx_t* ctx, uint64_t first_candidate);

    // selects all occurrences of a string in the occurrences of the text string with the symbols in _left and _right (see select_uncovered)
    void select_all(uint32_t x, const ctx_t* ctx);

public:
    // ############################# METHODS #############################

    // removes all strings; terminator is a symbol that does not occur in the text
    void clear(uint8_t terminator);

    /**
     * @brief adds a string
     * @param ctx the context of a text string that contains it
     * @param text the symbols of the text string
     * @param first the position of the string in the text string
     * @param len the length of the string, at least 1
     * @param value its value
     */
    void add(const ctx_t& ctx, std::span<const uint8_t> text, uint64_t first, uint64_t len, const value_t& value);

    // adds the string added last with another value
    void add_value(const value_t& value);

    /**
     * @brief selects occurrences of the strings (see selected and selected_at_start)
     * @param relation the relation between two occurrences of which one covers the other
     * @param max_dist the largest distance between the starts of two occurrences of which one covers the other
     * @param max_shift see may_have_better_value
     * @param split when only some of the occurrences of a string are selected; otherwise, some of the selected ones can be covered
     * @param order the order of the values
     */
    void select(apm_relation_t relation, uint64_t max_dist, uint64_t max_shift = 0, apm_split_t split = APM_SPLIT_ALWAYS,
        order_t order = {});

    // returns the number of strings
    uint64_t num_strings() const { return _strings.size(); }

    // returns a string
    std::span<const uint8_t> string(uint64_t x) const
    { return std::span(_symbols).subspan(_strings[x].beg + _strings[x].first, _strings[x].len); }

    const value_t& value(uint64_t x) const { return _values[x]; }

    /* after a selection with APM_OVERLAP and APM_SPLIT_ALWAYS: returns false only if no occurrence of a string with a better value
       starts at most max_shift positions before or after a selected occurrence of string x (see select) */
    bool may_have_better_value(uint64_t x) const { return _strings[x].may_have_better_value; }

    // returns the selected occurrences, except those in selected_at_start
    const std::vector<selected_t>& selected() const { return _selected; }

    const std::vector<selected_at_start_t>& selected_at_start() const { return _selected_at_start; }

    // returns the outer symbols that selected occurrences of a string have in addition to those of its added text string: those before it
    // in reverse order, and those after it
    std::pair<std::vector<uint8_t>, std::vector<uint8_t>> added_symbols(const selected_t& selected) const;
};

#include "selection.tpp"

#endif // MOVE_R_MOVE_RB_APM_SELECTION_HPP
