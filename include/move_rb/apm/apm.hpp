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
 * @file apm.hpp
 * @brief the functions and classes that the searches with Hamming distance and with edit distance share, and the
 *        partition of a pattern into the parts of a search scheme
 */

#ifndef MOVE_R_MOVE_RB_APM_APM_HPP
#define MOVE_R_MOVE_RB_APM_APM_HPP

#include <algorithm>
#include <bit>
#include <cstdint>
#include <limits>
#include <optional>
#include <ranges>
#include <span>
#include <tuple>
#include <utility>
#include <vector>

#include <gtl/phmap.hpp>
#include <misc/utils.hpp>
#include <move_rb/apm/query.hpp>
#include <move_rb/apm/cigar.hpp>
#include <move_rb/apm/model/model.hpp>

/**
 * @brief returns the direction in which each step of a search matches its part: RIGHT if its part lies right of the
 *        part of the previous step, else LEFT; the first step has the direction of the second one (RIGHT if p = 1)
 * @param S the search
 * @param dirs set to [0..p-1] the direction of step i
 */
inline void apm_step_directions(const search_t& S, std::vector<direction_t>& dirs)
{
    dirs.resize(S.size());
    dirs[0] = S.size() == 1 || S[1].part > S[0].part ? RIGHT : LEFT;
    for (uint64_t i = 1; i < S.size(); i++) dirs[i] = S[i].part > S[i - 1].part ? RIGHT : LEFT;
}

/**
 * @brief returns the direction in which each step of a search matches its part (see above)
 * @param S the search
 * @return [0..p-1] the direction of step i
 */
inline std::vector<direction_t> apm_step_directions(const search_t& S)
{
    std::vector<direction_t> dirs;
    apm_step_directions(S, dirs);
    return dirs;
}

/**
 * @brief a set of search contexts with distinct keys, in the order of their insertion: the contexts are stored in a
 *        vector, and a hash map maps the key of each context to its index in the vector
 * @tparam ctx_t type of a context
 * @tparam key_t type of the key of a context (the values that identify it)
 * @tparam key_hash_t hash function of the keys
 */
template <typename ctx_t, typename key_t, typename key_hash_t = gtl::Hash<key_t>>
class apm_context_set {
protected:
    std::vector<ctx_t> _contexts; // [0..size()-1] the contexts in the order of their insertion
    gtl::flat_hash_map<key_t, uint32_t, key_hash_t> _index_of; // maps the key of each context to its index in _contexts

public:
    // returns the context with a key, or nullptr if there is none (the pointer is valid until the next insertion)
    ctx_t* find(const key_t& key)
    {
        auto it = _index_of.find(key);
        return it == _index_of.end() ? nullptr : &_contexts[it->second];
    }

    // inserts a context with a key that no context of the set has
    void insert(const key_t& key, const ctx_t& ctx)
    {
        _index_of.emplace(key, uint32_t(_contexts.size()));
        _contexts.emplace_back(ctx);
    }

    // returns the number of contexts
    uint64_t size() const { return _contexts.size(); }

    // removes all contexts
    void clear()
    {
        _contexts.clear();
        _index_of.clear();
    }

    // returns the contexts in the order of their insertion
    std::vector<ctx_t>& contexts() { return _contexts; }

    auto begin() { return _contexts.begin(); }
    auto end() { return _contexts.end(); }
    auto begin() const { return _contexts.begin(); }
    auto end() const { return _contexts.end(); }
};

/**
 * @brief the children of a node of a depth-first search in the order of their creation: the first child is kept, and
 *        once a second child is added, both and every further child are pushed onto the stack in this order; a node
 *        with one child is continued with this child without the stack, so the nodes are visited in the same order as
 *        if every child was pushed
 * @tparam child_t type of a child
 */
template <typename child_t>
class apm_dfs_children {
protected:
    std::optional<child_t> _first; // the first child, until a second one is added
    uint64_t _num = 0; // the number of children

public:
    /**
     * @brief adds a child
     * @tparam push_fnc_t type of the function push
     * @param child the child
     * @param push called as push(child) for each child that is pushed onto the stack
     */
    template <typename push_fnc_t>
    void add(child_t&& child, push_fnc_t&& push)
    {
        if (_num++ == 0) { _first.emplace(std::move(child)); return; }
        if (_num == 2) push(std::move(*_first));
        push(std::move(child));
    }

    // returns whether there is exactly one child
    bool has_one() const { return _num == 1; }

    // returns the only child (if has_one())
    child_t& only() { return *_first; }
};

/**
 * @brief the base class of apm_hamming and apm_edit: the index, the query parameters, the locate query without errors
 *        and the tests for the separator of the sequences
 * @tparam idx_t the bidirectional index type (move_rb, or a benchmark adapter with the same interface)
 */
template <typename idx_t>
class apm_search_base {
protected:
    using inp_t = typename idx_t::inp_t;

    // the search contexts of approximate pattern matching (see move_rb::apm_context_t)
    template <query_support_t query_support>
    using search_context_t = typename idx_t::template apm_context_t<query_support>;

    const idx_t& _index; // the index
    apm_params_t _params; // the query parameters

    apm_search_base(const idx_t& index, apm_params_t params) : _index(index), _params(params) {}

    /**
     * @brief returns whether a symbol is the separator of the sequences of the index (always false for an index
     *        without sequences); the searches never extend a context with it
     * @param sym a symbol
     */
    bool is_separator(uint64_t sym) const
    {
        if constexpr (requires (const idx_t& ix) { ix.seq_data(); }) {
            return _index.seq_data().has_sequences() && sym == _index.seq_data().separator_sym();
        } else {
            return false;
        }
    }

    /**
     * @brief returns whether the next symbol of an extension context is the separator of the sequences of the index
     *        (see is_separator)
     * @tparam ext_ctx_t type of the extension context
     * @param ext_ctx an extension context
     */
    template <typename ext_ctx_t>
    bool next_is_separator(const ext_ctx_t& ext_ctx) const
    {
        if constexpr (requires (const idx_t& ix) { ix.seq_data(); }) {
            return ext_ctx.can_extend() && is_separator(ext_ctx.next_symbol());
        } else {
            return false;
        }
    }

    /**
     * @brief returns whether a search context can be extended with the separator of the sequences of the index in
     *        direction dir, i.e., whether an occurrence of its string is followed (dir == RIGHT) or preceded
     *        (dir == LEFT) by the separator (always false for an index without sequences)
     * @tparam ctx_t type of the search context
     * @param ctx a search context
     * @param dir the direction
     */
    template <typename ctx_t>
    bool extends_with_separator(ctx_t ctx, direction_t dir) const
    {
        if constexpr (requires (const idx_t& ix) { ix.seq_data(); }) {
            if (!_index.seq_data().has_sequences()) return false;
            return std::get<1>(ctx.extend(_index.seq_data().separator_sym(), dir));
        } else {
            return false;
        }
    }

    /**
     * @brief locates the occurrences of P without errors
     * @tparam mode whether each occurrence is reported with a CIGAR index
     * @tparam report_fnc_t type of the report function
     * @param P the pattern
     * @param report called as report({pos, m, 0}) or, in CIGAR mode, report({pos, m, 0, 0}) for each occurrence
     * @return in CIGAR mode, the CIGAR of all occurrences (m matches, its index is 0); empty in NO_CIGAR mode
     */
    template <cigar_mode_t mode, typename report_fnc_t>
    std::vector<cigar_t<uint8_t>> locate_exact(const inp_t& P, report_fnc_t& report) const
    {
        const uint64_t m = P.size();
        std::vector<cigar_t<uint8_t>> cigars;

        if constexpr (mode == CIGAR) {
            cigars.push_back(m > 0 ? cigar_t<uint8_t>{MATCH<uint8_t>(m)} : cigar_t<uint8_t>{});
            _index.forward_index().locate(P, [&](uint64_t, uint64_t occ){report({occ, m, 0, uint32_t(0)});});
        } else {
            _index.forward_index().locate(P, [&](uint64_t, uint64_t occ){report({occ, m, 0});});
        }

        return cigars;
    }

    // whether the occurrences of several search contexts are decoded alternately (see phi_strands)
    static constexpr bool locates_in_strands = requires { requires idx_t::locates_with_phi; };

    /**
     * @brief locates the occurrences of search contexts
     * @tparam ctxts_t type of a vector of elements that have a search context
     * @tparam ctx_fnc_t type of the function ctx_of
     * @tparam report_fnc_t type of the function report
     * @param ctxts the elements
     * @param ctx_of returns the search context of an element
     * @param report called as report(element, pos) for each occurrence of the search context of each element
     */
    template <typename ctxts_t, typename ctx_fnc_t, typename report_fnc_t>
    void locate_contexts(const ctxts_t& ctxts, ctx_fnc_t ctx_of, report_fnc_t report) const
    {
        if constexpr (locates_in_strands) {
            phi_strands strands(_index.forward_index(), [&](uint64_t i, uint64_t, uint64_t occ, uint64_t&) { report(ctxts[i], occ); });
            for (uint64_t i = 0; i < ctxts.size(); i++) ctx_of(ctxts[i]).locate_phase().add_to_strands(strands, i);
            strands.finish();
        } else {
            for (const auto& element : ctxts) ctx_of(element).locate_phase().locate([&](uint64_t occ) { report(element, occ); });
        }
    }
};

// ############################# PARTITION #############################

/**
 * @brief a partition of a pattern P into p parts, with the search context of each part: part i is P[beg(i), end(i)).
 *        The parts have equal lengths, or the bounds given to the constructor. The search context of a part is
 *        computed if no position of the part has a free symbol other than its own symbol (see apm_costs_t::has_free;
 *        always without an error model).
 * @tparam idx_t the bidirectional index type
 * @tparam query_support whether the contexts support locate (LOCATE) or only count (COUNT)
 */
template <typename idx_t, query_support_t query_support>
class apm_partition {
public:
    using inp_t = typename idx_t::inp_t;
    using sym_t = std::ranges::range_value_t<inp_t>;
    // the search contexts of approximate pattern matching (see move_rb::apm_context_t)
    using ctx_t = typename idx_t::template apm_context_t<query_support>;

protected:
    const idx_t& _index;

    std::vector<uint64_t> _bounds; // [0..p] part i is P[_bounds[i], _bounds[i + 1]); _bounds[0] = 0, _bounds[p] = m
    std::vector<ctx_t> _ctx;       // [0..p-1] the search context of part i (valid if _has_context[i] and _occurs[i])
    std::vector<uint8_t> _occurs;  // [0..p-1] 1 <=> part i occurs in the text (valid if _has_context[i])
    // [0..p-1] 1 <=> no position of part i has a free symbol other than its own, so _ctx[i] is the context of part i
    std::vector<uint8_t> _has_context;
    const apm_costs_t* _costs;     // the error model, or nullptr

    // returns whether P[i] has a free symbol other than itself
    bool is_free(uint64_t i) const { return _costs != nullptr && _costs->has_free(i); }

    // returns whether no position of P[beg, end) has a free symbol other than itself
    bool has_no_free_symbol(uint64_t beg, uint64_t end) const
    {
        for (uint64_t i = beg; i < end; i++) if (is_free(i)) return false;
        return true;
    }

    // whether the search context of a pattern can be looked up in context tables of the index (see move_rb::apm_context_of)
    static constexpr bool has_context_tables = requires(const idx_t& idx, bool& occurs) {
        idx.template apm_context_of<query_support>(std::span<const sym_t>(), occurs);
    };

    /**
     * @brief computes the search context of P[beg, end), with the context tables of the index if it has them
     * @param P the pattern
     * @param beg starting position of the part
     * @param end end position of the part (exclusive)
     * @param occurs set to whether the part occurs in the text
     * @return the search context of the part, or the context of its longest suffix that occurs
     */
    ctx_t context_of(const inp_t& P, uint64_t beg, uint64_t end, bool& occurs) const;

    // returns the number of occurrences of part i, or 0 if it does not occur (only if _has_context[i])
    uint64_t num_occ_of_part(uint64_t i) const { return _occurs[i] ? _ctx[i].num_occ() : 0; }

    // computes the search context of each part of P from _bounds
    void compute_contexts(const inp_t& P);

    // the largest number of extensions of a context in num_occ
    static constexpr uint64_t max_count_extensions = 512;

public:
    /**
     * @brief partitions a pattern into p parts of equal length and computes the search context of each part
     * @param index the index to search in
     * @param P the pattern
     * @param p the number of parts (0 < p <= P.size())
     * @param params the query parameters (the error model)
     */
    apm_partition(const idx_t& index, const inp_t& P, uint64_t p, const apm_params_t& params)
        : _index(index), _bounds(p + 1), _occurs(p, 0), _has_context(p, 1), _costs(params.costs)
    {
        assert(0 < p && p <= P.size());
        const uint64_t m = P.size();
        _bounds[0] = 0;
        _bounds[p] = m;

        for (uint64_t i = 1; i < p; i++) {
            // each part contains at least one symbol
            _bounds[i] = std::clamp<uint64_t>((i * m) / p, _bounds[i - 1] + 1, m - (p - i));
        }

        _ctx.reserve(p);
        for (uint64_t i = 0; i < p; i++) _ctx.emplace_back(index);
        compute_contexts(P);
    }

    /**
     * @brief partitions a pattern into the parts given by their bounds and computes the search context of each part
     * @param index the index to search in
     * @param P the pattern
     * @param bounds [0..p] part i is P[bounds[i], bounds[i + 1]) (bounds[0] = 0, bounds[p] = P.size())
     * @param params the query parameters (the error model)
     */
    apm_partition(const idx_t& index, const inp_t& P, std::vector<uint64_t> bounds, const apm_params_t& params)
        : _index(index), _bounds(std::move(bounds)), _occurs(_bounds.size() - 1, 0),
          _has_context(_bounds.size() - 1, 1), _costs(params.costs)
    {
        for (uint64_t i = 0; i + 1 < _bounds.size(); i++) _ctx.emplace_back(index);
        compute_contexts(P);
    }

    // returns the number of occurrences of P[beg, end) in the text
    uint64_t num_occ_of(const inp_t& P, uint64_t beg, uint64_t end) const
    {
        bool occurs;
        const ctx_t ctx = context_of(P, beg, end, occurs);
        return occurs ? ctx.num_occ() : 0;
    }

    // returns the number of parts
    uint64_t size() const { return _bounds.size() - 1; }

    // returns the bounds of the parts ([0..p], part i is P[bounds()[i], bounds()[i + 1]))
    const std::vector<uint64_t>& bounds() const { return _bounds; }

    /**
     * @brief returns the number of occurrences of the strings that part i matches: of the part itself, or with free symbols
     *        of every string that has a free symbol of its position at each position
     * @param P the pattern
     * @param i the part
     * @return the number of occurrences, or that of a prefix of the part (an upper bound) if it takes more than
     *         max_count_extensions extensions of a context to compute it
     */
    uint64_t num_occ(const inp_t& P, uint64_t i) const;

    // returns the starting position of part i
    uint64_t beg(uint64_t i) const { return _bounds[i]; }

    // returns the end position of part i (exclusive)
    uint64_t end(uint64_t i) const { return _bounds[i + 1]; }

    // returns the length of part i
    uint64_t length(uint64_t i) const { return _bounds[i + 1] - _bounds[i]; }

    // returns whether part i occurs in the text (true if its context is not computed)
    bool occurs(uint64_t i) const { return !_has_context[i] || _occurs[i]; }

    // returns whether the search context of part i is computed (see _has_context)
    bool has_context(uint64_t i) const { return _has_context[i]; }

    // returns the search context of part i (valid if has_context(i) and occurs(i))
    const ctx_t& context(uint64_t i) const { return _ctx[i]; }
};

template <typename idx_t, query_support_t query_support>
inline auto apm_partition<idx_t, query_support>::context_of(const inp_t& P, uint64_t beg, uint64_t end, bool& occurs) const -> ctx_t
{
    if constexpr (has_context_tables) {
        return _index.template apm_context_of<query_support>(
            std::span<const sym_t>(P.data() + beg, end - beg), occurs);
    } else {
        ctx_t ctx(_index);
        occurs = true;

        for (uint64_t i = end; i > beg; i--) {
            auto [next, ok] = ctx.extend(P[i - 1], LEFT);
            if (!ok) { occurs = false; return ctx; }
            ctx = std::move(next);
        }

        return ctx;
    }
}

template <typename idx_t, query_support_t query_support>
uint64_t apm_partition<idx_t, query_support>::num_occ(const inp_t& P, uint64_t i) const
{
    if (_has_context[i]) return num_occ_of_part(i);
    // the contexts of the strings that the current prefix of the part matches, and those of the next longer prefix
    std::vector<ctx_t> contexts { ctx_t(_index) };
    std::vector<ctx_t> next_contexts;
    uint64_t num_extensions = 0;

    for (uint64_t pos = beg(i); pos < end(i) && !contexts.empty(); pos++) {
        const uint8_t own_symbol = std::bit_cast<uint8_t>(P[pos]);
        const std::span<const uint8_t> symbols = is_free(pos) ? _costs->free_symbols(pos) : std::span<const uint8_t>(&own_symbol, 1);
        num_extensions += contexts.size() * symbols.size();
        if (num_extensions > max_count_extensions) break;
        next_contexts.clear();

        for (ctx_t& ctx : contexts) {
            for (const uint8_t c : symbols) {
                auto [next_ctx, occurs] = ctx.extend(std::bit_cast<sym_t>(c), RIGHT);
                if (occurs) next_contexts.emplace_back(std::move(next_ctx));
            }
        }

        contexts.swap(next_contexts);
    }

    uint64_t num_occ = 0;
    for (const ctx_t& ctx : contexts) num_occ += ctx.num_occ();
    return num_occ;
}

template <typename idx_t, query_support_t query_support>
inline void apm_partition<idx_t, query_support>::compute_contexts(const inp_t& P)
{
    for (uint64_t i = 0; i + 1 < _bounds.size(); i++) {
        _has_context[i] = has_no_free_symbol(_bounds[i], _bounds[i + 1]);
        if (!_has_context[i]) continue;
        bool occurs;
        _ctx[i] = context_of(P, _bounds[i], _bounds[i + 1], occurs);
        _occurs[i] = occurs;
    }
}

#endif // MOVE_R_MOVE_RB_APM_APM_HPP
