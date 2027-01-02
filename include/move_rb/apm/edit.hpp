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
 * @file edit.hpp
 * @brief approximate pattern matching with edit distance on a bidirectional index with search schemes
 */

#ifndef MOVE_R_MOVE_RB_APM_EDIT_HPP
#define MOVE_R_MOVE_RB_APM_EDIT_HPP

#include <algorithm>
#include <array>
#include <limits>
#include <numeric>
#include <optional>
#include <span>
#include <stdexcept>
#include <tuple>
#include <vector>

#include <gtl/phmap.hpp>
#include <move_rb/apm/query.hpp>
#include <misc/sort.hpp>
#include <misc/utils.hpp>
#include <move_rb/apm/model/label_band.hpp>
#include <move_rb/apm/model/plan.hpp>
#include <move_rb/apm/apm.hpp>
#include <move_rb/apm/selection.hpp>

// the steps of one search of a search scheme: their parts, error bounds and directions
class apm_search_steps {
protected:
    const search_scheme_t& _scheme; // the search scheme
    const std::vector<search_step_t>& _steps; // [0..p-1] the steps of the search
    std::vector<direction_t> _dirs; // [0..p-1] the direction of step i (see apm_step_directions)
    std::vector<bool> _switches_dir; // [0..p-1] true <=> step i has another direction than step i - 1 (false for i = 0)

public:
    /**
     * @brief constructs the steps of a search
     * @param scheme the search scheme
     * @param search_idx the index of the search in the scheme
     */
    apm_search_steps(const search_scheme_t& scheme, uint64_t search_idx)
        : _scheme(scheme), _steps(scheme.S[search_idx]), _dirs(apm_step_directions(_steps))
    {
        _switches_dir.reserve(scheme.p);
        _switches_dir.emplace_back(false);
        for (uint64_t i = 1; i < _dirs.size(); i++) _switches_dir.emplace_back(_dirs[i] != _dirs[i - 1]);
    }

    // returns the lower bound of step i (the minimum number of errors after step i): 0 without search_scheme_t::edit_lower_bounds
    uint16_t k_min(uint64_t i) const { return _scheme.edit_lower_bounds ? _steps[i].k_min : 0; }

    // returns the upper bound of step i (the maximum number of errors after step i)
    uint16_t k_max(uint64_t i) const { return _steps[i].k_max; }

    // returns the part of P that step i matches
    uint32_t part(uint64_t i) const { return _steps[i].part; }

    // returns the direction of step i
    direction_t dir(uint64_t i) const { return _dirs[i]; }

    // returns whether step i has another direction than step i - 1
    bool switches_dir(uint64_t i) const { return _switches_dir[i]; }

    // returns whether the part of step i is the first or the last part of P
    bool is_outer_part(uint64_t i) const { return _steps[i].part == 0 || _steps[i].part == _scheme.p - 1; }
};

/**
 * @brief approximate pattern matching with edit distance on a bidirectional index with search schemes (Lam et al.;
 *        Kucherov, Salikhov, Tsur; Kianfar et al.), with the banded bit-parallel matrices and the branch and bound of
 *        Columba (Renders, Depuydt, Fostier)
 *
 * 1. P is partitioned into the parts of the search scheme (see apm_partition).
 * 2. Each search matches its parts step by step: for each step, a depth-first search over the extensions of the
 *    search context in the direction of the step computes one row of the edit-distance matrix of the part per text
 *    symbol (see search_part and branch_and_bound). The cells of the last column of the matrix (the final column)
 *    of a path are collected in a cluster_t; the next step continues from the local minima of the final column (see
 *    flush_cluster).
 * 3. Each search context stores its matched text string as pieces (see matched_piece_t); after the search, P is aligned against the string
 *    of each context (see add_strings). As with an error model, an alignment does not start or end with a deletion.
 * 4. An occurrence that overlaps a reported one with at most as many errors and starts near it is not reported: the strings show for which
 *    occurrences this is the case, so only the positions of the reported occurrences are computed (see apm_selection).
 *
 * @tparam idx_t the bidirectional index type (move_rb, or a benchmark adapter with the same interface)
 * @tparam query_support LOCATE: the search contexts store the suffix array samples that locate needs; COUNT: they do not
 *         (only count and count_histogram)
 */
template <typename idx_t, query_support_t query_support>
class apm_edit : public apm_search_base<idx_t> {
protected:
    // ############################# TYPES AND CONSTANTS #############################

    using base_t = apm_search_base<idx_t>;
    using typename base_t::inp_t;
    using base_t::_index;
    using base_t::_params;
    using base_t::next_is_separator;

    template <query_support_t support>
    using search_context_t = typename base_t::template search_context_t<support>;

    // true <=> the suffixes at both text ends can be found with the index (see is_at_text_end); false for the benchmark adapters
    static constexpr bool can_navigate_text_ends = requires(const idx_t& i) {
        i.backward_index().M_LF();
        i.forward_index().M_LF();
    };

    // number of bits of a piece index and of a position in P in a matched_piece_t
    static constexpr uint64_t piece_bits = 8 * uint40_t::width;
    // the largest piece index: the prev of the first piece of a chain, and the last piece of an empty chain
    static constexpr uint64_t no_piece = (uint64_t(1) << piece_bits) - 1;

    /* a piece of a matched text string: a copy of P[pos, pos + len) or a single text symbol (a literal); the pieces
       of a string form a chain from its last appended piece back to its first one (see node_t) */
    struct __attribute__((packed)) matched_piece_t {
        using prev_field = next_bit_field_t<void, piece_bits>;
        using pos_field = next_bit_field_t<prev_field, piece_bits>;

        packed_bit_fields<bytes_of_bit_fields<pos_field>> bits; // prev and pos (in the layout of GCC bit-fields)
        uint32_t len;       // copy: its length (>= 1); literal: 0
        uint16_t refs;      // reference count: the number of pieces whose prev is this piece and of piece_ref objects that refer to it
        uint8_t sym;        // literal: the text symbol; copy: unused
        direction_t dir;    // LEFT: the piece was prepended to the string, RIGHT: appended

        matched_piece_t() = default;

        matched_piece_t(uint64_t prev, uint64_t pos, uint32_t len, uint16_t refs, uint8_t sym, direction_t dir)
            : len(len), refs(refs), sym(sym), dir(dir)
        { bits.template assign<prev_field, pos_field>(prev, pos); }

        // the index in _matched_pieces of the piece added to the string before this one, or no_piece
        uint64_t prev() const { return bits.template get<prev_field>(); }
        void set_prev(uint64_t value) { bits.template set<prev_field>(value); }

        // copy: the start of the copied substring of P; literal: unused
        uint64_t pos() const { return bits.template get<pos_field>(); }
        void set_pos(uint64_t value) { bits.template set<pos_field>(value); }
    };

    static_assert(sizeof(matched_piece_t) == 2 * uint40_t::width + sizeof(uint32_t) + sizeof(uint16_t)
        + sizeof(uint8_t) + sizeof(direction_t));

    /* a reference-counted index of a piece in _matched_pieces of _piece_owner (or no_piece): copying it increments and
       destroying it decrements the reference count of the piece; a piece whose count drops to 0 is freed, and the
       reference count of its prev is decremented in the same way (see dec_ref) */
    struct piece_ref {
        uint40_t idx = uint40_t(no_piece);

        piece_ref() = default;
        explicit piece_ref(uint64_t i) : idx(i) { if (idx != no_piece) _piece_owner->inc_ref(idx); }
        piece_ref(const piece_ref& o) : idx(o.idx) { if (idx != no_piece) _piece_owner->inc_ref(idx); }
        piece_ref(piece_ref&& o) noexcept : idx(o.idx) { o.idx = no_piece; }

        piece_ref& operator=(const piece_ref& o)
        {
            if (this != &o) {
                if (o.idx != no_piece) _piece_owner->inc_ref(o.idx);
                if (idx != no_piece) _piece_owner->dec_ref(idx);
                idx = o.idx;
            }

            return *this;
        }

        piece_ref& operator=(piece_ref&& o) noexcept
        {
            if (this != &o) {
                if (idx != no_piece) _piece_owner->dec_ref(idx);
                idx = o.idx;
                o.idx = no_piece;
            }

            return *this;
        }

        ~piece_ref() { if (idx != no_piece) _piece_owner->dec_ref(idx); }
    };

    // identifies the occurrences of a context: the suffix array interval [beg, end] of its text string in T, the position of their first
    // symbol in the text string and their length
    struct string_key_t {
        uint64_t beg;
        uint64_t end;
        uint32_t first;
        uint32_t len;

        bool operator==(const string_key_t&) const = default;
    };

    // the hash function of a string_key_t
    struct string_key_hash {
        uint64_t operator()(const string_key_t& key) const
        {
            uint64_t h = hash_64(key.beg);
            hash_combine(h, hash_64(key.end));
            hash_combine(h, hash_64(key.first));
            hash_combine(h, hash_64(key.len));
            return h;
        }
    };

    /* a search context with its matched text string: the chain of pieces ending at last_piece, together with the
       pending copy P[copy_pos, copy_pos + copy_len) that is not yet a piece (see commit_copy); the lengths and positions
       fit into 32 bits, since m + k <= aprx_occ_max_len. The outer symbols at the ends of the text string are not part
       of the occurrences of the context, but restrict them to those next to these symbols (see apm_selection) */
    struct node_t {
        search_context_t<query_support> ctx;
        uint32_t len = 0;      // the matched length, in [0, m + k] (during a step, the row in the matrix of the part)
        uint32_t copy_pos = 0; // the start of the pending copy in P
        uint32_t copy_len = 0; // the length of the pending copy (0 <=> there is none)
        piece_ref last_piece;  // the last piece of the chain
        uint8_t copy_dir : 2;  // the direction in which the pending copy was matched (LEFT or RIGHT)
        uint8_t was_taken : 1; // whether the cell of the node in a cluster_t has been taken (see cluster_t::take_cell)
        uint16_t outer_left = 0;  // the number of outer symbols at the start of the text string
        uint16_t outer_right = 0; // the number of outer symbols at its end

        node_t() : copy_dir(RIGHT), was_taken(false) {}
        node_t(const search_context_t<query_support>& c) : ctx(c), copy_dir(RIGHT), was_taken(false) {}

        uint64_t match_len() const { return len; }
        void set_match_len(uint64_t d) { len = d; }
        bool taken() const { return was_taken; }
        void set_taken(bool t) { was_taken = t; }
        uint64_t last_piece_idx() const { return last_piece.idx; }
        void set_last_piece(uint64_t i) { last_piece = piece_ref(i); }
        // returns the length of the text string without the outer symbols
        uint64_t occ_len() const { return ctx.pattern_length() - outer_left - outer_right; }

        // returns the key of the node in a node_set_t: its suffix array interval in T and its matched length
        string_key_t key() const
        {
            auto [b, e] = ctx.forward_sa_interval();
            return { b, e, 0, len };
        }

        // returns the key of the node in a labeled_contexts_t
        string_key_t occ_key() const
        {
            auto [b, e] = ctx.forward_sa_interval();
            return { b, e, outer_left, uint32_t(occ_len()) };
        }
    };

    // the contexts found by a search, by their keys (see node_t::key)
    using node_set_t = apm_context_set<node_t, string_key_t, string_key_hash>;

    // the text strings of the contexts found by a search, of whose occurrences those that are reported are selected
    using strings_t = apm_selection<node_t>;

    /* the final column of the matrix of a part on one path: the cells of the rows num_rows() - size() to
       num_rows() - 1, each with the context of its row and its edit distance */
    class cluster_t {
    protected:
        uint64_t _start_depth = 0; // the matched length before the part
        uint16_t _k_max = 0; // the upper bound of the step
        uint64_t _last_cell = uint64_t(-1); // the cell set last, or uint64_t(-1) if none is set (the cells after it belong to other paths)
        std::vector<node_t> _nodes; // [0..size()-1] the context of cell i (only valid if the cell is set)
        std::vector<uint16_t> _dists; // [0..size()-1] the edit distance of cell i (_k_max + 1 if it is not set)

    public:
        // starts a final column with size cells, none of them set, for a step with the upper bound k_max
        void init(uint64_t size, uint64_t k_max, uint64_t start_depth)
        {
            _start_depth = start_depth;
            _k_max = k_max;
            _last_cell = uint64_t(-1);
            if (_nodes.size() < size) _nodes.resize(size);
            _dists.assign(size, k_max + 1);
        }

        // sets cell idx to a context (not taken) and its edit distance
        void set_cell(uint64_t idx, node_t node, uint16_t dist)
        {
            _nodes[idx] = std::move(node);
            _nodes[idx].set_taken(false);
            _dists[idx] = dist;
            _last_cell = idx;
        }

        // returns the number of cells of the column
        uint64_t size() const { return _dists.size(); }

        /**
         * @brief returns whether the distance of cell i is at most the distances of its neighbours (up to _last_cell); a
         *        smaller distance in cell i + 1 is ignored if an occurrence of the string of cell i is at the end of a sequence
         *        in the direction of the step (the string of cell i + 1 does not contain this occurrence)
         * @tparam end_fnc_t type of the function at_sequence_end
         * @param i the cell
         * @param at_sequence_end returns whether an occurrence of the string of a node is followed in the direction of the step by the
         *        separator or by the end of the text (see apm_search_base::extends_with_separator and is_at_text_end)
         */
        template <typename end_fnc_t>
        bool is_local_min(uint64_t i, end_fnc_t& at_sequence_end)
        {
            if (i != 0 && _dists[i] > _dists[i - 1]) return false;
            if (i == _last_cell || _dists[i] <= _dists[i + 1]) return true;
            return ends_at_sequence_end(i, at_sequence_end);
        }

        /**
         * @brief returns whether an occurrence of the string of cell i (i < _last_cell) is at the end of a sequence in the
         *        direction of the step; the string of cell i + 1 then does not contain this occurrence
         * @tparam end_fnc_t type of the function at_sequence_end
         * @param i the cell
         * @param at_sequence_end see is_local_min
         */
        template <typename end_fnc_t>
        bool ends_at_sequence_end(uint64_t i, end_fnc_t& at_sequence_end)
        {
            /* the string of cell i + 1 extends the string of cell i; if it has as many occurrences, no occurrence of the
               string of cell i is at the end of a sequence */
            return num_occ(_nodes[i]) > num_occ(_nodes[i + 1]) && at_sequence_end(_nodes[i]);
        }

        // returns the number of occurrences of the string of a node
        static uint64_t num_occ(const node_t& node)
        {
            auto [b, e] = node.ctx.forward_sa_interval();
            return e - b + 1;
        }

        // marks cell i as taken and returns a copy of its node, with the distance of the cell as its error count and with
        // its matched length increased by _start_depth
        node_t take_cell(uint64_t i)
        {
            _nodes[i].set_taken(true);
            node_t node = _nodes[i];
            node.ctx.set_errors(_dists[i]);
            node.set_match_len(node.match_len() + _start_depth);
            return node;
        }

        // takes (see take_cell) the cells up to _last_cell that are local minima (see is_local_min) with at most _k_max
        // errors and were not taken before, and sets minima to them
        template <typename end_fnc_t>
        void local_minima(std::vector<node_t>& minima, end_fnc_t& at_sequence_end);

        /**
         * @brief chooses the cell from which the next step continues in the same direction: the first local minimum
         *        (see is_local_min) with a distance in [k_min, _k_max]
         * @param k_min the lower bound of the step
         * @param descendants is set to the contexts of the cells after it
         * @param init_dists is set to the first column of the matrix of the next step: the distances of the cell and
         *        of the cells after it, with every local minimum below k_min raised (see the body)
         * @param at_sequence_end see is_local_min
         * @return the cell (see take_cell) and true, or false if there is no such cell
         */
        template <typename end_fnc_t>
        std::tuple<node_t, bool> choose_center(uint16_t k_min, std::vector<node_t>& descendants,
            std::vector<uint16_t>& init_dists, end_fnc_t& at_sequence_end);
    };

    // the buffers of one step in search_part and flush_cluster, which are reused in every call for this step
    struct step_buffers_t {
        cluster_t cluster; // the final column of the current path
        std::vector<node_t> minima; // the local minima from which the next step continues (see cluster_t::local_minima)
        std::vector<node_t> descendants; // the descendants carried to the next step (see cluster_t::choose_center)
        std::vector<uint16_t> dists; // the distances of the chosen cell and of descendants
    };

    // the data structures of one search of the scheme that search_part, flush_cluster and branch_and_bound share
    template <typename matrix_word_t>
    struct search_data_t {
        const apm_search_steps& steps; // the steps of the search
        const std::vector<directional_substring<inp_t>>& parts; // [0..p-1] the parts of P
        std::vector<std::vector<node_t>>& stacks; // [0..p-1] the stack of the depth-first search of step i
        std::vector<edit_distance_matrix<matrix_word_t>>& matrices_fwd; // [0..p-1] the matrix of part i read to the right
        std::vector<edit_distance_matrix<matrix_word_t>>& matrices_bwd; // [0..p-1] the matrix of part i read to the left
        std::vector<step_buffers_t>& buffers; // [0..p-1] the buffers of step i
        node_set_t& result; // the contexts found by the searches
    };

    // a context reached after a step of a search in search_model, with the labels labels[labels_beg, labels_end) of a
    // labeled_contexts_t
    struct labeled_context_t {
        node_t node; // the context
        uint64_t labels_beg, labels_end;
        bool covered = false; // true <=> in the next step, the context is continued in the search from a shorter context
    };

    // the contexts reached after a step of a search in search_model
    template <typename counters_t>
    struct labeled_contexts_t {
        apm_context_set<labeled_context_t, string_key_t, string_key_hash> contexts;
        std::vector<apm_label_t<counters_t>> labels; // the labels of the contexts

        // returns the labels of a context
        std::span<const apm_label_t<counters_t>> labels_of(const labeled_context_t& context) const
        { return std::span(labels).subspan(context.labels_beg, context.labels_end - context.labels_beg); }

        void clear() { contexts.clear(); labels.clear(); }
        void swap(labeled_contexts_t& other) { contexts.swap(other.contexts); labels.swap(other.labels); }
    };

    // the smallest numbers of errors with which an alignment of the whole part of a step replaces one of another text string, so that
    // it is within the lower bounds of the later steps (see apm_label_band::is_replaced_by_shorter and replaces_shorter)
    struct min_replacing_errors_t {
        uint64_t shorter; // of an alignment of a shorter text string, which continues with deletions after the part
        uint64_t longer; // of an alignment of a longer text string, which continues with insertions after the part
    };

    // the buffers of the depth-first search of extend_by_part: its stack and the path to the current node
    template <typename counters_t>
    struct labeled_path_t {
        using label_t = apm_label_t<counters_t>;

        // a node on the path with alignments of the whole part that are not inserted yet: an alignment that ends in a later row can
        // replace them
        struct pending_t {
            node_t node;
            uint64_t row;
            uint64_t labels_beg; // the labels of the alignments are labels[labels_beg, labels_end)
            uint64_t labels_end;
        };

        std::vector<node_t> stack;
        std::vector<uint8_t> symbols; // symbols[i] is the text symbol of row i
        std::vector<std::span<const label_t>> further_labels; // further_labels[i]: those of the context of the step continued from row i
        std::vector<uint64_t> final_rows; // the rows with an alignment of the whole part, in increasing order
        std::vector<pending_t> pending; // in increasing order of their rows
        std::vector<label_t> labels; // the labels of the pending nodes
        // the rows between which rows were skipped (see apm_label_band::skip_matches), as pairs of the last row before them and the
        // first one after them
        std::vector<std::pair<uint64_t, uint64_t>> skipped;
        // at an end of P at which text strings can replace each other (see max_end_shift): the labels of the alignments that are not
        // discarded on the path, with their rows
        std::vector<std::pair<uint64_t, label_t>> kept;

        // returns the first one of the consecutively computed rows up to the last computed one
        uint64_t first_computed() const { return skipped.empty() ? 0 : skipped.back().second; }

        // starts a search with an empty stack
        void reset()
        {
            final_rows.clear();
            pending.clear();
            labels.clear();
            skipped.clear();
            kept.clear();
        }
    };

    // ############################# DATA MEMBERS #############################

    /* the apm_edit whose _matched_pieces the piece_ref objects of this thread refer to; set by locate, search and
       search_model before they create a piece_ref (a query is run on one thread) */
    static inline thread_local const apm_edit* _piece_owner = nullptr;

    // the pieces of the matched strings of all contexts of a query: [0..number of pieces - 1] (see matched_piece_t)
    mutable std::vector<matched_piece_t> _matched_pieces;

    // the indices of the freed pieces in _matched_pieces, which are reused first (a stack)
    mutable std::vector<uint64_t> _free_pieces;

    /* the largest distance between a position j of P and the position of P on the diagonal of a node at which
       append_last_symbol looks for a P[j] that equals the appended symbol; set by search (k) and search_model
       (max_errors()) */
    mutable uint64_t _max_diagonal_shift = 0;

    // the suffixes at the end of the text of a sub-index; their positions are computed when they are needed (see is_at_text_end)
    struct text_end_t {
        std::vector<uint64_t> positions { 0 }; // positions[i]: the position of the suffix with i symbols (and the terminator) in the SA
        uint64_t interval = 0; // the index of the input interval of M_LF that contains the last position
    };

    mutable std::array<text_end_t, 2> _text_ends; // those of T^R (0) and of T (1)

    // ############################# INTERNAL METHODS: TEXT ENDS #############################

    /**
     * @brief returns whether an occurrence of the string of a search context is at the start (dir == LEFT) or at the end (dir == RIGHT)
     *        of the text, i.e., whether the suffix array interval of the string in T^R resp. T contains the suffix with its length
     * @param ctx the search context
     * @param dir the direction
     */
    bool is_at_text_end(const search_context_t<query_support>& ctx, direction_t dir) const;

    // ############################# INTERNAL METHODS: MATCHED STRINGS #############################

    // returns the index of a new piece in _matched_pieces (a freed one if there is one)
    uint64_t allocate_piece() const
    {
        if (!_free_pieces.empty()) { uint64_t i = _free_pieces.back(); _free_pieces.pop_back(); return i; }
        _matched_pieces.emplace_back();
        return _matched_pieces.size() - 1;
    }

    // increments the reference count of a piece; a count of UINT16_MAX is not changed (the piece is never freed)
    void inc_ref(uint64_t idx) const { if (_matched_pieces[idx].refs != UINT16_MAX) _matched_pieces[idx].refs++; }

    /* decrements the reference count of a piece; a piece whose count drops to 0 is freed, and the reference count of
       its prev is decremented in the same way */
    void dec_ref(uint64_t idx) const;

    // appends a literal to the chain ending at prev (dir == LEFT: prepends it) and returns its index
    uint64_t append_literal(uint64_t prev, uint8_t sym, direction_t dir) const;

    // appends a copy of P[pos, pos + len) to the chain ending at prev (dir == LEFT: prepends it) and returns its index
    uint64_t append_copy(uint64_t prev, uint64_t pos, uint64_t len, direction_t dir) const;

    // copies the matched string (chain, pending copy and outer symbols) of a node to another node; the symbol of an extension
    // is appended when its node is taken from the stack (see append_last_symbol)
    void copy_matched_string(node_t& child, const node_t& parent) const
    {
        child.set_last_piece(parent.last_piece_idx());
        child.copy_pos = parent.copy_pos;
        child.copy_len = parent.copy_len;
        child.copy_dir = parent.copy_dir;
        child.outer_left = parent.outer_left;
        child.outer_right = parent.outer_right;
    }

    // returns the child of a node with the extended context ctx: its matched length is that of the node plus 1, its
    // matched string is that of the node (see copy_matched_string)
    node_t child_of(const node_t& node, const search_context_t<query_support>& ctx) const
    {
        node_t child(ctx);
        child.set_match_len(node.match_len() + 1);
        copy_matched_string(child, node);
        return child;
    }

    // makes a node whose context was extended in place its own child: its matched length is increased by 1, its
    // matched string is not changed (see child_of), and it is not taken (see cluster_t::take_cell)
    static void descend(node_t& node)
    {
        node.set_match_len(node.match_len() + 1);
        node.set_taken(false);
    }

    // appends the pending copy of a node (if there is one) to its chain as a piece
    void commit_copy(node_t& node) const
    {
        if (node.copy_len > 0) {
            node.set_last_piece(append_copy(node.last_piece_idx(), node.copy_pos, node.copy_len, direction_t(node.copy_dir)));
            node.copy_len = 0;
        }
    }

    // returns a copy of a node whose pending copy is appended to its chain (see commit_copy)
    node_t with_committed_copy(node_t node) const
    {
        commit_copy(node);
        return node;
    }

    // returns a node with further outer symbols: the one whose occurrences are selected ones of its string (see apm_selection)
    template <typename selection_t>
    node_t with_outer_symbols(const node_t& node, const selection_t& strings, const typename selection_t::selected_t& selected) const;

    // appends a matched symbol that equals P[pos] (dir == LEFT: prepends it): to the pending copy if pos continues it,
    // else as a new pending copy (after committing the old one)
    void append_pattern_symbol(node_t& node, uint64_t pos, direction_t dir) const;

    /**
     * @brief appends the symbol of the last extension of a node in direction dir: to the pending copy if it continues
     *        the copy, else as a new pending copy of P[j] for the position j with P[j] = the symbol that is closest to
     *        the position of P on the diagonal of the node (at most _max_diagonal_shift positions away), else as a
     *        literal
     * @param node the node
     * @param part the part of the current step
     * @param dir the direction of the step
     */
    void append_last_symbol(node_t& node, const directional_substring<inp_t>& part, direction_t dir) const;

    /**
     * @brief decodes the matched string of a chain of pieces
     * @param P the pattern
     * @param last the index of the last piece of the chain
     * @param out is set to the string, in text order
     */
    void decode_matched_string(const inp_t& P, uint64_t last, inp_t& out) const;

    // returns a function that decodes the matched string of a node (see apm_selection::select)
    auto string_decoder(const inp_t& P) const
    {
        return [this, &P, text = inp_t()](const node_t& node) mutable -> std::span<const uint8_t> {
            decode_matched_string(P, node.last_piece_idx(), text);
            return text;
        };
    }

    // ############################# INTERNAL METHODS: REPORTING #############################

    // returns a symbol that does not occur in the text
    uint8_t symbol_not_in_text() const
    { return uint8_t(std::ranges::find(_index.forward_index().map_int(), 0) - _index.forward_index().map_int().begin()); }

    // returns whether a text symbol matches P[pos]; with an error model, also whether it is a free symbol of this position
    bool matches(const inp_t& P, uint64_t pos, uint8_t sym) const
    { return P[pos] == sym || (_params.costs != nullptr && _params.costs->is_free(pos, _params.costs->rank(sym))); }

    // returns the cost of each error without an error model or with one in which all errors have the same cost
    uint64_t cost_of_error() const { return _params.costs == nullptr ? 1 : _params.costs->uniform_cost(); }

    // an occurrence of P in a string: string[first, first + len) has err errors
    struct aligned_t {
        uint64_t err;
        uint64_t first;
        uint64_t len;
    };

    // the edit-distance matrices with which P is aligned against strings (see align_string): with P and with P without its first symbol
    template <typename word_t>
    struct align_matrices_t {
        edit_distance_matrix<word_t> whole, without_first;
    };

    // sets the input of the matrices
    template <typename word_t>
    void set_align_matrices(align_matrices_t<word_t>& matrices, const inp_t& P) const;

    /**
     * @brief finds the prefix of a string against which P has the alignment with the fewest errors (the shortest one on ties, so the
     *        alignment does not end with a deletion), and removes the symbols from its start that this alignment deletes before the first
     *        symbol of P; the rest has exactly the returned number of errors
     * @tparam word_t word type of the edit-distance matrices
     * @param matrices the matrices of P (see set_align_matrices)
     * @param P the pattern
     * @param string the symbols of the string
     * @param k the largest number of errors
     * @return the occurrence, with more than k errors if there is none with at most k errors
     */
    template <typename word_t>
    aligned_t align_string(align_matrices_t<word_t>& matrices, const inp_t& P, std::span<const uint8_t> string, uint64_t k) const;

    /**
     * @brief adds the occurrence of P in the string of each context found by search (see align_string) to strings if it has at most k
     *        errors
     * @tparam word_t word type of the edit-distance matrix
     * @param contexts the contexts
     * @param P the pattern
     * @param k the largest number of errors
     * @param strings the strings
     */
    template <typename word_t>
    void add_strings(const std::vector<node_t>& contexts, const inp_t& P, uint64_t k, strings_t& strings) const;

    /**
     * @brief finds the strings of the occurrences of P and selects the occurrences that are reported
     * @param P the pattern
     * @param scheme the search scheme
     * @return the contexts found by the search and the strings, which refer to them and are valid until the next query of the thread
     */
    std::pair<std::vector<node_t>, const strings_t&> select_strings(const inp_t& P, const search_scheme_t& scheme) const;

    /**
     * @brief reports the selected occurrences of strings
     * @tparam mode whether each occurrence is reported with a CIGAR index
     * @tparam align_fnc_t type of the function align
     * @tparam report_fnc_t type of the report function
     * @param strings the strings
     * @param align called as align(x, cigar) once for each string x with a selected occurrence; returns the number of errors (or the cost)
     *        of its occurrences and sets cigar to their CIGAR, if cigar is not nullptr
     * @param report the report function
     * @return in CIGAR mode, the CIGARs (one per string with a selected occurrence); empty in NO_CIGAR mode
     */
    template <cigar_mode_t mode, typename align_fnc_t, typename report_fnc_t>
    std::vector<cigar_t<uint8_t>> report_strings(const strings_t& strings, align_fnc_t align, report_fnc_t& report) const;

    // ############################# INTERNAL METHODS: SEARCH #############################

    /**
     * @brief extends the context of a node in direction dir by each symbol except the separator: if it has one
     *        extension, the node becomes its child in place (see descend) and true is returned; else push(child) is
     *        called for each extension in the order of the symbols (see apm_dfs_children), where child is a child of
     *        the node (see child_of), and false is returned
     * @tparam push_fnc_t type of the function push
     * @param node the node
     * @param dir the direction
     * @param push the function called for each extension that is pushed
     * @return whether the node became its child
     */
    template <typename push_fnc_t>
    bool extend_node(node_t& node, direction_t dir, push_fnc_t& push) const;

    /**
     * @brief sets the input of a matrix to a part; with an error model, a free symbol of a position is treated as
     *        equal to its symbol in P
     * @tparam matrix_word_t word type of the matrix
     * @param matrix the matrix
     * @param part the part
     */
    template <typename matrix_word_t>
    void set_matrix_input(edit_distance_matrix<matrix_word_t>& matrix, const directional_substring<inp_t>& part) const;

    /**
     * @brief executes a search scheme
     * @tparam matrix_word_t word type of the edit-distance matrices
     * @param P the pattern
     * @param scheme the search scheme
     * @param bounds [0..scheme.p] part i is P[bounds[i], bounds[i + 1])
     * @return the contexts found by the searches, without duplicates
     */
    template <typename matrix_word_t>
    node_set_t search(const inp_t& P, const search_scheme_t& scheme, std::vector<uint64_t> bounds) const;

    /**
     * @brief matches the part of step p_idx from a context: a depth-first search over the extensions in the direction
     *        of the step computes the rows of the matrix of the part (see branch_and_bound); the descendants carried from step p_idx - 1
     *        (see cluster_t::choose_center) are the first rows
     * @tparam matrix_word_t word type of the edit-distance matrix
     * @param node the context
     * @param p_idx the index of the step
     * @param data the data structures of the search
     * @param descendants the descendants; only if the step has the direction of step p_idx - 1
     * @param dists the error count of node and the distances of the descendants, i.e., the first column of the matrix (empty: only the
     *        error count of node)
     */
    template <typename matrix_word_t>
    void search_part(node_t& node, uint64_t p_idx, search_data_t<matrix_word_t>& data, std::span<const node_t> descendants = {},
        std::span<const uint16_t> dists = {}) const;

    /**
     * @brief adds a context at which the last step of a search ends to the result; of two contexts of the same string,
     *        the one with fewer errors is kept, on ties (LOCATE) the one whose last extension is to the left
     * @param result the contexts found by the searches
     * @param node the context, without a pending copy (see commit_copy)
     */
    static void add_result(node_set_t& result, const node_t& node);

    /**
     * @brief continues the search from the final column of a part on one path
     *
     * After the last step, the local minima of the final column are added to the result. At an outer part or before a
     * direction switch, the next step starts at each local minimum, else at the cell chosen by
     * cluster_t::choose_center, with the cells after it as descendants.
     * @tparam matrix_word_t word type of the edit-distance matrix
     * @param cluster the final column
     * @param p_idx the index of the step
     * @param data the data structures of the search
     * @param remaining_descendants the descendants of step p_idx that are not yet rows of its matrix
     */
    template <typename matrix_word_t>
    void flush_cluster(cluster_t& cluster, uint64_t p_idx, search_data_t<matrix_word_t>& data,
        std::span<const node_t> remaining_descendants = {}) const;

    /**
     * @brief computes the row of a node in the matrix of the part (the row node.match_len()); if the row has a cell in
     *        the final column, the cell is set in the cluster, and the cluster is flushed (see flush_cluster) if the
     *        cell is terminal: no cell of the row has at most k_max errors, only deletions remain (see
     *        edit_distance_matrix::only_vertical_gaps_left), or the context cannot be extended
     * @tparam matrix_word_t word type of the edit-distance matrix
     * @param matrix the matrix of the part of step p_idx
     * @param cluster the final column
     * @param node the node
     * @param p_idx the index of the step
     * @param data the data structures of the search
     * @param remaining_descendants see flush_cluster
     * @return true <=> the node is not extended (no cell of the row has at most k_max errors, or the cluster was
     *         flushed)
     */
    template <typename matrix_word_t>
    bool branch_and_bound(edit_distance_matrix<matrix_word_t>& matrix, cluster_t& cluster, const node_t& node,
        uint64_t p_idx, search_data_t<matrix_word_t>& data, std::span<const node_t> remaining_descendants = {}) const;

    // ############################# INTERNAL METHODS: ERROR MODELS #############################

    /**
     * @brief select_strings with the error model params.costs, if not all errors have the same cost (see apm_costs_t::is_uniform): every
     *        selected occurrence has the cost of a valid alignment of P as its number of errors. If no error is possible at the last symbol
     *        of P (see apm_costs_t::exact_last), one occurrence is selected for every position at which a valid alignment ends, with the
     *        smallest cost of these alignments; else if no error is possible at its first symbol (see apm_costs_t::exact_first), one for
     *        every position at which a valid alignment starts. Otherwise, for every valid alignment that starts at a position p, an
     *        occurrence with at most its cost is selected at most 2 * max_errors() + 1 positions away.
     *
     * The contexts are computed with search_model, which drops contexts that are covered by others. A string has the cost that search_model
     * has computed if the labels are exact (see apm_costs_t::has_exact_labels); else P is aligned against the string of each context (see
     * add_aligned_strings). Without an exact first or last symbol, search_model can have discarded the cheapest alignment of a string if an
     * alignment of another string covers it (see apm_selection::may_have_better_value).
     * @param P the pattern
     * @param scheme the search scheme (its k must be at least params.costs->max_errors())
     * @param strings the strings, of which there is none yet
     * @return the contexts, to which the strings refer
     */
    std::vector<node_t> select_strings_model(const inp_t& P, const search_scheme_t& scheme, strings_t& strings) const;

    /**
     * @brief adds the string of each context to strings if P has a valid alignment against it
     * @param nodes the contexts
     * @param P the pattern
     * @param part whether P is aligned against the whole string, or against a prefix with the smallest cost, which is then the occurrence
     *        string
     * @param strings the strings
     */
    void add_aligned_strings(const std::vector<node_t>& nodes, const inp_t& P, apm_window_part_t part, strings_t& strings) const;

    /* returns the largest distance between the ends of two text strings at the end of P in direction dir for which one of them can
       replace the other: if the occurrences are reported by their ends (see select_strings_model), none at the last symbol of P; if they
       are reported by their starts, none at the first one; else at the first one, the largest number of insertions and deletions;
       without exact labels, none */
    static uint64_t max_end_shift(const apm_costs_t& costs, direction_t dir)
    {
        if (!costs.has_exact_labels()) return 0;
        const bool by_end = costs.exact_last(), by_start = !by_end && costs.exact_first();
        if (by_end || by_start) return dir == (by_end ? LEFT : RIGHT) ? std::numeric_limits<uint64_t>::max() : 0;
        return dir == RIGHT ? std::numeric_limits<uint64_t>::max() : costs.max_indels();
    }

    /* returns whether a text string that replaces another one at the end of P in direction dir (see max_end_shift) can have another
       position by which the occurrences are reported (see select_strings_model): then the distance between their ends is limited. Else an
       alignment with the fewest errors among those with the same reported position and at most the same cost is replaced by
       one with the same number of errors */
    static bool moves_position(const apm_costs_t& costs, direction_t dir)
    {
        const uint64_t max_shift = max_end_shift(costs, dir);
        return 0 < max_shift && max_shift < std::numeric_limits<uint64_t>::max();
    }

    /**
     * @brief inserts a context into the contexts of a step, or adds labels to the context of its string
     * @tparam counters_t the type of the packed counters (see apm_costs_t::counter_words)
     * @param contexts the contexts
     * @param node the context
     * @param labels the labels; without a label, the context is not inserted
     * @param band the dynamic program over the labels
     */
    template <typename counters_t>
    void insert_labels(labeled_contexts_t<counters_t>& contexts, const node_t& node,
        std::span<const apm_label_t<counters_t>> labels, const apm_label_band<counters_t>& band) const;

    /**
     * @brief inserts the alignments of the pending nodes [beg, end) of the path of extend_by_part (see insert_labels)
     * @tparam counters_t the type of the packed counters (see apm_costs_t::counter_words)
     * @param beg first index in path.pending
     * @param end end of the indices (exclusive)
     * @param target the contexts after the step
     * @param band the dynamic program over the labels
     * @param path the path
     */
    template <typename counters_t>
    void insert_pending(uint64_t beg, uint64_t end, labeled_contexts_t<counters_t>& target, const apm_label_band<counters_t>& band,
        labeled_path_t<counters_t>& path) const;

    /**
     * @brief selects the text strings that the search continues after a step that reaches an end of P at which text strings can replace
     *        each other (see max_end_shift): a label of a string is not needed for its occurrences that lie in those of a longer string
     *        with a label that is not worse. If these are most of its occurrences, the label is kept only for the other ones, whose contexts
     *        have outer symbols (see apm_selection)
     * @tparam counters_t the type of the packed counters (see apm_costs_t::counter_words)
     * @param contexts the contexts after the step
     * @param P the pattern
     * @param dir the direction of the step
     * @param max_shift the largest distance between the ends of two such strings (see max_end_shift)
     * @param band the dynamic program over the labels
     */
    template <typename counters_t>
    void select_at_end(labeled_contexts_t<counters_t>& contexts, const inp_t& P, direction_t dir, uint64_t max_shift,
        const apm_label_band<counters_t>& band) const;

    /**
     * @brief handles the alignments of the whole part that end in a row of extend_by_part, if no text strings replace each other after
     *        the part (see max_end_shift): those that no alignment in a previous row replaces become pending, and those of the pending
     *        nodes that they replace are discarded
     * @tparam counters_t the type of the packed counters (see apm_costs_t::counter_words)
     * @param node the node of the row
     * @param row the row
     * @param k_min, min_replacing, target, band, path see extend_by_part
     */
    template <typename counters_t>
    void add_final_labels(const node_t& node, uint64_t row, uint64_t k_min, const min_replacing_errors_t& min_replacing,
        labeled_contexts_t<counters_t>& target, const apm_label_band<counters_t>& band, labeled_path_t<counters_t>& path) const;

    /**
     * @brief inserts the alignments of the whole part that end in a row of extend_by_part at an end of P at which text strings can replace
     *        each other (see max_end_shift), except those that an alignment in a previous row replaces
     * @tparam counters_t the type of the packed counters (see apm_costs_t::counter_words)
     * @param node the node of the row
     * @param row the row
     * @param labels the labels of these alignments
     * @param max_shift, target, band, path see extend_by_part
     */
    template <typename counters_t>
    void add_labels_at_end(const node_t& node, uint64_t row, std::span<const apm_label_t<counters_t>> labels, uint64_t max_shift,
        labeled_contexts_t<counters_t>& target, const apm_label_band<counters_t>& band, labeled_path_t<counters_t>& path) const;

    /**
     * @brief executes the searches of an error model whose errors do not all have the same cost (see apm_model_plan); each
     *        context stores the labels of the alignments of its text string (see apm_label_t), and a context without a label within
     *        the bounds is discarded; for every valid alignment, the result contains the text string of the alignment or of one that
     *        covers it (see max_end_shift), with the smallest cost of its alignments that are not covered as its error count (see
     *        apm_costs_t::has_exact_labels)
     *
     * After a step, a label is only kept if no alignment that ends at most max_indels() text symbols before or after it and
     * continues with one gap can replace it (see apm_label_band::is_replaced_by_shorter and replaces_shorter).
     * @tparam matrix_word_t word type of the edit-distance matrices
     * @tparam counters_t the type of the packed counters (see apm_costs_t::counter_words)
     * @param P the pattern
     * @param scheme the search scheme
     * @return the contexts of the text strings, with their matched strings
     */
    template <typename matrix_word_t, typename counters_t>
    std::vector<node_t> search_model(const inp_t& P, const search_scheme_t& scheme) const;

    /**
     * @brief matches a part from a context: inserts every context at which the part ends with a label with an error count
     *        in [k_min, k_max] that cannot be replaced (see search_model) into target
     * @tparam matrix_word_t word type of the matrix
     * @tparam counters_t the type of the packed counters (see apm_costs_t::counter_words)
     * @param context the context
     * @param part the part, read in the direction dir
     * @param dir the direction of the step
     * @param k_min the lower bound of the step
     * @param min_replacing the smallest numbers of errors of the alignments that replace other ones at the end of the part
     * @param k_max the upper bound of the step
     * @param max_shift if the part ends at an end of P, an alignment is discarded if another one on its path that is not worse
     *        (see apm_label_band::covers) ends at most max_shift rows before it; 0: no alignment is discarded
     * @param depth a context of step_contexts that this search reaches at most depth symbols after context is continued in
     *        this search and marked as covered
     * @param step_contexts the contexts of the step, which contain context
     * @param target the contexts after the step
     * @param matrix the edit-distance matrix of the part read in the direction dir; a node without a cell with at most k_max
     *        errors in it is not extended
     * @param band the dynamic program over the labels, set to the part
     * @param path the buffers of the depth-first search (its stack is empty)
     */
    template <typename matrix_word_t, typename counters_t>
    void extend_by_part(const labeled_context_t& context, const directional_substring<inp_t>& part, direction_t dir,
        uint64_t k_min, const min_replacing_errors_t& min_replacing, uint64_t k_max, uint64_t max_shift, uint64_t depth,
        labeled_contexts_t<counters_t>& step_contexts,
        labeled_contexts_t<counters_t>& target, edit_distance_matrix<matrix_word_t>& matrix, apm_label_band<counters_t>& band,
        labeled_path_t<counters_t>& path) const;

public:
    // ############################# CONSTRUCTORS #############################

    /**
     * @brief constructs the queries on an index
     * @param index the index
     * @param params query parameters
     */
    apm_edit(const idx_t& index, apm_params_t params = {}) : base_t(index, params)
    {
        // in the edit-distance matrices, the symbols are ranked with the map of the bytes (see move_r::map_int)
        if (!index.forward_index().byte_alphabet)
            throw std::invalid_argument("apm_edit: the index does not have a byte alphabet (see move_r::byte_alphabet)");
    }

    // ############################# QUERY METHODS #############################

    /**
     * @brief locates P with at most k errors (with an error model, see select_strings_model); each position is reported at most
     *        once
     *
     * Every reported (pos, len, err) has ed(P, T[pos, pos + len)) = err <= k, with an alignment that does not start or
     * end with a deletion (as with an error model). For every p' and L with ed(P, T[p', p' + L)) = e <= k, an occurrence
     * with at most e errors is reported at most 2k + 1 positions away from p'.
     * @tparam mode whether each occurrence is reported with a CIGAR index
     * @tparam report_fnc_t type of the report function (called with {pos, len, err} or, in CIGAR mode,
     *         {pos, len, err, cigar index})
     * @param P the pattern; throws std::invalid_argument if P.size() + k > aprx_occ_max_len
     * @param scheme the search scheme (provides k)
     * @param report the report function
     * @return in CIGAR mode, the CIGARs (one per text string with a reported occurrence); empty in NO_CIGAR mode
     */
    template <cigar_mode_t mode = NO_CIGAR, typename report_fnc_t>
    std::vector<cigar_t<uint8_t>> locate(const inp_t& P, const search_scheme_t& scheme, report_fnc_t report) const;

    /**
     * @brief counts the occurrences that locate reports by their numbers of errors, without computing their positions
     * @param P the pattern; throws std::invalid_argument if P.size() + k > aprx_occ_max_len or with an error model
     *        (params.costs)
     * @param scheme the search scheme (provides k)
     * @return [0..k] h[e] is the number of these occurrences with e errors
     */
    std::vector<uint64_t> count_histogram(const inp_t& P, const search_scheme_t& scheme) const;

    // returns the sum of count_histogram(P, scheme)
    uint64_t count(const inp_t& P, const search_scheme_t& scheme) const
    {
        uint64_t count = 0;
        for (uint64_t c : count_histogram(P, scheme)) count += c;
        return count;
    }

    /**
     * @brief returns the contexts found by the search scheme (without the occurrences at the text ends), without
     *        duplicates; each stores its matched string
     * @param P the pattern
     * @param scheme the search scheme
     */
    node_set_t search(const inp_t& P, const search_scheme_t& scheme) const
    {
        const uint64_t m = P.size();
        if (m > 0 && !fits_search_scheme(m, scheme)) throw std::invalid_argument(too_short_for_scheme("the pattern", m, scheme));
        // with free symbols, the parts are those of the search with an error model (see apm_model_plan::scheme_bounds)
        const bool has_free = m > 0 && _params.costs != nullptr && _params.costs->has_free();
        const std::vector<uint64_t> bounds = has_free ? apm_model_plan<idx_t, query_support>(_index, P, scheme, _params).scheme_bounds()
            : equal_part_bounds(m, scheme.p);
        return with_edit_distance_word(scheme.k, [&]<typename word_t>() { return search<word_t>(P, scheme, bounds); });
    }
};

#include <move_rb/apm/edit.tpp>
#include <move_rb/apm/model/edit_search.tpp>

#endif // MOVE_R_MOVE_RB_APM_EDIT_HPP
