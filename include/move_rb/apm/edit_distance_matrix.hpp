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
 * @file edit_distance_matrix.hpp
 * @brief banded bit-parallel edit-distance matrix (Myers) between an input and a query, computed row by row
 */

#ifndef MOVE_R_MOVE_RB_APM_EDIT_DISTANCE_MATRIX_HPP
#define MOVE_R_MOVE_RB_APM_EDIT_DISTANCE_MATRIX_HPP

#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <ranges>
#include <span>
#include <tuple>
#include <vector>
#include <cmath>
#include <sstream>
#include <string>

#include <move_rb/apm/wide_word.hpp>
#include <misc/directional_substring.hpp>
#include <misc/utils.hpp>

// the default function matches of set_input: each input symbol matches only itself
struct no_extra_matches_t {
    template <typename report_fnc_t>
    void operator()(uint64_t, report_fnc_t&&) const {}
};

/**
 * @brief banded edit-distance matrix between a fixed input (columns) and a query (rows), computed row by row with the
 *        bit-parallel algorithm of Myers (J. ACM 46(3), 1999) and Hyyrö; a row stores only the cells of the band around
 *        the main diagonal, in one word (as in Columba)
 *
 * The band of row i consists of the cells (i, j) with i - band_left() <= j <= i + band_right() (2k + 1 cells for a
 * query with at most k errors and the default first column). The rows are grouped into blocks of half_word rows. Bit x
 * of the word of row i in block b = i / half_word corresponds to column x + b * half_word - first_col_bits + 1 (i.e.,
 * to input position x + b * half_word - first_col_bits); the cell (i, i) of the main diagonal is at bit
 * (i mod half_word) + block_diag_bit. Row 0 also has cells left of column 0: the cell (0, -d) has the distance of the
 * cell (d, 0) of the first column, since every query symbol with a rank matches the columns up to 0 (see
 * _match_masks), so that these distances are copied along the diagonals (see init).
 * @tparam word_t unsigned type of the word storing a row of the band (uint64_t, uint128_t or a wide_word)
 */
template <typename word_t>
class edit_distance_matrix {
    static_assert(std::is_same_v<word_t, uint64_t> || std::is_same_v<word_t, uint128_t>
        || std::is_same_v<word_t, wide_word<256>> || std::is_same_v<word_t, wide_word<512>>
        || std::is_same_v<word_t, wide_word<1024>> || std::is_same_v<word_t, wide_word<2048>>
        || std::is_same_v<word_t, wide_word<4096>>);

public:
    // ############################# TYPES AND PARAMETERS #############################

    using pos_t = uint32_t; // type of a row, of a column and of a number of rows or columns

    static constexpr uint16_t bits_per_word = sizeof(word_t) * 8;
    static constexpr uint16_t half_word = bits_per_word / 2; // number of rows of a block
    static constexpr uint16_t max_supported_errors = (bits_per_word - half_word - 2) / 3; // maximum supported number of errors
    static constexpr uint16_t first_col_bits = 2 * max_supported_errors + 1; // number of bits of row 0 up to column 0 (the first column)
    static constexpr uint16_t block_diag_bit = 2 * max_supported_errors; // bit of the main diagonal in the first row of a block

protected:
    // a row i of the band (HP and HN of Myers/Hyyrö): the horizontal delta of a cell (i, j) is its distance minus the
    // distance of the cell (i, j - 1)
    struct row_state_t {
        word_t dh_pos; // HP: the bits of the cells whose horizontal delta is +1
        word_t dh_neg; // HN: the bits of the cells whose horizontal delta is -1
        word_t last_active_bit; // the bit of the rightmost cell of the band with a distance <= _k_max (one set bit)
        pos_t diag_distance; // the distance in the cell (i, i) on the main diagonal
    };

    // ############################# VARIABLES #############################

    uint16_t _sigma = 0; // number of symbols with a rank (see _symbol_rank)
    uint16_t _k_max = 0; // maximum number of errors of the current query
    pos_t _num_rows = 0; // number of rows (the band of every later row lies right of the last column)
    pos_t _num_cols = 0; // number of columns (input length + 1)
    pos_t _band_left = 0; // number of columns of the band left of the main diagonal
    pos_t _band_right = 0; // number of columns of the band right of the main diagonal (further right, all distances exceed _k_max)

    // maps a byte to its rank in [1.._sigma], or to 0 if it has no rank (see set_input)
    const std::vector<uint8_t>* _symbol_rank = nullptr;

    // the rows of the band: [0.._num_rows-1] _rows[i] is row i (after i symbols of the query)
    std::vector<row_state_t> _rows;

    /* the input positions that match each symbol, per block: [0..(number of blocks) * _sigma - 1] bit x of
       _match_masks[b * _sigma + c] is 1 <=> the input position of bit x in block b (see the class description) has
       rank c + 1, matches rank c + 1 (see set_input), or lies before the input (the columns up to 0) */
    std::vector<word_t> _match_masks;

    // ############################# INTERNAL METHODS #############################

    void resize_rows(pos_t num) { _rows.resize(num); }

    // maps a query symbol to its zero-based index in the _match_masks of a block (uint8_t(-1) if it has no rank)
    template <typename sym_t>
    uint8_t map_sym(sym_t sym) const { return (*_symbol_rank)[std::bit_cast<uint8_t>(sym)] - 1; }

public:
    // ############################# CONSTRUCTORS #############################

    edit_distance_matrix() = default;

    // ############################# MISC PUBLIC METHODS #############################

    // returns the number of columns of the matrix (input length + 1)
    pos_t num_cols() const { return _num_cols; }

    // returns the number of rows of the matrix
    pos_t num_rows() const { return _num_rows; }

    // returns whether an input has been set (see set_input)
    bool is_initialized() const { return !_match_masks.empty(); }

    // returns the number of rows whose band contains a cell of the last column
    pos_t last_col_size() const { return _band_right + _band_left + 1; }

    // returns the number of columns of the band left of the main diagonal (see init)
    pos_t band_left() const { return _band_left; }

    // returns the number of columns of the band right of the main diagonal (see init)
    pos_t band_right() const { return _band_right; }

    // returns whether the band in row i contains a cell of the last column (i.e., the whole input is matched)
    bool is_in_final_column(const pos_t i) const { return i >= num_rows() - last_col_size(); }

    // ############################# CONSTRUCTION METHODS #############################

    /**
     * @brief sets the input (the columns of the matrix) and precomputes its _match_masks
     * @tparam inp_t type of the sequence underlying the input
     * @tparam match_fnc_t type of matches
     * @param input the input
     * @param sigma the number of symbols with a rank
     * @param symbol_rank [0..255] symbol_rank[c] is the rank in [1..sigma] of the byte c, or 0 if c has no rank
     * @param matches called as matches(pos, report) for the position pos of an input symbol in the underlying
     *        sequence; it calls report(rank) for each further rank that matches that symbol
     */
    template <typename inp_t, typename match_fnc_t = no_extra_matches_t>
    void set_input(const directional_substring<inp_t>& input, uint16_t sigma, const std::vector<uint8_t>& symbol_rank, match_fnc_t matches = {})
    {
        assert(input.size() <= std::numeric_limits<pos_t>::max() - first_col_bits);
        _sigma = sigma;
        _symbol_rank = &symbol_rank;
        _num_cols = input.size() + 1;
        _num_rows = 2 * max_supported_errors + _num_cols;
        const uint64_t num_blocks = (uint64_t(_num_rows) + half_word - 1) / half_word;
        _match_masks.resize(num_blocks * sigma);

        // block 0: the lowest first_col_bits bits (the columns up to 0) are set for every symbol, the remaining bits
        // belong to the first input symbols
        word_t low_ones = (word_t(1) << first_col_bits) - word_t(1);
        std::fill(_match_masks.begin(), _match_masks.begin() + sigma, low_ones);
        word_t bit = word_t(1) << first_col_bits;
        const uint64_t j_end = std::min<uint64_t>(input.size(), bits_per_word - first_col_bits);

        for (uint64_t j = 0; j < j_end; j++) {
            uint8_t rank = symbol_rank[std::bit_cast<uint8_t>(input[j])];
            if (rank != 0) _match_masks[rank - 1] |= bit;
            matches(input.pos(j), [&](uint8_t r) { _match_masks[r - 1] |= bit; });
            bit <<= 1;
        }

        // each further block is the previous block shifted right by half_word bits, with the next half_word input
        // symbols in its upper half
        for (uint64_t block = 1; block < num_blocks; block++) {
            uint64_t base = block * sigma;
            uint64_t prev = base - sigma;

            for (uint64_t c = 0; c < sigma; c++) {
                _match_masks[base + c] = _match_masks[prev + c] >> half_word;
            }

            bit = word_t(1) << (bits_per_word - half_word);
            const uint64_t j_beg = bits_per_word - first_col_bits + (block - 1) * half_word;
            const uint64_t block_end = std::min<uint64_t>(input.size(), j_beg + half_word);

            for (uint64_t j = j_beg; j < block_end; j++) {
                uint8_t rank = symbol_rank[std::bit_cast<uint8_t>(input[j])];
                if (rank != 0) _match_masks[base + rank - 1] |= bit;
                matches(input.pos(j), [&](uint8_t r) { _match_masks[base + r - 1] |= bit; });
                bit <<= 1;
            }
        }
    }

    /**
     * @brief initializes the matrix for a query with at most k_max errors
     * @param k_max maximum number of errors (k_max <= max_supported_errors)
     * @param init_dists (optional) the distances in the first column, e.g. to continue the band of an adjacent matrix
     *        (empty: 0, 1, 2, ...): init_dists[i] is the distance in cell (i, 0) for i in [0..init_dists.size()-1], and
     *        the distances in the rows below grow by 1 per row. Consecutive distances differ by at most 1, and the
     *        first and the last one are at most k_max.
     * @param min_band_left (optional) the band contains at least this many columns left of the main diagonal (see
     *        add_alignment_start)
     */
    void init(uint16_t k_max, std::span<const uint16_t> init_dists = {}, pos_t min_band_left = 0)
    {
        assert(k_max <= max_supported_errors);
        assert(is_initialized());
        assert(init_dists.empty() || init_dists.front() <= k_max);
        assert(init_dists.empty() || init_dists.back() <= k_max);

        _k_max = k_max;
        _band_left = init_dists.empty() ? k_max : init_dists.size() - 1 + k_max - init_dists.back();
        _band_left = std::max(_band_left, min_band_left);
        assert(_band_left <= 2 * max_supported_errors);
        _num_rows = _band_left + _num_cols;
        resize_rows(_num_rows);
        _rows[0].diag_distance = init_dists.empty() ? 0 : init_dists[0];
        _band_right = k_max - _rows[0].diag_distance;

        if (_band_left + _band_right + 1 > _num_rows) {
            _num_rows = _band_left + _band_right + 1;
            resize_rows(_num_rows);
        }

        /* row 0 by default: right of column 0, the distances grow by 1 per column (horizontal delta +1); the cells up
           to column 0 stand for the first column, whose distances grow by 1 per row (horizontal delta -1) */
        _rows[0].dh_pos = (~word_t(0)) << first_col_bits;
        _rows[0].dh_neg = ~_rows[0].dh_pos;

        // encode the given first-column distances as horizontal deltas (the cell (0, -i) stands for the cell (i, 0))
        const uint64_t i_max = std::min<uint64_t>(init_dists.size(), first_col_bits + 1);
        word_t bit = word_t(1) << first_col_bits;

        for (uint64_t i = 1; i < i_max; i++) {
            bit >>= 1;

            if (init_dists[i] < init_dists[i - 1]) {
                _rows[0].dh_pos ^= bit;
                _rows[0].dh_neg ^= bit;
            } else if (init_dists[i] == init_dists[i - 1]) {
                _rows[0].dh_neg ^= bit;
            }
        }

        _rows[0].last_active_bit = word_t(1) << (block_diag_bit + _band_right);
    }

    // ############################# COMPUTING ROWS #############################

    /**
     * @brief computes row i from row i-1 for the next query symbol
     * @tparam sym_t symbol type (one byte)
     * @param i [1..num_rows()-1] row to compute
     * @param sym next query symbol
     * @return false if all distances of the band in row i exceed _k_max, else true
     */
    template <typename sym_t>
    bool compute_row(pos_t i, sym_t sym)
    {
        assert(i > 0);
        assert(i < _num_rows);
        assert(is_initialized());

        const uint64_t block = i / half_word;
        const uint16_t offset = i % half_word;

        /* HP, HN, D0, VP and VN as in Myers/Hyyrö; D0: the bits of the cells whose diagonal delta is 0, i.e., whose distance
           is the distance of the cell (i - 1, j - 1); Eq: the bits of the columns that match sym (see _match_masks) */
        word_t& HP = _rows[i].dh_pos;
        word_t& HN = _rows[i].dh_neg;
        word_t& last_active_bit = _rows[i].last_active_bit;
        const uint8_t rank = map_sym(sym);
        const word_t Eq = (rank == uint8_t(-1)) ? word_t(0) : _match_masks[block * _sigma + rank];

        // copy row i-1; the band advances by one bit per row
        HP = _rows[i - 1].dh_pos;
        HN = _rows[i - 1].dh_neg;
        last_active_bit = _rows[i - 1].last_active_bit << 1;

        // row i is the first row of a block: shift out the lower half of the word
        if (offset == 0) {
            HP >>= half_word;
            HN >>= half_word;
            last_active_bit >>= half_word;
        }

        // bit-parallel update of Myers/Hyyrö
        const word_t D0 = (((Eq & HP) + HP) ^ HP) | Eq | HN;
        word_t VP = HN | ~(D0 | HP);
        word_t VN = D0 & HP;
        HP = (VN << 1) | ~(D0 | (VP << 1));
        HN = (D0 & (VP << 1));

        // the distance on the diagonal increases by one, unless its diagonal delta is 0
        const uint16_t diag_bit = offset + block_diag_bit;
        _rows[i].diag_distance = _rows[i - 1].diag_distance + (test_bit(D0, diag_bit) ? 0 : 1);

        // move last_active_bit to the rightmost band cell with a distance <= _k_max; return false if there is none
        if (!(D0 & last_active_bit)) {
            // the distance of the current cell minus _k_max
            uint16_t excess = 1;

            while (excess > 0) {
                if (HP & last_active_bit) excess--;
                if (HN & last_active_bit) excess++;
                if (test_bit(last_active_bit, diag_bit - _band_left)) return false;
                last_active_bit >>= 1;
            }
        }

        return true;
    }

    /**
     * @brief adds an alignment that starts in cell (i, 0) with distance dist: lowers the distance of every cell (i, j)
     *        of row i to at most dist + |j|; requires i < half_word (row i lies in the first block), and the band of
     *        row i must contain the cells (i, j) with 0 <= j <= _k_max - dist
     * @param i [0..num_rows()-1] a computed row
     * @param dist the distance of the new alignment in cell (i, 0), at most _k_max
     * @param is_active whether a distance of the band in row i is at most _k_max before the alignment is added
     */
    void add_alignment_start(pos_t i, uint16_t dist, bool is_active)
    {
        assert(i < _num_rows && i < half_word && dist <= _k_max);
        assert(i <= _band_left && dist + i + _band_right >= _k_max);
        row_state_t& row = _rows[i];
        const uint16_t diag_bit = i + block_diag_bit;
        const uint16_t start_bit = block_diag_bit; // the bit of the cell (i, 0)

        // the horizontal delta of the cell at bit b: its distance minus the distance of the cell at bit b - 1
        auto delta = [&](uint16_t b) { return int32_t(test_bit(row.dh_pos, b)) - int32_t(test_bit(row.dh_neg, b)); };

        // the distances of adjacent cells of a row differ by at most 1, so no distance is lowered if the one in cell (i, 0) is not
        const int32_t start_distance = int32_t((*this)(i, 0));
        if (start_distance <= dist) return;

        /* the distances on the new alignment grow by 1 per column away from column 0, so the lowered cells are those from the cell
           (i, 0) to both sides up to the first cell whose distance is at most the one on the new alignment: the bits [left, right];
           after is the distance of the cell at bit right + 1, before the one of the cell at bit left - 1 (if these cells exist) */
        uint16_t left = start_bit, right = start_bit;
        int32_t distance = start_distance, after = 0, before = 0;

        while (right + 1 < bits_per_word) {
            after = distance + delta(right + 1);
            if (after <= int32_t(dist) + (right + 1 - start_bit)) break;
            distance = after;
            right++;
        }

        distance = start_distance;

        while (left > 0) {
            before = distance - delta(left);
            if (before <= int32_t(dist) + (start_bit - (left - 1))) break;
            distance = before;
            left--;
        }

        // the bits [first, last] of a word
        auto bits = [](uint16_t first, uint16_t last) { return ((~word_t(0)) >> (bits_per_word - 1 - (last - first))) << first; };

        /* the horizontal deltas: -1 from the cell at bit left + 1 to the cell (i, 0), +1 after it up to the cell at bit right. The
           distance of the cell at bit left is lower by 1 than the one of the cell before it or equal to it (lower by 1 at bit 0,
           where the cell before it is taken to have a distance one higher); the one of the cell at bit right + 1 is higher by 1
           than the one of the cell at bit right or equal to it */
        const bool has_after = right + 1 < bits_per_word;
        const word_t changed = bits(left, has_after ? right + 1 : right);
        row.dh_pos &= ~changed;
        row.dh_neg &= ~changed;
        if (right > start_bit) row.dh_pos |= bits(start_bit + 1, right);
        if (left < start_bit) row.dh_neg |= bits(left + 1, start_bit);
        if (left == 0 || int32_t(dist) + (start_bit - left) < before) row.dh_neg |= word_t(1) << left;
        if (has_after && after > int32_t(dist) + (right - start_bit)) row.dh_pos |= word_t(1) << (right + 1);
        if (diag_bit <= right) row.diag_distance = pos_t(dist + i);

        // the rightmost cell of the band with a distance <= _k_max: the one before the alignment is added, or a lowered cell
        const uint16_t last_lowered = std::min<uint16_t>({right, uint16_t(start_bit + _k_max - dist), uint16_t(diag_bit + _band_right)});
        if (!is_active || !(row.last_active_bit >> last_lowered)) row.last_active_bit = word_t(1) << last_lowered;
    }

    // ############################# QUERY METHODS #############################

    /**
     * @brief returns the edit distance in cell (i, j), computed with O(1) word operations from the distance on the
     *        main diagonal and the horizontal deltas between the diagonal and column j
     * @param i [0..num_rows()-1] row
     * @param j [0..num_cols()-1] column
     */
    pos_t operator()(pos_t i, pos_t j) const
    {
        assert(i < _num_rows);
        assert(j < _num_cols);
        // bit range [lo, hi) of the horizontal deltas between the diagonal and column j
        const pos_t diag = (i % half_word) + block_diag_bit;
        const pos_t lo = (i > j) ? diag - (i - j) + 1 : diag + 1;
        const pos_t hi = (i > j) ? diag + 1 : diag + (j - i) + 1;
        word_t window = ((word_t(1) << (hi - lo)) - word_t(1)) << lo;
        int64_t neg = ::popcount(_rows[i].dh_neg & window);
        int64_t pos = ::popcount(_rows[i].dh_pos & window);
        return pos_t(int64_t(_rows[i].diag_distance) + ((i > j) ? (neg - pos) : (pos - neg)));
    }

    /**
     * @brief returns whether the distances of row i decrease by 1 per column from the left end of the band to the last
     *        column; then every later row has a larger distance in the last column, i.e. the alignments that end in the
     *        last column can only be continued with vertical gaps (query symbols aligned to no input symbol)
     * @param i [0..num_rows()-1] a row whose band contains a cell of the last column (see is_in_final_column)
     */
    bool only_vertical_gaps_left(pos_t i) const
    {
        assert(i < _num_rows && is_in_final_column(i));
        if (uint64_t(i) + first_col_bits < _num_cols) return false; // the last column lies outside every band of row i
        const pos_t block = i / half_word;
        const pos_t offset = i % half_word;
        // check whether dh_neg is set at all bits [lo, hi): from the cell after the left end of the band to the last column
        const pos_t lo = block_diag_bit - _band_left + offset + 1;
        const pos_t hi = block_diag_bit + _num_cols - block * half_word;
        return (((~_rows[i].dh_neg >> lo) << lo) << (bits_per_word - hi)) == word_t(0);
    }
};

// the largest number of errors of an edit-distance matrix with rows of 64, 128, 256, 512, 1024 and 2048 bits
inline constexpr int64_t edit_distance_max_errors_64 = edit_distance_matrix<uint64_t>::max_supported_errors;
inline constexpr int64_t edit_distance_max_errors_128 = edit_distance_matrix<uint128_t>::max_supported_errors;
inline constexpr int64_t edit_distance_max_errors_256 = edit_distance_matrix<wide_word<256>>::max_supported_errors;
inline constexpr int64_t edit_distance_max_errors_512 = edit_distance_matrix<wide_word<512>>::max_supported_errors;
inline constexpr int64_t edit_distance_max_errors_1024 = edit_distance_matrix<wide_word<1024>>::max_supported_errors;
inline constexpr int64_t edit_distance_max_errors_2048 = edit_distance_matrix<wide_word<2048>>::max_supported_errors;
// the largest number of errors of an edit-distance matrix
inline constexpr int64_t edit_distance_max_errors = edit_distance_matrix<wide_word<4096>>::max_supported_errors;
// the largest length of the input and of the query of a matrix: a row index plus first_col_bits must fit into a pos_t
inline constexpr int64_t edit_distance_max_length = std::numeric_limits<edit_distance_matrix<wide_word<4096>>::pos_t>::max()
    - edit_distance_matrix<wide_word<4096>>::first_col_bits;

/**
 * @brief calls fnc with the smallest word type of an edit-distance matrix for k errors
 * @tparam fnc_t type of fnc
 * @param k the number of errors, at most edit_distance_max_errors
 * @param fnc called as fnc.template operator()<word_t>()
 * @return the return value of fnc
 */
template <typename fnc_t>
inline decltype(auto) with_edit_distance_word(uint64_t k, fnc_t&& fnc)
{
    if (k <= uint64_t(edit_distance_max_errors_64)) return fnc.template operator()<uint64_t>();
    if (k <= uint64_t(edit_distance_max_errors_128)) return fnc.template operator()<uint128_t>();
    if (k <= uint64_t(edit_distance_max_errors_256)) return fnc.template operator()<wide_word<256>>();
    if (k <= uint64_t(edit_distance_max_errors_512)) return fnc.template operator()<wide_word<512>>();
    if (k <= uint64_t(edit_distance_max_errors_1024)) return fnc.template operator()<wide_word<1024>>();
    if (k <= uint64_t(edit_distance_max_errors_2048)) return fnc.template operator()<wide_word<2048>>();
    return fnc.template operator()<wide_word<4096>>();
}

#endif // MOVE_R_MOVE_RB_APM_EDIT_DISTANCE_MATRIX_HPP
