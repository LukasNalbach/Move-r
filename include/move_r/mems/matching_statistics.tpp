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
 * @file matching_statistics.tpp
 * @brief the methods of move_r_matching_statistics: the steps and the repositioning with the LCP minima
 */

#ifndef MOVE_R_MOVE_R_MEMS_MATCHING_STATISTICS_TPP
#define MOVE_R_MOVE_R_MEMS_MATCHING_STATISTICS_TPP

#include <stdexcept>
#include <iterator>
#include <tuple>
#include <type_traits>
#include <move_r/mems/matching_statistics.hpp>

template <typename index_t>
move_r_matching_statistics<index_t>::move_r_matching_statistics(const index_t& index)
{
    if (!index.M_LF().records_fit_one_word())
        throw std::invalid_argument("move_r_matching_statistics: M_LF cannot be read by a record_reader (see records_fit_one_word)");

    if (index.byte_alphabet)
        for (uint64_t b = 0; b < 256; b++) _internal_symbols[b] = uint8_t(index.map_symbol(uint8_t(b)));

    _step_data = { .mlf = index.M_LF().reader(), .lcp = index.LCP_minima().get_reader(index.M_LF().template row_width<0>()),
        .num_intervals = index.M_LF().num_intervals(), .internal_symbols = index.byte_alphabet ? _internal_symbols.data() : nullptr, .index = &index };
}

template <typename index_t>
typename move_r_matching_statistics<index_t>::state_t move_r_matching_statistics<index_t>::initial_state(
    const step_data_t& data, const void* pattern, uint64_t length, uint64_t* ms, uint64_t* occ)
{
    // the first position of the first input interval starts a BWT run
    state_t st { .pattern = pattern, .ms = ms, .occ = occ, .length = length, .remaining = length, .len = 0,
        .B = data.mlf.line(0), .j = 0, .o = 0, .record = 0, .pairs_idx = 0, .sample_source = 0, .steps_since_sample = 0, .phase = _check };
    st.record = data.mlf.record(st.B, 0);
    return st;
}

template <typename index_t>
template <uint8_t prefetch, bool locate, typename sym_t>
inline void move_r_matching_statistics<index_t>::advance(const step_data_t& data, state_t& st)
{
    const sym_t* pattern = static_cast<const sym_t*>(st.pattern);

    if (st.phase == _move) [[likely]] {
        st.o = data.mlf.finish_move(st.j, st.o, st.B, st.j, st.record);
        st.phase = _check;
    }

    while (st.remaining != 0) {
        const uint64_t c = internal_symbol(data, pattern[st.remaining - 1]);

        if (c == 0) [[unlikely]] {
            // the symbol does not occur in the text (0 is also the internal symbol of the terminator in L')
            st.ms[--st.remaining] = st.len = 0;
            if constexpr (locate) st.occ[st.remaining] = occ_none;
            continue;
        }

        if (c != data.mlf.sym(st.record)) {
            if constexpr (prefetch != 0) {
                // if the reposition may read the pairs of x, they are prefetched and read in the next advance
                if (st.phase == _check) {
                    if (data.lcp.prefetch_pairs(data.mlf, st.B, st.j, data.mlf.extras(st.B, st.j), st.len, st.pairs_idx)) [[unlikely]] {
                        st.phase = _reposition_with_pairs;
                        return;
                    }
                }
            }

            reposition<locate>(data, c, st);
        }

        st.ms[--st.remaining] = ++st.len;

        if constexpr (locate) st.occ[st.remaining] = st.steps_since_sample++ == 0 ? occ_sample_bit | st.sample_source : st.steps_since_sample;

        // a reposition in the next step reads the records of the input intervals around the image; the lines before and
        // after the lines read by the move query are prefetched after those lines
        uint64_t slot;
        st.o = data.mlf.start_move(st.o, st.record, slot);
        if constexpr (prefetch == 2) data.mlf.prefetch_after(slot, 2);
        st.j = slot;
        st.phase = _move;
        if constexpr (prefetch == 1) data.mlf.prefetch_before(slot, num_prefetched_records);
        if constexpr (prefetch == 2) data.mlf.prefetch_before(slot, move_cache_lines::max_records_per_line);
        return;
    }
}

template <typename index_t>
template <bool locate>
inline void move_r_matching_statistics<index_t>::reposition(const step_data_t& data, uint64_t c, state_t& st)
{
    const mlf_reader_t& mlf = data.mlf;
    const lcp_reader_t& lcp = data.lcp;
    const uint64_t len = st.len;
    const uint64_t* const B_x = st.B;
    const uint64_t j_x = st.j;
    const uint64_t x = mlf.line_index(B_x) * mlf.records_per_line + j_x;
    const uint64_t e_x = mlf.extras(B_x, j_x);
    const uint64_t top_x = lcp.bounded_top(mlf, B_x, j_x, e_x, len);
    // the minima of the pairs of x before and after the offset of the match; they are read only if they can be
    // smaller than the length of the match (min(x) is a lower bound of them)
    lcp_interval_minima::interior_t interior;

    if (st.phase == _reposition_with_pairs) [[unlikely]]
        interior = lcp.pairs_minima(st.pairs_idx, e_x, st.o);
    else if (lcp.has_pairs(e_x) & (lcp.min_field(e_x) < len)) [[unlikely]]
        interior = lcp.interior_minima(mlf, B_x, j_x, e_x, st.o);

    const uint64_t prefix = interior.prefix;
    const uint64_t suffix = interior.suffix;

    if (len < lcp.mask_min) [[likely]] {
        // a field min(x) that is all ones is at least len, so the fields give the exact minima; the input intervals
        // before x (up) and after x (down) are scanned alternately, until the closest input interval with the symbol c
        // on one side shares a prefix at least as long as every input interval on the other side can share
        const uint64_t y_min = x > max_scanned_intervals ? x - max_scanned_intervals : 0;
        const uint64_t y_max = std::min(x + max_scanned_intervals, data.num_intervals - 1);
        uint64_t y_up = x;
        uint64_t y_down = x;
        uint64_t len_up = std::min({ len, top_x, prefix });
        uint64_t len_down = std::min(len, suffix);
        const uint64_t* B_up = B_x;
        uint64_t j_up = j_x;
        const uint64_t* B_down = B_x;
        uint64_t j_down = j_x;
        bool has_up = false;
        bool has_down = false;
        bool scan_up = y_up > y_min;
        bool scan_down = y_down < y_max;
        // the side to which the match is moved
        enum : uint8_t { undecided, to_up, to_down } winner = undecided;

        #pragma GCC unroll 1
        while (scan_up | scan_down) {

            if (scan_up) {
                y_up--;
                mlf.previous(B_up, j_up);
                const uint64_t e = mlf.extras(B_up, j_up);
                has_up = lcp.sym(e) == c;
                if (!has_up) len_up = std::min(len_up, lcp.min_field(e));
                scan_up = !has_up && y_up > y_min;
            }

            if (scan_down) {
                y_down++;
                mlf.next(B_down, j_down);
                const uint64_t e = mlf.extras(B_down, j_down);
                has_down = lcp.sym(e) == c;
                len_down = has_down ? lcp.bounded_top(mlf, B_down, j_down, e, len_down) : std::min(len_down, lcp.min_field(e));
                scan_down = !has_down && y_down < y_max;
            }

            // len_up and len_down only decrease; on a tie, the match is moved up
            if (has_up && len_down <= len_up) { winner = to_up; break; }
            if (has_down && len_up < len_down) { winner = to_down; break; }
        }

        uint64_t x_up = y_up;
        uint64_t x_down = y_down;

        if (winner == undecided) [[unlikely]] {
            // a scan stopped at its limit
            if (!has_up && y_up > 0) {
                has_up = prev_with_symbol(data, c, y_up, x_up, len_up);
                if (has_up) B_up = mlf.line_ptr_of(x_up, j_up);
            }

            if (!has_down && y_down + 1 < data.num_intervals) {
                has_down = next_with_symbol(data, c, y_down, x_down, len_down);
                if (has_down) B_down = mlf.line_ptr_of(x_down, j_down);
            }

            winner = has_up && (!has_down || len_up >= len_down) ? to_up : to_down;
        }

        const bool up = winner == to_up;
        st.B = up ? B_up : B_down;
        st.j = up ? j_up : j_down;
        st.len = up ? len_up : len_down;
        st.record = mlf.record(st.B, st.j);
        st.o = up ? mlf.len(st.record) - 1 : 0;

        if constexpr (locate) {
            st.sample_source = up ? occ_run_end_bit | x_up : x_down;
            st.steps_since_sample = 0;
            data.index->prefetch_SA_interval(up ? x_up : x_down);
        }

        return;
    }

    // otherwise, scan up for the last input interval x_up before x with the symbol c; the fields min(x) are read as they
    // are, and if the result is the largest value of a field, it is computed again from the exact values
    bool has_up = false;
    uint64_t y = x;
    const uint64_t y_min = y > max_scanned_intervals ? y - max_scanned_intervals : 0;
    uint64_t len_up = std::min({ len, top_x, prefix });
    const uint64_t* B_up = B_x;
    uint64_t j_up = j_x;

    #pragma GCC unroll 1
    while (y > y_min) {
        y--;
        mlf.previous(B_up, j_up);
        const uint64_t e = mlf.extras(B_up, j_up);

        if (lcp.sym(e) == c) {
            has_up = true;
            break;
        }

        len_up = std::min(len_up, lcp.min_field(e));
    }

    if (len_up == lcp.mask_min) [[unlikely]]
        len_up = lcp_minimum_between(data, has_up ? y + 1 : y, x, std::min({ len, top_x, prefix }));
    uint64_t x_up = y;

    // x_up lies before the scanned input intervals
    if (!has_up && y > 0) [[unlikely]] {
        has_up = prev_with_symbol(data, c, y, x_up, len_up);
        if (has_up) B_up = mlf.line_ptr_of(x_up, j_up);
    }

    if (has_up && len_up == len) {
        // no input interval below can share a longer prefix
        st.B = B_up;
        st.j = j_up;
        st.record = mlf.record(B_up, j_up);
        st.o = mlf.len(st.record) - 1;

        if constexpr (locate) {
            st.sample_source = occ_run_end_bit | x_up;
            data.index->prefetch_SA_interval(x_up);
            st.steps_since_sample = 0;
        }

        return;
    }

    // scan down for the first input interval x_down below x with the symbol c
    bool has_down = false;
    y = x;
    const uint64_t y_max = std::min(y + max_scanned_intervals, data.num_intervals - 1);
    uint64_t len_down = std::min(len, suffix);
    uint64_t e_down = 0;
    const uint64_t* B_down = B_x;
    uint64_t j_down = j_x;

    #pragma GCC unroll 1
    while (y < y_max) {
        y++;
        mlf.next(B_down, j_down);
        e_down = mlf.extras(B_down, j_down);

        if (lcp.sym(e_down) == c) {
            has_down = true;
            break;
        }

        len_down = std::min(len_down, lcp.min_field(e_down));
        // x_up shares at least as long a prefix as every input interval further below (len_down only decreases, and on
        // a tie, the match is moved up); if len_down is the largest value of a field, it is computed again from the
        // exact values below
        if (has_up && len_down <= len_up) break;
    }

    if (len_down == lcp.mask_min) [[unlikely]]
        len_down = lcp_minimum_between(data, x + 1, has_down ? y : y + 1, std::min(len, suffix));
    uint64_t x_down = y;

    if (has_up && !has_down && len_down <= len_up) {
        // the scan stopped because x_up shares a prefix at least as long
        st.B = B_up;
        st.j = j_up;
        st.len = len_up;
        st.record = mlf.record(B_up, j_up);
        st.o = mlf.len(st.record) - 1;

        if constexpr (locate) {
            st.sample_source = occ_run_end_bit | x_up;
            data.index->prefetch_SA_interval(x_up);
            st.steps_since_sample = 0;
        }

        return;
    }

    if (has_down) {
        len_down = lcp.bounded_top(mlf, B_down, j_down, e_down, len_down);
    } else if (y + 1 < data.num_intervals) [[unlikely]] {
        // x_down lies after the scanned input intervals
        has_down = next_with_symbol(data, c, y, x_down, len_down);
        if (has_down) B_down = mlf.line_ptr_of(x_down, j_down);
    }

    // the match is moved to the last position of x_up or to the first position of x_down
    const bool up = has_up && (!has_down || len_up >= len_down);
    st.B = up ? B_up : B_down;
    st.j = up ? j_up : j_down;
    st.len = up ? len_up : len_down;
    st.record = mlf.record(st.B, st.j);
    st.o = up ? mlf.len(st.record) - 1 : 0;

    if constexpr (locate) {
        // x_up ends a BWT run, and x_down starts one
        st.sample_source = up ? occ_run_end_bit | x_up : x_down;
        data.index->prefetch_SA_interval(up ? x_up : x_down);
        st.steps_since_sample = 0;
    }
}

template <typename index_t>
void move_r_matching_statistics<index_t>::resolve_occurrences(const step_data_t& data, uint64_t* occ, uint64_t length) requires(supports_locate)
{
    // the entries are processed from right to left in windows with group_size entries with samples: the samples of a
    // window are prefetched and read, then the occurrences of the window are computed
    constexpr uint64_t group_size = 16;
    uint64_t group[group_size + 1]; // the entries of the window with samples
    uint64_t sample = 0; // the suffix array sample of the current part of the pattern
    uint64_t hi = length; // the window is [lo, hi)

    while (hi > 0) {
        uint64_t lo = hi;
        uint64_t size = 0;

        while (lo > 0 && size < group_size) {
            lo--;
            group[size] = lo;
            size += (occ[lo] != occ_none) & ((occ[lo] & occ_sample_bit) != 0);
        }

        for (uint64_t k = 0; k < size; k++) data.index->prefetch_SA_interval(occ[group[k]] & (occ_run_end_bit - 1));

        for (uint64_t k = 0; k < size; k++) {
            const uint64_t x = occ[group[k]] & (occ_run_end_bit - 1);
            occ[group[k]] = occ_sample_bit | ((occ[group[k]] & occ_run_end_bit) ? data.index->SA_run_end(x) : data.index->SA_run_start(x));
        }

        for (uint64_t i = hi; i-- > lo;) {

            if (occ[i] == occ_none) {
                occ[i] = 0;
            } else if (occ[i] & occ_sample_bit) {
                sample = occ[i] & ~occ_sample_bit;
                occ[i] = sample - 1;
            } else {
                occ[i] = sample - occ[i];
            }
        }

        hi = lo;
    }
}

template <typename index_t>
uint64_t move_r_matching_statistics<index_t>::lcp_minimum_between(const step_data_t& data, uint64_t from, uint64_t to, uint64_t bound)
{
    auto scan = [&](uint64_t first, uint64_t end) {
        if (first >= end) return;
        uint64_t j;
        const uint64_t* B = data.mlf.line_ptr_of(first, j);

        for (uint64_t z = first; z < end; z++, data.mlf.next(B, j))
            bound = std::min(bound, data.lcp.minimum(data.mlf, B, j, data.mlf.extras(B, j)));
    };

    // the groups of input intervals in [first_group, end_group) lie in [from, to) completely
    const uint64_t group_size = data.lcp.group_size();
    const uint64_t first_group = div_ceil<uint64_t>(from, group_size);
    const uint64_t end_group = to / group_size;

    if (first_group >= end_group) {
        scan(from, to);
        return bound;
    }

    scan(from, first_group * group_size);
    bound = std::min(bound, data.lcp.group_minimum(first_group, end_group - 1));
    scan(end_group * group_size, to);
    return bound;
}

template <typename index_t>
bool move_r_matching_statistics<index_t>::prev_with_symbol_in_groups(const step_data_t& data, uint64_t c, uint64_t y, uint64_t& x)
{
    const symbol_groups& groups = data.index->PSO_L_().frequent_groups();
    if (!groups.stores(c)) return false;

    for (uint64_t h = groups.group_of(y - 1); ; h--) {
        h = groups.previous(c, h);
        if (h == symbol_groups::none) return false;
        // the input intervals of the group h before y, from right to left
        const uint64_t first = h * groups.group_size();
        uint64_t z = std::min(y, first + groups.group_size()) - 1;
        uint64_t j;
        const uint64_t* B = data.mlf.line_ptr_of(z, j);

        for (; ; z--, data.mlf.previous(B, j)) {

            if (data.lcp.sym(data.mlf.extras(B, j)) == c) {
                x = z;
                return true;
            }

            if (z == first) break;
        }

        if (h == 0) return false;
    }
}

template <typename index_t>
bool move_r_matching_statistics<index_t>::next_with_symbol_in_groups(const step_data_t& data, uint64_t c, uint64_t y, uint64_t& x)
{
    const symbol_groups& groups = data.index->PSO_L_().frequent_groups();
    if (!groups.stores(c)) return false;

    for (uint64_t h = groups.group_of(y + 1); ; h++) {
        h = groups.next(c, h);
        if (h == symbol_groups::none) return false;
        // the input intervals of the group h after y, from left to right
        const uint64_t end = std::min(data.num_intervals, (h + 1) * groups.group_size());
        uint64_t z = std::max(y + 1, h * groups.group_size());
        uint64_t j;
        const uint64_t* B = data.mlf.line_ptr_of(z, j);

        for (; z < end; z++, data.mlf.next(B, j)) {

            if (data.lcp.sym(data.mlf.extras(B, j)) == c) {
                x = z;
                return true;
            }
        }
    }
}

template <typename index_t>
bool move_r_matching_statistics<index_t>::prev_with_symbol(
    const step_data_t& data, uint64_t c, uint64_t y, uint64_t& x_up, uint64_t& len)
{
    const auto& pso = data.index->PSO_L_();

    if (pso.stores_occurrences(c)) {
        if (pso.succ(c, 0) >= y) return false;
        x_up = pso.pred(c, y - 1);
    } else if (!prev_with_symbol_in_groups(data, c, y, x_up)) {
        return false;
    }

    len = lcp_minimum_between(data, x_up + 1, y, len);
    return true;
}

template <typename index_t>
bool move_r_matching_statistics<index_t>::next_with_symbol(
    const step_data_t& data, uint64_t c, uint64_t y, uint64_t& x_down, uint64_t& len)
{
    const auto& pso = data.index->PSO_L_();

    if (pso.stores_occurrences(c)) {
        x_down = pso.succ(c, y + 1);
        if (x_down >= data.num_intervals) return false;
    } else if (!next_with_symbol_in_groups(data, c, y, x_down)) {
        return false;
    }

    len = lcp_minimum_between(data, y + 1, x_down, len);
    uint64_t j;
    const uint64_t* B = data.mlf.line_ptr_of(x_down, j);
    len = data.lcp.bounded_top(data.mlf, B, j, data.mlf.extras(B, j), len);
    return true;
}

template <typename index_t>
template <bool locate, typename pattern_t>
void move_r_matching_statistics<index_t>::compute_single(
    const pattern_t& pattern, no_init_vector<uint64_t>& ms, no_init_vector<uint64_t>* occ) const
{
    using sym_t = std::remove_cvref_t<decltype(*std::data(pattern))>;
    const step_data_t data = this->_step_data;
    resize_no_init(ms, std::size(pattern));
    if constexpr (locate) resize_no_init(*occ, std::size(pattern));
    state_t st = initial_state(data, std::data(pattern), std::size(pattern), ms.data(), locate ? occ->data() : nullptr);
    while (st.remaining != 0) advance<0, locate, sym_t>(data, st);

    if constexpr (locate) resolve_occurrences(data, occ->data(), occ->size());
}

template <typename index_t>
template <typename pattern_t>
void move_r_matching_statistics<index_t>::compute(
    const std::vector<pattern_t>& patterns, std::vector<no_init_vector<uint64_t>>& ms, uint64_t num_interleaved) const
{
    ms.resize(patterns.size());

    compute_batch<false>(patterns, [&](uint64_t j) {
        resize_no_init(ms[j], std::size(patterns[j]));
        return std::pair<uint64_t*, uint64_t*> { ms[j].data(), nullptr };
    }, num_interleaved);
}

template <typename index_t>
template <typename pattern_t>
void move_r_matching_statistics<index_t>::compute(const std::vector<pattern_t>& patterns,
    std::vector<no_init_vector<uint64_t>>& ms, std::vector<no_init_vector<uint64_t>>& occ,
    uint64_t num_interleaved) const requires(supports_locate)
{
    ms.resize(patterns.size());
    occ.resize(patterns.size());

    compute_batch<true>(patterns, [&](uint64_t j) {
        resize_no_init(ms[j], std::size(patterns[j]));
        resize_no_init(occ[j], std::size(patterns[j]));
        return std::pair<uint64_t*, uint64_t*> { ms[j].data(), occ[j].data() };
    }, num_interleaved);
}

template <typename index_t>
template <typename pattern_t>
void move_r_matching_statistics<index_t>::compute(const std::vector<pattern_t>& patterns,
    no_init_vector<uint64_t>& ms, no_init_vector<uint64_t>& offsets, uint64_t num_interleaved) const
{
    allocate_concatenated(patterns, ms, offsets);
    compute_batch<false>(patterns, [&](uint64_t j) {
        return std::pair<uint64_t*, uint64_t*> { ms.data() + offsets[j], nullptr };
    }, num_interleaved);
}

template <typename index_t>
template <typename pattern_t>
void move_r_matching_statistics<index_t>::compute(const std::vector<pattern_t>& patterns,
    no_init_vector<uint64_t>& ms, no_init_vector<uint64_t>& occ, no_init_vector<uint64_t>& offsets,
    uint64_t num_interleaved) const requires(supports_locate)
{
    allocate_concatenated(patterns, ms, offsets);
    resize_no_init(occ, ms.size());
    advise_huge_pages(occ.data(), occ.size() * sizeof(uint64_t));

    compute_batch<true>(patterns, [&](uint64_t j) {
        return std::pair<uint64_t*, uint64_t*> { ms.data() + offsets[j], occ.data() + offsets[j] };
    }, num_interleaved);
}

template <typename index_t>
template <typename pattern_t>
void move_r_matching_statistics<index_t>::allocate_concatenated(
    const std::vector<pattern_t>& patterns, no_init_vector<uint64_t>& values, no_init_vector<uint64_t>& offsets)
{
    resize_no_init(offsets, patterns.size() + 1);
    offsets[0] = 0;
    for (uint64_t j = 0; j < patterns.size(); j++) offsets[j + 1] = offsets[j] + std::size(patterns[j]);
    resize_no_init(values, offsets[patterns.size()]);
    advise_huge_pages(values.data(), values.size() * sizeof(uint64_t));
}

template <typename index_t>
template <bool locate, typename pattern_t, typename output_t>
void move_r_matching_statistics<index_t>::compute_batch(
    const std::vector<pattern_t>& patterns, output_t output, uint64_t num_interleaved) const
{
    if (patterns.empty()) return;
    using sym_t = std::remove_cvref_t<decltype(*std::data(patterns[0]))>;
    const step_data_t data = this->_step_data;
    std::vector<state_t> states(std::max<uint64_t>(1, std::min<uint64_t>(num_interleaved, patterns.size())));
    uint64_t next = 0; // the next pattern to start

    // starts the next pattern in a state; returns false if there is none left
    auto start = [&](state_t& st) {
        if (next == patterns.size()) return false;
        const auto [ms, occ] = output(next);
        st = initial_state(data, std::data(patterns[next]), std::size(patterns[next]), ms, occ);
        next++;
        return true;
    };

    state_t* end = states.data();
    while (end < states.data() + states.size() && start(*end)) end++;

    // visits the states round-robin with the given prefetch depth (see advance) until max_visits visits are made or all
    // patterns are done
    auto run = [&]<uint8_t depth>(uint64_t max_visits) {
        // a local copy (stores through ms cannot alias it)
        const step_data_t local = data;
        uint64_t visits = 0;

        while (end != states.data() && visits < max_visits) {
            visits += end - states.data();

            for (state_t* st = states.data(); st < end;) {
                if (st->remaining != 0) advance<depth, locate, sym_t>(local, *st);

                if (st->remaining == 0) {
                    // the pattern is processed: its state is reused for the next pattern, or replaced by the last state
                    if constexpr (locate) resolve_occurrences(local, st->occ, st->length);

                    if (!start(*st)) {
                        *st = *--end;
                        continue;
                    }
                }

                st++;
            }
        }
    };

    // the prefetch depths 1 and 2 are timed on parts of the patterns (in the order 1, 2, 2, 1); the rest is processed
    // with the faster one
    uint64_t time[2] = { 0, 0 };

    for (uint8_t depth : { 1, 2, 2, 1 }) {
        auto begin = now();
        if (depth == 1) run.template operator()<1>(num_calibration_visits);
        else run.template operator()<2>(num_calibration_visits);
        time[depth - 1] += time_diff_ns(begin, now());
    }

    if (time[1] < time[0]) run.template operator()<2>(std::numeric_limits<uint64_t>::max());
    else run.template operator()<1>(std::numeric_limits<uint64_t>::max());
}

template <typename index_t>
template <typename pattern_t>
void move_r_matching_statistics<index_t>::mem_intervals(const pattern_t& pattern, const uint64_t* ms,
    uint64_t min_length, uint64_t min_occ, std::vector<mem_interval_t>& matches) const
{
    matches.clear();
    min_length = std::max<uint64_t>(1, min_length);
    uint64_t first = pattern.size();
    uint64_t best = pattern.size();

    for (uint64_t end = pattern.size(); end >= min_length; end--) {
        // first is the smallest i such that P[i..end) occurs at least once
        first = std::min(first, end);
        while (first > 0 && ms[first - 1] >= end - first + 1) first--;
        if (first >= best || end - first < min_length) continue;

        auto query = _step_data.index->query();
        uint64_t begin = end;
        uint64_t b = 0, e = 0;
        const uint64_t table_len = _step_data.index->context_table_length();

        /* the last table_len symbols are looked up in the context table (see context_table_search); if they occur
           at least min_occ times, so does every shorter suffix of them, else the search proceeds symbol by symbol */
        if (table_len != 0 && end - first >= table_len
            && query.match(move_r_pattern_view_t<pattern_t>(move_r_pattern_view_t<pattern_t>(pattern).begin()
                + (end - table_len), table_len))
            && query.num_occ() >= min_occ) {
            begin = end - table_len;
            std::tie(b, e) = query.sa_interval();
        } else {
            query.reset();
        }

        while (begin > first && query.prepend(pattern[begin - 1]) && query.num_occ() >= min_occ) {
            begin--;
            const auto interval = query.sa_interval();
            b = interval.first;
            e = interval.second;
        }

        // A match starting at or after best is contained in a match ending farther to the right.
        if (begin >= best || end - begin < min_length) continue;
        matches.push_back({ begin, end - begin, b, e });
        best = begin;
    }

    std::reverse(matches.begin(), matches.end());
}

template <typename index_t>
template <typename pattern_t, typename report_t>
void move_r_matching_statistics<index_t>::report_mems(
    const pattern_t& pattern, uint64_t min_length, report_t report) const
{
    no_init_vector<uint64_t> ms;
    compute(pattern, ms);
    for_each_mem(ms.data(), ms.size(), min_length, report);
}

template <typename index_t>
template <typename pattern_t, typename report_t>
void move_r_matching_statistics<index_t>::report_mems(
    kmer_filter::fragmenter& fragmenter, const pattern_t& pattern, uint64_t min_length, report_t report) const
{
    search_fragments(fragmenter, pattern, min_length, [&](const auto& part, auto report_in_fragment) {
        report_mems(part, min_length, report_in_fragment);
    }, report);
}

template <typename index_t>
template <typename pattern_t, typename report_t>
void move_r_matching_statistics<index_t>::locate_mems(
    const pattern_t& pattern, uint64_t min_length, report_t report) const requires(supports_locate)
{
    no_init_vector<uint64_t> ms, occ;
    compute(pattern, ms, occ);
    for_each_mem(ms.data(), ms.size(), min_length, [&](uint64_t i, uint64_t length) { report(i, length, occ[i]); });
}

template <typename index_t>
template <typename pattern_t, typename report_t>
void move_r_matching_statistics<index_t>::locate_mems(
    kmer_filter::fragmenter& fragmenter, const pattern_t& pattern, uint64_t min_length, report_t report) const
    requires(supports_locate)
{
    search_fragments(fragmenter, pattern, min_length, [&](const auto& part, auto report_in_fragment) {
        locate_mems(part, min_length, report_in_fragment);
    }, report);
}

#endif // MOVE_R_MOVE_R_MEMS_MATCHING_STATISTICS_TPP
