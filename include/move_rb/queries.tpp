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
 * @file queries.tpp
 * @brief the queries of move_rb: search contexts, input intervals and the approximate queries
 */

#ifndef MOVE_R_MOVE_RB_QUERIES_TPP
#define MOVE_R_MOVE_RB_QUERIES_TPP

#include <move_rb/move_rb.hpp>

template <move_r_support support>
template <typename fnc_t>
inline uint64_t move_rb<support>::input_interval(uint64_t i, const elias_fano_bit_vector& sd_arr, fnc_t interval_start)
{
    uint64_t x = (std::max<uint64_t>(1, sd_arr.rank_1(i)) - 1) * input_interval_sample_rate;

    while (i >= interval_start(x + 1)) {
        x++;
    }

    return x;
}

template <move_r_support support>
template <direction_t dir>
inline uint64_t move_rb<support>::input_interval_near(uint64_t i, uint64_t x) const
{
    const auto& M_LF = index<dir>().M_LF();
    auto p = [&](uint64_t y) { return M_LF.p(y); };

    // with a bidirectional M_LF, the input interval near x is found with M_LF.interval_near (see move_data_structure)
    if constexpr (std::remove_cvref_t<decltype(M_LF)>::has_inverse) {
        uint64_t near = M_LF.interval_near(i, x);
        if (near != M_LF.num_intervals()) [[likely]] return near;
        return mlf_interval<dir>(i);
    }

    // exponential search over at most max_scanned_intervals input intervals to the right or to the left of x
    if (p(x) <= i) {
        if (i < p(x + 1)) [[likely]] return x;

        uint64_t hi = std::min<uint64_t>(x + max_scanned_intervals, M_LF.num_intervals() - 1);
        if (i < p(hi + 1)) return exp_search_max_leq<RIGHT>(i, x, hi, p);
    } else {
        uint64_t lo = x > max_scanned_intervals ? x - max_scanned_intervals : 0;
        if (p(lo) <= i) return exp_search_max_leq<LEFT>(i, lo, x, p);
    }

    return mlf_interval<dir>(i);
}

template <move_r_support support>
template <query_support_t query_support, typename sym_t>
auto move_rb<support>::context_of(move_r_pattern_view<sym_t> P) const
    -> std::tuple<search_context_t<query_support>, bool>
{
    auto ctx = empty_context<query_support>();

    for (uint64_t i = P.size(); i > 0; i--) {
        auto [next, ok] = ctx.template extend<ctx_primary_dir>(P[i - 1]);
        if (!ok) return { std::move(ctx), false };
        ctx = std::move(next);
    }

    return { std::move(ctx), true };
}

template <move_r_support support>
template <typename sym_t>
uint64_t move_rb<support>::count_hamming_dist(
    move_r_pattern_view<sym_t> P, const search_scheme_t& scheme, apm_params_t params) const
    {
        std::vector<uint8_t> P_(P.begin(), P.end());

        return apm_hamming{*this, params}.count(P_, scheme);
    }

template <move_r_support support>
template <typename sym_t>
std::vector<uint64_t> move_rb<support>::count_hamming_dist_histogram(
    move_r_pattern_view<sym_t> P, const search_scheme_t& scheme, apm_params_t params) const
    {
        std::vector<uint8_t> P_(P.begin(), P.end());

        return apm_hamming{*this, params}.count_histogram(P_, scheme);
    }

template <move_r_support support>
template <typename sym_t>
uint64_t move_rb<support>::count_edit_dist(
    move_r_pattern_view<sym_t> P, const search_scheme_t& scheme, apm_params_t params) const
    {
        std::vector<uint8_t> P_(P.begin(), P.end());

        return apm_edit<move_rb, COUNT>{*this, params}.count(P_, scheme);
    }

template <move_r_support support>
template <typename sym_t>
std::vector<uint64_t> move_rb<support>::count_edit_dist_histogram(
    move_r_pattern_view<sym_t> P, const search_scheme_t& scheme, apm_params_t params) const
    {
        std::vector<uint8_t> P_(P.begin(), P.end());

        return apm_edit<move_rb, COUNT>{*this, params}.count_histogram(P_, scheme);
    }

template <move_r_support support>
template <cigar_mode_t mode>
std::vector<cigar_t<uint8_t>> move_rb<support>::locate_apm(
    const std::vector<uint8_t>& P, const search_scheme_t& scheme, distance_metric_t dist_metr,
    std::vector<aprx_occ_t<mode>>& occ, apm_params_t params) const requires(supports_multiple_locate)
    {
        assert(dist_metr == HAMMING_DISTANCE || dist_metr == EDIT_DISTANCE);

        auto collect = [&occ](aprx_occ_t<mode> o) { occ.emplace_back(o); };

        if (dist_metr == HAMMING_DISTANCE)
            return apm_hamming<move_rb>{*this, params}.template locate<mode>(P, scheme, collect);

        return apm_edit<move_rb, LOCATE>{*this, params}.template locate<mode>(P, scheme, collect);
    }

#endif // MOVE_R_MOVE_RB_QUERIES_TPP
