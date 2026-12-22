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
 * @file documents.hpp
 * @brief construction of the documents and the multi-MUMs of a move_r index
 */

#ifndef MOVE_R_MOVE_R_CONSTRUCTION_DOCUMENTS_HPP
#define MOVE_R_MOVE_R_CONSTRUCTION_DOCUMENTS_HPP

#include <algorithm>
#include <ranges>
#include <vector>
#include <misc/search.hpp>
#include <move_r/mems/multi_mums.hpp>
#include <move_r/move_r.hpp>

/**
 * @brief stores the documents of a move_r index (see document_structures) and, if params.multi_mums_file is set,
 *        writes the multi-MUMs of the documents (see write_multi_mums); they are found from the suffix array, the LCP
 *        array and the BWT in suffix array order, which are computed with M_Phi_inv (with its PLCP values) and M_LF
 * @tparam index_t type of the index
 * @tparam phi_t type of M_Phi_inv
 * @param docs the document structures to build
 * @param index the index; M_LF and the suffix array samples at the starts of the BWT runs are built
 * @param M_Phi_inv the move data structure for Phi_inv with the PLCP value at the start of each input interval as row 0
 * @param params the construction parameters with the documents (params.documents != nullptr)
 * @param p the number of threads
 */
template <typename index_t, typename phi_t>
void build_move_r_documents(document_structures& docs, const index_t& index, const phi_t& M_Phi_inv,
    const move_r_params& params, uint64_t p)
{
    const uint64_t n = index.input_size() + 1;
    const auto& M_LF = index.M_LF();

    /* reports SA[i], LCP[i] and BWT[i] for i = beg, ..., end - 1, starting with SA[beg] = sa in the input interval
       x_phi_inv of M_Phi_inv, the input interval x of M_LF that contains beg and LCP[beg] = lcp: Phi_inv steps give
       the following SA values, and BWT[i] is the symbol of the input interval of M_LF containing i */
    auto stream_range = [&](uint64_t beg, uint64_t end, uint64_t sa, uint64_t x_phi_inv, uint64_t x, uint64_t lcp,
        auto&& report) {
        for (uint64_t i = beg; i < end; i++) {
            while (M_LF.p(x + 1) <= i) x++;
            report(sa, lcp, index.L_(x));
            if (i + 1 == end) break;
            lcp = M_Phi_inv.template row<0>(x_phi_inv) - (sa - M_Phi_inv.p(x_phi_inv));
            M_Phi_inv.move(sa, x_phi_inv);
        }
    };

    const document_map& documents = *params.documents;
    docs = document_structures(documents);

    // the threads that find the multi-MUMs start at the suffix array samples (only with LCP minima, see move_r)
    if constexpr (index_t::has_lcp_minima) {
        if (params.multi_mums_file.empty()) return;
        const uint64_t num_intervals = M_LF.num_intervals();

        /* [0..k-1] the input intervals of M_LF at which the ranges of the threads start: the first input interval of a
           BWT run at or after each position t * n / p, whose SA value is sampled */
        std::vector<uint64_t> range_x { 0 };

        for (uint64_t t = 1; t < p; t++) {
            uint64_t x = *std::ranges::partition_point(std::views::iota(uint64_t { 0 }, num_intervals),
                [&](uint64_t y) { return M_LF.p(y) < (t * n) / p; });
            while (x < num_intervals && !index.run_starts_at(x)) x++;
            if (x < num_intervals && x > range_x.back()) range_x.emplace_back(x);
        }

        // [0..k-1] the suffix array positions at which the ranges start
        std::vector<uint64_t> range_starts;
        for (uint64_t x : range_x) range_starts.emplace_back(M_LF.p(x));

        write_multi_mums(documents, params.multi_mums_file, params.multi_mums_min_length, params.multi_mums_min_docs,
            range_starts, n, p, params.log, [&](uint64_t t, uint64_t end, auto&& report) {
                uint64_t sa = n - 1, x_phi_inv = M_Phi_inv.num_intervals() - 1;

                if (t > 0) {
                    // the input interval of M_Phi_inv containing the sample at the start of the run
                    sa = index.SA_run_start(range_x[t]);
                    x_phi_inv = bin_search_max_leq(sa, 0, M_Phi_inv.num_intervals() - 1,
                        [&](uint64_t y) { return M_Phi_inv.p(y); });
                }

                stream_range(range_starts[t], end, sa, x_phi_inv, range_x[t], 0, report);
            });
    }
}

#endif // MOVE_R_MOVE_R_CONSTRUCTION_DOCUMENTS_HPP
