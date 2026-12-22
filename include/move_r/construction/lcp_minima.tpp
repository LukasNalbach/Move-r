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
 * @file lcp_minima.tpp
 * @brief the construction of the LCP minima of a move_r index
 */

#ifndef MOVE_R_MOVE_R_CONSTRUCTION_LCP_MINIMA_TPP
#define MOVE_R_MOVE_R_CONSTRUCTION_LCP_MINIMA_TPP

#include <move_r/move_r.hpp>
#include <move_r/construction/documents.hpp>
#include <misc/search.hpp>
#include <numeric>

template <move_r_support support>
void move_r<support>::construction::build_lcp_minima()
{
    if constexpr (has_lcp_minima) {
        log_phase_start("building the LCP minima");
        const auto& M_Phi_inv = idx._M_Phi_inv;
        const uint64_t k = idx._M_LF.num_intervals();
        const uint64_t num_mphi_inv = M_Phi_inv.num_intervals();
        const uint8_t width_lcp = std::max<uint8_t>(1, idx._plcp_row_width);
        /* [0..k-1] for each input interval x: field 0: LCP[p_x], field 1: min LCP[p_x..p_{x+1} - 1], field 2 (32 bits):
           its number of pairs (see lcp_interval_minima) */
        interleaved_bit_aligned_vectors values({ width_lcp, width_lcp, 8 * sizeof(uint32_t) });
        values.resize_no_init(k, p);

        /* the input intervals are processed in parts of consecutive BWT runs: [0..num_parts] part_begin[t] = the first
           input interval of part t, part_run[t] = the index of its first run (see split_into_run_parts) */
        const uint64_t num_parts = std::min<uint64_t>(r, std::max<uint64_t>(p, r / 4096));
        const auto parts = idx.split_into_run_parts(num_parts, p);
        const std::vector<uint64_t>& part_begin = parts.first;
        const std::vector<uint64_t>& part_run = parts.second;

        // returns the number of BWT positions of the part t
        auto part_length = [&](uint64_t t) {
            auto start = [&](uint64_t x) { return x < k ? uint64_t(idx._M_LF.p(x)) : n; };
            return start(part_begin[t + 1]) - start(part_begin[t]);
        };

        // counts the BWT positions of the two scans of the phase
        phase_progress prog(params.log, 2 * n);

        /* calls on_interval(x, lcps, next_top) for each input interval x in [x_begin, x_end) in order (x_begin starts
           the run-th BWT run, x_end starts a run or is k), with lcps the values LCP[p_x..p_{x+1} - 1] and next_top =
           LCP[p_{x+1}] (UINT64_MAX for x = k - 1) */
        auto scan_runs = [&](uint64_t x_begin, uint64_t x_end, uint64_t run, std::vector<uint64_t>& lcps, auto on_interval) {
            for (uint64_t x_run = x_begin; x_run < x_end; run++) {
                // the input intervals [x_run, x_run_end - 1] form the run
                const uint64_t x_run_end = idx.last_interval_of_run(x_run) + 1;
                // the next LCP value, the suffix array value SA[j] at its position j and the input interval s_ of
                // M_Phi_inv containing SA[j]
                uint64_t lcp = LCP_run.template get<0, uint64_t>(run);
                uint64_t sa = idx.SA_run_start(x_run);
                uint64_t s_ = bin_search_max_leq(sa, 0, num_mphi_inv - 1, [&](uint64_t y) { return M_Phi_inv.p(y); });

                for (uint64_t x = x_run; x < x_run_end; x++) {
                    const uint64_t len = idx._M_LF.len(x);
                    lcps.clear();

                    for (uint64_t o = 0; o < len; o++) {
                        lcps.push_back(lcp);

                        // LCP[j + 1] = PLCP[Phi_inv(SA[j])]
                        if (o + 1 < len || x + 1 < x_run_end) {
                            lcp = M_Phi_inv.template row<0>(s_) - (sa - M_Phi_inv.p(s_));
                            M_Phi_inv.move(sa, s_);
                        }
                    }

                    const uint64_t next_top = x + 1 < x_run_end ? lcp : run + 1 < r
                        ? LCP_run.template get<0, uint64_t>(run + 1) : std::numeric_limits<uint64_t>::max();
                    on_interval(x, lcps, next_top);
                }

                x_run = x_run_end;
            }
        };

        // scan_runs for the input intervals of the part t
        auto scan_part = [&](uint64_t t, std::vector<uint64_t>& lcps, auto on_interval) {
            scan_runs(part_begin[t], part_begin[t + 1], part_run[t], lcps, on_interval);
        };

        /* sets pairs to the pairs (offset, value) of an input interval x with the LCP values lcps and the next top (see
           lcp_interval_minima) and returns min LCP[p_x..p_{x+1}-1]; kept is scratch space */
        auto pairs_of = [](const std::vector<uint64_t>& lcps, uint64_t next_top, std::vector<uint8_t>& kept,
            std::vector<std::pair<uint64_t, uint64_t>>& pairs) {
            const uint64_t len = lcps.size();
            kept.assign(len, 0);
            uint64_t running = lcps[0];

            for (uint64_t o = 1; o < len; o++) {
                if (lcps[o] < running) {
                    running = lcps[o];
                    kept[o] = 1;
                }
            }

            const uint64_t minimum = running;
            running = next_top;

            for (uint64_t o = len - 1; o >= 1; o--) {
                if (lcps[o] < running) {
                    running = lcps[o];
                    kept[o] = 1;
                }
            }

            pairs.clear();
            for (uint64_t o = 1; o < len; o++) if (kept[o]) pairs.emplace_back(o, lcps[o]);
            return minimum;
        };

        // calls on_interval(x, pairs) for each input interval x of the part t in order, with pairs its pairs
        auto pairs_of_part = [&](uint64_t t, auto on_interval) {
            std::vector<uint64_t> lcps;
            std::vector<uint8_t> kept;
            std::vector<std::pair<uint64_t, uint64_t>> pairs;

            scan_part(t, lcps, [&](uint64_t x, const std::vector<uint64_t>& lcps, uint64_t next_top) {
                pairs_of(lcps, next_top, kept, pairs);
                on_interval(x, pairs);
            });
        };

        // compute values; [0..num_parts] part_first[t + 1] = the number of pairs of part t, part_first[0] = 0
        std::vector<uint64_t> part_first(num_parts + 1, 0);
        uint64_t max_offset = 0;

        #pragma omp parallel for num_threads(p) schedule(dynamic, 1) reduction(max : max_offset)
        for (uint64_t t = 0; t < num_parts; t++) {
            std::vector<uint64_t> lcps;
            std::vector<uint8_t> kept;
            std::vector<std::pair<uint64_t, uint64_t>> pairs;

            scan_part(t, lcps, [&](uint64_t x, const std::vector<uint64_t>& lcps, uint64_t next_top) {
                values.template set_parallel<0, uint64_t>(x, lcps[0]);
                values.template set_parallel<1, uint64_t>(x, pairs_of(lcps, next_top, kept, pairs));
                values.template set_parallel<2, uint64_t>(x, pairs.size());
                part_first[t + 1] += pairs.size();
                max_offset = std::max<uint64_t>(max_offset, lcps.size() - 1);
            });

            prog.advance(part_length(t));
        }

        // part_first[t] = the index of the first pair of part t; part_first[num_parts] = num_pairs
        for (uint64_t t = 0; t < num_parts; t++) part_first[t + 1] += part_first[t];
        const uint64_t num_pairs = part_first[num_parts];

        /* [0..num_pairs-1] the pairs of all input intervals, interval by interval; field 0: the offset in the input
           interval, field 1: the LCP value */
        interleaved_bit_aligned_vectors pairs({ std::max<uint8_t>(1, std::bit_width(max_offset)), width_lcp });
        pairs.resize_no_init(num_pairs, p);

        #pragma omp parallel for num_threads(p) schedule(dynamic, 1)
        for (uint64_t t = 0; t < num_parts; t++) {
            uint64_t i = part_first[t];

            pairs_of_part(t, [&](uint64_t, std::vector<std::pair<uint64_t, uint64_t>>& interval_pairs) {
                for (const auto& [offset, value] : interval_pairs) {
                    pairs.template set_parallel<0, uint64_t>(i, offset);
                    pairs.template set_parallel<1, uint64_t>(i, value);
                    i++;
                }
            });

            prog.advance(part_length(t));
        }

        prog.finish();
        if (params.documents != nullptr) build_move_r_documents(idx._docs, idx, M_Phi_inv, params, p);

        // the temporary M_Phi_inv is not stored in the index
        if constexpr (has_temporary_mphi_inv) {
            idx._M_Phi_inv = mphi_t();
            idx.r__ = 0;
        }

        if constexpr (supports_locate) {
            // the samples are stored per input interval (see _SA_interval)
            idx._SA_interval = interleaved_bit_aligned_vectors({ uint8_t(std::bit_width(n)), uint8_t(std::bit_width(n)) });
            idx._SA_interval.resize_no_init(k, p);

            #pragma omp parallel for num_threads(p)
            for (uint64_t x = 0; x < k; x++) {
                const bool ends = x + 1 == k || idx.run_starts_at(x + 1);
                const auto& positions = idx._SA_run_pos;
                idx._SA_interval.template set_parallel<0, uint64_t>(x,
                    idx.run_starts_at(x) ? idx._SA_run.template get<0, uint64_t>(positions.start_sample_index(x)) : 0);
                idx._SA_interval.template set_parallel<1, uint64_t>(x,
                    ends ? idx._SA_run.template get<0, uint64_t>(positions.end_sample_index(x)) : 0);
            }
        }

        idx._SA_run_pos = run_sample_positions();
        idx._SA_run = interleaved_bit_aligned_vectors();
        LCP_run = interleaved_bit_aligned_vectors();

        // the rows min(x), top(x) - min(x) and the number of pairs are added to M_LF, and the index of the first pair
        // of each line is stored in the header of the line
        const uint8_t header_value_width = std::max<uint8_t>(1, std::bit_width(num_pairs));
        const uint64_t l_max = max_offset + 1;
        // the extra rows of a record are read with one read_field (see move_cache_lines::record_reader)
        const auto widths = lcp_interval_minima::choose_widths(values,
            uint8_t(move_cache_lines::max_read_field_width - idx._M_LF.template row_width<0>()),
            [&](uint8_t bits) { return idx._M_LF.lines_size_with_rows(bits, header_value_width, l_max); },
            params.lcp_minima_min_intervals_per_exception, p);

        idx._M_LF.add_rows({ widths.min, widths.top_minus_min, widths.num_pairs }, [&](uint64_t x, uint8_t J) {
            return lcp_interval_minima::rows_of(widths, values.template get<0, uint64_t>(x),
                values.template get<1, uint64_t>(x), values.template get<2, uint64_t>(x))[J];
        }, header_value_width, l_max, p);

        no_init_vector<uint64_t> line_pairs;
        idx._LCP_minima = lcp_interval_minima(values, pairs, widths, idx._M_LF.intervals_per_line(),
            idx._M_LF.num_lines(), params.lcp_minima_group_size, line_pairs, p);

        #pragma omp parallel for num_threads(p)
        for (uint64_t b = 0; b < idx._M_LF.num_lines(); b++) idx._M_LF.set_header_value(b, line_pairs[b]);

        log_phase_end("time_build_lcp_minima");

        if (params.log) {
            std::cout << format_count(num_pairs, "pair") << ", " << format_count(idx._LCP_minima.num_exceptions(), "exception")
                      << ", " << int(widths.min) << " bits for min(x), " << int(widths.top_minus_min)
                      << " bits for top(x) - min(x), " << int(widths.num_pairs) << " bits for the number of pairs, "
                      << idx._M_LF.intervals_per_line() << " input intervals per line of M_LF" << std::endl;
        }
    }
}

#endif // MOVE_R_MOVE_R_CONSTRUCTION_LCP_MINIMA_TPP
