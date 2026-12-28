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
 * @file phi_strands.hpp
 * @brief decodes several ranges of the suffix array alternately with Phi- and Phi_inv-steps on one thread, so that the memory
 *        accesses of different ranges overlap
 */

#ifndef MOVE_R_MOVE_R_PHI_STRANDS_HPP
#define MOVE_R_MOVE_R_PHI_STRANDS_HPP

#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <optional>

#include <misc/utils.hpp>

/**
 * @brief reports values of the suffix array of an index with M_Phi_inv: each range that is added starts at a position with a
 *        known value and is decoded one step at a time; the ranges in the strands are decoded in turn, one step per range and
 *        turn, whenever a range is added and no strand is free, and in finish
 * @tparam index_t type of the index (a move_r with has_locate_move)
 * @tparam report_fnc_t type of the function report(tag, i, SA[i], state), where tag is that of the range, and state is a
 *         reference to a number that belongs to a part of the range that is decoded in one direction; it is 0 at first
 */
template <typename index_t, typename report_fnc_t>
class phi_strands {
public:
    // the number of ranges that are decoded in turn
    static constexpr uint64_t num_strands = num_overlapping_chains;
    // an interval is split into pieces if it has at least two times this many positions (see add_interval)
    static constexpr uint64_t min_piece_length = 256;
    // the largest number of pieces of an interval
    static constexpr uint64_t max_pieces = 4 * num_strands;

    phi_strands(const index_t& index, report_fnc_t report) : index(index), report(report) {}

    // reports SA[i] = value
    void add_value(uint64_t tag, uint64_t i, uint64_t value)
    {
        uint64_t state = 0;
        report(tag, i, value, state);
    }

    /**
     * @brief reports SA[i + 1..e]
     * @param tag the tag of the range
     * @param i a position
     * @param value SA[i]
     * @param x the index of the input interval of M_Phi_inv containing value
     * @param e the last position, at least i
     */
    void add_right(uint64_t tag, uint64_t i, uint64_t value, uint64_t x, uint64_t e)
    {
        if (i < e) add({ .tag = tag, .pos = i, .direction = 1, .remaining = e - i, .phi = &index.M_Phi_inv() }, value, x);
    }

    /**
     * @brief reports SA[b..i - 1] from right to left
     * @param tag the tag of the range
     * @param i a position
     * @param value SA[i]
     * @param b the first position, at most i
     */
    void add_left(uint64_t tag, uint64_t i, uint64_t value, uint64_t b) requires(index_t::has_mphi)
    {
        if (b < i) add({ .tag = tag, .pos = i, .direction = -1, .remaining = i - b, .phi = &index.M_Phi() }, value,
            index.M_Phi().input_interval_at(value));
    }

    /**
     * @brief reports all values of the suffix array interval of a pattern except a known one, whose position is not known: the
     *        values to the right of it as long as the LCP values are at least m, then those to the left of it; the reported
     *        positions are not defined
     * @param tag the tag of the interval
     * @param value the known value
     * @param remaining the number of the other values
     * @param m the length of the pattern
     */
    void add_around(uint64_t tag, uint64_t value, uint64_t remaining, uint64_t m) requires(index_t::has_mphi)
    {
        if (remaining == 0) return;
        const auto& phi_inv = index.M_Phi_inv();
        const uint64_t x = phi_inv.input_interval_at(value);
        if (plcp_of_next(value - phi_inv.p(x), x) < m) add_left(tag, remaining, value, 0);
        else add({ .tag = tag, .pos = 0, .direction = 1, .remaining = remaining, .min_lcp = m, .value = value, .phi = &phi_inv }, value, x);
    }

    // a value of the suffix array and the index of the input interval of M_Phi_inv containing it
    struct value_t {
        uint64_t value;
        uint64_t x;
    };

    /**
     * @brief reports SA[b..e] (without SA[b], if it is given): the interval is split at the starting positions of BWT runs into
     *        pieces of similar lengths; the first piece is decoded from SA[b], or else with Phi from the start of the second one
     * @tparam interval_fnc_t type of the function mlf_interval
     * @param tag the tag of the interval
     * @param b the first position
     * @param e the last position
     * @param mlf_interval returns the index of the input interval of M_LF containing a position in [b, e]
     * @param first SA[b], if it is known (always without has_mphi)
     * @return whether the interval was added; false if it is short or no BWT run starts in [b + 1, e] near one of the positions
     *         at which it would be split
     */
    template <typename interval_fnc_t>
    bool add_interval(uint64_t tag, uint64_t b, uint64_t e, interval_fnc_t mlf_interval, std::optional<value_t> first = {})
    {
        const uint64_t length = e - b + 1;
        const uint64_t num_pieces = std::min(max_pieces, length / min_piece_length);
        uint64_t begin = b; // the start of the current piece
        value_t current = first.value_or(value_t {}); // SA[begin] (if begin = b, only if it is known)

        for (uint64_t j = 1; j < num_pieces; j++) {
            const uint64_t x = index.first_interval_of_run(mlf_interval(b + j * length / num_pieces));
            const uint64_t next_begin = index.M_LF().p(x);
            if (next_begin <= begin) continue;
            value_t next;
            index.init_phi_inv_at_run_start(x, next.value, next.x);
            add_value(tag, next_begin, next.value);

            if (begin > b || first.has_value()) add_right(tag, begin, current.value, current.x, next_begin - 1);
            else if constexpr (index_t::has_mphi) add_left(tag, next_begin, next.value, b);

            begin = next_begin;
            current = next;
        }

        if (begin == b) return false;
        add_right(tag, begin, current.value, current.x, e);
        return true;
    }

    // decodes the ranges that were added completely
    void finish() { while (num_active > 0) run(); }

private:
    using mphi_t = typename index_t::mphi_t;

    // a range that is being decoded
    struct strand_t {
        uint64_t tag;
        uint64_t pos; // the position of the last decoded value
        int64_t direction; // 1 (M_Phi_inv) or -1 (M_Phi)
        uint64_t remaining; // the number of values that are not decoded yet
        uint64_t state = 0; // see report_fnc_t
        uint64_t min_lcp = 0; // the length of the pattern, if the end of the range is not known (see add_around), else 0
        uint64_t value = 0; // with min_lcp > 0: the known value
        const mphi_t* phi = nullptr; // the move data structure of the direction
        uint64_t o = 0; // the last decoded value is p(x) + o, where o can be too large for x (see move_data_structure::start_move)
        uint64_t x = 0;
    };

    const index_t& index;
    report_fnc_t report;
    std::array<strand_t, num_strands> strands; // [0..num_active-1] the ranges that are being decoded
    uint64_t num_active = 0;

    // returns PLCP[Phi_inv(p(x) + o)] = LCP[i + 1] for SA[i] = p(x) + o, where x is an input interval of M_Phi_inv
    uint64_t plcp_of_next(uint64_t o, uint64_t x) const { return index.M_Phi_inv().template row<0>(x) - o; }

    // adds a range that starts after a value, which is in the x-th input interval of range.phi, in a free strand
    void add(const strand_t& range, uint64_t value, uint64_t x)
    {
        if (num_active == num_strands) run();
        start(strands[num_active++] = range, value, x);
    }

    // starts the decoding of a range after a value in the x-th input interval of strand.phi
    static void start(strand_t& strand, uint64_t value, uint64_t x)
    {
        strand.x = x;
        strand.o = value - strand.phi->p(x);
        strand.phi->start_move(strand.o, strand.x);
    }

    // decodes the ranges in turn until one of them ends
    void run()
    {
        for (;;) {
            for (uint64_t t = 0; t < num_active; t++) {
                strand_t& strand = strands[t];
                const uint64_t value = strand.phi->finish_move(strand.o, strand.x);
                strand.pos += strand.direction;
                report(strand.tag, strand.pos, value, strand.state);

                if (--strand.remaining == 0) [[unlikely]] {
                    strand = strands[--num_active];
                    return;
                }

                if constexpr (index_t::has_mphi) {
                    // the right end of the interval of the pattern: the other values are to the left of the known one
                    if (strand.min_lcp > 0 && plcp_of_next(strand.o, strand.x) < strand.min_lcp) [[unlikely]] {
                        strand.min_lcp = 0;
                        strand.direction = -1;
                        strand.phi = &index.M_Phi();
                        start(strand, strand.value, strand.phi->input_interval_at(strand.value));
                        continue;
                    }
                }

                strand.phi->start_move(strand.o, strand.x);
            }
        }
    }
};

#endif // MOVE_R_MOVE_R_PHI_STRANDS_HPP
