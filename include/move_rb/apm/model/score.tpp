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
 * @file score.tpp
 * @brief the score of a compiled error model (the methods of apm_costs_t)
 */

#ifndef MOVE_R_MOVE_RB_APM_MODEL_SCORE_TPP
#define MOVE_R_MOVE_RB_APM_MODEL_SCORE_TPP

#include <move_rb/apm/model/costs.hpp>

inline void apm_costs_t::compile_score(const apm_score_t& score, bool reverse_strand)
{
    _score_kind = score.kind;
    _min_score = score.min_score;
    _score.assign(_m * _num_ranks, 0);
    const uint64_t guide_offset = score.guide_offset.value_or(0);
    const uint64_t guide_length = _m - std::min(_m, guide_offset);
    std::fill(_sub.begin(), _sub.end(), apm_forbidden);
    uint64_t first_scored = _m, last_scored = 0;

    // a symbol of the read, mapped to P
    auto symbol_of = [&](char c) { return uint8_t(reverse_strand ? reverse_complement(std::string(1, c))[0] : c); };

    for (const apm_score_factor_t& factor : score.factors) {
        if (factor.pos >= guide_length) continue;
        const uint64_t pos = guide_offset + factor.pos;
        const uint64_t i = reverse_strand ? _m - 1 - pos : pos;
        const uint64_t r = _rank[symbol_of(factor.to)];
        if (_pattern[i] != symbol_of(factor.from) || r >= _num_ranks) continue;
        _sub[i * _num_ranks + r] = score.guide_offset && factor.factor > 0 ? 1 : score.cost_of(factor.factor);
        _score[i * _num_ranks + r] = factor.factor;
        first_scored = std::min(first_scored, i);
        last_scored = std::max(last_scored, i);
    }

    if (first_scored <= last_scored) _score_span = last_scored - first_scored;
    if (score.guide_offset && guide_length > 0) _score_span = std::min(guide_length, apm_score_tables::guide_length) - 1;

    if (_score_bulges) {
        _ins_score.assign(_m, 0);
        _del_score.assign((_m + 1) * _num_ranks, 0);

        const uint64_t pam_length = score.cfd_pam_length;
        const uint64_t cfd_guide_length = apm_score_tables::guide_length;

        if (_score_kind == APM_SCORE_CFD && _m > cfd_guide_length && pam_length == _m - cfd_guide_length
            && (guide_offset == 0 || guide_offset == pam_length)) {
            /* factor 1 for the bulges without a CFD factor: inserting the first guide symbol, and deleting a
               text symbol before the first or after the last guide symbol */
            _ins_score[reverse_strand ? _m - 1 - guide_offset : guide_offset] = 1;

            for (uint64_t pos : {guide_offset, guide_offset + cfd_guide_length}) {
                const uint64_t boundary = reverse_strand ? _m - pos : pos;
                std::fill_n(_del_score.begin() + boundary * _num_ranks, _num_ranks, 1);
            }
        }

        for (const apm_score_factor_t& factor : score.bulge_factors) {
            if (factor.pos >= guide_length) continue;
            const uint64_t pos = guide_offset + factor.pos;

            if (factor.from == '-') {
                const uint64_t boundary = reverse_strand ? _m - pos : pos;
                const uint64_t r = _rank[symbol_of(factor.to)];
                if (r < _num_ranks) _del_score[boundary * _num_ranks + r] = factor.factor;
            } else {
                const uint64_t i = reverse_strand ? _m - 1 - pos : pos;
                if (_pattern[i] == symbol_of(factor.from)) _ins_score[i] = factor.factor;
            }
        }
    }

    // without a guide, an insertion and a deletion have the costs of their factors
    if (!score.guide_offset) {
        std::fill(_ins.begin(), _ins.end(), apm_forbidden);
        std::fill(_del.begin(), _del.end(), apm_forbidden);

        if (_score_bulges) {
            for (uint64_t i = 0; i < _m; i++) _ins[i] = score.cost_of(_ins_score[i]);
            _del_of_rank.resize(_del_score.size());

            for (uint64_t x = 0; x < _del_score.size(); x++) {
                _del_of_rank[x] = score.cost_of(_del_score[x]);
                _del[x / _num_ranks] = std::min(_del[x / _num_ranks], _del_of_rank[x]);
            }
        }
    }
}

inline void apm_costs_t::forbid_low_factors()
{
    for (uint64_t x = 0; x < _m * _num_ranks; x++) if (_score[x] < _min_score) _sub[x] = apm_forbidden;

    if (_metric == EDIT_DISTANCE) {
        for (uint64_t i = 0; i < _m; i++) if (!_score_bulges || _ins_score[i] < _min_score) _ins[i] = apm_forbidden;

        for (uint64_t i = 1; i < _m; i++) {
            if (!_score_bulges || std::ranges::none_of(std::span(_del_score).subspan(i * _num_ranks, _num_ranks),
                [&](double factor) { return factor >= _min_score; })) _del[i] = apm_forbidden;
        }
    }
}

inline bool apm_costs_t::fits_min_score(std::span<const std::pair<uint64_t, uint8_t>> subs) const
{
    double score = 1;
    uint64_t first = _m, last = 0;

    for (const auto& [i, c] : subs) {
        score *= _score[i * _num_ranks + _rank[c]];
        first = std::min(first, i);
        last = std::max(last, i);
    }

    return score_of(score, first, last, subs.size()) >= _min_score;
}

inline double apm_costs_t::score_of(const cigar_t<uint8_t>& cigar) const
{
    double product = 1;
    uint64_t i = 0, first = _m, last = 0, count = 0;

    for (const cigar_run_t<uint8_t>& run : cigar) {
        if (run.op == cigar_op_t::MATCH) {
            i += run.len;
            continue;
        }

        const bool deletion = run.op == cigar_op_t::DEL;
        const uint64_t pos = deletion && _reverse_strand ? i - 1 : i;
        if (run.op == cigar_op_t::MISMATCH) product *= _score[i * _num_ranks + _rank[run.sym]];
        else if (_score_bulges) product *= deletion ? _del_score[i * _num_ranks + _rank[run.sym]] : _ins_score[i];
        first = std::min(first, pos);
        last = std::max(last, pos);
        count++;
        if (!deletion) i++;
    }

    return score_of(product, first, last, count);
}

inline double apm_costs_t::score_of(double score, uint64_t first, uint64_t last, uint64_t count) const
{
    if (_score_kind == APM_SCORE_MIT && count >= 2) {
        if (_score_span > 0) {
            const double mean_distance = double(last - first) / double(count - 1);
            score /= (double(_score_span) - mean_distance) / double(_score_span) * 4 + 1;
        }

        score /= double(count * count);
    }

    return score;
}

#endif // MOVE_R_MOVE_RB_APM_MODEL_SCORE_TPP
