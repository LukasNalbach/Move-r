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
 * @file apm.tpp
 * @brief search contexts of the parts of a pattern
 */

#ifndef MOVE_R_MOVE_RB_APM_APM_TPP
#define MOVE_R_MOVE_RB_APM_APM_TPP

#include <move_rb/apm/apm.hpp>

template <typename idx_t, query_support_t query_support>
inline auto apm_partition<idx_t, query_support>::context_of(const inp_t& P, uint64_t beg, uint64_t end) const
    -> std::tuple<ctx_t, bool>
{
    // no symbol of P matches the separator of the sequences
    for (uint64_t i = beg; i < end; i++) {
        if (is_sequence_separator(_index, std::make_unsigned_t<sym_t>(P[i]))) return { ctx_t(_index), false };
    }

    if constexpr (has_context_tables) {
        return _index.template apm_context_of<query_support>(std::span<const sym_t>(P.data() + beg, end - beg));
    } else {
        ctx_t ctx(_index);

        for (uint64_t i = end; i > beg; i--) {
            auto [next, ok] = ctx.extend(P[i - 1], LEFT);
            if (!ok) return { std::move(ctx), false };
            ctx = std::move(next);
        }

        return { std::move(ctx), true };
    }
}

#endif // MOVE_R_MOVE_RB_APM_APM_TPP
