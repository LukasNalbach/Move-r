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
 * @file default_scheme.hpp
 * @brief the default search scheme: the minU schemes for k <= 7, the schemes of Columba for 8 <= k <= 13 and the
 *        balance scheme for larger k
 */

#ifndef MOVE_R_MOVE_RB_APM_SCHEMES_DEFAULT_SCHEME_HPP
#define MOVE_R_MOVE_RB_APM_SCHEMES_DEFAULT_SCHEME_HPP

#include <cstdint>

#include <move_rb/apm/schemes/search_scheme_tables.hpp>
#include <move_rb/apm/schemes/search_schemes.hpp>

/**
 * @brief returns the default search scheme for k errors: the minU scheme for k <= 7, the scheme of Columba for
 *        8 <= k <= 13 (see search_scheme_tables) and balance_scheme(k) for larger k
 * @param k the maximum number of errors
 * @return the default search scheme for k errors
 */
inline search_scheme_t default_scheme(uint16_t k)
{
    const search_scheme_family_t& min_u = *search_scheme_family("min-u");
    const search_scheme_family_t& columba = *search_scheme_family("columba");
    if (has_table_scheme(min_u, k)) return table_scheme(min_u, k);
    if (has_table_scheme(columba, k)) return table_scheme(columba, k);
    return balance_scheme(k);
}

#endif // MOVE_R_MOVE_RB_APM_SCHEMES_DEFAULT_SCHEME_HPP
