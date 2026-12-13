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
 * @file query_support.hpp
 * @brief whether a search context supports count or also locate, and which symbols an enumeration of its extensions
 *        reports
 */

#ifndef MOVE_R_MISC_QUERY_SUPPORT_HPP
#define MOVE_R_MISC_QUERY_SUPPORT_HPP

#include <cstdint>

/** @brief whether a query (or a search context) only counts occurrences or also locates them */
enum query_support_t : uint8_t {
    COUNT = 0,
    LOCATE = 1
};

/**
 * @brief whether an enumeration of the right extensions of a pattern reports the terminator symbol; a left
 *        extension with the terminator is never reported
 */
enum extension_scope_t : uint8_t {
    NO_TERM = 0, // all symbols of the text except the terminator
    TERM = 1     // all symbols of the text and the terminator (as the smallest symbol, reported as TERMINATOR_SYMBOL)
};

#endif // MOVE_R_MISC_QUERY_SUPPORT_HPP
