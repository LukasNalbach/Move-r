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
 * @file lcp_interval_minima.tpp
 * @brief the methods of lcp_interval_minima: building, the queries of the minima, storing and loading
 */

#ifndef MOVE_R_DATA_STRUCTURES_LCP_INTERVAL_MINIMA_TPP
#define MOVE_R_DATA_STRUCTURES_LCP_INTERVAL_MINIMA_TPP

#include <algorithm>
#include <omp.h>
#include <stdexcept>
#include <data_structures/lcp_interval_minima.hpp>

template <typename size_fnc_t>
lcp_interval_minima::widths_t lcp_interval_minima::choose_widths(const interleaved_bit_aligned_vectors& values,
    uint8_t max_bits, size_fnc_t mlf_bytes, uint64_t min_intervals_per_exception, uint64_t num_threads)
{
    const uint64_t k = values.size();
    /* hist[(t * dim_s + s) * dim_c + c] = the number of input intervals with std::bit_width(min(x) + 1) = t,
       std::bit_width(top(x) - min(x) + 1) = s and std::bit_width(number of pairs + 1) = c; the
       values of an input interval fit into rows of widths t, s and c iff they are smaller than the masks of these widths */
    /* t, s and c are at most max_bits - 1: with a row of this width, no bits remain for the other two rows, so an
       input interval with a larger width is an exception for all widths */
    const uint64_t dim_t = std::max<uint64_t>(1, max_bits);
    const uint64_t dim_s = dim_t;
    const uint64_t dim_c = dim_t;
    std::vector<uint64_t> hist(dim_t * dim_s * dim_c, 0);
    uint64_t total_pairs = 0;
    uint64_t max_top = 0;

    #pragma omp parallel num_threads(num_threads)
    {
        std::vector<uint64_t> local(dim_t * dim_s * dim_c, 0);
        uint64_t local_pairs = 0;
        uint64_t local_max_top = 0;

        #pragma omp for
        for (uint64_t x = 0; x < k; x++) {
            const uint64_t top = values.get<0, uint64_t>(x);
            const uint64_t minimum = values.get<1, uint64_t>(x);
            const uint64_t count = values.get<2, uint64_t>(x);
            const uint64_t t = std::min<uint64_t>(dim_t - 1, std::bit_width(minimum + 1));
            const uint64_t s = std::min<uint64_t>(dim_s - 1, std::bit_width(top - minimum + 1));
            const uint64_t c = std::min<uint64_t>(dim_c - 1, std::bit_width(count + 1));
            local[(t * dim_s + s) * dim_c + c]++;
            local_pairs += count;
            local_max_top = std::max(local_max_top, top);
        }

        #pragma omp critical
        {
            for (uint64_t i = 0; i < local.size(); i++) hist[i] += local[i];
            total_pairs += local_pairs;
            max_top = std::max(max_top, local_max_top);
        }
    }

    // cumulative counts: hist[(t * dim_s + s) * dim_c + c] = the number of input intervals whose values fit into
    // widths t, s and c
    for (uint64_t t = 0; t < dim_t; t++)
        for (uint64_t s = 0; s < dim_s; s++)
            for (uint64_t c = 1; c < dim_c; c++) hist[(t * dim_s + s) * dim_c + c] += hist[(t * dim_s + s) * dim_c + c - 1];

    for (uint64_t t = 0; t < dim_t; t++)
        for (uint64_t s = 1; s < dim_s; s++)
            for (uint64_t c = 0; c < dim_c; c++) hist[(t * dim_s + s) * dim_c + c] += hist[(t * dim_s + s - 1) * dim_c + c];

    for (uint64_t t = 1; t < dim_t; t++)
        for (uint64_t s = 0; s < dim_s; s++)
            for (uint64_t c = 0; c < dim_c; c++) hist[(t * dim_s + s) * dim_c + c] += hist[((t - 1) * dim_s + s) * dim_c + c];

    // the exceptions store min(x), top(x), the index of the first pair and the number of pairs
    const uint64_t exception_bits = 2 * std::bit_width(max_top) + 2 * std::bit_width(total_pairs);
    // the size (in bytes) of M_LF for each total width of the rows (0: not computed yet)
    std::vector<uint64_t> bytes_of(max_bits + 1, 0);
    uint64_t best_size = std::numeric_limits<uint64_t>::max();
    widths_t best;

    // try all widths with few enough exceptions
    for (uint64_t t = 1; t < dim_t; t++) {
        for (uint64_t s = 1; s < dim_s; s++) {
            for (uint64_t c = 1; c < dim_c; c++) {
                if (t + s + c > max_bits) continue;
                const uint64_t num_exceptions = k - hist[(t * dim_s + s) * dim_c + c];
                if (min_intervals_per_exception * num_exceptions > k) continue;
                if (bytes_of[t + s + c] == 0) bytes_of[t + s + c] = mlf_bytes(uint8_t(t + s + c));
                const uint64_t size = 8 * bytes_of[t + s + c] + num_exceptions * exception_bits;

                if (size < best_size) {
                    best_size = size;
                    best = { .min = uint8_t(t), .top_minus_min = uint8_t(s), .num_pairs = uint8_t(c) };
                }
            }
        }
    }

    if (best_size == std::numeric_limits<uint64_t>::max())
        throw std::invalid_argument("lcp_interval_minima: the LCP values do not fit into the rows of M_LF");

    return best;
}

inline lcp_interval_minima::lcp_interval_minima(const interleaved_bit_aligned_vectors& values,
    const interleaved_bit_aligned_vectors& all_pairs, widths_t widths, uint64_t intervals_per_line, uint64_t num_lines,
    uint64_t group_size, no_init_vector<uint64_t>& line_pairs, uint64_t num_threads)
    : row_widths(widths), log_group_size(uint8_t(std::bit_width(group_size) - 1))
{
    const uint64_t k = values.size();

    /* for each line of M_LF: the index in all_pairs of its first pair, the index in pairs of its first stored pair,
       the index of its first exception and the index of the first pair of its first exception; first the numbers of
       each line, then their prefix sums */
    no_init_vector<uint64_t> all_pairs_begin, exceptions_begin, exception_pairs_begin;
    resize_no_init(all_pairs_begin, num_lines + 1);
    resize_no_init(line_pairs, num_lines + 1);
    resize_no_init(exceptions_begin, num_lines + 1);
    resize_no_init(exception_pairs_begin, num_lines + 1);
    all_pairs_begin[0] = line_pairs[0] = exceptions_begin[0] = exception_pairs_begin[0] = 0;

    #pragma omp parallel for num_threads(num_threads)
    for (uint64_t b = 0; b < num_lines; b++) {
        uint64_t num_all_pairs = 0, num_stored_pairs = 0, num_line_exceptions = 0, num_exception_pairs = 0;

        for (uint64_t x = b * intervals_per_line; x < std::min(k, (b + 1) * intervals_per_line); x++) {
            const uint64_t count = values.get<2, uint64_t>(x);
            num_all_pairs += count;

            if (is_exception(widths, values.get<0, uint64_t>(x), values.get<1, uint64_t>(x), count)) {
                num_line_exceptions++;
                num_exception_pairs += count;
            } else {
                num_stored_pairs += count;
            }
        }

        all_pairs_begin[b + 1] = num_all_pairs;
        line_pairs[b + 1] = num_stored_pairs;
        exceptions_begin[b + 1] = num_line_exceptions;
        exception_pairs_begin[b + 1] = num_exception_pairs;
    }

    for (uint64_t b = 0; b < num_lines; b++) {
        all_pairs_begin[b + 1] += all_pairs_begin[b];
        line_pairs[b + 1] += line_pairs[b];
        exceptions_begin[b + 1] += exceptions_begin[b];
        exception_pairs_begin[b + 1] += exception_pairs_begin[b];
    }

    if (all_pairs_begin[num_lines] != all_pairs.size())
        throw std::invalid_argument("lcp_interval_minima: the numbers of pairs do not match the pairs");

    // the widths of the arrays
    const uint8_t width_value = uint8_t(all_pairs.width_of(1));
    uint8_t width_max_lcp = width_value;
    uint64_t max_count = 0;

    #pragma omp parallel for num_threads(num_threads) reduction(max : width_max_lcp, max_count)
    for (uint64_t x = 0; x < k; x++) {
        width_max_lcp = std::max<uint8_t>(width_max_lcp, std::bit_width(values.get<0, uint64_t>(x)));
        max_count = std::max(max_count, values.get<2, uint64_t>(x));
    }

    pairs = interleaved_bit_aligned_vectors({ uint8_t(all_pairs.width_of(0)), width_value });
    exception_pairs = interleaved_bit_aligned_vectors({ uint8_t(all_pairs.width_of(0)), width_value });
    exceptions = interleaved_bit_aligned_vectors({ width_max_lcp, width_max_lcp,
        std::max<uint8_t>(1, std::bit_width(exception_pairs_begin[num_lines])), std::max<uint8_t>(1, std::bit_width(max_count)) });
    first_exception_of_line = interleaved_bit_aligned_vectors({ std::max<uint8_t>(1, std::bit_width(exceptions_begin[num_lines])) });
    pairs.resize_no_init(line_pairs[num_lines], num_threads);
    exception_pairs.resize_no_init(exception_pairs_begin[num_lines], num_threads);
    exceptions.resize_no_init(exceptions_begin[num_lines], num_threads);
    first_exception_of_line.resize_no_init(num_lines, num_threads);

    // copy the pairs of each line to pairs or exception_pairs, and store the exceptions
    #pragma omp parallel for num_threads(num_threads)
    for (uint64_t b = 0; b < num_lines; b++) {
        first_exception_of_line.set_parallel<0, uint64_t>(b, exceptions_begin[b]);
        uint64_t all_pair = all_pairs_begin[b];
        uint64_t stored_pair = line_pairs[b];
        uint64_t exception = exceptions_begin[b];
        uint64_t exception_pair = exception_pairs_begin[b];

        for (uint64_t x = b * intervals_per_line; x < std::min(k, (b + 1) * intervals_per_line); x++) {
            const uint64_t top = values.get<0, uint64_t>(x);
            const uint64_t minimum = values.get<1, uint64_t>(x);
            const uint64_t count = values.get<2, uint64_t>(x);

            if (is_exception(widths, top, minimum, count)) {
                exceptions.set_parallel<0, uint64_t>(exception, minimum);
                exceptions.set_parallel<1, uint64_t>(exception, top);
                exceptions.set_parallel<2, uint64_t>(exception, exception_pair);
                exceptions.set_parallel<3, uint64_t>(exception, count);
                exception++;

                for (uint64_t i = 0; i < count; i++, all_pair++, exception_pair++) {
                    exception_pairs.set_parallel<0, uint64_t>(exception_pair, all_pairs.get<0, uint64_t>(all_pair));
                    exception_pairs.set_parallel<1, uint64_t>(exception_pair, all_pairs.get<1, uint64_t>(all_pair));
                }
            } else {
                for (uint64_t i = 0; i < count; i++, all_pair++, stored_pair++) {
                    pairs.set_parallel<0, uint64_t>(stored_pair, all_pairs.get<0, uint64_t>(all_pair));
                    pairs.set_parallel<1, uint64_t>(stored_pair, all_pairs.get<1, uint64_t>(all_pair));
                }
            }
        }
    }

    // the smallest min(x) of each group of input intervals, for the minimum over many input intervals
    group_minima = min_tree<>(div_ceil<uint64_t>(k, group_size), width_max_lcp, [&](uint64_t g) {
        uint64_t minimum = (uint64_t { 1 } << width_max_lcp) - 1;

        for (uint64_t x = g << log_group_size; x < std::min(k, (g + 1) << log_group_size); x++)
            minimum = std::min(minimum, values.get<1, uint64_t>(x));

        return minimum;
    }, num_threads);
}

inline lcp_interval_minima::reader lcp_interval_minima::get_reader(uint8_t width_L) const
{
    return { .minima = this, .mask_L = low_bits_mask(width_L), .mask_min = low_bits_mask(row_widths.min),
        .mask_diff = low_bits_mask(row_widths.top_minus_min), .mask_count = low_bits_mask(row_widths.num_pairs), .min_bit = width_L,
        .diff_bit = uint8_t(width_L + row_widths.min),
        .count_bit = uint8_t(width_L + row_widths.min + row_widths.top_minus_min) };
}

inline uint64_t lcp_interval_minima::reader::exception_index(const record_reader& mlf, const uint64_t* B, uint64_t j) const
{
    // the exceptions before the line, plus those before record j in the line
    uint64_t index = minima->first_exception_of_line.template get<0, uint64_t>(mlf.line_index(B));
    for (uint64_t i = 0; i < j; i++) if (is_exception(mlf.extras(B, i))) index++;
    return index;
}

inline uint64_t lcp_interval_minima::reader::first_pair_index(const record_reader& mlf, const uint64_t* B, uint64_t j) const
{
    // the index of the first pair of the line, plus the numbers of pairs before record j in the line
    uint64_t begin = mlf.header_value(B);

    for (uint64_t i = 0; i < j; i++) {
        const uint64_t e = mlf.extras(B, i);
        if (!is_exception(e)) begin += (e >> count_bit) & mask_count;
    }

    return begin;
}

inline bool lcp_interval_minima::reader::prefetch_pairs(
    const record_reader& mlf, const uint64_t* B, uint64_t j, uint64_t e, uint64_t bound, uint64_t& begin) const
{
    if (!(has_pairs(e) & (min_field(e) < bound) & !is_exception(e))) [[likely]] return false;
    begin = first_pair_index(mlf, B, j);
    minima->pairs.prefetch(begin);
    return true;
}

lcp_interval_minima::interior_t lcp_interval_minima::reader::interior_minima(
    const record_reader& mlf, const uint64_t* B, uint64_t j, uint64_t e, uint64_t o) const
{
    if (!is_exception(e)) [[likely]] {
        if (!has_pairs(e)) return {};
        return pairs_minima(first_pair_index(mlf, B, j), e, o);
    }

    const uint64_t index = exception_index(mlf, B, j);
    const uint64_t begin = minima->exceptions.template get<2, uint64_t>(index);
    return minima_of(minima->exception_pairs, begin, begin + minima->exceptions.template get<3, uint64_t>(index), o);
}

inline lcp_interval_minima::interior_t lcp_interval_minima::reader::pairs_minima(
    uint64_t begin, uint64_t e, uint64_t o) const
{
    return minima_of(minima->pairs, begin, begin + ((e >> count_bit) & mask_count), o);
}

inline lcp_interval_minima::interior_t lcp_interval_minima::minima_of(const interleaved_bit_aligned_vectors& pairs,
    uint64_t begin, uint64_t end, uint64_t o)
{
    interior_t minima;
    auto offset = [&](uint64_t i) { return pairs.template get<0, uint64_t>(i); };
    auto value = [&](uint64_t i) { return pairs.template get<1, uint64_t>(i); };

    // few pairs: scan them
    if (end - begin <= scan_limit_of(pairs)) {
        for (uint64_t i = begin; i < end; i++) {
            if (offset(i) <= o) minima.prefix = std::min(minima.prefix, value(i));
            else minima.suffix = std::min(minima.suffix, value(i));
        }

        return minima;
    }

    /* in increasing order of the offsets, the values decrease down to the smallest one (the prefix minima) and then
       increase (the suffix minima); bottom is the first pair with the smallest value */
    uint64_t lo = begin;
    uint64_t hi = end - 1;

    while (lo < hi) {
        const uint64_t mid = lo + (hi - lo) / 2;
        if (value(mid) <= value(mid + 1)) hi = mid;
        else lo = mid + 1;
    }

    const uint64_t bottom = lo;
    // the first pair with an offset after o
    lo = begin;
    hi = end;

    while (lo < hi) {
        const uint64_t mid = lo + (hi - lo) / 2;
        if (offset(mid) <= o) lo = mid + 1;
        else hi = mid;
    }

    if (lo > begin) minima.prefix = value(std::min(lo - 1, bottom));
    if (lo < end) minima.suffix = value(std::max(lo, bottom));
    return minima;
}

inline void lcp_interval_minima::serialize(std::ostream& out) const
{
    out.write((char*) &row_widths.min, sizeof(uint8_t));
    out.write((char*) &row_widths.top_minus_min, sizeof(uint8_t));
    out.write((char*) &row_widths.num_pairs, sizeof(uint8_t));
    pairs.serialize(out);
    exceptions.serialize(out);
    exception_pairs.serialize(out);
    first_exception_of_line.serialize(out);
    out.write((char*) &log_group_size, sizeof(uint8_t));
    group_minima.serialize(out);
}

inline void lcp_interval_minima::load(std::istream& in)
{
    in.read((char*) &row_widths.min, sizeof(uint8_t));
    in.read((char*) &row_widths.top_minus_min, sizeof(uint8_t));
    in.read((char*) &row_widths.num_pairs, sizeof(uint8_t));
    pairs.load(in);
    exceptions.load(in);
    exception_pairs.load(in);
    first_exception_of_line.load(in);
    in.read((char*) &log_group_size, sizeof(uint8_t));
    group_minima.load(in);
}

#endif // MOVE_R_DATA_STRUCTURES_LCP_INTERVAL_MINIMA_TPP
