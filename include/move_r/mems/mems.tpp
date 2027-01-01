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
 * @file mems.tpp
 * @brief the functions of mems.hpp
 */

#ifndef MOVE_R_MOVE_R_MEMS_MEMS_TPP
#define MOVE_R_MOVE_R_MEMS_MEMS_TPP

#include <move_r/mems/mems.hpp>

template <typename pattern_t, typename empty_context_t, typename extend_right_t>
void for_each_long_mem(const pattern_t& pattern, uint64_t min_length, empty_context_t make_empty_context,
    extend_right_t extend_right)
{
    const uint64_t m = std::size(pattern);
    const uint64_t length = std::max<uint64_t>(min_length, 1);
    uint64_t x = length - 1; // candidate end position of a MEM

    while (x < m) {
        auto ctx = make_empty_context();
        uint64_t s = x + 1; // P[s..x] occurs

        while (s > 0) {
            auto [next, occurs] = ctx.template extend<LEFT>(pattern[s - 1]);
            if (!occurs) break;
            ctx = std::move(next);
            s--;
        }

        if (x + 1 - s < length) {
            x = s + length - 1;
            continue;
        }

        x = extend_right(s, x, ctx) + 1;
    }
}

template <query_support_t query_support, typename index_t, typename pattern_t,
          typename report_t>
void report_long_mems(
    const index_t& index, const pattern_t& pattern, uint64_t min_length, report_t report)
{
    const uint64_t m = pattern.size();

    for_each_long_mem(pattern, min_length, [&]() { return index.template empty_context<query_support>(); },
        [&](uint64_t s, uint64_t x, auto& ctx) {
            uint64_t e = x; // P[s..e] occurs

            while (e + 1 < m) {
                auto [next, occurs] = ctx.template extend<RIGHT>(pattern[e + 1]);
                if (!occurs) break;
                ctx = std::move(next);
                e++;
            }

            report(s, e + 1 - s, ctx);
            return e;
        });
}

template <query_support_t query_support, direction_t dir, typename index_t, typename pattern_t,
          typename report_t, typename done_t, typename report_position_t>
void report_long_mems(
    const index_t& index, const std::vector<pattern_t>& patterns, uint64_t min_length, report_t report,
    done_t done, uint64_t num_interleaved, const kmer_context_table<index_t>* kmer_table,
    report_position_t report_position, uint64_t min_occ)
{
    using context_t = decltype(index.template empty_context<query_support>());
    using kmer_table_t = kmer_context_table<index_t>;
    static constexpr direction_t second_dir = dir == LEFT ? RIGHT : LEFT;
    constexpr bool reports_positions = !std::is_same_v<report_position_t, std::nullptr_t>;
    const uint64_t length = std::max<uint64_t>(min_length, 1);
    const uint64_t k = query_support == COUNT && kmer_table != nullptr && !kmer_table->empty() ? kmer_table->k() : 0;
    const uint64_t empty_count = index.template empty_context<COUNT>().num_occ();

    /* the positions below are positions in the view of a pattern P of length m: position v is P[v] (dir == LEFT) or
       P[m - 1 - v] (dir == RIGHT), so in the first phase, the match is always extended towards smaller view positions */
    auto symbol_at = [](const pattern_t& P, uint64_t m, uint64_t v) { return dir == LEFT ? P[v] : P[m - 1 - v]; };
    auto pattern_pos = [](uint64_t m, uint64_t v) { return dir == LEFT ? v : m - 1 - v; };

    // returns whether the string of length l with key key occurs at least min_occ times
    auto occurs_in_kmers = [&](uint64_t l, uint64_t key) {
        return min_occ <= 1 ? kmer_table->occurs(l, key) : kmer_table->count(l, key) >= min_occ;
    };

    // returns the key of the string at the view positions [v - l + 1, v]
    auto key_of = [&](const pattern_t& P, uint64_t m, uint64_t v, uint64_t l) {
        return dir == LEFT ? kmer_table->key_ending_at(P, v, l) : kmer_table->key_starting_at(P, m - 1 - v, l);
    };

    // returns the key of a string of length l without its first symbol in the view
    auto drop_first = [](uint64_t key, uint64_t l) {
        return dir == LEFT ? key & ((uint64_t { 1 } << (kmer_code_bits * (l - 1))) - 1) : key >> kmer_code_bits;
    };

    // returns the key of a string of length l without its last symbol in the view
    auto drop_last = [](uint64_t key, uint64_t l) {
        return dir == LEFT ? key >> kmer_code_bits : key & ((uint64_t { 1 } << (kmer_code_bits * (l - 1))) - 1);
    };

    // returns the key of a string of length l extended by the symbol with code c after its last symbol in the view
    auto append = [](uint64_t key, uint64_t l, uint64_t c) {
        return dir == LEFT ? (key << kmer_code_bits) | c : key | (c << (kmer_code_bits * l));
    };

    enum phase_t : uint8_t {
        _first, // ctx is the context of P[s..x], which is extended before s
        _first_lookup, // the entry of P[x - l + 1..x] (of length l and key key) is read next
        _second, // ctx is the context of P[s..e], which is extended after e
        _second_lookup // the entry of P[s..e + 1] (of length l and key key) is read next
    };

    struct state_t {
        uint64_t pattern = 0; // index of the pattern
        uint64_t x = 0; // candidate position
        uint64_t s = 0; // P[s..x] occurs (P[s..e] in the second phase)
        uint64_t e = 0; // end of the match in the second phase
        uint64_t l = 0; // in a lookup phase: the length of the string
        uint64_t key = 0; // in a lookup phase: the key of the string
        phase_t phase = _first;
        context_t ctx;
    };

    // starts the first phase of the candidate position x
    auto start = [&](state_t& st, uint64_t x) {
        st.x = x;
        st.s = x + 1;
        st.phase = _first;

        if constexpr (query_support == COUNT) {
            const uint64_t m = patterns[st.pattern].size();

            if (k != 0 && x < m) {
                st.l = std::min(k, x + 1);
                st.key = key_of(patterns[st.pattern], m, x, st.l);

                if (st.key != kmer_table_t::no_key) {
                    st.phase = _first_lookup;
                    kmer_table->prefetch(st.l, st.key);
                    return;
                }
            }
        }

        st.ctx = index.template empty_context<query_support>();
    };

    /* the first phase has ended with P[s..x] (ctx is its context, if the phase is _first); starts the second phase,
       or the next candidate; returns false <=> the pattern has no candidate left */
    auto end_first = [&](state_t& st, uint64_t m) -> bool {
        if constexpr (reports_positions) {
            const uint64_t len = st.x + 1 - st.s;
            const uint64_t i = pattern_pos(m, st.x);
            if (len == 0) report_position(st.pattern, i, 0, empty_count, (const context_t*) nullptr);
            else if (st.phase == _first_lookup) report_position(st.pattern, i, len, kmer_table->count(st.l, st.key), (const context_t*) nullptr);
            else report_position(st.pattern, i, len, st.ctx.num_occ(), &st.ctx);
        }

        if (st.x + 1 - st.s < length) {
            start(st, st.s + length - 1);
            return st.x < m;
        }

        st.e = st.x;

        if constexpr (query_support == COUNT) {

            if (st.phase == _first_lookup) {
                // the second phase continues with lookups while the match is shorter than k
                const uint8_t c = st.e + 1 < m ? kmer_table->code(uint8_t(symbol_at(patterns[st.pattern], m, st.e + 1)))
                    : kmer_table_t::no_code;

                if (st.l < k && c != kmer_table_t::no_code) {
                    st.key = append(st.key, st.l, c);
                    st.l++;
                    st.phase = _second_lookup;
                    kmer_table->prefetch(st.l, st.key);
                    return true;
                }

                st.ctx = kmer_table->context(st.l, st.key);
            }
        }

        st.phase = _second;
        return true;
    };

    // reports P[s..e] (ctx is its context) and starts the next candidate; returns false <=> no candidate is left
    auto end_second = [&](state_t& st, uint64_t m) -> bool {
        report(st.pattern, dir == LEFT ? st.s : m - 1 - st.e, st.e + 1 - st.s, st.ctx);
        start(st, st.e + 1);
        return st.x < m;
    };

    // performs one step; returns false <=> the pattern has no candidate left
    auto step = [&](state_t& st) -> bool {
        const pattern_t& P = patterns[st.pattern];
        const uint64_t m = P.size();

        if constexpr (query_support == COUNT) {

            if (st.phase == _first_lookup) {

                if (occurs_in_kmers(st.l, st.key)) {
                    st.s = st.x + 1 - st.l;

                    // the longest string ending at x that occurs is longer than k - 1: extend it with M_LF
                    if (st.l == k && st.s > 0) {
                        st.ctx = kmer_table->context(st.l, st.key);
                        st.phase = _first;
                        st.ctx.template prefetch_extend<dir>(symbol_at(P, m, st.s - 1));
                        return true;
                    }

                    return end_first(st, m);
                }

                // the string of length l - 1 ending at x is read next
                if (st.l > 1) {
                    st.key = drop_first(st.key, st.l);
                    st.l--;
                    kmer_table->prefetch(st.l, st.key);
                    return true;
                }

                // P[x] does not occur
                st.s = st.x + 1;
                st.phase = _first;
                return end_first(st, m);
            }

            if (st.phase == _second_lookup) {

                if (occurs_in_kmers(st.l, st.key)) {
                    st.e++;
                    if constexpr (reports_positions) report_position(st.pattern, pattern_pos(m, st.e), st.l, kmer_table->count(st.l, st.key), (const context_t*) nullptr);
                    const uint8_t c = st.e + 1 < m ? kmer_table->code(uint8_t(symbol_at(P, m, st.e + 1))) : kmer_table_t::no_code;

                    if (st.l < k && c != kmer_table_t::no_code) {
                        st.key = append(st.key, st.l, c);
                        st.l++;
                        kmer_table->prefetch(st.l, st.key);
                        return true;
                    }

                    st.ctx = kmer_table->context(st.l, st.key);
                    st.phase = _second;
                    if (st.e + 1 < m) return true;
                    return end_second(st, m);
                }

                st.ctx = kmer_table->context(st.l - 1, drop_last(st.key, st.l));
                return end_second(st, m);
            }
        }

        if (st.phase == _first) {

            if (st.s > 0) {
                auto [next, occurs] = st.ctx.template extend<dir>(symbol_at(P, m, st.s - 1));

                if (occurs && (min_occ <= 1 || next.num_occ() >= min_occ)) {
                    st.ctx = std::move(next);
                    st.s--;
                    if (st.s > 0) st.ctx.template prefetch_extend<dir>(symbol_at(P, m, st.s - 1));
                    return true;
                }
            }

            if (!end_first(st, m)) return false;
            if (st.phase != _second) return true;
        }

        if (st.e + 1 < m) {
            auto [next, occurs] = st.ctx.template extend<second_dir>(symbol_at(P, m, st.e + 1));

            if (occurs && (min_occ <= 1 || next.num_occ() >= min_occ)) {
                st.ctx = std::move(next);
                st.e++;
                if constexpr (reports_positions) report_position(st.pattern, pattern_pos(m, st.e), st.e + 1 - st.s, st.ctx.num_occ(), &st.ctx);
                if (st.e + 1 < m) st.ctx.template prefetch_extend<second_dir>(symbol_at(P, m, st.e + 1));
                return true;
            }
        }

        return end_second(st, m);
    };

    uint64_t next_pattern = 0;

    // assigns the next pattern with a candidate position to a state; returns false <=> no pattern is left
    auto start_next_pattern = [&](state_t& st) -> bool {
        while (next_pattern < patterns.size()) {
            st.pattern = next_pattern++;
            start(st, length - 1);
            if (st.x < patterns[st.pattern].size()) return true;
            done(st.pattern);
        }

        return false;
    };

    std::vector<state_t> states(std::max<uint64_t>(1, num_interleaved));
    uint64_t num_states = 0;
    while (num_states < states.size() && start_next_pattern(states[num_states])) num_states++;

    while (num_states != 0) {
        for (uint64_t i = 0; i < num_states;) {

            if (step(states[i])) {
                i++;
            } else {
                done(states[i].pattern);
                if (start_next_pattern(states[i])) i++;
                else std::swap(states[i], states[--num_states]);
            }
        }
    }
}

template <typename pattern_t>
no_init_vector<uint64_t> max_lcp_with_other_suffixes(const pattern_t& pattern)
{
    static_assert(sizeof(typename pattern_t::value_type) == 1, "the suffix array of the pattern is built over bytes");
    uint64_t n = pattern.size();
    if (n > uint64_t(std::numeric_limits<int32_t>::max()))
        throw std::length_error("MUM query is too long for libsais");

    no_init_vector<int32_t> suffix_array;
    resize_no_init(suffix_array, n);
    if (n != 0 && libsais(
            reinterpret_cast<const uint8_t*>(pattern.data()),
            suffix_array.data(), int32_t(n), 0, nullptr) != 0)
        throw std::runtime_error("libsais failed for MUM query");

    // the inverse suffix array of the pattern: [0..n-1] the rank of the suffix starting at position i
    no_init_vector<uint64_t> rank;
    resize_no_init(rank, n);

    for (uint64_t i = 0; i < n; i++)
        rank[suffix_array[i]] = i;

    // the LCP array of the pattern: [0..n-1] lcp[r] = length of the longest common prefix of the suffixes SA[r-1] and
    // SA[r] (lcp[0] = 0), computed with Kasai's algorithm
    no_init_vector<uint64_t> lcp;
    resize_no_init(lcp, n);
    if (n != 0) lcp[0] = 0;
    uint64_t height = 0;

    for (uint64_t position = 0; position < n; position++) {
        uint64_t r = rank[position];
        if (r == 0) continue;
        uint64_t other = suffix_array[r - 1];
        while (position + height < n && other + height < n &&
               pattern[position + height] == pattern[other + height])
            height++;
        lcp[r] = height;
        if (height != 0) height--;
    }

    // the result for a suffix is the maximum of the LCP values with its two neighbours in the suffix array
    no_init_vector<uint64_t> longest;
    resize_no_init(longest, n);

    for (uint64_t position = 0; position < n; position++) {
        uint64_t r = rank[position];
        longest[position] = lcp[r];
        if (r + 1 < n)
            longest[position] = std::max(longest[position], lcp[r + 1]);
    }

    return longest;
}

template <query_support_t query_support, typename index_t, typename pattern_t,
          typename report_t>
void report_mums(
    const index_t& index,
    const pattern_t& pattern,
    uint64_t min_length,
    report_t report,
    bool unique_in_text_only)
{
    no_init_vector<uint64_t> longest_other;
    if (!unique_in_text_only)
        longest_other = max_lcp_with_other_suffixes(pattern);

    report_long_mems<query_support>(
        index, pattern, min_length,
        [&](uint64_t position, uint64_t length, auto& context) {
            if (context.num_occ() != 1) return;
            if (!unique_in_text_only && longest_other[position] >= length) return;
            report(position, length, context);
        });
}

#endif // MOVE_R_MOVE_R_MEMS_MEMS_TPP
