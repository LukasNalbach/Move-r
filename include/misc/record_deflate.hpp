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
 * @file record_deflate.hpp
 * @brief compresses data that consists of similar records in the format DEFLATE (RFC 1951): each record is compared with one
 *        earlier record that the caller names, so no matches are searched
 */

#ifndef MOVE_R_MISC_RECORD_DEFLATE_HPP
#define MOVE_R_MISC_RECORD_DEFLATE_HPP

#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstring>
#include <span>
#include <string_view>
#include <vector>

// a record of the data that record_deflater compresses
struct similar_record_t {
    uint32_t begin; // the position of the record in the data; it ends where the next record begins
    uint32_t reference; // the position of a similar record before it, or begin if there is none
};

namespace deflate_format {

inline constexpr uint64_t min_match_length = 3;
inline constexpr uint64_t max_match_length = 258;
inline constexpr uint64_t max_match_distance = 32768;

// the numbers of symbols of the three codes of a block (see RFC 1951, sections 3.2.5 and 3.2.7)
inline constexpr uint64_t num_literal_symbols = 286; // the literals, the end of the block and the lengths of the matches
inline constexpr uint64_t num_distance_symbols = 30; // the distances of the matches
inline constexpr uint64_t num_length_symbols = 19; // the code lengths of the other two codes

// the largest lengths of the codes in bits
inline constexpr uint8_t max_code_bits = 15;
inline constexpr uint8_t max_length_code_bits = 7;

inline constexpr uint32_t end_of_block_symbol = 256;
inline constexpr uint32_t first_length_symbol = 257;
inline constexpr uint32_t last_length_symbol = 285;

// the symbols of the code lengths that repeat a length, and the smallest and the largest number of repetitions
inline constexpr uint32_t repeat_previous_symbol = 16; // 3 to 6 times, 2 extra bits
inline constexpr uint32_t repeat_zero_symbol = 17; // 3 to 10 times, 3 extra bits
inline constexpr uint32_t repeat_zero_long_symbol = 18; // 11 to 138 times, 7 extra bits

// the order in which the lengths of the codes of the code lengths are stored
inline constexpr std::array<uint8_t, num_length_symbols> length_symbol_order { 16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13,
    2, 14, 1, 15 };

// the first bits of the last block of a stream with its own codes: BFINAL = 1 and BTYPE = 10
inline constexpr uint64_t last_block_header = 0b101;
inline constexpr uint8_t block_header_bits = 3;

// the symbol of a length or a distance of a match and its extra bits
struct match_symbol_t {
    uint16_t symbol = 0;
    uint16_t extra = 0;
    uint8_t extra_bits = 0;
};

// [min_match_length..max_match_length] the symbol of each length of a match
inline constexpr std::array<match_symbol_t, max_match_length + 1> length_symbols = [] {
    std::array<match_symbol_t, max_match_length + 1> symbols {};
    uint64_t length = min_match_length;

    // the first 8 symbols have no extra bits, then each group of 4 symbols has one more than the group before it
    for (uint32_t x = 0; x < last_length_symbol - first_length_symbol; x++) {
        const uint8_t extra_bits = x < 8 ? 0 : uint8_t(x / 4 - 1);
        for (uint32_t extra = 0; extra < (uint32_t{1} << extra_bits); extra++)
            symbols[length++] = { uint16_t(first_length_symbol + x), uint16_t(extra), extra_bits };
    }

    symbols[max_match_length] = { last_length_symbol };
    return symbols;
}();

// returns the symbol of a distance of a match
constexpr match_symbol_t distance_symbol(uint64_t distance)
{
    const uint32_t offset = uint32_t(distance - 1);
    if (offset < 4) return { uint16_t(offset) };
    const uint8_t extra_bits = uint8_t(std::bit_width(offset) - 2);
    return { uint16_t(2 * extra_bits + (offset >> extra_bits)), uint16_t(offset & ((uint32_t{1} << extra_bits) - 1)), extra_bits };
}

// returns the lowest num_bits bits of a value (at most 16) in reversed order
constexpr uint16_t reverse_bits(uint32_t value, uint8_t num_bits)
{
    value = (value & 0x5555) << 1 | (value >> 1 & 0x5555);
    value = (value & 0x3333) << 2 | (value >> 2 & 0x3333);
    value = (value & 0x0f0f) << 4 | (value >> 4 & 0x0f0f);
    value = (value & 0x00ff) << 8 | (value >> 8 & 0x00ff);
    return uint16_t(value >> (16 - num_bits));
}

/** @brief a Huffman code with limited lengths for the symbols 0..num_symbols-1 */
template <uint64_t num_symbols, uint8_t max_bits>
class huffman_code {
public:
    std::array<uint32_t, num_symbols> frequencies; // [0..num_symbols-1] the number of occurrences of each symbol
    std::array<uint8_t, num_symbols> lengths; // [0..num_symbols-1] the length of the code of each symbol (0: it does not occur)
    std::array<uint16_t, num_symbols> codes; // [0..num_symbols-1] the code of each symbol, its first bit is the lowest one

    // computes lengths and codes from frequencies
    void build()
    {
        lengths.fill(0);
        // a code has at least two symbols, so that it is complete
        uint64_t num_missing = 2 - std::min<uint64_t>(2, num_symbols - std::count(frequencies.begin(), frequencies.end(), 0));
        for (uint32_t x = 0; num_missing > 0; x++) if (frequencies[x] == 0) { frequencies[x] = 1; num_missing--; }
        const uint64_t num_leaves = sort_symbols();

        // the two nodes with the smallest frequencies get a common parent until one node is left
        for (uint64_t x = 0; x < num_leaves; x++) nodes[x].frequency = frequencies[order[x]];
        const uint64_t num_nodes = 2 * num_leaves - 1;
        uint64_t leaf = 0, inner = num_leaves; // the first leaf and the first inner node without a parent

        for (uint64_t next = num_leaves; next < num_nodes; next++) {
            nodes[next].frequency = 0;

            for (uint64_t child = 0; child < 2; child++) {
                const bool take_leaf = leaf < num_leaves && (inner == next || nodes[leaf].frequency <= nodes[inner].frequency);
                tree_node_t& node = nodes[take_leaf ? leaf++ : inner++];
                nodes[next].frequency += node.frequency;
                node.parent = uint16_t(next);
            }
        }

        // [1..max_bits] the number of codes of each length; longer codes are shortened to max_bits
        std::array<uint32_t, max_bits + 1> num_codes {};
        nodes[num_nodes - 1].depth = 0;

        for (uint64_t x = num_nodes - 1; x-- > 0;) {
            nodes[x].depth = nodes[nodes[x].parent].depth + 1;
            if (x < num_leaves) num_codes[std::min<uint64_t>(nodes[x].depth, max_bits)]++;
        }

        // the share of the code words of max_bits bits that are used; while it is too large, a shorter code gets one more bit and
        // one of the longest codes becomes its sibling
        uint64_t used = 0;
        for (uint8_t length = 1; length <= max_bits; length++) used += uint64_t{num_codes[length]} << (max_bits - length);

        for (; used > uint64_t{1} << max_bits; used--) {
            uint8_t length = max_bits - 1;
            while (num_codes[length] == 0) length--;
            num_codes[length]--;
            num_codes[length + 1] += 2;
            num_codes[max_bits]--;
        }

        // the least frequent symbols get the longest codes
        uint64_t next_leaf = 0;
        for (uint8_t length = max_bits; length > 0; length--)
            for (uint32_t x = 0; x < num_codes[length]; x++) lengths[order[next_leaf++]] = length;

        // the codes of the same length are consecutive in the order of their symbols (RFC 1951, section 3.2.2)
        std::array<uint32_t, max_bits + 1> next_code {};
        for (uint8_t length = 1; length < max_bits; length++) next_code[length + 1] = (next_code[length] + num_codes[length]) << 1;

        for (uint64_t x = 0; x < num_symbols; x++) if (lengths[x] > 0) codes[x] = reverse_bits(next_code[lengths[x]]++, lengths[x]);
    }

private:
    // a node of the Huffman tree; the leaves come first, in the order of their frequencies
    struct tree_node_t {
        uint32_t frequency;
        uint16_t parent;
        uint16_t depth;
    };

    std::array<uint32_t, num_symbols> order; // the symbols that occur in the order of their frequencies
    std::array<tree_node_t, 2 * num_symbols> nodes;

    // computes order and returns the number of symbols that occur
    uint64_t sort_symbols()
    {
        // the symbols are sorted by counting; those with a frequency of at least num_symbols are sorted by comparisons afterwards
        auto key = [&](uint32_t x) { return std::min<uint32_t>(frequencies[x], num_symbols); };
        std::array<uint32_t, num_symbols + 2> begins {}; // begins[y + 1] is the position in order after the symbols with key y
        for (uint32_t x = 0; x < num_symbols; x++) begins[key(x) + 1]++;
        begins[1] = 0; // the symbols that do not occur
        for (uint64_t y = 2; y < begins.size(); y++) begins[y] += begins[y - 1];
        const uint64_t num_occurring = begins.back();
        const uint64_t first_frequent = begins[num_symbols];
        for (uint32_t x = 0; x < num_symbols; x++) if (frequencies[x] > 0) order[begins[key(x)]++] = x;

        std::sort(order.begin() + first_frequent, order.begin() + num_occurring, [&](uint32_t x, uint32_t y) {
            return frequencies[x] != frequencies[y] ? frequencies[x] < frequencies[y] : x < y;
        });

        return num_occurring;
    }
};

} // namespace deflate_format

/** @brief compresses data that consists of similar records into one block of the format DEFLATE (one per thread) */
class record_deflater {
public:
    // returns an upper bound for the number of bytes that compress writes for data of the given size
    static constexpr uint64_t max_compressed_bytes(uint64_t bytes)
    {
        using namespace deflate_format;
        return (bytes + num_literal_symbols + num_distance_symbols + num_length_symbols) * max_code_bits / 8 + 2 * sizeof(uint64_t);
    }

    /**
     * @brief compresses data that consists of similar records
     * @param data the data (not empty)
     * @param records the records in the order of their positions; the first one begins at position 0, the last one ends with
     *        the data; the reference of a record is at most deflate_format::max_match_distance bytes before it
     * @param out the output, a buffer of at least max_compressed_bytes(data.size()) bytes
     * @return the number of bytes of the output
     */
    uint64_t compress(std::string_view data, std::span<const similar_record_t> records, char* out)
    {
        find_matches(data, records);
        literal_code.build();
        distance_code.build();
        return write_block(out);
    }

private:
    // a literal (length = 0) or a match
    struct token_t {
        uint16_t length;
        uint16_t value; // the literal, or the distance of the match minus 1
    };

    std::vector<token_t> tokens; // the tokens of the data
    deflate_format::huffman_code<deflate_format::num_literal_symbols, deflate_format::max_code_bits> literal_code;
    deflate_format::huffman_code<deflate_format::num_distance_symbols, deflate_format::max_code_bits> distance_code;
    deflate_format::huffman_code<deflate_format::num_length_symbols, deflate_format::max_length_code_bits> length_code;

    // a symbol of the code lengths with its extra bits
    std::vector<deflate_format::match_symbol_t> length_tokens;

    /**
     * @brief returns the length of the longest match of a position with an earlier one
     * @param data the data
     * @param i the position
     * @param distance the difference of the positions
     */
    static uint64_t match_length(std::string_view data, uint64_t i, uint64_t distance)
    {
        const uint64_t max_length = std::min<uint64_t>(deflate_format::max_match_length, data.size() - i);
        const char* const pos = data.data() + i;
        uint64_t length = 0;

        for (; length + sizeof(uint64_t) <= max_length; length += sizeof(uint64_t)) {
            uint64_t x, y;
            std::memcpy(&x, pos + length, sizeof(x));
            std::memcpy(&y, pos + length - distance, sizeof(y));
            static_assert(std::endian::native == std::endian::little);
            if (x != y) return length + std::countr_zero(x ^ y) / 8;
        }

        while (length < max_length && pos[length] == pos[length - distance]) length++;
        return length;
    }

    // computes tokens and the frequencies of the symbols of literal_code and distance_code
    void find_matches(std::string_view data, std::span<const similar_record_t> records)
    {
        using namespace deflate_format;
        tokens.clear();
        literal_code.frequencies.fill(0);
        distance_code.frequencies.fill(0);
        literal_code.frequencies[end_of_block_symbol] = 1;
        uint64_t i = 0; // the position after the bytes with tokens; a match can end in a later record

        for (uint64_t r = 0; r < records.size(); r++) {
            const uint64_t end = r + 1 < records.size() ? records[r + 1].begin : data.size();
            const uint64_t distance = records[r].begin - records[r].reference;
            assert(distance <= max_match_distance);

            while (i < end) {
                const uint64_t length = distance > 0 ? match_length(data, i, distance) : 0;

                if (length >= 7) {
                    tokens.push_back({ uint16_t(length), uint16_t(distance - 1) });
                    literal_code.frequencies[length_symbols[length].symbol]++;
                    distance_code.frequencies[distance_symbol(distance).symbol]++;
                    i += length;
                } else {
                    const uint8_t literal = uint8_t(data[i++]);
                    tokens.push_back({ 0, literal });
                    literal_code.frequencies[literal]++;
                }
            }
        }
    }

    // computes length_tokens and the frequencies of the symbols of length_code; num_literals and num_distances are the numbers
    // of code lengths of literal_code and distance_code that are stored
    void encode_lengths(uint64_t num_literals, uint64_t num_distances)
    {
        using namespace deflate_format;
        length_tokens.clear();
        length_code.frequencies.fill(0);
        auto length_of = [&](uint64_t x) { return x < num_literals ? literal_code.lengths[x] : distance_code.lengths[x - num_literals]; };
        auto add = [&](uint32_t symbol, uint64_t extra, uint8_t extra_bits) {
            length_tokens.push_back({ uint16_t(symbol), uint16_t(extra), extra_bits });
            length_code.frequencies[symbol]++;
        };

        for (uint64_t x = 0; x < num_literals + num_distances;) {
            const uint8_t length = length_of(x);
            uint64_t run = 1; // the number of equal lengths
            while (x + run < num_literals + num_distances && length_of(x + run) == length) run++;
            x += run;

            if (length > 0) {
                add(length, 0, 0);
                run--;
            }

            while (run >= 3) {
                uint64_t repetitions;

                if (length > 0) {
                    repetitions = std::min<uint64_t>(run, 6);
                    add(repeat_previous_symbol, repetitions - 3, 2);
                } else if (run <= 10) {
                    repetitions = run;
                    add(repeat_zero_symbol, repetitions - 3, 3);
                } else {
                    repetitions = std::min<uint64_t>(run, 138);
                    add(repeat_zero_long_symbol, repetitions - 11, 7);
                }

                run -= repetitions;
            }

            for (; run > 0; run--) add(length, 0, 0);
        }
    }

    // writes the codes and the tokens and returns the number of written bytes
    uint64_t write_block(char* out)
    {
        using namespace deflate_format;
        char* pos = out; // the position after the bytes that are complete
        uint64_t buffer = 0; // the bits after pos
        uint8_t num_bits = 0; // the number of these bits

        auto add = [&](uint64_t value, uint8_t bits) {
            buffer |= value << num_bits;
            num_bits += bits;
        };

        // writes the complete bytes of the buffer; afterwards, at least 56 bits can be added
        auto flush = [&]() {
            std::memcpy(pos, &buffer, sizeof(buffer));
            pos += num_bits / 8;
            buffer >>= num_bits / 8 * 8;
            num_bits %= 8;
        };

        uint64_t num_literals = num_literal_symbols, num_distances = num_distance_symbols, num_lengths = num_length_symbols;
        while (literal_code.lengths[num_literals - 1] == 0) num_literals--;
        while (distance_code.lengths[num_distances - 1] == 0) num_distances--;
        encode_lengths(num_literals, num_distances);
        length_code.build();
        while (length_code.lengths[length_symbol_order[num_lengths - 1]] == 0) num_lengths--;

        // the codes (RFC 1951, section 3.2.7)
        add(last_block_header, block_header_bits);
        add(num_literals - first_length_symbol, 5);
        add(num_distances - 1, 5);
        add(num_lengths - 4, 4);
        flush();

        for (uint64_t x = 0; x < num_lengths; x++) {
            add(length_code.lengths[length_symbol_order[x]], 3);
            flush();
        }

        for (const match_symbol_t& token : length_tokens) {
            add(length_code.codes[token.symbol], length_code.lengths[token.symbol]);
            add(token.extra, token.extra_bits);
            flush();
        }

        // a match has at most 15 + 5 + 15 + 13 bits
        for (const token_t& token : tokens) {
            if (token.length == 0) {
                add(literal_code.codes[token.value], literal_code.lengths[token.value]);
            } else {
                const match_symbol_t length = length_symbols[token.length];
                const match_symbol_t distance = distance_symbol(uint64_t{token.value} + 1);
                add(literal_code.codes[length.symbol], literal_code.lengths[length.symbol]);
                add(length.extra, length.extra_bits);
                add(distance_code.codes[distance.symbol], distance_code.lengths[distance.symbol]);
                add(distance.extra, distance.extra_bits);
            }

            flush();
        }

        add(literal_code.codes[end_of_block_symbol], literal_code.lengths[end_of_block_symbol]);
        flush();
        return pos - out + (num_bits > 0);
    }
};

#endif // MOVE_R_MISC_RECORD_DEFLATE_HPP
