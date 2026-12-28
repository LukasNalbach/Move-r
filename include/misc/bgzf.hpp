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
 * @file bgzf.hpp
 * @brief writes data in the format BGZF (see the SAM specification, section 4.1): a sequence of gzip members of at most
 *        64 KiB, each compressed on its own, so several threads can compress parts of a file at the same time
 */

#ifndef MOVE_R_MISC_BGZF_HPP
#define MOVE_R_MISC_BGZF_HPP

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
#include <memory>
#include <new>
#include <span>
#include <string>
#include <string_view>

#include <libdeflate.h>

#include <misc/record_deflate.hpp>

// the largest number of uncompressed bytes of a block (as in htslib); a stored block of this size fits into a block
inline constexpr uint64_t bgzf_block_bytes = 0xff00;

// the levels of the compression with libdeflate (0: no compression, 1: the fastest one, which compresses similar records with
// record_deflater)
inline constexpr uint64_t default_bgzf_level = 1;
inline constexpr uint64_t max_bgzf_level = 12;

// the block without data that ends a file (see the SAM specification, section 4.1.2)
inline constexpr std::array<uint8_t, 28> bgzf_end_of_file { 31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 'B', 'C', 2, 0, 27, 0,
    3, 0, 0, 0, 0, 0, 0, 0, 0, 0 };

#pragma pack(push, 1)
// the bytes of a block before its compressed data
struct bgzf_block_header_t {
    std::array<uint8_t, 4> gzip { 31, 139, 8, 4 }; // the identification of gzip, the method DEFLATE and the flag FEXTRA
    uint32_t time = 0; // MTIME
    uint8_t extra_flags = 0; // XFL
    uint8_t operating_system = 255; // OS (255: unknown)
    uint16_t extra_bytes = 6; // XLEN, the size of the remaining fields
    std::array<char, 2> subfield { 'B', 'C' }; // the identification of the subfield of BGZF
    uint16_t subfield_bytes = 2; // the size of last_byte
    uint16_t last_byte = 0; // BSIZE, the size of the block in bytes minus 1
};

// the bytes of a block after its compressed data
struct bgzf_block_footer_t {
    uint32_t crc32; // the CRC-32 of the uncompressed data
    uint32_t uncompressed_bytes; // the number of uncompressed bytes
};

// the bytes of a stored DEFLATE block before its data
struct stored_deflate_header_t {
    uint8_t type = 1; // the last block, not compressed
    uint16_t bytes; // the number of bytes
    uint16_t complement; // the complement of bytes
};
#pragma pack(pop)

/** @brief compresses data into blocks of the format BGZF (one per thread) */
class bgzf_compressor {
public:
    /**
     * @param level the level of the compression, at most max_bgzf_level
     * @throws std::bad_alloc if there is not enough memory
     */
    explicit bgzf_compressor(uint64_t level) :
        compressor(libdeflate_alloc_compressor(int(level))), use_record_deflate(level == default_bgzf_level)
    {
        if (!compressor) throw std::bad_alloc();
    }

    /**
     * @brief appends the blocks of the given data (none, if it is empty)
     * @param data the data
     * @param out the string to append the blocks to
     */
    void compress(std::string_view data, std::string& out)
    {
        for (uint64_t i = 0; i < data.size(); i += bgzf_block_bytes) compress_block(data.substr(i, bgzf_block_bytes), out);
    }

    /**
     * @brief appends the block of the given data, which consists of records (none, if it is empty)
     * @param data the data; if it does not fit into one block, it is split like in compress
     * @param records the records (see record_deflater)
     * @param out the string to append the block to
     */
    void compress_records(std::string_view data, std::span<const similar_record_t> records, std::string& out)
    {
        if (data.empty()) return;

        if (use_record_deflate && data.size() <= bgzf_block_bytes) {
            if (num_skipped_blocks < num_blocks_to_skip) {
                num_skipped_blocks++;
            } else {
                const uint64_t bytes = deflater.compress(data, records, block.get() + sizeof(bgzf_block_header_t));
                num_skipped_blocks = 0;

                if (bytes * min_record_ratio <= data.size()) {
                    num_blocks_to_skip = 0;
                    append_block(data, bytes, out);
                    return;
                }

                num_blocks_to_skip = std::min(2 * num_blocks_to_skip + 1, max_blocks_to_skip);
            }
        }

        compress(data, out);
    }

private:
    // frees a compressor of libdeflate
    struct free_compressor {
        void operator()(libdeflate_compressor* c) const { libdeflate_free_compressor(c); }
    };

    // the largest size of a block in bytes
    static constexpr uint64_t max_block_bytes = uint64_t{1} << 16;
    // the largest size of the compressed data of a block in bytes
    static constexpr uint64_t max_data_bytes = max_block_bytes - sizeof(bgzf_block_header_t) - sizeof(bgzf_block_footer_t);
    static_assert(sizeof(stored_deflate_header_t) + bgzf_block_bytes <= max_data_bytes);
    // the output of deflater is used if the data is at least this many times larger
    static constexpr uint64_t min_record_ratio = 4;
    // after a block whose output of deflater is not used, deflater is not tried for the next num_blocks_to_skip blocks; this number
    // grows with every further such block, up to max_blocks_to_skip
    static constexpr uint64_t max_blocks_to_skip = 63;
    // the size of the buffer of a block in bytes
    static constexpr uint64_t buffer_bytes = sizeof(bgzf_block_header_t)
        + std::max(max_block_bytes, record_deflater::max_compressed_bytes(bgzf_block_bytes) + sizeof(bgzf_block_footer_t));

    std::unique_ptr<libdeflate_compressor, free_compressor> compressor; // the compressor of libdeflate
    std::unique_ptr<char[]> block = std::make_unique_for_overwrite<char[]>(buffer_bytes); // the current block
    bool use_record_deflate; // whether records are compressed with deflater
    record_deflater deflater; // compresses similar records
    uint64_t num_blocks_to_skip = 0; // see max_blocks_to_skip
    uint64_t num_skipped_blocks = 0; // the number of these blocks that have been compressed

    // writes the bytes of value to pos and returns the position after them
    template <typename value_t>
    static char* write_value(char* pos, const value_t& value)
    {
        std::memcpy(pos, &value, sizeof(value_t));
        return pos + sizeof(value_t);
    }

    // appends one block with the given data (at most bgzf_block_bytes bytes)
    void compress_block(std::string_view data, std::string& out)
    {
        char* const data_start = block.get() + sizeof(bgzf_block_header_t);
        char* end = data_start + libdeflate_deflate_compress(compressor.get(), data.data(), data.size(), data_start, max_data_bytes);

        // the compressed data does not fit into the block: the data is stored without compression
        if (end == data_start) {
            end = write_value(end, stored_deflate_header_t { .bytes = uint16_t(data.size()), .complement = uint16_t(~data.size()) });
            end = std::copy(data.begin(), data.end(), end);
        }

        append_block(data, end - data_start, out);
    }

    // completes the block with the given data, whose compressed data is in the buffer and has data_bytes bytes, and appends it
    void append_block(std::string_view data, uint64_t data_bytes, std::string& out)
    {
        char* end = block.get() + sizeof(bgzf_block_header_t) + data_bytes;
        end = write_value(end, bgzf_block_footer_t { libdeflate_crc32(0, data.data(), data.size()), uint32_t(data.size()) });
        write_value(block.get(), bgzf_block_header_t { .last_byte = uint16_t(end - block.get() - 1) });
        out.append(block.get(), end);
    }
};

#endif // MOVE_R_MISC_BGZF_HPP
