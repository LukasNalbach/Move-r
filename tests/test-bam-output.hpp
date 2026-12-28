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
 * @file test-bam-output.hpp
 * @brief checks the BAM output of the approximate occurrences (bam_writer, write_bam_header): decoded, it has the header and
 *        the records of the SAM output; checks record_deflater with random records
 */

#ifndef MOVE_R_TESTS_TEST_BAM_OUTPUT_HPP
#define MOVE_R_TESTS_TEST_BAM_OUTPUT_HPP

#include <algorithm>
#include <bit>
#include <cstdint>
#include <cstring>
#include <memory>
#include <random>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>

#include <gtest/gtest.h>
#include <libdeflate.h>

#include <cli/alignment_output_cli.hpp>
#include <cli/bam_output_cli.hpp>
#include <misc/fasta.hpp>
#include <misc/record_deflate.hpp>

/** @brief reads values from a string of bytes; a read after its end fails the test and returns zeros */
struct byte_reader_t {
    std::string_view bytes; // the bytes that are not read yet

    // reads size bytes
    std::string_view read(uint64_t size)
    {
        if (size > bytes.size()) {
            ADD_FAILURE() << "the data ends early";
            bytes = {};
            return {};
        }

        const std::string_view result = bytes.substr(0, size);
        bytes.remove_prefix(size);
        return result;
    }

    // reads a value
    template <typename value_t>
    value_t read()
    {
        value_t value {};
        const std::string_view data = read(sizeof(value_t));
        if (data.size() == sizeof(value_t)) std::memcpy(&value, data.data(), sizeof(value_t));
        return value;
    }
};

// returns the uncompressed data of a BGZF file and checks its blocks; the last block has to be the one that ends the file
inline std::string decompress_bgzf(std::string_view file)
{
    const std::unique_ptr<libdeflate_decompressor, decltype(&libdeflate_free_decompressor)> decompressor(
        libdeflate_alloc_decompressor(), &libdeflate_free_decompressor);
    std::string data;
    std::string_view block;

    for (byte_reader_t reader { file }; !reader.bytes.empty() && !testing::Test::HasFailure();) {
        block = reader.bytes;
        EXPECT_EQ(reader.read(12), std::string_view("\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00", 12));
        EXPECT_EQ(reader.read(4), std::string_view("BC\x02\x00", 4));
        const uint64_t block_bytes = uint64_t{reader.read<uint16_t>()} + 1;
        const std::string_view compressed = reader.read(block_bytes - 12 - 4 - 2 - 8);
        const uint32_t crc32 = reader.read<uint32_t>();
        const uint32_t bytes = reader.read<uint32_t>();
        EXPECT_LE(bytes, 1u << 16);
        const uint64_t start = data.size();
        data.resize(start + bytes);
        EXPECT_EQ(libdeflate_deflate_decompress(decompressor.get(), compressed.data(), compressed.size(), data.data() + start,
            bytes, nullptr), LIBDEFLATE_SUCCESS);
        EXPECT_EQ(libdeflate_crc32(0, data.data() + start, bytes), crc32);
        block = block.substr(0, block_bytes);
    }

    EXPECT_TRUE(std::ranges::equal(block, bgzf_end_of_file, {}, [](char c) { return uint8_t(c); }));
    return data;
}

// returns the bin of an alignment as the SAM specification computes it (section 5.3, reg2bin)
inline uint16_t reference_bam_bin(int64_t begin, int64_t end)
{
    --end;
    if (begin >> 14 == end >> 14) return uint16_t(((1 << 15) - 1) / 7 + (begin >> 14));
    if (begin >> 17 == end >> 17) return uint16_t(((1 << 12) - 1) / 7 + (begin >> 17));
    if (begin >> 20 == end >> 20) return uint16_t(((1 << 9) - 1) / 7 + (begin >> 20));
    if (begin >> 23 == end >> 23) return uint16_t(((1 << 6) - 1) / 7 + (begin >> 23));
    if (begin >> 26 == end >> 26) return uint16_t(((1 << 3) - 1) / 7 + (begin >> 26));
    return 0;
}

// returns the SAM file of a BAM file and checks the bins of its records
inline std::string sam_of_bam(std::string_view file)
{
    const std::string data = decompress_bgzf(file);
    byte_reader_t reader { data };
    EXPECT_EQ(reader.read(4), std::string_view("BAM\1", 4));
    std::string sam(reader.read(reader.read<uint32_t>()));
    std::vector<std::string> names(reader.read<uint32_t>());
    std::string sequence_lines; // the lines @SQ of the binary list of the sequences

    for (std::string& name : names) {
        name = reader.read(reader.read<uint32_t>());
        EXPECT_TRUE(name.ends_with('\0'));
        name.pop_back();
        sequence_lines += "@SQ\tSN:" + name + "\tLN:" + std::to_string(reader.read<int32_t>()) + '\n';
    }

    EXPECT_NE(sam.find(sequence_lines), std::string::npos);
    std::ostringstream out;

    while (!reader.bytes.empty() && !testing::Test::HasFailure()) {
        byte_reader_t record { reader.read(reader.read<uint32_t>()) };
        const int32_t sequence = record.read<int32_t>();
        const int32_t pos = record.read<int32_t>();
        const uint8_t name_bytes = record.read<uint8_t>();
        const uint8_t mapq = record.read<uint8_t>();
        const uint16_t bin = record.read<uint16_t>();
        const uint16_t cigar_operations = record.read<uint16_t>();
        const uint16_t flag = record.read<uint16_t>();
        const uint32_t read_length = record.read<uint32_t>();
        EXPECT_EQ(record.read<int32_t>(), -1); // RNEXT
        EXPECT_EQ(record.read<int32_t>(), -1); // PNEXT
        EXPECT_EQ(record.read<int32_t>(), 0); // TLEN
        out << record.read(name_bytes).substr(0, name_bytes - 1) << '\t' << flag << '\t' << (sequence < 0 ? "*" : names[sequence])
            << '\t' << (pos + 1) << '\t' << int(mapq) << '\t';
        uint64_t text_length = 0;

        for (uint64_t i = 0; i < cigar_operations; i++) {
            const uint32_t run = record.read<uint32_t>();
            out << (run >> 4) << "MIDNSHP=X"[run & 15];
            if (std::string_view("M=XDN").find("MIDNSHP=X"[run & 15]) != std::string_view::npos) text_length += run >> 4;
        }

        if (cigar_operations != 0 || pos < 0) EXPECT_EQ(bin, reference_bam_bin(pos, pos + int64_t(std::max<uint64_t>(1, text_length))));
        if (cigar_operations == 0) out << '*';
        out << "\t*\t0\t0\t";
        const std::string_view symbols = record.read((read_length + 1) / 2);
        for (uint64_t i = 0; i < read_length; i++) out << "=ACMGRSVTWYHKDBN"[(uint8_t(symbols[i / 2]) >> (i % 2 == 0 ? 4 : 0)) & 15];
        out << (read_length == 0 ? "*\t" : "\t");
        const std::string_view qualities = record.read(read_length);
        if (read_length == 0 || uint8_t(qualities[0]) == 0xff) out << '*';
        else for (char q : qualities) out << char(q + '!');

        while (!record.bytes.empty() && !testing::Test::HasFailure()) {
            out << '\t' << record.read(2);
            const char type = record.read<char>();

            if (type == 'Z') {
                const uint64_t length = record.bytes.find('\0');
                out << ":Z:" << record.read(length);
                record.read(1);
            } else if (type == 'f') {
                std::string value;
                string_appender(value) << record.read<float>();
                out << ":f:" << value;
            } else {
                EXPECT_NE(std::string_view("cCsSi").find(type), std::string_view::npos);
                out << ":i:" << (type == 'C' ? int32_t{record.read<uint8_t>()} : type == 'c' ? int32_t{record.read<int8_t>()}
                    : type == 'S' ? int32_t{record.read<uint16_t>()} : type == 's' ? int32_t{record.read<int16_t>()} : record.read<int32_t>());
            }
        }

        out << '\n';
    }

    return sam + out.str();
}

/**
 * @brief writes random occurrences of random reads as SAM and as BAM and compares the files
 * @tparam cm whether the occurrences have a CIGAR
 * @tparam gen_t type of the random number generator
 * @param gen the random number generator
 */
template <cigar_mode_t cm, typename gen_t>
void verify_bam_output(gen_t& gen)
{
    // returns a random number in [min, max]
    auto random = [&](uint64_t min, uint64_t max) { return std::uniform_int_distribution<uint64_t>(min, max)(gen); };
    auto random_symbols = [&](uint64_t length) {
        std::string symbols(length, 0);
        for (char& c : symbols) c = "ACGTN"[random(0, 4)];
        return symbols;
    };

    // the sequences of the text, some of them longer than a bin of each level of the binning scheme
    std::vector<uint64_t> starts;
    std::vector<std::string> names;
    uint64_t n = 0;

    for (uint64_t i = random(1, 3000); i > 0; i--) {
        starts.push_back(++n);
        n += random(1, uint64_t{1} << random(6, 28));
        names.push_back("s" + std::to_string(i) + std::string(random(0, 20), 'x'));
    }

    fasta_sequence_data sequences;
    sequences.set_sequences(++n, starts, names, fasta_separator_symbol);
    const alignment_output_options_t options { .tags = uint8_t(random(0, (1 << alignment_tag_names.size()) - 1)),
        .write_cigar = random(0, 1) == 1, .write_seq = random(0, 1) == 1, .best_only = random(0, 3) == 0 };
    EXPECT_EQ(parse_alignment_tags(options.tags == 0 ? "none" : alignment_tag_list(options.tags)), options.tags);
    const uint64_t level = random(0, 1) == 0 ? default_bgzf_level : random(0, max_bgzf_level);
    std::ostringstream sam_file;
    std::ostringstream bam_file;
    write_sam_header(sam_file, sequences, "test", "test locate");
    write_bam_header(bam_file, sequences, "test", "test locate", random(1, 4), level);
    std::string sam_records;
    std::string bam_records;
    string_appender sam(sam_records);
    bam_writer bam(level);
    uint64_t last_sequence = 0;

    for (uint64_t r = random(0, 20); r > 0; r--) {
        const std::string name = "r" + std::to_string(r) + std::string(random(0, 10) == 0 ? bam_max_name_bytes - 3 : 0, 'y');
        const std::string seq = random_symbols(random(0, 10) == 0 ? random(1, 2 * bgzf_block_bytes) : random(1, 200));
        const std::string rc_seq = reverse_complement(seq);
        std::string qual(random(0, 1) ? seq.size() : 0, 0);
        for (char& q : qual) q = char(random('!', '~'));
        strand_occurrences_t<cm> strands[2];
        if constexpr (cm == CIGAR) strands[0].err_kind = strands[1].err_kind = occurrence_err_t(random(ERR_NUM_ERRORS, ERR_SCORE_COST));
        const bool with_scores = cm == CIGAR && random(0, 1);

        for (strand_occurrences_t<cm>& strand : strands) {
            // the errors and the text lengths of the alignments
            std::vector<std::pair<uint64_t, uint64_t>> alignments(random(1, 50));

            for (auto& [errors, length] : alignments) {
                errors = random(0, 5) == 0 ? random(0, aprx_occ_max_err) : random(0, 5);
                length = random(1, 100);

                if constexpr (cm == CIGAR) {
                    cigar_t<uint8_t> cigar { MATCH<uint8_t>(uint32_t(length)) };

                    for (uint64_t i = random(0, 20); i > 0; i--) {
                        const uint8_t c = uint8_t(random_symbols(1)[0]);
                        const uint64_t op = random(0, 3);
                        cigar_push(cigar, op == 0 ? MISMATCH<uint8_t>(c) : op == 1 ? INS<uint8_t>(c) : op == 2 ? DEL<uint8_t>(c)
                            : MATCH<uint8_t>(uint32_t(random(1, 30))));
                    }

                    length = 0;
                    for (const cigar_run_t<uint8_t>& run : cigar) if (run.op != cigar_op_t::INS) length += run.len;
                    strand.cigars.push_back(std::move(cigar));
                    if (with_scores) strand.scores.push_back(float(random(0, 1000)) / 1000);
                }
            }

            const uint64_t num_positions = uint64_t{1} << random(0, 28); // the occurrences begin at the first positions of the sequences

            for (uint64_t i = random(0, 2) == 0 ? 0 : random(0, 2000); i > 0; i--) {
                const uint64_t a = random(0, alignments.size() - 1);
                const uint64_t s = random(0, names.size() - 1);
                const uint64_t pos = starts[s] + random(0, std::min<uint64_t>(num_positions, sequences.sequence_length(s)) - 1);
                if constexpr (cm == CIGAR) strand.occurrences.emplace_back(pos, alignments[a].second, alignments[a].first, uint32_t(a));
                else strand.occurrences.emplace_back(pos, alignments[a].second, alignments[a].first);
            }
        }

        write_sam_records<cm>(sam, sequences, last_sequence, name, seq, rc_seq, qual, strands[0], strands[1], options);
        bam.write_records(bam_records, sequences, name, seq, rc_seq, qual, strands[0], strands[1], options);
        if (random(0, 3) == 0) bam.flush(bam_records);
    }

    bam.flush(bam_records);
    sam_file << sam_records;
    bam_file << bam_records;
    write_bam_end(bam_file);
    const std::string expected = sam_file.str();
    const std::string decoded = sam_of_bam(bam_file.str());
    const auto [difference, _] = std::ranges::mismatch(expected, decoded);
    EXPECT_TRUE(expected == decoded) << "the SAM and the BAM output differ from byte " << difference - expected.begin() << " on";
}

/**
 * @brief compresses random records with record_deflater and compares the decompressed data with them
 * @tparam gen_t type of the random number generator
 * @param gen the random number generator
 */
template <typename gen_t>
void verify_record_deflater(gen_t& gen)
{
    // returns a random number in [min, max]
    auto random = [&](uint64_t min, uint64_t max) { return std::uniform_int_distribution<uint64_t>(min, max)(gen); };
    const uint64_t num_symbols = random(1, 256);
    const bool skewed = random(0, 1) == 1; // symbol x + 1 is half as frequent as symbol x, so the longest codes are shortened
    auto random_symbol = [&]() { return char(skewed ? std::countr_zero(gen() | uint64_t{1} << 63) : random(0, num_symbols - 1)); };
    const uint64_t max_bytes = random(1, bgzf_block_bytes);
    const uint64_t max_record_bytes = uint64_t{1} << random(0, 12);
    const uint64_t max_changes = random(0, 10);
    std::string data;
    std::vector<similar_record_t> records;

    while (data.size() < max_bytes) {
        const uint32_t begin = uint32_t(data.size());
        const uint64_t bytes = random(1, std::min(max_record_bytes, max_bytes - begin));
        uint32_t reference = begin;

        // a changed copy of the text after the beginning of a previous record
        if (!records.empty() && random(0, 9) > 0) {
            const uint32_t candidate = records[random(0, records.size() - 1)].begin;
            if (begin - candidate <= deflate_format::max_match_distance) reference = candidate;
        }

        for (uint64_t i = 0; i < bytes; i++) data += reference < begin ? data[reference + i] : random_symbol();
        for (uint64_t i = random(0, max_changes); i > 0; i--) data[begin + random(0, bytes - 1)] = random_symbol();
        records.push_back({ .begin = begin, .reference = reference });
    }

    std::string compressed(record_deflater::max_compressed_bytes(data.size()), 0);
    record_deflater deflater;
    compressed.resize(deflater.compress(data, records, compressed.data()));
    std::string decompressed(data.size(), 0);
    const std::unique_ptr<libdeflate_decompressor, decltype(&libdeflate_free_decompressor)> decompressor(
        libdeflate_alloc_decompressor(), &libdeflate_free_decompressor);
    EXPECT_EQ(libdeflate_deflate_decompress(decompressor.get(), compressed.data(), compressed.size(), decompressed.data(),
        decompressed.size(), nullptr), LIBDEFLATE_SUCCESS);
    EXPECT_TRUE(data == decompressed) << "the decompressed data differs";
}

#endif // MOVE_R_TESTS_TEST_BAM_OUTPUT_HPP
