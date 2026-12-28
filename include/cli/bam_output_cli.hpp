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
 * @file bam_output_cli.hpp
 * @brief writes the approximate occurrences of reads as BAM records (move-rb locate -bam): the records of -sam in the binary
 *        format of the SAM specification, section 4.2
 */

#ifndef MOVE_R_CLI_BAM_OUTPUT_CLI_HPP
#define MOVE_R_CLI_BAM_OUTPUT_CLI_HPP

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
#include <initializer_list>
#include <iterator>
#include <limits>
#include <memory>
#include <ostream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <cli/alignment_output_cli.hpp>
#include <cli/parallel_patterns.hpp>
#include <cli/query_cli.hpp>
#include <data_structures/fasta_sequence_data.hpp>
#include <misc/bgzf.hpp>
#include <misc/log.hpp>
#include <misc/threads.hpp>
#include <misc/utils.hpp>
#include <move_rb/apm/cigar.hpp>
#include <move_rb/apm/query.hpp>

// the largest length of the name of a read in bytes
inline constexpr uint64_t bam_max_name_bytes = 254;

// the largest number of operations of a CIGAR
inline constexpr uint64_t bam_max_cigar_operations = std::numeric_limits<uint16_t>::max();

// the quality of a symbol of a read without qualities
inline constexpr char bam_no_quality = char(0xff);

// the character that encodes the quality 0 in a FASTQ or SAM file
inline constexpr char fastq_quality_offset = '!';

// the bytes of a BAM record before the name of the read
struct bam_record_header_t {
    int32_t record_bytes = 0; // block_size, the size of the record in bytes after this field
    int32_t sequence = -1; // refID, the index of the sequence (-1: the read is unmapped)
    int32_t pos = -1; // the 0-based position in the sequence (-1: the read is unmapped)
    uint8_t name_bytes; // l_read_name, the length of the name of the read and of the zero byte after it
    uint8_t mapq = 0; // the mapping quality
    uint16_t bin; // the bin of the alignment (see bam_bin)
    uint16_t cigar_operations = 0; // n_cigar_op, the number of operations of the CIGAR
    uint16_t flag; // the SAM flags
    int32_t read_length = 0; // l_seq, the length of SEQ
    int32_t next_sequence = -1; // next_refID (-1: not available)
    int32_t next_pos = -1; // (-1: not available)
    int32_t template_length = 0; // tlen
};

static_assert(sizeof(bam_record_header_t) == 36);

/**
 * @brief returns the bin of an alignment in the binning scheme of BAM (reg2bin in the SAM specification, section 5.3)
 * @param begin the first position of the alignment in the sequence (-1: the read is unmapped)
 * @param end the position after the last position of the alignment
 */
inline uint16_t bam_bin(int64_t begin, int64_t end)
{
    constexpr uint8_t min_shift = 14; // the bins of the lowest level have 2^14 positions
    constexpr uint8_t level_shift = 3; // a bin has 2^3 bins of the next lower level
    constexpr uint8_t levels = 5; // the number of levels below the root
    const int64_t last = std::max(begin, end - 1);
    int64_t first_bin = ((int64_t{1} << (levels * level_shift)) - 1) / ((1 << level_shift) - 1); // the first bin of the level

    for (uint8_t shift = min_shift; shift < min_shift + levels * level_shift; shift += level_shift) {
        if (begin >> shift == last >> shift) return uint16_t(first_bin + (begin >> shift));
        first_bin >>= level_shift;
    }

    return 0;
}

// ############################# RECORDS #############################

/** @brief writes the BAM records of the reads of a thread; the records are compressed in blocks of the format BGZF */
class bam_writer {
public:
    // @param level the level of the compression (see bgzf_compressor)
    explicit bam_writer(uint64_t level) : compressor(level) {}

    /**
     * @brief writes the BAM records of a read; they are those of write_sam_records in the same order
     * @tparam cm whether the occurrences have a CIGAR
     * @param out the output; the last records are appended to it when flush is called
     * @param sequences the sequences of the text
     * @param qname the name of the read
     * @param seq the read
     * @param rc_seq the reverse complement of the read
     * @param qual the qualities of the read (empty: none)
     * @param fwd the occurrences of the read
     * @param rc the occurrences of its reverse complement
     * @param options the contents of the records
     * @throws std::runtime_error if the name of the read or a CIGAR is too long for the format
     */
    template <cigar_mode_t cm>
    void write_records(std::string& out, const fasta_sequence_data& sequences, const std::string& qname,
        const std::string& seq, const std::string& rc_seq, const std::string& qual, const strand_occurrences_t<cm>& fwd,
        const strand_occurrences_t<cm>& rc, const alignment_output_options_t& options);

    // appends the records that are not compressed yet to out
    void flush(std::string& out)
    {
        compressor.compress_records({ block.get(), block_bytes }, records, out);
        block_start += block_bytes;
        block_bytes = 0;
        records.clear();
    }

private:
    // the position of a record that does not exist (see block_start)
    static constexpr uint64_t no_record = std::numeric_limits<uint64_t>::max();

    // the encoding of an alignment: the name of the read, the CIGAR and the tags NM, AS, sc and MD, a substring of encodings
    struct encoded_alignment_t {
        static constexpr uint64_t not_encoded = std::numeric_limits<uint64_t>::max();
        uint64_t err = not_encoded; // err() of the occurrences with this alignment
        uint64_t start = 0; // the position of the name in encodings
        uint64_t end = 0; // the position after the tags in encodings
        uint64_t last_record = no_record; // the position of the last record with this alignment (see block_start)
        uint16_t cigar_operations = 0; // the number of operations of the CIGAR, each has sizeof(uint32_t) bytes
    };

    bgzf_compressor compressor; // compresses the blocks
    std::unique_ptr<char[]> block = std::make_unique_for_overwrite<char[]>(bgzf_block_bytes); // the records that are not compressed yet
    uint64_t block_bytes = 0; // the number of bytes of these records (at most bgzf_block_bytes)
    uint64_t block_capacity = bgzf_block_bytes; // the size of the buffer block
    std::vector<similar_record_t> records; // the records in block, each with a similar record before it (see find_reference)
    uint64_t block_start = 0; // the position of block in the sequence of all records of this writer
    // [0..num_slots-1] the positions of the last records whose alignment and whose position in its sequence (or bin) have the
    // hash value x (see block_start and find_reference)
    static constexpr uint8_t slot_bits = 10;
    static constexpr uint64_t num_slots = uint64_t{1} << slot_bits;
    std::vector<uint64_t> position_slots = std::vector<uint64_t>(num_slots, no_record);
    std::vector<uint64_t> bin_slots = std::vector<uint64_t>(num_slots, no_record);
    std::string encodings; // the encodings of the alignments of the current read on one strand
    /* [0..c-1] the encodings of the c distinct alignments of the current read on one strand (see
       strand_occurrences_t::cigars), without CIGARs: of the values 0..c-1 of err() */
    std::vector<encoded_alignment_t> alignments;
    std::string sequence; // SEQ and QUAL of the current record
    std::string tags; // the tags of the current record (only with SEQ, NH or HI)
    uint64_t last_sequence = 0; // index of the sequence of the previous occurrence (sequence_index searches from it)

    /**
     * @brief appends the encoding of the alignment of an occurrence to encodings (see append_alignment_tags)
     * @tparam cm whether the occurrence has a CIGAR
     * @param qname the name of the read
     * @param occ the occurrence
     * @param strand the occurrences of the read on the strand of occ
     * @param options the contents of the records
     */
    template <cigar_mode_t cm>
    encoded_alignment_t encode_alignment(const std::string& qname, const aprx_occ_t<cm>& occ, const strand_occurrences_t<cm>& strand,
        const alignment_output_options_t& options);

    /**
     * @brief encodes SEQ and QUAL
     * @param seq the read as it was searched
     * @param qual the qualities of the read on the forward strand (empty: none)
     * @param reverse whether seq is the reverse complement of the read (the qualities are reversed)
     */
    void encode_sequence(const std::string& seq, const std::string& qual, bool reverse);

    // whether the record at a position (see block_start) is in block and near enough for a match of the format DEFLATE
    bool is_reference(uint64_t record) const
    {
        return record != no_record && record >= block_start
            && block_start + block_bytes - record <= deflate_format::max_match_distance;
    }

    /**
     * @brief returns a record in block that is similar to the next record, which becomes the last one: the last record with the
     *        same alignment and the same position in its sequence, else with the same alignment and the same bin, else with the
     *        same alignment, else the last record
     * @param header the header of the next record
     * @param alignment the alignment of the next record, or nullptr if the read is unmapped
     * @return the position of the record in block, or block_bytes if there is none
     */
    uint32_t find_reference(const bam_record_header_t& header, encoded_alignment_t* alignment);

    /**
     * @brief appends a record to the block, which is compressed before if the record does not fit into it
     * @param out the output of the compressed blocks
     * @param header the header of the record (record_bytes is set here)
     * @param fields the bytes of the record after the header, in order
     * @param alignment the alignment of the record, or nullptr if the read is unmapped
     */
    void append_record(std::string& out, bam_record_header_t header, std::initializer_list<std::string_view> fields,
        encoded_alignment_t* alignment);
};

// ############################# HEADER #############################

/**
 * @brief writes the header of a BAM file: the header of write_sam_header and the names and lengths of the sequences
 * @param out the BAM file
 * @param sequences the sequences of the text
 * @param tool the name of the tool, e.g. "move-rb"
 * @param command_line the command line
 * @param threads the number of threads
 * @param level the level of the compression (see bgzf_compressor)
 * @throws std::runtime_error if the header or a sequence is too long for the format
 */
inline void write_bam_header(std::ostream& out, const fasta_sequence_data& sequences, const std::string& tool,
    const std::string& command_line, uint64_t threads, uint64_t level);

// writes the block that ends a BAM file
inline void write_bam_end(std::ostream& out)
{
    out.write(reinterpret_cast<const char*>(bgzf_end_of_file.data()), bgzf_end_of_file.size());
}

#include <cli/bam_output_cli.tpp>

#endif // MOVE_R_CLI_BAM_OUTPUT_CLI_HPP
