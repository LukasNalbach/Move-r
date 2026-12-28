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
 * @file bam_output_cli.tpp
 * @brief the BAM records of a read and the header of a BAM file
 */

#ifndef MOVE_R_CLI_BAM_OUTPUT_CLI_TPP
#define MOVE_R_CLI_BAM_OUTPUT_CLI_TPP

#include <cli/bam_output_cli.hpp>

namespace bam_format {

// returns the bytes of a value of the BAM format (all its integers are little-endian)
template <typename value_t>
std::string_view bytes_of(const value_t& value) { return { reinterpret_cast<const char*>(&value), sizeof(value_t) }; }

// returns the BAM code of a CIGAR operation, its index in MIDNSHP=X
inline uint32_t cigar_operation_code(cigar_op_t op)
{
    switch (op) {
        case cigar_op_t::MATCH:    return 7;
        case cigar_op_t::MISMATCH: return 8;
        case cigar_op_t::INS:      return 1;
        case cigar_op_t::DEL:      return 2;
        default: __builtin_unreachable();
    }
}

// the number of bits of the code of a CIGAR operation, below the length of its run
inline constexpr uint8_t cigar_operation_bits = 4;

// the symbols of SEQ in the order of their 4-bit codes; every other symbol is encoded as N
inline constexpr std::string_view sequence_symbols = "=ACMGRSVTWYHKDBN";

// [0..255] the 4-bit code of each byte in SEQ
inline constexpr std::array<uint8_t, 256> sequence_codes = [] {
    std::array<uint8_t, 256> codes {};
    codes.fill(uint8_t(sequence_symbols.find('N')));

    for (uint8_t code = 0; code < sequence_symbols.size(); code++) {
        const char c = sequence_symbols[code];
        codes[uint8_t(c)] = code;
        if ('A' <= c && c <= 'Z') codes[uint8_t(c - 'A' + 'a')] = code;
    }

    return codes;
}();

// appends an integer tag with the smallest type that contains its value
inline void append_integer_tag(std::string& out, std::string_view name, int64_t value)
{
    out += name;
    if (std::in_range<uint8_t>(value)) (out += 'C') += bytes_of(uint8_t(value));
    else if (std::in_range<int8_t>(value)) (out += 'c') += bytes_of(int8_t(value));
    else if (std::in_range<uint16_t>(value)) (out += 'S') += bytes_of(uint16_t(value));
    else if (std::in_range<int16_t>(value)) (out += 's') += bytes_of(int16_t(value));
    else (out += 'i') += bytes_of(int32_t(value));
}

// throws if a length does not fit into the signed 32-bit integers of the format
inline void require_length(uint64_t length, const std::string& name)
{
    if (length > uint64_t(std::numeric_limits<int32_t>::max()))
        throw std::runtime_error(name + " is too long for the BAM format (" + format_number(length) + "); -sam has no such limit");
}

} // namespace bam_format

// ############################# RECORDS #############################

template <cigar_mode_t cm>
inline bam_writer::encoded_alignment_t bam_writer::encode_alignment(const std::string& qname, const aprx_occ_t<cm>& occ,
    const strand_occurrences_t<cm>& strand, const alignment_output_options_t& options)
{
    encoded_alignment_t alignment { .err = occ.err(), .start = encodings.size() };
    encodings.append(qname.c_str(), qname.size() + 1);
    const cigar_t<uint8_t>* cigar = options.write_cigar ? strand.cigar_of(occ) : nullptr;

    // consecutive runs of the same operation are merged (see append_cigar)
    if (cigar != nullptr) {
        uint64_t operations = 0;

        for (uint64_t i = 0; i < cigar->size(); operations++) {
            const cigar_op_t op = (*cigar)[i].op;
            uint32_t len = 0;
            while (i < cigar->size() && (*cigar)[i].op == op) len += (*cigar)[i++].len;
            encodings += bam_format::bytes_of(uint32_t(len << bam_format::cigar_operation_bits | bam_format::cigar_operation_code(op)));
        }

        if (operations > bam_max_cigar_operations)
            throw std::runtime_error("a CIGAR has " + format_number(operations) + " operations; -bam supports at most " + format_number(bam_max_cigar_operations));
        alignment.cigar_operations = uint16_t(operations);
    }

    if (options.writes(TAG_NM)) bam_format::append_integer_tag(encodings, "NM", int64_t(strand.num_errors_of(occ)));
    if (options.writes(TAG_AS) && strand.err_kind == ERR_COST) bam_format::append_integer_tag(encodings, "AS", -int64_t(occ.err()));
    if (options.writes(TAG_SC) && !strand.scores.empty()) (encodings += "scf") += bam_format::bytes_of(strand.score_of(occ));

    // a string that ends with a zero byte
    if (options.writes(TAG_MD) && cigar != nullptr) {
        string_appender md(encodings);
        md << "MDZ";
        append_md(md, *cigar);
        md << '\0';
    }

    alignment.end = encodings.size();
    return alignment;
}

inline void bam_writer::encode_sequence(const std::string& seq, const std::string& qual, bool reverse)
{
    sequence.clear();
    auto code = [&](uint64_t i) { return i < seq.size() ? bam_format::sequence_codes[uint8_t(seq[i])] : uint8_t{0}; };
    for (uint64_t i = 0; i < seq.size(); i += 2) sequence += char(code(i) << 4 | code(i + 1));

    if (qual.empty()) {
        sequence.append(seq.size(), bam_no_quality);
    } else {
        const uint64_t start = sequence.size();
        for (char q : qual) sequence += char(q - fastq_quality_offset);
        if (reverse) std::reverse(sequence.begin() + start, sequence.end());
    }
}

inline uint32_t bam_writer::find_reference(const bam_record_header_t& header, encoded_alignment_t* alignment)
{
    const uint64_t record = block_start + block_bytes;
    uint64_t reference = no_record;

    if (alignment != nullptr) {
        auto slot_of = [&](std::vector<uint64_t>& slots, uint32_t value) -> uint64_t& {
            constexpr uint64_t multiplier = 0x9e3779b97f4a7c15; // 2^64 divided by the golden ratio
            return slots[((alignment->start << 32 | value) * multiplier) >> (64 - slot_bits)];
        };

        // whether a record is in block and has the same value in a field of the header
        auto has_same = [&](uint64_t x, auto bam_record_header_t::*field) {
            if (!is_reference(x)) return false;
            bam_record_header_t other;
            std::memcpy(&other, block.get() + (x - block_start), sizeof(other));
            return other.*field == header.*field;
        };

        const uint64_t same_position = std::exchange(slot_of(position_slots, uint32_t(header.pos)), record);
        const uint64_t same_bin = std::exchange(slot_of(bin_slots, header.bin), record);
        const uint64_t same_alignment = std::exchange(alignment->last_record, record);

        if (has_same(same_position, &bam_record_header_t::pos)) reference = same_position;
        else if (has_same(same_bin, &bam_record_header_t::bin)) reference = same_bin;
        else if (is_reference(same_alignment)) reference = same_alignment;
    }

    if (reference == no_record && !records.empty()) reference = block_start + records.back().begin;
    return uint32_t(is_reference(reference) ? reference - block_start : block_bytes);
}

inline void bam_writer::append_record(std::string& out, bam_record_header_t header, std::initializer_list<std::string_view> fields,
    encoded_alignment_t* alignment)
{
    uint64_t record_bytes = sizeof(header);
    for (const std::string_view field : fields) record_bytes += field.size();
    header.record_bytes = int32_t(record_bytes - sizeof(header.record_bytes));
    if (block_bytes + record_bytes > bgzf_block_bytes) flush(out);

    // a record that does not fit into one block
    if (record_bytes > block_capacity) {
        block = std::make_unique_for_overwrite<char[]>(record_bytes);
        block_capacity = record_bytes;
    }

    records.push_back({ .begin = uint32_t(block_bytes), .reference = find_reference(header, alignment) });
    char* pos = block.get() + block_bytes;
    std::memcpy(pos, &header, sizeof(header));
    pos += sizeof(header);
    for (const std::string_view field : fields) pos = std::copy(field.begin(), field.end(), pos);
    block_bytes += record_bytes;
    if (block_bytes > bgzf_block_bytes) flush(out);
}

template <cigar_mode_t cm>
inline void bam_writer::write_records(std::string& out, const fasta_sequence_data& sequences, const std::string& qname,
    const std::string& seq, const std::string& rc_seq, const std::string& qual, const strand_occurrences_t<cm>& fwd,
    const strand_occurrences_t<cm>& rc, const alignment_output_options_t& options)
{
    if (qname.size() > bam_max_name_bytes)
        throw std::runtime_error("the name of the read " + qname + " has more than " + std::to_string(bam_max_name_bytes) + " bytes, which -bam does not support");
    if (options.write_seq) bam_format::require_length(seq.size(), "the read " + qname);

    if (fwd.occurrences.empty() && rc.occurrences.empty()) {
        bam_record_header_t header { .name_bytes = uint8_t(qname.size() + 1), .bin = bam_bin(-1, 0), .flag = sam_flag_unmapped };

        if (options.write_seq) {
            encode_sequence(seq, qual, false);
            header.read_length = int32_t(seq.size());
        }

        append_record(out, header, { std::string_view(qname.c_str(), qname.size() + 1),
            options.write_seq ? std::string_view(sequence) : std::string_view() }, nullptr);
        return;
    }

    const strand_occurrences_t<cm>* encoded_strand = nullptr; // the strand of the alignments in encodings
    uint64_t num_records = 0; // the number of records of the read that have been written

    for_each_sam_record<cm>(fwd, rc, options.best_only,
        [&](const aprx_occ_t<cm>& occ, const strand_occurrences_t<cm>& strand, bool reverse, bool primary, uint16_t mapq) {
            if (encoded_strand != &strand) {
                encodings.clear();
                alignments.clear();
                encoded_strand = &strand;
            }

            // each alignment is encoded when its first occurrence is written
            uint64_t alignment_index = occ.err();
            if constexpr (cm == CIGAR) alignment_index = occ.cig_idx;
            if (alignment_index >= alignments.size()) alignments.resize(alignment_index + 1);
            encoded_alignment_t& alignment = alignments[alignment_index];
            if (alignment.err != occ.err()) alignment = encode_alignment<cm>(qname, occ, strand, options);
            // the number of bytes of the name and the CIGAR, which precede SEQ
            const uint64_t prefix_bytes = qname.size() + 1 + alignment.cigar_operations * sizeof(uint32_t);
            const std::string_view encoding = std::string_view(encodings).substr(alignment.start, alignment.end - alignment.start);

            const uint64_t seq_idx = sequences.sequence_index(occ.pos(), last_sequence);
            const uint64_t pos_in_sequence = occ.pos() - sequences.sequence_start(seq_idx);
            bam_record_header_t header {
                .sequence = int32_t(seq_idx),
                .pos = int32_t(pos_in_sequence),
                .name_bytes = uint8_t(qname.size() + 1),
                .mapq = uint8_t(mapq),
                .bin = bam_bin(pos_in_sequence, pos_in_sequence + occ.len()),
                .cigar_operations = alignment.cigar_operations,
                .flag = uint16_t((primary ? 0 : sam_flag_secondary) | (reverse ? sam_flag_reverse : 0)) };

            // SEQ and QUAL lie between the CIGAR and the tags; NH and HI follow the tags
            if ((primary && options.write_seq) || options.writes(TAG_NH) || options.writes(TAG_HI)) {
                sequence.clear();
                tags = encoding.substr(prefix_bytes);

                if (primary && options.write_seq) {
                    encode_sequence(reverse ? rc_seq : seq, qual, reverse);
                    header.read_length = int32_t(seq.size());
                }

                if (options.writes(TAG_NH)) bam_format::append_integer_tag(tags, "NH", int64_t(fwd.occurrences.size() + rc.occurrences.size()));
                if (options.writes(TAG_HI)) bam_format::append_integer_tag(tags, "HI", int64_t(++num_records));
                append_record(out, header, { encoding.substr(0, prefix_bytes), sequence, tags }, &alignment);
            } else {
                append_record(out, header, { encoding }, &alignment);
            }
        });
}

// ############################# HEADER #############################

inline void write_bam_header(std::ostream& out, const fasta_sequence_data& sequences, const std::string& tool,
    const std::string& command_line, uint64_t threads, uint64_t level)
{
    const uint64_t num_sequences = sequences.num_sequences();
    bam_format::require_length(num_sequences, "the list of sequences");
    // [0..threads-1] the lines @SQ and the binary names and lengths of the sequences of each thread
    std::vector<std::string> lines(threads);
    std::vector<std::string> names(threads);

    run_on_threads(threads, [&](uint64_t t, uint64_t num_threads) {
        std::string thread_lines;
        std::string thread_names;
        string_appender text(thread_lines);

        for (uint64_t i = t * num_sequences / num_threads; i < (t + 1) * num_sequences / num_threads; i++) {
            const std::string& name = sequences.sequence_name(i);
            bam_format::require_length(sequences.sequence_length(i), "the sequence " + name);
            append_sam_sequence_line(text, sequences, i);
            thread_names += bam_format::bytes_of(int32_t(name.size() + 1));
            thread_names.append(name.c_str(), name.size() + 1);
            thread_names += bam_format::bytes_of(int32_t(sequences.sequence_length(i)));
        }

        lines[t] = std::move(thread_lines);
        names[t] = std::move(thread_names);
    });

    const std::string program_line = sam_program_line(tool, command_line);
    uint64_t text_bytes = sam_version_line.size() + program_line.size();
    for (const std::string& l : lines) text_bytes += l.size();
    bam_format::require_length(text_bytes, "the header");

    // the parts of the header, compressed at the same time
    std::vector<std::string> parts;
    parts.push_back("BAM\1" + std::string(bam_format::bytes_of(int32_t(text_bytes))) + std::string(sam_version_line));
    std::ranges::move(lines, std::back_inserter(parts));
    parts.push_back(program_line + std::string(bam_format::bytes_of(int32_t(num_sequences))));
    std::ranges::move(names, std::back_inserter(parts));

    run_on_threads(threads, [&](uint64_t t, uint64_t num_threads) {
        bgzf_compressor compressor(level);

        for (uint64_t p = t; p < parts.size(); p += num_threads) {
            std::string blocks;
            compressor.compress(parts[p], blocks);
            parts[p] = std::move(blocks);
        }
    });

    for (const std::string& blocks : parts) out.write(blocks.data(), blocks.size());
}

#endif // MOVE_R_CLI_BAM_OUTPUT_CLI_TPP
