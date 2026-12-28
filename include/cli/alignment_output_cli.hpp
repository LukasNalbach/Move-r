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
 * @file alignment_output_cli.hpp
 * @brief writes the occurrences of reads as SAM, PAF and BED records: the approximate ones (move-rb locate -sam, -paf,
 *        -bed, and grouped by their alignments with -strings) and the exact ones (move-r locate -sam, -bed)
 */

#ifndef MOVE_R_CLI_ALIGNMENT_OUTPUT_CLI_HPP
#define MOVE_R_CLI_ALIGNMENT_OUTPUT_CLI_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <limits>
#include <numeric>
#include <string>
#include <string_view>
#include <tuple>
#include <vector>

#include <data_structures/fasta_sequence_data.hpp>
#include <move_rb/apm/query.hpp>
#include <move_rb/apm/cigar.hpp>
#include <misc/cli_help.hpp>
#include <misc/files.hpp>
#include <cli/index_cli.hpp>
#include <cli/parallel_patterns.hpp>
#include <cli/query_cli.hpp>

// MAPQ of the primary SAM record of a read with exactly one occurrence with the fewest errors (as in BWA)
inline constexpr uint16_t unique_mapq = 60;

/* SAM flags (FLAG column): the record is a secondary alignment, the read is aligned as its reverse complement, the
   read is unmapped */
inline constexpr uint16_t sam_flag_secondary = 0x100;
inline constexpr uint16_t sam_flag_reverse = 0x10;
inline constexpr uint16_t sam_flag_unmapped = 0x4;

// MAPQ of a PAF record (255: not available)
inline constexpr uint16_t paf_mapq = 255;

// the largest score of a BED record
inline constexpr uint64_t bed_max_score = 1000;

// the tags of the SAM, BAM and PAF records (-tags), bits of a mask in the order of alignment_tag_names
enum alignment_tag_t : uint8_t {
    TAG_NM = 1,  // the number of errors
    TAG_AS = 2,  // the negative cost (only with ERR_COST)
    TAG_SC = 4,  // the score of the alignment (only with a score)
    TAG_MD = 8,  // the text symbols at the mismatches and deletions (only with a CIGAR, not in PAF)
    TAG_NH = 16, // the number of occurrences of the read (not in PAF)
    TAG_HI = 32  // the number of the record among those of the read, starting with 1 (not in PAF)
};

// the names of the tags
inline constexpr std::array<std::string_view, 6> alignment_tag_names { "NM", "AS", "sc", "MD", "NH", "HI" };

// the tags that are written without -tags
inline constexpr uint8_t default_alignment_tags = TAG_NM | TAG_AS | TAG_SC | TAG_MD;

/** @brief the contents of the SAM, BAM and PAF records */
struct alignment_output_options_t {
    uint8_t tags = default_alignment_tags; // -tags, a mask of alignment_tag_t
    bool write_cigar = true; // false <=> -no-cigar
    bool write_seq = true; // false <=> -no-seq: SEQ and QUAL are not written in the primary record of a read
    bool best_only = false; // -primary-only: only the primary record of a read is written

    // returns whether a tag is written
    bool writes(alignment_tag_t tag) const { return (tags & tag) != 0; }
};

// returns the names of the tags of a mask, separated by commas
inline std::string alignment_tag_list(uint8_t tags)
{
    std::string list;

    for (uint64_t i = 0; i < alignment_tag_names.size(); i++) {
        if ((tags >> i & 1) == 0) continue;
        if (!list.empty()) list += ',';
        list += alignment_tag_names[i];
    }

    return list;
}

/**
 * @brief reads the value of -tags
 * @param list the names of tags, separated by commas, or none
 * @return the mask of the tags
 * @throws usage_error if one of the names is not the name of a tag
 */
inline uint8_t parse_alignment_tags(const std::string& list)
{
    if (list == "none") return 0;
    uint8_t tags = 0;

    for (uint64_t start = 0; start <= list.size();) {
        const uint64_t end = std::min(list.find(',', start), list.size());
        const auto name = std::ranges::find(alignment_tag_names, std::string_view(list).substr(start, end - start));
        if (name == alignment_tag_names.end()) throw usage_error("-tags expects tags of the list "
            + alignment_tag_list(std::numeric_limits<uint8_t>::max()) + ", separated by commas, or none");
        tags |= uint8_t(1 << (name - alignment_tag_names.begin()));
        start = end + 1;
    }

    return tags;
}

// what err() of an occurrence is (see aprx_occ_t)
enum occurrence_err_t : uint8_t {
    ERR_NUM_ERRORS, // its number of errors
    ERR_COST,       // its cost by the rules of the error model (see apm_model_t::has_costs)
    ERR_SCORE_COST  // the cost of its score in the search (see apm_model_t::has_score_costs)
};

// returns the number of errors of an alignment
inline uint64_t num_errors(const cigar_t<uint8_t>& cigar)
{
    uint64_t errors = 0;
    for (const cigar_run_t<uint8_t>& run : cigar) if (run.op != cigar_op_t::MATCH) errors += run.len;
    return errors;
}

/**
 * @brief the occurrences of a read on one strand and their CIGARs
 * @tparam cm whether the occurrences have a CIGAR
 */
template <cigar_mode_t cm>
struct strand_occurrences_t {
    std::vector<aprx_occ_t<cm>> occurrences; // the occurrences, sorted by position
    /* the alignments of the occurrences: [0..c-1] the CIGARs of the c distinct alignments; occurrences[i].cig_idx is
       an index into it (only with cm == CIGAR) */
    std::vector<cigar_t<uint8_t>> cigars;
    std::vector<float> scores; // with a score: [0..c-1] the scores of the alignments, else empty
    occurrence_err_t err_kind = ERR_NUM_ERRORS; // what err() of the occurrences is (other kinds only with cm == CIGAR)

    // removes the occurrences and their alignments
    void clear()
    {
        occurrences.clear();
        cigars.clear();
        scores.clear();
    }

    // returns the alignment of an occurrence (nullptr: not known)
    const cigar_t<uint8_t>* cigar_of(const aprx_occ_t<cm>& occ) const
    {
        if constexpr (cm == CIGAR) return &cigars[occ.cig_idx];
        else return nullptr;
    }

    // returns the score of an occurrence (only with a score)
    float score_of(const aprx_occ_t<cm>& occ) const
    {
        if constexpr (cm == CIGAR) return scores[occ.cig_idx];
        else return 0;
    }

    // returns the number of errors of an occurrence
    uint64_t num_errors_of(const aprx_occ_t<cm>& occ) const
    {
        const cigar_t<uint8_t>* cigar = cigar_of(occ);
        return err_kind == ERR_NUM_ERRORS || cigar == nullptr ? uint64_t(occ.err()) : num_errors(*cigar);
    }
};

/**
 * @brief writes the tags NM, AS and sc of an occurrence (see alignment_tag_t)
 * @tparam cm whether the occurrence has a CIGAR
 * @param out the output
 * @param occ the occurrence
 * @param strand the occurrences of the read on the strand of occ
 * @param options the contents of the records
 */
template <cigar_mode_t cm>
void append_alignment_tags(string_appender& out, const aprx_occ_t<cm>& occ, const strand_occurrences_t<cm>& strand,
    const alignment_output_options_t& options)
{
    if (options.writes(TAG_NM)) out << "\tNM:i:" << strand.num_errors_of(occ);
    if (options.writes(TAG_AS) && strand.err_kind == ERR_COST) out << "\tAS:i:" << -int64_t(occ.err());
    if (options.writes(TAG_SC) && !strand.scores.empty()) out << "\tsc:f:" << strand.score_of(occ);
}

/**
 * @brief writes the SAM record of an occurrence of a read without its line break and without the tags NH and HI
 * @tparam cm whether the occurrence has a CIGAR (else the CIGAR and the tag MD are not written)
 * @param sam the output
 * @param sequences the sequences of the text
 * @param last_sequence index of the sequence of the previous occurrence (sequence_index searches from it)
 * @param qname the name of the read
 * @param occ the occurrence (it lies within one sequence: the search does not cross a separator)
 * @param strand the occurrences of the read on the strand of occ
 * @param reverse whether the occurrence is one of the reverse complement of the read (sam_flag_reverse)
 * @param primary whether the record is the primary record of the read (else sam_flag_secondary)
 * @param mapq the mapping quality
 * @param seq the read as it was searched (forward strand or reverse complement), SEQ of the primary record
 * @param qual the qualities of the read on the forward strand (empty: none), QUAL of the primary record
 * @param options the contents of the record
 */
template <cigar_mode_t cm>
void write_sam_record(string_appender& sam, const fasta_sequence_data& sequences, uint64_t& last_sequence,
    const std::string& qname, const aprx_occ_t<cm>& occ, const strand_occurrences_t<cm>& strand, bool reverse,
    bool primary, uint16_t mapq, const std::string& seq, const std::string& qual, const alignment_output_options_t& options)
{
    const uint64_t seq_idx = sequences.sequence_index(occ.pos(), last_sequence);
    const uint64_t pos_in_sequence = occ.pos() - sequences.sequence_start(seq_idx);
    const uint16_t flag = (primary ? 0 : sam_flag_secondary) | (reverse ? sam_flag_reverse : 0);
    const cigar_t<uint8_t>* cigar = options.write_cigar ? strand.cigar_of(occ) : nullptr;
    sam << qname << '\t' << flag << '\t' << sequences.sequence_name(seq_idx) << '\t' << (pos_in_sequence + 1) << '\t' << mapq << '\t';
    if (cigar != nullptr) append_cigar(sam, *cigar);
    else sam << '*';
    sam << "\t*\t0\t0\t";

    if (primary && options.write_seq) {
        sam << seq << '\t';
        if (qual.empty()) sam << '*';
        else if (reverse) for (auto it = qual.rbegin(); it != qual.rend(); ++it) sam << *it;
        else sam << qual;
    } else {
        sam << "*\t*";
    }

    append_alignment_tags<cm>(sam, occ, strand, options);

    if (options.writes(TAG_MD) && cigar != nullptr) {
        sam << "\tMD:Z:";
        append_md(sam, *cigar);
    }
}

/**
 * @brief calls write(occ, strand, reverse, primary, mapq) for the occurrences of a read in the order of their SAM (or BAM)
 *        records: the occurrences of the forward strand, then those of the reverse strand; the first occurrence with the
 *        fewest errors has the primary record, whose MAPQ is unique_mapq if exactly one occurrence has the fewest errors,
 *        else 0; the others have secondary records with MAPQ 0
 * @tparam cm whether the occurrences have a CIGAR
 * @tparam write_fnc_t type of write
 * @param fwd the occurrences of the read
 * @param rc the occurrences of its reverse complement
 * @param best_only whether write is only called for the primary record (-primary-only)
 * @param write writes a record; strand is fwd or rc, and reverse <=> strand is rc
 */
template <cigar_mode_t cm, typename write_fnc_t>
void for_each_sam_record(const strand_occurrences_t<cm>& fwd, const strand_occurrences_t<cm>& rc, bool best_only, write_fnc_t write)
{
    uint64_t min_errors = std::numeric_limits<uint64_t>::max();
    for (const auto& occ : fwd.occurrences) min_errors = std::min<uint64_t>(min_errors, occ.err());
    for (const auto& occ : rc.occurrences) min_errors = std::min<uint64_t>(min_errors, occ.err());
    uint64_t num_min_errors = 0;
    for (const auto& occ : fwd.occurrences) num_min_errors += occ.err() == min_errors;
    for (const auto& occ : rc.occurrences) num_min_errors += occ.err() == min_errors;
    const uint16_t primary_mapq = num_min_errors == 1 ? unique_mapq : 0;
    bool primary_written = false;

    for (const strand_occurrences_t<cm>* strand : { &fwd, &rc }) {
        for (const auto& occ : strand->occurrences) {
            if (best_only && primary_written) return;
            const bool primary = !primary_written && occ.err() == min_errors;
            if (best_only && !primary) continue;
            primary_written |= primary;
            write(occ, *strand, strand == &rc, primary, primary ? primary_mapq : uint16_t{0});
        }
    }
}

/**
 * @brief writes the SAM records of a read (see for_each_sam_record), or one unmapped record if it has no occurrence
 * @tparam cm whether the occurrences have a CIGAR
 * @param sam the output
 * @param sequences the sequences of the text
 * @param last_sequence index of the sequence of the previous occurrence (sequence_index searches from it)
 * @param qname the name of the read
 * @param seq the read
 * @param rc_seq the reverse complement of the read
 * @param qual the qualities of the read (empty: none)
 * @param fwd the occurrences of the read
 * @param rc the occurrences of its reverse complement
 * @param options the contents of the records
 */
template <cigar_mode_t cm>
void write_sam_records(string_appender& sam, const fasta_sequence_data& sequences, uint64_t& last_sequence,
    const std::string& qname, const std::string& seq, const std::string& rc_seq, const std::string& qual,
    const strand_occurrences_t<cm>& fwd, const strand_occurrences_t<cm>& rc, const alignment_output_options_t& options)
{
    if (fwd.occurrences.empty() && rc.occurrences.empty()) {
        sam << qname << '\t' << sam_flag_unmapped << "\t*\t0\t0\t*\t*\t0\t0\t"
            << (options.write_seq ? seq : std::string("*")) << '\t'
            << (options.write_seq && !qual.empty() ? qual : std::string("*")) << '\n';
        return;
    }

    uint64_t num_records = 0; // the number of records of the read that have been written

    for_each_sam_record<cm>(fwd, rc, options.best_only,
        [&](const aprx_occ_t<cm>& occ, const strand_occurrences_t<cm>& strand, bool reverse, bool primary, uint16_t mapq) {
            write_sam_record<cm>(sam, sequences, last_sequence, qname, occ, strand, reverse, primary, mapq,
                reverse ? rc_seq : seq, qual, options);
            if (options.writes(TAG_NH)) sam << "\tNH:i:" << fwd.occurrences.size() + rc.occurrences.size();
            if (options.writes(TAG_HI)) sam << "\tHI:i:" << ++num_records;
            sam << '\n';
        });
}

/**
 * @brief writes one PAF record per occurrence of a read on one strand; columns: qname, qlen, 0, qlen, strand, tname,
 *        tlen, tstart, tend, matches, block length, paf_mapq, the tags of append_alignment_tags and (with a CIGAR) cg
 * @tparam cm whether the occurrences have a CIGAR (else the matches are the length minus the errors)
 * @param paf the output
 * @param sequences the sequences of the text
 * @param last_sequence index of the sequence of the previous occurrence (sequence_index searches from it)
 * @param qname the name of the read
 * @param read_length the length of the read
 * @param strand the occurrences
 * @param reverse whether the occurrences are those of the reverse complement of the read
 * @param options the contents of the records
 */
template <cigar_mode_t cm>
void write_paf_records(string_appender& paf, const fasta_sequence_data& sequences, uint64_t& last_sequence,
    const std::string& qname, uint64_t read_length, const strand_occurrences_t<cm>& strand, bool reverse,
    const alignment_output_options_t& options)
{
    for (const auto& occ : strand.occurrences) {
        const uint64_t seq_idx = sequences.sequence_index(occ.pos(), last_sequence);
        const uint64_t pos_in_sequence = occ.pos() - sequences.sequence_start(seq_idx);
        uint64_t matches = 0; // the number of matching symbols
        uint64_t block_length = 0; // the number of columns of the alignment
        const cigar_t<uint8_t>* cigar = strand.cigar_of(occ);

        if (cigar != nullptr) {
            for (const cigar_run_t<uint8_t>& run : *cigar) {
                block_length += run.len;
                if (run.op == cigar_op_t::MATCH) matches += run.len;
            }
        } else {
            block_length = occ.len();
            matches = occ.len() > occ.err() ? uint64_t(occ.len() - occ.err()) : 0;
        }

        paf << qname << '\t' << read_length << "\t0\t" << read_length << '\t' << (reverse ? '-' : '+') << '\t'
            << sequences.sequence_name(seq_idx) << '\t' << sequences.sequence_length(seq_idx) << '\t'
            << pos_in_sequence << '\t' << (pos_in_sequence + occ.len()) << '\t' << matches << '\t' << block_length
            << '\t' << paf_mapq;
        append_alignment_tags<cm>(paf, occ, strand, options);

        if (options.write_cigar && cigar != nullptr) {
            paf << "\tcg:Z:";
            append_cigar(paf, *cigar);
        }

        paf << '\n';
    }
}

/**
 * @brief writes the BED record of an occurrence: the name of its sequence, its 0-based half-open interval in the
 *        sequence, the name of the read, the score and the strand
 * @param bed the output
 * @param sequences the sequences of the text
 * @param last_sequence index of the sequence of the previous occurrence (sequence_index searches from it)
 * @param qname the name of the read
 * @param pos the position of the occurrence in the text
 * @param len the length of the occurrence in the text
 * @param reverse whether the occurrence is one of the reverse complement of the read (strand -)
 * @param score the score, at most bed_max_score
 */
inline void write_bed_record(string_appender& bed, const fasta_sequence_data& sequences, uint64_t& last_sequence,
    const std::string& qname, uint64_t pos, uint64_t len, bool reverse, uint64_t score = 0)
{
    const uint64_t seq_idx = sequences.sequence_index(pos, last_sequence);
    const uint64_t pos_in_sequence = pos - sequences.sequence_start(seq_idx);
    bed << sequences.sequence_name(seq_idx) << '\t' << pos_in_sequence << '\t' << (pos_in_sequence + len) << '\t'
        << qname << '\t' << score << '\t' << (reverse ? '-' : '+') << '\n';
}

/**
 * @brief writes the BED records of the occurrences of a read on one strand (see write_bed_record); the score of a record
 *        is that of the occurrence times bed_max_score, rounded, without a score 0
 * @tparam cm whether the occurrences have a CIGAR
 * @param bed the output
 * @param sequences the sequences of the text
 * @param last_sequence index of the sequence of the previous occurrence (sequence_index searches from it)
 * @param qname the name of the read
 * @param strand the occurrences of the read on the strand
 * @param reverse whether strand is the reverse strand
 */
template <cigar_mode_t cm>
void write_bed_records(string_appender& bed, const fasta_sequence_data& sequences, uint64_t& last_sequence,
    const std::string& qname, const strand_occurrences_t<cm>& strand, bool reverse)
{
    for (const auto& occ : strand.occurrences) {
        const uint64_t score = strand.scores.empty() ? 0 : uint64_t(std::lround(strand.score_of(occ) * bed_max_score));
        write_bed_record(bed, sequences, last_sequence, qname, occ.pos(), occ.len(), reverse, score);
    }
}

// ############################# STRINGS #############################

// the occurrences of a read on one strand that have the same alignment (see write_string_records)
struct string_group_t {
    uint32_t cigar_idx = 0; // the index of its CIGAR in strand_occurrences_t::cigars
    uint64_t errors = 0; // the number of errors (with ERR_COST, the cost) of the occurrences
    uint64_t occurrences = 0; // the number of occurrences
    uint64_t sequences = 0; // the number of sequences that contain an occurrence
    uint64_t last_sequence = 0; // the index of the sequence of the last occurrence
    std::string names; // the names of these sequences, separated by commas (only if they are written)
};

// the buffers of write_string_records (one per thread)
struct string_groups_t {
    std::vector<uint32_t> cigar_order; // [0..c-1] the indices of the c CIGARs, sorted by their runs
    std::vector<uint32_t> group_of_cigar; // [0..c-1] the group of the occurrences with the c-th CIGAR
    std::vector<string_group_t> groups; // the groups, in the order of their CIGARs
    std::vector<uint32_t> group_order; // the groups with occurrences, in the order of their lines
};

/**
 * @brief writes the text string of an alignment: the read symbol at each matching position, the text symbol of each
 *        mismatch and deletion, and nothing for an insertion
 * @param out the output
 * @param read the read as it was searched
 * @param cigar the alignment of the read
 */
inline void append_text_string(string_appender& out, std::string_view read, const cigar_t<uint8_t>& cigar)
{
    uint64_t i = 0; // the next position in the read

    for (const cigar_run_t<uint8_t>& run : cigar) {
        switch (run.op) {
            case cigar_op_t::MATCH:    out << read.substr(i, run.len); i += run.len; break;
            case cigar_op_t::MISMATCH: out << run.sym; i++; break;
            case cigar_op_t::INS:      i++; break;
            case cigar_op_t::DEL:      out << run.sym; break;
            default: __builtin_unreachable();
        }
    }
}

/**
 * @brief writes one line per alignment of a read on one strand; the occurrences with the same CIGAR (including the
 *        symbols of its mismatches and deletions) share a line. Columns: qname, strand, the text string (at a position
 *        that matches through a class, the read symbol), the number of errors (with ERR_COST, the cost), CIGAR,
 *        the number of occurrences, the number of sequences that contain one, with a score the score of the alignment
 *        and, with list_sequences, the names of these sequences separated by commas. The lines are ordered by the
 *        number of errors, then by decreasing number of occurrences.
 * @param out the output
 * @param sequences the sequences of the text
 * @param last_sequence index of the sequence of the previous occurrence (sequence_index searches from it)
 * @param qname the name of the read
 * @param read the read as it was searched (forward strand or reverse complement)
 * @param strand the occurrences of the read on the strand
 * @param reverse whether strand is the reverse strand
 * @param list_sequences whether the names of the sequences are written
 * @param buf the buffers
 */
inline void write_string_records(string_appender& out, const fasta_sequence_data& sequences, uint64_t& last_sequence,
    const std::string& qname, const std::string& read, const strand_occurrences_t<CIGAR>& strand, bool reverse,
    bool list_sequences, string_groups_t& buf)
{
    const std::vector<cigar_t<uint8_t>>& cigars = strand.cigars;
    // orders runs by operation, length and symbol
    auto run_less = [](const cigar_run_t<uint8_t>& a, const cigar_run_t<uint8_t>& b) {
        return std::make_tuple(a.op, a.len, a.sym) < std::make_tuple(b.op, b.len, b.sym); };
    buf.cigar_order.resize(cigars.size());
    std::iota(buf.cigar_order.begin(), buf.cigar_order.end(), 0);

    std::sort(buf.cigar_order.begin(), buf.cigar_order.end(), [&](uint32_t a, uint32_t b) {
        return std::lexicographical_compare(cigars[a].begin(), cigars[a].end(), cigars[b].begin(), cigars[b].end(), run_less); });

    buf.group_of_cigar.resize(cigars.size());
    buf.groups.clear();

    for (uint64_t i = 0; i < cigars.size(); i++) {
        const uint32_t c = buf.cigar_order[i];
        if (i == 0 || cigars[c] != cigars[buf.cigar_order[i - 1]]) buf.groups.emplace_back(string_group_t{.cigar_idx = c});
        buf.group_of_cigar[c] = uint32_t(buf.groups.size() - 1);
    }

    for (const aprx_occ_t<CIGAR>& occ : strand.occurrences) {
        string_group_t& group = buf.groups[buf.group_of_cigar[occ.cig_idx]];
        const uint64_t seq_idx = sequences.sequence_index(occ.pos(), last_sequence);
        if (group.occurrences == 0) group.errors = strand.err_kind == ERR_COST ? uint64_t(occ.err()) : strand.num_errors_of(occ);
        group.occurrences++;
        if (group.sequences != 0 && group.last_sequence == seq_idx) continue;
        group.sequences++;
        group.last_sequence = seq_idx;
        if (!list_sequences) continue;
        if (group.sequences > 1) group.names += ',';
        group.names += sequences.sequence_name(seq_idx);
    }

    buf.group_order.clear();
    for (uint32_t g = 0; g < buf.groups.size(); g++) if (buf.groups[g].occurrences != 0) buf.group_order.emplace_back(g);

    std::stable_sort(buf.group_order.begin(), buf.group_order.end(), [&](uint32_t a, uint32_t b) {
        const string_group_t& x = buf.groups[a];
        const string_group_t& y = buf.groups[b];
        return x.errors != y.errors ? x.errors < y.errors : x.occurrences > y.occurrences; });

    for (uint32_t g : buf.group_order) {
        const string_group_t& group = buf.groups[g];
        const cigar_t<uint8_t>& cigar = cigars[group.cigar_idx];
        out << qname << '\t' << (reverse ? '-' : '+') << '\t';
        append_text_string(out, read, cigar);
        out << '\t' << group.errors << '\t';
        append_cigar(out, cigar);
        out << '\t' << group.occurrences << '\t' << group.sequences;
        if (!strand.scores.empty()) out << '\t' << strand.scores[group.cigar_idx];
        if (list_sequences) out << '\t' << group.names;
        out << '\n';
    }
}

// ############################# EXACT OCCURRENCES #############################

/** @brief the options -sam, -bed and -no-revcompl of the exact locate of move-r */
struct exact_alignment_cli_t {
    std::string path_sam_file; // -sam
    std::string path_bed_file; // -bed
    // false <=> -no-revcompl: with -sam or -bed, the reverse complement of each pattern is searched too
    bool reverse_complements = true;
    std::ofstream sam_file; // -sam
    std::ofstream bed_file; // -bed

    // returns whether the occurrences are written as SAM or BED records
    bool given() const { return !path_sam_file.empty() || !path_bed_file.empty(); }
};

/**
 * @brief prints the option -no-revcompl of exact locate
 * @param h the help printer
 */
inline void print_exact_alignment_input_option(help_printer& h)
{
    h.option("-no-revcompl", "", "with -sam or -bed: do not also search the reverse complement of each pattern (else "
        "its occurrences are written with the strand '-')");
}

/**
 * @brief prints the options -sam and -bed of exact locate
 * @param h the help printer
 * @param built_with how an index with sequences is built, e.g. "move-r build in the FASTA mode"
 */
inline void print_exact_alignment_output_options(help_printer& h, const std::string& built_with)
{
    h.option("-sam <file>", "a path", "write the occurrences in SAM format (index built with " + built_with + "); "
        "each occurrence is an exact alignment (CIGAR <m>=)");
    h.option("-bed <file>", "a path", "write the occurrences in BED format (0-based half-open intervals; index built "
        "with " + built_with + ")");
}

/**
 * @brief reads an option of exact_alignment_cli_t
 * @param args the arguments, positioned after the option
 * @param option the option
 * @param exact the options -sam, -bed and -no-revcompl
 * @return whether option is one of them
 * @throws usage_error if the value of the option is invalid
 */
inline bool read_exact_alignment_option(cli_arguments& args, const std::string& option, exact_alignment_cli_t& exact)
{
    if (option == "-sam") exact.path_sam_file = args.value(option);
    else if (option == "-bed") exact.path_bed_file = args.value(option);
    else if (option == "-no-revcompl") exact.reverse_complements = false;
    else return false;
    return true;
}

// opens the files of -sam and -bed (see open_output_file)
inline void open_exact_alignment_files(exact_alignment_cli_t& exact)
{
    open_output_file(exact.sam_file, exact.path_sam_file);
    open_output_file(exact.bed_file, exact.path_bed_file);
}

// closes the files of -sam and -bed (see close_output_file)
inline void close_exact_alignment_files(exact_alignment_cli_t& exact)
{
    close_output_file(exact.sam_file, exact.path_sam_file);
    close_output_file(exact.bed_file, exact.path_bed_file);
}

/**
 * @brief writes the SAM and BED records of the exact occurrences of a pattern and of its reverse complement; each SAM
 *        record is an exact alignment (CIGAR <m>=), the first one is the primary record of the pattern
 * @tparam occurrences_t type of a range of text positions
 * @param sam the SAM output (nullptr: no SAM records)
 * @param bed the BED output (nullptr: no BED records)
 * @param sequences the sequences of the text
 * @param last_sequence index of the sequence of the previous occurrence (sequence_index searches from it)
 * @param name the name of the pattern
 * @param m the pattern length
 * @param count the number of occurrences of the pattern and of its reverse complement (unique_mapq if it is 1)
 * @param occurrences the text positions of the occurrences of the pattern (strand +)
 * @param rc_occurrences the text positions of the occurrences of its reverse complement (strand -)
 */
template <typename occurrences_t>
void write_exact_records(string_appender* sam, string_appender* bed, const fasta_sequence_data& sequences,
    uint64_t& last_sequence, const std::string& name, uint64_t m, uint64_t count, const occurrences_t& occurrences,
    const occurrences_t& rc_occurrences)
{
    const uint16_t mapq = count == 1 ? unique_mapq : 0;
    bool primary = true; // true <=> the next record is the primary record of the pattern

    // writes the records of the occurrences of one strand
    auto write_strand = [&](const occurrences_t& strand, bool reverse) {
        for (uint64_t occ : strand) {
            if (bed) write_bed_record(*bed, sequences, last_sequence, name, occ, m, reverse);

            if (sam) {
                const uint64_t seq_idx = sequences.sequence_index(occ, last_sequence);
                const uint16_t flag = (primary ? 0 : sam_flag_secondary) | (reverse ? sam_flag_reverse : 0);
                *sam << name << '\t' << flag << '\t' << sequences.sequence_name(seq_idx) << '\t'
                     << (occ - sequences.sequence_start(seq_idx) + 1) << '\t' << (primary ? mapq : 0) << '\t' << m << "=\t*\t0\t0\t*\t*\n";
            }

            primary = false;
        }
    };

    write_strand(occurrences, false);
    write_strand(rc_occurrences, true);
}

#endif // MOVE_R_CLI_ALIGNMENT_OUTPUT_CLI_HPP
