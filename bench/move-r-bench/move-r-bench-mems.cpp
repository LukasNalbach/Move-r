/**
 * part of LukasNalbach/Move-r
 * move-r-bench-mems: measures computing the MEMs of length at least L of reads with move-r, on the whole reads,
 * on fragments of the reads (e.g. written by KeBaB), or with a k-mer filter (see kmer_filter).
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
 * @file move-r-bench-mems.cpp
 * @brief move-r-bench-mems: measures MEMs and matching statistics of reads on move-r indexes with LCP minima
 */

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <string>
#include <string_view>
#include <tuple>
#include <vector>

#include <cli/index_cli.hpp>
#include <cli/move_r_cli.hpp>
#include <misc/hash.hpp>
#include <misc/parse.hpp>
#include <move_r/mems/kmer_filter.hpp>
#include <move_r/mems/matching_statistics.hpp>
#include <move_r/move_r.hpp>

// a read, or a fragment of a read
struct read_t {
    uint64_t id; // number of the read (the header is r<id> or r<id>:<first>-<last>)
    uint64_t offset; // starting position of the sequence in the read (first - 1, or 0)
    std::string seq; // the sequence
};

// a reported MEM
struct mem_t {
    uint64_t id; // number of the read
    uint64_t pos; // starting position in the read
    uint64_t len; // length
    uint64_t occ; // number of occurrences in the text (0 without -occ)
};

// the reported MEMs of at least a given length
struct mem_stats_t {
    uint64_t num_mems = 0; // number of MEMs
    uint64_t num_occurrences = 0; // sum of their numbers of occurrences (0 without -occ)
    uint64_t mem_bases = 0; // number of positions of the reads in a MEM
    uint64_t checksum = 0; // sum of the hashes of the MEMs
    uint64_t num_smems = 0; // number of the MEMs that are not contained in another MEM of the same read
    uint64_t smem_occurrences = 0; // sum of their numbers of occurrences (0 without -occ)
};

std::string index_path;
std::string reads_path;
std::string filter_path;
std::string text_name;
std::string reads_name;
std::string output_path; // ms: file to write the matching statistics to
std::string check_path; // ms: text file to check the occurrences against
direct_ofstream measurement_file;
uint64_t min_length = 0;
bool fragments_input = false; // the reads file contains fragments of reads
bool count_ops = false; // count the operations on the index in an extra pass (see operation_counter)
bool count_occurrences = false; // -occ: count the occurrences of each MEM
uint64_t num_interleaved = 1; // -batch: number of reads (or fragments) processed alternately
// with -batch, query computes the matching statistics of chunks of sequences with at least this many symbols
constexpr uint64_t min_chunk_symbols = uint64_t { 1 } << 24;
// the defaults of build-filter: the k-mer length, the bits per distinct k-mer and the bits set per k-mer
constexpr uint64_t default_filter_k = 20;
constexpr double default_filter_bits = 6;
constexpr uint64_t default_filter_hashes = 3;
// the number of significant digits of the printed numbers
constexpr int printed_significant_digits = 4;
// the index of the first argument after the program and the command
constexpr int first_command_arg = 2;
std::vector<uint64_t> also_lengths; // further minimum lengths evaluated on the MEMs of a run on the whole reads

/**
 * @brief prints the usage information and exits
 * @param msg an optional error message printed before the usage information
 */
[[noreturn]] void help(const std::string& msg = "")
{
    if (!msg.empty()) std::cout << "error: " << msg << "\n\n";
    std::cout
        << "move-r-bench-mems: measures computing the MEMs of length at least L of reads.\n\n"
        << "usage: move-r-bench-mems build-filter [-k <k>] [-b <bits>] [-h <hashes>] [-p <threads>]\n"
        << "                         <filter_file> <fasta_file> [<fasta_file> ...]\n"
        << "   -k <k>                     k-mer length (default: " << default_filter_k << ")\n"
        << "   -b <bits>                  size of the filter in bits per distinct k-mer (default: " << default_filter_bits << ")\n"
        << "   -h <hashes>                bits set per k-mer (default: " << default_filter_hashes << ")\n"
        << "   -p <threads>               number of threads (default: all)\n\n"
        << "usage: move-r-bench-mems scan -l <L> -filter <filter_file> <reads_file>\n"
        << "                         (only breaks the reads into fragments)\n\n"
        << "usage: move-r-bench-mems ms [-batch <k>] [-o <file>] [-c <text_file>] [-m <m_file> <text_name> <reads_name>]\n"
        << "                         <index_file> <reads_file>\n"
        << "                         (matching statistics of the reads, see move_r_matching_statistics; -batch: process\n"
        << "                         k reads alternately; -o: write one line \"<name>\\t<v_0> <v_1> ...\" per read,\n"
        << "                         v_j = length of the longest match starting at position j; -c: check the\n"
        << "                         occurrences of the matches (locate supports) against the text)\n\n"
        << "usage: move-r-bench-mems query -l <L> [-filter <filter_file>] [-m <m_file> <text_name> <reads_name>]\n"
        << "                         <index_file> <reads_file>\n"
        << "                         (MEMs of the reads from their matching statistics; with a locate support\n"
        << "                         without -occ, also one occurrence of each MEM is computed)\n"
        << "   -l <L>                     minimum length of a MEM\n"
        << "   -filter <filter_file>      search only the fragments of the reads (see kmer_filter)\n"
        << "   -occ                       count the occurrences of each MEM with a backward search over the MEM (see\n"
        << "                              mem_intervals)\n"
        << "   -ops                       count the operations on the index in an extra pass\n"
        << "   -also-l <L2,L3,...>        on whole reads: also evaluate the MEMs for these minimum lengths\n"
        << "   -batch <k>                 process k reads (or fragments) alternately\n"
        << "   -m <m_file> <text_name> <reads_name>\n"
        << "                              append a RESULT line to m_file\n\n"
        << "   <index_file>               move-r index built with a support ending in -lcp\n"
        << "   <reads_file>               FASTA file of reads named r<id>, or of fragments named\n"
        << "                              r<id>:<first>-<last> (1-based, as written by kebab scan)\n";
    std::exit(msg.empty() ? 0 : 1);
}

/**
 * @brief reads a FASTA file of reads or fragments of reads
 * @param path the file
 * @return the reads
 */
std::vector<read_t> read_fasta(const std::string& path)
{
    std::ifstream in(path);
    if (!in.good()) help("could not read " + path);
    std::vector<read_t> reads;
    std::string line;

    while (std::getline(in, line)) {
        if (line.empty()) continue;

        if (line[0] == '>') {
            read_t read{0, 0, {}};
            // the id follows '>' and an optional 'r'
            uint64_t p = 1;
            if (line.size() > p && line[p] == 'r') p++;
            read.id = std::stoull(line.substr(p));
            uint64_t colon = line.find(':');

            if (colon != std::string::npos) {
                read.offset = std::stoull(line.substr(colon + 1)) - 1;
                fragments_input = true;
            }

            reads.push_back(std::move(read));
        } else if (!reads.empty()) {
            reads.back().seq += line;
        }
    }

    return reads;
}

/**
 * @brief returns the number of positions of the reads that lie in a reported MEM
 * @param mems the reported MEMs (sorted by this function)
 */
uint64_t covered_bases(std::vector<mem_t>& mems)
{
    std::sort(mems.begin(), mems.end(), [](const mem_t& a, const mem_t& b) {
        return a.id != b.id ? a.id < b.id : a.pos < b.pos;
    });

    uint64_t covered = 0;
    uint64_t id = UINT64_MAX;
    uint64_t end = 0;

    for (const mem_t& mem : mems) {
        if (mem.id != id) {
            id = mem.id;
            end = 0;
        }

        uint64_t beg = std::max(mem.pos, end);
        if (mem.pos + mem.len > beg) covered += mem.pos + mem.len - beg;
        end = std::max(end, mem.pos + mem.len);
    }

    return covered;
}

/**
 * @brief returns the statistics of the MEMs of at least a given length
 * @param mems the reported MEMs
 * @param length the minimum length
 */
mem_stats_t mem_stats(const std::vector<mem_t>& mems, uint64_t length)
{
    mem_stats_t stats;
    std::vector<mem_t> kept;

    for (const mem_t& mem : mems) {
        if (mem.len < length) continue;
        kept.push_back(mem);
        stats.num_mems++;
        stats.num_occurrences += mem.occ;
        stats.checksum += hash_64(hash_64(hash_64(mem.id) ^ mem.pos) ^ ((mem.len << 40) ^ mem.occ));
    }

    stats.mem_bases = covered_bases(kept);

    // the SMEMs: sort the MEMs of each read by their starting position (and longest first); a MEM is an SMEM if it
    // ends after all previous MEMs of its read
    std::sort(kept.begin(), kept.end(), [&](const mem_t& a, const mem_t& b) {
        if (a.id != b.id) return a.id < b.id;
        return a.pos != b.pos ? a.pos < b.pos : a.len > b.len;
    });

    uint64_t id = UINT64_MAX;
    uint64_t end = 0;

    for (const mem_t& mem : kept) {
        if (mem.id != id) {
            id = mem.id;
            end = 0;
        }

        if (mem.pos + mem.len > end) {
            stats.num_smems++;
            stats.smem_occurrences += mem.occ;
            end = mem.pos + mem.len;
        }
    }

    return stats;
}

// numbers of operations on the index (see operation_counter)
struct operations_t {
    uint64_t lf_steps = 0; // LF steps (one per symbol that occurs in the text)
    uint64_t repositions = 0; // moves of the current match to another input interval before an LF step
    uint64_t absent_symbols = 0; // symbols that do not occur in the text
};

/**
 * @brief counts the operations with which the matching statistics of a pattern are computed
 * @tparam index_t a move_r index type with LCP minima
 */
template <typename index_t>
class operation_counter : move_r_matching_statistics<index_t> {
    using base_t = move_r_matching_statistics<index_t>;

public:
    using base_t::base_t;

    /**
     * @brief computes the matching statistics of a pattern (the loop of move_r_matching_statistics::compute_single) and
     *        counts the operations
     * @param pattern the pattern
     * @param ops the counters
     */
    void count(std::string_view pattern, operations_t& ops) const
    {
        const auto& data = this->_step_data;
        std::vector<uint64_t> ms(pattern.size());
        auto state = base_t::initial_state(data, pattern.data(), pattern.size(), ms.data(), nullptr);

        while (state.remaining != 0) {
            // the state after the LF step advance starts with
            auto st = state;
            if (st.phase == base_t::_move) st.o = data.mlf.finish_move(st.j, st.o, st.B, st.j, st.record);

            // advance skips the symbols that do not occur in the text and processes the next symbol
            while (st.remaining != 0) {
                const uint64_t c = base_t::internal_symbol(data, pattern[--st.remaining]);

                if (c == 0) {
                    ops.absent_symbols++;
                    continue;
                }

                if (c != data.mlf.sym(st.record)) ops.repositions++;
                ops.lf_steps++;
                break;
            }

            base_t::template advance<0, false, char>(data, state);
        }
    }
};

/**
 * @brief builds a k-mer filter
 * @param argc the number of command-line arguments
 * @param argv the command-line arguments
 */
void build_filter(int argc, char** argv)
{
    uint64_t k = default_filter_k;
    double bits = default_filter_bits;
    uint64_t hashes = default_filter_hashes;
    uint64_t threads = omp_get_max_threads();
    int i = first_command_arg;

    while (i < argc && argv[i][0] == '-') {
        std::string arg = argv[i++];
        if (i >= argc) help("missing value after " + arg);
        if (arg == "-k") k = std::stoull(argv[i++]);
        else if (arg == "-b") { if (!parse_double(argv[i++], bits)) help("-b expects a number"); }
        else if (arg == "-h") hashes = std::stoull(argv[i++]);
        else if (arg == "-p") threads = std::stoull(argv[i++]);
        else help("unrecognized '" + arg + "' option");
    }

    if (i + 2 > argc) help("expected <filter_file> and <fasta_file>");
    std::string out_path = argv[i++];
    std::vector<std::string> files(argv + i, argv + argc);
    auto begin = now();
    kmer_filter filter(files, k, bits, hashes, threads);
    uint64_t time = time_diff_ns(begin, now());
    std::ofstream out(out_path);
    filter.serialize(out);
    std::cout << "k = " << k << ", hashes = " << hashes << ", bits per k-mer = " << bits << std::endl
              << "distinct k-mers (estimated): " << filter.num_kmers() << std::endl
              << "filter size: " << format_size(filter.size_in_bytes()) << std::endl
              << "expected false-positive rate: " << filter.expected_fp_rate() << std::endl
              << "build time: " << format_time(time) << std::endl;
}

/**
 * @brief breaks the reads into fragments and reports how many bases the fragments contain
 */
void scan()
{
    std::vector<read_t> reads = read_fasta(reads_path);
    kmer_filter filter;
    std::ifstream in(filter_path);
    filter.load(in);
    kmer_filter::fragmenter fragmenter(filter);
    uint64_t num_bases = 0;
    uint64_t kept_bases = 0;
    uint64_t num_fragments = 0;
    auto begin = now();

    for (const read_t& read : reads) {
        num_bases += read.seq.size();

        for (const auto& fragment : fragmenter.fragments(read.seq, min_length)) {
            kept_bases += fragment.len;
            num_fragments++;
        }
    }

    uint64_t time = time_diff_ns(begin, now());
    std::cout << "k = " << filter.k() << ", L = " << min_length << ", size = " << format_size(filter.size_in_bytes())
              << ", fragments: " << num_fragments << ", bases in fragments: " << kept_bases << " ("
              << 100.0 * kept_bases / num_bases << " %), k-mers tested: " << fragmenter.num_tests() << " ("
              << 100.0 * fragmenter.num_tests() / num_bases << " %), time: " << double(time) / num_bases << " ns/base" << std::endl;
}

/**
 * @brief loads the index and measures computing the MEMs of the reads from their matching statistics (see
 *        move_r_matching_statistics)
 * @tparam support a support with LCP minima
 */
template <move_r_support support>
void measure()
{
    std::cout << std::setprecision(printed_significant_digits);
    using index_t = move_r<support>;
    index_t index;
    direct_ifstream index_file(index_path);
    load_index_with_progress(index, index_file, "index");
    index_file.close();

    std::vector<read_t> reads = read_fasta(reads_path);
    uint64_t num_bases = 0;
    for (const read_t& read : reads) num_bases += read.seq.size();
    kmer_filter filter;
    kmer_filter::fragmenter fragmenter;
    uint64_t kept_bases = num_bases;
    uint64_t num_fragments = reads.size();
    uint64_t time_scan = 0;

    if (!filter_path.empty()) {
        std::ifstream in(filter_path);
        filter.load(in);
        fragmenter = kmer_filter::fragmenter(filter);
        kept_bases = 0;
        num_fragments = 0;
        auto begin = now();

        for (const read_t& read : reads) {
            for (const auto& fragment : fragmenter.fragments(read.seq, min_length)) {
                kept_bases += fragment.len;
                num_fragments++;
            }
        }

        time_scan = time_diff_ns(begin, now());
    }

    std::vector<mem_t> mems;
    uint64_t num_occurrences = 0;
    uint64_t checksum = 0;
    const uint64_t tests_before = fragmenter.num_tests();

    const move_r_matching_statistics<index_t> computation(index);
    // the matching statistics of the current sequence (or chunk) and one occurrence of each match
    no_init_vector<uint64_t> ms, occ;
    // the MEMs of the current sequence with their suffix array intervals (-occ)
    std::vector<typename move_r_matching_statistics<index_t>::mem_interval_t> mem_intervals;

    /* computes the matching statistics of a sequence, or of the sequences of a chunk (batch: their offsets and the number
       of sequences processed alternately), and, if the index supports locate, one occurrence of each match (without
       -occ) */
    auto compute_ms = [&](const auto& input, auto&... batch) {
        if constexpr (index_t::supports_locate) {
            if (!count_occurrences) {
                computation.compute(input, ms, occ, batch...);
                return;
            }
        }

        computation.compute(input, ms, batch...);
    };

    // calls report(position, length, number of occurrences) for each MEM of a sequence with the matching statistics
    // sequence_ms
    auto report_mems = [&](const auto& sequence, const uint64_t* sequence_ms, auto report) {
        if (!count_occurrences) {
            computation.for_each_mem(sequence_ms, sequence.size(), min_length,
                [&](uint64_t pos, uint64_t len) { report(pos, len, 0); });
            return;
        }

        computation.mem_intervals(sequence, sequence_ms, min_length, 1, mem_intervals);
        for (const auto& mem : mem_intervals) report(mem.position, mem.length, mem.e - mem.b + 1);
    };

    auto begin = now();

    // records a MEM of length len starting at position pos of the read
    auto record_mem = [&](const read_t& read, uint64_t pos, uint64_t len, uint64_t occ) {
        uint64_t read_pos = read.offset + pos;
        num_occurrences += occ;
        mems.push_back({read.id, read_pos, len, occ});
        checksum += hash_64(hash_64(hash_64(read.id) ^ read_pos) ^ ((len << 40) ^ occ));
    };

    // with -batch, the reads (or fragments, with -filter) are processed alternately in chunks
    std::vector<std::string_view> chunk;
    // the origins of the sequences of the chunk: [0..chunk.size()-1] (read, starting position in the read) of chunk[j]
    std::vector<std::tuple<const read_t*, uint64_t>> origins;
    uint64_t chunk_symbols = 0;
    no_init_vector<uint64_t> offsets; // [0..chunk.size()] the offsets of the sequences of the chunk in ms

    auto process_chunk = [&]() {
        compute_ms(chunk, offsets, num_interleaved);

        for (uint64_t j = 0; j < chunk.size(); j++) {
            const auto [read, offset] = origins[j];
            report_mems(chunk[j], ms.data() + offsets[j],
                [&](uint64_t pos, uint64_t len, uint64_t occ) { record_mem(*read, offset + pos, len, occ); });
        }

        chunk.clear();
        origins.clear();
        chunk_symbols = 0;
    };

    auto add_to_chunk = [&](const read_t& read, uint64_t pos, uint64_t len) {
        chunk.emplace_back(std::string_view(read.seq).substr(pos, len));
        origins.emplace_back(&read, pos);
        chunk_symbols += len;
        if (chunk_symbols >= min_chunk_symbols) process_chunk();
    };

    // searches a sequence (a read or one of its fragments)
    auto search = [&](const auto& sequence, auto report) {
        compute_ms(sequence);
        report_mems(sequence, ms.data(), report);
    };

    for (const read_t& read : reads) {
        auto report = [&](uint64_t pos, uint64_t len, uint64_t occ) { record_mem(read, pos, len, occ); };

        if (filter_path.empty()) {
            if (num_interleaved > 1) add_to_chunk(read, 0, read.seq.size());
            else search(read.seq, report);
        } else if (num_interleaved > 1) {
            for (const auto& fragment : fragmenter.fragments(read.seq, min_length)) add_to_chunk(read, fragment.pos, fragment.len);
        } else {
            search_fragments(fragmenter, read.seq, min_length, search, report);
        }
    }

    if (!chunk.empty()) process_chunk();

    const uint64_t time_query = time_diff_ns(begin, now());
    const uint64_t tests = fragmenter.num_tests() - tests_before;
    const uint64_t num_mems = mems.size();
    const uint64_t mem_bases = covered_bases(mems);
    const std::string mode = !filter_path.empty() ? "filter" : fragments_input ? "fragments" : "full";
    operations_t ops;

    if (count_ops) {
        const operation_counter<index_t> counter(index);

        for (const read_t& read : reads) {
            if (filter_path.empty()) {
                counter.count(read.seq, ops);
            } else {
                for (const auto& fragment : fragmenter.fragments(read.seq, min_length))
                    counter.count(std::string_view(read.seq).substr(fragment.pos, fragment.len), ops);
            }
        }

        std::cout << "LF steps: " << ops.lf_steps << ", repositions: " << ops.repositions
                  << ", symbols that do not occur in the text: " << ops.absent_symbols << std::endl;
    }

    std::cout << "mode: " << mode << std::endl
              << "sequences: " << reads.size() << ", bases: " << num_bases << std::endl
              << "minimum MEM length: " << min_length << ", in flight: " << std::max<uint64_t>(num_interleaved, 1) << std::endl;

    if (!filter_path.empty()) {
        std::cout << "filter: k = " << filter.k() << ", hashes = " << filter.num_hashes()
                  << ", size = " << format_size(filter.size_in_bytes())
                  << ", expected false-positive rate = " << filter.expected_fp_rate() << std::endl
                  << "fragments: " << num_fragments << ", bases in fragments: " << kept_bases
                  << " (" << 100.0 * kept_bases / num_bases << " %)" << std::endl
                  << "k-mers tested: " << tests << " (" << 100.0 * tests / num_bases << " % of the bases)" << std::endl
                  << "breaking time: " << format_time(time_scan) << " ("
                  << double(time_scan) / num_bases << " ns/base)" << std::endl;
    }

    std::cout << "MEMs: " << num_mems;
    if (count_occurrences) std::cout << ", occurrences: " << num_occurrences;
    std::cout << ", bases in MEMs: " << mem_bases << " (" << 100.0 * mem_bases / num_bases << " %)" << std::endl
              << "query time: " << format_time(time_query) << " ("
              << double(time_query) / num_bases << " ns/base)" << std::endl
              << "checksum: " << checksum << std::endl;

    std::vector<uint64_t> lengths = {min_length};

    if (filter_path.empty() && !fragments_input)
        for (uint64_t length : also_lengths) if (length > min_length) lengths.push_back(length);

    for (uint64_t length : lengths) {
        if (!measurement_file.is_open()) break;
        const mem_stats_t stats = mem_stats(mems, length);
        if (length == min_length && stats.checksum != checksum) std::cout << "error: checksum mismatch" << std::endl;
        std::cout << "L = " << length << ": SMEMs: " << stats.num_smems;
        if (count_occurrences) std::cout << ", occurrences: " << stats.smem_occurrences;
        std::cout << std::endl;
        result_line line(measurement_file);
        line("algo", "move_r_mems_" + std::string(move_r_support_name(support)) + "_" + mode + (count_occurrences ? "_occ" : ""))
            ("text", text_name)
            ("reads", reads_name)
            ("n", index.input_size())
            ("in_flight", std::max<uint64_t>(num_interleaved, 1))
            ("min_length", length)
            ("k", filter.k())
            ("hashes", filter.num_hashes())
            ("filter_bytes", filter.size_in_bytes())
            ("num_sequences", reads.size())
            ("num_bases", num_bases)
            ("num_fragments", num_fragments)
            ("kept_bases", kept_bases)
            ("kmer_tests", tests)
            ("num_mems", stats.num_mems)
            ("num_occurrences", stats.num_occurrences)
            ("mem_bases", stats.mem_bases)
            ("time_scan_ns", time_scan)
            ("time_ns", time_query)
            ("lf_steps", ops.lf_steps)
            ("repositions", ops.repositions)
            ("absent_symbols", ops.absent_symbols)
            ("num_smems", stats.num_smems)
            ("smem_occurrences", stats.smem_occurrences)
            ("checksum", stats.checksum);
    }
}

/**
 * @brief prints the sum of the matching statistics of the reads and the query time, writes the matching statistics
 *        (-o) and appends a RESULT line (-m)
 * @param reads the reads
 * @param ms ms[r] = the matching statistics of the r-th read
 * @param num_bases the number of bases of the reads
 * @param time_query the time computing the matching statistics took in nanoseconds
 * @param n the length of the text
 * @param algo the name of the algorithm in the RESULT line
 */
void report_ms(const std::vector<read_t>& reads, const std::vector<no_init_vector<uint64_t>>& ms, uint64_t num_bases,
    uint64_t time_query, uint64_t n, const std::string& algo)
{
    uint64_t sum = 0;
    for (const auto& values : ms) for (uint64_t value : values) sum += value;

    if (!output_path.empty()) {
        std::ofstream out(output_path);

        for (uint64_t r = 0; r < reads.size(); r++) {
            out << 'r' << reads[r].id << '\t';
            for (uint64_t j = 0; j < ms[r].size(); j++) out << (j == 0 ? "" : " ") << ms[r][j];
            out << '\n';
        }
    }

    std::cout << "sequences: " << reads.size() << ", bases: " << num_bases << ", in flight: " << std::max<uint64_t>(num_interleaved, 1) << std::endl
              << "sum of the matching statistics: " << sum << std::endl
              << "query time: " << format_time(time_query) << " (" << double(time_query) / num_bases << " ns/base)" << std::endl;

    if (measurement_file.is_open()) {
        result_line line(measurement_file);
        line("algo", algo)
            ("text", text_name)
            ("reads", reads_name)
            ("n", n)
            ("in_flight", std::max<uint64_t>(num_interleaved, 1))
            ("num_sequences", reads.size())
            ("num_bases", num_bases)
            ("time_ns", time_query)
            ("sum", sum);
    }
}

/**
 * @brief checks that occ[r][i] is an occurrence of the match of length ms[r][i] at position i of the r-th read
 * @param seqs the reads
 * @param ms the matching statistics of the reads
 * @param occ the occurrences of the matches
 */
void check_occurrences(const std::vector<std::string_view>& seqs, const std::vector<no_init_vector<uint64_t>>& ms,
    const std::vector<no_init_vector<uint64_t>>& occ)
{
    std::ifstream in(check_path, std::ios::binary);
    if (!in.good()) help("could not read <text_file>");
    std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    uint64_t checked = 0, wrong = 0;

    for (uint64_t r = 0; r < seqs.size(); r++) {
        for (uint64_t i = 0; i < ms[r].size(); i++) {
            if (ms[r][i] == 0) continue;
            checked++;
            const bool fits = occ[r][i] + ms[r][i] <= text.size();
            if (!fits || text.compare(occ[r][i], ms[r][i], seqs[r].substr(i, ms[r][i])) != 0) wrong++;
        }
    }

    std::cout << "occurrences checked: " << checked << ", wrong: " << wrong << std::endl;
}

/**
 * @brief loads the index and measures computing the matching statistics of the reads (see move_r_matching_statistics);
 *        if it supports locate, also one occurrence of each match, which is checked against the text with -c
 * @tparam support a support with LCP minima
 */
template <move_r_support support>
void measure_ms()
{
    using index_t = move_r<support>;
    index_t index;
    direct_ifstream index_file(index_path);
    load_index_with_progress(index, index_file, "index");
    index_file.close();
    index.log_data_structure_sizes();

    std::vector<read_t> reads = read_fasta(reads_path);
    std::vector<std::string_view> seqs;
    uint64_t num_bases = 0;

    for (const read_t& read : reads) {
        seqs.push_back(read.seq);
        num_bases += read.seq.size();
    }

    std::vector<no_init_vector<uint64_t>> ms(reads.size());
    std::vector<no_init_vector<uint64_t>> occ(index_t::supports_locate ? reads.size() : 0);
    move_r_matching_statistics<index_t> computation(index);
    auto begin = now();

    // with num_interleaved > 1, the values are computed into one array each (see move_r_matching_statistics::compute)
    // and copied to ms and occ after the time is taken
    no_init_vector<uint64_t> ms_flat, occ_flat, offsets;

    if constexpr (index_t::supports_locate) {
        if (num_interleaved <= 1) {
            for (uint64_t r = 0; r < reads.size(); r++) computation.compute(seqs[r], ms[r], occ[r]);
        } else {
            computation.compute(seqs, ms_flat, occ_flat, offsets, num_interleaved);
        }
    } else {
        if (num_interleaved <= 1) {
            for (uint64_t r = 0; r < reads.size(); r++) computation.compute(seqs[r], ms[r]);
        } else {
            computation.compute(seqs, ms_flat, offsets, num_interleaved);
        }
    }

    const uint64_t time_query = time_diff_ns(begin, now());

    if (num_interleaved > 1) {
        for (uint64_t r = 0; r < reads.size(); r++) {
            ms[r].assign(ms_flat.begin() + offsets[r], ms_flat.begin() + offsets[r + 1]);
            if (!occ_flat.empty()) occ[r].assign(occ_flat.begin() + offsets[r], occ_flat.begin() + offsets[r + 1]);
        }
    }

    report_ms(reads, ms, num_bases, time_query, index.input_size(),
        std::string("move_r_matching_statistics_") + std::string(move_r_support_name(support)));
    if constexpr (index_t::supports_locate) if (!check_path.empty()) check_occurrences(seqs, ms, occ);
}

/**
 * @brief program entry point
 * @param argc the number of command-line arguments
 * @param argv the command-line arguments
 * @return the exit code
 */
int main(int argc, char** argv)
{
    if (argc < 2) help();
    std::string command = argv[1];

    if (command == "build-filter") {
        build_filter(argc, argv);
        return 0;
    }

    if (command != "query" && command != "scan" && command != "ms") help("unknown command '" + command + "'");
    int i = first_command_arg;

    while (i < argc && argv[i][0] == '-') {
        std::string arg = argv[i++];

        if (arg == "-l") {
            if (i >= argc) help("missing value after -l");
            min_length = std::stoull(argv[i++]);
        } else if (arg == "-filter") {
            if (i >= argc) help("missing file after -filter");
            filter_path = argv[i++];
        } else if (arg == "-o") {
            if (i >= argc) help("missing file after -o");
            output_path = argv[i++];
        } else if (arg == "-c") {
            if (i >= argc) help("missing file after -c");
            check_path = argv[i++];
        } else if (arg == "-batch") {
            if (i >= argc) help("missing value after -batch");
            num_interleaved = std::stoull(argv[i++]);
        } else if (arg == "-also-l") {
            if (i >= argc) help("missing value after -also-l");
            std::string list = argv[i++];
            uint64_t start = 0;

            while (start < list.size()) {
                uint64_t end = std::min(list.find(',', start), list.size());
                also_lengths.push_back(std::stoull(list.substr(start, end - start)));
                start = end + 1;
            }
        } else if (arg == "-occ") {
            count_occurrences = true;
        } else if (arg == "-ops") {
            count_ops = true;
        } else if (arg == "-m") {
            if (i + 2 >= argc) help("missing file and names after -m");
            if (!open_measurement_file(measurement_file, argv[i++])) help("could not open nor create <m_file>");
            text_name = argv[i++];
            reads_name = argv[i++];
        } else {
            help("unrecognized '" + arg + "' option");
        }
    }

    if (min_length == 0 && command != "ms") help("missing -l");

    if (command == "scan") {
        if (filter_path.empty() || i + 1 != argc) help("scan expects -filter and <reads_file>");
        reads_path = argv[i];
        scan();
        return 0;
    }

    if (i + 2 != argc) help("expected <index_file> and <reads_file>");
    index_path = argv[i++];
    reads_path = argv[i++];

    direct_ifstream index_file(index_path);
    if (!index_file.good()) help("could not read <index_file>");
    const move_r_support support = move_r<>::peek_support(index_file);
    index_file.close();

    auto run = [&]<move_r_support index_support>() {
        if (command == "ms") measure_ms<index_support>();
        else measure<index_support>();
    };

    const bool known = move_r_support_info_of(support).lcp_minima
        && dispatch_move_r_index(support, [&]<move_r_support supp>() {
            if constexpr (move_r<supp>::has_lcp_minima) run.template operator()<supp>();
        });

    if (!known) help("<index_file> is not a move-r index built with a support ending in -lcp");
    return 0;
}
