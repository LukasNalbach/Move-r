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
 * @file kmer_filter.hpp
 * @brief a Bloom filter over the k-mers of FASTA files, and the search for MEMs in the fragments of patterns whose
 *        k-mers it contains
 */

#ifndef MOVE_R_MOVE_R_MEMS_KMER_FILTER_HPP
#define MOVE_R_MOVE_R_MEMS_KMER_FILTER_HPP

#include <array>
#include <bit>
#include <cstdint>
#include <istream>
#include <misc/fasta.hpp>
#include <misc/utils.hpp>
#include <misc/hash.hpp>
#include <misc/memory.hpp>
#include <misc/files.hpp>
#include <misc/input_reader.hpp>
#include <omp.h>
#include <ostream>
#include <span>
#include <string>
#include <vector>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <stdexcept>

/**
 * @brief a Bloom filter over the k-mers (1 <= k <= 64) of FASTA files: a k-mer is inserted iff it lies inside one
 *        sequence and contains only A, C, G and T (in either case); all bits of a k-mer lie in one 64-bit word
 */
class kmer_filter {
public:
    // ############################# TYPES #############################

    using kmer_t = uint128_t; // a k-mer, 2 bits per symbol, the last symbol in the lowest bits

    // a substring of a pattern
    struct fragment_t {
        uint64_t pos; // starting position in the pattern
        uint64_t len; // length
    };

    class fragmenter;

protected:
    // ############################# CONSTANTS #############################

    // for each k-mer, num_hashes bits of a 64-bit word are set; each bit is chosen by a field of field_bits bits of the
    // hash of the k-mer
    static constexpr uint64_t word_bits = 8 * sizeof(uint64_t);
    static constexpr uint64_t field_bits = std::countr_zero(word_bits);
    static constexpr uint64_t max_num_hashes = word_bits / field_bits;

    // ############################# DATA MEMBERS #############################

    uint64_t _k = 0; // k-mer length
    uint64_t _num_hashes = 0; // number of bits set per k-mer
    uint64_t _num_kmers = 0; // estimated number of distinct k-mers
    /* the bits of the filter: [0..num_words-1]; for a k-mer with hash h, the bits bit_mask(h) of word
       floor(h * num_words / 2^64) are set */
    no_init_vector<uint64_t> _words;

    // ############################# INTERNAL METHODS #############################

    /**
     * @brief calls fnc(thread, kmer) for every k-mer of a FASTA file; a k-mer may be reported more than once
     * @param file the FASTA file
     * @param num_threads the number of threads
     * @param fnc the function
     */
    template <typename fnc_t>
    void for_each_kmer(const std::string& file, uint64_t num_threads, fnc_t fnc) const
    {
        const uint64_t size = input_file_size(file);
        const kmer_t kmer_mask = _k == 64 ? ~kmer_t(0) : (kmer_t(1) << (2 * _k)) - 1;
        constexpr uint64_t read_block_size = huge_page_bytes; // number of bytes read at once (one O_DIRECT read)

        // the chunk of thread t starts at the first line start at or after t * size / num_threads
        std::vector<uint64_t> starts(num_threads + 1, size);
        starts[0] = 0;

        {
            input_reader reader(file);

            for (uint64_t t = 1; t < num_threads; t++) {
                uint64_t pos = std::max(starts[t - 1], t * size / num_threads);
                while (pos < size && pos != 0 && reader[pos - 1] != '\n') pos++;
                starts[t] = pos;
            }
        }

        #pragma omp parallel for num_threads(num_threads) schedule(static, 1)
        for (uint64_t t = 0; t < num_threads; t++) {
            if (starts[t] >= starts[t + 1]) continue;
            input_reader reader(file);
            kmer_t kmer = 0;
            uint64_t len = 0; // number of symbols of A, C, G and T in a row that end at the current byte
            uint64_t num_after_chunk = 0; // number of symbols read after the end of the chunk
            bool at_line_start = true;
            bool in_header = false;
            bool in_sequence = t != 0; // a header has been read (only the first chunk starts before one)
            uint64_t pos = starts[t];

            while (pos < size) {
                const uint64_t end = std::min(size, pos + read_block_size);
                const uint8_t* data = reader.read(pos, end);
                bool done = false;

                for (uint64_t i = 0; i < end - pos; i++) {
                    const uint8_t byte = data[i];

                    if (byte == '\n') {
                        at_line_start = true;
                        in_header = false;
                        continue;
                    }

                    if (pos + i >= starts[t + 1] && (len == 0 || num_after_chunk + 1 >= _k)) {
                        done = true;
                        break;
                    }

                    if (at_line_start && byte == '>') {
                        in_header = true;
                        in_sequence = true;
                    }

                    at_line_start = false;
                    if (in_header || !in_sequence) { len = 0; continue; }
                    const uint8_t c = dna_base_codes[byte];

                    if (c > 3) {
                        len = 0;
                        continue;
                    }

                    kmer = ((kmer << 2) | c) & kmer_mask;
                    len++;
                    if (pos + i >= starts[t + 1]) num_after_chunk++;
                    if (len >= _k) fnc(t, kmer);
                }

                if (done) break;
                pos = end;
            }
        }
    }

    // returns the estimated number of distinct k-mers of FASTA files (HyperLogLog with 2^log2_registers registers)
    uint64_t estimate_num_kmers(const std::vector<std::string>& files, uint64_t num_threads,
        uint64_t log2_registers) const
    {
        const uint64_t num_registers = uint64_t{1} << log2_registers;
        std::vector<std::vector<uint8_t>> registers(num_threads, std::vector<uint8_t>(num_registers, 0));

        for (const std::string& file : files) {
            for_each_kmer(file, num_threads, [&](uint64_t t, kmer_t kmer) {
                uint64_t h = hash(kmer);
                uint8_t& reg = registers[t][h >> (word_bits - log2_registers)];
                uint8_t rank = uint8_t(std::countl_zero((h << log2_registers) | (uint64_t{1} << (log2_registers - 1))) + 1);
                if (rank > reg) reg = rank;
            });
        }

        double sum = 0;
        uint64_t zeros = 0;

        for (uint64_t j = 0; j < num_registers; j++) {
            uint8_t reg = 0;
            for (uint64_t t = 0; t < num_threads; t++) reg = std::max(reg, registers[t][j]);
            sum += std::ldexp(1.0, -int(reg));
            if (reg == 0) zeros++;
        }

        // HyperLogLog (Flajolet et al.): the bias correction alpha_m = 0.7213 / (1 + 1.079 / m), and linear counting
        // below 5m/2
        const double m = double(num_registers);
        double estimate = (0.7213 / (1 + 1.079 / m)) * m * m / sum;
        if (estimate < 2.5 * m && zeros != 0) estimate = m * std::log(m / double(zeros));
        return std::max<uint64_t>(1, uint64_t(estimate));
    }

public:
    // ############################# CONSTRUCTORS #############################

    kmer_filter() = default;

    /**
     * @brief builds the filter of the k-mers of FASTA files
     * @param files the FASTA files
     * @param k the k-mer length (1 <= k <= 64)
     * @param bits_per_kmer the size of the filter in bits per distinct k-mer
     * @param num_hashes the number of bits set per k-mer (1 <= num_hashes <= max_num_hashes)
     * @param num_threads the number of threads
     * @param log2_hll_registers log2 of the number of HyperLogLog registers with which the number of distinct k-mers is
     *        estimated
     */
    kmer_filter(
        const std::vector<std::string>& files, uint64_t k, double bits_per_kmer,
        uint64_t num_hashes, uint64_t num_threads, uint64_t log2_hll_registers = 16)
        : _k(k), _num_hashes(num_hashes)
    {
        if (k == 0 || k > 64) throw std::invalid_argument("k must be in [1, 64]");
        if (num_hashes == 0 || num_hashes > max_num_hashes)
            throw std::invalid_argument("num_hashes must be in [1, " + std::to_string(max_num_hashes) + "]");
        num_threads = std::max<uint64_t>(1, num_threads);

        _num_kmers = estimate_num_kmers(files, num_threads, log2_hll_registers);
        uint64_t num_words = std::max<uint64_t>(1, uint64_t(std::ceil(double(_num_kmers) * bits_per_kmer / 64)));
        resize_no_init(_words, num_words);

        #pragma omp parallel for num_threads(num_threads)
        for (uint64_t i = 0; i < num_words; i++) _words[i] = 0;

        for (const std::string& file : files) {
            for_each_kmer(file, num_threads, [&](uint64_t, kmer_t kmer) {
                uint64_t h = hash(kmer);
                uint64_t m = bit_mask(h);
                uint64_t* w = const_cast<uint64_t*>(word(h));
                if ((__atomic_load_n(w, __ATOMIC_RELAXED) & m) != m) __atomic_fetch_or(w, m, __ATOMIC_RELAXED);
            });
        }
    }

    // ############################# MISC PUBLIC METHODS #############################

    // returns the k-mer length
    inline uint64_t k() const { return _k; }

    // returns the number of bits set per k-mer
    inline uint64_t num_hashes() const { return _num_hashes; }

    // returns the estimated number of distinct k-mers inserted
    inline uint64_t num_kmers() const { return _num_kmers; }

    // returns the size of the filter in bytes
    inline uint64_t size_in_bytes() const { return _words.size() * sizeof(uint64_t); }

    // returns the false-positive rate expected for a k-mer that was not inserted
    double expected_fp_rate() const
    {
        // the number of k-mers in a word is Poisson distributed
        const double lambda = double(_num_kmers) / double(_words.size());
        double p = std::exp(-lambda);
        double rate = 0;

        // the terms decrease after x = lambda; the summation stops at the first such term that does not change the sum
        for (uint64_t x = 0;; x++) {
            const double term = p * std::pow(1 - std::pow(1 - 1.0 / word_bits, double(_num_hashes * x)), double(_num_hashes));
            if (double(x) > lambda && rate + term == rate) break;
            rate += term;
            p *= lambda / double(x + 1);
        }

        return rate;
    }

    // ############################# QUERY METHODS #############################

    // returns the 2-bit code of a byte (A, C, G and T in either case), or 4 for every other byte (see dna_base_codes)
    static inline uint8_t code(uint8_t byte) { return dna_base_codes[byte]; }

    // returns the hash of a k-mer
    inline uint64_t hash(kmer_t kmer) const
    {
        return hash_64(uint64_t(kmer) ^ hash_64(uint64_t(kmer >> 64) ^ _k));
    }

    // returns the word that contains the bits of a k-mer with the hash h
    inline const uint64_t* word(uint64_t h) const
    {
        return _words.data() + uint64_t((uint128_t(h) * _words.size()) >> 64);
    }

    // returns the bits of a k-mer with the hash h in its word
    inline uint64_t bit_mask(uint64_t h) const
    {
        // the bits are num_hashes fields of h times the 64-bit golden ratio, from the highest field down
        uint64_t g = h * golden_ratio_64;
        uint64_t m = 0;

        for (uint64_t i = 0; i < _num_hashes; i++)
            m |= uint64_t{1} << ((g >> (word_bits - field_bits * (i + 1))) & (word_bits - 1));

        return m;
    }

    // returns whether the filter may contain the k-mer with the hash h
    inline bool contains_hash(uint64_t h) const
    {
        uint64_t m = bit_mask(h);
        return (*word(h) & m) == m;
    }

    // returns whether the filter may contain a k-mer
    inline bool contains(kmer_t kmer) const { return contains_hash(hash(kmer)); }

    // ############################# SERIALIZATION METHODS #############################

    /**
     * @brief writes the filter to an output stream
     * @param out the output stream
     */
    void serialize(std::ostream& out) const
    {
        uint64_t num_words = _words.size();
        out.write((const char*) &_k, sizeof(uint64_t));
        out.write((const char*) &_num_hashes, sizeof(uint64_t));
        out.write((const char*) &_num_kmers, sizeof(uint64_t));
        out.write((const char*) &num_words, sizeof(uint64_t));
        out.write((const char*) _words.data(), std::streamsize(num_words * sizeof(uint64_t)));
    }

    /**
     * @brief reads a filter written by serialize
     * @param in the input stream
     */
    void load(std::istream& in)
    {
        uint64_t num_words = 0;
        in.read((char*) &_k, sizeof(uint64_t));
        in.read((char*) &_num_hashes, sizeof(uint64_t));
        in.read((char*) &_num_kmers, sizeof(uint64_t));
        in.read((char*) &num_words, sizeof(uint64_t));
        resize_no_init(_words, num_words);
        in.read((char*) _words.data(), std::streamsize(num_words * sizeof(uint64_t)));
        if (!in.good()) throw std::runtime_error("the k-mer filter is truncated");
    }
};

/**
 * @brief breaks patterns into fragments with a kmer_filter: a fragment is a maximal substring of length at least
 *        min_length (>= k) in which the filter contains every k-mer. Every MEM of length at least min_length lies
 *        in a fragment and is a MEM of the fragment.
 *
 * The k-mers at the multiples of min_length - k + 1 are tested first; the k-mers between two of them are tested
 * only if the filter contains one of the two.
 */
class kmer_filter::fragmenter {
protected:
    static constexpr uint64_t prefetch_distance = 16; // number of tests whose words are prefetched in advance

    // the states of the k-mer at a position
    static constexpr uint8_t absent_or_untested = 0; // not in the filter, or not tested
    static constexpr uint8_t present = 1; // in the filter
    static constexpr uint8_t invalid_kmer = 2; // contains a byte other than A, C, G and T

    const kmer_filter* _filter = nullptr; // the filter
    no_init_vector<kmer_t> _kmers; // [0..m-k] the k-mer starting at position j of the pattern
    no_init_vector<uint8_t> _kmer_state; // [0..m-k] the state of _kmers[j]
    std::vector<uint32_t> _positions_to_test; // the positions of the k-mers to test next, in increasing order
    std::vector<fragment_t> _fragments; // the fragments of the last pattern, in increasing order of their positions
    uint64_t _num_tested = 0; // number of k-mers tested so far

    // tests the k-mers at the positions in _positions_to_test
    void test_positions()
    {
        const uint64_t n = _positions_to_test.size();
        std::array<uint64_t, prefetch_distance> hashes;

        for (uint64_t i = 0; i < std::min(prefetch_distance, n); i++) {
            hashes[i] = _filter->hash(_kmers[_positions_to_test[i]]);
            __builtin_prefetch(_filter->word(hashes[i]));
        }

        for (uint64_t i = 0; i < n; i++) {
            const uint64_t h = hashes[i % prefetch_distance];

            if (i + prefetch_distance < n) {
                const uint64_t h_next = _filter->hash(_kmers[_positions_to_test[i + prefetch_distance]]);
                hashes[i % prefetch_distance] = h_next;
                __builtin_prefetch(_filter->word(h_next));
            }

            _kmer_state[_positions_to_test[i]] = _filter->contains_hash(h) ? present : absent_or_untested;
        }

        _num_tested += n;
    }

public:
    fragmenter() = default;

    // constructs a fragmenter for a filter
    fragmenter(const kmer_filter& filter) : _filter(&filter) {}

    /**
     * @brief computes the fragments of a pattern
     * @tparam pattern_t container type of the pattern
     * @param pattern the pattern
     * @param min_length the minimum length of a MEM (>= k)
     * @return the fragments, in ascending order of their starting positions (valid until the next call)
     */
    template <typename pattern_t>
    const std::vector<fragment_t>& fragments(const pattern_t& pattern, uint64_t min_length)
    {
        const uint64_t k = _filter->k();
        const uint64_t m = pattern.size();
        if (min_length < k) throw std::invalid_argument("min_length must not be smaller than k");
        _fragments.clear();
        if (m < min_length) return _fragments;

        const uint64_t num_pos = m - k + 1;
        const uint64_t step = min_length - k + 1; // every run of step k-mers in the filter contains a multiple of step
        const kmer_t kmer_mask = k == 64 ? ~kmer_t(0) : (kmer_t(1) << (2 * k)) - 1;
        resize_no_init(_kmers, num_pos);
        resize_no_init(_kmer_state, num_pos);
        kmer_t kmer = 0;
        uint64_t len = 0;

        // the k-mers of the pattern and whether they consist of A, C, G and T
        for (uint64_t i = 0; i < m; i++) {
            const uint8_t c = dna_base_codes[uint8_t(pattern[i])];

            if (c > 3) {
                len = 0;
            } else {
                kmer = ((kmer << 2) | c) & kmer_mask;
                len++;
            }

            if (i + 1 >= k) {
                _kmers[i + 1 - k] = kmer;
                _kmer_state[i + 1 - k] = len >= k ? absent_or_untested : invalid_kmer;
            }
        }

        // test the k-mers at the multiples of step
        _positions_to_test.clear();

        for (uint64_t j = 0; j < num_pos; j += step)
            if (_kmer_state[j] == absent_or_untested) _positions_to_test.push_back(uint32_t(j));

        test_positions();
        _positions_to_test.clear();

        // test the k-mers between two multiples of step if the filter contains the k-mer at one of them
        for (uint64_t a = 0; a < num_pos; a += step) {
            const uint64_t next = a + step;
            if (_kmer_state[a] != present && (next >= num_pos || _kmer_state[next] != present)) continue;

            for (uint64_t j = a + 1; j < std::min(next, num_pos); j++)
                if (_kmer_state[j] == absent_or_untested) _positions_to_test.push_back(uint32_t(j));
        }

        test_positions();

        // the fragments are the runs of at least step k-mers in the filter
        uint64_t j = 0;

        while (j < num_pos) {

            if (_kmer_state[j] != present) {
                j++;
                continue;
            }

            const uint64_t first = j;
            while (j < num_pos && _kmer_state[j] == present) j++;
            if (j - first >= step) _fragments.push_back({first, j - first + k - 1});
        }

        return _fragments;
    }

    // returns the number of k-mers tested so far
    inline uint64_t num_tests() const { return _num_tested; }

    // returns the filter
    inline const kmer_filter& filter() const { return *_filter; }
};

/**
 * @brief searches only the fragments of a pattern (see kmer_filter::fragmenter) with a search for the MEMs of a pattern
 * @tparam pattern_t container type of the pattern
 * @tparam search_t type of search
 * @tparam report_t type of the report function
 * @param fragmenter a fragmenter of a filter over the k-mers of the indexed text (k <= min_length)
 * @param pattern the query pattern
 * @param min_length minimum length of a reported MEM
 * @param search called as search(fragment, report_in_fragment) for each fragment (a std::span); it calls
 *        report_in_fragment(position, length, match...) for each MEM of the fragment
 * @param report called as report(position in the pattern, length, match...) for each MEM
 */
template <typename pattern_t, typename search_t, typename report_t>
void search_fragments(kmer_filter::fragmenter& fragmenter, const pattern_t& pattern, uint64_t min_length,
    search_t search, report_t report)
{
    for (const auto& fragment : fragmenter.fragments(pattern, min_length)) {
        std::span<const typename pattern_t::value_type> part(pattern.data() + fragment.pos, fragment.len);

        search(part, [&](uint64_t position, uint64_t length, auto&&... match) {
            report(fragment.pos + position, length, match...);
        });
    }
}

#endif // MOVE_R_MOVE_R_MEMS_KMER_FILTER_HPP
