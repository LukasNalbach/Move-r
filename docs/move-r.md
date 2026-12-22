# Move-r in C++

`move_r<support>` (header `move_r/move_r.hpp`) is the uni-directional index of a text T: it counts and locates the
occurrences of a pattern, gives access to the BWT and, depending on the support, to the suffix array, and reconstructs
T. Link your target with `move_r` (see the [main README](../README.md#c-usage)).

Every block below is a complete program. A comment `// -> x` at the end of a line or on the line above a statement
shows the line the statement prints, `// ~> x` an output that depends on the build (e.g. a size). The bi-directional
index is described in [move-rb.md](move-rb.md) and the move data structure in the
[README of move-data-structure](https://github.com/LukasNalbach/move-data-structure#usage-in-c).

## Contents

- [Construction](#construction)
- [Storing and loading](#storing-and-loading)
- [Counting and locating](#counting-and-locating)
- [Incremental search](#incremental-search)
- [Access to the BWT and the suffix array, reverting](#access-to-the-bwt-and-the-suffix-array-reverting)
- [Matching statistics and MEMs](#matching-statistics-and-mems)
- [Documents](#documents)

## Construction

Besides M_LF (the move data structure for LF), the index stores the following, depending on the template parameter
`support`:

| support | queries | size |
| --- | --- | --- |
| `_count` | count | O(r) words |
| `_locate_one` | count, one occurrence per pattern | O(r) words |
| `_locate_move` (default) | count, locate (with M_Phi_inv) | O(r) words |
| `_locate_rlzsa` | count, locate, SA[i] (with an RLZ of the differential suffix array) | O(r) words + the RLZ |

Each support has a variant with the suffix `_lcp` (`_count_lcp`, `_locate_one_lcp`, `_locate_move_lcp`,
`_locate_rlzsa_lcp`), which also stores the minima of the LCP array for matching statistics and MEMs; the locate
variants also locate the matches.

The construction parameters (`move_r_params`) that matter most:

- `mode`: `_suffix_array` (default; the suffix array is built in memory, inputs of at most 2^38 - 1 symbols),
  `_suffix_array_space` (the same, and some data structures are stored on disk while they are not needed) or `_pfp`
  (the run-length encoded BWT is built with prefix-free parsing; less memory for repetitive inputs, up to 2^48 - 2
  symbols);
- `num_threads`: the maximum number of threads (default: all);
- `a`: the balancing parameter (default 8); with a smaller `a`, M_LF is larger and the queries are faster;
- `context_table_share`: the maximum size of the context table as a fraction of the index size (default 0.05; 0: no
  table). The table stores the state of the backward search of every string of one length L that occurs in the text,
  for the largest L that fits; `count`, `locate`, `query().match` and the suffix array intervals of MEMs look up the
  last L symbols of a pattern in it instead of taking L backward search steps from the whole suffix array;
- `reorder_alphabet`: `true` (default): the symbols are mapped by decreasing frequency; `false`: their order is kept
  (then the suffix array is the one of the lexicographic order);
- `input_file`: the file from which the index is built instead of the container passed to the constructor;
- `log`: whether the phases of the construction are printed.

```cpp
#include <move_r/move_r.hpp>

int main()
{
    // from a string, with the default support _locate_move
    move_r<> index("abracadabra");
    std::cout << index.input_size() << std::endl; // -> 11
    std::cout << index.alphabet_size() << std::endl; // -> 5
    std::cout << index.num_bwt_runs() << std::endl; // -> 9
    std::cout << index.balancing_parameter() << std::endl; // -> 8
    std::cout << format_size(index.size_in_bytes()) << std::endl; // ~> 40 KB

    // count support only, built with the prefix-free parsing, at most 2
    // threads, balancing parameter 4
    std::string text;
    for (int i = 0; i < 100; i++)
        text += "number " + std::to_string(i % 10) + ", ";
    move_r<_count> index_count(text,
        { .mode = _pfp, .num_threads = 2, .a = 4 });
    std::cout << index_count.count("number 3") << std::endl; // -> 10

    // from a file (the string passed to the constructor only sets the symbol
    // type, one byte)
    std::ofstream("text.txt") << "abracadabra";
    std::string file = "text.txt";
    move_r<_locate_rlzsa> index_file(file, { .input_file = file });
    std::cout << index_file.count("abra") << std::endl; // -> 2

    // from a vector of integers (an integer alphabet; the symbols are mapped
    // to [1..sigma-1])
    std::vector<int32_t> values = { 7, -3, 1000000, 7, -3, 5 };
    move_r<> index_int(values);
    // -> 2
    std::cout << index_int.count(std::vector<int32_t>{ 7, -3 }) << std::endl;
    std::cout << index_int.byte_alphabet << std::endl; // -> 0
}
```

The starting positions of the input intervals of M_LF are encoded with `ELIAS_FANO` for the supports without LCP
minima and with `CACHE_LINES` for those with LCP minima (see `move_r::mlf_enc`).

## Storing and loading

```cpp
#include <filesystem>
#include <move_r/move_r.hpp>

int main()
{
    move_r<> index("abracadabra");

    // the file name the CLI uses: <base>.move-r-<support suffix>
    std::string file = move_r_index_file_name("abracadabra", _locate_move);
    std::cout << file << std::endl; // -> abracadabra.move-r-locate

    std::ofstream out(file);
    index.serialize(out); // or: index >> out;
    out.close();

    // read the support of a stored index without loading it
    std::ifstream in(file);
    // -> 1
    std::cout << (move_r<>::peek_support(in) == _locate_move) << std::endl;

    move_r<> loaded;
    loaded.load(in); // or: loaded << in;
    in.close();
    std::cout << loaded.count("a") << std::endl; // -> 5

    std::filesystem::remove(file);
}
```

## Counting and locating

`count` and `locate` take the pattern as a string, a `const char*` or any contiguous container of symbols of the
width of the input symbols. The occurrences are reported in the order of the suffix array.

```cpp
#include <move_r/move_r.hpp>

int main()
{
    move_r<> index("abracadabra");

    // number of occurrences
    std::cout << index.count("abra") << std::endl; // -> 2
    std::cout << index.count("abc") << std::endl; // -> 0

    // all occurrences as a vector
    for (auto occ : index.locate("abra")) std::cout << occ << " ";
    std::cout << std::endl; // -> 7 0

    // all occurrences reported as (i, SA[i]), where i is the position in the
    // suffix array
    index.locate(std::string("bra"), [](uint64_t i, uint64_t occ) {
        std::cout << occ << " ";
    });
    std::cout << std::endl; // -> 8 1

    // one occurrence per pattern (_locate_one stores only the suffix array
    // samples at the BWT run boundaries)
    move_r<_locate_one> index_one("abracadabra");
    auto query = index_one.query();
    std::string P = "cad";
    for (auto it = P.rbegin(); it != P.rend(); it++) query.prepend(*it);
    // -> 1 4
    std::cout << query.num_occ() << " " << query.one_occ() << std::endl;
}
```

## Incremental search

`query()` returns a search context that is extended to the left symbol by symbol (backward search).

```cpp
#include <move_r/move_r.hpp>

int main()
{
    move_r<_locate_rlzsa> index(std::vector<int32_t>{ 2, -1, 5, -1, 7, 2, -1 });
    auto query = index.query();

    // prepend returns whether the extended pattern occurs; if not, the context
    // is not changed
    // -> 1 3
    std::cout << query.prepend(-1) << " " << query.num_occ() << std::endl;
    // -> 1 2
    std::cout << query.prepend(2) << " " << query.num_occ() << std::endl;
    // -> 0 2
    std::cout << query.prepend(9) << " " << query.length() << std::endl;

    // suffix array interval [b, e] of the pattern (2, -1)
    auto [b, e] = query.sa_interval();
    std::cout << b << " " << e << std::endl; // -> 4 5

    // the occurrences one by one, then the remaining ones
    // -> 5 1
    std::cout << query.next_occ() << " " << query.num_occ_rem() << std::endl;
    for (auto occ : query.locate()) std::cout << occ << std::endl; // -> 0

    // the longest suffix of (0, 7, 2) that occurs: (7, 2)
    std::vector<int32_t> pattern = { 0, 7, 2 };
    query.reset();
    uint64_t start = pattern.size();
    while (start > 0 && query.prepend(pattern[start - 1])) start--;
    std::cout << start << std::endl; // -> 1
}
```

## Access to the BWT and the suffix array, reverting

The range methods take `retrieve_params`: the range `[l, r]` (all positions if `l > r`, the default) and the number of
threads. With more than one thread, the values are reported in no fixed order. `SA(i)` needs `_locate_rlzsa` or
`_locate_rlzsa_lcp`; it decodes the suffix array from the start of the BWT run containing i. The range methods for the
suffix array need a support that locates all occurrences. The BWT is returned with the terminator as 0
(`BWT(i)` returns it as `TERMINATOR_SYMBOL`). With `reorder_alphabet = false`, the suffixes are sorted
lexicographically. The index stores up to `move_r_params::revert_start_samples` (default 4096) BWT run starts with
their suffix array values; `revert` splits the text at these positions and reverts the pieces with up to the given
number of threads (default: all), each of which reverts `default_revert_strands` pieces alternately (2 with M_LF in
`ELIAS_FANO`, else 1); `revert(report)` reports the symbols from right to left with one thread.
`BWT_range`, `SA_range` and `revert` return a `no_init_vector` (a `std::vector` that is resized without initializing
its elements, header `misc/memory.hpp` of string-utils); `BWT_range<out_t>` and `revert<out_t>` take another
container type.

```cpp
#include <filesystem>
#include <move_r/move_r.hpp>

int main()
{
    move_r<_locate_rlzsa> index("abracadabra", { .reorder_alphabet = false });

    // the BWT, as a vector and symbol by symbol
    for (uint8_t c : index.BWT_range()) std::cout << (c == 0 ? '$' : char(c));
    std::cout << std::endl; // -> ard$rcaaaabb
    index.BWT_range([](uint64_t i, uint64_t c) { std::cout << char(c); },
        { .l = 4, .r = 7, .num_threads = 1 });
    std::cout << std::endl; // -> rcaa
    // -> c 1
    std::cout << char(index.BWT(5)) << " "
              << (index.BWT(3) == TERMINATOR_SYMBOL) << std::endl;

    // the suffix array, as a vector and value by value
    for (auto s : index.SA_range()) std::cout << s << " ";
    std::cout << std::endl; // -> 11 10 7 0 3 5 8 1 4 6 9 2
    index.SA_range([](uint64_t i, uint64_t s) { std::cout << s << " "; },
        { .l = 2, .r = 4, .num_threads = 1 });
    std::cout << std::endl; // -> 7 0 3

    // random access to the suffix array (_locate_rlzsa)
    std::cout << index.SA(3) << std::endl; // -> 0
    index.SA_range(8, 10, [](uint64_t s) { std::cout << s << " "; });
    std::cout << std::endl; // -> 4 6 9

    // the text, as a vector (with 4 threads), from right to left symbol by
    // symbol, and into a file (with 2 threads)
    for (uint8_t c : index.revert(4)) std::cout << char(c);
    std::cout << std::endl; // -> abracadabra
    index.revert([](uint64_t i, uint64_t c) { std::cout << char(c); });
    std::cout << std::endl; // -> arbadacarba
    index.revert(std::string("reverted.txt"), 2);
    // -> 11
    std::cout << std::filesystem::file_size("reverted.txt") << std::endl;

    // the BWT (one byte per symbol) and the suffix array (8 bytes per value)
    // into files
    index.BWT_range(std::string("bwt.bin"));
    index.SA_range(std::string("sa.bin"));
    // -> 12 96
    std::cout << std::filesystem::file_size("bwt.bin") << " "
              << std::filesystem::file_size("sa.bin") << std::endl;
}
```

## Matching statistics and MEMs

With a support with LCP minima, `move_r_matching_statistics` (header
`move_r/mems/matching_statistics.hpp`) computes the matching statistics of a pattern P: `ms[i]` is the length of
the longest prefix of P[i..] that occurs in T. A MEM (maximal exact match) starts at i if `ms[i] >= min_length` and
`i = 0` or `ms[i - 1] <= ms[i]`. With a locate support, it also returns one occurrence of each match. With
`_locate_move_lcp` or `_locate_rlzsa_lcp`, the index also locates all occurrences of a pattern or a match, with the
suffix array samples at the run boundaries stored per input interval of M_LF.

Given the matching statistics of P, `mem_intervals(P, ms.data(), min_length, min_occ, matches)` fills a vector of
`mem_interval_t` in increasing order of the positions in P. Each entry gives the position, the length in symbols
and the inclusive suffix array interval `[b, e]` of a match. A match occurs at least `min_occ` times in the text
and neither extension by one symbol of P occurs that often. The minimum length applies to the maximal matches.
The search performs at most one backward search per end position in P, with up to O(|P|²) backward search steps
in total.

For DNA, only the parts of P that can contain a MEM have to be searched. `kmer_filter` (header
`move_r/mems/kmer_filter.hpp`) is a Bloom filter over the k-mers of FASTA files, and a `kmer_filter::fragmenter`
breaks P into the fragments whose k-mers are all in the filter. `report_mems(fragmenter, P, min_length, report)` and
`locate_mems(fragmenter, P, min_length, report)` search only these fragments. With the filter of the text, they
report the same MEMs as without it, if `min_length >= k` and the text consists of A, C, G and T.

```cpp
#include <move_r/move_r.hpp>
#include <move_r/mems/matching_statistics.hpp>

int main()
{
    std::string P = "cabrac";

    move_r<_count_lcp> index("abracadabra");
    move_r_matching_statistics ms_index(index);
    no_init_vector<uint64_t> ms;
    ms_index.compute(P, ms);
    for (auto l : ms) std::cout << l << " ";
    std::cout << std::endl; // -> 2 5 4 3 2 1

    // the MEMs of length at least 2 as (position in P, length)
    ms_index.report_mems(P, 2, [](uint64_t pos, uint64_t len) {
        std::cout << pos << "," << len << " ";
    });
    std::cout << std::endl; // -> 0,2 1,5

    // several patterns, 2 of them processed alternately
    std::vector<std::string> patterns = { "cab", "dab" };
    std::vector<no_init_vector<uint64_t>> ms_all;
    ms_index.compute(patterns, ms_all, 2);
    std::cout << ms_all[0][0] << " " << ms_all[1][0] << std::endl; // -> 2 3

    // one occurrence of each match
    move_r<_locate_one_lcp> index_occ("abracadabra");
    move_r_matching_statistics ms_occ(index_occ);
    no_init_vector<uint64_t> occ;
    ms_occ.compute(P, ms, occ);
    std::cout << occ[1] << std::endl; // -> 0
    ms_occ.locate_mems(P, 2, [](uint64_t pos, uint64_t len, uint64_t occ) {
        std::cout << pos << "," << len << "," << occ << " "; });
    std::cout << std::endl; // -> 0,2,4 1,5,0
}
```

## Documents

With `move_r_params::documents` (a `document_map`, e.g. one document per FASTA record or per input file), the index
stores the documents of the text (`documents()`, see `data_structures/documents/document_structures.hpp`). There is no
document array: the document of a suffix array position is the document of the text position the suffix array stores
there, so the documents of a pattern are those of its located occurrences (`document_query::list_from`, see
`move_r/documents/documents.hpp`). With a support with LCP minima, the construction also writes the multi-MUMs with
`multi_mums_file`, the strings that occur exactly once in every document and cannot be extended in either direction,
one line `<length>\t<position in document 1>,<position in document 2>,...` each (the minimum length is
`multi_mums_min_length`). With `multi_mums_min_docs = k`, it also writes those that occur exactly once in each of at
least k documents and in no other, with an empty position for each document in which they do not occur. The
multi-MUMs are found from the suffix array, the LCP array and the BWT in suffix array order, which are computed with
M_Phi_inv (with its PLCP values) and M_LF. The supports that do not locate all occurrences (`_count`, `_count_lcp`, `_locate_one`,
`_locate_one_lcp`) store documents only with the multi-MUMs.
