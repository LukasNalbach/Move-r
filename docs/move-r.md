# Move-r in C++

`move_r<support>` (header `move_r/move_r.hpp`) is an index of a text T. It counts and locates the occurrences of a
pattern, gives access to the BWT and the suffix array of T, and reconstructs T. It can also compute matching statistics
and MEMs and find the documents that contain a pattern.

The [main README](../README.md#c-usage) describes how to link a program with the library. The bi-directional index is
described in [move-rb.md](move-rb.md).

Every code block in this document is a complete program. A comment `// -> x` at the end of a line or above a statement
shows the line that the statement prints. A comment `// ~> x` shows an output that depends on the build, e.g. a size.

## Contents

- [Construction](#construction)
- [Storing and loading](#storing-and-loading)
- [Counting and locating](#counting-and-locating)
- [Incremental search](#incremental-search)
- [Access to the BWT and the suffix array, reverting](#access-to-the-bwt-and-the-suffix-array-reverting)
- [Matching statistics and MEMs](#matching-statistics-and-mems)
- [Documents](#documents)

## Construction

The template parameter `support` selects which queries the index supports. The size of the index depends on the number r
of runs in the BWT:

| support | queries | size |
| --- | --- | --- |
| `_count` | count | O(r) words |
| `_locate_one` | count, one occurrence per pattern | O(r) words |
| `_locate_move` (default) | count, locate | O(r) words |
| `_locate_rlzsa` | count, locate, SA[i] | O(r) words + the RLZ |

The supports differ in how they store the suffix array SA:

- `_locate_move` stores the function that maps each suffix array value to the next one. The move data structure of this
  function is called M_Phi_inv.
- `_locate_rlzsa` stores a relative Lempel-Ziv (RLZ) encoding of the differential suffix array.

Every index also contains M_LF, the move data structure for the backward search. The
[README of move-data-structure](https://github.com/LukasNalbach/move-data-structure#c-usage) describes move data
structures.

Each support has a variant with the suffix `_lcp`, e.g. `_count_lcp` or `_locate_move_lcp`. These variants also store
minima of the LCP array, which are needed for [matching statistics and MEMs](#matching-statistics-and-mems).

The construction parameters (`move_r_params`) that matter most are:

- `mode`: the construction algorithm.
  - `_suffix_array` (default) builds the suffix array in memory. The input can have at most 2^38 - 1 symbols.
  - `_suffix_array_space` does the same, but stores some data structures on disk while they are not needed.
  - `_pfp` builds the run-length encoded BWT with prefix-free parsing. It needs less memory for repetitive inputs, which
    can have up to 2^48 - 2 symbols.
- `num_threads`: the maximum number of threads (default: all).
- `a`: the balancing parameter (default: 8). With a smaller `a`, M_LF is larger and the queries are faster.
- `context_table_share`: the maximum size of the context table as a fraction of the index size (default 0.05; 0: no
  table). This table stores the search result of each string of a fixed length that occurs in the text. A search starts
  with a lookup of the last symbols of the pattern in this table.
- `reorder_alphabet`: if `true` (default), the symbols are mapped by decreasing frequency. If `false`, their order is
  kept, and the suffix array has the lexicographic order.
- `input_file`: the file from which the index is built. The container that is passed to the constructor is then not used
  as the text.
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
    std::cout << format_size(index.size_in_bytes()) << std::endl; // ~> 1200 B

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

`count` and `locate` take the pattern as a string, as a `const char*` or as any contiguous container. The symbols of the
container must have the same width as the input symbols. The occurrences are reported in the order of the suffix array.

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

`query()` returns a search context for a pattern that is extended to the left symbol by symbol (backward search).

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

These functions return the BWT, the suffix array and the text:

- `BWT(i)` returns one symbol of the BWT, and `BWT_range` returns a range of the BWT.
- `SA(i)` returns one value of the suffix array. It needs `_locate_rlzsa` or `_locate_rlzsa_lcp`.
- `SA_range` returns a range of the suffix array. It needs a support that locates all occurrences.
- `revert` returns the text.

With `_locate_rlzsa`, let j be the start of the BWT run containing i. `SA(i)` reads the sample SA[j] and decodes
i − j differences, possibly across several phrases. After locating the first difference, decoding takes O(i − j + 1)
time in total and O(ℓ) time per phrase, where ℓ is the length of the longest RLZ phrase.

`BWT_range` and `SA_range` take `retrieve_params`, which contain the range `[l, r]` (default: all positions) and the
number of threads. The functions can also write to a file or report each value to a function. With more than one thread,
they report the values in no fixed order.

`revert` uses up to the given number of threads (default: all). `revert(report)` reports the symbols from right to left
with one thread.

The BWT contains a terminator. `BWT_range` returns it as 0, and `BWT(i)` returns it as `TERMINATOR_SYMBOL`. The suffixes
are sorted lexicographically if the index was built with `reorder_alphabet = false`.

`BWT_range`, `SA_range` and `revert` return a `no_init_vector` (header `misc/memory.hpp` of string-utils). This is a
`std::vector` that is resized without initializing its elements. `BWT_range<out_t>` and `revert<out_t>` return another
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

    // decode SA[3] and the range SA[8..10] from BWT run samples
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

The matching statistics of a pattern P contain a value `ms[i]` for each position i of P. This value is the length of the
longest prefix of P[i..] that occurs in T. They are computed by `move_r_matching_statistics` (header
`move_r/mems/matching_statistics.hpp`), which needs a support with the suffix `_lcp`.

A MEM (maximal exact match) is a substring of P that occurs in T and cannot be extended in either direction. The MEMs
can be read off the matching statistics: a MEM starts at i if `ms[i] >= min_length` and either `i = 0` or
`ms[i - 1] <= ms[i]`.

Which occurrences are located depends on the support:

- `_count_lcp`: none.
- `_locate_one_lcp`: one occurrence of each match.
- `_locate_move_lcp` and `_locate_rlzsa_lcp`: one occurrence of each match, or all occurrences of a pattern or a match.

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

### Suffix array intervals of MEMs

`mem_intervals(P, ms.data(), min_length, min_occ, matches)` computes the suffix array interval of each match from the
matching statistics of P. It fills a vector of `mem_interval_t` in increasing order of the positions in P. Each entry
contains the position, the length and the suffix array interval `[b, e]` of a match, where both ends are included.

The function finds the matches that occur at least `min_occ` times in T and that cannot be extended by a symbol of P
without occurring less often than that. The minimum length applies to these matches. The search takes up to O(|P|²)
backward search steps.

### Filtering patterns over DNA

For DNA, parts of P that cannot contain a MEM can be skipped:

- `kmer_filter` (header `move_r/mems/kmer_filter.hpp`) is a Bloom filter over the k-mers of FASTA files. A k-mer is a
  string of length k.
- A `kmer_filter::fragmenter` splits P into the fragments whose k-mers are all in the filter.
- `report_mems(fragmenter, P, min_length, report)` and `locate_mems(fragmenter, P, min_length, report)` search only
  these fragments.

With the filter of the text, they report the same MEMs as without a filter if `min_length >= k` and the text consists of
A, C, G and T.

## Documents

A text can consist of several documents, e.g. the records of a FASTA file or several input files. If the construction
parameter `documents` (a `document_map`) is set, the index stores the documents of the text. `documents()` returns them
(see `data_structures/documents/document_structures.hpp`).

`document_query` (header `move_r/documents/documents.hpp`) finds the documents that contain a pattern. It computes them
from the located occurrences (`document_query::list_from`). [move-rb.md](move-rb.md#documents) contains an example.

The construction can also write the multi-MUMs of the documents to a file (`multi_mums_file`). A multi-MUM is a string
that occurs exactly once in every document and cannot be extended in either direction. This needs a support with the
suffix `_lcp` and has these parameters:

- `multi_mums_min_length`: the minimum length of a multi-MUM.
- `multi_mums_min_docs = k`: the file also contains the strings that occur exactly once in each of at least k documents
  and in no other document.

Each line of the file has the form `<length>\t<position in document 1>,<position in document 2>,...`. The position is
empty for a document in which the string does not occur.

The supports that do not locate all occurrences (`_count`, `_count_lcp`, `_locate_one` and `_locate_one_lcp`) store the
documents only together with the multi-MUMs.
