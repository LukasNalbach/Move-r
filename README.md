# Move-r

This repository contains move-r, an optimized and parallelized r-index [1, 2], and its bi-directional variant move-rb
[7] with approximate pattern matching, together with command-line tools, tests and benchmarks.

- **Move-r** (`move_r`) counts and locates the occurrences of a pattern, gives access to the BWT and the suffix
  array and reconstructs the text. It locates with a move data structure for Phi_inv or with an RLZ of the
  differential suffix array (RLZSA [3, 4]). It works over byte alphabets and over integer alphabets.
- **Move-rb** (`move_rb`) extends a pattern on both sides. It counts and locates the occurrences of a pattern, finds
  the occurrences of a pattern with at most k errors (Hamming or edit distance, with search schemes [5, 6]) and lists
  the documents containing a pattern, locating with a move data structure for Phi_inv or with the RLZSA.

The standalone RLZSA and LZEndSA indexes of [3, 4] are part of earlier releases of move-r, e.g.
[ALENEX-2027](https://github.com/LukasNalbach/Move-r/tree/ALENEX-2027).

## Contents

- [Build](#build)
- [Command-line tools](#command-line-tools)
- [C++ usage](#c-usage)
- [Tests](#tests)
- [Benchmarks](#benchmarks)
- [References](#references)
- [License](#license)

## Build

Requirements: a C++20 compiler (GCC 13 or later, Clang 18 or later) on a 64-bit x86 CPU, CMake 3.21 or later,
OpenMP and, for the benchmarks, zlib (`libz-dev`). Tested on Ubuntu 24.04 with GCC 13.3.

```shell
git clone https://github.com/LukasNalbach/Move-r.git
cd Move-r
mkdir build
cd build
cmake ..
make
```

`cmake` downloads the git submodules and applies the patches in [patches/](patches/) to them. The command-line tools
are written to `build/cli/`, the tests to `build/tests/` and the benchmarks to `build/bench/`.

The submodules used by the library are [string-utils](https://github.com/LukasNalbach/string-utils) (file I/O, logging,
sorting, bit vectors; it includes sdsl-lite, libsais, ips4o, ips2ra, gtl, emhash, sux, malloc_count and googletest),
[move-data-structure](https://github.com/LukasNalbach/move-data-structure) (the move data structure),
[rlz-ref](https://github.com/LukasNalbach/rlz-ref) (the RLZ of the differential suffix array),
[pfp-rlbwt](https://github.com/LukasNalbach/pfp-rlbwt) (the run-length encoded BWT with prefix-free parsing) and
[sparse-map](https://github.com/Tessil/sparse-map). The other submodules are used by the benchmarks only.

### CMake options

Only with a benchmark option are the submodules of the indexes it compares with downloaded and built.

| Option | Default | Description |
| --- | --- | --- |
| `MOVE_R_BUILD_MOVE_R_CLI`, `MOVE_R_BUILD_MOVE_RB_CLI` | `ON` if move-r is the top-level project, else `OFF` | build `move-r` and `move-rb` |
| `MOVE_R_BUILD_TOOLS_CLI` | `ON` if move-r is the top-level project, else `OFF` | build `gen-patterns`, `gen-repetitive-text`, `print-data-structures` |
| `MOVE_R_BUILD_MOVE_R_BENCH`, `MOVE_R_BUILD_MOVE_RB_BENCH` | `OFF` | build the benchmarks and the indexes they compare with |
| `MOVE_R_BUILD_TESTS` | `OFF` | build the tests |
| `MOVE_R_USE_MALLOC_COUNT` | `ON` | measure the peak memory usage with malloc_count |
| `MOVE_R_MARCH_NATIVE` | `ON` | compile with `-march=native` |
| `MOVE_R_STATIC_RUNTIME` | `ON` | Linux: link libstdc++, libgcc, libatomic and the OpenMP runtime statically, if they are installed as static libraries |
| `MOVE_R_STATIC_LIBC` | `OFF` | Linux: link the executables fully statically, also with the C library |
| `MOVE_R_MARCH` | empty | without `MOVE_R_MARCH_NATIVE`: compile with `-march=<value>`, e.g. `x86-64-v2` or `x86-64-v3` for binaries that run on other CPUs (they check the CPU at start) |
| `MOVE_R_ENABLE_LTO` | `OFF` | link-time optimization |
| `MOVE_R_USE_CCACHE` | `ON` | use ccache, if it is installed |
| `MOVE_R_FAST_TESTS` | `OFF` | compile the tests with `-O0` |
| `MOVE_R_EXTERN_TEMPLATES` | `ON` | compile the index classes once in a library instead of in every translation unit |

### macOS

Apple Clang has no OpenMP runtime; install LLVM's `libomp` and the build tools with [Homebrew](https://brew.sh) (the
compiler comes with Xcode or the Command Line Tools, `xcode-select --install`):

```shell
brew install cmake ninja libomp
```

Then build as above. zlib is not needed on macOS (it is used by the benchmarks), and the benchmarks are only
meant for Linux: leave `MOVE_R_BUILD_MOVE_R_BENCH` and `MOVE_R_BUILD_MOVE_RB_BENCH` off. CMake finds `libomp` in
Homebrew or MacPorts, or in the prefix given with `-DOpenMP_ROOT=<prefix>`; see
[string-utils](https://github.com/LukasNalbach/string-utils#macos) for the details and the differences from Linux.
Tested on Apple silicon with Apple Clang 21 (macOS 26).

### Windows

Native MSVC (`cl.exe`) is not supported. With LLVM/Clang (`winget install LLVM.LLVM`), Visual Studio Build Tools and
Git for Windows, from an *x64 Native Tools Command Prompt*:

```shell
cmake -S . -B build -G Ninja -DCMAKE_C_COMPILER=clang ^
    -DCMAKE_CXX_COMPILER=clang++ -DCMAKE_BUILD_TYPE=Release
ninja -C build
```

With MinGW-w64 (POSIX threads, e.g. WinLibs), CMake and Ninja:

```shell
cmake -S . -B build -G Ninja -DCMAKE_C_COMPILER=gcc ^
    -DCMAKE_CXX_COMPILER=g++ -DCMAKE_BUILD_TYPE=Release
ninja -C build
```

The benchmarks against other indexes are not built on Windows. The executables of the Clang build need `libomp.dll`,
which is copied next to them. Blocks of at least 4 MiB are allocated in large pages if the user has the privilege
"Lock pages in memory" (not with `MOVE_R_HUGE_PAGES=0`).

## Command-line tools

`move-r` and `move-rb` have one mode per operation: `<tool>` lists the modes, `<tool> <mode> -h` prints the options of
a mode. A build mode writes the index to `<input_file>.<tool>[-<support>]` (another base name can be given with
`-o`); with `-fasta on` (or `auto`, the default, for files that start like FASTA files), the input is read as FASTA
(one or more files): each header line is replaced by a separator symbol, which no pattern matches, and the symbols of
the sequences are kept after upper-casing, also `N` and the other IUPAC codes. With `-alphabet <symbols>`, each run of
symbols outside the alphabet is replaced by one separator symbol, so the positions in a sequence no longer are those
in the file. Patterns are read in the Pizza&Chili format, as FASTA, FASTQ or one per line, or from stdin. The
query modes run on all available threads (another number can be given with `-p`); with `-m <file> <name>`,
`RESULT key=value ...` lines are appended to a file.
The construction writes its temporary files next to the input file, or if its path contains no directory, into the
directory `MOVE_R_TMPDIR` (default: the temporary directory of the system).

### move-r

- **build**: builds a move-r index with the support given by `-s` (`count`, `locate-move` or `locate-rlzsa`, each also
  with the suffix `-lcp` for matching statistics and MEMs) and the construction mode given by `-c` (`sa`, `sa-space` or
  `pfp`); `-context-tables <share>` limits the table of the search states of all strings of one length, with which a
  search starts. The documents of a FASTA input are its records, or its input files with `-docs-per-file` (with a
  support that locates all occurrences). `move-r build -s locate-rlzsa text.txt`
- **count**, **locate**: count or locate the occurrences of patterns (locate: index with a support that locates all
  occurrences); for a FASTA index, locate writes SAM and BED with `-sam` and `-bed`.
  `move-r locate -o occ.txt text.txt.move-r-rlzsa patterns.txt`
- **revert**: writes the text, with `-p` threads. `move-r revert -p 16 text.txt.move-r-locate text.out`
- **extract-sa**, **extract-bwt**, **extract-rlbwt**: write the suffix array, the BWT or the BWT runs with the values
  the index stores for them. `move-r extract-sa text.txt.move-r-locate text.sa`
- **match-stats**, **mems**: compute the matching statistics and the MEMs of patterns (index with a support ending in
  `-lcp`). `mems` also reports MUMs (`-type mums`, with `-unique-in-text` unique only in the text) or k-MEMs
  (`-min-occ k`), and, with a support that locates all occurrences, all occurrences of each match (`-locate`), the
  documents of each match (`-docs`) or their number (`-docs-counts`).
  `move-r mems -min-length 20 text.txt.move-r-count-lcp reads.fa`
- **docs**: lists (`-list`, the default), counts (`-counts`) or ranks (`-frequencies`, `-top <k>`) the documents
  containing each pattern, computed from its located occurrences (index with a support that locates all occurrences).
  `move-r docs -counts text.fa.move-r-locate patterns.fa`
- **multi-mums**: writes the multi-MUMs of the documents of a FASTA input (its records, or its input files with
  `-docs-per-file`), the strings that occur exactly once in every document and cannot be extended in either direction;
  with `-min-docs <k>`, also those that occur exactly once in each of at least k documents and in no other. No index is
  written. `move-r multi-mums -docs-per-file -min-length 20 a.fa b.fa c.fa`
- **info**: prints the support, the parameters and the sizes of the data structures of an index.
  `move-r info text.txt.move-r-locate`

### move-rb

- **build**: builds a move-rb index with the support given by `-s` (`count`, `locate-move` or `locate-rlzsa`). With
  `-context-tables`, the maximum size of the table of the search contexts of short patterns is given as a share of the
  index size. For a FASTA input, `-docs-per-file` works as for move-r (with `locate-move` or `locate-rlzsa`).
  `move-rb build -s locate-move genome.fa`
- **count**, **locate**: count or locate the occurrences of patterns with at most `-k` errors (`-d hamming` or
  `-d edit`, with a search scheme `-scheme`; locate: index with a support that locates all occurrences); with `-sam`
  and `-paf`, locate aligns reads against a FASTA index, and with `-docs` it writes the documents of each pattern (the
  FASTA records, or the input files with `move-rb build -docs-per-file`) instead of its occurrences. Without a
  patterns file, the patterns are read interactively.
  `move-rb locate -k 2 -d edit -sam reads.sam genome.fa.move-rb-locate reads.fq`
- **revert**, **extract-sa**, **extract-bwt**, **extract-rlbwt**: as for move-r; `-rev` for the reversed text.
  `move-rb extract-bwt -rev genome.fa.move-rb-locate genome.bwt-rev`
- **mems**, **match-stats**, **docs**: as for move-r, with every support (mems with the options of move-r mems;
  `-locate`, `-docs`, `-docs-counts` and docs with `locate-move` or `locate-rlzsa`).
  `move-rb mems -min-length 25 genome.fa.move-rb-locate reads.fq`
- **info**: prints the support, the parameters and the sizes of the data structures of an index.

#### Error model

By default, `count` and `locate` report the occurrences whose alignment has at most `k` errors, where each
substitution, insertion and deletion has cost 1. The following options state a different error model; all occurrences
of the query are reported. In a rule, `<ops>` consists of the letters `s` (substitution), `i` (insertion: a pattern symbol absent
from the text), `d` (deletion: a text symbol absent from the pattern) and `o` (opening a gap, at the first operation of
the gap), and `<range>` is `<a>:<b>`, `<a>:`, `:<b>` or `<i>`, positions of the pattern, where negative values count from
the end (`-3:` are the last three positions).

| Option | Default | Description |
|---|---|---|
| `-d <distance>` | `hamming` | `hamming` or `edit` |
| `-cost <ops>=<cost>[@<range>][/<from>,<to>]` | 1 per error, opening a gap 0 | the cost of these operations in the range, for substitutions optionally only of a pattern symbol in `<from>` by a text symbol in `<to>`; `inf` forbids them, and a later rule overrides an earlier one |
| `-max-ops <ops>=<n>[@<range>]` | none | at most `n` of these operations in the range |
| `-exact <range>` | none | no errors in the range |
| `-match <from>,<to>[@<range>]` | none | a pattern symbol in `<from>` also matches the text symbols in `<to>`, but not vice versa |
| `-score <score>` | none | `cfd`, `mit` or a file with one line `<position> <pattern symbol> <text symbol> <factor>` per substitution, `<position> <pattern symbol> - <factor>` per insertion and `<position> - <text symbol> <factor>` per deletion before the pattern symbol at `<position>` (positions start at 0): a score in [0, 1] that multiplies one factor per substitution and, with `-d edit`, one per insertion and per deletion; an operation that no factor applies to is not allowed. `cfd` has the factors of insertions and deletions of [Doench et al., Supplementary Table 19](https://doi.org/10.1038/nbt.3437); `mit` has factors only of substitutions and needs `-d hamming`. |
| `-min-score <score>` | none | with `-score`, report the occurrences whose score is at least this; with insertions and deletions, the score of an occurrence is the largest score of its alignments. Outside `-crispr`, this also sets the search cost bound, and with `-d edit`, a factor of an insertion or a deletion must be at most this threshold to the power of 1/682. |
| `-iupac` | off | an IUPAC code in a pattern matches each of its bases and each IUPAC code of the text that stands only for such bases (`R` matches `A`, `G` and `R`, `N` matches every base and every code); otherwise, an IUPAC code matches only itself |
| `-qual` | off | for FASTQ patterns, the cost of substituting a pattern symbol is its Phred quality |
| `-rules <file>` | none | one line `<name> <rules>` per pattern, with further rules for this pattern |
| `-tau <cost>` | `auto` | substitutions of lower cost are not counted as errors by the search scheme |
| `-no-revcompl` | off | with `-sam`, `-paf`, `-bed` or `-strings`, do not also search the reverse complement of each pattern |

For CRISPR off-target search, `-crispr <s>,<b>` is a short form of these options: the patterns are guides without the PAM, and
an occurrence has at most `<s>` mismatches, `<b>` inserted and `<b>` deleted symbols. With bulges, one occurrence is
reported for every occurrence of the PAM next to which the guide has a valid alignment, with the fewest errors.

| Option | Default | Description |
|---|---|---|
| `-crispr <s>[,<b>]` | none, `<b>` = 0 | adds the PAM to each pattern and sets `-iupac`, `-exact` for the positions of the PAM and `-d edit -k <s + b> -max-ops s=<s> -max-ops i=<b> -max-ops d=<b>` (without bulges `-k <s>`); `count` supports it without bulges |
| `-pam <pam>` | `NGG` | the PAM, in IUPAC codes |
| `-pam-first` | off | the PAM precedes the guide instead of following it |

For 20-base guides, `-crispr` can be combined with `-score cfd` or `-score mit` and `-min-score`; then only the
occurrences whose score is at least the threshold are reported, and `-score mit` needs `<b>` = 0. At most `<s>`
mismatches and `<b>` bulges of each kind are allowed, and no mismatch or bulge whose factor is below the threshold; the
PAM is matched exactly and has no factor. With `-score cfd`, the factors of the bulges are those of
[Doench et al., Supplementary Table 19](https://doi.org/10.1038/nbt.3437) for the guide positions 2 to 20: an RNA
bulge (a guide base absent from the text) has the factor of the position of this base, and a DNA bulge (a text base
absent from the guide) the factor of the guide position to its right. A bulge at the first guide position and a DNA
bulge after the last guide base have factor 1 and count toward `<b>`, and a gap of several bases has the product of the
factors of its bases.

Examples:

- CRISPR off-target sites of guides followed by `NGG`, with at most 3 mismatches, one inserted and one deleted symbol:
  `move-rb locate -crispr 3,1 -bed sites.bed genome.fa.move-rb-locate guides.fa`
- the same with a CFD score of at least 0.2:
  `move-rb locate -crispr 3,1 -score cfd -min-score 0.2 -bed sites.bed genome.fa.move-rb-locate guides.fa`
- the same for guides preceded by `TTTV`: `move-rb locate -crispr 3,1 -pam TTTV -pam-first -bed sites.bed genome.fa.move-rb-locate guides.fa`
- at most 2 mismatches in the 12 positions before the suffix and at most 4 in total:
  `move-rb locate -iupac -exact -3: -k 4 -max-ops s=2@-15:-3 -bed sites.bed genome.fa.move-rb-locate guides.fa`
- one gap of at most two symbols and at most 2 mismatches:
  `move-rb locate -d edit -k 4 -max-ops s=2 -max-ops o=1 -max-ops id=2 -paf out.paf genome.fa.move-rb-locate reads.fa`
- bisulfite-converted reads, in which a `T` of the read also matches a `C` of the genome:
  `move-rb locate -match T,C -d edit -k 3 -sam out.sam genome.fa.move-rb-locate reads.fq`
- substitution costs per position and symbol pair (a score as a sum of costs):
  `move-rb locate -d hamming -k 70 -cost s=12@0/A,G -cost s=25@5/C,T -bed sites.bed genome.fa.move-rb-locate guides.fa`
- off-target sites whose CFD score is at least 0.2, and whose MIT score is at least 0.05:
  `move-rb locate -iupac -score cfd -min-score 0.2 -bed sites.bed genome.fa.move-rb-locate guides.fa`
  `move-rb locate -iupac -score mit -min-score 0.05 -bed sites.bed genome.fa.move-rb-locate guides.fa`

### Other tools

- **gen-patterns**: extracts random substrings of a file as a Pizza&Chili patterns file.
  `gen-patterns text.txt 16 10000 patterns.txt`
- **gen-repetitive-text**: generates a repetitive text.
  `gen-repetitive-text -kind versioned -n 1000000 -sigma 4 text.txt`
- **print-data-structures**: builds a data structure of a small input and prints it.
  `print-data-structures move-r -t abracadabra`

## C++ usage

Add move-r to a CMake project and link the targets of the components it uses (only their compiled parts are built):

```cmake
add_subdirectory(Move-r/ EXCLUDE_FROM_ALL)
target_link_libraries(<target> PRIVATE move_r)
```

| Target | Component |
| --- | --- |
| `move_r` | `move_r` and its construction |
| `move_rb` | `move_rb` and its construction |
| `move_rb_apm` | the approximate pattern matching of `move_rb` |

The use of each data structure, with complete example programs for all of its functions, is described in:

- [docs/move-r.md](docs/move-r.md): `move_r`, construction, storing, count, locate, incremental search, BWT and suffix
  array access, revert;
- [docs/move-rb.md](docs/move-rb.md): `move_rb`, search contexts (extension, locate), enumerating extensions, BWT and
  suffix array access, approximate pattern matching, documents.

## Tests

The tests are built with `-DMOVE_R_BUILD_TESTS=ON`:

```shell
cd build
cmake -DMOVE_R_BUILD_TESTS=ON ..
make
ctest
```

The tests (`build/tests/test-*`) check random inputs: at most `MOVE_R_TEST_SECONDS` seconds (default 10) or
`MOVE_R_TEST_ITERATIONS` inputs (default 1000) per function. A failed test prints its seed; with
`MOVE_R_TEST_SEED=<seed>`, its inputs are repeated.

## Benchmarks

All benchmark tools (in `build/bench/`) print a summary; with `-m <file>`, `RESULT key=value ...` lines are appended
to a file.

- **move-r-bench**: construction and queries of move-r and other r-indexes (run from the repository directory).
- **move-r-bench-ops**, **move-rb-bench-ops**: the operations of a move-r or move-rb index for increasing pattern
  lengths.
- **move-r-bench-mems**: MEMs and matching statistics of reads with a move-r index, on the whole reads, on fragments of
  them (e.g. written by KeBaB) or with a k-mer filter.
- **move-rb-bench-apm**, **move-rb-bench-ext**: approximate matching and bi-directional extension of move-rb compared
  with columba, b-move, the br-index and sassy; their patterns are generated by **move-rb-gen-apm-queries** and
  **move-rb-gen-ext-queries**. **bri-build**, **columba-build** and **columba-rlc-build** (in `build/cli/`) build the
  compared indexes.
- **fasta-to-text**: writes the text that `build` indexes for a FASTA file, for the tools that read the text itself
  (e.g. sassy). `fasta-to-text -o genome.txt genome.fa`

The comparison of move-r with other r-indexes is in [benchmarks/move-r.md](benchmarks/move-r.md); how to repeat the
measurements of [2] and [7] is described in [measurements/move-r/replicate.md](measurements/move-r/replicate.md) and
[measurements/move-rb/replicate.md](measurements/move-rb/replicate.md).

## References

[1] Takaaki Nishimoto and Yasuo Tabei. Optimal-time queries on bwt-runs compressed indexes.
In 48th International Colloquium on Automata, Languages, and Programming (ICALP), 2021. ([paper](https://arxiv.org/abs/2006.05104))

[2] Nico Bertram, Johannes Fischer and Lukas Nalbach. Move-r: Optimizing the r-index.
In Symposium on Experimental Algorithms (SEA), 2024. ([paper](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.SEA.2024.1), [short slides](slides/move-r-slides-short.pdf), [long slides](slides/move-r-slides-long.pdf))

[3] Bella Zhukova. New space-time trade-offs for pattern matching with compressed indexes.
PhD thesis, University of Helsinki, Finland, 2024. ([thesis](http://hdl.handle.net/10138/570140))

[4] Patrick Dinklage, Johannes Fischer, Lukas Nalbach and Jan Zumbrink. RLZ-r and LZ-End-r: Enhancing Move-r.
In String Processing and Information Retrieval (SPIRE), 2025. ([paper](https://arxiv.org/abs/2507.17300))

[5] Gregory Kucherov, Kirill Salikhov and Dekel Tsur. Approximate string matching using a bidirectional index.
Theoretical Computer Science, 638:145–158, 2016. ([paper](https://arxiv.org/abs/1310.1440))

[6] Luca Renders, Kathleen Marchal and Jan Fostier. Dynamic partitioning of search patterns for approximate pattern matching using search schemes (Columba).
iScience, 24(7):102687, 2021. ([paper](https://www.cell.com/iscience/fulltext/S2589-0042%2821%2900697-1))

[7] Johannes Fischer and Lukas Nalbach. Move-rb: Faster Bi-Directional r-indexes and Approximate Pattern Matching.
Accepted at the SIAM Symposium on Algorithm Engineering and Experiments (ALENEX), 2027. ([paper](https://arxiv.org/abs/2609.30089))

## License

This project is licensed under the MIT License, see [LICENSE](LICENSE). The submodules in [external/](external/) have
their own licenses.
