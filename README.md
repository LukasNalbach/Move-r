# Move-r

This repository contains Move-r, an index that finds the occurrences of patterns in a large, repetitive text. It
consists of a C++ library and command-line tools.

The size of the index depends on the number of runs in the Burrows-Wheeler transform (BWT) of the text, which is small
for repetitive texts. The BWT is a permutation of the text, and a run is a maximal block of equal symbols.

- **Move-r** (`move_r`) is an optimized and parallelized version of the r-index [1, 2]. It counts and locates the
  occurrences of a pattern, reconstructs the text and gives access to the BWT and the suffix array. It also computes
  matching statistics and maximal exact matches (MEMs). The text can consist of bytes or of integers.
- **Move-rb** (`move_rb`) is the bi-directional variant of Move-r [7]: it can extend a pattern on both sides. It uses
  search schemes [5, 6, 8] to find the occurrences with at most k errors (Hamming or edit distance). It also lists the
  documents that contain a pattern.

The indexes need the suffix array to locate occurrences. They store it in move data structures or compressed with
relative Lempel-Ziv (RLZSA [3, 4]). The standalone RLZSA and LZEndSA indexes of [3, 4] are part of earlier releases of
Move-r, e.g. [ALENEX-2027](https://github.com/LukasNalbach/Move-r/tree/ALENEX-2027).

## Contents

- [Build](#build)
- [Command-line tools](#command-line-tools)
  - [Text files](#text-files), [pattern files](#pattern-files), [index files](#index-files-and-temporary-files)
  - [move-r](#move-r-1)
  - [move-rb](#move-rb), with its [error model](#error-model) and the
    [CRISPR off-target search](#crispr-off-target-search)
  - [Other tools](#other-tools)
- [C++ usage](#c-usage)
- [Tests](#tests)
- [References](#references)
- [License](#license)

## Build

Move-r needs:

- a 64-bit x86 CPU, or Apple silicon with [macOS](#macos)
- GCC 13 or later, or Clang 18 or later, with C++20 and OpenMP
- CMake 3.21 or later

It was tested on Ubuntu 24.04 with GCC 13.3.

```shell
git clone https://github.com/LukasNalbach/Move-r.git
cd Move-r
mkdir build
cd build
cmake ..
make
```

`cmake` also downloads the git submodules. The command-line tools are written to `build/cli/` and the tests to
`build/tests/`.

### CMake options

| Option | Default | Description |
| --- | --- | --- |
| `MOVE_R_BUILD_MOVE_R_CLI`, `MOVE_R_BUILD_MOVE_RB_CLI` | `ON` if Move-r is the top-level project, else `OFF` | build `move-r` and `move-rb` |
| `MOVE_R_BUILD_TOOLS_CLI` | `ON` if Move-r is the top-level project, else `OFF` | build the [other tools](#other-tools) |
| `MOVE_R_BUILD_TESTS` | `OFF` | build the tests |
| `MOVE_R_FAST_TESTS` | `OFF` | compile the tests with `-O0` |
| `MOVE_R_MARCH_NATIVE` | `ON` | compile for the CPU of this computer (`-march=native`) |
| `MOVE_R_MARCH` | empty | the CPU to compile for, if `MOVE_R_MARCH_NATIVE` is `OFF` |
| `MOVE_R_STATIC_RUNTIME` | `ON` | link the C++ and OpenMP runtime libraries statically (see below) |
| `MOVE_R_STATIC_LIBC` | `OFF` | on Linux, also link the C library statically |
| `MOVE_R_ENABLE_LTO` | `OFF` | link-time optimization |
| `MOVE_R_USE_CCACHE` | `ON` | use ccache, if it is installed |
| `MOVE_R_USE_MALLOC_COUNT` | `ON` | measure the peak memory usage with malloc_count |
| `MOVE_R_EXTERN_TEMPLATES` | `ON` | compile the index classes once in a library instead of in every translation unit |

To build programs for other computers, switch `MOVE_R_MARCH_NATIVE` off and set `MOVE_R_MARCH`, e.g. to `x86-64-v2` or
`x86-64-v3`. These programs check at the start whether the CPU supports this level.

With `MOVE_R_STATIC_RUNTIME`, the programs contain the runtime libraries that are installed as static libraries. These
are libstdc++, libgcc, libatomic and the OpenMP runtime on Linux, and libomp on macOS.

### Submodules

| Submodule | Used for |
| --- | --- |
| [string-utils](https://github.com/LukasNalbach/string-utils) | file input and output, logging, sorting, bit vectors and compressed input files |
| [move-data-structure](https://github.com/LukasNalbach/move-data-structure) | the move data structure |
| [rlz-ref](https://github.com/LukasNalbach/rlz-ref) | the RLZSA |
| [pfp-rlbwt](https://github.com/LukasNalbach/pfp-rlbwt) | the construction of the BWT with prefix-free parsing |
| [sparse-map](https://github.com/Tessil/sparse-map) | hash maps |
| [libdeflate](https://github.com/ebiggers/libdeflate) | the compression of the BAM output |

string-utils contains further third-party libraries, which its README lists.

### macOS

Apple Clang does not include an OpenMP runtime. Install LLVM's `libomp` and the build tools with
[Homebrew](https://brew.sh):

```shell
brew install cmake ninja libomp
```

The compiler is part of Xcode and of the Command Line Tools, which `xcode-select --install` installs. Version 26 or
later is required.

Then build as described above. CMake finds `libomp` if it was installed with Homebrew or MacPorts. For any other
installation, pass its directory with `-DOpenMP_ROOT=<prefix>`. The README of
[string-utils](https://github.com/LukasNalbach/string-utils#macos) describes the differences from Linux. The build was
tested on Apple silicon with Apple Clang 21 (macOS 26).

### Windows

Move-r can be built with LLVM/Clang or with MinGW-w64. The compiler of Visual Studio (`cl.exe`) is not supported.

**LLVM/Clang.** Install LLVM (`winget install LLVM.LLVM`), the Visual Studio Build Tools and Git for Windows. Then run
these commands in an *x64 Native Tools Command Prompt*:

```shell
cmake -S . -B build -G Ninja -DCMAKE_C_COMPILER=clang ^
    -DCMAKE_CXX_COMPILER=clang++ -DCMAKE_BUILD_TYPE=Release
ninja -C build
```

The programs need `libomp.dll`, which the build copies into their directory.

**MinGW-w64.** Install MinGW-w64 with POSIX threads (e.g. WinLibs), CMake and Ninja. Then run:

```shell
cmake -S . -B build -G Ninja -DCMAKE_C_COMPILER=gcc ^
    -DCMAKE_CXX_COMPILER=g++ -DCMAKE_BUILD_TYPE=Release
ninja -C build
```

On Windows, the programs allocate blocks of at least 4 MiB in large pages if the user has the privilege "Lock pages in
memory". Set the environment variable `MOVE_R_HUGE_PAGES=0` to switch this off.

## Command-line tools

The tools build an index of a text, write it to a file and answer queries with this file. `move-r` and `move-rb` have
one mode per operation, e.g. `build` or `locate`. `<tool>` lists the modes of a tool, and `<tool> <mode> -h` prints all
options of a mode.

### Text files

The modes `build` and `multi-mums` read the text from a file. They recognize the following formats by the content of the
file:

- **FASTA**: Each header line is replaced by a separator symbol, which no pattern matches. The sequences are converted
  to upper case; `N` and the other IUPAC codes are kept. A run of characters that are not printable, such as spaces, is
  also replaced by one separator symbol. Several FASTA files can be given. The option `-fasta on` or `-fasta off`
  overrides the detection.
- **gzip and bgzip**: The text is decompressed while it is read. The decompressed text is not written to the disk.
- **[AGC](https://github.com/refresh-bio/agc) archives**: The archive is read like a FASTA file with all samples, in the
  order of `agc listset`. Only the compressed archive is kept in memory.

The options `-agc-samples <names>` and `-agc-exclude <names>` select samples of an AGC archive or leave samples out. The
names are separated by commas, and `*` stands for any string:

```shell
move-rb build -agc-exclude 'GRCh38*,chm13*' genomes.agc
```

### Pattern files

The patterns are read from a FASTA file, a FASTQ file, a file in the Pizza&Chili format or a file with one pattern per
line. The file can be compressed with gzip or bgzip. If no patterns file is given, `count` and `locate` read from the
standard input. For an index of FASTA files, the patterns are converted to upper case.

### Index files and temporary files

The mode `build` writes the index to `<input_file>.<tool>[-<support>]`, where `<support>` depends on the option `-s`.
For example, `move-r build -s locate-rlzsa text.txt` writes the file `text.txt.move-r-rlzsa`. The option `-o` replaces
`<input_file>` by another base name.

During the construction, temporary files are written to the directory of the input file. If the path of the input file
contains no directory, they are written to the directory in the environment variable `MOVE_R_TMPDIR`. If this variable
is not set, the temporary directory of the system is used.

### Threads and measurements

The query modes use all available threads. The option `-p` sets another number of threads. With `-m <file> <name>`, a
mode appends its measurements to a file, in lines of the form `RESULT key=value ...`. `<name>` is the name of the text
in these lines.

### move-r

| Mode | Description |
| --- | --- |
| `build` | builds an index of a text |
| `count`, `locate` | count or locate the occurrences of patterns |
| `revert` | writes the text |
| `extract-sa`, `extract-bwt` | write the suffix array or the BWT |
| `extract-rlbwt` | writes the BWT runs with the values that the index stores for them |
| `match-stats`, `mems` | compute the matching statistics or the MEMs of patterns |
| `docs` | finds the documents that contain each pattern |
| `multi-mums` | finds strings that occur exactly once in every document |
| `info` | prints the type, the parameters and the sizes of an index |

```shell
move-r build -s locate-rlzsa text.txt
move-r locate -o occ.txt text.txt.move-r-rlzsa patterns.txt
move-r revert -p 16 text.txt.move-r-locate text.out
move-r extract-sa text.txt.move-r-locate text.sa
move-r mems -min-length 20 text.txt.move-r-count-lcp reads.fa
move-r docs -counts text.fa.move-r-locate patterns.fa
move-r multi-mums -docs-per-file -min-length 20 a.fa b.fa c.fa
move-r info text.txt.move-r-locate
```

If the text is a FASTA file, `locate` can also write the occurrences in the SAM format (`-sam`) and in the BED format
(`-bed`).

#### Options of move-r build

The option `-s` selects which queries the index supports and how it stores the suffix array:

| `-s` | Queries | Suffix array |
| --- | --- | --- |
| `count` | count | not stored |
| `locate-move` (default) | count, locate | in move data structures |
| `locate-rlzsa` | count, locate | compressed with relative Lempel-Ziv |

With the suffix `-lcp`, e.g. `locate-move-lcp`, the index also supports the modes `match-stats` and `mems`.

The option `-c` selects the construction algorithm (`sa`, `sa-space` or `pfp`). `-context-tables <share>` limits the
size of a lookup table with which each search starts. `move-r build -h` describes these options in detail.

#### Matching statistics and MEMs

The mode `match-stats` computes the matching statistics of each pattern. They contain, for each position of the pattern,
the length of the longest substring that starts there and occurs in the text.

The mode `mems` computes the maximal exact matches (MEMs) of each pattern. A MEM is a substring of the pattern that
occurs in the text and cannot be extended in either direction. These options change what the mode reports:

- `-min-length <length>`: only matches of at least this length
- `-type mums`: maximal unique matches (MUMs), i.e., the MEMs that occur exactly once in the text and once in the
  pattern. With `-unique-in-text`, they only have to be unique in the text.
- `-min-occ <k>`: k-MEMs, which occur at least k times in the text and cannot be extended without occurring fewer than k
  times
- `-locate`: also all occurrences of each match
- `-docs` or `-docs-counts`: also the documents that contain each match, or only their number

The options `-locate`, `-docs` and `-docs-counts` need an index that supports `locate`.

#### Documents

An index of FASTA files can find the documents that contain a pattern. The documents are the records of the FASTA files.
If the index is built with `-docs-per-file`, they are the files.

The mode `docs` lists the documents of each pattern (`-list`, the default), counts them (`-counts`), or also counts the
occurrences in each document (`-frequencies`). With `-top <k>`, it reports the k documents with the most occurrences.
The mode needs an index that supports `locate`.

The mode `multi-mums` finds the multi-MUMs of FASTA files. These are the strings that occur exactly once in every
document and cannot be extended in either direction. With `-min-docs <k>`, it also reports the strings that occur
exactly once in each of at least k documents and in no other document. The mode reads the FASTA files and writes no
index.

### move-rb

`move-rb` has the same modes as [`move-r`](#move-r-1) except `multi-mums`. The modes `mems` and `docs` also have the
same options. The modes `count` and `locate` can also find occurrences with errors.

```shell
move-rb build -s locate-move genome.fa
move-rb locate -k 2 -d edit -bam reads.bam genome.fa.move-rb-locate reads.fq
move-rb extract-bwt -rev genome.fa.move-rb-locate genome.bwt-rev
move-rb mems -min-length 25 genome.fa.move-rb-locate reads.fq
```

In `move-rb`, the matching statistics refer to the substrings that end at a position. Some modes, e.g. `extract-bwt`,
can also write the data of the reversed text (`-rev`).

#### Options of move-rb build

The option `-s` takes the values `count`, `locate-move` (default) and `locate-rlzsa`, which have the same meaning as
[for `move-r`](#options-of-move-r-build). With `-context-tables <share>`, the maximum size of a lookup table for short
patterns is given as a share of the index size. The option `-docs-per-file` works as [for `move-r`](#documents) and
needs an index that supports `locate`.

#### Options of move-rb count and locate

The option `-k` sets the maximum number of errors. With `-d hamming`, only substitutions are allowed; with `-d edit`,
also insertions and deletions. The option `-scheme` selects the search scheme, which determines the order in which the
parts of a pattern are searched. The mode `locate` needs an index that supports `locate`.

The mode `locate` writes its output in one or more of these formats:

- `-o <file>`: a text file with the positions of the occurrences
- `-sam`, `-bam`, `-paf`, `-bed`: one record per occurrence, with the sequence of a FASTA index in which it lies
- `-docs`: the documents that contain each pattern, instead of its occurrences

The options `-tags`, `-no-cigar` and `-no-seq` select the contents of the SAM, BAM and PAF records, and `-bam-level`
sets the compression level of the BAM file.

#### Several queries

`count` and `locate` can answer several queries with one call. The index is then loaded only once, which saves time for
large indexes.

After the index file, each query consists of its options and ends with its patterns file. The options before the index
file apply to all queries. `-p`, `-m` and `-queries` can only be given there. Each query needs its own output files.

```shell
move-rb locate -d edit genome.fa.move-rb-locate -k 1 -bed k1.bed reads.fq -k 2 -bed k2.bed reads.fq
move-rb locate -queries queries.txt genome.fa.move-rb-locate
```

The option `-queries <file>` reads the queries from a file with one query per line. Empty lines and lines that start with
`#` are skipped. An argument that contains spaces is written in double quotes:

```text
# options and patterns file of each query
-d edit -k 1 -bed k1.bed reads.fq
-d hamming -k 3 -bam k3.bam reads.fq
```

#### Error model

By default, each substitution, insertion and deletion has cost 1. `count` and `locate` report the occurrences that have
an alignment with a total cost of at most `k`. The options in this section change the costs or restrict the errors.

In the options, `<ops>` is a comma-separated list of operations of an alignment, e.g. `s,i,d`:

| Operation | Meaning |
| --- | --- |
| `s` | substitution |
| `i` | insertion: a pattern symbol that is absent from the text |
| `d` | deletion: a text symbol that is absent from the pattern |
| `oi`, `od` | the opening of a gap of insertions or of a gap of deletions |
| `o` | the opening of either kind of gap |

A gap opens at its first operation. By default, the opening has cost 0.

A `<range>` is a range of positions in the pattern. It has the form `<a>:<b>`, `<a>:`, `:<b>` or `<i>` (a single
position). The position `<b>` is not included. Negative values count from the end of the pattern, so `-3:` stands for
the last three positions.

| Option | Description |
| --- | --- |
| `-d <distance>` | `hamming` (default) or `edit` |
| `-cost <ops>=<cost>[@<range>][/<from>,<to>]` | sets the cost of the operations; `inf` forbids them |
| `-max-ops <ops>=<n>[@<range>][/<from>,<to>]` | allows at most `n` of the operations |
| `-exact <range>` | allows no errors in the range |
| `-match <from>,<to>[@<range>]` | a pattern symbol in `<from>` also matches the text symbols in `<to>`, but not vice versa |
| `-iupac` | IUPAC codes in the pattern match the bases they stand for |
| `-qual` | for FASTQ patterns, the cost of a substitution is the Phred quality of the pattern symbol |
| `-rules <file>` | reads further rules for single patterns, in lines of the form `<name> <rules>` |
| `-tau <cost>` | the search scheme does not count substitutions of lower cost as errors (default: `auto`) |
| `-no-revcompl` | does not search the reverse complement of each pattern |

- In `-cost` and `-max-ops`, `<from>` restricts the rule to these pattern symbols and `<to>` to these text symbols. If
  several `-cost` rules apply to an operation, the last one is used.
- With `-iupac`, a code in the pattern also matches each IUPAC code of the text that stands only for bases the first
  code stands for. For example, `R` matches `A`, `G` and `R`, and `N` matches every base and every code. Without
  `-iupac`, an IUPAC code matches only itself.
- `-no-revcompl` applies to `-sam`, `-bam`, `-paf`, `-bed` and `-strings`. With these output options, `locate` otherwise
  searches both strands.

#### Scores

A score is a number between 0 and 1 that multiplies one factor for each substitution, insertion and deletion of an
alignment. `-min-score <score>` reports only the occurrences whose score is at least the given value. The option
`-score` selects the factors:

- `cfd`: the CFD score, with the factors of insertions and deletions of
  [Doench et al., Supplementary Table 19](https://doi.org/10.1038/nbt.3437)
- `mit`: the MIT score, which has only factors of substitutions and needs `-d hamming`
- `<file>`: a file with one factor per line, in the format that `move-rb locate -h` describes

An operation without a factor is not allowed. If an occurrence has several alignments with insertions or deletions, its
score is the largest score of these alignments. `-sam`, `-bam` and `-paf` write the score of the reported alignment in
the tag `sc`, and `-bed` writes 1000 times this score.

#### CRISPR off-target search

The option `-crispr <s>[,<b>]` is a short form of the options above. The patterns are guides without the PAM, which is a
short sequence next to every site.

An occurrence has at most `<s>` mismatches, at most `<b>` inserted symbols and at most `<b>` deleted symbols, and at
most `<s>` + `<b>` errors in total. If `<b>` is not given, it is 0. The inserted and deleted symbols are called bulges.

- `-pam <pam>` sets the PAM in IUPAC codes (default: `NGG`). The PAM must occur without errors.
- `-pam-first` states that the PAM precedes the guide. Otherwise, it follows the guide.

With bulges, `locate` reports one occurrence for every occurrence of the PAM next to which the guide has a valid
alignment. This is an occurrence with the fewest errors. `count` supports `-crispr` only without bulges.

For guides of 20 bases, `-crispr` can be combined with `-min-score` and either `-score cfd` or, without bulges,
`-score mit`. A mismatch or bulge whose factor is below the threshold is then not allowed. The PAM has no factor.
`move-rb locate -h` describes which factors apply to bulges.

#### Examples for the error model

```shell
# CRISPR off-target sites of guides followed by NGG, with at most 3 mismatches,
# one inserted and one deleted symbol
move-rb locate -crispr 3,1 -bed sites.bed genome.fa.move-rb-locate guides.fa

# the same with a CFD score of at least 0.2
move-rb locate -crispr 3,1 -score cfd -min-score 0.2 -bed sites.bed genome.fa.move-rb-locate guides.fa

# the same as the first example for guides preceded by TTTV
move-rb locate -crispr 3,1 -pam TTTV -pam-first -bed sites.bed genome.fa.move-rb-locate guides.fa

# no errors in the last 3 positions, at most 2 mismatches in the 12 positions
# before them and at most 4 mismatches in total
move-rb locate -iupac -exact -3: -k 4 -max-ops s=2@-15:-3 -bed sites.bed genome.fa.move-rb-locate guides.fa

# one gap of at most two symbols and at most 2 mismatches
move-rb locate -d edit -k 4 -max-ops s=2 -max-ops o=1 -max-ops i,d=2 -paf out.paf genome.fa.move-rb-locate reads.fa

# bisulfite-converted reads, in which a T of the read also matches a C of the genome
move-rb locate -match T,C -d edit -k 3 -sam out.sam genome.fa.move-rb-locate reads.fq

# substitution costs per position and symbol pair (a score as a sum of costs)
move-rb locate -d hamming -k 70 -cost s=30 -cost s=12@0/A,G -cost s=25@5/C,T -bed sites.bed genome.fa.move-rb-locate guides.fa

# off-target sites with a CFD score of at least 0.2
move-rb locate -iupac -score cfd -min-score 0.2 -bed sites.bed genome.fa.move-rb-locate guides.fa

# off-target sites with an MIT score of at least 0.05
move-rb locate -iupac -score mit -min-score 0.05 -bed sites.bed genome.fa.move-rb-locate guides.fa
```

### Other tools

- `gen-patterns` extracts random substrings of a file and writes them to a patterns file in the Pizza&Chili format.
- `gen-repetitive-text` generates a repetitive text.
- `print-data-structures` builds a data structure for a small input and prints it.

```shell
gen-patterns text.txt 16 10000 patterns.txt
gen-repetitive-text -kind versioned -n 1000000 -sigma 4 text.txt
print-data-structures move-r -t abracadabra
```

## C++ usage

Add Move-r to a CMake project and link the targets of the components that the program uses:

```cmake
add_subdirectory(Move-r/ EXCLUDE_FROM_ALL)
target_link_libraries(<target> PRIVATE move_r)
```

| Target | Component |
| --- | --- |
| `move_r` | `move_r` and its construction |
| `move_rb` | `move_rb` and its construction |
| `move_rb_apm` | the approximate pattern matching of `move_rb` |

Only the compiled parts of the linked components are built.

These documents describe the classes and contain example programs for all of their functions:

- [docs/move-r.md](docs/move-r.md): `move_r`, with construction, counting and locating, access to the BWT and the suffix
  array, matching statistics, MEMs and documents
- [docs/move-rb.md](docs/move-rb.md): `move_rb`, with extension of patterns, approximate pattern matching, MEMs, MUMs,
  matching statistics and documents

## Tests

The tests are built with `-DMOVE_R_BUILD_TESTS=ON`:

```shell
cd build
cmake -DMOVE_R_BUILD_TESTS=ON ..
make
ctest
```

The tests (`build/tests/test-*`) check the functions with random inputs. These environment variables control them:

- `MOVE_R_TEST_SECONDS`: the maximum time per function in seconds (default: 10)
- `MOVE_R_TEST_ITERATIONS`: the maximum number of inputs per function (default: 1000)
- `MOVE_R_TEST_SEED`: the seed of the inputs. A failed test prints its seed; run the test with this seed to repeat its
  inputs.

## References

[1] Takaaki Nishimoto and Yasuo Tabei. Optimal-time queries on bwt-runs compressed indexes.
In 48th International Colloquium on Automata, Languages, and Programming (ICALP), 2021. ([paper](https://arxiv.org/abs/2006.05104))

[2] Nico Bertram, Johannes Fischer and Lukas Nalbach. Move-r: Optimizing the r-index.
In Symposium on Experimental Algorithms (SEA), 2024. ([paper](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.SEA.2024.1))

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

[8] Lukas Nalbach. Balance Schemes: Faster, Arbitrary-k Search Schemes for Approximate Pattern Matching.
arXiv preprint arXiv:2612.46882, 2026. ([paper](https://arxiv.org/abs/2612.46882))

## License

This project is licensed under the MIT License, see [LICENSE](LICENSE). The submodules in [external/](external/) have
their own licenses.
