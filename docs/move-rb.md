# Move-rb in C++

`move_rb<support>` (header `move_rb/move_rb.hpp`) is a bi-directional index of a text T. In contrast to
[`move_r`](move-r.md), it can extend a pattern P on both sides during a search. For this purpose, it contains a Move-r
index of T and one of the reversed text T^R.

The index finds the occurrences of a pattern, also with errors, and the documents that contain a pattern. It also
computes MEMs, MUMs and matching statistics.

The [main README](../README.md#c-usage) describes how to link a program with the library.

Every code block in this document is a complete program. A comment `// -> x` at the end of a line or above a statement
shows the line that the statement prints. A comment `// ~> x` shows an output that depends on the build, e.g. a size.

## Contents

- [Construction](#construction)
- [Storing and loading](#storing-and-loading)
- [Search contexts: extension, locate](#search-contexts-extension-locate)
- [Enumerating extensions](#enumerating-extensions)
- [BWT, suffix array and text](#bwt-suffix-array-and-text)
- [MEMs, MUMs and matching statistics](#mems-mums-and-matching-statistics)
- [Approximate pattern matching](#approximate-pattern-matching)
  - [Search schemes](#search-schemes)
  - [Counting and locating](#counting-and-locating)
  - [Your own search schemes](#your-own-search-schemes)
  - [Error models](#error-models)
  - [Scores](#scores)
  - [Scores of CRISPR guides](#scores-of-crispr-guides)
- [Documents](#documents)

## Construction

The template parameter `support` selects how occurrences are located:

- `_count`: the index only counts occurrences.
- `_locate_one`: the index locates one occurrence per pattern.
- `_locate_move` (default): the index locates all occurrences with the move data structure M_Phi_inv.
- `_locate_rlzsa`: the index locates all occurrences with a relative Lempel-Ziv (RLZ) encoding of the differential
  suffix array.

The construction parameters are those of [`move_r`](move-r.md#construction) (`move_r_params`), and these:

- `context_table_share`: the maximum size of a table with the search contexts of all short patterns, as a fraction of
  the index size (default 0.05; 0: no table). A search starts with a lookup in this table.
- `documents`: the documents of the text (only for `_locate_move` and `_locate_rlzsa`, see [Documents](#documents)).

```cpp
#include <move_rb/move_rb.hpp>

int main()
{
    // from a string
    move_rb<> index("abracadabra");
    // -> 11 5
    std::cout << index.input_size() << " " << index.alphabet_size()
              << std::endl;
    std::cout << format_size(index.size_in_bytes()) << std::endl; // ~> 3000 B

    // with an RLZ of the differential suffix array, without context tables
    move_rb<_locate_rlzsa> index_rlzsa("abracadabra",
        { .context_table_share = 0 });
    std::cout << index_rlzsa.has_context_tables() << std::endl; // -> 0

    // from a file, with at most 2 threads
    std::ofstream("text.txt") << "abracadabra";
    std::string file = "text.txt";
    move_rb<_count> index_file(file, { .input_file = file, .num_threads = 2 });
    std::cout << index_file.num_bwt_runs() << std::endl; // -> 9

    // from a vector of integers
    move_rb<_locate_rlzsa> index_int(
        std::vector<uint32_t>{ 3, 1, 4, 1, 5, 9, 2, 6, 5, 3, 5 });
    auto [ctx, occurs] = index_int.context_of(std::vector<uint32_t>{ 3, 5 });
    // -> 1 9
    std::cout << occurs << " " << ctx.locate_phase().locate()[0] << std::endl;
}
```

## Storing and loading

```cpp
#include <filesystem>
#include <move_rb/move_rb.hpp>

int main()
{
    move_rb<_locate_move> index("abracadabra");

    // the file name the CLI uses: <base>.move-rb<support suffix>
    std::string file = move_rb_index_file_name("abracadabra", _locate_move);
    // -> abracadabra.move-rb-locate
    std::cout << file << std::endl;

    std::ofstream out(file);
    index.serialize(out); // or: index >> out;
    out.close();

    // the support of a stored index
    std::ifstream in(file);
    std::cout << (read_move_rb_support(in) == _locate_move) << std::endl; // -> 1

    // load throws std::runtime_error if the index was built with another
    // support
    move_rb<_locate_move> loaded;
    loaded.load(in); // or: loaded << in;
    in.close();
    std::cout << loaded.input_size() << std::endl; // -> 11

    std::filesystem::remove(file);
}
```

## Search contexts: extension, locate

A search context represents a pattern P. It stores the suffix array interval of P in T and the suffix array interval of
the reversed pattern in T^R. A search starts with an empty context:

- `empty_context<COUNT>()` returns a context that can only count occurrences.
- `empty_context<LOCATE>()` returns a context that can also locate them.

`extend(c, dir)` returns the context of the extended pattern, and whether the extended pattern occurs in T. If it does
not occur, the returned context is not valid.

```cpp
#include <move_rb/move_rb.hpp>

int main()
{
    using index_t = move_rb<_locate_move>;
    index_t index("abracadabra");

    // "c" -> "ca" -> "aca" -> "acad"
    auto [ctx_c, c_occurs] = index.empty_context<LOCATE>().extend('c', RIGHT);
    auto [ctx_ca, ca_occurs] = ctx_c.extend<RIGHT>('a');
    auto [ctx_aca, aca_occurs] = ctx_ca.extend('a', LEFT);
    auto [ctx_acad, occurs] = ctx_aca.extend('d', RIGHT);
    // -> 1 4 1
    std::cout << occurs << " " << ctx_acad.pattern_length() << " "
              << ctx_acad.num_occ() << std::endl;
    std::cout << std::get<1>(ctx_acad.extend('x', LEFT)) << std::endl; // -> 0

    // suffix array intervals of P in T and of the reversed P in T^R
    auto [b, e] = ctx_acad.forward_sa_interval();
    auto [b_R, e_R] = ctx_acad.backward_sa_interval();
    // ~> 6 6 5 5
    std::cout << b << " " << e << " " << b_R << " " << e_R << std::endl;

    // the context of a whole pattern, searched from right to left (starting at
    // the context tables)
    auto [ctx_a, found] = index.context_of(std::string("a"));
    std::cout << found << " " << ctx_a.num_occ() << std::endl; // -> 1 5

    // locate: the occurrence of the sample of the context in O(1) time, then
    // all occurrences one by one
    auto loc = ctx_a.locate_phase();
    std::cout << (loc.sampled_occ() <= 10) << std::endl; // -> 1
    std::cout << loc.num_occ_rem() << std::endl; // -> 5
    uint64_t first = loc.next_occ();
    std::vector<uint48_t> rest = loc.locate();
    std::cout << first + 0 << " " << rest.size() << std::endl; // ~> 10 4

    // all occurrences reported with their suffix array positions
    ctx_a.locate_phase<index_t::_occ_and_sa_pos>().locate(
        [](uint64_t i, uint64_t occ) { std::cout << i << ":" << occ << " "; });
    std::cout << std::endl; // ~> 1:10 2:7 3:0 4:3 5:5

    // relations between contexts: "a" is a prefix of "acad" and a suffix of
    // "aca"
    // -> 1 1
    std::cout << ctx_a.is_prefix_of(ctx_acad) << " "
              << ctx_a.is_suffix_of(ctx_aca) << std::endl;

    // with a counting context, the occurrences are only counted;
    // extend_one_sided maintains the interval of one direction only
    auto [ctx_b, b_occurs] = index.empty_context<COUNT>().extend('b', RIGHT);
    auto [count_ctx, br_occurs] = ctx_b.extend('r', RIGHT);
    std::cout << count_ctx.num_occ() << std::endl; // -> 2
    auto [left_only, abr_occurs] = count_ctx.extend_one_sided<LEFT>('a');
    std::cout << left_only.num_occ_in<LEFT>() << std::endl; // -> 2
}
```

## Enumerating extensions

```cpp
#include <move_rb/move_rb.hpp>

int main()
{
    move_rb<> index("abracadabra");
    auto [ctx_a, occurs] = index.empty_context<COUNT>().extend('a', RIGHT);

    // all symbols c such that "ac" occurs (TERM: also the terminator, reported
    // as TERMINATOR_SYMBOL)
    ctx_a.for_each_extension<RIGHT, NO_TERM>([](uint64_t c, const auto& ext) {
        std::cout << char(c) << ext.num_occ() << " ";
        return true; // false stops the enumeration
    });
    std::cout << std::endl; // -> b2 c1 d1

    // the same with an extend context, here to the left: the symbols c such
    // that "ca" occurs
    auto ext = ctx_a.extend_phase();
    ext.prepare_extend_all<NO_TERM>(LEFT);

    while (ext.can_extend()) {
        char c = char(ext.next_symbol());
        std::cout << c << ext.extend_next().num_occ() << " ";
    }

    std::cout << std::endl; // -> r2 c1 d1
}
```

## BWT, suffix array and text

`forward_index()` returns the [Move-r index](move-r.md) of T, and `backward_index()` returns the one of T^R.

```cpp
#include <move_rb/move_rb.hpp>

int main()
{
    move_rb<_locate_move> index("abracadabra", { .reorder_alphabet = false });

    // the BWT and the suffix array of T and the text
    for (uint8_t c : index.forward_index().BWT_range())
        std::cout << (c == 0 ? '$' : char(c));
    std::cout << std::endl; // -> ard$rcaaaabb
    for (auto s : index.forward_index().SA_range()) std::cout << s << " ";
    std::cout << std::endl; // -> 11 10 7 0 3 5 8 1 4 6 9 2
    for (uint8_t c : index.forward_index().revert()) std::cout << char(c);
    std::cout << std::endl; // -> abracadabra
    // T^R, with 2 threads
    for (uint8_t c : index.backward_index().revert(2)) std::cout << char(c);
    std::cout << std::endl; // -> arbadacarba
}
```

## MEMs, MUMs and matching statistics

These queries find the substrings of a pattern P that occur in T:

- A MEM (maximal exact match) is a substring of P that occurs in T and cannot be extended to the left or right without
  losing its occurrences in T.
- A MUM (maximal unique match) is a MEM that occurs once in T and once in P.
- The matching statistics contain, for each position i of P, the longest substring of P that ends at i and occurs in T.

The functions `report_long_mems` and `report_mums` are in the header `move_r/mems/mems.hpp`. They report the MEMs and
MUMs of at least a minimum length. `report_long_mems` can also search several patterns alternately. This variant has two
further uses:

- It can report the k-MEMs. A k-MEM occurs at least k times in T and cannot be extended without occurring fewer than k
  times.
- If the parameter `report_position` is given, it reports the matching statistics.

```cpp
#include <move_rb/move_rb.hpp>
#include <move_r/mems/mems.hpp>

int main()
{
    using index_t = move_rb<_locate_move>;
    index_t index("the quick brown fox");
    std::string P = "a quick brown cat";

    // MEMs of length at least 3 with one occurrence each
    report_long_mems(index, P, 3, [&](uint64_t pos, uint64_t len, auto& ctx) {
        std::cout << ctx.locate_phase().locate()[0] << std::endl; // -> 3
    });

    // MUMs of length at least 5 (unique_in_text_only = true: unique only in T)
    report_mums(index, P, 5, [&](uint64_t pos, uint64_t len, const auto&) {
        std::cout << pos << "," << len << std::endl; // -> 1,13
    });

    // k-MEMs for k = 2 of several patterns, 2 patterns processed alternately:
    // the substrings that occur at least twice and cannot be extended without
    // occurring fewer than 2 times
    index_t index_2("abracadabra");
    std::vector<std::string> patterns = { "abrax", "xcabra" };
    report_long_mems<COUNT>(index_2, patterns, 2,
        [&](uint64_t j, uint64_t pos, uint64_t len, const auto& ctx) {
            std::cout << j << ":" << patterns[j].substr(pos, len) << "|"
                      << ctx.num_occ() << " "; },
        [](uint64_t j) {}, 2, (const kmer_context_table<index_t>*) nullptr,
        nullptr, 2);
    std::cout << std::endl; // -> 0:abra|2 1:abra|2
}
```

For DNA, the searches can start with a lookup in a `kmer_context_table` (header `move_r/mems/kmer_context_table.hpp`).
This table contains the search contexts of all strings over A, C, G and T up to a length k. It can be passed to the
variant of `report_long_mems` for several patterns.

```cpp
#include <move_rb/move_rb.hpp>
#include <move_r/mems/mems.hpp>

int main()
{
    move_rb<_count> index("ACGTACGTTGACCAGTACGATTACA");
    // all strings of length 1 to 4, 1 thread
    kmer_context_table table(index, 4, 1);
    // ~> 4 10880
    std::cout << table.k() << " " << table.size_in_bytes() << std::endl;

    std::vector<std::string> reads = { "TTACGTACGA", "GGGG" };
    report_long_mems<COUNT>(index, reads, 4,
        [&](uint64_t j, uint64_t pos, uint64_t len, const auto& ctx) {
            std::cout << j << ":" << pos << "," << len << " "; },
        [](uint64_t j) {}, 2, &table);
    std::cout << std::endl; // -> 0:0,4 0:1,5 0:2,7 0:4,6
}
```

## Approximate pattern matching

`move_rb` finds the occurrences of P with at most k errors. Under the Hamming distance, the errors are substitutions.
Under the edit distance, they are substitutions, insertions and deletions.

### Search schemes

The search splits P into parts and searches the parts in several orders. A search scheme defines the number of parts,
these orders and the numbers of errors that are allowed after each part. Without an error model, the parts have equal
lengths. The following functions return a search scheme:

- `default_scheme(k)` returns the scheme that the command-line tools use by default. This is the minU scheme for k = 0,
  ..., 7, the scheme of Columba for k = 8, ..., 13 and `balance_scheme(k)` for larger k.
- `balance_scheme(k)`, `pigeon_hole_scheme(k)`, `suffix_filter_scheme(k)` and `zero_one_scheme(k)` return other built-in
  schemes for k errors.
- `table_scheme(family, k)` returns a scheme of the literature that is given as a table. The families are listed in
  `search_scheme_families`: the minU schemes, the schemes of Columba, of Kianfar et al. and of Kucherov et al., ManBest
  and the 01*0 seeds.
- `parse_search_scheme(text)` reads [your own scheme](#your-own-search-schemes) from a string.

The directory `move_rb/apm/schemes/` contains the headers `default_scheme.hpp`, `search_schemes.hpp` and
`search_scheme_tables.hpp` with these functions.

### Counting and locating

`locate` reports each occurrence as an `aprx_occ_t`, which stores the position, the length and the number of errors of
the occurrence. With the edit distance, the alignment of an occurrence does not start or end with a deletion.

`count_edit_dist` and `count_edit_dist_histogram` count the occurrences that `locate` reports for the edit distance, but
they do not compute the positions. Therefore, they also work with an index that cannot locate. They do not support
[error models](#error-models).

With the edit distance, an occurrence with few errors usually leads to further occurrences that start close to it. `locate`
does not report all of them: for every occurrence with e errors, it reports an occurrence with at most e errors whose
start is at most 2k + 1 positions away. It does not sort the occurrences by their positions.

```cpp
#include <move_rb/move_rb.hpp>

int main()
{
    move_rb<> index("abracadabra");

    // count with at most 1 mismatch, and per number of mismatches
    // -> 2
    std::cout << index.count_hamming_dist("abrx", pigeon_hole_scheme(1))
              << std::endl;
    std::vector<uint64_t> hist = index.count_hamming_dist_histogram(
        std::string("abra"), balance_scheme(1));
    std::cout << hist[0] << " " << hist[1] << std::endl; // -> 2 0

    // locate with at most 1 mismatch: (position, length, errors)
    for (auto occ : index.locate("abrx", balance_scheme(1), HAMMING_DISTANCE))
        std::cout << occ << " ";
    std::cout << std::endl; // ~> (7, 4, 1) (0, 4, 1)

    // locate with at most 1 error under the edit distance; a search scheme
    // from its text representation
    search_scheme_t scheme = parse_search_scheme(
        "p=2 k=1\n{0,1} {0,0} {0,1}\n{1,0} {0,0} {0,1}");
    for (auto occ : index.locate("acda", scheme, EDIT_DISTANCE))
        std::cout << occ << " ";
    std::cout << std::endl; // ~> (3, 3, 1) (5, 3, 1)

    // with a CIGAR per suffix array interval (= match, X mismatch,
    // I insertion, D deletion)
    std::vector<aprx_occ_t<CIGAR>> occs;
    auto cigars = index.locate<CIGAR>(std::string("abda"),
        suffix_filter_scheme(1), EDIT_DISTANCE, occs);
    for (auto& occ : occs) {
        std::cout << occ.pos() << ":";
        for (auto& run : cigars[occ.cig_idx])
            std::cout << run.len << run.code();
        std::cout << " ";
    }
    std::cout << std::endl; // ~> 5:1=1I2= 7:2=1X1= 0:2=1X1=

    // the occurrences with the fewest errors (at most 3)
    std::vector<aprx_occ_t<>> best;
    uint64_t errors = locate_best(3, 0, best,
        [&](uint64_t k, std::vector<aprx_occ_t<>>& occ) {
            index.locate(std::string("dacab"), balance_scheme(k),
                EDIT_DISTANCE, occ);
        });
    std::cout << errors << " " << best.size() << std::endl; // ~> 2 2
}
```

### Your own search schemes

`parse_search_scheme` reads a scheme from a string. The first line is `p=<parts> k=<errors>`. Each of the following
lines describes one search as `{pi} {L} {U}`. Here, `pi` is the order in which the parts are searched, and `L` and `U`
are the bounds for the number of errors after each step.

For the edit distance, a scheme must be complete. This means that, for each distribution of at most k errors over the
parts and the boundaries between adjacent parts, at least one search accepts this distribution.

A search accepts a distribution if, after each step, the number of errors in the parts that it has searched so far lies
within the bounds of this step.

Each error is counted in one part:

- An error inside a part is counted in this part.
- A deletion of text symbols between two adjacent parts is counted in the part that the search matches later.

The built-in schemes and the tables are complete.

With the edit distance, a search can replace a partial alignment by a cheaper one that falls below a lower bound.
Another search must then find the occurrence. Without an error model, the search uses lower bounds of 0 unless
`search_scheme_t::edit_lower_bounds` is set.

`parse_search_scheme` and the scheme generators set `edit_lower_bounds` for nested lower bounds
(`has_nested_lower_bounds`). Consider the ranges of parts searched up to each step with a positive lower bound,
across all searches. The bounds are nested if, for every pair of ranges, one contains the other.

`table_scheme` also sets the flag for the tables of `min-u`, `kucherov-k+1`, `kucherov-k+1-greedy`, `kucherov-k+2`,
`kucherov-k+2-greedy` and `man-best`. With an error model, the flag lets the edit-distance search replace partial
alignments without checking the lower bounds on the replacement. The search still checks the applicable bounds
before continuing to the next part.

### Error models

An error model (`apm_model_t`, header `move_rb/apm/model/model.hpp`) replaces the rule that each error has cost 1. It
can contain:

- costs of substitutions, insertions, deletions and gap openings, for single symbols and for ranges of P (a gap opens at
  its first operation)
- upper bounds on the number of operations in a range
- symbol classes, i.e., pattern symbols that match several text symbols
- the rule that IUPAC codes match the bases they stand for

The class `apm_costs_t` (header `move_rb/apm/model/costs.hpp`) compiles a model for a pattern. The number of errors of a
reported occurrence is then its cost.

```cpp
#include <move_rb/move_rb.hpp>

int main()
{
    move_rb<> index("abracadabra");

    // the cost of an insertion or a deletion is 2, the last two symbols of P
    // have no errors, the cost of an occurrence is at most 2
    apm_model_t model;
    model.costs.push_back(parse_apm_cost_rule("i,d=2"));
    model.costs.push_back(parse_apm_cost_rule("s,i,d=inf@-2:"));
    std::string P = "acxda";
    apm_costs_t costs(model, P, "", false, 2, EDIT_DISTANCE,
        index.forward_index().map_int());

    apm_params_t params;
    params.costs = &costs;
    auto occs = index.locate(P, balance_scheme(costs.max_errors()), EDIT_DISTANCE,
        params);
    for (auto occ : occs) std::cout << occ << " ";
    std::cout << std::endl; // -> (3, 5, 1)
}
```

An alignment is valid if the model allows it and its cost is at most the given bound. With the edit distance, many valid
alignments can lie close to each other. `locate` selects the occurrences that it reports as follows, without sorting them
by their positions:

- If the last symbol of P cannot have an error (`apm_costs_t::exact_last`, e.g. with the rule `s,i,d=inf@-1:`), it
  reports one occurrence for every text position at which a valid alignment ends. The occurrence has the smallest cost
  of these alignments.
- Otherwise, if the first symbol of P cannot have an error (`apm_costs_t::exact_first`), it reports one occurrence for
  every text position at which a valid alignment starts.
- Otherwise, it reports, for every valid alignment, an occurrence with at most the same cost. The start of this
  occurrence is at most 2e + 1 positions away from the start of the alignment, where e is `apm_costs_t::max_errors()`,
  and no separator of the sequences lies between the occurrence and the alignment.

### Scores

A model can also contain a score between 0 and 1 (`apm_score_t`), so that only occurrences with a sufficient score are
reported. The score of an alignment is the product of one factor per substitution and, with the edit distance, one
factor per insertion and per deletion (`bulge_factors`). An operation without a factor is not allowed.

The factor of an operation depends on its position in P and on its symbols:

- A substitution has the position of the substituted symbol of P.
- An insertion (a symbol of P that is absent from the text) has the entry `(position, symbol of P, '-')` with the
  position of this symbol.
- A deletion (a text symbol that is absent from P) has the entry `(position, '-', text symbol)` with the position of the
  symbol of P to its right.

`parse_apm_score` reads the factors of a score:

- `cfd`: the CFD score, with the factors of insertions and deletions of Doench et al., Supplementary Table 19
- `mit`: the MIT score. It is also divided by the square of the number of substitutions and by a term that depends on
  their mean distance.
- a file with a table of factors. The lines with a dash are factors of insertions and deletions.

`set_apm_min_score` sets the threshold of the score and returns the cost bound for the search. `locate` then reports the
occurrences whose score is at least the threshold. If an occurrence has several alignments with insertions or deletions,
its score is the largest score of these alignments. The CIGAR is that of the cheapest alignment with a score of at least
the threshold.

With the edit distance, every factor of an insertion or a deletion must be at most the threshold to the power of 1/682.
Otherwise, `set_apm_min_score` throws an exception.

### Scores of CRISPR guides

The pattern of a CRISPR off-target search consists of a guide and a PAM, but the score applies only to the guide.
Therefore, `apm_score_t::guide_offset` sets the position of the first guide symbol in the pattern. The positions of all
factors are then counted from this symbol, starting at 0.

With `guide_offset`, the factors do not set costs. A substitution with a factor has cost 1, and an insertion or a
deletion has the cost of the model. An operation is not allowed if it has no factor or if its factor is below
`min_score`.

In this context, an insertion or a deletion is called a bulge. For guides of 20 bases, a bulge at the first guide
position has factor 1, and so has a deletion after the last guide symbol. These bulges still count toward the limit of
the bulges.

The bulge factors can also be used with the MIT score, whose two divisors then also count the bulges.

## Documents

A text can consist of several documents, e.g. the records of a FASTA file. The index can find the documents that contain
a pattern. For this purpose, the construction parameter `documents` takes a `document_map`. It contains the starting
positions of ranges of the text and the document of each range.

Only an index that locates all occurrences (`_locate_move` or `_locate_rlzsa`) stores the documents.

`document_query` (header `move_r/documents/documents.hpp`) lists, counts and ranks the documents that contain a pattern.
It computes them from the located occurrences of the pattern. For this purpose, each query takes a function `source`.
The query calls `source(report)`, and `source` has to call `report(document)` for the document of every occurrence.

```cpp
#include <move_rb/move_rb.hpp>
#include <move_r/documents/documents.hpp>

int main()
{
    // three documents, separated by '#'
    std::string text = "ACGTTA#ACGTCA#TTACGA";
    document_map docs({ 0, 7, 14 }, { 0, 1, 2 }, { "d0", "d1", "d2" });
    move_rb<_locate_move> index(text, { .documents = &docs });
    // -> 1 3
    std::cout << index.has_documents() << " "
              << index.documents().num_documents() << std::endl;

    auto [ctx, occurs] = index.context_of(std::string("ACG"));
    if (!occurs) return 1;
    // the documents of the occurrences of "ACG"
    auto source = [&](auto&& report) {
        ctx.locate_phase().locate([&](uint64_t occ) { report(docs.document_of(occ)); });
    };
    document_query query(index.documents());

    query.list_from(source, [&](uint64_t d) {
        std::cout << docs.name(d) << " ";
    });
    std::cout << std::endl; // -> d0 d1 d2
    std::cout << query.count_from(source) << std::endl; // -> 3

    // the documents with the numbers of occurrences of "TA", and the
    // document with the most occurrences
    auto [ctx_ta, ta_occurs] = index.context_of(std::string("TA"));
    if (!ta_occurs) return 1;
    auto source_ta = [&](auto&& report) {
        ctx_ta.locate_phase().locate([&](uint64_t occ) { report(docs.document_of(occ)); });
    };
    query.list_with_frequencies_from(source_ta, [&](uint64_t d, uint64_t f) {
        std::cout << docs.name(d) << ":" << f << " ";
    });
    std::cout << std::endl; // -> d0:1 d2:1
    query.top_k_from(source_ta, 1, [&](uint64_t d, uint64_t f) {
        std::cout << docs.name(d) << ":" << f << std::endl; // -> d0:1
    });
}
```
