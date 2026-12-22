# Move-rb in C++

`move_rb<support>` (header `move_rb/move_rb.hpp`) is the bi-directional index of a text T: a move-r index of T and one
of the reversed text T^R. A search context of a pattern P can be extended by a symbol on both sides. With the index,
patterns are matched approximately with search schemes, and the documents containing a pattern are listed. Link your
target with `move_r` (see the [main README](../README.md#c-usage)).

Every block below is a complete program. A comment `// -> x` at the end of a line or on the line above a statement
shows the line the statement prints, `// ~> x` an output that depends on the build (e.g. a size).

## Contents

- [Construction](#construction)
- [Storing and loading](#storing-and-loading)
- [Search contexts: extension, locate](#search-contexts-extension-locate)
- [Enumerating extensions](#enumerating-extensions)
- [BWT, suffix array and text](#bwt-suffix-array-and-text)
- [MEMs, MUMs and matching statistics](#mems-mums-and-matching-statistics)
- [Approximate pattern matching](#approximate-pattern-matching)
- [Documents](#documents)

## Construction

The template parameter `support` is `_count`, `_locate_one` (one occurrence per pattern), `_locate_move` (default;
locate with M_Phi_inv) or `_locate_rlzsa` (locate with an RLZ of the differential suffix array).

The construction parameters are those of move-r (`move_r_params`, see [move-r.md](move-r.md#construction)) and these:

- `context_table_share`: the maximum size of a table of the search contexts of all short patterns, at which a search
  starts, as a fraction of the index size (default 0.05; 0: no table);
- `context_tables_single_length`: with `true`, the table is stored for one pattern length only;
- `documents`: the documents of the text (`_locate_move` and `_locate_rlzsa` only, see [Documents](#documents)).

```cpp
#include <move_rb/move_rb.hpp>

int main()
{
    // from a string
    move_rb<> index("abracadabra");
    // -> 11 5
    std::cout << index.input_size() << " " << index.alphabet_size()
              << std::endl;
    std::cout << format_size(index.size_in_bytes()) << std::endl; // ~> 83 KB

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
    bool occurs;
    auto ctx = index_int.context_of(std::vector<uint32_t>{ 3, 5 }, occurs);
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

A search context stores the suffix array interval of P in T and of the reversed P in T^R. `empty_context<COUNT>()`
returns a context that only counts, `empty_context<LOCATE>()` one that can also locate. `extend(c, dir)` returns the
extended context and whether the extended pattern occurs (if not, the returned context is not valid).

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
    bool found;
    auto ctx_a = index.context_of(std::string("a"), found);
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

`forward_index()` returns the move-r index of T (see [move-r.md](move-r.md)) and `backward_index()` the one of T^R.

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

A MEM (maximal exact match) of P is a substring of P that occurs in T and cannot be extended to the left or right
without losing its occurrences in T; a MUM is a MEM that occurs once in T and once in P. `report_long_mems` and
`report_mums` (header `move_r/mems/mems.hpp`) report the MEMs and MUMs of at least a minimum length with extensions
only; the batched `report_long_mems` searches several patterns alternately, also reports the k-MEMs, and with the
parameter `report_position` reports the matching statistics: for each position i of P, the longest substring of P that
ends at i and occurs in T.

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

For DNA, with a table of the search contexts of all strings over A, C, G, T up to a length k (`kmer_context_table`,
header `move_r/mems/kmer_context_table.hpp`), the batched `report_long_mems` starts each search with one lookup.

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

The occurrences of P with at most k errors under the Hamming distance (substitutions) or the edit distance
(substitutions, insertions and deletions) are found with a search scheme (header `move_rb/apm/schemes/search_schemes.hpp`): P is
split into parts, which are searched in several orders. The built-in schemes for k errors are `default_scheme(k)`,
`balance_scheme(k)`, `pigeon_hole_scheme(k)`, `suffix_filter_scheme(k)` and `zero_one_scheme(k)`. The schemes of the
literature that are given as tables (header `move_rb/apm/schemes/search_scheme_tables.hpp`: the minU schemes, the schemes of Columba,
of Kianfar et al. and of Kucherov et al., ManBest and the 01*0 seeds) are returned by `table_scheme(family, k)` for the
families in `search_scheme_families`. `default_scheme(k)` (header `move_rb/apm/schemes/default_scheme.hpp`) is the default of the
command-line tools: the minU scheme for k = 0, ..., 7, the scheme of Columba for k = 8, ..., 13 and `balance_scheme(k)`
for larger k. `parse_search_scheme` reads a scheme from its text (a line `p=<parts> k=<errors>` followed by one line
`{pi} {L} {U}` per search, as in the tables). A scheme of your own must be complete for the edit
distance: for every distribution of at most k errors over the parts and the boundaries of adjacent parts, some search
accepts the numbers of errors it counts per part (after each step, their sum over the parts matched so far lies within
the bounds of the step). An error inside a part is counted in this part; a deletion of text symbols between the last
symbol of a part and the first symbol of the next part is counted in the one of the two parts that the search matches
later. The built-in schemes and the tables are complete. An occurrence (`aprx_occ_t`) stores its
position, its length and its number of errors; with the edit distance, its alignment does not start or end with a
deletion. For the edit distance, `count_edit_dist` and `count_edit_dist_histogram` count the occurrences that `locate`
reports without computing their positions (also with an index that cannot locate, without an error model); the
command-line tool filters the occurrences of `locate` by their positions, so it can report fewer. A pattern is split
into p parts of equal length, where p is the number of parts of the scheme.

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
    std::cout << std::endl; // -> (0, 4, 1) (7, 4, 1)

    // locate with at most 1 error under the edit distance; a search scheme
    // from its text representation
    search_scheme_t scheme = parse_search_scheme(
        "p=2 k=1\n{0,1} {0,0} {0,1}\n{1,0} {0,0} {0,1}");
    for (auto occ : index.locate("acda", scheme, EDIT_DISTANCE))
        std::cout << occ << " ";
    std::cout << std::endl; // -> (3, 3, 1) (5, 3, 1)

    // with a CIGAR per suffix array interval (= match, X mismatch,
    // I insertion, D deletion)
    std::vector<aprx_occ_t<CIGAR>> occs;
    auto cigars = index.locate<CIGAR>(std::string("acdab"),
        suffix_filter_scheme(1), EDIT_DISTANCE, occs);
    for (auto& occ : occs) {
        std::cout << occ.pos() << ":";
        for (auto& run : cigars[occ.cig_idx])
            std::cout << run.len << run.code();
        std::cout << " ";
    }
    std::cout << std::endl; // -> 3:2=1D3= 5:1=1I3=

    // the occurrences with the fewest errors (at most 3)
    std::vector<aprx_occ_t<>> best;
    uint64_t errors = locate_best(3, 0, best,
        [&](uint64_t k, std::vector<aprx_occ_t<>>& occ) {
            index.locate(std::string("dacab"), balance_scheme(k),
                EDIT_DISTANCE, occ);
        });
    std::cout << errors << " " << best.size() << std::endl; // ~> 2 5
}
```

Instead of unit costs, an error model (header `move_rb/apm/model/model.hpp`) can be used: costs of substitutions,
insertions, deletions and gap openings (at the first operation of a gap) per range of P and per symbol, upper bounds on
the number of operations in a range, symbol classes and IUPAC codes. It is compiled for a pattern; the cost of an
occurrence is reported as its error count. With the edit distance, `locate` reports the occurrences of a model in
increasing order of their positions: if no error is possible at the last symbol of P (`apm_costs_t::exact_last`, e.g.
with the rule `sid=inf@-1:`), one occurrence for every text position at which a valid alignment ends, with the smallest
cost of these alignments; else if no error is possible at the first symbol of P (`apm_costs_t::exact_first`), one for
every position at which a valid alignment starts; otherwise, for every valid alignment, an occurrence with at most its
cost that starts at most 2e + 1 positions away from it, where e is `apm_costs_t::max_errors()`.

A model can also have a score in [0, 1] (`apm_score_t`), which multiplies one factor per substitution, by its position
in P and its symbols, and with the edit distance one factor per insertion and per deletion (`bulge_factors`). The factor
of an insertion (a symbol of P absent from the text) is `(position, symbol of P, '-')` with the position of this symbol,
and the factor of a deletion (a text symbol absent from P) is `(position, '-', text symbol)` with the position of the
symbol of P to its right. `parse_apm_score` reads the published factors of the CFD score (`cfd`, with the factors of
insertions and deletions of Doench et al., Supplementary Table 19), those of the MIT score (`mit`), which also divides
by the square of the number of substitutions and by a term of their mean distance, or a table of a file, whose lines
with a dash are factors of insertions and deletions. `set_apm_min_score` sets the threshold of the score and returns the
cost bound of the search, which restricts the product of the factors: a cost is the logarithm of a factor, scaled such
that the threshold has the cost 65534, the largest cost an occurrence stores, or with the edit distance 682, the largest
number of errors of its search, and rounded down. With the edit distance, every factor of an insertion or a deletion
must have a cost of at least 1 (at most the threshold to the power of 1/682), else `set_apm_min_score` throws, so that a
valid alignment has at most 682 of them; the cost of a deletion depends on the deleted symbol
(`apm_costs_t::del(b, r)`). The search then reports the occurrences whose exact score reaches the threshold
(`apm_costs_t::score_reaches`); with insertions and deletions, the score of an occurrence is the largest score of its
alignments. An operation that no factor applies to is not allowed.

`apm_score_t::guide_offset` restricts a score to a guide in the pattern: it is the position of the first guide symbol
in the pattern, and the positions of all factors are counted from there (starting at 0). With `guide_offset`, the
factors do not set costs (a substitution with a factor has cost 1, an insertion or a deletion has the cost of the
model), and a substitution or a bulge (an insertion or a deletion) without a factor of at least `min_score` is not
allowed. The bulge factors can be used with a product score and with the MIT score, whose divisors then also count the
bulges.

With `-crispr` and `-score cfd`, the CLI uses the bulge factors of Doench et al.; with `-score mit`, it allows no
bulges. For 20-base guides, a bulge at the first guide position and a DNA bulge after the last guide symbol have factor
1; they count toward the limit of the bulges. Without `-crispr`, `-score cfd` and `-score <file>` work with `-d edit` at
the positions of the pattern, and `-score mit` needs `-d hamming`. With a score of insertions and deletions,
`apm_costs_t::align_with_counters` computes the cheapest valid alignment with a banded dynamic program that stores
labels of the cost, the counters and the product of the factors in its cells. It reuses the columns of the common prefix of consecutive strings, and the CIGAR is that of the
cheapest alignment whose score reaches the threshold.

```cpp
#include <move_rb/move_rb.hpp>

int main()
{
    move_rb<> index("abracadabra");

    // the cost of an insertion or a deletion is 2, the last two symbols of P
    // have no errors, the cost of an occurrence is at most 2
    apm_model_t model;
    model.costs.push_back(parse_apm_cost_rule("id=2"));
    model.costs.push_back(parse_apm_cost_rule("sid=inf@-2:"));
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

## Documents

With `documents` (a `document_map`: the starting positions of ranges of the text and the document of each range), an
index that locates all occurrences (`_locate_move` or `_locate_rlzsa`) stores the documents of the text. There is no
document array: the document of a suffix array position is the document of the text position the suffix array stores
there. `document_query` (header `move_r/documents/documents.hpp`) lists, counts and ranks the documents containing a
pattern from its located occurrences: the documents are passed to each query as a function `source`, called as
`source(report)`, that calls `report(document)` for the document of every occurrence.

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

    bool occurs;
    auto ctx = index.context_of(std::string("ACG"), occurs);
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
    auto ctx_ta = index.context_of(std::string("TA"), occurs);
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
