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
 * @file query_cli.tpp
 * @brief the approximate queries of move-rb: printing and reading their options, building the search schemes and
 *        running the queries of a patterns file
 */

#ifndef MOVE_R_MOVE_RB_APM_QUERY_CLI_TPP
#define MOVE_R_MOVE_RB_APM_QUERY_CLI_TPP

#include <move_rb/apm/query_cli.hpp>

inline void print_apm_search_options(help_printer& h, bool locate)
{
    h.option("-k <errors>", "integer in [0, " + std::to_string(max_apm_errors) + "] (default: "
        + std::to_string(apm_query_cli_t().max_errors) + ")", "the maximum number of errors");
    h.option("-d <distance>", "hamming | edit (default: hamming)", "edit: k <= "
        + std::to_string(max_edit_errors) + "; an alignment does not start or end with a deletion; a pattern whose error "
        "model allows no insertion and no deletion (e.g. with -score <file> without factors of insertions and "
        "deletions) is searched as with hamming" + (locate ? ""
        : "; counts the occurrences that locate finds before it filters them by their positions (without an error "
        "model)"));
    std::string tables;

    for (const search_scheme_family_t& family : search_scheme_families) {
        tables += std::string(tables.empty() ? "" : ", ") + std::string(family.name) + " (" + table_errors(family) + ")";
    }

    h.option("-scheme <scheme>", "default | balance | pigeon-hole | suffix-filter | 01 | <table> | <file> (default: "
        + std::string(default_scheme_name) + ")", "the search scheme (with a file, k is read from the file, and the "
        "scheme must be complete as defined in docs/move-rb.md, section Approximate pattern matching)\n"
        "default: the minU scheme for k <= 7, the scheme of Columba for 8 <= k <= 13 and balance for k > 13\n"
        "<table>: a scheme of the literature given as a table (see include/move_rb/apm/schemes/search_scheme_tables.hpp), for the "
        "given k: " + tables);
    h.option("-bestmap", "", "increase the number of errors from 0 up to k until an occurrence is found and report "
        "only the occurrences with the fewest errors");
    h.option("-strata <strata>", "integer >= 0 (default: " + std::to_string(apm_query_cli_t().bestmap_strata) + ")",
        "with -bestmap: also report the occurrences with up to this many more errors");
}

inline void print_apm_model_options(help_printer& h, bool locate)
{
    h.group("error model (by default, each error has cost 1; an alignment is valid if its total cost is at most k)");
    h.option("-cost <rule>", "<ops>=<cost>[@<range>][/<from>,<to>], repeatable", "set the cost of the operations "
        "<ops> in <range> (<from>: pattern symbols, for s, i and oi; <to>: text symbols, for s, d and od; empty: all); "
        "where rules overlap, the later one applies");
    const uint64_t smallest_lane_bound = (uint64_t(1) << (apm_min_counter_lane_bits - 1)) - 1;
    const std::string per_word = std::to_string(apm_counter_word_bits) + " / w";
    h.option("-max-ops <counter>", "<ops>=<n>[@<range>][/<from>,<to>], n <= " + std::to_string(apm_max_counter_bound) + ", repeatable",
        "at most n of the operations <ops> in <range> (symbols as for -cost); a query has at most " + std::to_string(apm_wide_counter_words)
        + " * (" + per_word + ") counters with n > 0, where w is the number of bits of its largest n plus 1, but at "
        "least " + std::to_string(apm_min_counter_lane_bits) + " (" + std::to_string(apm_max_counters) + " counters if "
        "every n is at most " + std::to_string(smallest_lane_bound) + "); with more than " + per_word + " counters, "
        "the counters of an alignment take " + std::to_string(apm_wide_counter_words * apm_counter_word_bits)
        + " instead of " + std::to_string(apm_counter_word_bits) + " bits");
    h.option("-exact <range>", "", "no errors in <range> (as -cost s,i,d=inf@<range>)");
    h.option("-score <score>", "cfd | mit | <file>", "a score in [0, 1] that multiplies one factor per substitution, "
        "by its position in the pattern and its symbols, and with -d edit one factor per insertion, by its position and "
        "the inserted pattern symbol, and per deletion, by the position to its right and the deleted text symbol; it "
        "needs -min-score, and an operation that no factor applies to is not allowed; a gap of several symbols has the "
        "product of the factors of its symbols\n"
        "cfd: the CFD score of Doench et al., with the factors of insertions and deletions of their Supplementary Table "
        "19; mit: the MIT score of Hsu et al., which also divides by the square of the number of substitutions and by a "
        "term of their mean distance; it has factors only of substitutions and needs -d hamming\n"
        "<file>: a file with one line \"<position> <pattern symbol> <text symbol> <factor>\" per substitution, "
        "\"<position> <pattern symbol> - <factor>\" per insertion and \"<position> - <text symbol> <factor>\" per "
        "deletion before the pattern symbol at <position>\n"
        "Positions start at 0. Without -crispr, they are those of the pattern (cfd and mit have factors for the first "
        "20 positions, cfd for insertions and deletions from position 1). With -crispr, they are those of the guide, and "
        "mit needs <b> = 0. With cfd and <b> > 0, an RNA bulge (a guide base "
        "absent from the text) is an insertion and a DNA bulge (a text base absent from the guide) a deletion; for a "
        "guide of 20 bases, a bulge at the first guide position and a DNA bulge after the last guide base have factor "
        "1.");
    h.option("-min-score <score>", "a number in (0, 1]", "with -score: report the occurrences whose score is at least "
        "this. Without -crispr, the search restricts the product of the factors, whose logarithm is a sum of costs, so "
        "-k is the cost of this threshold and must not be given; with -score mit, the two further divisors also "
        "restrict the number of substitutions; with -d edit, the factor of an insertion or a deletion must be at most "
        "this threshold to the power of 1/" + std::to_string(max_edit_errors) + ", so that an occurrence has at most "
        + std::to_string(max_edit_errors) + " insertions and deletions. With -crispr, -k is <s> + <b>, and a "
        "substitution or a bulge whose factor is below this threshold is not allowed. The reported occurrences are "
        "those with an exact score of at least the threshold; with insertions and deletions, the score of an occurrence is "
        "the largest score of its alignments.");
    h.option("-match <class>", "<from>,<to>[@<range>], repeatable", "a pattern symbol in <from> also matches the text "
        "symbols in <to>");
    h.option("-rules <file>", "a path", "a file with one line \"<name> <rules>\" per pattern: the rules (-cost, -max-ops, "
        "-exact and -match with their values, separated by white space) apply to the pattern <name> after those of the "
        "command line");
    h.option("-iupac", "", "an IUPAC code in a pattern matches each of its bases and each IUPAC code of the text that "
        "stands only for such bases (R matches A, G and R, and N matches every base and every code); otherwise, an IUPAC "
        "code matches only itself");
    h.option("-qual", "", "FASTQ patterns: the cost of substituting a pattern symbol is its Phred quality Q from the "
        "quality line of the FASTQ record (the character Q + 33), unless a rule of -cost applies to it");
    h.option("-tau <cost>", "auto | integer >= 1 (default: auto)", "a substitution with a lower cost is not counted "
        "as an error in the search scheme, but its cost is added to the cost of the alignment\n"
        "auto: chosen per pattern such that the error-free part of a search has, on average, as many positions as "
        "possible at which every other text symbol counts as an error");

    h.text(std::string("<ops>: comma-separated list of s (substitution), i (insertion: a pattern symbol absent from the "
        "text), d (deletion: a text symbol absent from the pattern), oi (opening a gap of insertions), od (opening a gap of "
        "deletions) and o (both openings; a gap opens at its first operation); <cost>: an integer, or inf (the operation is not allowed). <range>: <a>:<b>, <a>:, "
        ":<b> or <i>, positions of the pattern") + (locate ? " (of the read with -sam, -bam or -paf)" : "")
        + "; negative values are counted from the end (-5: the last 5 symbols). With an error model, the cost of an "
        "occurrence is reported as its number of errors"
        + (locate ? " (with -sam, -bam or -paf: in the tag AS, see -tags). With -d edit, for every valid alignment, an "
        "occurrence with at most the same cost is reported "
        "whose start is at most 2e + 1 positions away from the start of the alignment, where e is the largest number "
        "of errors in a valid alignment. If no error is possible at the last symbol of the pattern (e.g. with -exact "
        "-1:), one occurrence is reported for every text position at which a valid alignment ends instead (on the "
        "reverse strand with -sam, -bam or -paf: starts), with the smallest cost of these alignments; if none is possible at "
        "its first symbol, one for every position at which one starts (on the reverse strand: ends)." : "."));
}

inline void print_crispr_options(help_printer& h, bool locate)
{
    const crispr_options_t defaults;
    h.group("CRISPR off-target search (a short form of the options of the error model)");
    h.option("-crispr <s>" + std::string(locate ? "[,<b>]" : ""), "integers" + std::string(locate ? " (default of <b>: "
        + std::to_string(defaults.max_bulges) + ")" : ""), std::string("the patterns are guides without the PAM; ")
        + (locate ? "locate" : "count") + " the occurrences of each guide next to an occurrence of the PAM with at most "
        "<s> mismatches" + (locate ? ", at most <b> symbols of the guide absent from the text (RNA bulges), at most <b> "
        "symbols of the text absent from the guide (DNA bulges) and at most <s> + <b> errors in total; with bulges, one "
        "occurrence is reported for every occurrence of the PAM next to which the guide has a valid alignment, with "
        "the fewest errors" : "") + "\n"
        "It adds the PAM to each pattern and sets -iupac, -exact <PAM> and " + (locate ? "-d edit -k <s + b> -max-ops s=<s> "
        "-max-ops i=<b> -max-ops d=<b>, or -k <s> if <b> = 0" : "-k <s>") + ". -cost, -max-ops, -match and -rules can restrict the "
        "errors further; their positions refer to the pattern with the PAM.");
    h.option("-pam <pam>", "IUPAC codes (default: " + defaults.pam + ")", "with -crispr: the PAM");
    h.option("-pam-first", "", "with -crispr: the PAM precedes the guide instead of following it (e.g. -pam TTTV for Cas12a)");
}

inline void print_apm_output_options(help_printer& h, bool locate, const std::string& built_with)
{
    if (locate) {
        h.option("-sam <file>", "a path", "write the occurrences in SAM format, one record per occurrence "
            "(index built with " + built_with + ")");
        h.option("-bam <file>", "a path", "write the records of -sam in BAM format (compressed); can be combined with -sam");
        h.option("-paf <file>", "a path", "write the occurrences in PAF format, one line per occurrence (index built "
            "with " + built_with + "); can be combined with -sam and -bam");
        h.option("-bed <file>", "a path", "write the occurrences in BED format (0-based half-open intervals; index "
            "built with " + built_with + "); can be combined with -sam, -bam and -paf; the score of a record is 1000 times "
            "that of -score, or 0");
        h.option("-tags <list>", "tags separated by commas, or none (default: " + alignment_tag_list(default_alignment_tags) + ")",
            "with -sam, -bam or -paf: the tags of the records\n"
            "NM: the number of errors; AS (only with -cost or -qual): the negative cost; sc (only with -score): the score "
            "of the alignment; MD (not with -paf or -no-cigar): the text symbols at the mismatches and deletions; NH (not "
            "with -paf): the number of occurrences of the read; HI (not with -paf): the number of the record among those of "
            "the read, starting with 1");
        h.option("-bam-level <level>", "integer in [0, " + std::to_string(max_bgzf_level) + "] (default: "
            + std::to_string(default_bgzf_level) + ")", "with -bam: the level of the compression; 0: no compression, higher levels: "
            "a smaller file and a longer time");
        h.option("-no-seq", "", "with -sam or -bam: do not write the read (SEQ) and its qualities (QUAL), which else only the "
            "primary record of the read contains");
        h.option("-primary-only", "", "with -sam or -bam: write only the primary record of each read (an occurrence with the fewest "
            "errors)");
        h.option("-no-cigar", "", "with -sam, -bam or -paf: do not write CIGARs");
        h.option("-strings <file>", "a path", "write one line per alignment of a read on a strand (index built with "
            + built_with + "): the name of the read, the strand, the text string, the number of errors (with -cost "
            "or -qual, the cost), the CIGAR, the number of occurrences, the number of sequences that contain one and, with "
            "-score, the score of the alignment; occurrences with the same CIGAR "
            "share a line, and a text symbol that matches through a class (-match, -iupac) is written as the read "
            "symbol");
        h.option("-strings-names", "", "with -strings: also write the names of these sequences, separated by commas");
    } else {
        h.option("-histogram <file>", "a path", "write one line \"<name>\\t<c_0>\\t<c_1>...\\t<c_k>\" per pattern, c_e = "
            "the number of occurrences with e errors");
    }
}

// returns the cost rule of -exact <range>
inline apm_cost_rule_t exact_rule(const std::string& range)
{ return apm_cost_rule_t{.ops = APM_SUB | APM_INS | APM_DEL, .cost = apm_forbidden, .range = parse_apm_range(range)}; }

// reads the file of -rules (see apm_query_cli_t::pattern_models)
inline void read_pattern_models(const std::string& path, apm_query_cli_t& apm)
{
    std::ifstream in(path);
    if (!in) throw usage_error("-rules: cannot read " + path);
    std::string line;

    for (uint64_t line_number = 1; std::getline(in, line); line_number++) {
        std::istringstream words(line);
        std::string name, option, value;
        if (!(words >> name)) continue;
        apm_model_t& rules = apm.pattern_models[name];

        try {
            while (words >> option) {
                if (!(words >> value)) throw std::runtime_error(option + " has no value");
                if (option == "-cost") rules.costs.emplace_back(parse_apm_cost_rule(value));
                else if (option == "-max-ops") rules.counters.emplace_back(parse_apm_counter(value));
                else if (option == "-exact") rules.costs.emplace_back(exact_rule(value));
                else if (option == "-match") rules.classes.emplace_back(parse_apm_class(value));
                else throw std::runtime_error("unknown rule " + option);
            }
        } catch (const std::exception& error) {
            throw usage_error("-rules: " + path + ", line " + std::to_string(line_number) + ": " + error.what());
        }
    }
}

inline bool read_apm_query_option(cli_arguments& args, const std::string& option, apm_query_cli_t& apm)
{
    // reads the value of an option of the error model with parse
    auto read_model_option = [&](auto parse) {
        const std::string value = args.value(option);

        try {
            parse(value);
        } catch (const std::exception& error) {
            throw usage_error(option + ": " + error.what());
        }
    };

    apm_model_t& model = apm.apm_model;

    if (option == "-d") {
        const std::string metric = args.value(option);
        if (metric == "hamming") apm.metric = HAMMING_DISTANCE;
        else if (metric == "edit") apm.metric = EDIT_DISTANCE;
        else throw usage_error("-d expects hamming or edit");
        apm.metric_given = true;
    } else if (option == "-scheme") {
        apm.scheme_name = args.value(option);
    } else if (option == "-k") {
        apm.max_errors = args.integer(option, 0, max_apm_errors);
        apm.max_errors_given = true;
    } else if (option == "-bestmap") {
        apm.bestmap = true;
    } else if (option == "-strata") {
        apm.bestmap_strata = args.integer(option);
    } else if (option == "-histogram" && !apm.locate) {
        apm.path_hist_file = args.value(option);
    } else if (option == "-sam" && apm.locate) {
        apm.path_sam_file = args.value(option);
    } else if (option == "-bam" && apm.locate) {
        apm.path_bam_file = args.value(option);
    } else if (option == "-paf" && apm.locate) {
        apm.path_paf_file = args.value(option);
    } else if (option == "-bed" && apm.locate) {
        apm.path_bed_file = args.value(option);
    } else if (option == "-strings" && apm.locate) {
        apm.path_strings_file = args.value(option);
    } else if (option == "-strings-names" && apm.locate) {
        apm.strings_sequences = true;
    } else if (option == "-tags" && apm.locate) {
        apm.records.tags = parse_alignment_tags(args.value(option));
    } else if (option == "-bam-level" && apm.locate) {
        apm.bam_level = args.integer(option, 0, max_bgzf_level);
    } else if (option == "-no-seq" && apm.locate) {
        apm.records.write_seq = false;
    } else if (option == "-no-revcompl" && apm.locate) {
        apm.reverse_complements = false;
    } else if (option == "-primary-only" && apm.locate) {
        apm.records.best_only = true;
    } else if (option == "-no-cigar" && apm.locate) {
        apm.records.write_cigar = false;
    } else if (option == "-cost") {
        read_model_option([&](const std::string& value) { model.costs.emplace_back(parse_apm_cost_rule(value)); });
    } else if (option == "-max-ops") {
        read_model_option([&](const std::string& value) { model.counters.emplace_back(parse_apm_counter(value)); });
    } else if (option == "-match") {
        read_model_option([&](const std::string& value) { model.classes.emplace_back(parse_apm_class(value)); });
    } else if (option == "-tau") {
        read_model_option([&](const std::string& value) {
            model.tau = value == "auto" ? 0 : uint16_t(parse_apm_value(value, "tau")); });
    } else if (option == "-exact") {
        read_model_option([&](const std::string& value) { model.costs.emplace_back(exact_rule(value)); });
    } else if (option == "-score") {
        read_model_option([&](const std::string& value) { model.score = parse_apm_score(value); });
    } else if (option == "-min-score") {
        read_model_option([&](const std::string& value) {
            if (!parse_double(value, apm.min_score) || !(0 < apm.min_score && apm.min_score <= 1))
                throw std::runtime_error("expected a number in (0, 1]"); });
    } else if (option == "-rules") {
        read_pattern_models(args.value(option), apm);
    } else if (option == "-iupac") {
        model.iupac = true;
    } else if (option == "-qual") {
        model.quality = true;
    } else if (option == "-crispr") {
        read_model_option([&](const std::string& value) {
            const uint64_t comma = value.find(',');
            apm.crispr.max_mismatches = parse_apm_value(value.substr(0, comma), "number of mismatches");
            if (comma != std::string::npos)
                apm.crispr.max_bulges = parse_apm_value(value.substr(comma + 1), "number of bulges");
        });

        apm.crispr.given = true;
    } else if (option == "-pam") {
        read_model_option([&](const std::string& value) {
            if (value.empty() || value.find_first_not_of(iupac_symbols) != std::string::npos)
                throw std::runtime_error("expected IUPAC codes (" + std::string(iupac_symbols) + ")");
            apm.crispr.pam = value;
        });

        apm.crispr.pam_given = true;
    } else if (option == "-pam-first") {
        apm.crispr.pam_first = true;
        apm.crispr.pam_given = true;
    } else {
        return false;
    }

    apm.given = true;
    return true;
}

inline void build_search_schemes(apm_query_cli_t& apm)
{
    const std::string& name = apm.scheme_name;
    const search_scheme_family_t* family = search_scheme_family(name);

    // with -bestmap or an error model, the schemes for 0, ..., k errors are used, else only the one for k errors
    const bool all_errors = apm.bestmap || has_error_model(apm);

    if (family != nullptr) {
        for (uint64_t e = all_errors ? 0 : apm.max_errors; e <= apm.max_errors; e++) {
            if (!has_table_scheme(*family, e)) throw usage_error("-scheme " + name + " is defined for " + table_errors(*family));
        }
    } else if (name != "default" && name != "balance" && name != "pigeon-hole" && name != "suffix-filter" && name != "01") {
        if (!std::filesystem::exists(name)) throw usage_error("-scheme expects default, balance, pigeon-hole, "
            "suffix-filter, 01, the name of a table or a file");
        std::ifstream scheme_file(name);
        if (!scheme_file) throw usage_error("-scheme: cannot read " + name);
        std::stringstream file_content;
        file_content << scheme_file.rdbuf();
        const search_scheme_t scheme = parse_search_scheme(file_content.str());
        apm.max_errors = scheme.k;
        if (apm.bestmap) throw usage_error("-bestmap cannot be combined with a search scheme file");
        use_search_scheme(apm, scheme);
        return;
    }

    // the built-in search scheme for the given number of errors, built when a query first uses it
    auto scheme_of = [name = std::string(name), family](uint64_t errors) {
        if (family != nullptr) return table_scheme(*family, errors);
        else if (name == "default") return default_scheme(errors);
        else if (name == "balance") return balance_scheme(errors);
        else if (name == "pigeon-hole") return pigeon_hole_scheme(errors);
        else if (name == "suffix-filter") return suffix_filter_scheme(errors);
        else return zero_one_scheme(errors);
    };
    apm.schemes = std::make_shared<apm_scheme_cache_t>(scheme_of, apm.max_errors, all_errors);
}

inline const search_scheme_t& scheme_for_query(const apm_query_cli_t& apm, uint64_t errors, const apm_costs_t* costs)
{
    if (!costs) return scheme_for_errors(apm, errors);
    const search_scheme_t& scheme = scheme_for_errors(apm, costs->max_errors());
    if (scheme.k < costs->max_errors()) throw std::runtime_error("the search scheme has fewer errors than the "
        "largest number of errors of the error model");
    return scheme;
}

template <typename index_t>
inline apm_params_t query_params(const apm_query_cli_t& apm, const index_t& index, const std::string& name,
    const std::string& pattern, const std::string& qual, bool reverse, uint64_t bound, distance_metric_t& metric)
{
    apm_params_t params;
    const auto rules = apm.pattern_models.find(name);
    if (rules == apm.pattern_models.end() && apm.apm_model.is_default()) return params;
    static thread_local apm_costs_t costs;
    static thread_local apm_model_t model;
    model = apm.apm_model;

    // the rules of the pattern in -rules are applied after those of the command line
    if (rules != apm.pattern_models.end()) {
        const apm_model_t& pattern_rules = rules->second;
        model.costs.insert(model.costs.end(), pattern_rules.costs.begin(), pattern_rules.costs.end());
        model.counters.insert(model.counters.end(), pattern_rules.counters.begin(), pattern_rules.counters.end());
        model.classes.insert(model.classes.end(), pattern_rules.classes.begin(), pattern_rules.classes.end());
        uint64_t largest_bound = 0, num_bounded = 0;

        for (const apm_counter_t& counter : model.counters) {
            if (counter.max == 0) continue;
            largest_bound = std::max<uint64_t>(largest_bound, counter.max);
            num_bounded++;
        }

        if (num_bounded > apm_max_counters_with_bound(largest_bound)) throw std::runtime_error("the pattern " + name +
            " has more than " + std::to_string(apm_max_counters_with_bound(largest_bound)) + " counters (-max-ops) with "
            "bounds of at most " + std::to_string(largest_bound));
    }

    costs.compile(model, pattern, qual, reverse, uint16_t(bound), metric, index.forward_index().map_int());

    if (metric == EDIT_DISTANCE && !costs.allows_insertions_or_deletions()) {
        metric = HAMMING_DISTANCE;
        costs.compile(model, pattern, qual, reverse, uint16_t(bound), metric, index.forward_index().map_int());
    }

    params.costs = &costs;
    return params;
}

inline void apply_crispr_options(apm_query_cli_t& apm)
{
    const crispr_options_t& crispr = apm.crispr;
    apm_model_t& model = apm.apm_model;

    if (apm.max_errors_given || apm.metric_given)
        throw usage_error("-crispr sets -k and -d and cannot be combined with them");
    if (!apm.locate && crispr.max_bulges != 0) throw usage_error("count -crispr does not support bulges (use locate)");
    if (model.score.kind == APM_SCORE_PRODUCT) throw usage_error("-crispr requires cfd or mit with -score");
    if (model.score.kind == APM_SCORE_MIT && crispr.max_bulges > 0)
        throw usage_error("-score mit requires a zero bulge limit with -crispr (use -crispr <s>,0 or -score cfd)");

    const std::string pam_range = crispr.pam_first ? ":" + std::to_string(crispr.pam.size())
        : "-" + std::to_string(crispr.pam.size()) + ":";
    (crispr.pam_first ? apm.pattern_prefix : apm.pattern_suffix) = crispr.pam;
    if (model.score.kind != APM_SCORE_NONE) model.score.guide_offset = crispr.pam_first ? crispr.pam.size() : 0;

    if (model.score.kind == APM_SCORE_CFD && crispr.max_bulges > 0) model.score.cfd_pam_length = crispr.pam.size();

    model.iupac = true;
    // rules given on the command line are applied after this one
    model.costs.insert(model.costs.begin(), exact_rule(pam_range));
    apm.max_errors = crispr.max_mismatches + crispr.max_bulges;
    if (crispr.max_bulges == 0) return;
    apm.metric = EDIT_DISTANCE;
    model.counters.emplace_back(apm_counter_t{.ops = APM_SUB, .max = uint16_t(crispr.max_mismatches), .range = {}});
    model.counters.emplace_back(apm_counter_t{.ops = APM_INS, .max = uint16_t(crispr.max_bulges), .range = {}});
    model.counters.emplace_back(apm_counter_t{.ops = APM_DEL, .max = uint16_t(crispr.max_bulges), .range = {}});
}

inline void check_apm_query_options(apm_query_cli_t& apm)
{
    if (apm.crispr.given) apply_crispr_options(apm);
    else if (apm.crispr.pam_given) throw usage_error("-pam and -pam-first need -crispr");
    apm_score_t& score = apm.apm_model.score;

    /* a score restricts the product of its factors: the cost bound is the cost of the threshold, and the MIT score
       also restricts the number of substitutions (see apm_score_t) */
    if (score.kind != APM_SCORE_NONE) {
        if (apm.min_score == 0) throw usage_error("-score needs -min-score");

        if (score.guide_offset) {
            score.min_score = apm.min_score;
        } else {
            if (score.kind == APM_SCORE_MIT && apm.metric == EDIT_DISTANCE)
                throw usage_error("-score mit is defined only for substitutions and needs -d hamming");
            if (apm.max_errors_given) throw usage_error("-score derives -k from -min-score");

            try {
                apm.max_errors = set_apm_min_score(apm.apm_model, apm.min_score, apm.metric);
            } catch (const std::invalid_argument& error) {
                throw usage_error(std::string("-score: ") + error.what());
            }
        }
    } else if (apm.min_score != 0) {
        throw usage_error("-min-score needs -score");
    }

    build_search_schemes(apm);

    if (apm.metric == EDIT_DISTANCE && apm.max_errors > max_edit_errors)
        throw usage_error("with -d edit, -k is at most " + std::to_string(max_edit_errors));
    // locate stores the number of errors of an occurrence, its cost with an error model (see aprx_occ_t)
    if (apm.locate && apm.max_errors > aprx_occ_max_err)
        throw usage_error("with locate, -k is at most " + std::to_string(aprx_occ_max_err));
    if (!apm.locate && apm.metric == EDIT_DISTANCE && has_error_model(apm))
        throw usage_error("count with -d edit does not take an error model");
    if (apm.records.best_only && apm.path_sam_file.empty() && apm.path_bam_file.empty()) throw usage_error("-primary-only needs -sam or -bam");
    if (apm.strings_sequences && apm.path_strings_file.empty()) throw usage_error("-strings-names needs -strings");
    if (!apm.records.write_cigar && !apm.path_strings_file.empty()) throw usage_error("-strings needs the CIGARs (no -no-cigar)");
}

template <typename index_t, typename log_sizes_fnc_t>
inline void run_apm_count_queries(const index_t& index, apm_query_cli_t& apm, const apm_query_run_t& run, log_sizes_fnc_t log_sizes)
{
    pattern_reader patterns(run.path_patterns_file);
    require_readable(patterns, run.path_patterns_file);
    const bool write_hist = apm.hist_file.is_open();
    const uint64_t threads = run.options.threads;
    const uint64_t baseline_alloc = malloc_count_current();
    malloc_count_reset_peak();

    // the counters and buffers of a thread
    struct alignas(cache_line_bytes) thread_state_t {
        uint64_t num_occurrences = 0;
        uint64_t time_count = 0;
        // [0..k] hist[e] = the number of occurrences of the current pattern with e errors (-histogram)
        std::vector<uint64_t> hist;
    };

    std::vector<thread_state_t> states(threads);
    enum output_t : uint64_t { occurrences_out, hist_out }; // the order of processing.outputs
    pattern_processing_t processing { .threads = threads, .outputs = {
        run.output_file.is_open() ? &run.output_file : nullptr,
        write_hist ? &apm.hist_file : nullptr }, .prefix = apm.pattern_prefix, .suffix = apm.pattern_suffix,
        .required_length = apm.apm_model.score.guide_offset ? apm_score_tables::guide_length : 0 };

    const pattern_totals_t totals = process_patterns(patterns, processing,
        [&](const pattern_chunk& chunk, uint64_t thread) {
            thread_state_t& st = states[thread];

            for (uint64_t j = 0; j < chunk.size(); j++) {
                const pattern_reader::pattern_t& record = chunk.pattern(j);
                const std::string& pattern = record.seq;
                uint64_t count = 0;
                auto start = now();
                distance_metric_t metric = apm.metric;
                apm_params_t params = query_params(apm, index, record.name, pattern, record.quality, false,
                    apm.max_errors, metric);
                const apm_costs_t* costs = params.costs;
                const search_scheme_t& scheme = scheme_for_query(apm, apm.max_errors, costs);

                if ((apm.max_errors > 0 || costs) && !fits_search_scheme(pattern.size(), scheme)) {
                    throw std::runtime_error(too_short_for_scheme("the pattern " + record.name, pattern.size(), scheme));
                }

                // with -histogram, the count is the sum of the histogram
                if (metric == EDIT_DISTANCE && write_hist) {
                    st.hist = index.count_edit_dist_histogram(pattern, scheme, params);
                    for (uint64_t c : st.hist) count += c;
                } else if (metric == EDIT_DISTANCE) {
                    count = index.count_edit_dist(pattern, scheme, params);
                } else if (write_hist) {
                    st.hist = index.count_hamming_dist_histogram(pattern, scheme, params);
                    for (uint64_t c : st.hist) count += c;
                } else {
                    count = index.count_hamming_dist(pattern, scheme, params);
                }

                st.num_occurrences += count;
                st.time_count += time_diff_ns(start, now());

                if (run.output_file.is_open()) {
                    string_appender out(chunk.out(j, occurrences_out));
                    out << record.name << '\t' << count << '\n';
                }

                if (write_hist) {
                    string_appender out(chunk.out(j, hist_out));
                    out << record.name;
                    for (uint64_t c : st.hist) out << '\t' << c;
                    out << '\n';
                }
            }
        });

    const uint64_t num_patterns = totals.patterns;
    uint64_t num_occurrences = 0;
    uint64_t time_count = 0;

    for (const thread_state_t& st : states) {
        num_occurrences += st.num_occurrences;
        time_count += st.time_count;
    }

    const uint64_t pattern_length = num_patterns == 0 ? 0 : totals.symbols / num_patterns;
    print_query_summary(totals, threads, query_summary_t {
        .pattern_details = search_description(apm),
        .results = { format_count_line("occurrences", num_occurrences, num_patterns) },
        .time_query = time_count,
        .additional_memory = additional_memory(baseline_alloc) });

    if (run.options.measurement_file.is_open()) {
        {
            result_line line(run.options.measurement_file);
            line("algo", "count_" + run.measurement_name)
                ("dist_metric", (apm.metric == HAMMING_DISTANCE ? "hamming" : "edit"))
                ("text", run.options.text_name)
                ("n", index.forward_index().input_size())
                ("pattern_length", pattern_length)
                ("num_patterns", num_patterns)
                ("max_mismatches", apm.max_errors)
                ("num_occurrences", num_occurrences)
                ("time_query", time_count)
                ("num_threads", threads)
                ("time_wall", totals.time_wall);
            log_sizes(run.options.measurement_file);
        }

        run.options.measurement_file.close();
    }
}

template <cigar_mode_t cm, typename index_t>
inline void locate_strand(const apm_query_cli_t& apm, const index_t& index, const std::string& name,
    const std::string& read, const std::string& qual, bool reverse, strand_occurrences_t<cm>& strand)
{
    strand.clear();
    strand.err_kind = apm.err_kind(name);

    // locates the occurrences with at most the given number of errors (or the cost bound of the error model) into occ
    auto locate_with_bound = [&](uint64_t errors, std::vector<aprx_occ_t<cm>>& occ) {
        distance_metric_t metric = apm.metric;
        apm_params_t params = query_params(apm, index, name, read, qual, reverse, errors, metric);
        const apm_costs_t* costs = params.costs;
        const search_scheme_t& scheme = scheme_for_query(apm, errors, costs);

        if ((errors > 0 || costs) && !fits_search_scheme(read.size(), scheme)) {
            throw std::runtime_error(too_short_for_scheme("the read " + name, read.size(), scheme));
        }

        strand.cigars = index.template locate<cm>(read, scheme, metric, occ, params);
        strand.scores.clear();

        if (costs != nullptr && costs->scores()) {
            for (const cigar_t<uint8_t>& cigar : strand.cigars) strand.scores.push_back(float(costs->score_of(cigar)));
        }

        // the edit-distance occurrences of an error model are already sorted and selected (see apm_params_t)
        if (costs != nullptr && metric == EDIT_DISTANCE) return;
        ips2ra::sort(occ.begin(), occ.end(), key_of_pos {});
        // with the Hamming distance, every position has one alignment, so no occurrence is redundant
        if (metric == EDIT_DISTANCE) filter_edit_distance_occurrences<cm>(occ, errors);
    };

    if (apm.bestmap) locate_best<cm>(apm.max_errors, apm.bestmap_strata, strand.occurrences, locate_with_bound);
    else locate_with_bound(apm.max_errors, strand.occurrences);
}

template <cigar_mode_t cm, typename index_t, typename log_sizes_fnc_t>
inline void run_apm_locate_queries(const index_t& index, apm_query_cli_t& apm, const apm_query_run_t& run, log_sizes_fnc_t log_sizes)
{
    pattern_reader patterns(run.path_patterns_file);
    require_readable(patterns, run.path_patterns_file);
    const bool write_sam = apm.sam_file.is_open();
    const bool write_bam = apm.bam_file.is_open();
    const bool write_paf = apm.paf_file.is_open();
    const bool write_bed = apm.bed_file.is_open();
    const bool write_strings = apm.strings_file.is_open();
    // true <=> the patterns are reads whose occurrences are written as alignments
    const bool write_alignments = write_sam || write_bam || write_paf || write_bed || write_strings;
    apm.apm_model.writes_occurrences = write_alignments || run.output_file.is_open();
    const uint64_t threads = run.options.threads;
    const fasta_sequence_data& sequences = index.seq_data();
    const document_map* documents = run.documents;

    if (write_alignments && documents != nullptr)
        throw usage_error("-docs cannot be combined with -sam, -bam, -paf, -bed and -strings");

    if (write_alignments && !sequences.has_sequences()) {
        throw std::runtime_error(std::string(write_sam ? "-sam" : write_bam ? "-bam" : write_paf ? "-paf" : write_bed ? "-bed" : "-strings")
            + " needs an index built with " + run.built_with + " (" + run.path_index_file + " stores no sequences)");
    }

    if (write_sam) write_sam_header(apm.sam_file, sequences, apm.tool, apm.command_line);
    if (write_bam) write_bam_header(apm.bam_file, sequences, apm.tool, apm.command_line, threads, apm.bam_level);
    const uint64_t baseline_alloc = malloc_count_current();
    malloc_count_reset_peak();

    // the counters and buffers of a thread
    struct alignas(cache_line_bytes) thread_state_t {
        std::vector<aprx_occ_t<>> occurrences; // the occurrences of the current pattern (without -sam, -bam, -paf, -bed and -strings)
        std::vector<uint64_t> pattern_documents; // -docs: the documents of the current pattern, in increasing order
        strand_occurrences_t<cm> fwd; // with -sam, -bam, -paf, -bed or -strings: the occurrences of the current read
        strand_occurrences_t<cm> rc; // with -sam, -bam, -paf, -bed or -strings: the occurrences of the reverse complement of the read
        uint64_t last_sequence_sam = 0; // index of the sequence of the previous SAM record (see sequence_index)
        uint64_t last_sequence_paf = 0; // index of the sequence of the previous PAF record (see sequence_index)
        uint64_t last_sequence_bed = 0; // index of the sequence of the previous BED record (see sequence_index)
        uint64_t last_sequence_strings = 0; // index of the sequence of the previous -strings occurrence
        std::optional<bam_writer> bam; // -bam: writes the BAM records
        string_groups_t string_groups; // the buffers of -strings
        uint64_t num_occurrences = 0;
        uint64_t num_documents = 0; // -docs
        uint64_t time_locate = 0;
        uint64_t checksum = 0;
    };

    std::vector<thread_state_t> states(threads);
    if (write_bam) for (thread_state_t& st : states) st.bam.emplace(apm.bam_level);
    // the order of processing.outputs
    enum output_t : uint64_t { occurrences_out, sam_out, bam_out, paf_out, bed_out, strings_out };
    pattern_processing_t processing { .threads = threads, .outputs = {
        run.output_file.is_open() ? &run.output_file : nullptr,
        write_sam ? &apm.sam_file : nullptr,
        write_bam ? &apm.bam_file : nullptr,
        write_paf ? &apm.paf_file : nullptr,
        write_bed ? &apm.bed_file : nullptr,
        write_strings ? &apm.strings_file : nullptr }, .prefix = apm.pattern_prefix, .suffix = apm.pattern_suffix,
        .required_length = apm.apm_model.score.guide_offset ? apm_score_tables::guide_length : 0 };

    const pattern_totals_t totals = process_patterns(patterns, processing,
        [&](const pattern_chunk& chunk, uint64_t thread) {
            thread_state_t& st = states[thread];
            std::vector<aprx_occ_t<>>& occurrences = st.occurrences;

            for (uint64_t j = 0; j < chunk.size(); j++) {
                const pattern_reader::pattern_t& record = chunk.pattern(j);
                const std::string& qname = record.name;
                const std::string& qual = record.quality;
                const std::string& pattern = record.seq;

                // -sam, -bam, -paf, -bed or -strings: the read is aligned on both strands (without -no-revcompl)
                if (write_alignments) {
                    auto start = now();
                    locate_strand<cm>(apm, index, qname, pattern, qual, false, st.fwd);
                    std::string rc_seq;

                    if (apm.reverse_complements) {
                        rc_seq = reverse_complement(pattern);
                        locate_strand<cm>(apm, index, qname, rc_seq, qual, true, st.rc);
                    } else {
                        st.rc.clear();
                    }

                    st.time_locate += time_diff_ns(start, now());
                    const uint64_t num_read_occurrences = st.fwd.occurrences.size() + st.rc.occurrences.size();
                    st.num_occurrences += num_read_occurrences;
                    st.checksum += num_read_occurrences;

                    if (write_sam) {
                        string_appender sam(chunk.unordered_out(sam_out));
                        write_sam_records<cm>(sam, sequences, st.last_sequence_sam, qname, pattern, rc_seq, qual,
                            st.fwd, st.rc, apm.records);
                    }

                    if (write_bam) {
                        st.bam->write_records(chunk.unordered_out(bam_out), sequences, qname, pattern, rc_seq,
                            qual, st.fwd, st.rc, apm.records);
                    }

                    if (write_paf) {
                        string_appender paf(chunk.unordered_out(paf_out));
                        write_paf_records<cm>(paf, sequences, st.last_sequence_paf, qname, pattern.size(), st.fwd, false, apm.records);
                        write_paf_records<cm>(paf, sequences, st.last_sequence_paf, qname, pattern.size(), st.rc, true, apm.records);
                    }

                    if (write_bed) {
                        string_appender bed(chunk.unordered_out(bed_out));
                        write_bed_records<cm>(bed, sequences, st.last_sequence_bed, qname, st.fwd, false);
                        write_bed_records<cm>(bed, sequences, st.last_sequence_bed, qname, st.rc, true);
                    }

                    if constexpr (cm == CIGAR) if (write_strings) {
                        string_appender strings(chunk.unordered_out(strings_out));
                        write_string_records(strings, sequences, st.last_sequence_strings, qname, pattern, st.fwd,
                            false, apm.strings_sequences, st.string_groups);
                        write_string_records(strings, sequences, st.last_sequence_strings, qname, rc_seq, st.rc, true,
                            apm.strings_sequences, st.string_groups);
                    }

                    chunk.end_unordered_out();
                    continue;
                }

                auto start = now();
                // the distance of the search: the Hamming distance if the error model allows no insertion and no deletion
                distance_metric_t metric = apm.metric;

                /* locates the occurrences with at most the given number of errors (or the cost bound of the error
                   model) into occ */
                auto locate_with_bound = [&](uint64_t errors, std::vector<aprx_occ_t<>>& occ) {
                    metric = apm.metric;
                    apm_params_t params = query_params(apm, index, qname, pattern, qual, false, errors, metric);
                    const apm_costs_t* costs = params.costs;
                    const search_scheme_t& scheme = scheme_for_query(apm, errors, costs);

                    if ((errors > 0 || costs) && !fits_search_scheme(pattern.size(), scheme)) {
                        throw std::runtime_error(too_short_for_scheme("the pattern " + qname, pattern.size(), scheme));
                    }

                    index.locate(pattern, scheme, metric, occ, params);

                    // with an error model, the edit-distance occurrences are already sorted and selected (see apm_params_t)
                    if (metric == EDIT_DISTANCE && costs == nullptr) {
                        ips2ra::sort(occ.begin(), occ.end(), key_of_pos {});
                        filter_edit_distance_occurrences<>(occ, errors);
                    }

                };

                if (apm.bestmap) locate_best<>(apm.max_errors, apm.bestmap_strata, occurrences, locate_with_bound);
                else locate_with_bound(apm.max_errors, occurrences);
                st.num_occurrences += occurrences.size();

                // -docs: the documents of the occurrences, each once
                if (documents != nullptr) {
                    std::vector<uint64_t>& pattern_documents = st.pattern_documents;
                    pattern_documents.clear();
                    for (const auto& occ : occurrences) pattern_documents.push_back(documents->document_of(occ.pos()));
                    std::sort(pattern_documents.begin(), pattern_documents.end());
                    pattern_documents.erase(std::unique(pattern_documents.begin(), pattern_documents.end()), pattern_documents.end());
                    st.num_documents += pattern_documents.size();
                    st.checksum += pattern_documents.size();
                }

                st.time_locate += time_diff_ns(start, now());

                if (run.output_file.is_open() && documents != nullptr) {
                    string_appender out(chunk.unordered_out(occurrences_out));
                    out << qname << '\t' << occurrences.size() << '\t' << st.pattern_documents.size() << '\t';
                    append_document_names(out, *documents, st.pattern_documents);
                    out << '\n';
                    chunk.end_unordered_out();
                } else if (run.output_file.is_open()) {
                    if (metric == HAMMING_DISTANCE) ips2ra::sort(occurrences.begin(), occurrences.end(), key_of_pos {});
                    string_appender out(chunk.unordered_out(occurrences_out));
                    out << qname << '\t' << occurrences.size();
                    for (const auto& occ : occurrences) out << '\t' << occ.pos() << ':' << occ.len() << ':' << occ.err();
                    out << '\n';
                    chunk.end_unordered_out();
                }

                st.checksum += occurrences.size();
                for (const auto& occ : occurrences) st.checksum += occ.pos() + occ.err();
                occurrences.clear();
            }

            if (write_bam) st.bam->flush(chunk.unordered_out(bam_out));
        });

    if (write_bam) write_bam_end(apm.bam_file);
    const uint64_t num_patterns = totals.patterns;
    uint64_t num_occurrences = 0;
    uint64_t num_documents = 0;
    uint64_t time_locate = 0;
    uint64_t checksum = 0;

    for (const thread_state_t& st : states) {
        num_occurrences += st.num_occurrences;
        num_documents += st.num_documents;
        time_locate += st.time_locate;
        checksum += st.checksum;
    }

    const uint64_t pattern_length = num_patterns == 0 ? 0 : totals.symbols / num_patterns;
    query_summary_t summary {
        .pattern_details = search_description(apm),
        .results = { format_count_line("occurrences", num_occurrences, num_patterns) },
        .time_query = time_locate,
        .result_name = "occurrence",
        .num_results = num_occurrences,
        .additional_memory = additional_memory(baseline_alloc) };
    if (documents != nullptr) summary.results.push_back(format_count_line("documents", num_documents, num_patterns));
    print_query_summary(totals, threads, summary);

    if (run.options.measurement_file.is_open()) {
        {
            result_line line(run.options.measurement_file);
            line("algo", "locate_" + run.measurement_name)
                ("dist_metric", (apm.metric == HAMMING_DISTANCE ? "hamming" : "edit"))
                ("text", run.options.text_name)
                ("n", index.forward_index().input_size())
                ("pattern_length", pattern_length)
                ("num_patterns", num_patterns)
                ("max_mismatches", apm.max_errors)
                ("num_occurrences", num_occurrences);
            if (documents != nullptr) line("num_documents", num_documents);
            line("time_query", time_locate)
                ("num_threads", threads)
                ("time_wall", totals.time_wall)
                ("checksum", checksum);
            log_sizes(run.options.measurement_file);
        }

        run.options.measurement_file.close();
    }

    if (write_sam) std::cout << "wrote SAM output to " << apm.path_sam_file << std::endl;
    if (write_bam) std::cout << "wrote BAM output to " << apm.path_bam_file << std::endl;
    if (write_paf) std::cout << "wrote PAF output to " << apm.path_paf_file << std::endl;
    if (write_bed) std::cout << "wrote BED output to " << apm.path_bed_file << std::endl;
    if (write_strings) std::cout << "wrote the strings to " << apm.path_strings_file << std::endl;
}

#endif // MOVE_R_MOVE_RB_APM_QUERY_CLI_TPP
