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
 * @file query_cli.hpp
 * @brief the approximate queries of the modes count and locate of move-rb: their options, their help
 *        and the queries of a patterns file
 */

#ifndef MOVE_R_MOVE_RB_APM_QUERY_CLI_HPP
#define MOVE_R_MOVE_RB_APM_QUERY_CLI_HPP

#include <algorithm>
#include <atomic>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

#include <ips2ra.hpp>

#include <move_rb/apm/model/plan.hpp>
#include <cli/alignment_output_cli.hpp>
#include <cli/bam_output_cli.hpp>
#include <misc/cli_help.hpp>
#include <move_rb/apm/schemes/default_scheme.hpp>
#include <misc/fasta.hpp>
#include <misc/files.hpp>
#include <cli/index_cli.hpp>
#include <misc/memory.hpp>
#include <cli/parallel_patterns.hpp>
#include <cli/pattern_reader.hpp>
#include <cli/query_cli.hpp>
#include <move_r/documents/documents_cli.hpp>

// ############################# OPTIONS #############################

// the largest number of errors of a search scheme (-k)
inline constexpr uint64_t max_scheme_errors = std::numeric_limits<decltype(search_scheme_t::k)>::max();

// the largest value of -k: the error count or cost 2^16 - 1 marks a forbidden operation (see aprx_occ_max_err)
inline constexpr uint64_t max_apm_errors = std::min<uint64_t>(max_scheme_errors, aprx_occ_max_err);

// the largest number of errors of the edit distance (-k with -d edit)
inline constexpr uint64_t max_edit_errors = edit_distance_max_errors;

// the default of -scheme, also the search scheme of the approximate queries of the interactive mode of move-rb
inline constexpr std::string_view default_scheme_name = "default";

/* the error message for the edit distance and the error models on an index without a byte alphabet (with more
   distinct bytes than internal symbols of one byte, see move_r::byte_alphabet) */
inline const std::string edit_distance_needs_byte_alphabet = "has more distinct bytes than internal symbols of one "
    "byte; only the Hamming distance without an error model is supported";

/** @brief the options of CRISPR off-target search, a short form of the options of the error model (see
 *         apply_crispr_options) */
struct crispr_options_t {
    bool given = false; // true <=> -crispr was given
    uint64_t max_mismatches = 0; // -crispr: the maximum number of substitutions
    uint64_t max_bulges = 0; // -crispr: the maximum numbers of insertions and of deletions
    std::string pam = "NGG"; // -pam: the PAM, in IUPAC codes
    bool pam_given = false; // true <=> -pam or -pam-first was given
    bool pam_first = false; // -pam-first: the PAM precedes the guide (else it follows it)
};

// the search schemes of the queries, each built when a query first uses it (see scheme_for_errors)
struct apm_scheme_cache_t {
    std::function<search_scheme_t(uint64_t)> build; // returns the scheme for the given number of errors
    uint64_t max_errors = 0; // the largest number of errors with a scheme of its own
    bool by_errors = false; // whether each number of errors up to max_errors has its own scheme
    std::map<uint64_t, search_scheme_t> built; // the schemes built so far, by their numbers of errors
    std::mutex mutex; // guards built against concurrent queries
    // [0..max_errors] (by_errors) or [0..0]: the scheme for each number of errors once it is built, else nullptr
    std::vector<std::atomic<const search_scheme_t*>> slots;

    apm_scheme_cache_t() : slots(1) {}

    apm_scheme_cache_t(std::function<search_scheme_t(uint64_t)> build, uint64_t max_errors, bool by_errors)
        : build(std::move(build)), max_errors(max_errors), by_errors(by_errors), slots(by_errors ? max_errors + 1 : 1)
    {}
};

/** @brief the options of the approximate queries of count and locate */
struct apm_query_cli_t {
    bool locate = true; // the mode locate (else count)
    bool given = false; // true <=> one of the options was given
    uint64_t max_errors = 0; // -k
    bool max_errors_given = false; // true <=> -k was given (-score derives it from -min-score)
    double min_score = 0; // -min-score
    distance_metric_t metric = HAMMING_DISTANCE; // -d
    bool metric_given = false; // true <=> -d was given
    std::string scheme_name = std::string(default_scheme_name); // -scheme: the name of a built-in scheme or a file
    bool bestmap = false; // -bestmap: the number of errors is increased from 0 up to -k until an occurrence is found
    uint64_t bestmap_strata = 0; // -strata: with -bestmap, the number of further error counts that are reported
    apm_model_t apm_model; // -cost, -max-ops, -exact, -match, -score, -min-score, -iupac, -qual, -tau
    // -rules: the rules (-cost, -max-ops, -exact, -match) of each pattern by its name, applied after those of apm_model
    std::unordered_map<std::string, apm_model_t> pattern_models;
    crispr_options_t crispr; // -crispr, -pam, -pam-first
    std::string pattern_prefix; // the symbols added before each pattern (the PAM with -crispr and -pam-first)
    std::string pattern_suffix; // the symbols added after each pattern (the PAM with -crispr)
    std::string path_hist_file; // -histogram
    std::string path_sam_file; // -sam
    std::string path_bam_file; // -bam
    std::string path_paf_file; // -paf
    std::string path_bed_file; // -bed
    std::string path_strings_file; // -strings
    bool strings_sequences = false; // -strings-names: with -strings, the names of the sequences are written too
    alignment_output_options_t records; // -tags, -no-cigar, -no-seq, -primary-only: the contents of the SAM, BAM and PAF records
    uint64_t bam_level = default_bgzf_level; // -bam-level
    // false <=> -no-revcompl: with -sam, -bam, -paf, -bed or -strings, the reverse complement of each pattern is searched too
    bool reverse_complements = true;
    std::string tool; // the name of the tool, e.g. move-rb (for the program line of a SAM or BAM file)
    std::string command_line; // the command line (for the program line of a SAM or BAM file)
    /* the search schemes of the queries of the patterns file: with a built-in scheme and -bestmap or an error model,
       the scheme for each number e <= max_errors of errors, otherwise only the scheme for max_errors errors; each
       scheme is built when a query first uses it (see scheme_for_errors) */
    std::shared_ptr<apm_scheme_cache_t> schemes = std::make_shared<apm_scheme_cache_t>();
    std::ofstream hist_file; // -histogram
    std::ofstream sam_file; // -sam
    std::ofstream bam_file; // -bam
    std::ofstream paf_file; // -paf
    std::ofstream bed_file; // -bed
    std::ofstream strings_file; // -strings

    // returns what err() of the occurrences of a pattern is
    occurrence_err_t err_kind(const std::string& name) const
    {
        if (apm_model.has_score_costs()) return ERR_SCORE_COST;
        const auto rules = pattern_models.find(name);
        return apm_model.has_costs() || (rules != pattern_models.end() && rules->second.has_costs()) ? ERR_COST : ERR_NUM_ERRORS;
    }
};

// the files and the names of the approximate queries of a patterns file
struct apm_query_run_t {
    query_options_t& options; // -p, -o, -m
    std::ofstream& output_file; // -o
    const std::string& path_index_file; // the index file
    const std::string& path_patterns_file; // the patterns file
    std::string built_with; // how an index with sequences is built, e.g. "move-rb build in the FASTA mode"
    std::string measurement_name; // the name of the index in the measurement file (algo = <mode>_<measurement_name>)
    // (locate) -docs: the documents of the text; the documents of each pattern are written instead of its occurrences
    const document_map* documents = nullptr;
};

// ############################# HELP #############################

/**
 * @brief prints the option -no-revcompl of locate
 * @param h the help printer
 */
inline void print_apm_input_options(help_printer& h)
{
    h.option("-no-revcompl", "", "with -sam, -bam, -paf, -bed or -strings: do not also search the reverse complement of each "
        "pattern (else its occurrences are written with the SAM flag 0x10 and the strand -)");
}

/**
 * @brief prints the options -k, -d (locate), -scheme, -bestmap and -strata
 * @param h the help printer
 * @param locate true <=> the help of locate
 */
inline void print_apm_search_options(help_printer& h, bool locate);

/**
 * @brief prints the options of the error model as a group of the help
 * @param h the help printer
 * @param locate true <=> the help of locate
 */
inline void print_apm_model_options(help_printer& h, bool locate);

/**
 * @brief prints the options -crispr, -pam and -pam-first as a group of the help
 * @param h the help printer
 * @param locate true <=> the help of locate
 */
inline void print_crispr_options(help_printer& h, bool locate);

/**
 * @brief prints the options of the output files of locate (-sam, -bam, -paf, -bed and -strings) and of the contents of their
 *        records, or -histogram (count)
 * @param h the help printer
 * @param locate true <=> the help of locate
 * @param built_with how an index with sequences is built, e.g. "move-rb build in the FASTA mode"
 */
inline void print_apm_output_options(help_printer& h, bool locate, const std::string& built_with);

/**
 * @brief reads an option of the approximate queries
 * @param args the arguments, positioned after the option
 * @param option the option
 * @param apm the options of the approximate queries
 * @return whether option is one of them
 * @throws usage_error if the value of the option is invalid
 */
inline bool read_apm_query_option(cli_arguments& args, const std::string& option, apm_query_cli_t& apm);

// ############################# SEARCH SCHEMES #############################

/**
 * @brief sets up the search schemes of the queries of the patterns file (see apm_query_cli_t::schemes) from
 *        -scheme and -k; with a scheme file, max_errors is read from the file
 * @param apm the options of the approximate queries
 * @throws usage_error if the value of -scheme is neither the name of a built-in scheme nor a file, or with -bestmap
 *         and a scheme file
 */
inline void build_search_schemes(apm_query_cli_t& apm);

/**
 * @brief returns the search scheme for at most the given number of errors, and builds it on its first use (see
 *        apm_query_cli_t::schemes); safe to call from several threads
 */
inline const search_scheme_t& scheme_for_errors(const apm_query_cli_t& apm, uint64_t errors)
{
    apm_scheme_cache_t& cache = *apm.schemes;
    const uint64_t e = cache.by_errors ? std::min<uint64_t>(errors, cache.max_errors) : cache.max_errors;
    std::atomic<const search_scheme_t*>& slot = cache.slots[cache.by_errors ? e : 0];
    const search_scheme_t* scheme = slot.load(std::memory_order_acquire);
    if (scheme != nullptr) return *scheme;

    std::lock_guard<std::mutex> lock(cache.mutex);
    scheme = slot.load(std::memory_order_relaxed);

    if (scheme == nullptr) {
        scheme = &cache.built.emplace(e, cache.build(e)).first->second;
        slot.store(scheme, std::memory_order_release);
    }

    return *scheme;
}

// uses the given search scheme for every query (see apm_query_cli_t::schemes)
inline void use_search_scheme(apm_query_cli_t& apm, const search_scheme_t& scheme)
{
    apm.schemes = std::make_shared<apm_scheme_cache_t>([scheme](uint64_t) { return scheme; }, scheme.k, false);
}

/**
 * @brief returns the search scheme of a query with at most the given number of errors, or of the error model compiled
 *        for its pattern
 * @param apm the options of the approximate queries
 * @param errors the maximum number of errors
 * @param costs the error model compiled for the pattern (nullptr: none)
 * @throws std::runtime_error if the number of errors of the scheme is smaller than the largest number of errors of the
 *         error model
 */
inline const search_scheme_t& scheme_for_query(const apm_query_cli_t& apm, uint64_t errors, const apm_costs_t* costs);

/**
 * @brief returns the query parameters for a pattern: with an error model, the model compiled for the pattern (it is
 *        valid until the next call on the same thread)
 * @tparam index_t type of the index
 * @param apm the options of the approximate queries
 * @param index the index
 * @param name the name of the pattern (for its rules of -rules)
 * @param pattern the pattern as it is searched
 * @param qual the qualities of the read the pattern was taken from
 * @param reverse true <=> the pattern is the reverse complement of the read
 * @param bound the maximum cost of an alignment
 * @param metric the distance metric; set to the Hamming distance if the error model allows no insertion and no deletion
 */
template <typename index_t>
apm_params_t query_params(const apm_query_cli_t& apm, const index_t& index, const std::string& name,
    const std::string& pattern, const std::string& qual, bool reverse, uint64_t bound, distance_metric_t& metric);

// returns whether a query has an error model (on the command line or for a pattern in -rules)
inline bool has_error_model(const apm_query_cli_t& apm)
{ return !apm.apm_model.is_default() || !apm.pattern_models.empty(); }

/* returns the details of the patterns line of the query summary, e.g. "search scheme default, at most 1 error (edit
   distance)" */
inline std::string search_description(const apm_query_cli_t& apm)
{
    std::string score;

    if (apm.apm_model.score.kind != APM_SCORE_NONE) {
        std::ostringstream threshold;
        threshold << apm.min_score;
        score = ", score at least " + threshold.str();
        if (!apm.crispr.given) return "search scheme " + apm.scheme_name + score
            + (apm.metric == HAMMING_DISTANCE ? " (Hamming distance)" : " (edit distance)");
    }

    if (apm.crispr.given) {
        return "search scheme " + apm.scheme_name + ", PAM " + apm.crispr.pam + ", at most "
            + format_number(apm.crispr.max_mismatches) + (apm.crispr.max_mismatches == 1 ? " mismatch" : " mismatches")
            + (apm.crispr.max_bulges == 0 ? "" : ", " + format_number(apm.crispr.max_bulges) + " inserted and "
            + format_number(apm.crispr.max_bulges) + " deleted symbols") + score;
    }

    return "search scheme " + apm.scheme_name + ", at most " + format_number(apm.max_errors)
        + (apm.max_errors == 1 ? " error" : " errors")
        + (apm.metric == HAMMING_DISTANCE ? " (Hamming distance)" : " (edit distance)");
}

// returns the peak of the memory allocated during the queries minus baseline, in bytes (0 if malloc_count is not linked)
inline uint64_t additional_memory(uint64_t baseline)
{
    return is_malloc_count_linked ? malloc_count_peak() - baseline : 0;
}

/**
 * @brief sets the options of the error model that -crispr stands for: the PAM is added to each pattern and matches
 *        without errors, and the substitutions, the insertions and the deletions have separate upper bounds
 * @param apm the options of the approximate queries
 * @throws usage_error if -crispr is combined with an option that it sets
 */
inline void apply_crispr_options(apm_query_cli_t& apm);

/**
 * @brief checks the options that only apply to the queries of a patterns file and builds the search schemes
 * @param apm the options of the approximate queries
 * @throws usage_error if the options do not fit together
 */
inline void check_apm_query_options(apm_query_cli_t& apm);

// opens the files of -histogram, -sam, -bam, -paf, -bed and -strings (see open_output_file)
inline void open_apm_query_files(apm_query_cli_t& apm)
{
    open_output_file(apm.hist_file, apm.path_hist_file);
    open_output_file(apm.sam_file, apm.path_sam_file);
    open_output_file(apm.bam_file, apm.path_bam_file);
    open_output_file(apm.paf_file, apm.path_paf_file);
    open_output_file(apm.bed_file, apm.path_bed_file);
    open_output_file(apm.strings_file, apm.path_strings_file);
}

// closes the files of -histogram, -sam, -bam, -paf, -bed and -strings (see close_output_file)
inline void close_apm_query_files(apm_query_cli_t& apm)
{
    close_output_file(apm.hist_file, apm.path_hist_file);
    close_output_file(apm.sam_file, apm.path_sam_file);
    close_output_file(apm.bam_file, apm.path_bam_file);
    close_output_file(apm.paf_file, apm.path_paf_file);
    close_output_file(apm.bed_file, apm.path_bed_file);
    close_output_file(apm.strings_file, apm.path_strings_file);
}

// returns whether locate computes the CIGARs of the occurrences: if they are written, or if the scores or the numbers of
// errors of the occurrences are written and only known from their CIGARs
inline bool apm_locate_with_cigar(const apm_query_cli_t& apm)
{
    if (apm.strings_file.is_open()) return true;
    const bool with_records = apm.sam_file.is_open() || apm.bam_file.is_open() || apm.paf_file.is_open();
    if (apm.apm_model.score.kind != APM_SCORE_NONE) return with_records || apm.bed_file.is_open();
    const bool with_costs = apm.apm_model.has_costs()
        || std::ranges::any_of(apm.pattern_models, [](const auto& rules) { return rules.second.has_costs(); });
    return with_records && (apm.records.write_cigar || with_costs);
}

/**
 * @brief throws if the index does not support the approximate queries of a patterns file: for the edit distance and
 *        the error models, the symbols are ranked with the map of the bytes (see move_r::map_int), and the alignments are
 *        written with the sequences of the text
 * @tparam index_t type of the index
 * @param apm the options of the approximate queries
 * @param run the files and the names of the queries
 * @param index the index
 * @throws usage_error if -docs is combined with an output of alignments; std::runtime_error if the index has no byte alphabet or no
 *         sequences but the queries need them
 */
template <typename index_t>
void require_apm_support(const apm_query_cli_t& apm, const apm_query_run_t& run, const index_t& index)
{
    if (!index.forward_index().byte_alphabet && (apm.metric == EDIT_DISTANCE || has_error_model(apm)))
        throw std::runtime_error(run.path_index_file + " " + edit_distance_needs_byte_alphabet);

    const std::string option = !apm.path_sam_file.empty() ? "-sam" : !apm.path_bam_file.empty() ? "-bam" : !apm.path_paf_file.empty() ? "-paf"
        : !apm.path_bed_file.empty() ? "-bed" : !apm.path_strings_file.empty() ? "-strings" : "";
    if (option.empty()) return;
    if (run.documents != nullptr) throw usage_error("-docs cannot be combined with -sam, -bam, -paf, -bed and -strings");

    if (!index.seq_data().has_sequences()) {
        throw std::runtime_error(option + " needs an index built with " + run.built_with + " (" + run.path_index_file + " stores no sequences)");
    }
}

// returns the paths of the output files of the approximate queries (empty ones are not given)
inline std::vector<std::string> output_paths_of(const apm_query_cli_t& apm)
{
    return {apm.path_hist_file, apm.path_sam_file, apm.path_bam_file, apm.path_paf_file, apm.path_bed_file, apm.path_strings_file};
}

// ############################# COUNT #############################

/**
 * @brief counts the approximate occurrences of the patterns of the patterns file and prints the summary
 * @tparam index_t type of the index (a move_rb that supports approximate pattern matching)
 * @tparam log_sizes_fnc_t type of log_sizes
 * @param index the index
 * @param apm the options of the approximate queries
 * @param run the files and the names of the queries
 * @param log_sizes called as log_sizes(measurement_file) to append the sizes of the data structures to the measurement
 *        line
 */
template <typename index_t, typename log_sizes_fnc_t>
void run_apm_count_queries(const index_t& index, apm_query_cli_t& apm, const apm_query_run_t& run,
    log_sizes_fnc_t log_sizes);

// ############################# LOCATE #############################

/**
 * @brief locates the occurrences of a read on one strand (with -sam, -bam, -paf, -bed or -strings) and sorts them by position;
 *        with k > 0 or an error model, std::runtime_error is thrown if the read is too short for the search scheme
 *        (see fits_search_scheme)
 * @tparam cm whether the occurrences have a CIGAR
 * @tparam index_t type of the index
 * @param apm the options of the approximate queries
 * @param index the index
 * @param name the name of the read
 * @param read the read as it is searched
 * @param qual the qualities of the read
 * @param reverse whether read is the reverse complement of the original read
 * @param strand is set to the occurrences and their CIGARs
 */
template <cigar_mode_t cm, typename index_t>
void locate_strand(const apm_query_cli_t& apm, const index_t& index, const std::string& name, const std::string& read,
    const std::string& qual, bool reverse, strand_occurrences_t<cm>& strand);

/**
 * @brief locates the approximate occurrences of the patterns of the patterns file and prints the summary
 * @tparam cm whether the occurrences have a CIGAR (with -sam, -bam or -paf without -no-cigar)
 * @tparam index_t type of the index (a move_rb that supports approximate pattern matching and locates all occurrences)
 * @tparam log_sizes_fnc_t type of log_sizes
 * @param index the index
 * @param apm the options of the approximate queries
 * @param run the files and the names of the queries
 * @param log_sizes called as log_sizes(measurement_file) to append the sizes of the data structures to the measurement
 *        line
 */
template <cigar_mode_t cm, typename index_t, typename log_sizes_fnc_t>
void run_apm_locate_queries(const index_t& index, apm_query_cli_t& apm, const apm_query_run_t& run,
    log_sizes_fnc_t log_sizes);

#include <move_rb/apm/query_cli.tpp>

#endif // MOVE_R_MOVE_RB_APM_QUERY_CLI_HPP
