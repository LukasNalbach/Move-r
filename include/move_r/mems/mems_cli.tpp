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
 * @file mems_cli.tpp
 * @brief the mode mems of move-r and move-rb: options, documents and the queries of a patterns file
 */

#ifndef MOVE_R_MOVE_R_MEMS_MEMS_CLI_TPP
#define MOVE_R_MOVE_R_MEMS_MEMS_CLI_TPP

#include <move_r/mems/mems_cli.hpp>

inline std::string_view document_report_name(document_report_t report)
{
    switch (report) {
        case document_report_t::count: return "count";
        case document_report_t::list: return "list";
        default: return "none";
    }
}

inline void print_mems_options(help_printer& h, [[maybe_unused]] const std::string& tool)
{
    h.option("-type <type>", "mems | mums (default: mems)",
        "mems: the maximal exact matches, the substrings of a pattern that occur in the text and cannot be extended "
        "in either direction (the SMEMs of BWA and ropebwt3)\n"
        "mums: the maximal unique matches, the MEMs that occur exactly once in the text and (without "
        "-unique-in-text) in the pattern");
    h.option("-min-length <length>", "integer >= 1 (default: " + std::to_string(mems_cli_t().min_length) + ")",
        "report only matches of at least this many symbols");
    h.option("-min-occ <k>", "integer >= 1 (default: " + std::to_string(mems_cli_t().min_occ) + ")",
        "report the k-MEMs: the substrings of a pattern that occur at least k times and cannot be extended in either "
        "direction without occurring fewer than k times (1: the MEMs)");
    h.option("-unique-in-text", "", "with -type mums: require uniqueness only in the text");
    h.option("-locate", "", "locate all occurrences of every match (else only count them)");
    h.option("-docs", "", "append the number of documents containing each match and their names to its line (the "
        "documents are the records of the FASTA input, or its input files if the index was built with -docs-per-file)");
    h.option("-docs-counts", "", "append only the number of documents containing each match");
}

inline bool read_mems_option(cli_arguments& args, const std::string& option, mems_cli_t& mems)
{
    if (option == "-type") {
        const std::string type = args.value(option);
        if (type == "mems") mems.match_type = match_type_t::mems;
        else if (type == "mums") mems.match_type = match_type_t::mums;
        else throw usage_error("-type expects mems or mums");
    } else if (option == "-locate") {
        mems.locate_all = true;
    } else if (option == "-min-length") {
        mems.min_length = args.integer(option, 1);
    } else if (option == "-unique-in-text") {
        mems.unique_in_text = true;
    } else if (option == "-min-occ") {
        mems.min_occ = args.integer(option, 1);
    } else if (option == "-docs" || option == "-docs-counts") {
        if (mems.document_report != document_report_t::none) throw usage_error("give only one of -docs and -docs-counts");
        mems.document_report = option == "-docs" ? document_report_t::list : document_report_t::count;
    } else {
        return false;
    }

    return true;
}

template <typename index_t>
inline uint64_t mems_text_length(const index_t& index)
{
    if constexpr (requires { index.forward_index(); }) return index.forward_index().input_size();
    else return index.input_size();
}

template <typename index_t>
inline const document_structures& mems_documents(const mems_cli_t& mems, const index_t& index,
    const mems_query_run_t& run, document_structures& owned)
{
    if (mems.document_report == document_report_t::none) return owned;
    return query_documents(index.documents(), index.seq_data(), run.path_index_file, owned);
}

template <query_support_t query_support, typename index_t, typename search_fnc_t, typename locate_fnc_t,
    typename log_sizes_fnc_t>
inline void run_mems_queries(const index_t& index, const document_structures& docs, const mems_cli_t& mems,
    const mems_query_run_t& run, search_fnc_t search, locate_fnc_t locate, log_sizes_fnc_t log_sizes)
{
    pattern_reader reader(run.path_patterns_file);
    require_readable(reader, run.path_patterns_file);
    const uint64_t threads = run.options.threads;
    const bool mums = mems.match_type == match_type_t::mums;
    const bool list_documents = mems.document_report == document_report_t::list;
    const bool documents = mems.document_report != document_report_t::none;
    const uint64_t baseline_alloc = malloc_count_current();
    malloc_count_reset_peak();

    // the counters and buffers of a thread
    struct alignas(cache_line_bytes) thread_state_t {
        document_query doc_query;
        // the documents that contain the current match, in increasing order (see document_query::list_from)
        std::vector<uint64_t> match_documents {};
        std::vector<uint48_t> occ {}; // the text positions of the occurrences of the current match (unsorted)
        std::vector<std::string_view> sequences {}; // [0..c-1] pattern j of the current chunk of c patterns
        // -type mums: key j: pattern P_j of the chunk; value [0..m-1]: value i = the length of the longest prefix of
        // P_j[i..m-1] that also occurs at another position of P_j (see max_lcp_with_other_suffixes)
        std::unordered_map<uint64_t, no_init_vector<uint64_t>> longest_other {};
        uint64_t num_documents = 0; // the number of documents summed over the matches
        uint64_t num_matches = 0;
        uint64_t num_occurrences = 0;
        uint64_t num_located = 0;
        uint64_t sum_lengths = 0; // the sum of the lengths of the matches
        uint64_t checksum = 0;
        uint64_t time_query = 0;
    };

    std::vector<thread_state_t> states;
    states.reserve(threads);

    for (uint64_t t = 0; t < threads; t++) states.push_back({ .doc_query = document_query(docs) });

    pattern_processing_t processing { .threads = threads, .num_interleaved = run.num_interleaved,
        .reverse_complements = run.options.reverse_complements, .upper_case = index.seq_data().has_sequences(),
        .outputs = { run.output_file.is_open() ? &run.output_file : nullptr } };

    const pattern_totals_t totals = process_patterns(reader, processing,
        [&](const pattern_chunk& chunk, uint64_t thread) {
            thread_state_t& st = states[thread];
            st.sequences.clear();
            for (uint64_t j = 0; j < chunk.size(); j++) st.sequences.emplace_back(chunk.pattern(j).seq);
            std::vector<uint64_t>& match_documents = st.match_documents;
            std::vector<uint48_t>& occ = st.occ;

            // reports the match P_j[pos..pos+len-1] with the search context ctx
            auto report = [&](uint64_t j, uint64_t pos, uint64_t len, const auto& ctx) {

                if (mums) {
                    if (ctx.num_occ() != 1) return;

                    if (!mems.unique_in_text) {
                        auto [it, inserted] = st.longest_other.try_emplace(j);
                        if (inserted) it->second = max_lcp_with_other_suffixes(chunk.pattern(j).seq);
                        if (it->second[pos] >= len) return;
                    }
                }

                st.num_matches++;
                st.num_occurrences += ctx.num_occ();
                st.sum_lengths += len;
                st.checksum += pos + len + ctx.num_occ();
                [[maybe_unused]] bool located = false; // true <=> occ contains the located occurrences of the match
                uint64_t num_match_documents = 0; // the number of documents containing the match

                if (documents) {
                    match_documents.clear();
                    auto add = [&](uint64_t document) { match_documents.push_back(document); };

                    // the documents of the located occurrences
                    if constexpr (query_support == LOCATE) {
                        locate(ctx, occ);
                        located = true;

                        st.doc_query.list_from([&](auto&& report_document) {
                            for (uint64_t o : occ) report_document(docs.documents().document_of(o));
                        }, add);
                    }

                    num_match_documents = match_documents.size();
                    st.num_documents += num_match_documents;
                }

                if constexpr (query_support == LOCATE) {

                    if (mems.locate_all) {
                        if (!located) locate(ctx, occ);
                        st.num_located += occ.size();
                        for (uint64_t o : occ) st.checksum += o;
                    }
                }

                if (run.output_file.is_open()) {
                    string_appender out(chunk.out(j));
                    out << chunk.pattern(j).name << '\t' << pos << '\t' << len << '\t' << ctx.num_occ();

                    if (documents) {
                        out << '\t' << num_match_documents;

                        if (list_documents) {
                            out << '\t';
                            append_document_names(out, docs.documents(), match_documents);
                        }
                    }

                    if constexpr (query_support == LOCATE) {

                        if (mems.locate_all) {
                            ips2ra::sort(occ.begin(), occ.end(), key_of_value {});
                            for (uint64_t o : occ) out << '\t' << o;
                        }
                    }

                    out << '\n';
                }

            };

            // finishes pattern P_j
            auto done = [&](uint64_t j) { st.longest_other.erase(j); };

            auto start = now();
            search(st.sequences, report, done);
            st.time_query += time_diff_ns(start, now());
        });

    if (totals.patterns == 0) throw std::runtime_error(run.path_patterns_file + " contains no patterns");
    const uint64_t num_patterns = totals.patterns;
    uint64_t num_documents = 0;
    uint64_t num_matches = 0;
    uint64_t num_occurrences = 0;
    uint64_t num_located = 0;
    uint64_t sum_lengths = 0;
    uint64_t checksum = 0;
    uint64_t time_query = 0;

    for (const thread_state_t& st : states) {
        num_documents += st.num_documents;
        num_matches += st.num_matches;
        num_occurrences += st.num_occurrences;
        num_located += st.num_located;
        sum_lengths += st.sum_lengths;
        checksum += st.checksum;
        time_query += st.time_query;
    }

    query_summary_t summary {
        .pattern_details = "matches of at least " + format_number(mems.min_length)
            + (mems.min_length == 1 ? " symbol" : " symbols")
            + (mems.min_occ > 1 ? " with at least " + format_number(mems.min_occ) + " occurrences" : ""), .time_query = time_query,
        .result_name = mums ? "MUM" : "MEM",
        .num_results = num_matches,
        .additional_memory = is_malloc_count_linked ? malloc_count_peak() - baseline_alloc : 0 };
    summary.results.push_back(format_count_line(mums ? "MUMs" : (mems.min_occ > 1 ? "k-MEMs" : "MEMs"), num_matches,
        num_patterns, "sum of the lengths " + format_number(sum_lengths) + " symbols"));
    summary.results.push_back(format_count_line("occurrences of the matches", num_occurrences, num_patterns));
    if (documents) summary.results.push_back(format_count_line("documents of the matches", num_documents, num_patterns));

    print_query_summary(totals, threads, summary);

    if (run.options.measurement_file.is_open()) {
        {
            result_line line(run.options.measurement_file);
            line("algo", std::string(match_type_name(mems.match_type)) + "_" + run.measurement_name)
                ("text", run.options.text_name)
                ("n", mems_text_length(index))
                ("pattern_length", totals.symbols / num_patterns)
                ("num_patterns", num_patterns)
                ("min_length", mems.min_length)
                ("min_occ", mems.min_occ)
                ("documents", document_report_name(mems.document_report))
                ("num_documents", num_documents)
                ("num_in_flight", run.num_interleaved)
                ("locate", mems.locate_all)
                ("unique_in_text", mems.unique_in_text)
                ("num_matches", num_matches)
                ("sum", sum_lengths)
                ("num_occurrences", num_occurrences)
                ("num_located", num_located)
                ("num_threads", threads)
                ("time_query", time_query)
                ("time_wall", totals.time_wall)
                ("checksum", checksum);
            log_sizes(run.options.measurement_file);
        }

        run.options.measurement_file.close();
    }
}

#endif // MOVE_R_MOVE_R_MEMS_MEMS_CLI_TPP
