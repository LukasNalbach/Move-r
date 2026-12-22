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
 * @file build_index.tpp
 * @brief the construction of a move_r index: its phases, the number of threads and the logging
 */

#ifndef MOVE_R_MOVE_R_CONSTRUCTION_BUILD_INDEX_TPP
#define MOVE_R_MOVE_R_CONSTRUCTION_BUILD_INDEX_TPP

#include <libsais40_types.hpp>
#include <move_r/move_r.hpp>

template <move_r_support support>
void move_r<support>::construction::choose_sa_samples_layout()
{
    samples_layout = _at_run_boundaries;

    /* if the index stores M_Phi_inv, the samples are stored as its input intervals (in a bidirectional index
       only if SA is sampled at both ends of each run) */
    if constexpr (support == _locate_move) {
        samples_layout = _as_phi_inv_intervals;
    } else if constexpr (support == _locate_move_bi) {
        if (samples_at_run_ends()) samples_layout = _as_phi_inv_intervals;
    }
}

template <move_r_support support>
void move_r<support>::construction::start_construction()
{
    time = now();
    time_start = time;
    threads_scope.emplace(p);
    prefix_tmp_files = temporary_file_path("move-r_", tmp_files_beside(params));
    baseline_mem_usage = malloc_count_current();

    // the peak of an enclosing construction (e.g., of a move_rb) is restored when this one ends (see peak_scope)
    if (params.log) peak_measurement.emplace();
}

template <move_r_support support>
void move_r<support>::construction::limit_num_threads()
{
    if (p > 1 && move_r_min_symbols_per_thread * p > n) {
        const uint64_t requested = p;
        p = std::max<uint64_t>(1, n / move_r_min_symbols_per_thread);
        p_ = std::min<uint64_t>(p_, p);
        log_note(params.log, "warning: using " + format_threads(p) + " instead of " + format_number(requested)
            + " (at most n/" + std::to_string(move_r_min_symbols_per_thread) + " threads for n = " + format_number(n)
            + ")");
    }
}

template <move_r_support support>
void move_r<support>::construction::log_phase_end(const std::string& mf_key)
{
    ::log_phase_end(params.log, time, params.measurement_file,
        mf_key.empty() ? mf_key : mf_key + params.measurement_key_suffix);

    if (params.log && params.measurement_file != nullptr && !mf_key.empty()) {
        *params.measurement_file << " live_" << measurement_phase(mf_key + params.measurement_key_suffix)
                       << "=" << idx.size_in_bytes();
    }
}

template <move_r_support support>
void move_r<support>::construction::log_phase_end_quiet(const std::string& mf_key)
{
    if (!params.log) return;
    const std::string key = mf_key + params.measurement_key_suffix;
    const std::string phase = measurement_phase(key);

    if (params.measurement_file != nullptr) {
        *params.measurement_file << " " << key << "=" << time_diff_ns(time, now()) << " peak_" << phase << "=" << phase_peak()
                       << " held_" << phase << "=" << phase_allocated() << " live_" << phase << "=" << idx.size_in_bytes();
    }

    note_peak();
}

template <move_r_support support>
void move_r<support>::construction::log_mds_phase_end(const std::string& time_key, const std::string& count_key, uint64_t count)
{
    if (!params.log) return;
    if (params.mf_mds != nullptr) *params.mf_mds << std::endl;
    if (params.measurement_file != nullptr)
        *params.measurement_file << " " << time_key << params.measurement_key_suffix << "=" << time_diff_ns(time, now())
                       << " peak_" << measurement_phase(time_key + params.measurement_key_suffix) << "=" << phase_peak()
                       << " " << count_key << params.measurement_key_suffix << "=" << count;
    log_block_end(true);
}

template <move_r_support support>
void move_r<support>::construction::log_peak_mem_usage()
{
    if (!params.log || !is_malloc_count_linked || params.peak_memory_usage != nullptr) return;
    log_peak_memory_usage("peak memory usage until now", overall_peak() - baseline_mem_usage, n);
}

template <move_r_support support>
move_r<support>::construction::construction(move_r<support>& index,
    move_r_input_view& T, bool delete_T, move_r_params params_)
    : inp_width(T.symbol_width())
    , byte_alphabet(T.byte_alphabet())
    , T_inp(T)
    , idx(index)
    , params(std::move(params_))
{
    this->delete_T = delete_T;
    p = params.num_threads;
    reversed = params.reversed;
    pfp_prefix = params.pfp_cache ? move_r<support>::pfp_cache_path(params, reversed) : "";
    pfp_cache = !pfp_prefix.empty();
    if (pfp_cache && std::filesystem::exists(pfp_prefix)) pfp_cache_descriptor.open(pfp_prefix);
    idx.byte_alphabet = byte_alphabet;
    idx.sigma = params.alphabet_size;
    idx.a = params.a;
    start_construction();

    if (!is_bidirectional && params.documents != nullptr) {
        // the multi-MUMs are found in parallel from the suffix array samples while the LCP minima are built
        if (!params.multi_mums_file.empty() && !has_lcp_minima)
            throw std::invalid_argument("move_r: the multi-MUMs of the documents are found only with LCP minima");

        // the documents of a pattern are computed from its located occurrences
        if (!supports_multiple_locate && params.multi_mums_file.empty()) {
            throw std::invalid_argument("move_r: an index that does not locate all occurrences stores no documents "
                "(it uses them only to find the multi-MUMs)");
        }
    }

    const std::string& input_file = params.input_file;
    n = move_r<support>::input_length(T, params);

    // in the suffix array modes, a suffix array with 40-bit entries is built (see move_r_max_input_length_sa)
    if (!move_r_builds_runs_file(params.mode) && n - 1 > move_r_max_input_length_sa) {
        throw std::runtime_error("the input is too long for the construction modes sa and sa-space (at most 2^"
            + std::to_string(std::bit_width(move_r_max_input_length_sa)) + " - 1 input symbols); use the "
            "construction mode pfp");
    }

    // the positions are stored with at most 48 bits (see move_r_max_input_length)
    if (n - 1 > move_r_max_input_length) {
        throw std::runtime_error("the input is too long (at most 2^"
            + std::to_string(std::bit_width(move_r_max_input_length)) + " - 2 input symbols)");
    }

    idx.n = n;

    if (!move_r_builds_runs_file(params.mode)) {
        if (file_input()) read_t_from_file(input_file);
        else T.push_back(0);

        if (idx.sigma == 0) preprocess_t(input_file);
        build_index();

        if (!delete_T && !file_input()) {
            T.resize(n - 1);
            if (!is_bidirectional) unmap_t();
        }
    } else {
        // without a cache, the RLBWT and its samples are written to files with the prefix prefix_tmp_files
        if (!uses_pfp_cache()) pfp_prefix = prefix_tmp_files;
        // for a FASTA file that is read once, the alphabet map is computed by the parsing (see
        // build_rlbwt_pfp_fasta_once)
        if (idx.sigma == 0 && !reads_fasta_once()) preprocess_t(input_file);

        try {
            build_index();
        } catch (...) {
            if (!is_bidirectional && !file_input() && !delete_T) unmap_t();
            throw;
        }

        // a file input has not been remapped (it is read through the alphabet map, see preprocess_t)
        if (!is_bidirectional && !file_input() && !delete_T) unmap_t();
    }

    // the documents, if build_lcp_minima has not stored them (see build_move_r_documents)
    if (params.documents != nullptr && !is_bidirectional && idx._docs.empty())
        idx._docs = document_structures(*params.documents);

    // the context table of an index of its own (see move_r::build_context_table)
    if (!is_bidirectional && params.context_table_share > 0) {
        log_phase_start("building the context table");
        idx.build_context_table(params.context_table_share, p);
        log_phase_end("time_build_context_table");

        if (params.log && idx._ctx_len != 0) {
            log_message("context table: " + format_count(idx.context_table_size(), "string") + " of length "
                + std::to_string(idx._ctx_len));
        }
    }

    log_finished();

    if (params.peak_memory_usage != nullptr) {
        *params.peak_memory_usage = std::max(*params.peak_memory_usage, overall_peak() - baseline_mem_usage);
    }
}

template <move_r_support support>
void move_r<support>::construction::build_index()
{
    limit_num_threads();

    // sigma is stored with 32 bits (see serialize)
    if (idx.sigma > std::numeric_limits<uint32_t>::max()) {
        throw std::runtime_error("move_r: the input contains " + std::to_string(idx.sigma - 1) +
            " distinct symbols, but at most 2^32 - 2 are supported");
    }

    if (move_r_builds_runs_file(params.mode)) {
        rlbwt_from_pfp = true;
        build_rlbwt_pfp();
    }

    if (!rlbwt_from_pfp) build_sa();
    build_rlbwt_c();
    log_statistics();
    choose_sa_samples_layout();

    /* true <=> data structures are stored on disk while they are not needed; they take O(r) words, and if I_Phi_inv,
       the largest of them with its 2r values, fits into the buffer of a file written with O_DIRECT, storing them does
       not lower the peak memory usage */
    const bool spill = params.mode != _suffix_array
        && 2 * r * sizeof(uint64_t) >= direct_filebuf_base::buffer_length;

    // after I_LF has been built, the RLBWT is only read to build I_Phi_inv from the suffix array
    const bool rlbwt_read_later = !rlbwt_from_pfp;
    const bool spill_rlbwt = spill && rlbwt_read_later;

    build_ilf();
    choose_revert_starts();
    if (!rlbwt_read_later) release_rlbwt();
    if (spill_rlbwt) store_rlbwt();
    build_mlf();
    if (spill_rlbwt) load_rlbwt();

    if (rlbwt_from_pfp && needs_LCP_run) read_lcp_run_pfp();

    if constexpr (!builds_SA_samples) {
        build_SA_run_from_iphi_inv();
        build_data_structures_over_l_();
    } else {
        if (rlbwt_from_pfp) read_iphi_inv_pfp();
        else if constexpr (support == _locate_one_bi) build_sa_run_from_sa();
        else build_iphi_inv_from_sa();

        if constexpr (needs_LCP_run) {
            if (!rlbwt_from_pfp) build_plcp_run();
        }

        build_SA_run_from_iphi_inv();

        if constexpr (has_locate_move) {
            // M_LF and the data structures over L' are kept in memory while M_Phi and M_Phi_inv are built, if M_Phi is
            // built
            const bool spill_lf = spill && !has_mphi;

            build_data_structures_over_l_();

            if (spill_lf) {
                store_data_structures_over_l_();
                store_mlf();
            }

            if constexpr (has_mphi) {
                build_iphi();
                // sort_iphi reads I_Phi_inv, if LCP_run is not empty
                sort_iphi();
                build_mphi();
            }

            // builds plcp_pair, if sort_iphi has not built it
            if (!LCP_run.empty()) build_plcp_pair();
            sort_iphi_inv();
            if (spill_lf && samples_layout == _as_phi_inv_intervals) store_run_ranks();
            build_mphi_inv();
            plcp_pair = interleaved_bit_aligned_vectors();

            if (spill_lf) load_mlf();
            if (spill_lf) load_data_structures_over_l_();

            if constexpr (has_lcp_minima) build_lcp_minima();
            if (samples_layout == _as_phi_inv_intervals) build_SA_Phi_inv();
        } else if constexpr (has_SA_rlz) {
            // with LCP minima, the M_Phi_inv the rlz construction builds stores the PLCP values (see build_lcp_minima)
            if constexpr (has_temporary_plcp) build_plcp_pair();
            build_data_structures_over_l_();
            if (spill) store_data_structures_over_l_();

            // M_LF and SA_run are kept in memory, since the rlz construction reads them (see SA_rlz_reader)
            sort_iphi_inv();
            build_SA_rlz();

            if (spill) load_data_structures_over_l_();

            if constexpr (has_lcp_minima) {
                // build_SA_rlz has built M_Phi_inv, unless it has read SA from memory
                if (idx._M_Phi_inv.empty()) build_mphi_inv();
                plcp_pair = interleaved_bit_aligned_vectors();
                build_lcp_minima();
            }
        } else if constexpr (has_lcp_minima) {
            // count-lcp and locate-one-lcp: the temporary M_Phi_inv with the PLCP values (see has_temporary_mphi_inv)
            build_plcp_pair();
            sort_iphi_inv();
            build_mphi_inv();
            plcp_pair = interleaved_bit_aligned_vectors();
            build_lcp_minima();
            build_data_structures_over_l_();
        } else {
            // _locate_one and _locate_one_bi store only the samples
            I_Phi_inv.clear();
            build_data_structures_over_l_();
        }
    }
}

template <move_r_support support>
void move_r<support>::construction::log_finished()
{
    if (!params.log) return;
    uint64_t time_construction = time_diff_ns(time_start, now());
    uint64_t peak_mem_usage = overall_peak() - baseline_mem_usage;

    // for a sub-index of a larger construction, the summary is written only to the measurement file
    if (!is_bidirectional && params.peak_memory_usage == nullptr) {
        // the sizes are a block of their own (see log_empty_line)
        log_empty_line(true);
        log_output_size("index", idx.size_in_bytes(), n);
        idx.log_data_structure_sizes();
        // if the pfp output was read from a cache, the construction time does not include the BWT construction, so
        // no throughput is printed
        log_construction_summary("move-r", time_construction, n, is_malloc_count_linked ? peak_mem_usage : peak_not_measured,
            !idx._rlbwt_from_cache, idx._rlbwt_from_cache ? "the RLBWT" : "");
    }

    if (params.measurement_file != nullptr) {
        const std::string& sfx = params.measurement_key_suffix;
        *params.measurement_file << " time_construction" << sfx << "=" << time_construction;
        *params.measurement_file << " throughput_in_mb_per_s" << sfx << "=" << throughput_in_mb_per_s(n, time_construction);
        *params.measurement_file << " peak_mem_usage" << sfx << "=" << peak_mem_usage;
        idx.log_data_structure_sizes(*params.measurement_file, sfx);
    }
}

template <move_r_support support>
void move_r<support>::construction::log_statistics()
{
    if (!params.log) return;
    double n_r = std::round(100.0 * ((n - 1) / (double)r)) / 100.0;

    if (params.measurement_file != nullptr) {
        const std::string& sfx = params.measurement_key_suffix;
        *params.measurement_file << " n" << sfx << "=" << n;
        *params.measurement_file << " sigma" << sfx << "=" << std::to_string(idx.sigma);
        *params.measurement_file << " r" << sfx << "=" << r;
    }

    log_message("n = " + format_number(n - 1) + ", r = " + format_number(r) + ", n/r = " + format_ratio(n_r)
        + ", sigma = " + format_number(idx.sigma) + "\n");
}

template <move_r_support support>
void move_r<support>::construction::end_grouped_phase(const std::string& message, uint64_t bytes, bool with_size, const std::string& mf_key, bool logged)
{
    const uint64_t ns = time_diff_ns(time, now());
    log_phase_end_quiet(mf_key);
    const size_t space = message.find(' ');
    if (logged) log_grouped(params.log, message.substr(0, space), message.substr(space + 1), bytes, with_size, ns);
    time = now();
}

#endif // MOVE_R_MOVE_R_CONSTRUCTION_BUILD_INDEX_TPP
