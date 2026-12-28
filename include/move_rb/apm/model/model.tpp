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
 * @file model.tpp
 * @brief parsing error models (apm_model_t), compiling them for a pattern (apm_costs_t) and aligning a pattern against a
 *        text window under a model (apm_costs_t, apm_cost_band)
 */

#ifndef MOVE_R_MOVE_RB_APM_MODEL_MODEL_TPP
#define MOVE_R_MOVE_RB_APM_MODEL_MODEL_TPP

#include <move_rb/apm/model/model.hpp>

inline std::pair<uint64_t, uint64_t> apm_range_t::absolute(uint64_t m) const
{
    auto abs = [m](int64_t x) -> uint64_t {
        if (x < 0) return x + int64_t(m) < 0 ? 0 : uint64_t(x + int64_t(m));
        return std::min<uint64_t>(uint64_t(x), m);
    };

    uint64_t b = abs(beg);
    uint64_t e = abs(end);
    return {b, std::max(b, e)};
}

inline uint64_t parse_apm_value(std::string_view str, const std::string& what)
{
    if (str == "inf") return apm_forbidden;
    if (str.empty() || str.find_first_not_of("0123456789") != std::string_view::npos)
        throw std::invalid_argument("invalid " + what + " '" + std::string(str) + "'");
    return std::stoull(std::string(str));
}

// parses a comma-separated list of the operations s, i, d, oi, od and o into a mask of apm_op_t
inline uint8_t parse_apm_ops(std::string_view str)
{
    uint8_t ops = 0;

    while (true) {
        const uint64_t comma = str.find(',');
        const std::string_view op = str.substr(0, comma);
        if (op == "s") ops |= APM_SUB;
        else if (op == "i") ops |= APM_INS;
        else if (op == "d") ops |= APM_DEL;
        else if (op == "oi") ops |= APM_OPEN_INS;
        else if (op == "od") ops |= APM_OPEN_DEL;
        else if (op == "o") ops |= APM_OPEN;
        else throw std::invalid_argument("invalid operation '" + std::string(op) + "' (allowed: s, i, d, oi, od, o, separated by commas)");
        if (comma == std::string_view::npos) return ops;
        str = str.substr(comma + 1);
    }
}

inline apm_range_t parse_apm_range(std::string_view str)
{
    auto parse_int = [&](std::string_view s) -> int64_t {
        bool neg = !s.empty() && s[0] == '-';
        std::string_view digits = neg ? s.substr(1) : s;
        if (digits.empty() || digits.find_first_not_of("0123456789") != std::string_view::npos)
            throw std::invalid_argument("invalid range '" + std::string(str) + "'");
        int64_t v = std::stoll(std::string(digits));
        return neg ? -v : v;
    };

    apm_range_t range;
    uint64_t colon = str.find(':');

    if (colon == std::string_view::npos) {
        range.beg = parse_int(str);
        range.end = range.beg == -1 ? std::numeric_limits<int64_t>::max() : range.beg + 1;
        return range;
    }

    if (colon > 0) range.beg = parse_int(str.substr(0, colon));
    if (colon + 1 < str.size()) range.end = parse_int(str.substr(colon + 1));
    return range;
}

// splits "<head>[@<range>]" into head and range
inline std::string_view split_apm_range(std::string_view str, apm_range_t& range)
{
    uint64_t at = str.find('@');
    if (at == std::string_view::npos) return str;
    range = parse_apm_range(str.substr(at + 1));
    return str.substr(0, at);
}

// splits "<head>[/<from>,<to>]" into head and the symbols of P (from) and of the text (to)
inline std::string_view split_apm_symbols(std::string_view str, std::string& from, std::string& to)
{
    uint64_t slash = str.find('/');
    if (slash == std::string_view::npos) return str;
    std::string_view syms = str.substr(slash + 1);
    uint64_t comma = syms.find(',');
    if (comma == std::string_view::npos) throw std::invalid_argument("missing ',' in '" + std::string(syms) + "'");
    from = std::string(syms.substr(0, comma));
    to = std::string(syms.substr(comma + 1));
    return str.substr(0, slash);
}

// throws std::invalid_argument if the operations ops have symbols that they do not involve
inline void check_apm_symbols(uint8_t ops, const std::string& from, const std::string& to)
{
    if (!to.empty() && (ops & (APM_INS | APM_OPEN_INS)))
        throw std::invalid_argument("text symbols are only allowed for substitutions, deletions and openings of gaps of deletions (s, d, od)");
    if (!from.empty() && (ops & (APM_DEL | APM_OPEN_DEL)))
        throw std::invalid_argument("pattern symbols are only allowed for substitutions, insertions and openings of gaps of insertions (s, i, oi)");
}

inline apm_cost_rule_t parse_apm_cost_rule(std::string_view str)
{
    apm_cost_rule_t rule;
    str = split_apm_symbols(str, rule.from, rule.to);
    str = split_apm_range(str, rule.range);
    uint64_t eq = str.find('=');
    if (eq == std::string_view::npos) throw std::invalid_argument("missing '=' in '" + std::string(str) + "'");
    rule.ops = parse_apm_ops(str.substr(0, eq));
    uint64_t cost = parse_apm_value(str.substr(eq + 1), "cost");
    if (cost > apm_forbidden) throw std::invalid_argument("cost too large");
    rule.cost = uint16_t(cost);
    return rule;
}

inline apm_counter_t parse_apm_counter(std::string_view str)
{
    apm_counter_t counter;
    str = split_apm_symbols(str, counter.from, counter.to);
    str = split_apm_range(str, counter.range);
    uint64_t eq = str.find('=');
    if (eq == std::string_view::npos) throw std::invalid_argument("missing '=' in '" + std::string(str) + "'");
    counter.ops = parse_apm_ops(str.substr(0, eq));
    uint64_t max = parse_apm_value(str.substr(eq + 1), "counter bound");
    if (max > apm_max_counter_bound)
        throw std::invalid_argument("counter bound must be at most " + std::to_string(apm_max_counter_bound));
    counter.max = uint16_t(max);
    return counter;
}

inline apm_class_t parse_apm_class(std::string_view str)
{
    apm_class_t cls;
    str = split_apm_range(str, cls.range);
    uint64_t comma = str.find(',');
    if (comma == std::string_view::npos) throw std::invalid_argument("missing ',' in '" + std::string(str) + "'");
    cls.from = std::string(str.substr(0, comma));
    cls.to = std::string(str.substr(comma + 1));
    return cls;
}

inline uint16_t apm_score_t::cost_of(double factor) const
{
    if (factor <= 0) return apm_forbidden;
    const double cost = std::floor(-std::log10(factor) * scale + 1e-9);
    if (cost >= apm_forbidden) return apm_forbidden;
    return uint16_t(cost);
}

inline uint16_t apm_score_t::bound() const
{
    const double cost = std::ceil(-std::log10(min_score) * scale - 1e-9);
    return uint16_t(std::clamp<double>(cost, 0, aprx_occ_max_err));
}

inline uint64_t apm_score_t::max_substitutions() const
{
    if (kind != APM_SCORE_MIT) return 0;

    /* with n substitutions, the factors of the score are at most 1 for the positions, 1 / n^2 for their number and,
       since their mean distance is at most the distance s of the first and the last scored position divided by n - 1,
       1 / (4 (n - 2) / (n - 1) + 1) for their distance (s cancels) */
    auto largest_score = [](uint64_t n) {
        if (n <= 1) return 1.0;
        return 1 / (4 * double(n - 2) / double(n - 1) + 1) / double(n * n);
    };

    uint64_t n = 0;
    while (n < apm_max_counter_bound && largest_score(n + 1) >= min_score) n++;
    return n;
}

/* reads the factors of a score from one line "<position> <symbol of P> <text symbol> <factor>" per substitution,
   insertion (the text symbol is a dash) or deletion (the symbol of P is a dash); the factors of the insertions and the
   deletions are appended to gap_factors, unless it is nullptr */
inline std::vector<apm_score_factor_t> read_apm_score_factors(std::istream& in, const std::string& source,
    std::vector<apm_score_factor_t>* gap_factors = nullptr)
{
    std::vector<apm_score_factor_t> factors;
    std::string line;

    for (uint64_t line_number = 1; std::getline(in, line); line_number++) {
        std::istringstream words(line);
        apm_score_factor_t factor;
        std::string from, to, value;
        if (!(words >> factor.pos)) continue;

        if (!(words >> from >> to >> value) || from.size() != 1 || to.size() != 1)
            throw std::invalid_argument(source + ", line " + std::to_string(line_number) + ": expected a position, "
                "a symbol of the pattern, a text symbol and a factor");

        factor.from = from[0];
        factor.to = to[0];

        if (!parse_double(value, factor.factor) || !(0 <= factor.factor && factor.factor <= 1))
            throw std::invalid_argument(source + ", line " + std::to_string(line_number) + ": the factor " + value +
                " is not in [0, 1]");

        const bool gap = factor.from == '-' || factor.to == '-';

        if (gap && (gap_factors == nullptr || factor.from == factor.to))
            throw std::invalid_argument(source + ", line " + std::to_string(line_number) + ": a dash is only allowed "
                "as one of the two symbols of an insertion or a deletion");

        (gap ? *gap_factors : factors).emplace_back(factor);
    }

    if (factors.empty() && (gap_factors == nullptr || gap_factors->empty()))
        throw std::invalid_argument(source + " has no factors");

    return factors;
}

inline apm_score_t parse_apm_score(const std::string& str)
{
    apm_score_t score;

    if (str == "cfd") {
        score.kind = APM_SCORE_CFD;
        std::istringstream table{std::string(apm_score_tables::cfd)};
        score.factors = read_apm_score_factors(table, "the table of the CFD score");
        std::istringstream gap_table{std::string(apm_score_tables::cfd_bulges)};
        read_apm_score_factors(gap_table, "the table of CFD bulge factors", &score.bulge_factors);
        return score;
    }

    if (str == "mit") {
        score.kind = APM_SCORE_MIT;

        // a substitution at position i multiplies the score by 1 - mit[i], whichever symbols it aligns
        for (uint64_t i = 0; i < std::size(apm_score_tables::mit); i++) {
            for (char from : std::string_view("ACGT")) {
                for (char to : std::string_view("ACGT")) {
                    if (from == to) continue;
                    score.factors.emplace_back(apm_score_factor_t{i, from, to, 1 - apm_score_tables::mit[i]});
                }
            }
        }

        return score;
    }

    std::ifstream table(str);
    if (!table) throw std::invalid_argument("cannot read " + str);
    score.kind = APM_SCORE_PRODUCT;
    score.factors = read_apm_score_factors(table, str, &score.bulge_factors);
    return score;
}

inline uint16_t set_apm_min_score(apm_model_t& model, double min_score, distance_metric_t metric)
{
    if (model.score.kind == APM_SCORE_NONE) throw std::invalid_argument("the model has no score");
    if (!(0 < min_score && min_score <= 1)) throw std::invalid_argument("the score threshold must be in (0, 1]");
    model.score.min_score = min_score;

    /* the largest scale whose cost bound is at most aprx_occ_max_err, the largest cost an occurrence stores, and with
       the edit distance at most edit_distance_max_errors, the most errors of its search; with min_score = 1, the bound
       is 0, and the scale is large, so that the factors below 1 cost more than 0 */
    const uint64_t max_bound = metric == EDIT_DISTANCE ? std::min<uint64_t>(aprx_occ_max_err, edit_distance_max_errors)
        : aprx_occ_max_err;
    const double log_min_score = -std::log10(min_score);
    model.score.scale = log_min_score > 0 ? double(max_bound) / log_min_score : double(apm_forbidden);

    /* with the edit distance and without a guide, the MIT score is not defined, and the cost of each insertion and
       each deletion must be at least 1 (see apm_costs_t::compile) */
    if (metric == EDIT_DISTANCE && !model.score.guide_offset) {
        if (model.score.kind == APM_SCORE_MIT)
            throw std::invalid_argument("the MIT score is defined only for substitutions and needs the Hamming distance");

        for (const apm_score_factor_t& factor : model.score.bulge_factors) {
            if (model.score.cost_of(factor.factor) > 0) continue;
            std::ostringstream message;
            message << "with the edit distance and the threshold " << min_score << ", the factor of an insertion or a "
                "deletion must be at most " << std::pow(10, -1 / model.score.scale) << ", so that a valid alignment has "
                "at most " << max_bound << " of them (not " << factor.factor << ")";
            throw std::invalid_argument(message.str());
        }
    }

    const uint64_t max_substitutions = model.score.max_substitutions();

    if (max_substitutions > 0) {
        model.counters.emplace_back(apm_counter_t{.ops = APM_SUB, .max = uint16_t(max_substitutions), .range = {}});
    }

    return model.score.bound();
}

inline bool apm_costs_t::allows_insertions_or_deletions() const
{
    for (uint64_t i = 0; i < _m; i++) if (uint32_t(_ins[i]) + _ins_open[i] <= _bound) return true;
    for (uint64_t x = 1; x < _m; x++) if (uint32_t(_del[x]) + _del_open[x] <= _bound) return true;
    return false;
}

inline bool apm_costs_t::fits_min_score(std::span<const std::pair<uint64_t, uint8_t>> subs) const
{
    double score = 1;
    uint64_t first = _m, last = 0;

    for (const auto& [i, c] : subs) {
        score *= _score[i * _num_ranks + _rank[c]];
        first = std::min(first, i);
        last = std::max(last, i);
    }

    return score_of(score, first, last, subs.size()) >= _min_score;
}

inline double apm_costs_t::score_of(const cigar_t<uint8_t>& cigar) const
{
    double product = 1;
    uint64_t i = 0, first = _m, last = 0, count = 0;

    for (const cigar_run_t<uint8_t>& run : cigar) {
        if (run.op == cigar_op_t::MATCH) {
            i += run.len;
            continue;
        }

        const bool deletion = run.op == cigar_op_t::DEL;
        const uint64_t pos = deletion && _score_reverse ? i - 1 : i;
        if (run.op == cigar_op_t::MISMATCH) product *= _score[i * _num_ranks + _rank[run.sym]];
        else if (_score_bulges) product *= deletion ? _del_score[i * _num_ranks + _rank[run.sym]] : _ins_score[i];
        first = std::min(first, pos);
        last = std::max(last, pos);
        count++;
        if (!deletion) i++;
    }

    return score_of(product, first, last, count);
}

inline double apm_costs_t::score_of(double score, uint64_t first, uint64_t last, uint64_t count) const
{
    if (_score_kind == APM_SCORE_MIT && count >= 2) {
        if (_score_span > 0) {
            const double mean_distance = double(last - first) / double(count - 1);
            score /= (double(_score_span) - mean_distance) / double(_score_span) * 4 + 1;
        }

        score /= double(count * count);
    }

    return score;
}

template <std::ranges::contiguous_range pat_t>
void apm_costs_t::compile(const apm_model_t& model, const pat_t& P, std::string_view quality, bool reverse_strand,
    uint16_t bound, distance_metric_t metric, const std::vector<uint8_t>& alph_map)
{
    static_assert(sizeof(std::ranges::range_value_t<pat_t>) == 1);
    _m = std::ranges::size(P);
    _bound = bound;
    _tau = model.tau;
    _metric = metric;
    _num_counters = 0;
    _counter_words = 1;
    _counter_bias = {};
    _counter_cap = {};
    _score_kind = APM_SCORE_NONE;
    _score_span = 0;
    // without a guide, the insertions and the deletions of a score are not allowed without a factor (see apm_score_t)
    _score_bulges = metric == EDIT_DISTANCE && model.score.kind != APM_SCORE_NONE
        && (!model.score.guide_offset || !model.score.bulge_factors.empty());
    _score_reverse = reverse_strand;
    _opens_at_gap_end = reverse_strand;
    _ins_score.clear();
    _del_score.clear();
    _del_of_rank.clear();
    _del_open_of_rank.clear();
    _sub_counts_of_rank.clear();
    _del_counts_of_rank.clear();
    _del_open_counts_of_rank.clear();
    _affine = false;

    if (bound >= apm_forbidden) throw std::invalid_argument("bound too large");
    if (alph_map.empty()) throw std::invalid_argument("error models are only supported for indexes with a byte alphabet (see move_r::map_int)");
    if (model.quality && quality.size() != _m) throw std::invalid_argument("the model requires one quality score per pattern symbol");

    /* the counters with a bound above 0 are packed into lanes of the same width (see apm_counter_lane_bits), in one word
       if they fit into it, else in apm_wide_counter_words words */
    uint64_t largest_bound = 0, num_lanes_needed = 0;

    for (const apm_counter_t& counter : model.counters) {
        if (counter.max == 0) continue;
        largest_bound = std::max<uint64_t>(largest_bound, counter.max);
        num_lanes_needed++;
    }

    _lane_bits = apm_counter_lane_bits(largest_bound);
    const uint64_t lanes_per_word = apm_counter_lanes_per_word(largest_bound);

    if (num_lanes_needed > apm_max_counters_with_bound(largest_bound)) throw std::invalid_argument("at most " +
        std::to_string(apm_max_counters_with_bound(largest_bound)) + " counters with bounds of at most " +
        std::to_string(largest_bound));

    _counter_words = num_lanes_needed <= lanes_per_word ? 1 : apm_wide_counter_words;
    _lane_high_bits = {};

    for (uint64_t w = 0; w < apm_wide_counter_words; w++) {
        for (uint64_t j = 0; j < lanes_per_word; j++) _lane_high_bits.words[w] |= uint64_t(1) << (_lane_bits * j + _lane_bits - 1);
    }

    // the effective alphabet of the index
    if (alph_map != _alph_map) {
        _alph_map = alph_map;
        _num_ranks = 0;
        _rank.assign(num_byte_values, 0);
        for (uint64_t c = 0; c < num_byte_values; c++) _num_ranks = std::max<uint64_t>(_num_ranks, alph_map[c]);
        _unrank.assign(_num_ranks, 0);

        for (uint64_t c = 0; c < num_byte_values; c++) {
            _rank[c] = alph_map[c] == 0 ? uint8_t(_num_ranks) : uint8_t(alph_map[c] - 1);
            if (alph_map[c] != 0) _unrank[alph_map[c] - 1] = uint8_t(c);
        }
    }

    // a range and the symbols of the read, mapped to the positions of P
    auto range_of = [&](const apm_range_t& range) -> std::pair<uint64_t, uint64_t> {
        auto [b, e] = range.absolute(_m);
        if (reverse_strand) return {_m - e, _m - b};
        return {b, e};
    };

    auto symbols_of = [&](const std::string& syms) { return reverse_strand ? reverse_complement(syms) : syms; };

    // returns whether a set of symbols contains c (an empty set contains every symbol)
    auto contains = [](const std::string& set, uint8_t c) { return set.empty() || set.find(char(c)) != std::string::npos; };
    _pattern.resize(_m);
    for (uint64_t i = 0; i < _m; i++) _pattern[i] = std::bit_cast<uint8_t>(std::ranges::data(P)[i]);
    auto sym = [&](uint64_t i) { return _pattern[i]; };

    _matches.assign(_m * _num_ranks, 0);
    _sub.assign(_m * _num_ranks, 1);
    _ins.assign(_m, 1);
    _del.assign(_m + 1, 1);
    _ins_open.assign(_m, 0);
    _del_open.assign(_m + 1, 0);
    _sub_counts.assign(_m, {});
    _ins_counts.assign(_m, {});
    _del_counts.assign(_m + 1, {});
    _ins_open_counts.assign(_m, {});
    _del_open_counts.assign(_m + 1, {});

    for (uint64_t i = 0; i < _m; i++) {
        if (_rank[sym(i)] < _num_ranks) _matches[i * _num_ranks + _rank[sym(i)]] = 1;

        if (model.iupac) {
            for (char c : iupac_symbols) {
                if (iupac_matches(sym(i), uint8_t(c)) && _rank[uint8_t(c)] < _num_ranks) _matches[i * _num_ranks + _rank[uint8_t(c)]] = 1;
            }
        }

        if (model.quality) {
            uint8_t q = uint8_t(quality[reverse_strand ? _m - 1 - i : i]);
            uint16_t phred = q > '!' ? uint16_t(q - '!') : 0;
            std::fill_n(_sub.begin() + i * _num_ranks, _num_ranks, phred);
        }
    }

    for (const apm_class_t& cls : model.classes) {
        auto [b, e] = range_of(cls.range);
        std::string from = symbols_of(cls.from), to = symbols_of(cls.to);

        for (uint64_t i = b; i < e; i++) {
            if (!contains(from, sym(i))) continue;
            for (char c : to) if (_rank[uint8_t(c)] < _num_ranks) _matches[i * _num_ranks + _rank[uint8_t(c)]] = 1;
        }
    }

    /* the score: a substitution has the cost of its factor, one that no factor of the score applies to is not allowed
       (see apm_score_t) */
    if (model.score.kind != APM_SCORE_NONE) {
        _score_kind = model.score.kind;
        _min_score = model.score.min_score;
        _score.assign(_m * _num_ranks, 0);
        const uint64_t guide_offset = model.score.guide_offset.value_or(0);
        const uint64_t guide_length = _m - std::min(_m, guide_offset);
        std::fill(_sub.begin(), _sub.end(), apm_forbidden);
        uint64_t first_scored = _m, last_scored = 0;

        // a symbol of the read, mapped to P
        auto symbol_of = [&](char c) { return uint8_t(symbols_of(std::string(1, c))[0]); };

        for (const apm_score_factor_t& factor : model.score.factors) {
            if (factor.pos >= guide_length) continue;
            const uint64_t pos = guide_offset + factor.pos;
            const uint64_t i = reverse_strand ? _m - 1 - pos : pos;
            const uint64_t r = _rank[symbol_of(factor.to)];
            if (sym(i) != symbol_of(factor.from) || r >= _num_ranks) continue;
            _sub[i * _num_ranks + r] = model.score.guide_offset && factor.factor > 0 ? 1 : model.score.cost_of(factor.factor);
            _score[i * _num_ranks + r] = factor.factor;
            first_scored = std::min(first_scored, i);
            last_scored = std::max(last_scored, i);
        }

        if (first_scored <= last_scored) _score_span = last_scored - first_scored;
        if (model.score.guide_offset && guide_length > 0) _score_span = std::min(guide_length, apm_score_tables::guide_length) - 1;

        if (_score_bulges) {
            _ins_score.assign(_m, 0);
            _del_score.assign((_m + 1) * _num_ranks, 0);

            const uint64_t pam_length = model.score.cfd_pam_length;
            const uint64_t cfd_guide_length = apm_score_tables::guide_length;

            if (_score_kind == APM_SCORE_CFD && _m > cfd_guide_length && pam_length == _m - cfd_guide_length
                && (guide_offset == 0 || guide_offset == pam_length)) {
                /* factor 1 for the bulges without a CFD factor: inserting the first guide symbol, and deleting a
                   text symbol before the first or after the last guide symbol */
                _ins_score[reverse_strand ? _m - 1 - guide_offset : guide_offset] = 1;

                for (uint64_t pos : {guide_offset, guide_offset + cfd_guide_length}) {
                    const uint64_t boundary = reverse_strand ? _m - pos : pos;
                    std::fill_n(_del_score.begin() + boundary * _num_ranks, _num_ranks, 1);
                }
            }

            for (const apm_score_factor_t& factor : model.score.bulge_factors) {
                if (factor.pos >= guide_length) continue;
                const uint64_t pos = guide_offset + factor.pos;

                if (factor.from == '-') {
                    const uint64_t boundary = reverse_strand ? _m - pos : pos;
                    const uint64_t r = _rank[symbol_of(factor.to)];
                    if (r < _num_ranks) _del_score[boundary * _num_ranks + r] = factor.factor;
                } else {
                    const uint64_t i = reverse_strand ? _m - 1 - pos : pos;
                    if (sym(i) == symbol_of(factor.from)) _ins_score[i] = factor.factor;
                }
            }
        }

        // without a guide, an insertion and a deletion have the costs of their factors
        if (!model.score.guide_offset) {
            std::fill(_ins.begin(), _ins.end(), apm_forbidden);
            std::fill(_del.begin(), _del.end(), apm_forbidden);

            if (_score_bulges) {
                for (uint64_t i = 0; i < _m; i++) _ins[i] = model.score.cost_of(_ins_score[i]);
                _del_of_rank.resize(_del_score.size());

                for (uint64_t x = 0; x < _del_score.size(); x++) {
                    _del_of_rank[x] = model.score.cost_of(_del_score[x]);
                    _del[x / _num_ranks] = std::min(_del[x / _num_ranks], _del_of_rank[x]);
                }
            }
        }
    }

    for (const apm_cost_rule_t& rule : model.costs) check_apm_symbols(rule.ops, rule.from, rule.to);
    for (const apm_counter_t& counter : model.counters) check_apm_symbols(counter.ops, counter.from, counter.to);

    /* a cost rule or a counter with bound 0 with text symbols for op gives the deletions or the openings of gaps of
       deletions of different text symbols different costs */
    auto by_symbol = [&](uint8_t op) {
        return std::ranges::any_of(model.costs, [&](const apm_cost_rule_t& rule) { return (rule.ops & op) && !rule.to.empty(); })
            || std::ranges::any_of(model.counters, [&](const apm_counter_t& counter) {
                return counter.max == 0 && (counter.ops & op) && !counter.to.empty();
            });
    };

    // returns a table with the costs of the boundaries for each rank
    auto per_rank = [&](const std::vector<uint16_t>& costs) {
        std::vector<uint16_t> table((_m + 1) * _num_ranks);
        for (uint64_t x = 0; x <= _m; x++) std::fill_n(table.begin() + x * _num_ranks, _num_ranks, costs[x]);
        return table;
    };

    if (by_symbol(APM_DEL) && _del_of_rank.empty()) _del_of_rank = per_rank(_del);
    if (by_symbol(APM_OPEN_DEL)) _del_open_of_rank = per_rank(_del_open);

    // sets the cost of the operation at boundary x for the ranks in to, in the table per rank if there is one
    auto set_at_boundary = [&](std::vector<uint16_t>& costs, std::vector<uint16_t>& costs_of_rank, uint64_t x,
        const std::string& to, uint16_t cost) {
        if (costs_of_rank.empty()) {
            costs[x] = cost;
            return;
        }

        for (uint64_t r = 0; r < _num_ranks; r++) if (contains(to, _unrank[r])) costs_of_rank[x * _num_ranks + r] = cost;
    };

    for (const apm_cost_rule_t& rule : model.costs) {
        auto [b, e] = range_of(rule.range);
        std::string from = symbols_of(rule.from), to = symbols_of(rule.to);

        for (uint64_t i = b; i < e; i++) {
            if (!contains(from, sym(i))) continue;

            if (rule.ops & APM_SUB) {
                for (uint64_t r = 0; r < _num_ranks; r++) if (contains(to, _unrank[r])) _sub[i * _num_ranks + r] = rule.cost;
            }

            if (rule.ops & APM_INS) _ins[i] = rule.cost;
            if (rule.ops & APM_OPEN_INS) _ins_open[i] = rule.cost;
        }

        for (uint64_t x = 1; x < _m; x++) {
            if (!in_range(x, b, e)) continue;
            if (rule.ops & APM_DEL) set_at_boundary(_del, _del_of_rank, x, to, rule.cost);
            if (rule.ops & APM_OPEN_DEL) set_at_boundary(_del_open, _del_open_of_rank, x, to, rule.cost);
        }
    }

    // a counter with bound at least 1 and with symbols counts only some operations of a kind at a position
    if (std::ranges::any_of(model.counters, [](const apm_counter_t& counter) {
        return counter.max > 0 && (!counter.from.empty() || !counter.to.empty());
    })) {
        _sub_counts_of_rank.assign(_m * _num_ranks, {});
        _del_counts_of_rank.assign((_m + 1) * _num_ranks, {});
        _del_open_counts_of_rank.assign((_m + 1) * _num_ranks, {});
    }

    // counters: the operations of a counter with bound 0 are forbidden, the other counters are packed into lanes
    for (const apm_counter_t& counter : model.counters) {
        if (counter.max > apm_max_counter_bound) throw std::invalid_argument("counter bound too large");
        auto [b, e] = range_of(counter.range);
        std::string from = symbols_of(counter.from), to = symbols_of(counter.to);

        if (counter.max == 0) {
            for (uint64_t i = b; i < e; i++) {
                if (!contains(from, sym(i))) continue;

                if (counter.ops & APM_SUB) {
                    for (uint64_t r = 0; r < _num_ranks; r++) if (contains(to, _unrank[r])) _sub[i * _num_ranks + r] = apm_forbidden;
                }

                if (counter.ops & APM_INS) _ins[i] = apm_forbidden;
                if (counter.ops & APM_OPEN_INS) _ins_open[i] = apm_forbidden;
            }

            for (uint64_t x = 1; x < _m; x++) {
                if (!in_range(x, b, e)) continue;
                if (counter.ops & APM_DEL) set_at_boundary(_del, _del_of_rank, x, to, apm_forbidden);
                if (counter.ops & APM_OPEN_DEL) set_at_boundary(_del_open, _del_open_of_rank, x, to, apm_forbidden);
            }

            continue;
        }

        // counter j lies in lane j % lanes_per_word of word j / lanes_per_word
        uint64_t j = _num_counters++;
        const uint64_t word = j / lanes_per_word;
        const uint64_t shift = _lane_bits * (j % lanes_per_word);
        apm_wide_counters increment; // adds 1 to counter j
        increment.words[word] = uint64_t(1) << shift;
        _counter_ops[j] = counter.ops;
        _counter_beg[j] = b;
        _counter_end[j] = e;
        _counter_max[j] = counter.max;
        _counter_bias.words[word] |= ((uint64_t(1) << (_lane_bits - 1)) - 1 - counter.max) << shift;
        _counter_cap.words[word] |= (uint64_t(counter.max) + 1) << shift;

        /* adds the increment at position or boundary x to the counters of every symbol (if to is empty) and to the
           counters per rank of the ranks in to */
        auto count = [&](std::vector<apm_wide_counters>& counts, std::vector<apm_wide_counters>& counts_of_rank, uint64_t x) {
            if (to.empty()) counts[x] += increment;
            if (counts_of_rank.empty()) return;
            for (uint64_t r = 0; r < _num_ranks; r++) if (contains(to, _unrank[r])) counts_of_rank[x * _num_ranks + r] += increment;
        };

        for (uint64_t i = b; i < e; i++) {
            if (!contains(from, sym(i))) continue;
            if (counter.ops & APM_SUB) count(_sub_counts, _sub_counts_of_rank, i);
            if (counter.ops & APM_INS) _ins_counts[i] += increment;
            if (counter.ops & APM_OPEN_INS) _ins_open_counts[i] += increment;
        }

        for (uint64_t x = 1; x < _m; x++) {
            if (!in_range(x, b, e)) continue;
            if (counter.ops & APM_DEL) count(_del_counts, _del_counts_of_rank, x);
            if (counter.ops & APM_OPEN_DEL) count(_del_open_counts, _del_open_counts_of_rank, x);
        }
    }

    // with costs per deleted symbol, _del[x] and _del_open[x] are the smallest of them
    auto smallest_per_boundary = [&](std::vector<uint16_t>& costs, const std::vector<uint16_t>& costs_of_rank) {
        if (costs_of_rank.empty()) return;

        for (uint64_t x = 0; x <= _m; x++) {
            auto row = std::span(costs_of_rank).subspan(x * _num_ranks, _num_ranks);
            costs[x] = row.empty() ? apm_forbidden : std::ranges::min(row);
        }
    };

    smallest_per_boundary(_del, _del_of_rank);
    smallest_per_boundary(_del_open, _del_open_of_rank);

    if (model.score.guide_offset) {
        for (uint64_t x = 0; x < _m * _num_ranks; x++) if (_score[x] < _min_score) _sub[x] = apm_forbidden;

        if (metric == EDIT_DISTANCE) {
            for (uint64_t i = 0; i < _m; i++) if (!_score_bulges || _ins_score[i] < _min_score) _ins[i] = apm_forbidden;

            for (uint64_t i = 1; i < _m; i++) {
                if (!_score_bulges || std::ranges::none_of(std::span(_del_score).subspan(i * _num_ranks, _num_ranks),
                    [&](double factor) { return factor >= _min_score; })) _del[i] = apm_forbidden;
            }
        }
    }

    /* aligning P[i] to a symbol it matches has cost 0. An alignment does not start or end with a deletion. With the
       Hamming distance, there are no insertions and no deletions. */
    for (uint64_t x = 0; x < _m * _num_ranks; x++) if (_matches[x]) _sub[x] = 0;
    _del[0] = _del[_m] = apm_forbidden;

    if (metric == HAMMING_DISTANCE) {
        std::fill(_ins.begin(), _ins.end(), apm_forbidden);
        std::fill(_del.begin(), _del.end(), apm_forbidden);
    }

    for (uint64_t i = 0; i < _m; i++) if (_ins[i] == 0) throw std::invalid_argument("the cost of an insertion must be at least 1");
    for (uint64_t x = 1; x < _m; x++) if (_del[x] == 0) throw std::invalid_argument("the cost of a deletion must be at least 1");

    /* with the edit distance, the insertions and deletions are forbidden as with the Hamming distance if no gap of them
       is within the cost bound (see allows_insertions_or_deletions); then tau and max_errors() are those of the Hamming
       distance */
    if (metric == EDIT_DISTANCE && !allows_insertions_or_deletions()) {
        std::fill(_ins.begin(), _ins.end(), apm_forbidden);
        std::fill(_del.begin(), _del.end(), apm_forbidden);
    }

    for (uint64_t i = 0; i < _m; i++) _affine |= _ins_open[i] != 0 || _ins_open_counts[i].any();
    for (uint64_t x = 0; x <= _m; x++) _affine |= _del_open[x] != 0 || _del_open_counts[x].any();
    for (uint16_t cost : _del_open_of_rank) _affine |= cost != 0;
    for (const apm_wide_counters& counts : _del_open_counts_of_rank) _affine |= counts.any();

    // a gap of insertions can touch both ends of a part, a gap of deletions one of them; if the cost of opening a gap of
    // deletions depends on the deleted symbol, apm_cost_band can take a smaller one for every gap
    uint32_t max_ins_open = 0, max_del_open = 0;
    for (uint64_t i = 0; i < _m; i++) max_ins_open = std::max<uint32_t>(max_ins_open, _ins_open[i]);
    for (uint64_t x = 1; x < _m; x++) max_del_open = std::max<uint32_t>(max_del_open, _del_open[x]);
    _prune_slack = _del_open_of_rank.empty() ? uint16_t(std::min<uint32_t>(apm_forbidden, 2 * max_ins_open + max_del_open)) : apm_forbidden;

    // returns whether no error at P[i] is within the cost bound (see exact_first)
    auto exact_at = [&](uint64_t i) {
        if (_ins[i] <= _bound) return false;
        for (uint64_t r = 0; r < _num_ranks; r++) if (!_matches[i * _num_ranks + r] && _sub[i * _num_ranks + r] <= _bound) return false;
        return true;
    };

    _exact_first = _m > 0 && exact_at(0);
    _exact_last = _m > 0 && exact_at(_m - 1);

    // with errors of equal cost, every substitution is counted as an error in the search
    const uint16_t error_cost = compute_uniform_cost();

    if (model.tau != 0 || error_cost != 0) {
        set_tau(model.tau != 0 ? model.tau : 1);
        _uniform_cost = error_cost >= _tau ? error_cost : 0;
        choose_cost_dp(model);
        return;
    }

    /* tau is chosen such that the number of positions without free symbols other than their own per part of a search
       with max_errors() + 1 parts is maximal; the candidates are 1 and each cost of a substitution plus 1 */
    static thread_local std::vector<uint8_t> is_candidate; // [0..bound+1] is_candidate[c] = 1 <=> c is a candidate
    is_candidate.assign(uint64_t(_bound) + 2, 0);
    is_candidate[1] = 1;
    if (_bound >= 1) is_candidate[2] = 1; // the default cost 1 of a substitution plus 1

    for (const apm_cost_rule_t& rule : model.costs) {
        if ((rule.ops & APM_SUB) && rule.cost <= _bound) is_candidate[rule.cost + 1] = 1;
    }

    // the costs of the substitutions of a score come from its factors, not from the cost rules
    if (model.score.kind != APM_SCORE_NONE) {
        for (uint64_t x = 0; x < _m * _num_ranks; x++) if (_sub[x] <= _bound) is_candidate[_sub[x] + 1] = 1;
    }

    if (model.quality) {
        for (char q : quality) if (uint8_t(q) > '!' && uint8_t(q) - '!' <= _bound) is_candidate[uint8_t(q) - '!' + 1] = 1;
    }

    std::vector<uint16_t> candidates;
    for (uint64_t c = 1; c < is_candidate.size(); c++) if (is_candidate[c]) candidates.emplace_back(c);
    uint16_t best_tau = 1, applied = 0; // applied: the tau of the last call of set_tau
    // for best_tau: the number of positions without free symbols other than their own (best_exact) and max_errors() + 1 (best_parts)
    uint64_t best_exact = 0, best_parts = 1;

    // with every tau, at least the insertions and deletions are counted as errors
    const uint64_t min_parts = max_num_errors(0, _m, true) + 1;

    for (uint16_t tau : candidates) {
        /* the positions without free symbols other than their own; a candidate is skipped if exact / min_parts, its
           largest possible number per part, is not larger than the best number per part */
        uint64_t exact = 0;

        for (uint64_t i = 0; i < _m; i++) {
            bool has_free = false;

            for (uint64_t r = 0; r < _num_ranks && !has_free; r++) {
                has_free = _unrank[r] != _pattern[i] && (_matches[i * _num_ranks + r] || _sub[i * _num_ranks + r] < tau);
            }

            exact += !has_free;
        }

        if (exact * best_parts <= best_exact * min_parts) continue;
        set_tau(tau);
        applied = tau;
        uint64_t parts = _max_errors + 1;

        if (exact * best_parts > best_exact * parts) {
            best_tau = tau;
            best_exact = exact;
            best_parts = parts;
        }
    }

    if (applied != best_tau) set_tau(best_tau);
    _uniform_cost = 0;
    choose_cost_dp(model);
}

inline uint16_t apm_costs_t::compute_uniform_cost() const
{
    if (_num_counters > 0 || _affine || _m == 0 || !_del_of_rank.empty()) return 0;
    const uint16_t cost = _ins[0];
    if (cost == apm_forbidden) return 0;
    for (uint64_t i = 0; i < _m; i++) if (_ins[i] != cost) return 0;
    for (uint64_t x = 1; x < _m; x++) if (_del[x] != cost) return 0;

    for (uint64_t i = 0; i < _m; i++) {
        for (uint64_t r = 0; r < _num_ranks; r++) if (!_matches[i * _num_ranks + r] && _sub[i * _num_ranks + r] != cost) return 0;
    }

    return cost;
}

inline void apm_costs_t::choose_cost_dp(const apm_model_t& model)
{
    /* with AUTO, the costs are computed in the search if the cost bound allows at most 2/3 * max_errors() insertions
       and deletions, or at most that many substitutions at their median cost; then contexts are also discarded by
       their costs if possible and the occurrences are not written; contexts are never discarded by their costs with an
       exact first or last symbol (see exact_first) */
    const apm_cost_dp_t cost_dp = model.cost_dp;
    bool auto_on = false;

    if (_m > 0 && _max_errors > 0) {
        static thread_local std::vector<uint16_t> sub_costs;
        sub_costs.assign(_min_sub_cost.begin(), _min_sub_cost.end());
        const auto median = sub_costs.begin() + _m / 2;
        std::nth_element(sub_costs.begin(), median, sub_costs.end());
        const uint64_t subs = _bound / *median;
        const uint64_t indels = max_num_errors(0, _m, true, false);
        auto_on = apm_cost_dp_auto_share::den * std::min(subs, indels) <= apm_cost_dp_auto_share::num * _max_errors;
    }

    _prunes = !_score_bulges && !has_tables_per_symbol() && !_exact_first && !_exact_last && can_prune() && (cost_dp == APM_COST_DP_PRUNE
        || (cost_dp == APM_COST_DP_AUTO && auto_on && !model.writes_occurrences));
    _bounds_costs = _prunes || cost_dp == APM_COST_DP_ON || cost_dp == APM_COST_DP_PRUNE
        || (cost_dp == APM_COST_DP_AUTO && (auto_on || _score_bulges));
}

inline void apm_costs_t::set_tau(uint16_t tau)
{
    _tau = tau;
    _free_syms.clear();
    _free_beg.assign(_m + 1, 0);
    _min_error_cost.assign(_m, apm_forbidden);
    _min_sub_cost.assign(_m, apm_forbidden);
    _all_errors_counted.assign(_m, 1);

    for (uint64_t i = 0; i < _m; i++) {
        _free_beg[i] = _free_syms.size();
        _free_syms.emplace_back(_pattern[i]);

        for (uint64_t r = 0; r < _num_ranks; r++) {
            uint16_t c = _sub[i * _num_ranks + r];
            if (_unrank[r] == _pattern[i]) continue;
            if (is_free(i, r)) { _free_syms.emplace_back(_unrank[r]); continue; }
            if (c > _bound) continue;
            _min_error_cost[i] = std::min(_min_error_cost[i], c);
            _min_sub_cost[i] = std::min(_min_sub_cost[i], c);
            if (!_sub_counts[i].any()) _all_errors_counted[i] = 0;
        }

        if (_ins[i] <= _bound) {
            _min_error_cost[i] = std::min(_min_error_cost[i], _ins[i]);
            if (!_ins_counts[i].any()) _all_errors_counted[i] = 0;
        }
    }

    _free_beg[_m] = _free_syms.size();
    _max_errors = max_num_errors(0, _m, false);
    _max_indels = max_num_errors(0, _m, true);
}

inline uint64_t apm_costs_t::max_num_errors(uint64_t beg, uint64_t end, bool indels_only, bool counters) const
{
    // returns the cost of the cheapest error at position i (of an insertion if indels_only)
    auto error_cost_at = [&](uint64_t i) -> uint16_t { return indels_only ? _ins[i] : _min_error_cost[i]; };
    uint16_t del_min = apm_forbidden; // the cost of the cheapest deletion at a boundary inside the range
    for (uint64_t x = beg + 1; x < end; x++) del_min = std::min(del_min, _del[x]);

    static thread_local std::vector<uint16_t> error_costs; // the costs of the errors of most_errors

    /* returns the largest number of errors with a total cost of at most max_cost, at most one per position (with the
       cost cost_at(i) at position i), taking the cheapest errors first; a deletion with cost repeated_cost can be
       repeated at a boundary */
    auto most_errors = [&](uint64_t max_cost, auto cost_at, uint16_t repeated_cost) {
        error_costs.clear();

        for (uint64_t i = beg; i < end; i++) {
            const uint16_t cost = cost_at(i);
            if (0 < cost && cost <= max_cost && cost < repeated_cost) error_costs.emplace_back(cost);
        }

        // at most max_cost errors have a total cost of at most max_cost, so only the cheapest ones are sorted
        if (error_costs.size() > max_cost) {
            std::nth_element(error_costs.begin(), error_costs.begin() + max_cost, error_costs.end());
            error_costs.resize(max_cost);
        }

        std::sort(error_costs.begin(), error_costs.end());
        uint64_t errors = 0;

        for (const uint16_t cost : error_costs) {
            if (cost > max_cost) break;
            max_cost -= cost;
            errors++;
        }

        return repeated_cost <= max_cost ? errors + max_cost / repeated_cost : errors;
    };

    uint64_t by_cost;

    if (beg == 0 && end == _m) {
        // an alignment of P with an insertion or a deletion opens at least one gap
        uint64_t open_min = apm_forbidden;
        for (uint64_t i = 0; i < _m; i++) if (_ins[i] <= _bound) open_min = std::min<uint64_t>(open_min, _ins_open[i]);
        for (uint64_t x = 1; x < _m; x++) if (_del[x] <= _bound) open_min = std::min<uint64_t>(open_min, _del_open[x]);
        by_cost = open_min <= _bound ? most_errors(_bound - open_min, error_cost_at, del_min) : 0;

        if (!indels_only) {
            auto sub_at = [&](uint64_t i) { return _min_sub_cost[i]; };
            by_cost = std::max(by_cost, most_errors(_bound, sub_at, apm_forbidden));
        }

    } else {
        by_cost = most_errors(_bound, error_cost_at, del_min);
    }

    if (!counters) return by_cost;

    /* with the counters: the number of positions in the range with an error that is not counted, plus the bounds of the
       counters that overlap the range (unbounded if a deletion inside the range is not counted) */
    uint64_t by_counters = 0;
    bool unbounded = false;

    for (uint64_t i = beg; i < end; i++) {
        if (error_cost_at(i) > _bound) continue;
        if (indels_only ? !_ins_counts[i].any() : !_all_errors_counted[i]) by_counters++;
    }

    for (uint64_t x = beg + 1; x < end; x++) unbounded |= _del[x] <= _bound && !_del_counts[x].any();

    for (uint64_t j = 0; j < _num_counters; j++) {
        uint8_t ops = indels_only ? APM_INS | APM_DEL : APM_SUB | APM_INS | APM_DEL;
        if (_counter_beg[j] < end && beg < _counter_end[j] && (_counter_ops[j] & ops)) by_counters += _counter_max[j];
    }

    return unbounded ? by_cost : std::min(by_cost, by_counters);
}

template <typename counters_t, std::ranges::contiguous_range str_t>
std::pair<uint64_t, uint64_t> apm_costs_t::align_without_counters(const str_t& M, cigar_t<uint8_t>* cigar,
    counters_t* counters, uint64_t reuse, apm_window_part_t part) const
{
    const uint64_t kb = _max_indels; // the largest number of insertions and deletions of a valid alignment
    const uint64_t n = std::min<uint64_t>(std::ranges::size(M), _m + kb); // the number of columns of M that are aligned
    const auto* T = std::ranges::data(M);
    const uint64_t states = _affine ? 3 : 1;
    const uint64_t band = 2 * kb + 1;
    const uint64_t q_ins = _affine ? 1 : 0, q_del = _affine ? 2 : 0;
    const uint64_t no_column = std::numeric_limits<uint64_t>::max();
    reuse = std::min(reuse, n);

    /* the band of the dynamic program, where row i stores the columns [i - kb, i + kb]:
       D[(i * band + j + kb - i) * states + q] is the cheapest cost of P[0, i) against M[0, j) ending in state q;
       rows_done is the number of rows computed for the last string; first_live[i] is the first column of row i with a
       cell of at most the cost bound, or no_column */
    static thread_local std::vector<uint16_t> D;
    static thread_local std::vector<uint8_t> ranks; // [0..n-1] the ranks of the symbols of M
    static thread_local std::vector<uint64_t> first_live;
    static thread_local uint64_t rows_done = 0;

    if (reuse == 0) {
        D.assign((_m + 1) * band * states, apm_forbidden);
        rows_done = 0;
    }

    first_live.resize(_m + 1);
    ranks.resize(n);
    for (uint64_t j = reuse; j < n; j++) ranks[j] = _rank[std::bit_cast<uint8_t>(T[j])];
    auto at = [&](uint64_t i, uint64_t j, uint64_t q) -> uint16_t& { return D[(i * band + (j + kb - i)) * states + q]; };
    auto in_band = [&](uint64_t i, uint64_t j) { return j + kb >= i && j <= i + kb && j <= n; };

    // the cost of a predecessor cell plus an operation, or apm_forbidden
    auto plus = [&](uint64_t v, uint64_t c) -> uint64_t { return v == apm_forbidden || c == apm_forbidden ? apm_forbidden : v + c; };

    // the sum of a cell and the cost of an operation, or apm_forbidden if it exceeds the bound
    auto sum = [&](uint32_t v, uint32_t c) -> uint16_t { return apm_bounded_sum(v, c, _bound); };

    D[kb * states] = 0;

    for (uint64_t i = 0; i <= _m; i++) {
        // the cell (i, j) has the index x = j + kb - i in row i; (i - 1, j - 1) has x, (i - 1, j) has x + 1 in row i - 1
        uint16_t* cur = D.data() + i * band * states;
        const uint16_t* prev = i > 0 ? cur - band * states : cur;
        const uint16_t* sub_row = i > 0 ? _sub.data() + (i - 1) * _num_ranks : nullptr;
        const uint32_t ins = i > 0 ? _ins[i - 1] : apm_forbidden, ins_open = i > 0 ? ins_open_at_entry(i - 1) : 0;
        const uint32_t del = _del[i], del_open = _del_open[i];
        /* the costs added when a gap of insertions is left by a match or a substitution from row i - 1 (exit_above) or
           by a deletion in row i (exit_here), see opens_at_gap_end */
        const uint32_t exit_above = i > 1 ? ins_open_at_exit(i - 2) : 0, exit_here = i > 0 ? ins_open_at_exit(i - 1) : 0;
        uint64_t j_beg = i > kb ? i - kb : 0;
        uint64_t j_end = std::min(n, i + kb);
        uint64_t j_from = std::max<uint64_t>(j_beg, i == 0 ? 1 : 0);
        uint64_t live = i == 0 ? 0 : no_column; // the first column of row i with a cell of at most the cost bound

        // the cells in the columns [j_from, reuse] are those of the last string
        if (i < rows_done && j_from <= reuse) {
            if (first_live[i] <= reuse) live = std::min(live, first_live[i]);
            j_from = reuse + 1;
        }

        for (uint64_t j = j_from; j <= j_end; j++) {
            const uint64_t x = j + kb - i;
            const uint32_t sub = i > 0 && j > 0 && ranks[j - 1] < _num_ranks ? sub_row[ranks[j - 1]] : apm_forbidden;
            const bool from_above = i > 0 && x + 1 < band, from_left = j > 0 && x > 0;

            if (states == 1) {
                uint16_t v = sum(prev[x], sub);
                if (from_above) v = std::min(v, sum(prev[x + 1], ins));
                if (from_left) v = std::min(v, sum(cur[x - 1], del));
                cur[x] = v;
                if (v != apm_forbidden) live = std::min(live, j);
                continue;
            }

            // the three states of cell (i, j) (c3) and of its diagonal (d3), upper (a3) and left (l3) neighbours
            uint16_t* c3 = cur + 3 * x;
            const uint16_t* d3 = prev + 3 * x;
            c3[0] = std::min({sum(d3[0], sub), sum(d3[1], sub + exit_above), sum(d3[2], sub)});

            if (from_above) {
                const uint16_t* a3 = prev + 3 * (x + 1);
                c3[1] = std::min({sum(a3[0], ins + ins_open), sum(a3[1], ins), sum(a3[2], ins + ins_open)});
            }

            if (from_left) {
                const uint16_t* l3 = cur + 3 * (x - 1);
                c3[2] = std::min({sum(l3[0], del + del_open), sum(l3[1], del + del_open + exit_here), sum(l3[2], del)});
            }

            if (std::min({c3[0], c3[1], c3[2]}) != apm_forbidden) live = std::min(live, j);
        }

        first_live[i] = live;

        if (live == no_column) {
            rows_done = i + 1;
            return {uint64_t(_bound) + 1, 0};
        }
    }

    rows_done = _m + 1;

    /* the cost and the counters added when an alignment of row r in state q leaves a gap of insertions (see
       opens_at_gap_end) */
    auto exit_cost = [&](uint64_t r, uint64_t q) -> uint64_t {
        return states == 3 && q == q_ins && r > 0 ? ins_open_at_exit(r - 1) : 0;
    };

    auto exit_counters = [&](uint64_t r, uint64_t q) {
        return states == 3 && q == q_ins && r > 0 ? ins_open_count_at_exit<counters_t>(r - 1) : counters_t {};
    };

    /* the cheapest cell in row m, the shortest window among them, where a gap of insertions at the end of P is left;
       with APM_WHOLE_WINDOW, the cell of column |M| */
    uint64_t best_cost = uint64_t(_bound) + 1, best_len = 0, best_q = 0;
    uint64_t j_first = std::max<uint64_t>(1, _m > kb ? _m - kb : 0), j_last = std::min(n, _m + kb);

    if (part == APM_WHOLE_WINDOW) {
        j_first = std::max<uint64_t>(j_first, std::ranges::size(M));
        j_last = std::min<uint64_t>(j_last, std::ranges::size(M));
    }

    for (uint64_t j = j_first; j <= j_last; j++) {
        for (uint64_t q = 0; q < states; q++) {
            const uint64_t cost = sum(at(_m, j, q), exit_cost(_m, q));
            if (cost < best_cost) { best_cost = cost; best_len = j; best_q = q; }
        }
    }

    if ((cigar == nullptr && counters == nullptr) || best_cost > _bound) return {best_cost, best_len};

    // trace the alignment back from the cheapest cell, collecting its operations and its counters
    static thread_local std::vector<cigar_run_t<uint8_t>> runs;
    runs.clear();
    counters_t path_counters = exit_counters(_m, best_q);
    uint64_t i = _m, j = best_len, q = best_q;

    while (i > 0 || j > 0) {
        uint64_t v = at(i, j, q);
        bool found = false;

        if (q == 0 && i > 0 && j > 0 && in_band(i - 1, j - 1)) {
            uint8_t t = std::bit_cast<uint8_t>(T[j - 1]);
            uint64_t r = _rank[t];
            uint64_t c = matches(i - 1, r) ? 0 : sub(i - 1, r);

            for (uint64_t q0 = 0; q0 < states && !found; q0++) {
                if (plus(at(i - 1, j - 1, q0), plus(c, exit_cost(i - 1, q0))) != v) continue;
                runs.emplace_back(matches(i - 1, r) ? MATCH<uint8_t>() : MISMATCH(t));
                const counters_t step_counters = matches(i - 1, r) ? counters_t {} : sub_count<counters_t>(i - 1);
                path_counters = add_counters(path_counters, step_counters + exit_counters(i - 1, q0));
                i--; j--; q = q0; found = true;
            }
        }

        if (!found && q == q_ins && i > 0 && in_band(i - 1, j)) {
            for (uint64_t q0 = 0; q0 < states && !found; q0++) {
                if (plus(at(i - 1, j, q0), plus(_ins[i - 1], q0 != q_ins ? ins_open_at_entry(i - 1) : 0)) != v) continue;
                runs.emplace_back(INS(_pattern[i - 1]));
                path_counters = add_counters(path_counters, ins_count<counters_t>(i - 1)
                    + (q0 != q_ins ? ins_open_count_at_entry<counters_t>(i - 1) : counters_t {}));
                i--; q = q0; found = true;
            }
        }

        if (!found && q == q_del && j > 0 && in_band(i, j - 1)) {
            for (uint64_t q0 = 0; q0 < states && !found; q0++) {
                const uint64_t step_cost = plus(_del[i], (q0 != q_del ? _del_open[i] : 0) + exit_cost(i, q0));
                if (plus(at(i, j - 1, q0), step_cost) != v) continue;
                runs.emplace_back(DEL(std::bit_cast<uint8_t>(T[j - 1])));
                path_counters = add_counters(path_counters, del_count<counters_t>(i)
                    + (q0 != q_del ? del_open_count<counters_t>(i) : counters_t {}) + exit_counters(i, q0));
                j--; q = q0; found = true;
            }
        }

        assert(found);
        if (!found) break;
    }

    if (counters != nullptr) *counters = path_counters;

    if (cigar != nullptr) {
        cigar->clear();
        for (auto it = runs.rbegin(); it != runs.rend(); ++it) cigar_push(*cigar, *it);
    }

    return {best_cost, best_len};
}

template <std::ranges::contiguous_range str_t>
std::pair<uint64_t, uint64_t> apm_costs_t::align_reusing(const str_t& M, cigar_t<uint8_t>* cigar, uint64_t reuse,
    apm_window_part_t part) const
{
    if (!_score_bulges && _num_counters == 0 && !has_tables_per_symbol())
        return align_without_counters<apm_narrow_counters>(M, cigar, nullptr, reuse, part);
    return with_counters([&]<typename counters_t>() {
        return _score_bulges ? align_with_counters<counters_t, true>(M, cigar, reuse, part)
            : align_with_counters<counters_t, false>(M, cigar, reuse, part);
    });
}

template <typename counters_t, bool scored, std::ranges::contiguous_range str_t>
std::pair<uint64_t, uint64_t> apm_costs_t::align_with_counters(const str_t& M, cigar_t<uint8_t>* cigar, uint64_t reuse,
    apm_window_part_t part) const
{
    /* without the counters, the cost is at most the cost with them; if no counter of the cheapest alignment without
       the counters exceeds its bound, it is also the cheapest alignment with them (align_without_counters knows only
       the costs and the counters that do not depend on the deleted symbol) */
    if (!scored && !has_tables_per_symbol()) {
        counters_t counters;
        auto [cost, len] = align_without_counters(M, cigar, &counters, reuse, part);
        if (cost > _bound || !exceeds(counters)) return {cost, len};
        reuse = 0;
    }

    enum : uint8_t { step_start, step_match, step_sub, step_ins, step_del };
    const auto* T = std::ranges::data(M);
    const uint64_t kb = _max_indels;
    const uint64_t n = std::min<uint64_t>(std::ranges::size(M), _m + kb);
    const uint64_t states = _affine ? 3 : 1;
    const uint64_t band = 2 * kb + 1;

    using label = label_t<counters_t, scored>;
    struct column_t {
        uint64_t label_end;
        uint32_t best;
        uint64_t best_len;
    };

    static thread_local std::vector<label> labels; // the labels of all cells in column order
    static thread_local std::vector<std::pair<uint32_t, uint32_t>> cells; // the label range of each cell and state
    static thread_local std::vector<label> tmp;
    static thread_local std::vector<column_t> columns; // label end and best alignment up to each column

    auto cell = [&](uint64_t i, uint64_t j, uint64_t q) -> std::pair<uint32_t, uint32_t>& {
        return cells[(j * band + (i + kb - j)) * states + q];
    };

    auto in_band = [&](uint64_t i, uint64_t j) { return i + kb >= j && i <= j + kb; };
    auto dominates = [&](const label& a, const label& b) {
        if (a.cost > b.cost || !counters_at_most(a.counters, b.counters)) return false;

        if constexpr (scored) {
            if (a.score.product < b.score.product) return false;
            // the MIT divisors depend on the edit count and the two extreme positions
            if (_score_kind == APM_SCORE_MIT && (a.score.count != b.score.count
                || a.score.first > b.score.first || a.score.last < b.score.last)) return false;
        }

        return true;
    };

    auto offer = [&](const label& l) {
        for (const label& t : tmp) if (dominates(t, l)) return;
        std::erase_if(tmp, [&](const label& t) { return dominates(l, t); });
        tmp.emplace_back(l);
    };

    const uint8_t q_ins = _affine ? 1 : 0, q_del = _affine ? 2 : 0;

    /* extends the labels of cell (i0, j0) by an operation into state q; leaving a gap adds the cost and the counters
       of its opening if opens_at_gap_end(), for a gap of deletions with the rank of its last deleted symbol */
    auto extend = [&](uint64_t i0, uint64_t j0, uint8_t step, uint8_t q, uint16_t cost, const counters_t& step_counters,
        uint16_t open_cost, const counters_t& open_counters, double factor, uint64_t pos) {
        if (cost == apm_forbidden) return;
        const uint16_t ins_exit_cost = i0 > 0 ? ins_open_at_exit(i0 - 1) : 0;
        const counters_t ins_exit_counters = i0 > 0 ? ins_open_count_at_exit<counters_t>(i0 - 1) : counters_t {};
        const uint64_t last_deleted = j0 > 0 ? _rank[std::bit_cast<uint8_t>(T[j0 - 1])] : _num_ranks;
        const uint16_t del_exit_cost = del_open_at_exit(i0, last_deleted);
        const counters_t del_exit_counters = del_open_count_at_exit<counters_t>(i0, last_deleted);

        for (uint64_t q0 = 0; q0 < states; q0++) {
            auto [beg, end] = cell(i0, j0, q0);
            // the labels of the cell are in state q0
            const bool opens = (step == step_ins || step == step_del) && q0 != q;
            const bool exits_ins = states == 3 && q0 == q_ins && q != q_ins;
            const bool exits_del = states == 3 && q0 == q_del && q != q_del;
            if (exits_del && del_exit_cost == apm_forbidden) continue;
            const uint64_t added_cost = uint64_t(cost) + (opens ? open_cost : 0) + (exits_ins ? ins_exit_cost : 0)
                + (exits_del ? del_exit_cost : 0);
            const counters_t added_counters = step_counters + (opens ? open_counters : counters_t {})
                + (exits_ins ? ins_exit_counters : counters_t {}) + (exits_del ? del_exit_counters : counters_t {});

            for (uint32_t x = beg; x < end; x++) {
                const label& l = labels[x];
                const uint64_t c = l.cost + added_cost;
                if (c > _bound) continue;
                const counters_t k = l.counters + added_counters;
                if (exceeds(k)) continue;

                label next{uint16_t(c), step, q, x, k};

                if constexpr (scored) {
                    next.score = l.score;

                    if (step != step_match) {
                        next.score.product *= factor;
                        next.score.first = std::min(next.score.first, pos);
                        next.score.last = std::max(next.score.last, pos);
                        next.score.count++;
                    }

                    const uint64_t count = next.score.count;
                    const double upper = _score_kind == APM_SCORE_MIT && count > 1
                        ? next.score.product / double(count * count) : next.score.product;
                    if (upper < _min_score) continue;
                }

                offer(next);
            }
        }
    };

    // returns whether the score of the alignment of a label is at least the threshold (true without a score)
    auto fits_score = [&](uint32_t x) {
        if constexpr (scored) return score_of(labels[x].score.product, labels[x].score.first, labels[x].score.last, labels[x].score.count) >= _min_score;
        else return true;
    };

    // the cost and the counters added to a label of row m in state q_ins: a gap of insertions at the end of P is left
    const uint16_t end_exit_cost = states == 3 ? ins_open_at_exit(_m - 1) : 0;
    const counters_t end_exit_counters = states == 3 ? ins_open_count_at_exit<counters_t>(_m - 1) : counters_t {};

    // returns the cost of the alignment of a label of row m, or _bound + 1 if it is not valid
    auto final_cost = [&](uint32_t x) -> uint64_t {
        const label& l = labels[x];
        const bool exits = states == 3 && l.state == q_ins;
        const uint64_t cost = l.cost + (exits ? end_exit_cost : 0);
        const bool valid = cost <= _bound && !(exits && exceeds(l.counters + end_exit_counters)) && fits_score(x);
        return valid ? cost : uint64_t(_bound) + 1;
    };

    uint64_t first_column = 0;
    uint64_t best_len = 0;
    uint32_t best = no_label;
    uint64_t best_cost = uint64_t(_bound) + 1; // final_cost(best)

    if (reuse == 0) {
        labels.clear();
        cells.assign((n + 1) * band * states, {0, 0});
        columns.clear();
        labels.emplace_back(label{0, step_start, 0, no_label, counters_t {}});
        cell(0, 0, 0) = {0, 1};
    } else {
        const uint64_t retained = std::min(reuse, n);
        const auto prefix = columns[retained];
        labels.resize(prefix.label_end);
        best = prefix.best;
        best_len = prefix.best_len;
        if (best != no_label) best_cost = final_cost(best);
        first_column = retained + 1;
        columns.resize(first_column);
        cells.resize((n + 1) * band * states);
    }

    for (uint64_t j = first_column; j <= n; j++) {
        const uint64_t i_beg = j > kb ? j - kb : 0;
        const uint64_t i_end = std::min(_m, j + kb);
        const uint64_t r = j > 0 ? _rank[std::bit_cast<uint8_t>(T[j - 1])] : _num_ranks;

        for (uint64_t i = i_beg; i <= i_end; i++) {
            if (i == 0 && j == 0) continue;

            for (uint64_t q = 0; q < states; q++) {
                tmp.clear();

                if (q == 0 && i > 0 && j > 0) {
                    const bool match = matches(i - 1, r);
                    double factor = 1;
                    if constexpr (scored) if (!match && r < _num_ranks) factor = _score[(i - 1) * _num_ranks + r];
                    extend(i - 1, j - 1, match ? step_match : step_sub, 0, match ? 0 : sub(i - 1, r),
                        match ? counters_t {} : sub_count<counters_t>(i - 1, r), 0, counters_t {}, factor, i - 1);
                }

                if (q == q_ins && i > 0 && in_band(i - 1, j)) {
                    const double factor = scored ? _ins_score[i - 1] : 1;
                    extend(i - 1, j, step_ins, q_ins, _ins[i - 1], ins_count<counters_t>(i - 1),
                        ins_open_at_entry(i - 1), ins_open_count_at_entry<counters_t>(i - 1), factor, i - 1);
                }

                if (q == q_del && i > 0 && i < _m && j > 0 && in_band(i, j - 1)) {
                    const double factor = scored ? (r < _num_ranks ? _del_score[i * _num_ranks + r] : 0) : 1;
                    const uint64_t pos = _score_reverse ? i - 1 : i;
                    extend(i, j - 1, step_del, q_del, del(i, r), del_count<counters_t>(i, r), del_open_at_entry(i, r),
                        del_open_count_at_entry<counters_t>(i, r), factor, pos);
                }

                const uint32_t beg = labels.size();
                labels.insert(labels.end(), tmp.begin(), tmp.end());
                cell(i, j, q) = {beg, uint32_t(labels.size())};

                if (i != _m || j == 0) continue;

                for (uint32_t x = beg; x < labels.size(); x++) {
                    const uint64_t cost = final_cost(x);
                    if (cost >= best_cost) continue;
                    best = x;
                    best_cost = cost;
                    best_len = j;
                }
            }
        }

        columns.emplace_back(column_t{labels.size(), best, best_len});
    }

    // with APM_WHOLE_WINDOW, the cheapest valid label of the cell (m, |M|)
    if (part == APM_WHOLE_WINDOW) {
        best = no_label;
        best_cost = uint64_t(_bound) + 1;
        best_len = 0;

        if (n == std::ranges::size(M) && n > 0 && in_band(_m, n)) {
            for (uint64_t q = 0; q < states; q++) {
                auto [beg, end] = cell(_m, n, q);

                for (uint32_t x = beg; x < end; x++) {
                    const uint64_t cost = final_cost(x);
                    if (cost >= best_cost) continue;
                    best = x;
                    best_cost = cost;
                }
            }

            if (best != no_label) best_len = n;
        }
    }

    if (cigar != nullptr && best != no_label) {
        cigar->clear();
        static thread_local std::vector<cigar_run_t<uint8_t>> runs;
        runs.clear();
        uint64_t i = _m, j = best_len;

        for (uint32_t x = best; labels[x].step != step_start; x = labels[x].prev) {
            switch (labels[x].step) {
                case step_match:
                    if (matches(i - 1, _rank[std::bit_cast<uint8_t>(T[j - 1])])) runs.emplace_back(MATCH<uint8_t>());
                    else runs.emplace_back(MISMATCH(std::bit_cast<uint8_t>(T[j - 1])));
                    i--; j--;
                    break;
                case step_sub: runs.emplace_back(MISMATCH(std::bit_cast<uint8_t>(T[j - 1]))); i--; j--; break;
                case step_ins: runs.emplace_back(INS(_pattern[i - 1])); i--; break;
                case step_del: runs.emplace_back(DEL(std::bit_cast<uint8_t>(T[j - 1]))); j--; break;
            }
        }

        for (auto it = runs.rbegin(); it != runs.rend(); ++it) cigar_push(*cigar, *it);
    }

    return {best_cost, best_len};
}

template <typename counters_t>
void apm_cost_band<counters_t>::init(const apm_costs_t& costs, uint64_t beg, uint64_t end, direction_t dir, uint16_t cost_in,
    const counters_t& counters_in, const counters_t& min_counters_in, uint64_t num_rows, uint64_t restart_rows)
{
    _costs = &costs;
    _bound = costs.bound();
    _beg = beg;
    _len = end - beg;
    _reads_right = dir == RIGHT;
    _cols_after = costs.max_indels();
    _cols_before = _cols_after + restart_rows;
    _band = _cols_before + _cols_after + 1;
    _states = costs.is_affine() ? 3 : 1;
    _rows.assign(num_rows * _band * _states, apm_forbidden);
    _rows[_cols_before * _states] = cost_in;

    // the costs of the operations on the part; rank costs.num_ranks() is a symbol that does not occur in the index
    _num_ranks = costs.num_ranks() + 1;
    _sub_vals.assign(_len * _num_ranks, apm_forbidden);
    _ins_vals.resize(_len);
    _ins_open_in.assign(_len, 0);
    _ins_open_out.assign(_len + 1, 0);
    _del_open.assign(_len + 1, 0);

    for (uint64_t c = 0; c < _len; c++) {
        uint64_t p = pos(c);
        _ins_vals[c] = costs.ins(p);
        for (uint64_t r = 0; r < costs.num_ranks(); r++) _sub_vals[c * _num_ranks + r] = costs.matches(p, r) ? 0 : costs.sub(p, r);
    }

    /* the costs of opening the gaps that do not touch an end of the part; the opening of a gap of insertions is added
       when the gap is entered if the insertion it belongs to is read first (see apm_costs_t::opens_at_gap_end), else
       when the gap is left */
    const bool opens_at_entry = _reads_right != costs.opens_at_gap_end();

    if (_states == 3) {
        for (uint64_t c = 1; c < _len; c++) {
            if (opens_at_entry) _ins_open_in[c] = costs.ins_open(pos(c));
            else _ins_open_out[c] = costs.ins_open(pos(c - 1));
            _del_open[c] = costs.del_open(boundary(c));
        }
    }

    // the counters of the operations on the part
    _bounds_counters = costs.num_counters() > 0;
    _counts = _bounds_counters && _states == 1;

    if (_counts) {
        _counters.assign(num_rows * _band, counters_t {});
        _counters[_cols_before] = counters_in;
    }

    if (_bounds_counters) {
        _min_counters.assign(num_rows * _band * _states, counters_t {});
        _min_counters[_cols_before * _states] = min_counters_in;
        _sub_count_vals.assign(_len * _num_ranks, counters_t {});
        _ins_count_vals.resize(_len);
        _del_count_vals.resize(_len + 1);

        for (uint64_t c = 0; c < _len; c++) {
            uint64_t p = pos(c);
            _ins_count_vals[c] = costs.ins_count<counters_t>(p);

            for (uint64_t r = 0; r < costs.num_ranks(); r++) {
                _sub_count_vals[c * _num_ranks + r] = costs.matches(p, r) ? counters_t {} : costs.sub_count<counters_t>(p, r);
            }
        }

        for (uint64_t c = 0; c <= _len; c++) _del_count_vals[c] = costs.del_count<counters_t>(boundary(c));

        // the counters of opening the gaps that do not touch an end of the part
        _ins_open_in_count_vals.assign(_len, counters_t {});
        _ins_open_out_count_vals.assign(_len + 1, counters_t {});
        _del_open_count_vals.assign(_len + 1, counters_t {});

        if (_states == 3) {
            for (uint64_t c = 1; c < _len; c++) {
                if (opens_at_entry) _ins_open_in_count_vals[c] = costs.ins_open_count<counters_t>(pos(c));
                else _ins_open_out_count_vals[c] = costs.ins_open_count<counters_t>(pos(c - 1));
                _del_open_count_vals[c] = costs.del_open_count<counters_t>(boundary(c));
            }
        }
    }

    // row 0: the first symbols of the part are inserted
    const uint64_t q_ins = _states == 3 ? 1 : 0;

    for (uint64_t c = 1; c <= std::min(_len, _cols_after); c++) {
        const uint64_t x = (c + _cols_before) * _states, x_prev = (c - 1 + _cols_before) * _states;
        uint16_t prev = std::min(_rows[x_prev], _rows[x_prev + q_ins]);
        uint16_t v = add_bounded(prev, _ins_vals[c - 1]);

        if (_bounds_counters && v != apm_forbidden) {
            // the cell in state q_ins continues the predecessor in state 0 (the start) or in state q_ins
            const uint64_t from = _rows[x_prev] <= _rows[x_prev + q_ins] ? x_prev : x_prev + q_ins;
            const counters_t cnt = _min_counters[from] + _ins_count_vals[c - 1];
            if (costs.exceeds(cnt)) v = apm_forbidden;
            else _min_counters[x + q_ins] = cnt;
        }

        _rows[x + q_ins] = v;
        if (_counts) _counters[c + _cols_before] = costs.add_counters(_counters[c - 1 + _cols_before], _ins_count_vals[c - 1]);
    }
}

template <typename counters_t>
counters_t apm_cost_band<counters_t>::final_min_counters(uint64_t i) const
{
    if (!_bounds_counters || _len + _cols_before < i || _len > i + _cols_after) return counters_t {};
    const uint64_t x = (i * _band + _len + _cols_before - i) * _states;
    bool found = false;
    counters_t counters {};

    for (uint64_t q = 0; q < _states; q++) {
        if (_rows[x + q] == apm_forbidden) continue;
        counters = found ? _costs->min_counters(counters, _min_counters[x + q]) : _min_counters[x + q];
        found = true;
    }

    return counters;
}

template <typename counters_t>
counters_t apm_cost_band<counters_t>::final_counters(uint64_t i) const
{
    if (!_counts || _len + _cols_before < i || _len > i + _cols_after) return counters_t {};
    return _counters[i * _band + _len + _cols_before - i];
}

template <typename counters_t>
uint16_t apm_cost_band<counters_t>::final_cost(uint64_t i) const
{
    if (_len + _cols_before < i || _len > i + _cols_after) return apm_forbidden;
    const uint16_t* cell = _rows.data() + (i * _band + _len + _cols_before - i) * _states;
    return _states == 1 ? cell[0] : std::min({cell[0], cell[1], cell[2]});
}

template <typename counters_t>
uint16_t apm_cost_band<counters_t>::min_partial_cost(uint64_t i) const
{
    const uint16_t* row = _rows.data() + i * _band * _states;
    uint16_t cost = apm_forbidden;

    for (uint64_t c = i > _cols_before ? i - _cols_before : 0; c <= std::min(_len, i + _cols_after) && c < _len; c++) {
        for (uint64_t q = 0; q < _states; q++) cost = std::min(cost, row[(c + _cols_before - i) * _states + q]);
    }

    return cost;
}

template <typename counters_t>
void apm_cost_band<counters_t>::compute_cell_counted(uint64_t i, uint64_t c, uint64_t x, uint64_t r, bool from_above)
{
    uint16_t* row = _rows.data() + i * _band * _states;
    const uint16_t* prev = row - _band * _states;
    counters_t* mc = _min_counters.data() + i * _band * _states;
    const counters_t* mc_prev = mc - _band * _states;

    // the smallest cost and the smallest counters over the alignments that continue a predecessor with an operation
    struct cell_t {
        uint16_t cost = apm_forbidden;
        counters_t min_counters {};
        counters_t counters {}; // the counters of the cheapest one (the first one of equal cost)
    };

    /* adds the alignments that continue the predecessor with the cost pred_cost, the smallest counters pred_min and the
       counters pred_counters of its cheapest alignment by an operation with the cost op_cost and the counters op_counters;
       the predecessor is skipped if it is discarded or if a counter exceeds its bound */
    auto add = [&](cell_t& cell, uint16_t pred_cost, const counters_t& pred_min, const counters_t& pred_counters,
        uint32_t op_cost, const counters_t& op_counters
    ) {
        if (pred_cost == apm_forbidden) return;
        const uint16_t v = apm_bounded_sum(pred_cost, op_cost, _bound);
        const counters_t min_counters = pred_min + op_counters;
        if (v == apm_forbidden || _costs->exceeds(min_counters)) return;
        cell.min_counters = cell.cost == apm_forbidden ? min_counters : _costs->min_counters(cell.min_counters, min_counters);
        if (v < cell.cost) { cell.cost = v; cell.counters = _costs->add_counters(pred_counters, op_counters); }
    };

    const uint16_t sub = c > 0 ? _sub_vals[(c - 1) * _num_ranks + r] : apm_forbidden;
    const counters_t sub_count = c > 0 ? _sub_count_vals[(c - 1) * _num_ranks + r] : counters_t {};

    if (_states == 1) {
        // the counters of the cheapest alignments are kept for final_counters
        counters_t* cnt = _counters.data() + i * _band;
        const counters_t* cnt_prev = cnt - _band;
        cell_t cell;
        if (from_above) add(cell, prev[x + 1], mc_prev[x + 1], cnt_prev[x + 1], _costs->del(boundary(c), r), _del_count_vals[c]);

        if (c > 0) {
            add(cell, prev[x], mc_prev[x], cnt_prev[x], sub, sub_count);
            if (x > 0) add(cell, row[x - 1], mc[x - 1], cnt[x - 1], _ins_vals[c - 1], _ins_count_vals[c - 1]);
        }

        row[x] = cell.cost;
        mc[x] = cell.min_counters;
        cnt[x] = cell.counters;
        return;
    }

    // with gaps: state 0 (match or substitution), 1 (insertion) and 2 (deletion)
    cell_t cur[3];

    if (c > 0) {
        const uint64_t d = 3 * x;
        const uint16_t out = _ins_open_out[c - 1];
        const counters_t out_count = _ins_open_out_count_vals[c - 1];
        const counters_t none {};
        add(cur[0], prev[d], mc_prev[d], none, sub, sub_count);
        add(cur[0], prev[d + 1], mc_prev[d + 1], none, uint32_t(sub) + out, sub_count + out_count);
        add(cur[0], prev[d + 2], mc_prev[d + 2], none, sub, sub_count);

        if (x > 0) {
            const uint64_t l = 3 * (x - 1);
            const uint16_t ins = _ins_vals[c - 1], open = _ins_open_in[c - 1];
            const counters_t ins_count = _ins_count_vals[c - 1], open_count = _ins_open_in_count_vals[c - 1];
            add(cur[1], row[l], mc[l], none, uint32_t(ins) + open, ins_count + open_count);
            add(cur[1], row[l + 1], mc[l + 1], none, ins, ins_count);
            add(cur[1], row[l + 2], mc[l + 2], none, uint32_t(ins) + open, ins_count + open_count);
        }
    }

    if (from_above) {
        const uint64_t a = 3 * (x + 1);
        const uint16_t del = _costs->del(boundary(c), r), open = _del_open[c];
        const counters_t del_count = _del_count_vals[c], open_count = _del_open_count_vals[c];
        const counters_t none {};
        add(cur[2], prev[a], mc_prev[a], none, uint32_t(del) + open, del_count + open_count);
        add(cur[2], prev[a + 1], mc_prev[a + 1], none, uint32_t(del) + open + _ins_open_out[c],
            del_count + open_count + _ins_open_out_count_vals[c]);
        add(cur[2], prev[a + 2], mc_prev[a + 2], none, del, del_count);
    }

    for (uint64_t q = 0; q < 3; q++) {
        row[3 * x + q] = cur[q].cost;
        mc[3 * x + q] = cur[q].min_counters;
    }
}

template <typename counters_t>
bool apm_cost_band<counters_t>::compute_row(uint64_t i, uint8_t sym)
{
    const uint64_t r = _costs->rank(sym);
    uint16_t* row = _rows.data() + i * _band * _states;
    const uint16_t* prev = row - _band * _states;
    bool alive = false;

    for (uint64_t c = i > _cols_before ? i - _cols_before : 0; c <= std::min(_len, i + _cols_after); c++) {
        /* the cell (i, c) has index x in row i; (i - 1, c - 1) has x and (i - 1, c) has x + 1 in row i - 1, (i, c - 1)
           has x - 1 in row i */
        const uint64_t x = c + _cols_before - i;
        const bool from_above = x + 1 < _band;
        const uint16_t sub = c > 0 ? _sub_vals[(c - 1) * _num_ranks + r] : apm_forbidden;

        if (_bounds_counters) {
            compute_cell_counted(i, c, x, r, from_above);
            for (uint64_t q = 0; q < _states; q++) alive |= row[x * _states + q] != apm_forbidden;
            continue;
        }

        if (_states == 1) {
            uint16_t v = from_above ? add_bounded(prev[x + 1], _costs->del(boundary(c), r)) : apm_forbidden;

            if (c > 0) {
                v = std::min(v, add_bounded(prev[x], sub));
                if (x > 0) v = std::min(v, add_bounded(row[x - 1], _ins_vals[c - 1]));
            }

            row[x] = v;
            alive |= v != apm_forbidden;
            continue;
        }

        uint16_t* cur = row + 3 * x;
        cur[0] = cur[1] = cur[2] = apm_forbidden;

        if (c > 0) {
            const uint16_t* d = prev + 3 * x;
            const uint16_t out = _ins_open_out[c - 1];
            cur[0] = std::min({add_bounded(d[0], sub), add_bounded(d[1], sub, out), add_bounded(d[2], sub)});

            if (x > 0) {
                const uint16_t* l = row + 3 * (x - 1);
                const uint16_t ins = _ins_vals[c - 1], open = _ins_open_in[c - 1];
                cur[1] = std::min({add_bounded(l[0], ins, open), add_bounded(l[1], ins), add_bounded(l[2], ins, open)});
            }
        }

        if (from_above) {
            const uint16_t* a = prev + 3 * (x + 1);
            const uint16_t del = _costs->del(boundary(c), r), open = _del_open[c];
            cur[2] = std::min({add_bounded(a[0], del, open), add_bounded(a[1], del, open + _ins_open_out[c]), add_bounded(a[2], del)});
        }

        alive |= std::min({cur[0], cur[1], cur[2]}) != apm_forbidden;
    }

    return alive;
}

template <typename counters_t>
bool apm_cost_band<counters_t>::restart(uint64_t i, uint16_t cost, const counters_t& counters, const counters_t& min_counters)
{
    assert(0 < i && i + _cols_after < _band);
    uint16_t* row = _rows.data() + i * _band * _states;
    counters_t* cnt_row = _counts ? _counters.data() + i * _band : nullptr;
    counters_t* mc = _bounds_counters ? _min_counters.data() + i * _band * _states : nullptr;
    const uint64_t x_start = _cols_before - i;

    // merges an alignment with cost v and smallest counters min_cnt into cell x in state q (if no counter exceeds its bound)
    auto merge = [&](uint64_t x, uint64_t q, uint16_t v, const counters_t& min_cnt) {
        if (v == apm_forbidden || (mc != nullptr && _costs->exceeds(min_cnt))) return false;
        uint16_t& cell = row[x * _states + q];

        if (mc != nullptr) {
            counters_t& cell_min = mc[x * _states + q];
            cell_min = cell == apm_forbidden ? min_cnt : _costs->min_counters(cell_min, min_cnt);
        }

        const bool cheaper = v < cell;
        if (cheaper) cell = v;
        return cheaper;
    };

    if (merge(x_start, 0, cost, min_counters) && _counts) cnt_row[x_start] = counters;

    // the insertions of the symbols of the part after the new start (no gap is opened at the start of the part)
    for (uint64_t c = 1; c <= std::min(_len, i + _cols_after); c++) {
        const uint64_t x = c + _cols_before - i;
        const uint16_t ins = _ins_vals[c - 1];
        const counters_t ins_count = mc != nullptr ? _ins_count_vals[c - 1] : counters_t {};

        if (_states == 1) {
            const counters_t min_cnt = mc != nullptr ? mc[x - 1] + ins_count : counters_t {};

            if (row[x - 1] != apm_forbidden && merge(x, 0, add_bounded(row[x - 1], ins), min_cnt) && _counts) {
                cnt_row[x] = _costs->add_counters(cnt_row[x - 1], _ins_count_vals[c - 1]);
            }

            continue;
        }

        const uint16_t open = _ins_open_in[c - 1];
        const counters_t open_count = mc != nullptr ? _ins_open_in_count_vals[c - 1] : counters_t {};
        const uint64_t l = x - 1;

        for (uint64_t q = 0; q < 3; q++) {
            if (row[l * 3 + q] == apm_forbidden) continue;
            const bool opens = q != 1;
            merge(x, 1, add_bounded(row[l * 3 + q], ins, opens ? open : 0),
                mc != nullptr ? mc[l * 3 + q] + ins_count + (opens ? open_count : counters_t {}) : counters_t {});
        }
    }

    for (uint64_t x = (_cols_before - i) * _states; x < (std::min(_len, i + _cols_after) + _cols_before - i + 1) * _states; x++) {
        if (row[x] != apm_forbidden) return true;
    }

    return false;
}

#endif // MOVE_R_MOVE_RB_APM_MODEL_MODEL_TPP
