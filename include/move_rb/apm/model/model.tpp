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
 * @brief parsing error models (apm_model_t)
 */

#ifndef MOVE_R_MOVE_RB_APM_MODEL_MODEL_TPP
#define MOVE_R_MOVE_RB_APM_MODEL_MODEL_TPP

#include <cmath>
#include <sstream>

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

#endif // MOVE_R_MOVE_RB_APM_MODEL_MODEL_TPP
