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
 * @file score.hpp
 * @brief the scores of the error models of approximate pattern matching and their tables
 */

#ifndef MOVE_R_MOVE_RB_APM_MODEL_SCORE_HPP
#define MOVE_R_MOVE_RB_APM_MODEL_SCORE_HPP

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <misc/parse.hpp>
#include <move_rb/apm/query.hpp>
#include <move_rb/apm/model/score_tables.hpp>

/** @brief how the factors of a score are combined into the score of an alignment (see apm_score_t) */
enum apm_score_kind_t : uint8_t {
    APM_SCORE_NONE = 0,    // the query has no score
    APM_SCORE_PRODUCT = 1, // the product of the factors of the substitutions, as in the CFD score
    /* the product of the factors, divided by the square of the number of substitutions and by (s - d) / s * 4 + 1,
       where d is the mean distance between two substitutions that follow each other and s is the distance between the
       first and the last scored position (19 for the 20 positions of a protospacer); the two divisors are 1 for fewer
       than two substitutions, as in the MIT score */
    APM_SCORE_MIT = 2,
    APM_SCORE_CFD = 3
};

/**
 * @brief a factor of a score: substituting the symbol from at position pos of P by the text symbol to multiplies the
 *        score of the alignment by factor (at most 1; 0: the substitution is not allowed); a dash in to denotes the
 *        insertion of from at position pos, and a dash in from the deletion of the text symbol to at the boundary
 *        before position pos (see apm_score_t::bulge_factors)
 */
struct apm_score_factor_t {
    uint64_t pos = 0;
    char from = 0;
    char to = 0;
    double factor = 1;
};

/**
 * @brief a score of an alignment in [0, 1]: one factor per substitution, by its position in P and its symbols, and with
 *        the edit distance one per insertion and per deletion (see bulge_factors); the alignment is valid if its score
 *        is at least min_score
 *
 * An operation that no factor applies to is not allowed, so the factors state which operations the score covers.
 * The search restricts the product of the factors, whose logarithm is a sum: a factor f has the cost
 * floor(-log10(f) * scale), and the cost bound is ceil(-log10(min_score) * scale), where scale is the largest number
 * with a cost bound of at most aprx_occ_max_err or, with the edit distance, edit_distance_max_errors (see
 * set_apm_min_score). The rounded costs also admit alignments whose score is slightly below min_score, which the exact
 * score discards (see apm_costs_t::fits_min_score); with insertions and deletions, the score of an occurrence is the
 * largest score of its alignments. With APM_SCORE_MIT, the two further divisors are at least 1, so the product of the
 * factors is an upper bound on the score, and they restrict the number of substitutions (see max_substitutions).
 */
struct apm_score_t {
    apm_score_kind_t kind = APM_SCORE_NONE;
    double min_score = 0;
    double scale = 1; // a cost is the logarithm of a factor times this
    std::vector<apm_score_factor_t> factors;
    std::optional<uint64_t> guide_offset; // with -crispr, factors are relative to the guide and do not set costs
    /* the factors of the insertions (to is a dash) and of the deletions (from is a dash); a deletion before position
       pos lies at the boundary between P[pos - 1] and P[pos] */
    std::vector<apm_score_factor_t> bulge_factors;
    uint64_t cfd_pam_length = 0; // the PAM length with the built-in CFD bulge table of the CLI

    // returns the cost of a factor in the search
    uint16_t cost_of(double factor) const
    {
        if (factor <= 0) return apm_forbidden;
        const double cost = std::floor(-std::log10(factor) * scale + 1e-9);
        if (cost >= apm_forbidden) return apm_forbidden;
        return uint16_t(cost);
    }

    // returns the cost bound of the search, the cost of min_score
    uint16_t bound() const
    {
        const double cost = std::ceil(-std::log10(min_score) * scale - 1e-9);
        return uint16_t(std::clamp<double>(cost, 0, aprx_occ_max_err));
    }

    // returns the largest number of substitutions of a valid alignment, or 0 if the score does not restrict it
    uint64_t max_substitutions() const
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
};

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

/**
 * @brief parses a score "cfd", "mit" or the path of a table with one line "<position> <symbol of P> <text symbol>
 *        <factor>" per substitution, separated by white space, where a dash as the text symbol or as the symbol of P
 *        denotes an insertion or a deletion (see apm_score_t); with "cfd", the factors of the insertions and the
 *        deletions are those of Doench et al. (apm_score_tables::cfd_bulges); min_score is not set
 * @param str the name or the path
 */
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

#endif // MOVE_R_MOVE_RB_APM_MODEL_SCORE_HPP
