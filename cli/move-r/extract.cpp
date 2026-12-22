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
 * @file extract.cpp
 * @brief the modes extract-sa, extract-bwt and extract-rlbwt of move-r
 */

#include <stdexcept>
#include <string>

#include <cli/extract_modes_cli.hpp>
#include <cli/move_r_cli.hpp>
#include <cli/rlbwt_writer.hpp>
#include <move_r/move_r.hpp>

#include "modes.hpp"

namespace {

/**
 * @brief returns the description of an extract mode of move-r
 * @param name the name of the mode
 * @param description what the mode writes
 * @param output the format of the output file and the indexes that provide it
 */
extract_mode_t move_r_extract_mode(const std::string& name, const std::string& description, const std::string& output)
{
    return { .tool = "move-r", .name = name, .description = description, .output = output,
        .index_explanation = "an index built with move-r build",
        .reversed_explanation = "" };
}

/**
 * @brief runs an extract mode of move-r (see run_extract_mode and extract_from_index)
 * @tparam missing_fnc_t type of missing
 * @tparam write_fnc_t type of write
 * @param argc the number of command-line arguments
 * @param argv the command-line arguments
 * @param mode the mode
 * @param missing returns the error message if an index type does not provide the output
 * @param write write(index, cli) writes the output for a move_r index
 * @return the exit code
 */
template <typename missing_fnc_t, typename write_fnc_t>
int run_move_r_extract(int argc, char** argv, const extract_mode_t& mode, missing_fnc_t missing, write_fnc_t write)
{
    return run_extract_mode(argc, argv, mode, [&](direct_ifstream& index_file, const extract_cli_t& cli) {
        const bool known = dispatch_move_r_index(move_r<>::peek_support(index_file), [&]<move_r_support support>() {
            extract_from_index<move_r<support>>(index_file, cli, "move-r", missing, write);
        });

        if (!known) throw std::runtime_error(cli.path_index_file + " is not an index built with move-r build");
    });
}

} // namespace

int move_r_extract_sa(int argc, char** argv)
{
    return run_move_r_extract(argc, argv, move_r_extract_mode("extract-sa", move_r_extract_sa_description,
        "The output file holds the suffix array of the text with the terminator: " + std::string(positions_format)
            + "; SA[0] = input size. It needs an index built with -s locate-move or locate-rlzsa."),
        []<typename index_t>(const extract_cli_t&) {
            return std::string(index_t::supports_multiple_locate ? ""
                : "the index does not store the suffix array (see move-r build -s)");
        },
        [](const auto& index, const extract_cli_t& cli) {
            if constexpr (std::remove_cvref_t<decltype(index)>::supports_multiple_locate) write_suffix_array(index, cli);
        });
}

int move_r_extract_bwt(int argc, char** argv)
{
    return run_move_r_extract(argc, argv, move_r_extract_mode("extract-bwt", move_r_extract_bwt_description,
        "The output file holds the BWT of the text with the terminator: " + std::string(bwt_format) + "."),
        every_index_provides, [](const auto& index, const extract_cli_t& cli) { write_bwt(index, cli); });
}

int move_r_extract_rlbwt(int argc, char** argv)
{
    return run_move_r_extract(argc, argv, move_r_extract_mode("extract-rlbwt", move_r_extract_rlbwt_description,
        std::string(rlbwt_file_format) + " Present fields: sa-beg with -s locate-move, locate-rlzsa and the locate "
            "supports ending in -lcp, sa-end with locate-move and the locate supports ending in -lcp, "
            "lcp-beg and lcp-min with the supports ending in -lcp."),
        every_index_provides, [](const auto& index, const extract_cli_t& cli) {
            write_rlbwt(index, cli.path_output_file, cli.num_threads, true);
        });
}
