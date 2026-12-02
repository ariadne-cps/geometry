/***************************************************************************
 *            benchmark_affine_remainder.cpp
 *
 *  Copyright  2026  Luca Geretti
 *
 ****************************************************************************/

/*
 *  This file is part of Ariadne Geometry.
 *
 *  Ariadne Geometry is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 *
 *  Ariadne Geometry is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with Ariadne Geometry.  If not, see <https://www.gnu.org/licenses/>.
 */

/** @file benchmark_affine_remainder.cpp
 *  @brief Native symbolic remainder propagation cost and support comparison.
 */

#include <stdexcept>
#include <string>

#include "geometry/affine_remainder.hpp"

#include "ariadne-benchmarking.hpp"

namespace {
using namespace Ariadne;
namespace Bench = Ariadne::Benchmarking;

//! \brief Compare identical stable, noncommuting maps and local boxes.
//! \details Budget zero is the coordinate-box fallback. Larger budgets
//! retain increasingly many correlated columns. The timed operation
//! includes propagation and reduction, but excludes input construction
//! and support queries. Each sample starts from the same initial set.
template<class PR>
void measure(const char* label, PR precision, const Bench::Runner& runner,
             Bench::Report& timings, Bench::Table& supports) {
    using R = AffineRemainder<PR>;
    using X = typename R::Bounds;
    using Raw = typename R::Raw;
    const X zero(0u, precision);
    const X one(1u, precision);
    const X half = one / X(2u, precision);
    const X eighth = one / X(8u, precision);
    const X local_radius = one / X(64u, precision);
    Matrix<X> left(2u, 2u, zero);
    left[0u][0u] = half;
    left[0u][1u] = -X(3u, precision) * eighth;
    left[1u][0u] = eighth;
    left[1u][1u] = half;
    const Matrix<X> right(transpose(left));
    const Vector<X> local(2u, X(neg(local_radius.upper_raw()), local_radius.upper_raw()));
    const R initial = R::from_bounds(Vector<X>(2u, X(-1, 1, precision)));
    Vector<Raw> axis_x(2u, Raw(0u, precision));
    axis_x[0u] = Raw(1u, precision);
    Vector<Raw> axis_y(2u, Raw(0u, precision));
    axis_y[1u] = Raw(1u, precision);
    const Vector<Raw> diagonal(2u, Raw(1u, precision));
    Vector<Raw> antidiagonal(diagonal);
    antidiagonal[1u] = Raw(-1, precision);

    constexpr unsigned steps = 128u;
    for (const SizeType budget: {SizeType(0u), SizeType(2u), SizeType(8u),
                                 SizeType(32u), SizeType(4u * steps + 2u)}) {
        const std::string name = std::string(label) + "/budget=" + std::to_string(budget);
        R current(initial);
        const auto samples = runner.run(name, 7u, [&] {
            current = initial;
            current.reduce(budget); }, [&] {
            for (unsigned k = 0u; k != steps; ++k) {
                current = current.propagate(k % 2u == 0u ? left : right, local, budget);
            }
            Bench::keep_alive(current); }, [&] {
            if (current.number_of_generators() > budget) {
                throw std::runtime_error("generator budget exceeded: " + name);
            } }, static_cast<double>(steps));
        const auto stats = Bench::summarize(samples);
        timings.add_row({label, std::to_string(budget)}, stats);
        supports.add_row({label, std::to_string(budget), std::to_string(current.number_of_generators()),
                          Bench::Table::number(current.support(axis_x).raw().get_d(), 9u),
                          Bench::Table::number(current.support(axis_y).raw().get_d(), 9u),
                          Bench::Table::number(current.support(diagonal).raw().get_d(), 9u),
                          Bench::Table::number(current.support(antidiagonal).raw().get_d(), 9u)});
    }
}

} // namespace

int main(int argc, const char* argv[]) {
    try {
        Bench::CommandLine command_line;
        if (!command_line.acquire(argc, argv)) {
            return 0;
        }
        const Bench::Runner runner(command_line, 10u);
        auto style = Bench::TableOptions::ruled();
        style.group_columns = {0u};
        Bench::Report timings("Affine remainder propagation: time per step", command_line.summary_fields());
        timings.set_dimension_columns({
            {"Precision"},
            {"Budget", 0u, Bench::TableAlignment::Right}
        });
        timings.set_table_options(style);
        timings.set_time_unit(Bench::ReportTimeUnit::Microseconds);
        timings.set_parameter_header("128 steps per sample | 7 samples | alternating dyadic maps");
        Bench::Table supports({
                                  {"Precision"},
                                  {"Budget", 0u, Bench::TableAlignment::Right},
                                  {"Generators", 0u, Bench::TableAlignment::Right},
                                  {"h(1,0)", 0u, Bench::TableAlignment::Right},
                                  {"h(0,1)", 0u, Bench::TableAlignment::Right},
                                  {"h(1,1)", 0u, Bench::TableAlignment::Right},
                                  {"h(1,-1)", 0u, Bench::TableAlignment::Right}
        },
                              style);
        measure("DP", dp, runner, timings, supports);
        measure("MP80", MultiplePrecision(80u), runner, timings, supports);
        timings.print();
        LOGGING_PRINTLN("Final directional support upper bounds (approximate display)")
        LOGGING_PRINTLN(supports.str())
        return 0;
    } catch (const std::exception& error) {
        LOGGING_PRINTLN("benchmark_affine_remainder: " << error.what())
        return 1;
    }
}
