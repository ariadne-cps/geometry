/***************************************************************************
 *            geometry/generator_reduction.hpp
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

/** @file geometry/generator_reduction.hpp
 *  @brief Common exact and validated reduction of affine generator columns.
 */

#ifndef ARIADNE_GENERATOR_REDUCTION_HPP
#define ARIADNE_GENERATOR_REDUCTION_HPP

#include <algorithm>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "algebra/matrix.hpp"
#include "algebra/vector.hpp"
#include "numeric/rational.hpp"

namespace Ariadne {

namespace Detail {

/** @brief Extract the score or residual upper endpoint using the selected arithmetic.
 *  Scores may overflow to infinity without compromising the outer enclosure.
 *  Residuals must remain finite and valid before the new data are installed.
 */
template<class X, class Raw>
Raw generator_reduction_upper(const X& value, bool require_finite) {
    if constexpr (std::is_same_v<X, Rational>) {
        if (require_finite && !is_finite(value)) {
            throw std::overflow_error("Generator reduction: nonfinite enclosure");
        }
        return value;
    } else {
        if (require_finite && (!is_finite(value.lower_raw()) || !is_finite(value.upper_raw()) ||
                               value.lower_raw() > value.upper_raw())) {
            throw std::overflow_error("Generator reduction: nonfinite enclosure");
        }
        return value.upper_raw();
    }
}

/** @brief Check the representation shared by the public reducer and affine remainders. */
template<class Raw>
void validate_affine_generator_data(const Matrix<Raw>& generators, const Vector<Raw>& error) {
    ARIADNE_PRECONDITION(generators.row_size() == error.size());
    const auto characteristics = generators.element_characteristics();
    ARIADNE_PRECONDITION(error.element_characteristics() == characteristics);
    const Raw zero = generators.zero_element();
    for (SizeType i = 0u; i != generators.row_size(); ++i) {
        const Raw& radius = error[i];
        ARIADNE_PRECONDITION(get_characteristics(radius) == characteristics && is_finite(radius) && radius >= zero);
        for (SizeType j = 0u; j != generators.column_size(); ++j) {
            const Raw& value = generators[i][j];
            ARIADNE_PRECONDITION(get_characteristics(value) == characteristics && is_finite(value));
        }
    }
}

/** @brief Reduce finite, consistent generator data with nonnegative radii. */
template<class X, class Raw>
void reduce_valid_affine_generators(Matrix<Raw>& generators, Vector<Raw>& error, SizeType max_generators) {
    const SizeType dimension = generators.row_size();
    const SizeType count = generators.column_size();
    if (count <= max_generators) {
        return;
    }
    const Raw zero = generators.zero_element();
    std::vector<bool> keep(count, false);
    if (max_generators != 0u) {
        std::vector<std::pair<Raw, SizeType>> scores;
        scores.reserve(count);
        for (SizeType j = 0u; j != count; ++j) {
            Raw largest(zero);
            X score(zero);
            for (SizeType i = 0u; i != dimension; ++i) {
                const Raw value = generators[i][j];
                const Raw magnitude = value < zero ? neg(value) : value;
                // Accumulate all but the largest magnitude directly:
                // avoid cancellation in sum(abs(g)) - max(abs(g)).
                if (magnitude > largest) {
                    score += X(largest);
                    largest = magnitude;
                } else {
                    score += X(magnitude);
                }
            }
            scores.emplace_back(Detail::generator_reduction_upper<X, Raw>(score, false), j);
        }
        std::sort(scores.begin(), scores.end(), [](const auto& a, const auto& b) -> bool {
            if (a.first != b.first) {
                return static_cast<bool>(a.first > b.first);
            }
            return a.second > b.second;
        });
        for (SizeType j = 0u; j != max_generators; ++j) {
            keep[scores[j].second] = true;
        }
    }

    if (dimension != 0u && max_generators > std::numeric_limits<SizeType>::max() / dimension) {
        throw std::length_error("Generator reduction: generator matrix too large");
    }
    Matrix<Raw> retained(dimension, max_generators, zero);
    Vector<Raw> radii(error);
    for (SizeType i = 0u; i != dimension; ++i) {
        X radius(error[i]);
        SizeType column = 0u;
        for (SizeType j = 0u; j != count; ++j) {
            if (keep[j]) {
                retained[i][column++] = generators[i][j];
            } else {
                radius += abs(X(generators[i][j]));
            }
        }
        radii[i] = Detail::generator_reduction_upper<X, Raw>(radius, true);
    }
    generators = std::move(retained);
    error = std::move(radii);
}

} // namespace Detail

/** @brief Soundly limit the number of explicit generators of an affine enclosure.
 *
 *  The columns of generators multiply independent coefficients in [-1,1].
 *  The nonnegative coordinate radii multiply independent axis coefficients.
 *  Working arithmetic X is Rational for exact storage or FloatBounds<PR>
 *  for point floating storage. Finite, dimensionally consistent data with
 *  matching precision and nonnegative initial radii are checked before reduction.
 *
 *  Rank by the sum of magnitudes except one largest (Girard score). Keep
 *  most correlated columns, preferring newer columns on ties, preserving
 *  their original order. Replace discarded columns by coordinate radii,
 *  accumulated exactly or outward according to X. The centre is untouched.
 *  Zero budget boxes all columns; a sufficient budget changes nothing.
 *  Even with exact arithmetic this is generally an outer approximation.
 *  No changes to the inputs are installed until the new data are finite.
 */
template<class X, class Raw>
void reduce_affine_generators(Matrix<Raw>& generators, Vector<Raw>& error, SizeType max_generators) {
    Detail::validate_affine_generator_data(generators, error);
    Detail::reduce_valid_affine_generators<X>(generators, error, max_generators);
}

} // namespace Ariadne

#endif // ARIADNE_GENERATOR_REDUCTION_HPP
