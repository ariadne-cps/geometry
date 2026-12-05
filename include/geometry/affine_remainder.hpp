/***************************************************************************
 *            geometry/affine_remainder.hpp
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

/** @file geometry/affine_remainder.hpp
 *  @brief Validated affine-generator remainders for symbolic error propagation.
 */
#ifndef ARIADNE_AFFINE_REMAINDER_HPP
#define ARIADNE_AFFINE_REMAINDER_HPP

#include <algorithm>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

#include "algebra/matrix.hpp"
#include "algebra/vector.hpp"
#include "geometry/box.hpp"

namespace Ariadne {

//! \ingroup GeometryModule
//! \brief Compact affine enclosure with independent shared generator coefficients.
//! \details Represents the nonempty set
//! \f[
//! R=\{c+G\xi+\operatorname{diag}(e)\eta:
//!       \|\xi\|_\infty\leq1,\ \|\eta\|_\infty\leq1\}.
//! \f]
//! The centre c and generator matrix G contain finite point floats;
//! the nonnegative vector e is a certified coordinatewise error radius.
//! Each column has a single independent coefficient shared across rows.
//! Rounding and coefficient uncertainty are enclosed using outward
//! FloatBounds arithmetic before splitting intervals into a point and
//! a symmetric residual. The resulting set is an overapproximation,
//! not an interval matrix or a collection of independently boxed rows.
//! The class deliberately does not implement a general convex-set
//! interface. It is usable independently of the higher-level Zonotope.
//! \par References
//! - X. Chen and S. Sankaranarayanan, Decomposed Reachability
//!   Analysis for Nonlinear Systems, RTSS 2016, Section III,
//!   Algorithm 1 and Theorem III.1 (symbolic remainder propagation).
//! - A. Girard, Reachability of Uncertain Linear Systems Using
//!   Zonotopes, HSCC 2005, LNCS 3414, pp. 291-305
//!   (generator representation and sound overapproximation).
template<class PR>
class AffineRemainder {
  public:
    using Bounds = FloatBounds<PR>;              //!< Validated working scalar.
    using Raw = typename Bounds::RawType;        //!< Stored point scalar.
    using Upper = FloatUpperBound<PR>;           //!< Certified support upper bound.
    using BoxType = Box<FloatUpperInterval<PR>>; //!< Validated coordinate box.

    //! \brief Construct the zero remainder in a specified dimension and precision.
    explicit AffineRemainder(SizeType n, PR precision)
        : _precision(precision), _centre(n, Raw(0u, precision)),
          _generators(n, 0u, Raw(0u, precision)), _error(n, Raw(0u, precision)) {}

    //! \brief Construct from finite point data and nonnegative residual radii.
    //! \pre Dimensions and scalar precisions agree. All entries are finite.
    AffineRemainder(const Vector<Raw>& centre, const Matrix<Raw>& generators,
                    const Vector<Raw>& error)
        : _precision(centre.zero_element().precision()), _centre(centre),
          _generators(generators), _error(error) {
        ARIADNE_PRECONDITION(generators.row_size() == centre.size() &&
                             error.size() == centre.size());
        ARIADNE_PRECONDITION(generators.zero_element().precision() == _precision &&
                             error.zero_element().precision() == _precision);
        const Raw zero(0u, _precision);
        for (SizeType i = 0u; i != dimension(); ++i) {
            _check_point(centre[i]);
            _check_point(error[i]);
            ARIADNE_PRECONDITION(error[i] >= zero);
            for (SizeType j = 0u; j != number_of_generators(); ++j) {
                _check_point(generators[i][j]);
            }
        }
    }

    //! \brief Dimension of the ambient space.
    SizeType dimension() const { return _centre.size(); }
    //! \brief Number of explicitly tracked generator columns.
    //! \details The separate coordinate error vector is not counted;
    //! it represents at most dimension() implicit axis generators.
    SizeType number_of_generators() const { return _generators.column_size(); }
    //! \brief Arithmetic precision of all stored scalars.
    PR precision() const { return _precision; }
    //! \brief Point centre.
    const Vector<Raw>& centre() const { return _centre; }
    //! \brief Ordered explicit generators, oldest first under propagation.
    const Matrix<Raw>& generators() const { return _generators; }
    //! \brief Independent, nonnegative coordinate residual radii.
    const Vector<Raw>& error() const { return _error; }

    //! \brief Enclose a box given by finite ordered interval coordinates.
    //! \details Split each interval into a point and a certified radius.
    //! Store each nonzero radius as an explicit axis generator so
    //! newly introduced errors remain symbolic on subsequent steps.
    static AffineRemainder from_bounds(const Vector<Bounds>& box) {
        const PR precision = box.zero_element().precision();
        AffineRemainder result(box.size(), precision);
        const Raw zero(0u, precision);
        Vector<Raw> radii(box.size(), zero);
        SizeType count = 0u;
        for (SizeType i = 0u; i != box.size(); ++i) {
            result._check_bounds(box[i]);
            const auto part = _split(box[i]);
            result._centre[i] = part.first;
            radii[i] = part.second;
            if (part.second != zero) {
                ++count;
            }
        }
        result._generators = _matrix(box.size(), count, precision);
        SizeType column = 0u;
        for (SizeType i = 0u; i != box.size(); ++i) {
            const Raw radius = radii.get(i);
            if (radius != zero) {
                result._generators[i][column++] = radius;
            }
        }
        return result;
    }

    //! \brief Enclose a finite nonempty coordinate box at the given precision.
    template<class I>
    static AffineRemainder from_box(const Box<I>& box, PR precision) {
        Vector<Bounds> values(box.dimension(), Bounds(0u, precision));
        for (SizeType i = 0u; i != box.dimension(); ++i) {
            values[i] = cast_singleton(box[i], precision);
        }
        return from_bounds(values);
    }

    //! \brief Enclose a box with exact floating-point endpoints.
    //! \details Convert the lower endpoint downward and the upper endpoint
    //! upward, including when the destination precision is smaller.
    //! \pre Each source interval is finite and ordered.
    template<class SourcePR>
    static AffineRemainder from_box(const Box<FloatExactInterval<SourcePR>>& box, PR precision) {
        Vector<Bounds> values(box.dimension(), Bounds(0u, precision));
        for (SizeType i = 0u; i != box.dimension(); ++i) {
            const auto& lower = box[i].lower_bound();
            const auto& upper = box[i].upper_bound();
            ARIADNE_PRECONDITION(is_finite(lower) && is_finite(upper) && lower <= upper);
            values[i] = Bounds(Raw(lower, down, precision), Raw(upper, up, precision));
        }
        return from_bounds(values);
    }

    //! \brief Upper bound on the support function in a fixed point direction.
    //! \details h_R(v)=v^T c+sum_j |v^T G_j|+sum_i |v_i| e_i.
    //! The dot product within each column is evaluated before taking
    //! its magnitude, preserving the shared coefficient's correlation.
    //! \throws std::overflow_error If finite arithmetic cannot be certified.
    Upper support(const Vector<Raw>& direction) const {
        ARIADNE_PRECONDITION(direction.size() == dimension());
        ARIADNE_PRECONDITION(direction.zero_element().precision() == _precision);
        Bounds value(0u, _precision);
        for (SizeType i = 0u; i != dimension(); ++i) {
            _check_point(direction[i]);
            value += Bounds(direction[i]) * Bounds(_centre[i]);
            value += abs(Bounds(direction[i])) * Bounds(_error[i]);
        }
        for (SizeType j = 0u; j != number_of_generators(); ++j) {
            Bounds dot(0u, _precision);
            for (SizeType i = 0u; i != dimension(); ++i) {
                dot += Bounds(direction[i]) * Bounds(_generators[i][j]);
            }
            value += abs(dot);
        }
        _require_finite(value);
        return Upper(value.upper_raw());
    }

    //! \brief Coordinate enclosure, materialized without changing the generators.
    //! \details Each radius is sum_j |G_ij|+e_i, rounded upward.
    BoxType bounding_box() const {
        BoxType box(dimension(), make_interval(Bounds(0u, _precision)));
        for (SizeType i = 0u; i != dimension(); ++i) {
            Bounds radius(_error[i]);
            for (SizeType j = 0u; j != number_of_generators(); ++j) {
                radius += abs(Bounds(_generators[i][j]));
            }
            _require_finite(radius);
            const Raw upper_radius = radius.upper_raw();
            const Bounds enclosure = Bounds(_centre[i]) + Bounds(neg(upper_radius), upper_radius);
            _require_finite(enclosure);
            box[i] = make_interval(enclosure);
        }
        return box;
    }

    //! \brief Enclose the union of linear images L R for all point L in the input.
    //! \details First promote the existing coordinate error to explicit
    //! axis columns, then evaluate L*c and L*G with outward rounding.
    //! Split each resulting interval coefficient into a point and a
    //! residual radius; the latter is accumulated in the output error.
    //! Thus there is no intermediate bounding box of the old remainder.
    //! Rectangular and singular transformations are supported.
    //! \throws std::overflow_error If a finite enclosure cannot be constructed.
    AffineRemainder linear_image(const Matrix<Bounds>& L) const {
        ARIADNE_PRECONDITION(L.column_size() == dimension());
        ARIADNE_PRECONDITION(L.zero_element().precision() == _precision);
        const Raw zero(0u, _precision);
        SizeType axis_count = 0u;
        for (SizeType i = 0u; i != dimension(); ++i) {
            if (_error[i] != zero) {
                ++axis_count;
            }
        }
        const SizeType count = _checked_sum(axis_count, number_of_generators());
        AffineRemainder result(L.row_size(), _precision);
        result._generators = _matrix(L.row_size(), count, _precision);
        for (SizeType i = 0u; i != L.row_size(); ++i) {
            Bounds centre_image(0u, _precision);
            for (SizeType k = 0u; k != dimension(); ++k) {
                _check_bounds(L[i][k]);
                centre_image += L[i][k] * Bounds(_centre[k]);
            }
            const auto centre_part = _split(centre_image);
            result._centre[i] = centre_part.first;
            Bounds accumulated(centre_part.second);

            // Older compressed errors precede the explicit history.
            SizeType column = 0u;
            for (SizeType k = 0u; k != dimension(); ++k) {
                if (_error[k] != zero) {
                    const auto part = _split(L[i][k] * Bounds(_error[k]));
                    result._generators[i][column++] = part.first;
                    accumulated += Bounds(part.second);
                }
            }
            for (SizeType j = 0u; j != number_of_generators(); ++j) {
                Bounds entry(0u, _precision);
                for (SizeType k = 0u; k != dimension(); ++k) {
                    entry += L[i][k] * Bounds(_generators[k][j]);
                }
                const auto part = _split(entry);
                result._generators[i][axis_count + j] = part.first;
                accumulated += Bounds(part.second);
            }
            _require_finite(accumulated);
            result._error[i] = accumulated.upper_raw();
        }
        return result;
    }

    //! \brief Linear image under a finite point matrix.
    AffineRemainder linear_image(const Matrix<Raw>& L) const {
        ARIADNE_PRECONDITION(L.column_size() == dimension());
        ARIADNE_PRECONDITION(L.zero_element().precision() == _precision);
        Matrix<Bounds> enclosed(L.row_size(), L.column_size(), Bounds(0u, _precision));
        for (SizeType i = 0u; i != L.row_size(); ++i) {
            for (SizeType j = 0u; j != L.column_size(); ++j) {
                _check_point(L[i][j]);
                enclosed[i][j] = Bounds(L[i][j]);
            }
        }
        return linear_image(enclosed);
    }

    //! \brief Enclose the Minkowski sum, concatenating independent columns.
    //! \details No matching of coefficients between the two operands is
    //! assumed, even if they contain identical generator vectors.
    AffineRemainder minkowski_sum(const AffineRemainder& other) const {
        ARIADNE_PRECONDITION(dimension() == other.dimension() && _precision == other._precision);
        const SizeType left_count = number_of_generators();
        const SizeType right_count = other.number_of_generators();
        AffineRemainder result(dimension(), _precision);
        result._generators = _matrix(dimension(), _checked_sum(left_count, right_count), _precision);
        for (SizeType i = 0u; i != dimension(); ++i) {
            const auto part = _split(Bounds(_centre[i]) + Bounds(other._centre[i]));
            result._centre[i] = part.first;
            const Bounds residual = Bounds(_error[i]) + Bounds(other._error[i]) + Bounds(part.second);
            _require_finite(residual);
            result._error[i] = residual.upper_raw();
            for (SizeType j = 0u; j != left_count; ++j) {
                result._generators[i][j] = _generators[i][j];
            }
            for (SizeType j = 0u; j != right_count; ++j) {
                result._generators[i][left_count + j] = other._generators[i][j];
            }
        }
        return result;
    }

    //! \brief Soundly limit the number of explicit generators.
    //! \details Rank columns by the sum of absolute entries excluding one
    //! largest entry (the Girard l1 minus linfinity score). Keep the most
    //! correlated columns; break equal-score ties in favour of newer columns.
    //! Preserve the original order of retained columns. Enclose discarded
    //! columns by their outward-rounded coordinate radii in the residual.
    //! A zero budget gives the axis-box fallback. Ranking is a heuristic;
    //! soundness does not depend on the accuracy of the scores.
    void reduce(SizeType max_generators) {
        const SizeType count = number_of_generators();
        if (count <= max_generators) {
            return;
        }
        std::vector<bool> keep(count, false);
        if (max_generators != 0u) {
            const Raw zero(0u, _precision);
            std::vector<std::pair<Raw, SizeType>> scores;
            scores.reserve(count);
            for (SizeType j = 0u; j != count; ++j) {
                Raw largest(zero);
                Bounds score(zero);
                for (SizeType i = 0u; i != dimension(); ++i) {
                    const Raw value = _generators[i][j];
                    const Raw magnitude = value < zero ? neg(value) : value;
                    // Accumulate all but the largest magnitude directly:
                    // avoid cancellation in sum(abs(g)) - max(abs(g)).
                    if (magnitude > largest) {
                        score += Bounds(largest);
                        largest = magnitude;
                    } else {
                        score += Bounds(magnitude);
                    }
                }
                scores.emplace_back(score.upper_raw(), j);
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
        Matrix<Raw> retained = _matrix(dimension(), max_generators, _precision);
        Vector<Raw> radii(_error);
        for (SizeType i = 0u; i != dimension(); ++i) {
            Bounds radius(_error[i]);
            SizeType column = 0u;
            for (SizeType j = 0u; j != count; ++j) {
                if (keep[j]) {
                    retained[i][column++] = _generators[i][j];
                } else {
                    radius += abs(Bounds(_generators[i][j]));
                }
            }
            _require_finite(radius);
            radii[i] = radius.upper_raw();
        }
        _generators = std::move(retained);
        _error = std::move(radii);
    }

    //! \brief One symbolic propagation R_next encloses L*R+J.
    //! \details J is a newly certified local remainder box. The order
    //! of transformations is retained; no commutation is assumed.
    //! The caller is responsible for a valid linear/residual flow split.
    AffineRemainder propagate(const Matrix<Bounds>& L,
                              const Vector<Bounds>& local,
                              SizeType max_generators) const {
        AffineRemainder result = linear_image(L).minkowski_sum(from_bounds(local));
        result.reduce(max_generators);
        return result;
    }

    //! \brief Reset to the zero remainder, preserving dimension and precision.
    void clear() {
        *this = AffineRemainder(dimension(), _precision);
    }

  private:
    PR _precision;
    Vector<Raw> _centre;
    Matrix<Raw> _generators;
    Vector<Raw> _error;

    //! \brief Reject inconsistent or nonfinite point input.
    void _check_point(const Raw& value) const {
        ARIADNE_PRECONDITION(value.precision() == _precision && is_finite(value));
    }

    //! \brief Reject empty, nonfinite or mixed-precision interval input.
    void _check_bounds(const Bounds& value) const {
        ARIADNE_PRECONDITION(value.precision() == _precision &&
                             is_finite(value.lower_raw()) && is_finite(value.upper_raw()) &&
                             value.lower_raw() <= value.upper_raw());
    }

    //! \brief Fail explicitly rather than publishing an invalid finite enclosure.
    static void _require_finite(const Bounds& value) {
        if (!is_finite(value.lower_raw()) || !is_finite(value.upper_raw()) ||
            value.lower_raw() > value.upper_raw()) {
            throw std::overflow_error("AffineRemainder: nonfinite enclosure");
        }
    }

    //! \brief Split an interval into a finite point and a certified radius.
    //! \details Halve endpoints before summing to avoid overflow in the
    //! midpoint. Clamp the rounded point to the interval and compute
    //! the maximum deviation using outward arithmetic.
    static std::pair<Raw, Raw> _split(const Bounds& value) {
        _require_finite(value);
        const PR precision = value.precision();
        const Raw zero(0u, precision);
        if (value.lower_raw() == value.upper_raw()) {
            return {value.lower_raw(), zero};
        }
        const Bounds two_value(2u, precision);
        const Bounds middle = Bounds(value.lower_raw()) / two_value +
                              Bounds(value.upper_raw()) / two_value;
        _require_finite(middle);
        Raw point = middle.upper_raw();
        if (point < value.lower_raw()) {
            point = value.lower_raw();
        }
        if (point > value.upper_raw()) {
            point = value.upper_raw();
        }
        const Bounds radius = abs(value - Bounds(point));
        _require_finite(radius);
        return {point, radius.upper_raw()};
    }

    //! \brief Guard generator-count arithmetic against overflow.
    static SizeType _checked_sum(SizeType a, SizeType b) {
        if (b > std::numeric_limits<SizeType>::max() - a) {
            throw std::length_error("AffineRemainder: too many generators");
        }
        return a + b;
    }

    //! \brief Construct a zero generator matrix with checked storage size.
    static Matrix<Raw> _matrix(SizeType rows, SizeType columns, PR precision) {
        if (rows != 0u && columns > std::numeric_limits<SizeType>::max() / rows) {
            throw std::length_error("AffineRemainder: generator matrix too large");
        }
        return Matrix<Raw>(rows, columns, Raw(0u, precision));
    }
};

} // namespace Ariadne

#endif // ARIADNE_AFFINE_REMAINDER_HPP
