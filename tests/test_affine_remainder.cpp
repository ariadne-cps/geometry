/***************************************************************************
 *            tests/test_affine_remainder.cpp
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

/** @file tests/test_affine_remainder.cpp
 *  @brief Analytic tests of certified affine remainders and symbolic propagation.
 */

#include "geometry/affine_remainder.hpp"
#include "ariadne-testing.hpp"

using namespace Ariadne;

namespace {

//! \brief Exact geometric regression tests at DP and MP precision.
class TestAffineRemainder : public Ariadne::Testing::ContextFixture {
  public:
    using ContextFixture::ContextFixture;

    //! \brief Check support, non-centred boxes, independent sums and clearing.
    template<class PR>
    void check_box_and_sum(PR precision) {
        using R = AffineRemainder<PR>;
        using X = typename R::Bounds;
        using Raw = typename R::Raw;
        const Raw zero(0u, precision);
        Vector<X> intervals(2u, X(0u, precision));
        intervals[0u] = X(-2, 4, precision);
        intervals[1u] = X(1, 3, precision);
        const R original = R::from_bounds(intervals);
        ARIADNE_TESTING_EXPECT_EQUAL(original.dimension(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(original.number_of_generators(), 2u);
        ARIADNE_TESTING_PROVE(original.centre()[0u] == Raw(1u, precision));
        ARIADNE_TESTING_PROVE(original.centre()[1u] == Raw(2u, precision));
        Vector<Raw> direction(2u, Raw(1u, precision));
        direction[1u] = Raw(-2, precision);
        ARIADNE_TESTING_PROVE(original.support(direction).raw() == Raw(2u, precision));
        const auto box = original.bounding_box();
        ARIADNE_TESTING_PROVE(box[0u].lower_bound().raw() == Raw(-2, precision));
        ARIADNE_TESTING_PROVE(box[0u].upper_bound().raw() == Raw(4u, precision));
        const R reconstructed = R::from_box(box, precision);
        ARIADNE_TESTING_PROVE(reconstructed.support(direction).raw() == Raw(2u, precision));

        const FloatDPExactBox exact_box({
            FloatDPExactInterval(FloatDP(-2, dp), FloatDP(4u, dp)),
            FloatDPExactInterval(FloatDP(1u, dp), FloatDP(3u, dp))
        });
        const R exact_reconstructed = R::from_box(exact_box, precision);
        ARIADNE_TESTING_PROVE(exact_reconstructed.support(direction).raw() == Raw(2u, precision));

        R sum = original.minkowski_sum(original);
        ARIADNE_TESTING_EXPECT_EQUAL(sum.number_of_generators(), 4u);
        ARIADNE_TESTING_PROVE(sum.support(direction).raw() == Raw(4u, precision));
        sum.reduce(1u);
        ARIADNE_TESTING_EXPECT_EQUAL(sum.number_of_generators(), 1u);
        ARIADNE_TESTING_PROVE(sum.support(direction).raw() == Raw(4u, precision));
        sum.clear();
        ARIADNE_TESTING_EXPECT_EQUAL(sum.dimension(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(sum.number_of_generators(), 0u);
        ARIADNE_TESTING_PROVE(sum.support(direction).raw() == zero);
    }

    //! \brief Repeated rotation and inverse preserve dependencies, unlike boxing.
    template<class PR>
    void check_images(PR precision) {
        using R = AffineRemainder<PR>;
        using X = typename R::Bounds;
        using Raw = typename R::Raw;
        const X zero(0u, precision);
        const X one(1u, precision);
        const X half = one / X(2u, precision);
        const R initial = R::from_bounds(Vector<X>(2u, X(-1, 1, precision)));
        Matrix<X> transform(2u, 2u, one);
        transform[0u][1u] = -one;
        Matrix<X> inverse_transform(2u, 2u, half);
        inverse_transform[1u][0u] = -half;
        const Vector<Raw> diagonal_direction(2u, Raw(1u, precision));
        const R rotated = initial.linear_image(transform);
        ARIADNE_TESTING_PROVE(rotated.support(diagonal_direction).raw() == Raw(2u, precision));
        const R boxed = R::from_box(rotated.bounding_box(), precision);
        ARIADNE_TESTING_PROVE(boxed.support(diagonal_direction).raw() == Raw(4u, precision));

        R symbolic(initial);
        for (unsigned step = 0u; step != 16u; ++step) {
            symbolic = symbolic.linear_image(transform).linear_image(inverse_transform);
        }
        ARIADNE_TESTING_EXPECT_EQUAL(symbolic.number_of_generators(), 2u);
        ARIADNE_TESTING_PROVE(symbolic.support(diagonal_direction).raw() == Raw(2u, precision));

        // Compression is sound but loses the diagonal correlation.
        R reduced(rotated);
        reduced.reduce(0u);
        ARIADNE_TESTING_EXPECT_EQUAL(reduced.number_of_generators(), 0u);
        ARIADNE_TESTING_PROVE(reduced.support(diagonal_direction).raw() == Raw(4u, precision));
        const R after_reduction = reduced.linear_image(inverse_transform);
        ARIADNE_TESTING_EXPECT_EQUAL(after_reduction.number_of_generators(), 2u);
        // L^{-1}[-2,2]^2 is the diamond with vertices (+/-2,0)
        // and (0,+/-2). Its diagonal support equals that of the
        // original square; the loss of correlation is visible on the axes.
        ARIADNE_TESTING_PROVE(after_reduction.support(diagonal_direction).raw() == Raw(2u, precision));
        Vector<Raw> first_axis(2u, Raw(0u, precision));
        first_axis[0u] = Raw(1u, precision);
        Vector<Raw> second_axis(2u, Raw(0u, precision));
        second_axis[1u] = Raw(1u, precision);
        for (const auto& axis : {first_axis, second_axis}) {
            ARIADNE_TESTING_PROVE(initial.support(axis).raw() == Raw(1u, precision));
            ARIADNE_TESTING_PROVE(symbolic.support(axis).raw() == Raw(1u, precision));
            ARIADNE_TESTING_PROVE(after_reduction.support(axis).raw() == Raw(2u, precision));
        }

        Matrix<X> contraction(2u, 2u, zero);
        contraction[0u][0u] = half;
        contraction[1u][1u] = one / X(8u, precision);
        const R contracted = initial.linear_image(contraction);
        const X expected = half + one / X(8u, precision);
        ARIADNE_TESTING_PROVE(contracted.support(diagonal_direction).raw() == expected.upper_raw());

        // Singular image: both rows depend on exactly the same coefficient.
        const Matrix<X> singular(2u, 2u, one);
        Vector<Raw> difference(2u, Raw(1u, precision));
        difference[1u] = Raw(-1, precision);
        ARIADNE_TESTING_PROVE(initial.linear_image(singular).support(difference).raw() == zero.upper_raw());

        // Rectangular image and raw point-matrix overload.
        Matrix<Raw> projection(1u, 2u, Raw(1u, precision));
        const R projected = initial.linear_image(projection);
        ARIADNE_TESTING_EXPECT_EQUAL(projected.dimension(), 1u);
        ARIADNE_TESTING_PROVE(projected.support(Vector<Raw>(1u, Raw(1u, precision))).raw() == Raw(2u, precision));
    }

    //! \brief Check interval coefficient uncertainty, rounding and generator budgets.
    template<class PR>
    void check_propagation(PR precision) {
        using R = AffineRemainder<PR>;
        using X = typename R::Bounds;
        using Raw = typename R::Raw;
        const X zero(0u, precision);
        const X one(1u, precision);
        const Vector<Raw> positive(1u, Raw(1u, precision));
        const Vector<Raw> negative(1u, Raw(-1, precision));
        const R initial = R::from_bounds(Vector<X>(1u, X(-1, 1, precision)));
        const Matrix<X> uncertain(1u, 1u, X(-1, 2, precision));
        const R image = initial.linear_image(uncertain);
        ARIADNE_TESTING_PROVE(image.support(positive).raw() >= Raw(2u, precision));
        ARIADNE_TESTING_PROVE(image.support(negative).raw() >= Raw(2u, precision));

        // This product is not exactly representable at the working precision.
        const X factor = one + X(Raw::eps(precision));
        const R point = R::from_bounds(Vector<X>(1u, factor));
        const R rounded_image = point.linear_image(Matrix<X>(1u, 1u, factor));
        const X reference = factor * factor;
        const auto enclosed = rounded_image.bounding_box();
        ARIADNE_TESTING_PROVE(enclosed[0u].lower_bound().raw() <= reference.lower_raw());
        ARIADNE_TESTING_PROVE(enclosed[0u].upper_bound().raw() >= reference.upper_raw());

        const Matrix<X> stable(1u, 1u, one / X(2u, precision));
        const Vector<X> local(1u, X(-1, 1, precision));
        R tracked(1u, precision);
        X radius(zero);
        for (unsigned step = 0u; step != 12u; ++step) {
            tracked = tracked.propagate(stable, local, 3u);
            radius = radius / X(2u, precision) + one;
            ARIADNE_TESTING_PROVE(tracked.number_of_generators() <= 3u);
            ARIADNE_TESTING_PROVE(tracked.support(positive).raw() == radius.upper_raw());
            ARIADNE_TESTING_PROVE(tracked.support(negative).raw() == radius.upper_raw());
        }
        // Zero budget reproduces the scalar boxed recurrence.
        const R boxed = tracked.propagate(stable, local, 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(boxed.number_of_generators(), 0u);
        ARIADNE_TESTING_PROVE(boxed.support(positive).raw() == (radius / X(2u, precision) + one).upper_raw());

        // Dimension mismatch is rejected, not silently truncated.
        ARIADNE_TESTING_EXPECT_EXCEPTION(tracked.linear_image(Matrix<X>(1u, 2u, zero)));
    }

    //! \brief Enclose exact MP endpoints even when narrowing the precision.
    void test_exact_box_precision_conversion() {
        const MultiplePrecision source_precision(80u);
        const FloatMPBounds one(1u, source_precision);
        const FloatMPBounds divisor(1024u, source_precision);
        FloatMPBounds delta(one);
        for (unsigned step = 0u; step != 6u; ++step) {
            delta = delta / divisor;
        }
        // Both endpoints are strictly between 1 and the next DP float.
        const FloatMP source_lower = (one + delta).lower_raw();
        const FloatMP source_upper = (one + delta + delta).upper_raw();
        const FloatMPExactBox source({
            FloatMPExactInterval(source_lower, source_upper)
        });

        const auto native = AffineRemainder<MultiplePrecision>::from_box(source, source_precision).bounding_box();
        ARIADNE_TESTING_PROVE(native[0u].lower_bound().raw() == source_lower);
        ARIADNE_TESTING_PROVE(native[0u].upper_bound().raw() == source_upper);

        const auto enclosure = AffineRemainder<DoublePrecision>::from_box(source, dp).bounding_box();
        const FloatMP lower(enclosure[0u].lower_bound().raw(), source_precision);
        const FloatMP upper(enclosure[0u].upper_bound().raw(), source_precision);
        ARIADNE_TESTING_PROVE(lower <= source_lower);
        ARIADNE_TESTING_PROVE(upper >= source_upper);
        ARIADNE_TESTING_PROVE(lower < upper);
    }

    void test_double_precision() {
        check_box_and_sum(dp);
        check_images(dp);
        check_propagation(dp);
    }

    void test_multiple_precision() {
        const MultiplePrecision precision(80u);
        check_box_and_sum(precision);
        check_images(precision);
        check_propagation(precision);
    }
};

} // namespace

int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_affine_remainder");
    ARIADNE_TESTING_ADD_TEST(TestAffineRemainder, test_double_precision);
    ARIADNE_TESTING_ADD_TEST(TestAffineRemainder, test_multiple_precision);
    ARIADNE_TESTING_ADD_TEST(TestAffineRemainder, test_exact_box_precision_conversion);
    return ARIADNE_TESTING_RUN_TESTS_WITH_ARGS(argc, argv);
}
