/***************************************************************************
 *            test_box.cpp
 *
 *  Copyright  2005-20  Alberto Casagrande, Pieter Collins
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
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with Ariadne Geometry. If not, see <https://www.gnu.org/licenses/>.
 */

#include <memory>
#include <sstream>

#include "geometry/box.hpp"
#include "geometry/geometry.hpp"
#include "numeric/module.hpp"

#include "ariadne-testing.hpp"

using namespace Ariadne;
using std::cout;
using std::endl;

template<class I>
Box<I> make_box(InitializerList<Interval<RawFloatDP>> lst) {
    return Box<I>(Vector<I>(lst));
}

template<class B>
inline auto possibly_not(B b) -> decltype(possibly(not b)) { return possibly(not b); }
template<class B>
inline auto definitely_not(B b) -> decltype(definitely(not b)) { return definitely(not b); }

template<class BX>
class TestBoxType : public Ariadne::Testing::ContextFixture {
    typedef typename BX::IntervalType I;
    typedef typename I::LowerBoundType L;
    typedef typename I::UpperBoundType U;
    typedef typename I::MidpointType X;
    typedef I IntervalType;
    typedef Point<X> PointType;
    typedef BX BoxType;

  public:
    using ContextFixture::ContextFixture;

    void test_vertices() {
        // Zero dimensions have no vertices; one dimension exercises the base
        // case, while two and three dimensions exercise both recursion orders.
        BoxType zero_dimensional(0u);
        ARIADNE_TESTING_EXPECT_EQUAL(zero_dimensional.vertices().size(), 0u);

        BoxType segment({
            {-1.0_x, 2.0_x}
        });
        auto segment_vertices = segment.vertices();
        ARIADNE_TESTING_EXPECT_EQUAL(segment_vertices.size(), 2u);
        ARIADNE_TESTING_PROVE(segment_vertices[0] == PointType({-1.0_x}, dp));
        ARIADNE_TESTING_PROVE(segment_vertices[1] == PointType({2.0_x}, dp));

        BoxType rectangle({
            {-1.0_x, 2.0_x},
            { 3.0_x, 5.0_x}
        });
        auto rectangle_vertices = rectangle.vertices();
        ARIADNE_TESTING_EXPECT_EQUAL(rectangle_vertices.size(), 4u);
        ARIADNE_TESTING_PROVE(rectangle_vertices[0] == PointType({-1.0_x, 3.0_x}, dp));
        ARIADNE_TESTING_PROVE(rectangle_vertices[1] == PointType({-1.0_x, 5.0_x}, dp));
        ARIADNE_TESTING_PROVE(rectangle_vertices[2] == PointType({2.0_x, 5.0_x}, dp));
        ARIADNE_TESTING_PROVE(rectangle_vertices[3] == PointType({2.0_x, 3.0_x}, dp));

        BoxType cube({
            {0.0_x, 1.0_x},
            {2.0_x, 3.0_x},
            {4.0_x, 5.0_x}
        });
        auto cube_vertices = cube.vertices();
        ARIADNE_TESTING_EXPECT_EQUAL(cube_vertices.size(), 8u);
        ARIADNE_TESTING_PROVE(cube_vertices[0] == PointType({0.0_x, 2.0_x, 4.0_x}, dp));
        ARIADNE_TESTING_PROVE(cube_vertices[1] == PointType({0.0_x, 2.0_x, 5.0_x}, dp));
        ARIADNE_TESTING_PROVE(cube_vertices[2] == PointType({0.0_x, 3.0_x, 5.0_x}, dp));
        ARIADNE_TESTING_PROVE(cube_vertices[3] == PointType({0.0_x, 3.0_x, 4.0_x}, dp));
        ARIADNE_TESTING_PROVE(cube_vertices[4] == PointType({1.0_x, 3.0_x, 4.0_x}, dp));
        ARIADNE_TESTING_PROVE(cube_vertices[5] == PointType({1.0_x, 3.0_x, 5.0_x}, dp));
        ARIADNE_TESTING_PROVE(cube_vertices[6] == PointType({1.0_x, 2.0_x, 5.0_x}, dp));
        ARIADNE_TESTING_PROVE(cube_vertices[7] == PointType({1.0_x, 2.0_x, 4.0_x}, dp));
    }

    void test_geometric_predicates() {
        PointType s1({1.0_x, 1.0_x}, dp);
        PointType s2({1.5_x, 1.5_x}, dp);
        PointType s3({1.375_x, 1.375_x}, dp);
        PointType s4({2.0_x, 2.0_x}, dp);
        PointType s5({0.75_x, 0.125_x}, dp);

        [[maybe_unused]] BoxType r0(2);
        [[maybe_unused]] BoxType r1({
            {0.0_x, 1.0_x},
            {0.0_x, 1.0_x}
        });
        [[maybe_unused]] BoxType r2({
            {  -0.5_x, 1.5_x},
            {-0.375_x, 0.5_x}
        });
        [[maybe_unused]] BoxType r3({
            {-0.25_x, 0.625_x},
            {0.375_x,   1.5_x}
        });
        [[maybe_unused]] BoxType r4({
            {0.5625_x, 1.125_x},
            {0.4375_x, 1.375_x}
        });
        [[maybe_unused]] BoxType r5({
            {   0.0_x, 1.1875_x},
            {0.4375_x,    1.0_x}
        });
        [[maybe_unused]] BoxType r6({
            {0.0_x, 1.0_x},
            {0.0_x, 0.5_x}
        });

        ARIADNE_TESTING_EXPECT_EQUAL(r2.volume(), 1.75_x);
        ARIADNE_TESTING_EXPECT_EQUAL(r2.semiperimeter(), 2.875_x);

        ARIADNE_TESTING_EXPECT_EQUAL(r2.widths()[0], 2.0_x);
        ARIADNE_TESTING_EXPECT_EQUAL(r2.widths()[1], 0.875_x);
        ARIADNE_TESTING_EXPECT_EQUAL(r2.radii()[0], 1.0_x);
        ARIADNE_TESTING_EXPECT_EQUAL(r2.radii()[1], 0.4375_x);

        ARIADNE_TESTING_EXPECT_EQUAL(r2.measure(), 1.75_x);

        ARIADNE_TESTING_PROVE(r2.midpoint() == PointType({0.5_x, 0.0625_x}, dp));

        ARIADNE_TESTING_PROVE(decide(!disjoint(r1, r1)));
        ARIADNE_TESTING_PROVE(definitely(subset(r1, r1)));

        ARIADNE_TESTING_PROVE(definitely(contains(r1, s1)));
        ARIADNE_TESTING_PROVE(decide(!contains(r1, s3)));
        ARIADNE_TESTING_PROVE(decide(contains(r1, s5)));
        // ARIADNE_TESTING_PROVE(!subset_of_interior(r1,r1));
        // ARIADNE_TESTING_PROVE(subset_of_open_cover(r1,cover1));
        // ARIADNE_TESTING_PROVE(!subset_of_open_cover(r1,cover2));

        ARIADNE_TESTING_EXPECT_NO_THROW(r4 = intersection(r1, r2));
        ARIADNE_TESTING_PROVE(r4 == r6);

        ARIADNE_TESTING_EXPECT_NO_THROW(r1[1] = IntervalType(0.0_x, 0.5_x));
        ARIADNE_TESTING_PROVE(r1 == r6);

        ARIADNE_TESTING_PROVE(definitely(intersect(BoxType{
                                                       {0.0_x, 1.0_x},
                                                       {1.0_x, 2.0_x}
        },
                                                   BoxType{{1.0_x, 2.0_x}, {1.5_x, 2.5_x}})));
        ARIADNE_TESTING_PROVE(definitely_not(intersect(BoxType{
                                                           {0.0_x, 1.0_x},
                                                           {1.0_x, 2.0_x}
        },
                                                       BoxType{{1.5_x, 2.0_x}, {1.5_x, 2.5_x}})));

        ARIADNE_TESTING_PROVE(definitely(disjoint(BoxType{
                                                      {0.0_x, 1.0_x},
                                                      {1.0_x, 2.0_x}
        },
                                                  BoxType{{1.5_x, 2.0_x}, {1.5_x, 2.5_x}})));
        ARIADNE_TESTING_PROVE(definitely_not(disjoint(BoxType{
                                                          {0.0_x, 1.0_x},
                                                          {1.0_x, 2.0_x}
        },
                                                      BoxType{{1.0_x, 2.0_x}, {1.5_x, 2.5_x}})));

        ARIADNE_TESTING_PROVE(definitely(subset(BoxType{
                                                    {0.5_x, 1.25_x},
                                                    {1.5_x,  2.0_x}
        },
                                                BoxType{{0.0_x, 1.25_x}, {1.0_x, 2.5_x}})));
        ARIADNE_TESTING_PROVE(definitely_not(subset(BoxType{
                                                        {0.5_x, 1.5_x},
                                                        {1.5_x, 2.0_x}
        },
                                                    BoxType{{0.0_x, 1.0_x}, {1.0_x, 2.5_x}})));

        ARIADNE_TESTING_PROVE(definitely(superset(BoxType{
                                                      {0.0_x, 1.25_x},
                                                      {1.0_x,  2.5_x}
        },
                                                  BoxType{{0.5_x, 1.25_x}, {1.5_x, 2.0_x}})));
        ARIADNE_TESTING_PROVE(definitely_not(superset(BoxType{
                                                          {0.0_x, 1.0_x},
                                                          {1.0_x, 2.5_x}
        },
                                                      BoxType{{0.5_x, 1.5_x}, {1.5_x, 2.0_x}})));

        ARIADNE_TESTING_PROVE(definitely(covers(BoxType{
                                                    {0.0_x, 1.5_x},
                                                    {1.0_x, 2.5_x}
        },
                                                BoxType{{0.5_x, 1.0_x}, {1.5_x, 2.0_x}})));
        ARIADNE_TESTING_PROVE(possibly_not(covers(BoxType{
                                                      {0.0_x, 1.25_x},
                                                      {1.0_x,  2.5_x}
        },
                                                  BoxType{{0.5_x, 1.25_x}, {1.5_x, 2.0_x}})));

        ARIADNE_TESTING_PROVE(definitely(overlap(BoxType{
                                                     {0.0_x, 1.0_x},
                                                     {1.0_x, 2.0_x}
        },
                                                 BoxType{{0.5_x, 1.5_x}, {1.5_x, 2.5_x}})));
        ARIADNE_TESTING_PROVE(possibly_not(overlap(BoxType{
                                                       {0.0_x, 1.0_x},
                                                       {1.0_x, 2.0_x}
        },
                                                   BoxType{{1.0_x, 2.0_x}, {1.5_x, 2.5_x}})));

        ARIADNE_TESTING_PROVE(definitely(inside(BoxType{
                                                    {0.5_x, 1.0_x},
                                                    {1.5_x, 2.0_x}
        },
                                                BoxType{{0.0_x, 1.5_x}, {1.0_x, 2.5_x}})));
        ARIADNE_TESTING_PROVE(possibly_not(inside(BoxType{
                                                      {0.5_x, 1.25_x},
                                                      {1.5_x,  2.0_x}
        },
                                                  BoxType{{0.0_x, 1.25_x}, {1.0_x, 2.5_x}})));

        ARIADNE_TESTING_PROVE(definitely(separated(BoxType{
                                                       {0.0_x, 1.0_x},
                                                       {1.0_x, 2.0_x}
        },
                                                   BoxType{{1.5_x, 2.5_x}, {1.5_x, 2.5_x}})));
        ARIADNE_TESTING_PROVE(possibly_not(separated(BoxType{
                                                         {0.0_x, 1.0_x},
                                                         {1.0_x, 2.0_x}
        },
                                                     BoxType{{1.0_x, 2.0_x}, {1.5_x, 2.5_x}})));
    }
};

class TestBox : public Ariadne::Testing::ContextFixture {
  public:
    using ContextFixture::ContextFixture;

    //! \brief Exercise all exported exact-box split overloads at native DP and MP precision.
    void test_native_exact_box_split() {
        const auto check = [this]<class F>(F raw_zero) {
            using Axis = Interval<F>;
            using NativeBox = Box<Axis>;
            const auto pr = raw_zero.precision();
            const NativeBox original{Axis(-1, 1, pr), Axis(1, 5, pr)};
            const NativeBox lower{Axis(-1, 0, pr), Axis(1, 5, pr)};
            const NativeBox middle{Axis(-0.5_x, 0.5_x, pr), Axis(1, 5, pr)};
            const NativeBox upper{Axis(0, 1, pr), Axis(1, 5, pr)};
            const NativeBox wide_lower{Axis(-1, 1, pr), Axis(1, 3, pr)};
            const NativeBox wide_upper{Axis(-1, 1, pr), Axis(3, 5, pr)};
            ARIADNE_TESTING_PROVE(same(original.split(0u, SplitPart::LOWER), lower));
            ARIADNE_TESTING_PROVE(same(original.split(0u, SplitPart::MIDDLE), middle));
            ARIADNE_TESTING_PROVE(same(original.split(0u, SplitPart::UPPER), upper));
            const auto halves = original.split(0u);
            ARIADNE_TESTING_PROVE(same(halves.first, lower));
            ARIADNE_TESTING_PROVE(same(halves.second, upper));
            ARIADNE_TESTING_PROVE(same(original.split(SplitPart::UPPER), wide_upper));
            const auto automatic = original.split();
            ARIADNE_TESTING_PROVE(same(automatic.first, wide_lower));
            ARIADNE_TESTING_PROVE(same(automatic.second, wide_upper));
            ARIADNE_TESTING_PROVE(same(split(original, 0u, SplitPart::MIDDLE), middle));
            ARIADNE_TESTING_PROVE(same(split(original, 0u).second, upper));
            ARIADNE_TESTING_PROVE(same(split(original, SplitPart::LOWER), wide_lower));
            ARIADNE_TESTING_PROVE(same(split(original).second, wide_upper));
            for (SizeType i = 0u; i != original.dimension(); ++i) {
                ARIADNE_TESTING_PROVE(automatic.first[i].lower_bound().precision() == pr);
                ARIADNE_TESTING_PROVE(automatic.second[i].upper_bound().precision() == pr);
            }
            ARIADNE_TESTING_PROVE(same(original, NativeBox{Axis(-1, 1, pr), Axis(1, 5, pr)}));
            ARIADNE_TESTING_EXPECT_EXCEPTION(original.split(2u, SplitPart::LOWER));
            ARIADNE_TESTING_EXPECT_EXCEPTION(original.split(2u));
            const NativeBox singleton(1u, Axis(2, 2, pr));
            ARIADNE_TESTING_PROVE(same(singleton.split(0u, SplitPart::MIDDLE), singleton));
            const auto singleton_halves = singleton.split(0u);
            ARIADNE_TESTING_PROVE(same(singleton_halves.first, singleton));
            ARIADNE_TESTING_PROVE(same(singleton_halves.second, singleton));

            if constexpr (Same<F, FloatMP>) {
                // All endpoints differ below the DP spacing at one. They
                // remain exactly representable at either tested MP precision.
                const F one(1u, pr);
                const F step = shft(one, -100);
                const F q1 = add(near, one, step);
                const F q2 = add(near, one, shft(step, 1));
                const F q3 = add(near, one, mul(near, F(3u, pr), step));
                const F q4 = add(near, one, shft(step, 2));
                const NativeBox narrow(1u, Axis(one, q4));
                const auto narrow_halves = narrow.split(0u);
                ARIADNE_TESTING_PROVE(same(narrow_halves.first, NativeBox(1u, Axis(one, q2))));
                ARIADNE_TESTING_PROVE(same(narrow_halves.second, NativeBox(1u, Axis(q2, q4))));
                ARIADNE_TESTING_PROVE(same(narrow.split(0u, SplitPart::MIDDLE), NativeBox(1u, Axis(q1, q3))));
                ARIADNE_TESTING_PROVE(narrow_halves.first[0u].upper_bound().precision() == pr);
                ARIADNE_TESTING_PROVE(narrow_halves.second[0u].lower_bound().precision() == pr);
                ARIADNE_TESTING_PROVE(narrow_halves.first[0u].upper_bound() > one);
            }
        };
        check(FloatDP(0u, dp));
        check(FloatMP(0u, MultiplePrecision(128u)));
        check(FloatMP(0u, MultiplePrecision(256u)));
    }


    Void test_box_parsing() {
        // A single interval reaches end-of-input directly after the first box
        // component, whereas multiple intervals exercise the 'x' separator.
        ExactBoxType segment = make_box(String("[0,1]"));
        ARIADNE_TESTING_PROVE(same(segment, ExactBoxType({
                                                {0.0_x, 1.0_x}
        })));

        ExactBoxType rectangle = make_box(String("[-1,2]x[3,4]"));
        ARIADNE_TESTING_PROVE(same(rectangle, ExactBoxType({
                                                  {-1.0_x, 2.0_x},
                                                  { 3.0_x, 4.0_x}
        })));

        // The parser accepts whitespace surrounding the product separator.
        ExactBoxType spaced = make_box(String("[0,1] x [2,3]"));
        ARIADNE_TESTING_PROVE(same(spaced, ExactBoxType({
                                               {0.0_x, 1.0_x},
                                               {2.0_x, 3.0_x}
        })));
    }

    Void test_box_construction_and_widening() {
        const ExactBoxType box{
            {0.0_x, 2.0_x},
            {1.0_x, 5.0_x}
        };
        const Vector<ExactIntervalType> components{box[0], box[1]};
        ARIADNE_TESTING_PROVE(same(ExactBoxType(components), box));
        ARIADNE_TESTING_PROVE(same(ExactBoxType::unit_box(2u), ExactBoxType({
                                                                   {-1.0_x, 1.0_x},
                                                                   {-1.0_x, 1.0_x}
        })));
        ARIADNE_TESTING_EXPECT_EQUAL(ExactBoxType::unit_box(0u).dimension(), 0u);
        ARIADNE_TESTING_PROVE(midpoint(box) == Point<FloatDP>({1.0_x, 3.0_x}, dp));

        const ApproximateBoxType approximate(box);
        ARIADNE_TESTING_PROVE(same(cast_exact_box(approximate), box));
        ARIADNE_TESTING_EXPECT_EQUAL(cast_exact_box(ApproximateBoxType(0u)).dimension(), 0u);
        const Vector<FloatDPBounds> bounds({
                                               {0.0_x, 2.0_x},
                                               {1.0_x, 5.0_x}
        },
                                           dp);
        ARIADNE_TESTING_PROVE(same(cast_exact_box(bounds), box));
        ARIADNE_TESTING_EXPECT_EQUAL(cast_exact_box(Vector<FloatDPBounds>(0u, dp)).dimension(), 0u);

        const UpperBoxType upper(box);
        const auto expanded = widen(upper, ValidatedUpperNumber(1));
        ARIADNE_TESTING_PROVE(same(expanded, UpperBoxType({
                                                 {-1.0_x, 3.0_x},
                                                 { 0.0_x, 6.0_x}
        })));
        // Default widening includes each original endpoint, even when rounding
        // absorbs the tiny increment at a nonzero endpoint.
        const auto rounded_box = widen(upper);
        ARIADNE_TESTING_EXPECT_EQUAL(rounded_box.dimension(), box.dimension());
        ARIADNE_TESTING_PROVE(definitely(subset(box, cast_exact_box(rounded_box))));
        ARIADNE_TESTING_PROVE(rounded_box[0].lower_bound().raw() < FloatDP(0, dp));
        ARIADNE_TESTING_EXPECT_EQUAL(widen(UpperBoxType(0u)).dimension(), 0u);
    }

    Void test_box_metrics_and_products() {
        const ExactBoxType box{
            {0.0_x, 2.0_x},
            {1.0_x, 5.0_x}
        };
        ARIADNE_TESTING_PROVE(box.centre() == Point<FloatDPBounds>({1.0_x, 3.0_x}, dp));
        ARIADNE_TESTING_PROVE(box.upper_bounds() == Point<FloatDP>({2.0_x, 5.0_x}, dp));
        ARIADNE_TESTING_EXPECT_EQUAL(box.radius().lower().raw(), FloatDP(2, dp));
        ARIADNE_TESTING_EXPECT_EQUAL(box.radius().upper().raw(), FloatDP(2, dp));
        const ExactBoxType wide_first{
            {-2.0_x, 2.0_x},
            { 1.0_x, 3.0_x}
        };
        // Automatic splitting uses the first widest coordinate, including ties.
        ARIADNE_TESTING_PROVE(same(wide_first.split().first, ExactBoxType({
                                                                 {-2.0_x, 0.0_x},
                                                                 { 1.0_x, 3.0_x}
        })));
        const ExactBoxType tied{
            {0.0_x, 2.0_x},
            {3.0_x, 5.0_x}
        };
        ARIADNE_TESTING_PROVE(same(tied.split(SplitPart::UPPER), ExactBoxType({
                                                                     {1.0_x, 2.0_x},
                                                                     {3.0_x, 5.0_x}
        })));
        ARIADNE_TESTING_EXPECT_EQUAL(wide_first.radius().upper().raw(), FloatDP(2, dp));
        ARIADNE_TESTING_EXPECT_EQUAL((ExactBoxType{
                                          {0.0_x, 2.0_x}
        })
                                         .radius()
                                         .upper()
                                         .raw(),
                                     FloatDP(1, dp));

        const ExactBoxType empty(0u);
        const ExactIntervalType segment(-1.0_x, 1.0_x);
        // Products must preserve all components in operand order; zero-dimensional
        // operands are identities on either side.
        ARIADNE_TESTING_PROVE(same(product(box, wide_first), ExactBoxType({
                                                                 { 0.0_x, 2.0_x},
                                                                 { 1.0_x, 5.0_x},
                                                                 {-2.0_x, 2.0_x},
                                                                 { 1.0_x, 3.0_x}
        })));
        ARIADNE_TESTING_PROVE(same(product(box, empty), box));
        ARIADNE_TESTING_PROVE(same(product(empty, box), box));
        ARIADNE_TESTING_PROVE(same(product(empty, empty), empty));
        ARIADNE_TESTING_PROVE(same(product(box, segment), ExactBoxType({
                                                              { 0.0_x, 2.0_x},
                                                              { 1.0_x, 5.0_x},
                                                              {-1.0_x, 1.0_x}
        })));
        ARIADNE_TESTING_PROVE(same(product(empty, segment), ExactBoxType({
                                                                {-1.0_x, 1.0_x}
        })));
    }

    Void test_box_operations() {
        ExactBoxType box{
            {0.0_x, 2.0_x},
            {1.0_x, 5.0_x}
        };
        ExactBoxType other{
            {-1.0_x, 1.0_x},
            { 2.0_x, 3.0_x}
        };
        ExactBoxType empty(0u);
        ARIADNE_TESTING_PROVE(!(box == empty));
        ARIADNE_TESTING_PROVE(!same(box, empty));
        ARIADNE_TESTING_PROVE(!same(box, other));
        ARIADNE_TESTING_PROVE(same(box, box));
        ARIADNE_TESTING_PROVE(same(hull(box, other), ExactBoxType({
                                                         {-1.0_x, 2.0_x},
                                                         { 1.0_x, 5.0_x}
        })));
        ARIADNE_TESTING_PROVE(same(hull(empty, empty), empty));
        ARIADNE_TESTING_PROVE(same(remove(box, 0u), ExactBoxType({
                                                        {1.0_x, 5.0_x}
        })));
        ARIADNE_TESTING_PROVE(same(remove(box, 1u), ExactBoxType({
                                                        {0.0_x, 2.0_x}
        })));
        ARIADNE_TESTING_PROVE(same(project(box, Array<SizeType>{
                                                    1u, 0u
        }),
                                   ExactBoxType({{1.0_x, 5.0_x}, {0.0_x, 2.0_x}})));
        ARIADNE_TESTING_PROVE(same(project(box, Array<SizeType>{}), empty));
        const ExactBoxType& const_box = box;
        ARIADNE_TESTING_PROVE(same(const_box[range(0u, 1u)], ExactBoxType({
                                                                 {0.0_x, 2.0_x}
        })));
        ExactIntervalType ivl(-1.0_x, 1.0_x);
        ARIADNE_TESTING_EXPECT_EQUAL(product(box, other, empty).dimension(), 4u);
        ARIADNE_TESTING_EXPECT_EQUAL(product(empty, empty, box).dimension(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(product(ivl, box).dimension(), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(product(ivl, empty).dimension(), 1u);
        ARIADNE_TESTING_PROVE(same(box.split(0u, SplitPart::LOWER), ExactBoxType({
                                                                        {0.0_x, 1.0_x},
                                                                        {1.0_x, 5.0_x}
        })));
        ARIADNE_TESTING_PROVE(same(box.split(SplitPart::UPPER), ExactBoxType({
                                                                    {0.0_x, 2.0_x},
                                                                    {3.0_x, 5.0_x}
        })));
        ARIADNE_TESTING_PROVE(same(split(box, 0u, SplitPart::MIDDLE), ExactBoxType({
                                                                          {0.5_x, 1.5_x},
                                                                          {1.0_x, 5.0_x}
        })));
        ARIADNE_TESTING_PROVE(same(split(box, 0u, SplitPart::LOWER), box.split(0u).first));
        ARIADNE_TESTING_PROVE(same(split(box, 0u, SplitPart::UPPER), box.split(0u).second));
        ARIADNE_TESTING_PROVE(same(split(box).first, box.split().first));
        ARIADNE_TESTING_PROVE(same(split(box, SplitPart::LOWER), box.split().first));
        ARIADNE_TESTING_EXPECT_EQUAL(irmax(ExactBoxType{
                                         {0.0_x, 0.0_x},
                                         {0.0_x, 1.0_x}
        }),
                                     1u);
        ARIADNE_TESTING_PROVE(!definitely(box.is_empty()));
        ARIADNE_TESTING_PROVE(definitely(ExactBoxType(2u).is_empty()));
        ARIADNE_TESTING_PROVE(definitely(box.is_bounded()));
        ARIADNE_TESTING_PROVE(!definitely(ExactBoxType::upper_orthant(2u).is_bounded()));
        ARIADNE_TESTING_EXPECT_EQUAL(box.widths()[1].upper().raw(), FloatDP(4, dp));
        ARIADNE_TESTING_EXPECT_EQUAL(box.radii()[1].upper().raw(), FloatDP(2, dp));
        ARIADNE_TESTING_EXPECT_EQUAL(box.semiperimeter().upper().raw(), FloatDP(6, dp));
        ARIADNE_TESTING_EXPECT_EQUAL(box.volume().upper().raw(), FloatDP(8, dp));
        ARIADNE_TESTING_EXPECT_EQUAL(box.volume().lower().raw(), FloatDP(8, dp));
        ARIADNE_TESTING_PROVE(!definitely(box.disjoint(other)));
        ARIADNE_TESTING_PROVE(definitely(box.intersects(other)));
        ARIADNE_TESTING_PROVE(definitely(box.superset(box)));
        ARIADNE_TESTING_PROVE(definitely(box.subset(box)));
        ARIADNE_TESTING_PROVE(!definitely(box.covers(box)));
        ARIADNE_TESTING_PROVE(definitely(box.overlaps(other)));
        ARIADNE_TESTING_PROVE(!definitely(box.inside(other)));
        ARIADNE_TESTING_PROVE(!definitely(box.separated(other)));
        DoubleInput input(1.25);
        ARIADNE_TESTING_EXPECT_EQUAL(static_cast<double>(input), 1.25);
        ApproximateBoxType approximate(box);
        auto expanded = widen(approximate, FloatDPApproximation(1, dp));
        ARIADNE_TESTING_EXPECT_EQUAL(expanded[0].lower_bound().raw(), FloatDP(-1, dp));
        ARIADNE_TESTING_EXPECT_EQUAL(widen(ApproximateBoxType(0u), FloatDPApproximation(1, dp)).dimension(), 0u);
        ARIADNE_TESTING_PROVE(definitely(subset(box, cast_exact_box(widen(box, FloatDP(1, dp))))));
        UpperBoxType upper(box);
        ARIADNE_TESTING_PROVE(definitely(subset(box, widen_domain(upper))));
        ARIADNE_TESTING_EXPECT_EQUAL(widen_domain(UpperBoxType(0u)).dimension(), 0u);
        LowerBoxType lower(box);
        auto contracted = narrow(lower, FloatDPUpperBound(0.25_x, dp));
        ARIADNE_TESTING_EXPECT_EQUAL(contracted[0].lower_bound().raw(), FloatDP(0.25_x, dp));
        ARIADNE_TESTING_EXPECT_EQUAL(contracted[0].upper_bound().raw(), FloatDP(1.75_x, dp));
        ARIADNE_TESTING_PROVE(narrow(lower)[0].lower_bound().raw() >= FloatDP(0, dp));
        ARIADNE_TESTING_EXPECT_EQUAL(narrow(LowerBoxType(0u)).dimension(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(narrow(LowerBoxType(0u), FloatDPUpperBound(1, dp)).dimension(), 0u);

        ARIADNE_TESTING_PROVE(!same(upper, UpperBoxType(0u)));
        UpperBoxType wide_upper{
            {0.0_x, 1.0_x},
            {0.0_x, 2.0_x}
        };
        ARIADNE_TESTING_EXPECT_EQUAL(wide_upper.split().first[1].upper_bound().raw(), FloatDP(1, dp));
        ARIADNE_TESTING_EXPECT_EXCEPTION(box.split(2u, SplitPart::LOWER));
        ARIADNE_TESTING_EXPECT_EXCEPTION(box.split(2u));
        ARIADNE_TESTING_EXPECT_EXCEPTION(upper.split(2u));
        ARIADNE_TESTING_EXPECT_EXCEPTION(empty.radius());
        ARIADNE_TESTING_EXPECT_EXCEPTION(empty.widths());
        ARIADNE_TESTING_EXPECT_EXCEPTION(empty.radii());
        ARIADNE_TESTING_EXPECT_EXCEPTION(empty.semiperimeter());
        ARIADNE_TESTING_EXPECT_EXCEPTION(empty.measure());
        ARIADNE_TESTING_EXPECT_EXCEPTION(hull(box, empty));
        ExactBoxSetType exact_set(box);
        ApproximateBoxSetType approximate_set(approximate);
        RealBoxSet real_set(RealBox{
            {0, 2},
            {1, 5}
        });
        std::unique_ptr<ExactBoxSetType> exact_copy(exact_set.clone());
        std::unique_ptr<ApproximateBoxSetType> approximate_copy(approximate_set.clone());
        std::unique_ptr<RealBoxSet> real_copy(real_set.clone());
        ARIADNE_TESTING_EXPECT_EQUAL(exact_copy->dimension(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(approximate_copy->dimension(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(real_copy->dimension(), 2u);
        ARIADNE_TESTING_PROVE(definitely(exact_set.overlaps(other), Effort(1)));
        ARIADNE_TESTING_PROVE(definitely(exact_set.inside(ExactBoxType{
                                             {-1.0_x, 3.0_x},
                                             { 0.0_x, 6.0_x}
        }),
                                         Effort(1)));
        ARIADNE_TESTING_PROVE(definitely(real_set.overlaps(other), Effort(1)));
        ARIADNE_TESTING_PROVE(definitely(real_set.covers(ExactBoxType{
                                             {0.5_x, 1.5_x},
                                             {2.0_x, 3.0_x}
        }),
                                         Effort(1)));
        ARIADNE_TESTING_PROVE(definitely(real_set.separated(ExactBoxType{
                                             {5.0_x, 6.0_x},
                                             {5.0_x, 6.0_x}
        }),
                                         Effort(1)));
        ARIADNE_TESTING_PROVE(definitely(real_set.inside(ExactBoxType{
                                             {-1.0_x, 3.0_x},
                                             { 0.0_x, 6.0_x}
        }),
                                         Effort(1)));
        ARIADNE_TESTING_PROVE(definitely(subset(box, cast_exact_box(real_set.bounding_box()))));
        std::ostringstream repr;
        exact_set._write(repr);
        approximate_set._write(repr);
        real_set._write(repr);
        ARIADNE_TESTING_PROVE(!repr.str().empty());
    }
};

int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_box");
    ARIADNE_TESTING_ADD_TEST(TestBox, test_box_construction_and_widening);
    ARIADNE_TESTING_ADD_TEST(TestBox, test_box_metrics_and_products);
    ARIADNE_TESTING_ADD_TEST(TestBox, test_box_operations);
    ARIADNE_TESTING_ADD_TEST(TestBox, test_native_exact_box_split);
    ARIADNE_TESTING_ADD_TEST(TestBox, test_box_parsing);
    ARIADNE_TESTING_ADD_TEST(TestBoxType<FloatDPExactBox>, test_geometric_predicates);
    ARIADNE_TESTING_ADD_TEST(TestBoxType<FloatDPExactBox>, test_vertices);
    return ARIADNE_TESTING_RUN_TESTS_WITH_ARGS(argc, argv);
}
