/***************************************************************************
 *            affine_remainder_submodule.cpp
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

/** @file python/bindings/affine_remainder_submodule.cpp
 *  @brief Python access to validated affine-generator remainders.
 */

#include "geometry/affine_remainder.hpp"
#include "pybind11.hpp"

using namespace Ariadne;

namespace {

//! \brief Export the MP coordinate-box type needed by the remainder API.
//! \details The Interval module currently does not export MP interval
//! classes. Expose coordinate bounds explicitly without registering
//! a second numeric interval type in Geometry.
void export_mp_remainder_box(pybind11::module& module) {
    using BX = FloatMPUpperBox;
    pybind11::class_<BX>(module, "FloatMPUpperBox")
        .def("dimension", &BX::dimension)
        .def("__len__", &BX::dimension)
        .def("coordinate_bounds", [](const BX& box, SizeType index) {
            if (index >= box.dimension()) {
                throw pybind11::index_error();
            }
            return cast_singleton(box[index]);
        }, pybind11::arg("index"),
        "Coordinate enclosure as a multiple-precision bounds scalar.");
}

//! \brief Bind native DP/MP operations without converting point data to double.
//! \details Return independent copies of stored data to prevent Python
//! mutations from bypassing the invariants of the C++ class.
template<class PR>
void export_affine_remainder(pybind11::module& module, const char* name) {
    using R = AffineRemainder<PR>;
    using Raw = typename R::Raw;
    using X = typename R::Bounds;
    using PointVector = Vector<Raw>;
    using PointMatrix = Matrix<Raw>;
    using BoundsMatrix = Matrix<X>;

    pybind11::class_<R>(module, name)
        .def(pybind11::init<SizeType, PR>(), pybind11::arg("dimension"), pybind11::arg("precision"))
        .def(pybind11::init<const R&>())
        .def(pybind11::init<const PointVector&, const PointMatrix&, const PointVector&>(),
             pybind11::arg("centre"), pybind11::arg("generators"), pybind11::arg("error"))
        .def_static("from_bounds", &R::from_bounds, pybind11::arg("bounds"))
        .def_static("from_box", [](const FloatDPExactBox& box, PR precision) {
            return R::from_box(box, precision);
        }, pybind11::arg("box"), pybind11::arg("precision"))
        .def_static("from_box", [](const FloatDPUpperBox& box, PR precision) {
            return R::from_box(box, precision);
        }, pybind11::arg("box"), pybind11::arg("precision"))
        .def_static("from_box", [](const FloatMPUpperBox& box, PR precision) {
            return R::from_box(box, precision);
        }, pybind11::arg("box"), pybind11::arg("precision"))
        .def("dimension", &R::dimension)
        .def("number_of_generators", &R::number_of_generators)
        .def("precision", &R::precision)
        .def("centre", &R::centre, pybind11::return_value_policy::copy)
        .def("generators", &R::generators, pybind11::return_value_policy::copy)
        .def("error", &R::error, pybind11::return_value_policy::copy)
        .def("support", &R::support, pybind11::arg("direction"))
        .def("bounding_box", &R::bounding_box)
        .def("linear_image", [](const R& remainder, const BoundsMatrix& matrix) {
            return remainder.linear_image(matrix);
        }, pybind11::arg("matrix"))
        .def("linear_image", [](const R& remainder, const PointMatrix& matrix) {
            return remainder.linear_image(matrix);
        }, pybind11::arg("matrix"))
        .def("minkowski_sum", &R::minkowski_sum, pybind11::arg("other"))
        .def("reduce", &R::reduce, pybind11::arg("max_generators"))
        .def("propagate", &R::propagate,
             pybind11::arg("matrix"), pybind11::arg("local"), pybind11::arg("max_generators"))
        .def("clear", &R::clear);
}

} // namespace

//! \brief Register remainders after the existing box and algebra types.
void affine_remainder_submodule(pybind11::module& module) {
    export_mp_remainder_box(module);
    export_affine_remainder<DoublePrecision>(module, "FloatDPAffineRemainder");
    export_affine_remainder<MultiplePrecision>(module, "FloatMPAffineRemainder");
}
