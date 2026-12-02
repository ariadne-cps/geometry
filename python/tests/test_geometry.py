from pyariadne_geometry import *


def test_geometry():
    dp = DoublePrecision()
    x = FloatDP(1, dp)
    box = FloatDPExactBox([(-x, x), (-x, x)])

    assert Box[FloatDP] == FloatDPExactBox
    assert box.dimension() == 2

    left, right = box.split(0)
    assert left.dimension() == 2
    assert right.dimension() == 2

def test_point_without_rendering_base():
    dp = DoublePrecision()
    point = Point[FloatDP]([FloatDP(1, dp), FloatDP(2, dp)])
    assert point.dimension() == 2
    # Kernel must not require or inherit any class from the Drawing layer.
    assert all("Drawable" not in base.__name__ for base in type(point).__mro__)


def test_geometry_tutorial_primitives():
    assert EuclideanSpace(3).dimension() == 3
    pieces = DyadicUnionOfIntervals([
        DyadicInterval(Dyadic(0), Dyadic(1)),
        DyadicInterval(Dyadic(2), Dyadic(3)),
    ])
    mask = DyadicUnionOfIntervals([
        DyadicInterval(Dyadic(exact(0.5)), Dyadic(exact(2.5)))
    ])
    assert pieces.dimension() == 1
    assert pieces.size() == 2
    assert intersection(pieces, mask).size() == 2
    assert join(pieces, mask).size() == 1



def test_affine_remainder_dp_and_mp():
    for precision, prefix in (
        (DoublePrecision(), "FloatDP"),
        (MultiplePrecision(80), "FloatMP"),
    ):
        import pyariadne_geometry as ar

        remainder = getattr(ar, prefix + "AffineRemainder")
        raw = getattr(ar, prefix)
        raw_vector = getattr(ar, prefix + "Vector")
        bounds = getattr(ar, prefix + "Bounds")
        bounds_vector = getattr(ar, prefix + "BoundsVector")
        bounds_matrix = getattr(ar, prefix + "BoundsMatrix")
        raw_matrix = getattr(ar, prefix + "Matrix")

        one = raw(exact(1.0), precision)
        zero = raw(exact(0.0), precision)
        diagonal = raw_vector(2, one)
        axis = raw_vector(2, zero)
        axis[0] = one
        box_vector = bounds_vector(2, bounds(exact(-1.0), exact(1.0), precision))
        initial = remainder.from_bounds(box_vector)
        assert initial.dimension() == 2
        assert initial.number_of_generators() == 2
        assert initial.support(diagonal).raw().get_d() == 2

        source_one = FloatDP(1, DoublePrecision())
        exact_box = FloatDPExactBox([(-source_one, source_one), (-source_one, source_one)])
        exact_remainder = remainder.from_box(exact_box, precision)
        assert exact_remainder.support(diagonal).raw().get_d() == 2

        # A detached centre must not mutate the source remainder.
        centre = initial.centre()
        centre[0] = one
        assert initial.centre()[0].get_d() == 0

        transform = bounds_matrix([[1, -1], [1, 1]], precision)
        inverse_transform = bounds_matrix([[1, 1], [-1, 1]], precision)
        inverse_transform = inverse_transform / bounds(exact(2.0), precision)
        rotated = initial.linear_image(transform)
        assert rotated.support(diagonal).raw().get_d() == 2
        hull = rotated.bounding_box()
        assert hull.dimension() == 2
        coordinates = ar.cast_singleton(hull)
        assert coordinates[0].lower().raw().get_d() == -2
        assert coordinates[0].upper().raw().get_d() == 2
        boxed = remainder.from_box(hull, precision)
        assert boxed.support(diagonal).raw().get_d() == 4

        recovered = rotated.linear_image(inverse_transform)
        assert recovered.support(axis).raw().get_d() == 1
        rotated.reduce(0)
        assert rotated.number_of_generators() == 0
        assert rotated.linear_image(inverse_transform).support(axis).raw().get_d() == 2
        assert initial.minkowski_sum(initial).support(diagonal).raw().get_d() == 4

        identity = raw_matrix(2, 2, precision)
        identity[0, 0] = one
        identity[1, 1] = one
        assert initial.linear_image(identity).support(axis).raw().get_d() == 1
        identity_bounds = bounds_matrix([[1, 0], [0, 1]], precision)
        propagated = initial.propagate(identity_bounds, box_vector, 2)
        assert propagated.number_of_generators() == 2
        assert propagated.support(diagonal).raw().get_d() == 4
        propagated.clear()
        assert propagated.dimension() == 2
        assert propagated.number_of_generators() == 0
        assert propagated.support(diagonal).raw().get_d() == 0
