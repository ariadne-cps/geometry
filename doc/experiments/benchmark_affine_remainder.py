#!/usr/bin/env python3
"""Compare symbolic propagation with a boxed fallback using native bindings.

Run against a Release build or installed pyariadne_geometry.
Timing includes Python dispatch and allocation; no external dependencies.
The same initial remainder, matrices, local errors and number of steps
are used for all budgets. Measure full propagation, not only support.
"""

import argparse
import statistics
import time

import pyariadne_geometry as ar


def run_case(precision, prefix, steps, samples):
    raw = getattr(ar, prefix)
    vector = getattr(ar, prefix + "Vector")
    bounds = getattr(ar, prefix + "Bounds")
    bounds_vector = getattr(ar, prefix + "BoundsVector")
    matrix = getattr(ar, prefix + "BoundsMatrix")
    remainder = getattr(ar, prefix + "AffineRemainder")

    def interval_radius(radius):
        return bounds(ar.exact(-radius), ar.exact(radius), precision)

    # Exact dyadic stable nonnormal map and its transpose, alternating
    # to exercise chronological products without assuming commutativity.
    # Both have infinity norm 7/8 or less; boxed growth remains bounded.
    left = matrix(2, 2, precision)
    right = matrix(2, 2, precision)
    for i, j, value in [(0, 0, .5), (0, 1, -.375), (1, 0, .125), (1, 1, .5)]:
        entry = bounds(ar.exact(value), precision)
        left[i, j] = entry
        right[j, i] = entry
    matrices = (left, right)
    local = bounds_vector(2, interval_radius(1 / 64))
    initial = remainder.from_bounds(bounds_vector(2, interval_radius(1)))
    one = raw(ar.exact(1.0), precision)
    minus_one = raw(ar.exact(-1.0), precision)
    zero = raw(ar.exact(0.0), precision)
    directions = []
    for x, y in ((one, zero), (zero, one), (one, one), (one, minus_one)):
        direction = vector(2, zero)
        direction[0] = x
        direction[1] = y
        directions.append(direction)

    def propagate(budget):
        current = remainder(initial)
        current.reduce(budget)
        for k in range(steps):
            current = current.propagate(matrices[k % 2], local, budget)
        return current

    # 2 + 2*steps columns suffice for the exact dyadic local boxes,
    # before any extra columns arising from finite precision roundoff.
    # The largest budget intentionally allows full history at this size.
    budgets = (0, 2, 8, 32, 4 * steps + 2)
    for budget in budgets:
        result = propagate(budget)
        timings = []
        for _ in range(samples):
            start = time.perf_counter_ns()
            result = propagate(budget)
            timings.append((time.perf_counter_ns() - start) / steps)
        assert result.number_of_generators() <= budget
        supports = [result.support(v).raw().get_d() for v in directions]
        print(
            f"{prefix} steps={steps} budget={budget} "
            f"generators={result.number_of_generators()} "
            f"median_ns_per_step={statistics.median(timings):.1f} "
            f"support_x={supports[0]:.10g} support_y={supports[1]:.10g} "
            f"support_diag={supports[2]:.10g} support_antidiag={supports[3]:.10g}"
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--steps", type=int, default=128)
    parser.add_argument("--samples", type=int, default=7)
    args = parser.parse_args()
    if args.steps < 1 or args.samples < 1:
        parser.error("steps and samples must be positive")
    run_case(ar.DoublePrecision(), "FloatDP", args.steps, args.samples)
    run_case(ar.MultiplePrecision(80), "FloatMP", args.steps, args.samples)


if __name__ == "__main__":
    main()
