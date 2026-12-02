# Affine symbolic remainders — design and journal

## 2026-12-02 — Phase 3 of validated exponential integration

The scope is the minimal geometry primitive needed by the symbolic
remainder propagation of Chen and Sankaranarayanan (RTSS 2016,
Section III, Algorithm 1 and Theorem III.1). Do not introduce a
general support-function hierarchy or depend on the set repository.
The next phase will wrap vector Taylor models in function, then
propagate the flow-map remainder in integration and evolution.

Update the geometry ss/alg gitlink from 1b85f7e to algebra/main
b0f59979400950e26362f3d7a79ac460f297f557. The Build gitlink
5e6444ffb2db773a2f0a333b83936054a9aaec0f is identical on both
dependency paths. No other dependency changes are needed.

## Representation and contract

AffineRemainder<PR> (DP and MP) represents a nonempty compact set

    R = c + G [-1,1]^m + diag(e) [-1,1]^n,

with a point centre c, point generator columns G, and finite
nonnegative point upper bounds e on the independent residual radii.
A column represents one shared scalar coefficient, not n independent
interval coefficients. This storage is compatible in meaning with
the higher-level set/Zonotope centre, generators and error, but
does not inherit its compact-set interface. Future reuse by Zonotope
can be achieved by delegation or data conversion after verification.

All arithmetic that can introduce uncertainty uses FloatBounds at
the selected precision. To split an interval [l,u], choose a finite
representable centre c in [l,u] and enclose [l,u]-c by [-r,r].
Store r using the outward upper endpoint of the magnitude. For
interval vector inputs, store each nonzero radius as a generator
column. Thus a local asymmetric remainder box is represented without
discarding its centre or turning it into an unnecessarily symmetric
box about zero.

The support upper bound in a point direction v is computed from

    h_R(v) = v^T c + sum_j abs(v^T G_j) + sum_i abs(v_i) e_i.

The scalar magnitude is taken after the dot product, not before.
The coordinate box is obtained from c_i +/- (sum_j abs(G_ij)+e_i).
It is a materialized view; obtaining it does not modify the model.

## Linear image and propagation

Before a linear image, promote each nonzero old axis residual e_i
to its own explicit column. This is exactly equivalent to the
separate residual term. Compute L*c and L*[diag(e)|G] with outward
interval arithmetic. This also handles interval L: it encloses the
union of images for all real point L in the supplied interval
matrix. Split each output interval coefficient into a point and
a radius. For any shared coefficient xi_j in [-1,1], the difference
between the real coefficient and its chosen point contributes at
most the split radius to the corresponding coordinate. Sum these
radii and the centre split radius outward into the new e.

The result therefore encloses the entire image. It may lose
correlations caused by rounding and uncertain matrix coefficients,
but it never boxes the old explicit generator contribution.
For exact representable point products no rounding radii are
introduced. Singular and rectangular maps need no inverse.

Minkowski sum concatenates the independent generator columns,
adds centres with a validated split, and adds axis residual radii
outward. Propagate uses linear_image(L).minkowski_sum(from_bounds(J))
followed by reduction: R_next contains L R + J. In the zero-roundoff
case with zero old axis residual this is exactly G_next=[L G|D_J].
Variable L transformations are applied in chronological order.

The linear map must be a certified part of the local flow-map split.
For nonlinear flow maps, the nominal exponential alone does not
enclose the influence of prior errors. That proof obligation belongs
to the next phase; geometry does not claim existence, uniqueness
or reachability of any ODE solution.

## Reduction policy

The initial policy is deterministic FIFO by explicit column: retain
the newest max_generators columns, enclose discarded columns by
their coordinatewise absolute row sums, and add those sums to e.
This preserves inclusion because each discarded coefficient is
independently bounded by one. The budget counts explicit columns,
not the at-most-n implicit residual axes. A zero budget is a boxed
fallback. Old residual axes are promoted before the explicit
history on the next image. This is a generator budget, not yet
the exact M-step queue policy of Chen; the integration layer will
control the history horizon and can use this primitive to compress
old contributions. Reduction may enlarge directional support;
it must never shrink the represented set.

No finite output is promised if intermediate arithmetic overflows:
invalid inputs are rejected by preconditions and nonfinite calculated
bounds throw overflow_error. Count overflow is rejected before
allocating generator matrices. Empty or unbounded input intervals
are not supported.

## Tests and next work

DP/MP80 tests cover asymmetric boxes, independent sums, clearing,
support cancellation, repeated dyadic rotation/inverse maps,
anisotropic contraction, rank-one and rectangular images,
uncertain coefficient images, rounding inflation, and repeated
propagation with a limited generator count. The rotated square has
directional support 2 along (1,1), compared with 4 for its
materialized bounding box. After 16 forward/inverse pairs the
symbolic support remains 2; reducing all columns to the coordinate
box loses this correlation by design.

No local compilation or CI execution has been performed by the
assistant for the new implementation. No format workflow or coverage
threshold is modified here. Performance comparisons, history
scheduling at the flow-step level, Python access and the vector
function wrapper remain subsequent work; no integration-specific
special cases are introduced.

References:
- X. Chen and S. Sankaranarayanan, Decomposed Reachability Analysis
  for Nonlinear Systems, RTSS 2016, Section III.
- A. Girard, Reachability of Uncertain Linear Systems Using Zonotopes,
  HSCC 2005, LNCS 3414, 291-305.


## 2026-12-02 — Correct analytic support reference after compression

The DP and MP80 tests failed at the same assertion following the
inverse image of the compressed rotated square. This is a test
reference error, not evidence of an enclosure algorithm failure.
For L=[[1,-1],[1,1]], the image of [-1,1]^2 has coordinate hull
[-2,2]^2. Applying L^{-1} to this hull gives the diamond with
vertices (+/-2,0) and (0,+/-2). Its support in direction (1,1)
is exactly 2, not 4. The value 4 applies before the inverse map.
Correct the diagonal assertion and add exact support checks in
both positive coordinate directions: the original square and
the symbolic result after 16 forward/inverse pairs have support
1, while the result after compression and inverse image has
support 2. Thus the intended anti-wrapping regression is retained
and strengthened rather than relaxed. The implementation and all
other test expectations are unchanged. CI after this correction
remains to be verified.


## 2026-12-02 — Avoid MSVC shadowing in the rounding regression

Windows Debug builds rejected the local variable rounded in
check_propagation (C4459 promoted to C2220 by /WX), because
numeric/rounding.hpp declares Ariadne::rounded. Rename the local
variable to rounded_image and update its use. The test inputs,
assertions, numerical implementation and compiler warning policy
are unchanged. CI after this correction remains to be verified.
