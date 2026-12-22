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


## 2026-12-02 — Python access and reproducible cost/precision comparison

The MSVC correction 221e355 passed all 18 functional checks:
GCC and Clang on x86 and ARM, macOS Debug and Release, Windows
Debug and Release on x86 and ARM, AddressSanitizer/UBSan,
ThreadSanitizer and both Coverage jobs. Format still fails and
is nonblocking for this development phase.

Expose FloatDPAffineRemainder and FloatMPAffineRemainder with the
native constructors and all public operations. Copies of centre,
generators and error prevent mutation of the stored data through
Python. The existing Interval bindings do not expose MP interval
classes; register only the required geometry FloatMPUpperBox type,
with dimension and coordinate_bounds access and the existing
cast_singleton overload. Do not duplicate Interval-owned classes.
Both precisions accept DP exact/upper boxes and MP upper boxes;
from_bounds retains native precision. Python tests exercise support,
copy isolation, linearly mapped and compressed remainders, native
box round trips, both matrix types, propagation and clearing.

The initial Python benchmark has been removed in favour of the native
C++ benchmark under benchmarks/, following the user's explicit
instruction and Numeric's standard Ariadne Benchmarking integration.
No Python timing results were collected.

## 2026-12-02 — Exact floating-point box conversion

Clang rejected both Python instantiations of from_box for
FloatDPExactBox. The generic interval cast_singleton(ivl, pr)
calls a three-argument FloatBounds constructor; raw floating-point
endpoints are not convertible to its validated number arguments.
Add a more specific from_box overload for exact floating intervals.
Check finite, ordered source endpoints, construct the destination
raw lower endpoint downward and the upper endpoint upward, then use
the existing two-raw-endpoint FloatBounds constructor. The generic
box path remains unchanged. Add C++ regressions for exact DP boxes
at both destination precisions and exact MP endpoints 1+2^-60 and
1+2^-59 (both between adjacent DP values). Check exact native MP
reconstruction and outward enclosure on conversion to DP. Exercise
the exact DP box path from Python as well. No change to generator
arithmetic or workflows. CI remains to be verified.


## 2026-12-02 — Native benchmark infrastructure

Add the optional benchmarking gitlink ss/bmk at
8dca1e7eb605a378852e574632c9e9b82641f582 (the same commit used by
Numeric and Algebra). Follow Numeric's benchmarks/CMakeLists.txt:
link ariadne-geometry, geometry and ariadne-benchmarking, injecting
only Logging object targets absent from the standalone Geometry
bundle. Use the existing Build benchmarking registration rather than
a separate executable registration framework. Benchmarking is not
a functional dependency of the Geometry library.

benchmark_affine_remainder compares generator budgets 0, 2, 8, 32
and 514 for 128 steps in DP and MP80. Both alternating matrices
are exact dyadic, stable in the infinity norm and noncommuting.
Identical initial and local remainder boxes are used in each case.
Reset each sample outside the timed region; measure propagation
and reduction with Benchmarking::Runner, normalize by step count,
and report directional support and generator count outside timing.
Use a Release build and the standard benchmarks target. No actual
performance measurements or CI verification have yet been made.


## 2026-12-02 — Measured propagation costs and native tabular reporting

Commit 7db8a68 passed all 18 functional CI checks, including
cross-platform C++ and Python tests, sanitizers and both Coverage
jobs. Format remains nonblocking.

User-provided native benchmark results, 128 steps, seven samples
(median ns per step; support bounds displayed approximately):

| Precision | Budget | ns/step | Generators | h(1,0) | h(0,1) | h(1,1) | h(1,-1) |
|---|---:|---:|---:|---:|---:|---:|---:|
| DP | 0 | 4964.84 | 0 | .0592105 | .0723684 | .131579 | .131579 |
| DP | 2 | 5812.17 | 2 | .0592105 | .0723684 | .131579 | .131579 |
| DP | 8 | 8716.15 | 8 | .0468782 | .0593776 | .0801938 | .10235 |
| DP | 32 | 14714.8 | 32 | .0427426 | .0560691 | .0571641 | .0949054 |
| DP | 514 | 75510.4 | 469 | .0426994 | .0560345 | .0569219 | .0948276 |
| MP80 | 0 | 5702.8 | 0 | .0592105 | .0723684 | .131579 | .131579 |
| MP80 | 2 | 8140.3 | 2 | .0592105 | .0723684 | .131579 | .131579 |
| MP80 | 8 | 15616.9 | 8 | .0468782 | .0593776 | .0801938 | .10235 |
| MP80 | 32 | 44945 | 32 | .0427426 | .0560691 | .0571641 | .0949054 |
| MP80 | 514 | 419463 | 447 | .0426994 | .0560345 | .0569219 | .0948276 |

Budget 2 retains only the two newest local axis generators; older
contributions are compressed into axis errors, so it has no visible
support advantage over budget zero in this workload. Budget 8
reduces diagonal support by about 39.1%, budget 32 by 56.6%.
Budget 32 differs from uncompressed diagonal support by about
0.43%, yet is about 5.13 times faster in DP and 9.33 times faster
in MP80 than budget 514. Compared with the boxed baseline, budget
32 costs about 2.96 times more in DP and 7.88 times more in MP80.
The displayed directional values coincide at the reported digits
between DP and MP80, not necessarily as exact bounds. The extra
columns in the uncompressed runs arise from promotion of rounding
residual axes; 514 is a capacity rather than an observed count.
No compression is needed at that budget for these runs.

These results justify a configurable history budget, not a universal
default of 32 or a runtime speedup for nonlinear reachability.
The workload is two-dimensional, stable and deliberately generic;
the machine and run configuration beyond the reported benchmark
parameters were not supplied. The next phase must assess the actual
Taylor-model remainder propagation and history tradeoff.

Replace the individual log lines with Benchmarking::Report for
timings (microseconds per step; CommandLine::summary_fields())
and a separate Benchmarking::Table for generator count and the
four support bounds. Group both ruled tables by precision, align
numeric columns right, display support values to nine decimals.
Keep every workload, budget, sample count, timed region and
normalization unchanged. The new presentation has not been
compiled or executed by the assistant.


## 2026-12-02 — Tabular benchmark rerun

The user successfully built and ran the native tabular benchmark
at 7668e83. The reported statistics are min, max, mean and MAD
in microseconds per step (not medians), with the same 128 steps
per sample and seven samples.

| Precision | Budget | Min | Max | Mean | MAD | Generators |
|---|---:|---:|---:|---:|---:|---:|
| DP | 0 | 4.993 | 5.538 | 5.128 | .013 | 0 |
| DP | 2 | 5.863 | 7.501 | 6.429 | .174 | 2 |
| DP | 8 | 8.562 | 9.963 | 9.062 | .093 | 8 |
| DP | 32 | 14.627 | 16.224 | 15.297 | .145 | 32 |
| DP | 514 | 70.142 | 92.248 | 78.975 | 4.461 | 469 |
| MP80 | 0 | 5.653 | 5.765 | 5.692 | .022 | 0 |
| MP80 | 2 | 8.031 | 8.109 | 8.061 | .013 | 2 |
| MP80 | 8 | 15.548 | 16.705 | 15.782 | .060 | 8 |
| MP80 | 32 | 43.721 | 44.945 | 44.023 | .138 | 32 |
| MP80 | 514 | 415.843 | 421.755 | 418.693 | 1.999 | 447 |

The directional support displays are identical for DP and MP80
at nine decimal places:

| Budget | h(1,0) | h(0,1) | h(1,1) | h(1,-1) |
|---:|---:|---:|---:|---:|
| 0 | .059210526 | .072368421 | .131578947 | .131578947 |
| 2 | .059210526 | .072368421 | .131578947 | .131578947 |
| 8 | .046878212 | .059377570 | .080193771 | .102349532 |
| 32 | .042742605 | .056069084 | .057164068 | .094905439 |
| 514 | .042699353 | .056034483 | .056921860 | .094827586 |

The second run confirms the qualitative cost/support tradeoff.
The measured workload does not establish a general optimum.
Use budgets 0, 8 and 32 as initial comparison configurations
in phase 4, without fixing a universal production default.
No need for further geometry algorithm development before
implementing the vector remainder wrapper in function.
The presentation has been exercised locally by the user;
CI for 7668e83 was still in progress when inspected.
This entry changes documentation only.


## 2026-12-05 — Geometric generator selection

The initial FIFO policy is superseded by geometric ranking. CVDP
(Integration 3bea1e7, Function b408c62, Geometry 53b3559) at
T=1/2, 95 steps, showed final coordinate remainder 6.1616684372e-6
for interval, 5.8927312736e-6 at symbolic budget 32,
5.0531101001e-6 at 256, 4.2736876934e-6 at 512, and
4.1006159606e-6 at 1024, 2048 and 4096. The latter two retain
1134 columns, while 1024 is saturated. The measured plateau
is not an actual-error oracle. The symbolic policy currently
throws away the oldest columns irrespective of correlation.

Use the Girard-style score sum_i |g_i| - max_i |g_i|. Compute the
sum excluding a largest magnitude directly, with validated Bounds
arithmetic at native DP or MP precision. A purely axial column
has score zero even when large. Rank descending; resolve ties
by newer column index, preserve chronological order of retained
columns. The score is a heuristic, not a bound on future wrapping.
Soundness follows solely from replacing each discarded column
by its coordinate radii, using the existing outward accumulation.
No change to the generator budget contract, centre, linear image,
Minkowski sum or public API. Zero budget still boxes all columns;
sufficient budgets leave the original object untouched.
Complexity is O(d*n + n*log(n)) for d rows and n columns, with
O(n) temporary storage. No promise of universal superiority to FIFO.

Add exact DP and MP tests with a correlated old column, larger
newer axis columns, a second correlated column, existing residual,
exact directional and axis supports, deterministic ties and unchanged
full-budget data. Retain all previous tests. Repeat the native
Geometry benchmark and the CVDP budget sweep after dependency
propagation. No local compilation, CI or apply-format.

## 2026-12-22 — shared rational and validated generator reduction

Extract the existing Girard policy into geometry/generator_reduction.hpp,
exposed as reduce_affine_generators<X>(generators,error,budget). The same
selection, descending score and newer-column tie rule, original column
ordering and coordinate residual accumulation are used for Rational and
FloatBounds<PR>. Only working arithmetic and upper endpoint extraction
differ. AffineRemainder::reduce delegates to this kernel. Preserve the
original validated arithmetic sequence, including direct summation of
all magnitudes except the largest, outward absolute-value accumulation,
finite-result checks, no-op and zero-budget behaviour. No new reduction
algorithm, no change to the affine remainder data format. Rational
arithmetic is exact, but boxing discarded columns is a geometric outer
approximation, not necessarily an exact representation change.

Add a non-dyadic rational regression (including deterministic tie-breaking,
original order, independent support cross-checks, zero and sufficient
budgets, and dimension validation) and DP/MP checks of a discarded radius
smaller than the spacing at one. Retain the existing DP/MP analytic
reduction, propagation and support tests. The source change is reviewed;
CI qualification is pending, including Format. No apply-format or local
compilation performed.

This extraction serves the Set Zonotope campaign, tracked in
[zonotope_design.md](https://github.com/ariadne-cps/set/blob/main/doc/zonotope_design.md).
The Set implementation must delegate to this kernel after a qualified
Geometry dependency migration; do not copy it into Set. This commit is
based on Geometry [53e1f6c](https://github.com/ariadne-cps/geometry/commit/53e1f6c81e50874be09e0cfb9cf82f6e1a1f07a1),
whose affine_remainder.hpp blob is identical to the Geometry version
currently pinned transitively by Set (422ca0a). Other Geometry dependency
changes since that pin still need to be reviewed before propagation.

## 2026-12-22 — Algebra dependency update

The shared reduction commit [ee04486](https://github.com/ariadne-cps/geometry/commit/ee04486e705204e4c3375c455a52a373e7c1f57c)
passed Format, macOS, Ubuntu, Sanitizers and Coverage. Windows failed with
C4459/C2220 at the local matrix named two in test_affine_remainder.cpp.
At the user's request, update ss/alg from 19ea582db5eac71a1c3d4aa2931fa4339ab92d30
to the qualified Algebra revision [6aeff770](https://github.com/ariadne-cps/algebra/commit/6aeff770a78efd298212d7d733dd797c9a98b541)
(108 commits ahead, none behind; all five workflows passed). Algebra main
has since advanced one commit to 9472fa8, whose Format workflow failed and
whose other workflows were pending at inspection; use the previously
qualified target of the requested retry rather than introduce that change.
The selected Algebra pins Interval d98f53e279e315a8b1f1f5f0a071e7bb1615b3f2,
which pins Numeric 1b383b67108e83d2549d04b9c449ead3ae01412f. The latter's
numeric/twoexp.hpp no longer declares the global Ariadne::two. Build,
Testing and Benchmarking pins agree with Geometry. Leave the local test
variable, assertions and reduction kernel unchanged. The proposed local
rename was never published. This is a broader dependency update; qualify
Geometry in full before downstream propagation.

## 2026-12-22 — propagate positive-radius compatibility fix

Update ss/alg from 4178481 to [7486a39](https://github.com/ariadne-cps/algebra/commit/7486a391417ffeb162741033d17b2f637727f507).
Function's explicit TaylorModel instantiations exposed a generic Algebra
helper deduction conflict between Float and Positive<Float>. The correction
preserves the positive radius contract and adds DP/MP regressions. Algebra
Format, macOS, Windows, Coverage and Sanitizers passed; Ubuntu pending at
inspection. The Geometry parent passed all six workflows. No Geometry
source changes are needed for removal of the global two: the parent already
uses the new Numeric API and passed Windows. At the user's request proceed
only through Geometry and Function, with full qualification still required.

## 2026-12-22 — checked public generator reduction

Validate generator dimensions, characteristic metadata, scalar
characteristics, finiteness and nonnegative residual radii at the public
reduction entry point, including when the budget is sufficient. The
AffineRemainder constructor shares the generator validation and checks
its centre separately. Subsequent reductions of owned AffineRemainder
storage use the shared kernel directly because all its construction and
arithmetic paths establish these invariants.

Exact Rational and MP tests cover invalid scalars and precision mismatch.
DP tests distinguish overflow in the heuristic score from overflow in
the computed enclosure. The latter is reported before either input is
replaced, even if an earlier row has already been processed.

## 2026-12-22 — propagate safe vector/covector transpose

Update ss/alg from 949cbc0 to [13b7871](https://github.com/ariadne-cps/algebra/commit/13b78712241cd04f42c389484c0adffb785035da).
This includes the owning transpose fix, the user's formatting commit and
semantic regression checks for empty covectors. Algebra Format, Ubuntu,
macOS and Sanitizers passed; Windows and Coverage pending at inspection.
At the user's request propagate through Geometry and Function only as far
as Nonlinear Programming to qualify its Windows bad_alloc regression.
No Geometry source or test changes. Keep other dependencies unchanged to
isolate the transpose correction; downstream qualification is pending.
