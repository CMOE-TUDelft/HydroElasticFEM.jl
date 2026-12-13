# Scientific verification catalogue

This catalogue records checks against independent mathematical or physical
oracles. A passing regression test is not treated as verification unless its
expected result is derived outside the implementation under test.

## Membrane manufactured solution

**Status:** implemented and run by
[`verification/membrane_convergence.jl`](verification/membrane_convergence.jl).

**Model.** On `0 < x < L`, with `u(0)=u(L)=0`,

```text
-Tρ u'' + g u = q.
```

This is the static membrane weak form represented by
`Membrane.stiffness` and `Membrane.rhs`: the bilinear form is
`∫(g v u + Tρ v' u') dx` and the load is `∫(q v) dx`.

**Independent solution.** For positive `g` and `Tρ`,

```text
u(x) = (q/g) * (1 - cosh(λ*(x - L/2))/cosh(λ*L/2)),
λ = sqrt(g/Tρ).
```

The script computes the L2 error against this expression on four meshes
(`nel = 4, 8, 16, 32`) with linear elements and reports absolute and relative
L2 errors and
`log(e_h/e_{h/2})/log(2)`. The expected L2 rate is approximately 2; the
test requires every measured rate above 1.7, the last two rates within 0.02
of 2, and finest-mesh relative L2 error below `1e-3` (0.1%). The rate floor
is a deliberately broad coarse-grid guard: 1.7 still requires more than a
3.2-fold error reduction on a mesh doubling, versus the asymptotic factor 4
for P1 L2 error. It allows up to about 19% shortfall in that one transition;
it does not establish asymptotic convergence by itself. The final two rate
checks provide the stabilization evidence, and the relative error criterion
prevents a passing rate from masking an inaccurate solution. Quadrature order
is `2*order + 2`, so quadrature error is negligible for this comparison.

Three levels provide only two rate estimates. The four-level sequence gives
three estimates; its last two rates agree within 0.02, which is empirical
evidence that this fixed case is in the asymptotic regime on its finest
meshes, not a general proof for other parameters or meshes. The observed
rates on `4, 8, 16, 32` were `2.0022, 2.0005, 2.0001`; the finest relative
L2 error was approximately `9.35e-4`.

This is a manufactured/static verification case, not a published benchmark.
It verifies the assembled membrane stiffness and distributed-load path only;
fluid coupling, transient terms, non-homogeneous boundary data, and 2D
manifold effects remain outside this case.

## Potential-flow Airy solution

**Status:** implemented and run by
[`verification/potential_flow_airy_convergence.jl`](verification/potential_flow_airy_convergence.jl).

On a rectangular tank of length and depth 1, use the exact complex Airy
velocity potential

```text
ϕ(x,z) = exp(i k x) cosh(k z) / cosh(k H),
ω² = g k tanh(k H).
```

It satisfies `Δϕ=0`, zero normal derivative at the bottom, prescribed normal
gradient `-i k ϕ` at the inlet, prescribed free-surface gradient
`k tanh(kH) exp(i k x)`, and the outgoing radiation condition
`∂nϕ = i k ϕ` at the outlet. Integration by parts gives the package's
`∫∇w·∇ϕ - i k∫out wϕ` operator and the remaining prescribed-gradient
boundary loads. Thus the oracle exercises the high-risk radiation sign and
incident/free-surface forcing path with analytic data, without relying on a
second solver.

The script reports absolute and relative L2 errors on square Q1 meshes
`4×4, 8×8, 16×16, 32×32`, with quadrature order 4. Expected relative L2
convergence is order 2; the registered test checks decreasing errors,
rates above 1.7, the last two rates within 0.02 of 2, and finest relative
L2 error below `1e-3`. This is a linear potential-flow boundary-value test,
not a coupled free-surface/hydroelastic validation or literature comparison.
Its exact solution and boundary data are derived from separation of variables
and the Airy dispersion relation, respectively.

## Existing analytical and limit checks

The repository also contains focused analytical/limit checks for:

- simply supported Euler-Bernoulli beam uniform loading and mesh refinement
  in `test/examples/EulerBernoulliBeamWeakFormTests.jl`;
- tensioned-beam membrane and beam limits plus the dry dispersion relation in
  `test/examples/TensionedEulerBernoulliBeamWeakFormTests.jl`;
- resonator oscillator parameters and structural frequency formulas in
  `test/Physics/ResonatorTests.jl`.

These are retained as analytical or consistency checks according to their
independence. Published hydroelastic benchmark comparisons are kept separate
from exact-solution verification because their geometry, boundary conditions,
and nondimensionalisation require case-by-case provenance review.
