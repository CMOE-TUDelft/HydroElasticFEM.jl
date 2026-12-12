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

The script computes the L2 error against this expression on three meshes
(`nel = 4, 8, 16`) with linear elements and reports
`log(e_h/e_{h/2})/log(2)`. The expected L2 rate is approximately 2; the
test requires a measured rate above 1.7 at both refinements. Quadrature order
is `2*order + 2`, so quadrature error is negligible for this comparison.

This is a manufactured/static verification case, not a published benchmark.
It verifies the assembled membrane stiffness and distributed-load path only;
fluid coupling, transient terms, non-homogeneous boundary data, and 2D
manifold effects remain outside this case.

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
