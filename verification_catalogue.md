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

## Membrane–fluid dispersion relation

**Status:** implemented. Full sweep:
[`verification/membrane_dispersion_convergence.jl`](verification/membrane_dispersion_convergence.jl);
bounded test: `test/Verification/MembraneDispersionTests.jl` (about 23 s
at `-O1`, one thread). This is the first independent oracle for the
production coupled fluid–structure frequency-domain operator, as assembled
by `Simulation.build_problem`.

**Model.** 2D cell `0 < x < L`, `0 < z < h`, periodic in x
(`TankDomain(...; is_periodic=(true, false))`), one `StructureDomain`
covering the whole top boundary, `PotentialFlow` on `Ω` and `Membrane` on
`Γη`. There is no damping, forcing, radiation BC or `FreeSurface` entity.
The package weak form, read from `Physics/Fluid/PotentialFlow.jl`,
`Physics/Structures/AbstractHydroelasticStructure.jl`, `Membrane.jl` and
`CouplingTerms.jl`, is

```text
∫Ω ∇w·∇ϕ                                   (PotentialFlow stiffness)
∫Γ mᵨ v ηₜₜ + g v η + Tᵨ ∇v·∇η             (Membrane mass, stiffness)
∫Γ v ϕₜ − w ηₜ                             (PotentialFlow–Structure damping)
```

with `∂ₜ → −iω` (`weakform = −ω² mass − iω damping + stiffness`,
`Physics.jl`). The membrane carries the hydrostatic term `g v η` itself, and
the fluid density is divided out (`mᵨ` [m], `Tᵨ` [m³/s²]). Integrating by
parts gives the strong form

```text
Δϕ = 0,  ∂zϕ = 0 at z = 0,  ∂zϕ = −iω η  (= ∂ₜη) at z = h,
−ω² mᵨ η − Tᵨ ∂ₓₓη + g η − iω ϕ = 0 at z = h.
```

**Independent solution.** Separation of variables, with no package
routines: `ϕ = A cosh(kz) e^{ikx}`, `η = B e^{ikx}`. The kinematic condition
gives `B = iAk sinh(kh)/ω`, and the dynamic condition then gives

```text
ω² (1 + mᵨ k tanh kh) = (g k + Tᵨ k³) tanh kh.
```

This confirms the expected form; the code applies no sign correction.
`mᵨ = Tᵨ = 0` gives `ω² = g k tanh kh`.

**Method (a), generalized eigenproblem.** `k = 2π/L` with `L` one
wavelength. `build_problem` is called at `ω = 1, 2` to recover the real
coefficient matrices of `A(ω) = K − iωC − ω²M`. A third call at `ω = 3`
checks that `A` is exactly quadratic (defect ≤ 2e-16). The test asserts the
block structure the derivation needs: `Mϕ· = 0`, `Cϕϕ = Cηη = 0`,
`Kϕη = 0` exactly, and `Cηϕ = −Cϕηᵀ`. Eliminating `ϕ` gives

```text
Kηη η = ω² (Mηη − Cηϕ Kϕϕ⁺ Cϕη) η,   with ∫η = 0.
```

`Kϕϕ⁺` is applied through the augmented, zero-mean Neumann system (sparse
LU). `∫η = 0` is the constant-test row of the `ϕ` block, i.e.
incompressibility. The reduced problem is symmetric (asymmetry ≤ 5e-16)
and is solved densely. The `k` mode is the eigenvector with the largest
`M`-weighted projection onto the nodal interpolants of `cos kx` and
`sin kx` (captured fraction ≥ 0.999999997). The pair is degenerate, as
reflection symmetry requires. Only Gridap assembly and LinearAlgebra are
used outside the operator under test.

**βₕ.** With the membrane on the whole surface, `Γκ` carries no
`FreeSurface` entity, so no `βₕ`/`αₕ` term is assembled. For the
`mᵨ = Tᵨ = 0` limit, the `PotentialFlow + FreeSurface` path is also run.
Eliminating `κ` (its block `βₕ g Mκκ` is invertible) gives
`Kϕϕ ϕ = (ω²/g)[(1−βₕ) M_Γ + βₕ B Mκ⁻¹ Bᵀ] ϕ`. When `κ` and the trace of
`ϕ` share the same space, `B Mκ⁻¹ Bᵀ = M_Γ`, so the discrete eigenvalue does
not depend on `βₕ`. Observed: `βₕ = 0.5`, `βₕ = 1` and
`Membrane(mᵨ=Tᵨ=0)` agree to ≤ 2e-14 relative. That agreement is a
consistency check between package paths; the oracle is the closed form.

**Expected rate and assumptions.** The rate is `|ω_h − ω|/ω = O(h^{2p})` for
Lagrange order `p`. Assumptions:
- a conforming Galerkin discretization of a self-adjoint, positive
  eigenproblem with an analytic eigenfunction;
- a uniform affine mesh;
- quadrature degree `2p` (`get_integration_degrees`), which is exact for
  every form here on rectangles.

The Rayleigh quotient is `a(η)/(m(η) + A(η))`, where the added mass
`A(η) = sup_ϕ [2(ϕ,η)_Γ − ‖∇ϕ‖²]` is underestimated by a discrete `ϕ`
space. Min–max therefore gives `ω_h ≥ ω`, and the error decreases
monotonically on nested meshes. The test asserts both.

**Results** (`L = 1 m`, `g = 9.81`, `mᵨ = 0.05 m`, `Tᵨ = 0.25 m³/s²`; the
membrane terms are O(1): `mᵨk tanh kh ≈ 0.31`, `Tᵨk² ≈ g`). Mesh
`nx × ny` with `ny = nx/2` (deep, `kh = 3`) or `ny = nx/8` (shallow,
`kh = 0.3`). The `ω_h − ω` columns give relative errors; rates are
`log₂(e_h/e_{h/2})`.

| nx | deep P1 | rate | shallow P1 | rate | deep P2 | rate | shallow P2 | rate |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | 3.278e-2 | – | 3.989e-2 | – | 3.056e-4 | – | 3.564e-4 | – |
| 16 | 8.082e-3 | 2.020 | 9.826e-3 | 2.021 | 1.965e-5 | 3.959 | 2.280e-5 | 3.966 |
| 32 | 2.013e-3 | 2.005 | 2.447e-3 | 2.006 | 1.237e-6 | 3.990 | 1.434e-6 | 3.991 |
| 64 | 5.027e-4 | 2.001 | 6.111e-4 | 2.001 | 7.744e-8 | 3.997 | 8.975e-8 | 3.998 |
| 128 | 1.257e-4 | 2.000 | 1.527e-4 | 2.000 | | | | |

Free-surface limit `mᵨ = Tᵨ = 0` (identical for `Membrane` and for
`FreeSurface` with `βₕ = 0.5` and `βₕ = 1`):

| nx | deep P1 | rate | shallow P1 | rate | deep P2 | rate | shallow P2 | rate |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | 2.581e-2 | – | 2.903e-2 | – | 2.326e-4 | – | 2.488e-4 | – |
| 16 | 6.358e-3 | 2.021 | 7.179e-3 | 2.016 | 1.500e-5 | 3.954 | 1.592e-5 | 3.966 |
| 32 | 1.583e-3 | 2.006 | 1.790e-3 | 2.004 | 9.452e-7 | 3.988 | 1.001e-6 | 3.991 |
| 64 | 3.955e-4 | 2.001 | 4.471e-4 | 2.001 | 5.920e-8 | 3.997 | 6.266e-8 | 3.998 |
| 128 | 9.884e-5 | 2.000 | 1.117e-4 | 2.000 | | | | |

All errors are positive (`ω_h > ω`) and decrease monotonically. The
asymptotic regime is reached: the last rates are within 0.002 (P1) and
0.003 (P2) of `2p`.

**Error budget.** Absolute and relative tolerances are given separately.
- *Oracle evaluation:* the closed form costs a few flops, so its relative
  error is about 1e-15.
- *Coefficient extraction:* the defect is ≤ 2e-16 relative (test threshold
  1e-13).
- *Condensation and eigensolver:* backward-stable direct methods; the
  measured asymmetry is ≤ 5e-16 (threshold 1e-12). The resulting ω error is
  ≪ 1e-10, far below the smallest FE error used (7.7e-8).
- *Bounded test thresholds:*
  - `rates > 2p − 0.25`;
  - last rate within `0.03p` of `2p` (observed deviation ≤ 0.006 for P1
    and ≤ 0.010 for P2 at the tested levels);
  - finest relative error `< 2.5e-3` (deep P1, nx = 32, observed 2.01e-3),
    `< 3e-3` (shallow P1, 2.45e-3) and `< 1e-4` (deep P2, nx = 16,
    1.96e-5);
  - free-surface limit at nx = 16 below the 1% acceptance criterion;
  - cross-path agreement `rtol = 1e-10` (observed ≤ 2e-14);
  - `ω_h > ω` and monotone decrease are asserted without slack: the
    smallest error, 7.7e-8, is ≥ 1e4 × the roundoff floor.

**Sensitivity.** The bounded test fails when the operator is perturbed
as follows:
- `g` halved in the membrane hydrostatic term (errors ≈ −13%, rates ≈ 0);
- `Tᵨ` scaled by 1.01 in `stiffness_operator` (P1 rates 1.74/1.23, P2
  rates 1.31/0.16).

**Limitations.** Only uniform Cartesian meshes, one wavenumber per cell
(`j = 1`), `τ = 0` and the 1D membrane in 2D are covered. 3D, the time
domain, resonators, damping zones and non-periodic ends are not exercised.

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
