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

## Sloshing in a closed rectangular tank

**Status:** implemented. Full sweep:
[`verification/sloshing_convergence.jl`](verification/sloshing_convergence.jl);
bounded test: `test/Verification/SloshingProductionTests.jl` (105
assertions, about 21 s in the testset and 26 s wall at `-O1`, one thread,
mostly first-call compilation). The operator under test is the production
`PotentialFlow + FreeSurface` frequency-domain operator assembled by
`Simulation.build_problem` on a closed `TankDomain`, in 2D and 3D.
`test/Physics/Sloshing3DTests.jl` assembles its own Laplace and surface-mass
matrices with Gridap. It checks the discretization, not the package
operator.

**Model.** Tank `0 < x < L`, `0 < y < W` (3D), `0 < z < h`, with no
`StructureDomain`, so `Γκ` is the whole top boundary. The walls and the
bottom carry the natural condition `∂ₙϕ = 0` (no `PotentialFlow`
boundary conditions), and there is no damping zone, forcing or radiation.
The package weak form, from `Physics/Fluid/PotentialFlow.jl`,
`Physics/Fluid/FreeSurface.jl` and `CouplingTerms.jl` (frequency
domain), is

```text
∫Ω ∇w·∇ϕ                                    (PotentialFlow stiffness)
∫Γκ βₕ g u κ                                 (FreeSurface stiffness)
∫Γκ (1 − βₕ)/g w ϕₜₜ                         (PotentialFlow–FreeSurface mass)
∫Γκ βₕ (u ϕₜ − w κₜ)                         (PotentialFlow–FreeSurface damping)
```

with `∂ₜ → −iω` (`weakform = −ω² mass − iω damping + stiffness`). This is
the stabilized form `∫ βₕ (u + αₕ w)(g κ − iω ϕ) + iω w κ` with
`αₕ = −iω/g · (1 − βₕ)/βₕ` from `build_frequency_context`, expanded. Testing
with `u` gives `κ = iω ϕ/g` on `Γκ`, that is `g κ = −ϕₜ`. Testing with `w`
then leaves `∂zϕ = ω² ϕ/g`, which is `ϕₜₜ + g ∂zϕ = 0` at `z = h`, for every
`βₕ`.

**Independent solution.** Separation of variables, with no package
routines: `ϕ = cos(mπx/L) cos(nπy/W) cosh(kz)` satisfies `Δϕ = 0` and all
wall and bottom conditions, with `k = π √((m/L)² + (n/W)²)` (`n = 0` in
2D). The surface condition gives

```text
ω² = g k tanh(k h).
```

**Method, generalized eigenproblem.** As for the dispersion relation,
`build_problem` is called at `ω = 1, 2` to recover the real coefficients of
`A(ω) = K − iωC − ω²M`. A third call at `ω = 3` checks that `A` is exactly
quadratic (defect ≤ 2.2e-16). The package exposes no separate mass, damping
and stiffness matrices for the coupled problem. The composed operator
returned by `get_fe_operator` is the smallest access point that does not
restate the weak form. The test asserts:
- the empty blocks `M_κ·`, `Cϕϕ`, `Cκκ`, `Kϕκ` are exactly zero;
- `Cκϕ = −Cϕκᵀ`.

Eliminating `κ` (its block `βₕ g Mκκ` is invertible) and then the
potential off the surface (exact Schur complement, sparse LU) gives the
symmetric pencil

```text
S ϕ_Γ = ω² Meff ϕ_Γ,   Meff = g⁻¹[(1 − βₕ) M_Γ + βₕ Bᵀ Mκ⁻¹ B],
```

which is solved densely. The surface DOFs are the non-zero rows of the
coupling block, and their count must equal the number of `κ` DOFs. The
first eigenvalue is the constant potential (`|λ₀/λ₁| ≤ 5e-13`). Eigenpair
`i + 1` is matched to analytic mode `i` by its `Meff`-weighted projection
onto the nodal interpolant of `cos(mπx/L) cos(nπy/W)` (fraction ≥ 0.99987
on every level; the minimum is on the coarsest P2 mesh). Only Gridap
interpolation and LinearAlgebra are used outside the operator under test.

**βₕ.** `κ` and the trace of `ϕ` share the same Lagrange space on `Γκ`, so
`Bᵀ Mκ⁻¹ B = M_Γ`, `Meff = g⁻¹ M_Γ`, and the discrete eigenvalues do not
depend on `βₕ`. Observed for `βₕ ∈ {0.1, 0.5, 0.9, 1}`: `Meff` agrees to
≤ 2.5e-14 and `ω` to ≤ 7.8e-15 relative. This is consistency evidence
(the operator against itself), not an oracle. It would not hold if `κ` had
a different order or space than the trace of `ϕ`, or on a time-domain
operator with `αₕ` from `TimeConfig`, which is not covered here.

**Expected rate and assumptions.** `|ω_h − ω|/ω = O(h^{2p})` for Lagrange
order `p`. This assumes a conforming Galerkin discretization of the
self-adjoint Steklov eigenproblem
`λ = ∫Ω |∇ϕ|² / (g⁻¹ ∫Γ ϕ²)` with analytic eigenfunctions, uniform
nested meshes and exact quadrature (degree `2p`). Min–max then gives
`ω_h ≥ ω` and monotone decrease, mode by mode. The test asserts both.

**Results** (`L = 1 m`, `h = 0.5 m`, `W = 0.75 m`, `g = 9.81`; square or
cubic cells: `ny = nx/2` in 2D, `ny = 3nx/4`, `nz = nx/2` in 3D). Relative
error `(ω_h − ω)/ω`, with the rate `log₂(e_h/e_{h/2})` in brackets.

2D, `ω = 5.3166, 7.8363, 9.6147, 11.1029 rad/s` for `m = 1…4`:

| P | nx | mode 1 | mode 2 | mode 3 | mode 4 |
|---|---:|---:|---:|---:|---:|
| 1 | 8 | 8.221e-3 | 2.684e-2 | 6.062e-2 | 1.103e-1 |
| 1 | 16 | 2.046e-3 (2.006) | 6.611e-3 (2.022) | 1.466e-2 (2.048) | 2.628e-2 (2.070) |
| 1 | 32 | 5.110e-4 (2.002) | 1.646e-3 (2.006) | 3.632e-3 (2.013) | 6.463e-3 (2.024) |
| 1 | 64 | 1.277e-4 (2.000) | 4.112e-4 (2.001) | 9.057e-4 (2.003) | 1.609e-3 (2.006) |
| 1 | 128 | 3.193e-5 (2.000) | 1.028e-4 (2.000) | 2.263e-4 (2.001) | 4.018e-4 (2.002) |
| 2 | 4 | 2.502e-4 | 3.580e-3 | 1.546e-2 | 7.316e-2 |
| 2 | 8 | 1.629e-5 (3.941) | 2.524e-4 (3.826) | 1.214e-3 (3.670) | 3.593e-3 (4.348) |
| 2 | 16 | 1.029e-6 (3.985) | 1.632e-5 (3.951) | 8.147e-5 (3.897) | 2.526e-4 (3.830) |
| 2 | 32 | 6.446e-8 (3.996) | 1.029e-6 (3.987) | 5.191e-6 (3.972) | 1.632e-5 (3.952) |
| 2 | 64 | 4.031e-9 (3.999) | 6.446e-8 (3.997) | 3.261e-7 (3.993) | 1.029e-6 (3.987) |

3D, modes `(m, n) = (1,0), (0,1), (1,1), (2,0), (2,1)`,
`ω = 5.3166, 6.3138, 7.1289, 7.8363, 8.6024 rad/s`:

| P | nx | (1,0) | (0,1) | (1,1) | (2,0) | (2,1) |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 4 | 3.344e-2 | 5.318e-2 | 5.934e-2 | 1.121e-1 | 1.237e-1 |
| 1 | 8 | 8.221e-3 (2.024) | 1.299e-2 (2.034) | 1.459e-2 (2.024) | 2.684e-2 (2.062) | 2.991e-2 (2.048) |
| 1 | 16 | 2.046e-3 (2.006) | 3.226e-3 (2.009) | 3.631e-3 (2.007) | 6.611e-3 (2.022) | 7.392e-3 (2.017) |
| 1 | 32 | 5.110e-4 (2.002) | 8.051e-4 (2.002) | 9.067e-4 (2.002) | 1.646e-3 (2.006) | 1.842e-3 (2.004) |
| 2 | 4 | 2.502e-4 | 7.664e-4 | 1.125e-3 | 3.580e-3 | 4.661e-3 |
| 2 | 8 | 1.629e-5 (3.941) | 5.104e-5 (3.908) | 7.797e-5 (3.850) | 2.524e-4 (3.826) | 3.482e-4 (3.743) |
| 2 | 16 | 1.029e-6 (3.985) | 3.244e-6 (3.976) | 5.011e-6 (3.960) | 1.632e-5 (3.951) | 2.294e-5 (3.924) |

All errors are positive and decrease monotonically. The 3D `(m, 0)` errors
equal the 2D mode `m` errors on matching meshes. With `Q_p` elements on a
tensor-product mesh, the discrete modes that are constant in y are the 2D
discrete modes. The bounded test asserts this to `rtol = 1e-10` as a
consistency check between the 2D and 3D paths.

**Error budget.** Absolute and relative tolerances are given separately.
- *Oracle evaluation:* a few flops, relative error about 1e-15.
- *Coefficient extraction:* defect ≤ 2.2e-16 relative (threshold 1e-13).
- *Condensation and eigensolver:* backward-stable direct methods; pencil
  asymmetry threshold 1e-12, off-surface rows of `Meff` threshold 1e-12,
  null eigenvalue `|λ₀/λ₁| < 1e-10`. The resulting ω error is ≪ 1e-10,
  below the smallest FE error used (6.4e-8).
- *Bounded test* (2D P1 and P2 on nx = 8, 16, 32; 3D P1 on nx = 4, 8,
  16):
  - rates of the first three modes `> 2p − 0.25`, and the last rate
    within `0.03p` of `2p` (observed deviation ≤ 0.013 for P1 and ≤ 0.028
    for P2);
  - finest-level relative error below per-mode thresholds 10–25% above
    the observed values. The error is deterministic, so the margin only
    absorbs cross-platform roundoff and catches a larger change of the
    error constant;
  - every listed mode within 1% on the finest level;
  - βₕ and 2D/3D agreement `rtol = 1e-10` (observed ≤ 2.5e-14);
  - `ω_h > ω` and monotone decrease without slack (smallest error
    6.4e-8 ≥ 1e4 × the roundoff floor).

**Sensitivity.** The bounded test fails when the `FreeSurface` stiffness
`βₕ g u κ` is scaled by 1.01: the rates, the finest-level thresholds and
the βₕ independence fail in every case.

**Limitations.** Uniform Cartesian meshes, flat bottom and vertical walls
only, frequency-domain operator only. The time-domain operator (with or
without `αₕ` from `TimeConfig`), damping zones, structures on part of the
surface and Gmsh meshes are not exercised. Modes are non-degenerate by
choice of `W/L`.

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
