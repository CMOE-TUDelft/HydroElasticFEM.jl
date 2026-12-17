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
domain, damping zones and non-periodic ends are not exercised.

## Resonator-loaded membrane dispersion relation

**Status:** implemented. Full sweep:
[`verification/resonator_membrane_dispersion.jl`](verification/resonator_membrane_dispersion.jl);
bounded test: `test/Verification/ResonatorMembraneDispersionTests.jl`
(about 25 s at `-O1`, one thread). It extends the membrane–fluid case
above with a uniform `ResonatorField` on the membrane and uses the same
periodic cell, condensation (`membrane_condensed_operator`, which takes
the field as an extra entity after the membrane) and coefficient recovery.

**Model.** As above, plus `ResonatorField(M, K, C, n, ρw)` on `Γη`. Its
weak form (`Physics/Structures/ResonatorField.jl`, `CouplingTerms.jl`) is

```text
∫Γ (nM/ρw) ξ qₜₜ + (nK/ρw)(q − η)(ξ − v) + (nC/ρw)(qₜ − ηₜ)(ξ − v),
```

so the strong form adds `(nK/ρw)(η − q) + (nC/ρw)(ηₜ − qₜ)` to the
membrane equation, and the resonator equation is

```text
(nM/ρw) qₜₜ + (nK/ρw)(q − η) + (nC/ρw)(qₜ − ηₜ) = 0.
```

**Independent solution.** With `∂ₜ → −iω` the resonator row gives
`q = Kc η/(Kc − ω²M)`, where `Kc = K − iωC`. Then
`(nKc/ρw)(η − q) = −ω² (nM/ρw) Kc/(Kc − ω²M) η`, an added mass. The
separation of variables of the bare membrane then gives, with `λ = ω²`,
`t = tanh kh`, `μ = nM/ρw` and, for `C = 0`, `λr = K/M`,

```text
F(λ) = λ (1 + mᵨ k t + μ k t λr/(λr − λ)) − (g k + Tᵨ k³) t = 0.
```

No package routine (in particular not `effective_mass_density`) is used.
`F` is strictly increasing on `(0, λr)` and on `(λr, ∞)`: the derivative
of `λ λr/(λr − λ)` is `λr²/(λr − λ)² > 0`. Also `F(0) < 0`, `F → +∞` as
`λ → λr⁻` and `F → −∞` as `λ → λr⁺`. So each `k` has exactly one lower
root (`ω < ωr = √λr`) and one upper root (`ω > ωr`). Clearing the
denominator gives

```text
(1 + a) λ² − ((1 + a + b) λr + Ω²) λ + Ω² λr = 0,
a = mᵨ k t,  b = μ k t,  Ω² = (g k + Tᵨ k³) t.
```

Both roots are positive, so the upper root is below the sum of the roots
`S`. The oracle bisects `F` in `λ` on the brackets `(0, λr)` and
`(λr, S)`, never evaluating the endpoints. It stops when the bracket is
within `4 eps` of `λ`. The test checks the bisection against the
cancellation-free roots of the quadratic (`rtol = 1e-13`).

**No band gap under fluid loading.** Without the fluid (dry membrane on
the hydrostatic spring `g`), `λ m_eff(λ) = g + Tᵨ k²` has no real `k`
wherever `λ m_eff(λ) < g`, with `m_eff = mᵨ + μλr/(λr − λ)`. That set
contains the negative-effective-mass interval
`ωr < ω < ωr √(1 + μ/mᵨ)`. With the fluid, divide by `k t`: for fixed
`ω ≠ ωr`,
`G(k) = λ/(k tanh kh) + λ m_eff − g − Tᵨ k²` decreases strictly, since
`k tanh kh` increases. It goes from `+∞` as `k → 0` to `−∞` as `k → ∞`
provided `Tᵨ > 0`. With `Tᵨ = 0`, `G → λ m_eff − g`, and there is no
real `k` wherever `λ m_eff ≥ g`: the mass-loaded cut-off. For `Tᵨ > 0`,
every `ω ≠ ωr` therefore has exactly one real `k > 0`, at any depth, and
the fluid added mass `1/(k t)` closes the dry gap. At `ω = ωr` the
resonator row forces `η = 0`, so there is no `k` mode. The statement
concerns propagating modes; evanescent roots `k = iκ` exist at every
`ω`. The test asserts that the upper branches for `ωr = 10` and
`ωr = 20` lie in the negative-mass interval, with `m_eff < 0`, and are
propagating FE modes within 1%.

**Method.** The potential is eliminated as for the bare membrane. That
leaves `(Kr − iωCr − ω²Mr) x = 0` on `x = (η, q)`, with the null-space
basis of `∫η = 0`. For `C = 0` the pencil is symmetric and is solved
densely. In addition to the bare-membrane block checks, the test requires
that the field does not couple to `ϕ` (`Kϕq = Cϕq = 0`). The `k` sector
holds four modes: two branches, each as a cos/sin pair. They are the four
eigenvectors with the largest `Mr`-weighted projection onto the nodal
`cos kx` and `sin kx` in `η` and in `q`, and each captures more than
0.999. The fifth best-captured mode captures less than 1e-3, i.e. the
sector is complete. The lower and upper branches are the smallest and
largest of the four.

**Results** (`g = 9.81`, `mᵨ = 0.05 m`, `Tᵨ = 0.25 m³/s²`, `L = 1 m`,
`k = 2π`, `n = 1 /m`, `M = 51.25 kg`, `ρw = 1025`, so `μ = 0.05 m`;
`K = M ωr²`). The bare-membrane frequency is 9.68 rad/s (deep). The
tables give the relative errors `(ω_h − ω)/ω` and the rates
`log₂(e_h/e_{h/2})`.

P1, deep (`kh = 3`, `ny = nx/2`):

| nx | ωr=10 ω₋ | rate | ωr=10 ω₊ | rate | ωr=5 ω₋ | rate | ωr=5 ω₊ | rate | ωr=20 ω₋ | rate | ωr=20 ω₊ | rate |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | 1.601e-2 | – | 1.652e-2 | – | 1.717e-3 | – | 3.101e-2 | – | 2.678e-2 | – | 5.843e-3 | – |
| 16 | 4.064e-3 | 1.978 | 4.002e-3 | 2.045 | 4.396e-4 | 1.966 | 7.639e-3 | 2.022 | 6.644e-3 | 2.011 | 1.428e-3 | 2.033 |
| 32 | 1.020e-3 | 1.995 | 9.923e-4 | 2.012 | 1.105e-4 | 1.992 | 1.902e-3 | 2.006 | 1.657e-3 | 2.003 | 3.550e-4 | 2.008 |
| 64 | 2.551e-4 | 1.999 | 2.476e-4 | 2.003 | 2.767e-5 | 1.998 | 4.751e-4 | 2.001 | 4.141e-4 | 2.001 | 8.862e-5 | 2.002 |
| 128 | 6.379e-5 | 2.000 | 6.186e-5 | 2.001 | 6.920e-6 | 1.999 | 1.187e-4 | 2.000 | 1.035e-4 | 2.000 | 2.215e-5 | 2.001 |

P2, deep:

| nx | ωr=10 ω₋ | rate | ωr=10 ω₊ | rate | ωr=5 ω₋ | rate | ωr=5 ω₊ | rate | ωr=20 ω₋ | rate | ωr=20 ω₊ | rate |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 2.260e-3 | – | 2.155e-3 | – | 2.504e-4 | – | 4.169e-3 | – | 3.662e-3 | – | 7.554e-4 | – |
| 8 | 1.565e-4 | 3.852 | 1.490e-4 | 3.854 | 1.728e-5 | 3.857 | 2.883e-4 | 3.854 | 2.530e-4 | 3.855 | 5.259e-5 | 3.845 |
| 16 | 1.006e-5 | 3.960 | 9.588e-6 | 3.958 | 1.108e-6 | 3.963 | 1.854e-5 | 3.959 | 1.626e-5 | 3.960 | 3.389e-6 | 3.956 |
| 32 | 6.330e-7 | 3.990 | 6.038e-7 | 3.989 | 6.972e-8 | 3.991 | 1.167e-6 | 3.989 | 1.023e-6 | 3.990 | 2.135e-7 | 3.989 |
| 64 | 3.963e-8 | 3.997 | 3.781e-8 | 3.997 | 4.363e-9 | 3.998 | 7.307e-8 | 3.997 | 6.407e-8 | 3.997 | 1.337e-8 | 3.997 |

Shallow (`kh = 0.3`, `ny = nx/8`), `ωr = 3`:

| nx | P1 ω₋ | rate | P1 ω₊ | rate | nx | P2 ω₋ | rate | P2 ω₊ | rate |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | 7.668e-4 | – | 3.910e-2 | – | 4 | 1.113e-4 | – | 5.117e-3 | – |
| 16 | 1.986e-4 | 1.949 | 9.625e-3 | 2.022 | 8 | 7.649e-6 | 3.864 | 3.487e-4 | 3.875 |
| 32 | 5.009e-5 | 1.987 | 2.397e-3 | 2.006 | 16 | 4.897e-7 | 3.965 | 2.231e-5 | 3.966 |
| 64 | 1.255e-5 | 1.997 | 5.985e-4 | 2.001 | 32 | 3.079e-8 | 3.991 | 1.403e-6 | 3.991 |
| 128 | 3.140e-6 | 1.999 | 1.496e-4 | 2.000 | 64 | 1.928e-9 | 3.997 | 8.782e-8 | 3.998 |

Every branch converges at `O(h^{2p})`; the last rates are within 0.002
(P1) and 0.003 (P2) of `2p`. All errors are positive. Unlike the bare
membrane, this is not asserted: the upper branch has infinitely many
eigenvalues below it (the lower branch accumulates at `λr⁻`), so the
min–max argument does not apply to it.

**Error budget near the resonance.** For P1 on a uniform periodic mesh
every reduced block is circulant. The discrete `k` mode is then the same
Fourier mode in `η` and `q`, and the resonator terms are exact: they act
on `q` and `η` through the same `Γ` mass matrix. Both discrete branches
therefore solve the exact relation with discrete host coefficients
`A′_h ≈ A′ = 1/(k t) + mᵨ` and `Ω′²_h ≈ Ω′² = g + Tᵨ k²` (per unit `k t`).
The test recovers `(A′_h, Ω′²_h)` from the two branches and reproduces
the bare-membrane discrete frequency `Ω′_h/√A′_h` (`rtol = 1e-10`,
observed ≤ 2e-14). At `nx = 16`, `δA′/A′ = −9.6e-3` and
`δΩ′²/Ω′² = +6.5e-3`. Linearising,

```text
δλ = (δΩ′² − λ δA′) / (A′ + μ λr²/(λr − λ)²).
```

The resonator term makes the denominator grow as `λ → λr`. Near
resonance the frequency error is therefore attenuated, by
`χ = A′/(A′ + μλr²/(λr − λ)²)` relative to a host with the same coefficient
errors: `χ = 0.025` for the `ωr = 5` lower branch (`|λ − λr|/λr = 0.08`),
`0.011` for the shallow `ωr = 3` lower branch, and `0.26` for the `ωr = 20`
upper branch. The formula reproduces the observed branch errors to
≤ 1.3e-2 relative (the second-order remainder; test `rtol = 0.05`).
Quantities derived from `ω` are amplified, not attenuated:
- the resonator amplitude `q/η = λr/(λr − λ)` has relative error
  `λ/|λr − λ| · δλ/λ`, which is 11.9 × for the `ωr = 5` lower branch;
- the decay rate `γ ∝ 1/((1 + a)(λr − λ)² + b λr²)` is more sensitive to
  `λ` near resonance, but stays bounded (its denominator is ≥ `b λr²`);
- the group velocity tends to 0 on the lower branch as `ω → ωr`, so a
  fixed `ω` error maps to an unbounded `k` error.

The oracle itself is well conditioned near the pole. Evaluating
`λr − λ` costs a relative error `eps λ/|λr − λ|`, but `F′` grows like
`b λr²/(λr − λ)²`, so the root moves by only about `eps λ`.

**Limits** (P1, `nx = 16`, deep). The first-order shifts are derived from
`F`; their remainders are `O(μ)` and `O(λ/λr)`. The discrete shift also
carries the `≈ 1e-2` host-coefficient error.
- `n → 0` (`n = 1e-5`, `μ = 5e-7 m`, `ωr = 20`): `δω₋/ω₋ =
  −μλr/(2A′(λr − λ₀))` towards the bare membrane `λ₀ = Ω′²/A′`, and
  `(ω₊ − ωr)/ωr = μλr/(2(λr A′ − Ω′²))` (both `∓1.56e-6`). The
  oracle matches these to ≤ 3.3e-6 relative (test `1e-4`). The discrete
  shifts, taken against the discrete bare membrane and `ωr`, match to
  1.5e-2 (test `0.05`).
- `K → ∞` (`ωr = 200`): the lower branch tends to the bare membrane with
  `mᵨ + μ` (rigidly attached mass), with `δω₋/ω₋ = −μλ₀/(2λr(A′ + μ))`,
  `λ₀ = Ω′²/(A′ + μ)` (`−1.82e-4`). The oracle matches to 1.3e-3 (test
  `1e-2`). The discrete shift against `Membrane(mᵨ + μ)` matches to
  2.4e-2 (test `0.05`).

**Damped field** (`C = 2ζ√(KM)`, `ωr = 10`, P2, `nx = 16`). The quadratic
eigenproblem is linearised with `s = −iω`. Two properties are derived.
- *Passivity.* `Kr` and `Mr` are symmetric positive definite: `g > 0`
  plus the semidefinite spring term, and the fluid added mass with
  `μ > 0`. `Cr` is symmetric positive semidefinite: its quadratic form is
  `(nC/ρw) ∫(q̇ − η̇)² ≥ 0`. From `x*(Kr + sCr + s²Mr)x = 0`, every mode
  has `Re s ≤ 0`. Equality needs `Cr x = 0`, i.e. `q_h ≡ η_h`, and then
  the resonator row gives `λ μ M_Γ q = 0`. That forces `λ = 0`, which `Kr`
  positive definite excludes. So `Im ω < 0` for all modes. Observed: `max Im ω = −2.06e-3`; `Cr`
  asymmetry ≤ 1e-16, minimum scaled eigenvalue −3.5e-16 (thresholds
  1e-14).
- *Small-ζ decay rate.* Implicit differentiation of
  `ω²(1 + a + b Kc/(Kc − ω²M)) − Ω² = 0` at `C = 0` gives
  `γ = −Im ω = ζ√λr b ω⁴/((1 + a)(λr − ω²)² + b λr²)`. Complex
  conjugation maps roots at `C` to roots at `−C` (`(ω, C) → (ω̄, −C)`),
  and the root is simple (`∂F/∂ω > 0` at `C = 0`), so
  `ω(−C) = conj ω(C)`: `Im ω` is odd in `C` and the relative remainder is
  `O(ζ²)`.

`−Im ω_h / γ − 1` is listed below. For ζ ≤ 1e-2 it is dominated by the
FE error of `ω` (≈ 1e-5) times the sensitivity of `γ`; the `O(ζ²)`
remainder appears at ζ = 5e-2 (≈ 1.2 ζ²). The test uses ζ = 1e-3 with
`rtol = 5e-4`.

| ζ | lower | upper |
|---:|---:|---:|
| 1e-3 | +7.2e-5 | −9.2e-6 |
| 1e-2 | −4.6e-5 | +1.4e-5 |
| 5e-2 | −2.9e-3 | +5.9e-4 |

**Error budget (other sources).** Absolute and relative tolerances are
given separately.
- *Oracle:* the bisection agrees with the quadratic roots to ≤ 1e-13 relative.
- *Coefficient recovery and pencil symmetry:* as for the bare membrane
  (≤ 2e-16 and ≤ 5e-16).
- *Bounded test thresholds:*
  - rates `> 2p − 0.25`, and the last rate within `0.03p` of `2p`
    (observed deviation ≤ 0.012 for P1 at `nx = 32` and ≤ 0.042 for P2 at
    `nx = 16`);
  - finest-level caps 1.3–1.5 × the observed errors.

**Sensitivity.** The bounded test fails when the operator is perturbed
as follows:
- the spring coupling `∫ nK/ρw (η v − q v − η ξ)` scaled by 1.01
  (29 failures);
- the resonator inertia scaled by 1.01 (29 failures);
- the dashpot coupling to the host removed (the damped checks fail).

**Limitations.** Covered: uniform `n`, `M`, `K`, `C`; `j = 1`; the 1D
membrane in 2D; positive parameters. Not covered: graded fields,
signed parameters, time domain, plates, and frequencies within
round-off of `ωr`.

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
