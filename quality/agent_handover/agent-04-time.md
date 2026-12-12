# Agent 04 — time-domain verification handover

## Status and reproducibility

- Verification commit: `5b6eadc` (`test: verify transient integration schemes`).
- Its changed files are `test/Simulation/TimeSchemeTests.jl` and `NEWS.md`.
- The existing `test/Simulation/SimulationTests.jl` includes
  `TimeSchemeTests.jl`; no registration change was needed.
- No production code was changed.
- Environment: Julia 1.11.1, macOS ARM64, package project environment.

Focused command from the repository root:

```sh
julia --startup-file=no --project=. test/Simulation/TimeSchemeTests.jl
```

Result: **58 passed, 0 failed**.

Integrated Simulation command:

```sh
julia --startup-file=no --project=. \
  -e 'using Test; include("test/Simulation/SimulationTests.jl")'
```

Result: exit 0; **315 passed, 0 failed, 3 pre-existing broken** (two in
FEOperators and one in point-resonator tests). The included TimeConfig
testset passed 58/58. This was not a full package-suite run.

## Scheme and reference inventory

The test helper builds a one-cell unit interval with a constant P0 field.
Its unit measure gives unit mass, so the scalar equations have no spatial
discretisation error. Initial acceleration is supplied consistently with
the oscillator equation.

| Scheme | ODE | Reference and interval | Refinement and norm |
|---|---|---|---|
| Newmark, γ=0.5, β=0.25 | `ü + (2π)²u = 0` | `u=cos(2πt)`, `[0,1]` | `Δt=1/16, 1/32, 1/64, 1/128`; maximum absolute displacement error over output times |
| Generalized-α, ρ∞=1 and 0.5 | Same | Same | Same |
| All listed schemes | `ü=3` | `u=1.5t²`, `[0,1]` | `Δt=0.1`; maximum absolute displacement error, tolerance `1e-12` |
| All listed schemes | `ü+(2π)²u=0`, zero initial state | `u=0`, `[0,1]` | `Δt=1/16`; exact equilibrium |

Expected temporal rate is 2. The tests require each observed rate to lie in
`(1.8, 2.2)`. Phase and amplitude at `t=0.25` are computed from displacement
and a centered-difference velocity; their expected rates are also 2.

| Scheme | Displacement rates | Phase rates | Amplitude rates |
|---|---|---|---|
| Newmark, γ=0.5, β=0.25 | 1.962, 1.995, 1.999 | 2.016, 2.004, 2.001 | 1.959, 1.990, 1.997 |
| Generalized-α, ρ∞=1 | 1.962, 1.995, 1.999 | 2.016, 2.004, 2.001 | 1.959, 1.990, 1.997 |
| Generalized-α, ρ∞=0.5 | 1.958, 1.990, 1.998 | 1.979, 1.988, 1.993 | 1.955, 1.996, 2.003 |

## Energy and stability evidence

For the unit-mass linear oscillator `ü + c u̇ + k u = F`, average-acceleration
Newmark uses endpoint-average acceleration and velocity. Multiplying the
averaged equation by `Δu = Δt v̄` gives the discrete balance

```text
Eₙ₊₁ − Eₙ = F̄ Δu − c Δt v̄²,
E = 1/2 (v² + k u²).
```

The test reconstructs endpoint velocity and acceleration from the Newmark
kinematic updates. With tolerance `1e-10`, it verifies conservation for the
unforced, undamped oscillator, dissipation work for the damped unforced case,
and input work minus dissipation for a constant-forced damped case. It does
not require monotonic energy in the forced case. Newmark output is also
required to remain finite for `ω Δt = π`; this is a deterministic stress
case, not a general stability-boundary study.

## Open risks and limits

- Generalized-α with `ρ∞=0.5` is checked for temporal accuracy, but its
  algorithmic-energy balance is not established here.
- No restart/checkpoint API was found in `src/` or `test/`.
- Negative and NaN `Δt`, invalid scheme, and invalid `αₕ` inputs are covered
  by constructor tests. Broader finite-parameter validation remains open:
  for example, `Δt=Inf` and non-finite `ρ∞` are not currently rejected by
  `TimeConfig` in `src/IO/ParameterHandler.jl`.
- The scalar ODE tests isolate temporal errors; they do not establish energy
  balance or stability for the fully coupled hydroelastic model.
