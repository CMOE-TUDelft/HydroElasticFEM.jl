# Agent 05 — scientific verification handover

## Status and scope

Implemented one independently referenced static membrane verification case
and registered it in `test/runtests.jl`. The case checks the assembled
membrane stiffness and distributed-load path; it does not verify fluid
coupling, transient behavior, or higher-dimensional membranes.
Implementation and initial handover were committed as `8dc460b`
(`Add membrane manufactured-solution verification`).

Changed files:

- `verification/membrane_convergence.jl` — standalone solver and convergence
  report.
- `test/Verification/MembraneManufacturedSolutionTests.jl` — focused test.
- `test/runtests.jl` — coordinator-owned test registration.
- `verification_catalogue.md` — equation, oracle, convergence design,
  existing relevant checks, and scope limitations.

No production source changes or published-benchmark claims were made.

## Independent problem and oracle

On `0 < x < L`, impose `u(0)=u(L)=0` and solve

```text
-Tᵨ u'' + g u = q.
```

The package weak form is `∫(g v u + Tᵨ v' u') dx = ∫qv dx`. For positive
`g` and `Tᵨ`, the independently derived exact solution is

```text
u(x) = (q/g) * (1 - cosh(λ*(x - L/2))/cosh(λ*L/2)),
λ = sqrt(g/Tᵨ).
```

The script evaluates the L2 error against this closed form, not a second
package solve. Linear elements use quadrature degree `2*order+2`; the
refinement sequence is `nel = (4, 8, 16)`, at fixed `L=Tᵨ=g=q=1`. The
expected L2 rate is 2. The test requires decreasing finite errors and both
observed rates above 1.7, allowing modest pre-asymptotic variation while
excluding a clearly suboptimal trend. Measured rates were 2.0022 and 2.0005.

## Reproducibility and evidence

From the repository root:

```sh
julia --project=. -e 'include("test/Verification/MembraneManufacturedSolutionTests.jl")'
julia --project=. verification/membrane_convergence.jl
```

Focused test: **5 passed, 0 failed/errors**. Standalone report:

```text
nel       L2 error          observed rate
4         0.0049695503068621525  -
8         0.0012405146341970654  2.0022
16        0.0003100139735318644  2.0005
```

Inputs and refinement sequence are fixed; no randomness or external data is
used. The test is registered through `test/runtests.jl`. `git diff --check`
passed after implementation.

## Remaining work and limitations

- Extend to beam modes or additional membrane cases only after independently
  deriving compatible forcing and boundary conditions.
- Fluid potential-flow and coupled hydroelastic manufactured solutions,
  temporal convergence, and literature benchmark provenance remain open.
- The catalogue distinguishes existing analytical/consistency tests from
  independent verification; their inclusion is not a new verification claim.
