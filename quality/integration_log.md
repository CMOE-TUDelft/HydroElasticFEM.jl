# Integration log and ownership contract

Baseline commit `631674b099099aeb4a9cab57391db0a639bbf0a2`,
branch `tests/refactoring`. Stage A made no production changes. Stage B is
in progress: available test/CI work from agents 01, 02, 03 and 07 is
integrated in the coordinator working tree; work for agents 04–06 has not
been supplied. Agents 01–03 have now committed their work on their own
branches; no merge/integration commit has been created in this checkout.

| Agent | Branch | Proposed sibling worktree | Primary writable files |
|---|---|---|---|
| 00 | `tests/refactoring` | existing checkout | `quality/`; integration and shared registration |
| 01 | `test/quality-01-geometry` | `HydroElasticFEM.jl.worktrees/quality-01-geometry` | `test/Geometry/`; commit `77937a6` |
| 02 | `test/quality-02-physics` | `HydroElasticFEM.jl.worktrees/quality-02-physics` | `test/Physics/`; commit `14e72c2` |
| 03 | `test/quality-03-assembly` | `HydroElasticFEM.jl.worktrees/quality-03-assembly` | `test/Simulation/FEOperatorsTests.jl`, `FESpaceAssemblyTests.jl`; commit `750086b` |
| 04 | `test/quality-04-time` | not supplied | `test/Simulation/TimeSchemeTests.jl`, `ZeroRhsTests.jl`, `SpectralForcingTests.jl`, `test/Membrane/TimeDomain/` |
| 05 | `test/quality-05-verification` | not supplied | new scientific verification files and fixtures |
| 06 | `test/quality-06-postprocessing` | not supplied | `test/PostProcessing/`, `test/examples/` |
| 07 | `test/quality-07-ci` | `HydroElasticFEM.jl.worktrees/quality-07-ci` | CI, coverage tooling and instructions; commit `223f1d1` |

`test/runtests.jl`, directory-level `*Tests.jl` include aggregators,
`Project.toml`, `src/`, shared fixtures and any file not listed are
coordinator-controlled. Agents propose changes in handovers; Agent 00
coordinates registration and conflicting edits. A demonstrated defect may
justify a minimal production fix only after Stage A and owner agreement.
Agent 02 owns `test/Physics/` even where related dynamic tests exist; agents
04 and 05 use new files rather than editing those files without agreement.

## Dependencies and order

1. Gate 0: baseline and ownership agreed; no implementation before baseline.
2. Agents 01, 02, 03 and 07 may work independently from baseline. Geometry
   and physics precede integration of assembly checks that depend on them.
3. Integrate 01, 02, then 03; integrate 07 after registration contract is
   reconciled. Run each handover's focused command after integrating it.
4. Integrate 04 after 02/03; 05 after the relevant 01/02/03/04 interfaces;
   06 after the relevant geometry/physics/assembly and postprocessing
   dependencies. Independent work may be read-only earlier.
5. Run clean full suite and coverage after all accepted handovers.

Each handover must state commit, changed files, dependencies, exact focused
command and output, property/oracle, tolerance budget, deterministic inputs,
registration and open risks. Reject self-comparison as verification,
unexplained loose tolerances, missing registration or masked failures.
Preserve failures and record review disposition.

## Integration events

| Event | Result |
|---|---|
| Agent 01 — geometry | Commit `77937a6`; no separate handover file. Worktree test reviewed, copied, registered and focused-tested. 102 pass / 6 broken or skipped standalone; geometry aggregator 487 / 8. Five new expected-broken validation cases; one Gmsh skip. Details in `agent_handover/agent-01-geometry.md`. |
| Agent 02 — physics | Commit `14e72c2`; `PHYSICS_VERIFICATION.md` copied to `agent_handover/agent-02-physics.md`; 34 independent operator/modal assertions pass. Registered in `PhysicsTests.jl`. |
| Agent 03 — assembly | Commit `750086b`; no separate handover file. Worktree diff reviewed and applied. In the coordinator checkout, FE operators 36 pass / 2 broken, resonator 10 / 1 broken, FE spaces 54 pass. Three known expected-broken assertions are explicitly recorded. |
| Agent 07 — CI/coverage | Commit `223f1d1`. Tooling checks 8/8 pass; registration reports 52 of 53, with the single obsolete legacy file explicitly excepted. Coverage reports distinguish the estimated source-line denominator from raw counters. |
| Focused integrated tests | Geometry aggregator: 487 pass / 8 broken. Physics aggregator: 600 pass. FE-space assembly: 54 pass. Coverage tooling and registration checks pass. |
| Full integrated suite | `julia --startup-file=no --project=. -e 'using Pkg; Pkg.test(; coverage=true, julia_args=["-O1", "--startup-file=no"])'`: 1,648 passed, 0 failed/errors, 12 broken; 7m27.3s testset time, 464.62s real. The 12 broken results comprise baseline 3 plus 8 new expected-broken cases and one additional macOS ARM64 Gmsh skip. CoverageTools estimated 1,910/2,366 lines (80.73%). This includes available agents 01/02/03/07 only. |
| Agent 06 — post-processing | Commit `38aa846`; Agent 06 handover registered under `quality/agent_handover/agent-06-postprocessing.md`. Post-processing suite: 90 pass; synthetic analytic cases cover component phase/amplitude, pure and mixed coefficients, reconstruction residual, wrong-wavenumber/mixed-frequency rejection and degenerate probe layouts. No production implementation changed. |
| Agent 04 — time domain | Commits `5b6eadc`, `872c1f6`; handover in `agent_handover/agent-04-time.md`. Updated TimeScheme tests: 64 pass. Simulation aggregator: 321 pass / 3 pre-existing broken, 0 failures. Includes an explicitly labelled same-operator/Gridap consistency comparison, independent oscillator references, and a derived average-acceleration energy/work balance for Newmark and generalized-α only at `ρ∞=1`. |
| Remaining agents | Agent 05 work has not been supplied; full programme Stage B remains incomplete pending that handover. Agent 06 is complete for synthetic and energy-flux verification, with publication-level end-to-end provenance explicitly left open. |
