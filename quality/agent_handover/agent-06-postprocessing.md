# Agent 06 — post-processing and scientific regression handover

## Status

- Work committed on branch `tests/refactoring` as `38aa846`
  (`Add post-processing scientific regression tests`).
- Scope is limited to post-processing test coverage and benchmark metadata.
- No production post-processing implementation was changed.
- The existing Liu benchmark remains an integration/plausibility test, not a
  new independently verified scientific oracle.

## Changed files

- `test/PostProcessing/WaveDecompositionTests.jl`
- `test/PostProcessing/CoefficientsTests.jl`
- `test/PostProcessing/PostProcessingTests.jl`
- `test/PostProcessing/PostProcessingBenchmarkManifest.jl`
- `quality/agent_handover/agent-06-postprocessing.md`
- `quality/agent_handover/README.md`
- `quality/integration_log.md`

## Focused command and evidence

```sh
julia --startup-file=no --project=. test/PostProcessing/PostProcessingTests.jl
```

The command exited successfully. It reported:

- 59/59 wave-decomposition assertions passing.
- 31/31 reflection/transmission/absorption assertions passing.
- 90 assertions total passing.

The suite uses deterministic synthetic plane-wave fields and double-precision
Julia linear algebra.

## Property and oracle coverage

The tests now cover:

- exact recovery of incident and reflected complex amplitudes;
- pure incident, pure reflected, pure transmitted, and zero-amplitude fields;
- phase-shifted reflection and transmission coefficients;
- pure and energy-conserving mixed R/T cases;
- raw-vector and callable-field coefficient paths;
- reconstruction residual and residual/fit consistency;
- wrong-wavenumber and mixed-frequency residual diagnostics;
- degenerate probe spacing and condition-number rejection;
- group-velocity limits and independent dissipation-flux formulas.

Analytic formulas are the oracle for synthetic cases. They test sign,
direction, normalisation, and coefficient definitions independently of the
same formula used to generate R/T from a synthetic field; mixed-frequency
and wrong-wavenumber cases verify that residual/fit diagnostics detect data
that cannot be represented by the selected mode.

## Benchmark manifest and tolerance budget

`PostProcessingBenchmarkManifest.jl` stores compact synthetic benchmark
metadata: package/version, source, commit placeholder, deterministic
coordinates and amplitudes, and tolerances. The values are explicitly labeled
as analytical synthetic references, not published or measured scientific
truth.

Tolerances are intentionally tight for exact synthetic fields:

- amplitude and coefficient recovery: absolute `1e-9`;
- reconstruction residual: below `1e-10`;
- wrong-frequency or wrong-wavenumber residual: above `1e-2` or `1e-3`;
- floating-point pairwise formulas use the existing suite-level approximations.

## Dependencies

Agent 06 depends on the existing geometry, physics, and assembly work for
end-to-end solver context, but its new focused tests operate directly on
`HydroElasticFEM.PostProcessing` and require no external mesh or solve.

## Open risks and limitations

- No independently sourced and frozen publication/reference end-to-end
  post-processing benchmark was added. Existing scripts such as the Liu
  benchmark provide scientific integration cases, but the current reference
  ranges are coarse or mesh-dependent and are not suitable to bless as exact
  reference values without further provenance and convergence evidence.
- The manifest's commit field is intentionally not pinned by the test; it
  records synthetic provenance, not a solved reference.
- A near-degenerate probe layout is only checked through the existing
  condition-number test; continuous spacing sweeps and a complete
  two-gauge/three-gauge round trip remain optional extensions.
- Full-suite and macOS ARM64 Gmsh behavior were not rerun as part of this
  handover; the focused post-processing command passed.
