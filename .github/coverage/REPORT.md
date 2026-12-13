# Agent 07: CI and coverage handover

The latest integrated matrix measurements are below. The earlier Agent 07
baseline and partial integration measurements are retained for context.
The current per-file report is [`final-line-coverage.md`](final-line-coverage.md).

## Integrated matrix, 2026-12-13

The tested snapshot includes the coordinator's tracked and untracked changes,
including the Airy verification tests; it is not represented by a single Git
commit. Runs used isolated copies and one Julia thread. Linux used Debian
Bookworm containers on Apple Silicon; x86-64 ran under Rosetta emulation, not
on a GitHub-hosted runner. Package caches, concurrent workloads, emulation and
coverage instrumentation differ, so timings are not performance comparisons.

| Platform | Julia | Passed | Failed/errors | Broken/skipped | Testset time | Command time |
|---|---:|---:|---:|---:|---:|---:|
| macOS ARM64 | 1.10.14 | 1730 | 0 | 12 | 8m19.3s | 734.96s |
| macOS ARM64, coverage | 1.11.1 | 1730 | 0 | 12 | 10m45.1s | 723.15s |
| Linux ARM64 | 1.10.14 | 1803 | 0 | 9 | 11m27.4s | 1123.544s |
| Linux x86-64 emulated, retry | 1.10.14 | 1803 | 0 | 9 | 14m39.6s | 913.252s |
| Linux ARM64, coverage | 1.11.9 | 1803 | 0 | 9 | 14m58.8s | 1395.047s |
| Linux x86-64 emulated, coverage | 1.11.9 | 1803 | 0 | 9 | 17m40.8s | 2134.354s |

The first Linux x86-64 Julia 1.10 attempt was killed during Liu while other
containers ran; its failure is retained in `linux-amd64-110-first.log`. The
cause of the signal was not established. The isolated retry passed.

Linux Julia 1.10 ARM64 focused runs passed **42/42** Gmsh domain and **22/22**
Liu assertions. The Linux suite has nine expected-broken assertions; macOS has
those nine plus three Gmsh/Liu skips. Expected-broken checks and skips are not
passing validation. Both platforms emitted the pre-existing
`_single_frequency_state` method-overwrite warnings.

The legacy Physics FE-space file was compared case by case with its active
Simulation replacement: configuration defaults and overrides, entity
defaults and overrides, three-field mapping, constrained beam mapping, and
weak-form assembly assertions are all retained with current APIs. The obsolete
duplicate was removed, along with its exception. Registration now finds
**55/55** Julia test files; the synthetic registration tests pass 4/4 and the
coverage-tool tests pass 5/5. Static registration is not proof of execution
of conditional includes. The existing resonator random probes remain unseeded.

CoverageTools 1.4.2 estimates **1999/2367 (84.45%)** lines on Linux 1.11;
the ARM64 and x86-64 per-file reports were identical. The macOS 1.11 run
estimated 1921/2366 (81.19%). Different platform skips and dependencies mean
these are not controlled platform comparisons. Estimates include inferred
uncompiled lines and are not branch coverage. CI still runs tests and the
registration check as blocking steps; Codecov and the coverage percentage
remain report-only.

Each package run used:

```sh
JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 julia --startup-file=no --project=. \
  -e 'using Pkg; Pkg.test(; coverage=true, julia_args=["-O1", "--startup-file=no"])'
```

Non-coverage runs omit `coverage=true`. Linux also used
`JULIA_NUM_PRECOMPILE_TASKS=1` for x86-64 and 2 for the ARM64 Julia 1.10 run.
Focused Linux Gmsh/Liu commands were:

```sh
julia --startup-file=no --project=. -O1 -e 'using Test; @testset "Gmsh domain" begin include("test/Geometry/test_gmsh_domain.jl") end'
julia --startup-file=no --project=. -O1 -e 'using Test; @testset "Liu benchmark" begin include("test/examples/test_liu_benchmark.jl") end'
```

The multi-platform image digests were
`sha256:40a62c74bc6500c0bb9e93a5dcbfbedeae89ede3d74a9d7bec72b2964e6bce0e`
for `julia:1.10-bookworm` and
`sha256:d291bad1d6ceb1c41571d50c3f382b9fa3588473d8564ef817675958f2dbb753`
for `julia:1.11-bookworm`.
Package 0.1.4's compatibility is unchanged. Direct resolved versions were
Gridap 0.20.12, GridapGmsh 0.7.4, WaveSpec 0.3.3, DataFrames 1.8.3,
JLD2 0.6.7, Parameters 0.13.1 and Plots 1.41.10. The Linux x86-64 root
manifest SHA-256 values were
`7198ab3066d71618b52089f5a64f95e35ffc84ad3d8ba8a04dcbc9339eaf7dc4`
(Julia 1.10) and
`f410e9b00d75bd3acd9c99e6a3200f23702b125f13d85e4eccf368fbade7cda9`
(Julia 1.11). Snapshot manifests, logs and LCOV reports are in the session
`files/` directory, under `linux-*`, `macos-*`, and their matching `.log`
files. No remote CI run is claimed.

## Historical baseline and partial integration

## Context and reproducibility

- Baseline: `631674b099099aeb4a9cab57391db0a639bbf0a2`,
  branch `test/quality-07-ci`. No production or package-test files changed.
- Julia 1.11.1, Darwin arm64 (Apple M4 Pro), `JULIA_NUM_THREADS=1`;
  `JULIA_PETSC_LIBRARY` was set. Other worktrees were active concurrently.
  The local Julia depot and registry cache were reused; this is not a clean
  depot or a hermetic network reproduction.
- Package 0.1.4 supports Julia 1.10 and 1.11, Gridap 0.20,
  GridapGmsh 0.7.4 and WaveSpec 0.3.1-compatible versions. The untracked root
  manifest resolved Gridap 0.20.12, GridapGmsh 0.7.4, WaveSpec 0.3.3,
  DataFrames 1.8.3, JLD2 0.6.7, Plots 1.41.10 and Parameters 0.13.1.
  Its SHA-256 was
  `58cf0f25e35eedf280b149bc33adaa01d9bd87da01e6a25953d794492ea4fcba`
  for both runs. Pkg also created its temporary test environment.
- CoverageTools 1.4.2 with JuliaSyntax 1.0.2 processed both runs. The tool
  manifest SHA-256 was
  `a4b1f6aea98cea835196a958deca5e46b5ae30b6df95d9b2bcc138102430d928`.
  Both manifests are intentionally untracked; compat alone does not pin the
  full transitive dependency graph.
- Linux and Julia 1.10 were not available locally. The existing CI matrix
  still runs Julia 1.10/1.11 on Ubuntu/macOS; its coverage job is Ubuntu 1.11.

The test fixtures are version-controlled: SHA-256 of
`test/fixtures/meshes/tank2d.msh` is
`e58faff7c354b39cc8dd0e39f32985d7a516cfc2bc1f6252c376bb8edbc9e922`,
and of `tank2d_missing_tags.msh` is
`d70f4b708e9561c555070d002d6619c024fea5f4918746e6178d8b14ddf7e154`.
Liu generates a mesh locally; no downloaded test data was identified.

## Commands and outcomes

The same package sources and resolved root manifest were used for each run.
Before the second run, `CoverageTools.clean_folder("src")` removed only old
coverage files. The timed command for each run was:

```sh
export JULIA_NUM_THREADS=1
/usr/bin/time -p julia --startup-file=no --project=. -e \
  'using Pkg; Pkg.test(; coverage=true, julia_args=["-O1", "--startup-file=no"])'
```

| Measurement | Baseline | Agent 07 branch head | Integrated 01/02/03/07 |
|---|---:|---:|---:|
| Passed / failed or errored / broken | 1470 / 0 / 3 | 1470 / 0 / 3 | 1648 / 0 / 12 |
| Julia testset time | 6m31.9s | 6m13.3s | 7m27.3s |
| Whole command, real | 494.61s | 386.06s | 464.62s |
| Estimated line coverage | 1894/2366 (80.05%) | 1894/2366 (80.05%) | 1910/2366 (80.73%) |

These are instrumented runs, not benchmark timings. The agent branch baseline
included approximately 88 seconds of package precompilation; the agent branch
final used warm caches. The integrated run used warm package caches and
included new geometry, physical-operator, FE-assembly and FE-space tests.
Concurrent system load differs, so elapsed-time changes are not evidence of
a speedup. CoverageTools estimates executable lines from source and raw
counters; the denominator is approximate and no branch coverage is measured.
Coverage increased by 16 estimated hit lines in the integrated run; this is
diagnostic, not a quality target.

The branch baseline combines two platform skips (Gmsh and Liu on macOS ARM64)
and one expected-broken interface-trace assertion. The integrated run
contains five new expected-broken geometry validation checks, three new
expected-broken assembly checks, and an additional Gmsh skip, for 12 broken
results total. The run also emitted the two pre-existing method-overwrite
warnings for `_single_frequency_state`. The Linux jobs are needed for the
Gmsh and Liu cases.

Focused tooling validation:

```sh
julia --startup-file=no --project=.github/coverage .github/coverage/test_tooling.jl
julia --startup-file=no .github/coverage/check_registration.jl
```

The tooling tests passed 3/3 registration and 5/5 coverage checks. They use
temporary synthetic files to check a reachable test, missing registrations,
missing includes, missing raw coverage, and the LCOV/report outputs; no
scientific numeric tolerance applies. Agent 07's branch found 50 of 51 Julia
test files by literal include traversal; after integrating agents 01–03, the
same checker finds 52 of 53. It does not prove execution through conditional
or dynamic includes. At that time the unregistered
`test/Physics/FESpaceAssemblyTests.jl` imports an obsolete module; the active
`test/Simulation/FESpaceAssemblyTests.jl` is registered.

Local report commands are in [CONTRIBUTING.md](../../CONTRIBUTING.md). The
per-source [baseline](baseline-line-coverage.md) and
[final](final-line-coverage.md) reports capture baseline and integrated
results respectively. CoverageTools augments
Julia's raw counters with estimated executable lines, including files with no
raw `.cov` record. Its denominator is approximate and a missing record does
not prove a file never ran. This is **line**, not branch, coverage. The
coordinator's Stage A 96.58% ratio counted only emitted raw numeric counters,
so it is not comparable to the estimated 80.05% baseline and 80.73% integrated
results reported here.

CI uploads `lcov.info` and `coverage-summary.md` as
`line-coverage-julia-1.11-ubuntu`; Codecov remains report-only, while test,
registration, report generation and artifact upload failures fail the job.
The benchmark workflow is already separate and non-blocking. No scientific
tests were moved out of the default suite.

This session's complete logs, LCOV files and resolved root manifest are under
`/Users/ocolomesgene/.copilot/session-state/dc75306c-7e79-42b1-8a7f-f1fcb8a21e09/files/`:
`agent07-baseline-test.log`, `agent07-final-test.log`,
`agent07-baseline-lcov.info`, `agent07-final-lcov.info`, and
`agent07-manifest.toml`.

## High-risk uncovered or insufficiently verified paths

The zero counts below are CoverageTools estimates, not proof of
non-execution. They point to tests worth investigating, not coverage targets.

- `Geometry/GmshDomain.jl`: no raw coverage record on this platform;
  `GmshDomain`, `build_triangulations`, and `validate_gmsh_tags` depend on
  the skipped platform-specific tests. Linux Gmsh tests, including missing
  tags, have since passed as described above.
- `Physics/Fluid/PotentialFlow.jl`: estimated zero lines in the legacy
  `damping`, damping-zone stiffness/RHS and prescribed-inlet overloads,
  and time-domain radiation damping. Check flux signs and independent
  analytical boundary-condition cases.
- `Simulation/FEOperators.jl`: estimated zero lines in several direct
  `assemble_mass`, `assemble_damping`, `assemble_residual` and Jacobian
  overloads. Exercise the public overloads with independently derived
  small-system matrices and residuals.
- High line coverage does not establish coupled-operator accuracy, transient
  energy balance, or 3D joint orientation. The existing coarse benchmark
  checks are not a substitute for independent scientific validation.

## Coordinator actions

1. Agent 02 owns `test/Physics/ResonatorFieldTests.jl`: its five `randn`
   energy probes are unseeded. Give them a fixed local RNG and verify the
   existing assertions without broadening tolerances. This worktree does not
   edit that owned file or the coordinator-controlled `Project.toml`.
2. Reconcile registration if further agents' test files are integrated.
   Do not equate reported line coverage with branch coverage or scientific
   validation.
