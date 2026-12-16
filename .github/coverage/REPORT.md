# Test-suite and line-coverage report

This file records measured test counts, wall times and line coverage, with
the commands and environments that produced them. Counts change whenever
tests are added and differ by platform, so other documents point here
instead of quoting them. The local commands for the tests, the static
checks and the coverage report are in
[CONTRIBUTING.md](../../CONTRIBUTING.md).

## Test counts

Measured on 2026-12-16 on macOS ARM64 (Apple M4 Pro), one thread: Julia
1.11.1 with coverage and the ignored root manifest (Gridap 0.20.7,
GridapGmsh 0.7.4, WaveSpec 0.3.1), and Julia 1.10.14 on a clean copy with a
fresh manifest (Gridap 0.20.12, GridapGmsh 0.7.4, WaveSpec 0.3.3):

```sh
JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 julia --startup-file=no --project=. \
  -e 'using Pkg; Pkg.test(; julia_args=["-O1", "--startup-file=no"])'
```

| Platform | Julia | Passed | Failed/errors | Broken/skipped | Testset time | Command time |
|---|---:|---:|---:|---:|---:|---:|
| macOS ARM64, coverage | 1.11.1 | 2,370 | 0 | 4 | 7m22.0s | 469.5s |
| macOS ARM64, Gridap 0.20.12 | 1.10.14 | 2,370 | 0 | 4 | 5m57.8s | 372.8s |

GitHub-hosted CI on 2026-12-15 (Gridap 0.20.12), before the sloshing and
resonator-loaded dispersion cases were added:

| Job | Julia | Passed | Failed/errors | Broken/skipped |
|---|---:|---:|---:|---:|
| ubuntu-latest | 1.10, 1.11 | 2,172 | 0 | 1 |
| macos-latest | 1.10, 1.11 | 2,099 | 0 | 4 |

Every platform has one expected-broken assertion: the minus-side trace in
`test/Geometry/PlateInterfaceSkeletonSpikeTests.jl`. On macOS ARM64 the
GridapGmsh domain and Liu benchmark tests are also skipped (three skip
records, 73 assertions that run and pass on Linux) because of an upstream
JIT crash. Expected-broken checks and skips are not passing validation.

## Wall time per top-level include

Each include of `test/runtests.jl` was timed in one Julia 1.11.1 process,
in suite order, at `-O1`, one thread, without coverage, on an otherwise
idle machine (2026-12-16). Times include first-call compilation, so an
include that runs after another one that compiled the same Gridap code is
cheaper than it would be standalone.

| Top-level include | Wall time [s] | Passed | Broken |
|---|---:|---:|---:|
| `Geometry/GeometryTests.jl` | 40.3 | 498 | 3 |
| `Physics/PhysicsTests.jl` | 211.2 | 723 | 0 |
| `Simulation/SimulationTests.jl` | 52.5 | 458 | 0 |
| `PostProcessing/PostProcessingTests.jl` | 0.6 | 90 | 0 |
| `UtilitiesTests.jl` | 0.0 | 4 | 0 |
| `Verification/MembraneManufacturedSolutionTests.jl` | 0.9 | 5 | 0 |
| `Verification/PotentialFlowAirySolutionTests.jl` | 1.8 | 5 | 0 |
| `Verification/MembraneDispersionTests.jl` | 2.3 | 98 | 0 |
| `Verification/ResonatorMembraneDispersionTests.jl` | 4.2 | 166 | 0 |
| `Verification/SloshingProductionTests.jl` | 1.9 | 105 | 0 |
| `Membrane/TimeDomain/MemTimeLrmmTests.jl` | 36.2 | 13 | 0 |
| `Membrane/TimeDomain/MemTimeDampingZonePackageTests.jl` | 10.8 | 19 | 0 |
| `examples/EulerBernoulliBeamWeakFormTests.jl` | 4.4 | 18 | 0 |
| `examples/TensionedEulerBernoulliBeamWeakFormTests.jl` | 0.2 | 11 | 0 |
| `examples/KhabakhpashevaBeamJointTests.jl` | 41.3 | 31 | 0 |
| `examples/test_liu_benchmark.jl` | 0.1 | 0 | 1 |
| `examples/test_yago_3d_freq.jl` | 32.7 | 126 | 0 |
| **Total** | **441.4** | **2,370** | **4** |

The same measurement gave 414.2 s on 2026-12-14 (1,821 assertions) and
416.4 s on 2026-12-15 (2,099); includes whose tests did not change vary by
up to 5% between these runs. Each verification include stays under 5 s
inside the suite, because the coupled operators are compiled by the
first verification file that uses them; standalone, the sloshing and
resonator-loaded dispersion files take about 25 s each.

## Static checks

CI runs three static checks before the tests, on every job:
`check_registration.jl` (every test file is reachable from
`test/runtests.jl`; random-number calls take an explicit seeded RNG),
`check_helper_collisions.jl` (no two files of the suite define the same
global name) and `check_process_refs.jl` (tracked content contains no
development-process references). Their exceptions, each with a reason, are
in [`allowlist.toml`](allowlist.toml), and `test_tooling.jl` tests each
check on synthetic passing and failing inputs. On 2026-12-16 the checks
registered 58 of 58 test files, checked 66 suite files (test files plus the
`verification/` and `examples/` scripts they include) for unseeded calls and
global-name collisions, and found none; 141 tracked files contain no
development-process references.

## Line coverage

| Date | Platform | Julia | Covered / estimated lines |
|---|---|---:|---:|
| 2026-12-16 | macOS ARM64 | 1.11.1 | 1,994 / 2,427 (82.16%) |
| 2026-12-15 | macOS ARM64 | 1.11.1 | 1,994 / 2,427 (82.16%) |
| 2026-12-13 | Linux ARM64 and x86-64 | 1.11.9 | 1,999 / 2,367 (84.45%) |
| 2026-12-13 | macOS ARM64 | 1.11.1 | 1,921 / 2,366 (81.19%) |

CoverageTools 1.4.2 parses Julia's raw counters and estimates further
uncompiled executable lines from source, so the denominator is approximate
and a source file without a raw `.cov` record may still have run. This is
**line** coverage, not branch coverage. Different platform skips and
dependency resolutions mean the rows are not controlled comparisons. The
per-source reports are [baseline](baseline-line-coverage.md) (1,894 / 2,366,
80.05%, macOS ARM64, Julia 1.11.1, an earlier and smaller suite)
and [final](final-line-coverage.md) (the Linux 2026-12-13 row). CI publishes
`lcov.info` and `coverage-summary.md` from the Ubuntu Julia 1.11 job as the
`line-coverage-julia-1.11-ubuntu` artifact and uploads LCOV to Codecov on a
report-only basis; the tests and the static checks are blocking.

## High-risk uncovered or insufficiently verified paths

The zero counts below are CoverageTools estimates, not proof of
non-execution. They point to tests worth investigating, not coverage
targets.

- `Geometry/GmshDomain.jl`: no raw coverage record on macOS ARM64, where
  the GridapGmsh tests are skipped; `GmshDomain`, `build_triangulations`
  and `validate_gmsh_tags`, including missing tags, are exercised on Linux.
- `Physics/Fluid/PotentialFlow.jl`: estimated zero lines in the legacy
  `damping`, damping-zone stiffness/RHS and prescribed-inlet overloads,
  and time-domain radiation damping. Check flux signs and independent
  analytical boundary-condition cases.
- `Simulation/FEOperators.jl`: estimated zero lines in several direct
  `assemble_mass`, `assemble_damping`, `assemble_residual` and Jacobian
  overloads. Exercise the public overloads with independently derived
  small-system matrices and residuals.
- High line coverage does not establish coupled-operator accuracy,
  transient energy balance, or 3D joint orientation.

## Platform matrix, 2026-12-13

Runs used isolated copies of the test tree and one Julia thread. Linux used
Debian Bookworm containers on Apple Silicon; x86-64 ran under Rosetta
emulation, not on a GitHub-hosted runner. Package caches, concurrent
workloads, emulation and coverage instrumentation differ, so timings are
not performance comparisons.

| Platform | Julia | Passed | Failed/errors | Broken/skipped | Testset time | Command time |
|---|---:|---:|---:|---:|---:|---:|
| macOS ARM64 | 1.10.14 | 1730 | 0 | 12 | 8m19.3s | 734.96s |
| macOS ARM64, coverage | 1.11.1 | 1730 | 0 | 12 | 10m45.1s | 723.15s |
| Linux ARM64 | 1.10.14 | 1803 | 0 | 9 | 11m27.4s | 1123.544s |
| Linux x86-64 emulated | 1.10.14 | 1803 | 0 | 9 | 14m39.6s | 913.252s |
| Linux ARM64, coverage | 1.11.9 | 1803 | 0 | 9 | 14m58.8s | 1395.047s |
| Linux x86-64 emulated, coverage | 1.11.9 | 1803 | 0 | 9 | 17m40.8s | 2134.354s |

Linux Julia 1.10 ARM64 focused runs passed 42/42 Gmsh domain and 22/22 Liu
assertions:

```sh
julia --startup-file=no --project=. -O1 -e 'using Test; @testset "Gmsh domain" begin include("test/Geometry/test_gmsh_domain.jl") end'
julia --startup-file=no --project=. -O1 -e 'using Test; @testset "Liu benchmark" begin include("test/examples/test_liu_benchmark.jl") end'
```

The container image digests were
`sha256:40a62c74bc6500c0bb9e93a5dcbfbedeae89ede3d74a9d7bec72b2964e6bce0e`
for `julia:1.10-bookworm` and
`sha256:d291bad1d6ceb1c41571d50c3f382b9fa3588473d8564ef817675958f2dbb753`
for `julia:1.11-bookworm`. Direct resolved versions were Gridap 0.20.12,
GridapGmsh 0.7.4, WaveSpec 0.3.3, DataFrames 1.8.3, JLD2 0.6.7,
Parameters 0.13.1 and Plots 1.41.10.

## Reproducibility notes

The package manifest is intentionally untracked, so compatibility bounds in
`Project.toml` do not pin the transitive dependency graph; record the Julia
version and resolved package versions with any measurement. The test mesh
fixtures are tracked: SHA-256 of `test/fixtures/meshes/tank2d.msh` is
`e58faff7c354b39cc8dd0e39f32985d7a516cfc2bc1f6252c376bb8edbc9e922`, and of
`tank2d_missing_tags.msh` is
`d70f4b708e9561c555070d002d6619c024fea5f4918746e6178d8b14ddf7e154`. The Liu
benchmark generates its own mesh; the tests download no data.
