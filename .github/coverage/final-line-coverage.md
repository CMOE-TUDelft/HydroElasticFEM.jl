# Line coverage

CoverageTools 1.4.2 estimates executable lines from source as well as Julia counters.
A missing raw .cov record does not prove a file was never executed.
Line estimates can differ from actual executable lines; no branch coverage is measured.

| Source | Covered / estimated lines | Coverage | Raw record |
|---|---:|---:|---|
| `src/AssemblyContexts.jl` | 8 / 8 | 100.00% | yes |
| `src/Geometry/AbstractDomain.jl` | 14 / 14 | 100.00% | yes |
| `src/Geometry/CartesianDomain.jl` | 95 / 104 | 91.35% | yes |
| `src/Geometry/Geometry.jl` | 0 / 0 | n/a | no |
| `src/Geometry/GmshDomain.jl` | 74 / 81 | 91.36% | yes |
| `src/Geometry/IntegrationDomains.jl` | 113 / 116 | 97.41% | yes |
| `src/Geometry/TankDomain.jl` | 359 / 371 | 96.77% | yes |
| `src/Geometry/Triangulations.jl` | 6 / 9 | 66.67% | yes |
| `src/HydroElasticFEM.jl` | 0 / 0 | n/a | no |
| `src/IO/ParameterHandler.jl` | 10 / 10 | 100.00% | yes |
| `src/Physics/CouplingTerms.jl` | 159 / 164 | 96.95% | yes |
| `src/Physics/Fluid/FreeSurface.jl` | 19 / 26 | 73.08% | yes |
| `src/Physics/Fluid/IncidentSea.jl` | 77 / 81 | 95.06% | yes |
| `src/Physics/Fluid/PotentialFlow.jl` | 150 / 232 | 64.66% | yes |
| `src/Physics/Helpers.jl` | 25 / 30 | 83.33% | yes |
| `src/Physics/Physics.jl` | 34 / 68 | 50.00% | yes |
| `src/Physics/Structures/AbstractHydroelasticStructure.jl` | 40 / 50 | 80.00% | yes |
| `src/Physics/Structures/EulerBernoulliBeam.jl` | 39 / 39 | 100.00% | yes |
| `src/Physics/Structures/KirchhoffLovePlate.jl` | 66 / 68 | 97.06% | yes |
| `src/Physics/Structures/Membrane.jl` | 23 / 24 | 95.83% | yes |
| `src/Physics/Structures/PlateConnection.jl` | 29 / 38 | 76.32% | yes |
| `src/Physics/Structures/Resonator.jl` | 66 / 71 | 92.96% | yes |
| `src/Physics/Structures/ResonatorField.jl` | 20 / 33 | 60.61% | yes |
| `src/Physics/Structures/StructuralDampingZone.jl` | 15 / 15 | 100.00% | yes |
| `src/Physics/Structures/TensionedEulerBernoulliBeam.jl` | 25 / 25 | 100.00% | yes |
| `src/Physics/Structures/TimoshenkoBeam.jl` | 42 / 43 | 97.67% | yes |
| `src/PostProcessing/Coefficients.jl` | 26 / 29 | 89.66% | yes |
| `src/PostProcessing/PostProcessing.jl` | 0 / 0 | n/a | no |
| `src/PostProcessing/WaveDecomposition.jl` | 28 / 30 | 93.33% | yes |
| `src/Simulation/FEOperators.jl` | 143 / 260 | 55.00% | yes |
| `src/Simulation/FESpaceAssembly.jl` | 60 / 69 | 86.96% | yes |
| `src/Simulation/SimResult.jl` | 1 / 1 | 100.00% | yes |
| `src/Simulation/Simulation.jl` | 108 / 117 | 92.31% | yes |
| `src/Simulation/SpectralForcing.jl` | 59 / 60 | 98.33% | yes |
| `src/Simulation/SpectralForcingOperator.jl` | 29 / 32 | 90.62% | yes |
| `src/Simulation/simulate.jl` | 28 / 28 | 100.00% | yes |
| `src/Utilities.jl` | 9 / 21 | 42.86% | yes |

Total: 1999 / 2367 estimated lines (84.45%).
