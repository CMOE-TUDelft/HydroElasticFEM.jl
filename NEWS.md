# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added
- Verification of the coupled frequency-domain operator against the exact dispersion relation of a floating membrane, `ω²(1 + mᵨ k tanh kh) = (g k + Tᵨ k³) tanh kh`, on a cell periodic in x (`test/Verification/MembraneDispersionTests.jl`, full sweep in `verification/membrane_dispersion_convergence.jl`). The matrices `K`, `C`, `M` are read from the operator that `build_problem` assembles, and the eigenvalue of the `k = 2π/L` mode converges from above at the theoretical rate `h^(2p)` (observed 2.000 for P1 and 3.998 for P2) in deep (`kh = 3`) and shallow (`kh = 0.3`) water. With `mᵨ = Tᵨ = 0` it recovers `ω² = g k tanh kh`, and the `FreeSurface` path gives the same discrete eigenvalue for `βₕ = 0.5` and `βₕ = 1`.
- Analytical transient-solver verification for Newmark and generalized-alpha: equilibrium, exact constant-acceleration forcing, second-order oscillator convergence, phase and amplitude error, stability, and discrete energy/work balance.
- Generalized-α amplification-matrix verification for `ρ∞ ∈ {0, 0.5, 0.8, 1}` (`test/Simulation/TimeSchemeTests.jl`): one package step on `ü + ω²u = 0` equals the hand-derived `A(ωΔt)`; the spectral radius tends to `ρ∞` at the derived rate `(ωΔt)^(-2/3)`, equals `1 − (1−ρ∞)³/(2(1+ρ∞)³)(ωΔt)⁴ + O((ωΔt)⁶)` at small `ωΔt`, and the relative period error converges at second order with the derived coefficient.
- `ResonatorField`, a homogenised field of mass-spring-damper resonators with number density `n(x)` (per unit length on line structures, per unit area on plates) on any host structure in 2D or 3D: a field `q` on the host's surface with inertia `∫ nM/ρw q̈ ξ`, spring `∫ nK/ρw (q − η)(ξ − v)` and dashpot `∫ nC/ρw (q̇ − η̇)(ξ − v)` (symmetric; frequency and time domain). `M`, `K`, `C` and `n` may be functions of position (graded populations). `effective_mass_density(rf, ω)` returns the added dynamic mass. Validated against the exact effective-mass dispersion relation of a resonator-loaded floating beam, against a `ResonatorArray` of spacing `a = 1/n` (second-order convergence), and in 3D (plate + field equals beam + field to round-off), `test/Physics/ResonatorFieldTests.jl`.
- `TensionedEulerBernoulliBeam`, a structural model combining membrane pre-tension stiffness with Euler-Bernoulli bending stiffness (governing equation `m·ηₜₜ + EI·Δ²η - ∇·(T∇η) = p`). Reduces exactly to `Membrane` when `EIᵨ = 0` and to `EulerBernoulliBeam` when `Tᵨ = 0`, verified at the assembled-matrix level. Supports the same `JointRotationalSpring` connections as `EulerBernoulliBeam`.
- `AbstractHydroelasticStructure`, a shared base type for `Membrane`, `EulerBernoulliBeam`, and `TensionedEulerBernoulliBeam` that factors out their common `mass`, hydrostatic `stiffness`, `rhs`, and stiffness-proportional Rayleigh `damping` weak forms. New structures following this pattern now only implement `mass_density`, `damping_parameter`, and `stiffness_operator` (see the "Shortcut for standard hydroelastic structures" note in the "Adding a New Structure" guide).
- `examples/FloatingTensionedBeamExample.jl`, comparing `Membrane`, `EulerBernoulliBeam`, and `TensionedEulerBernoulliBeam` under identical wave conditions.
- `get_integration_domains` stores `:dΓlateral` / `:nΓlateral` for the lateral walls of 3D tanks. Since [PR#59](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/59).
- `TimeConfig.scheme` selects the time integrator: `:generalized_alpha` (default, `ρ∞`) or `:newmark` (`γ`, `β`). Since [feat/time-scheme-newmark](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/tree/feat/time-scheme-newmark).
- Optional `mask` field in `PrescribedInletPotentialBC` to weight the forcing pointwise (e.g. apply it only on the generation part of a wall). Since Since [PR#60](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/60).
- `PrescribedInletPotentialBC(quantity = :velocity)`: prescribes the Neumann flux `∂ₙϕ = v_in ⋅ n` from an incident velocity vector, e.g. on 3D inlet and lateral walls. Since [PR#60](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/60).
- `JointLineDomain`, line joints on 3D plates: structure-skeleton facets on the given segments are split off into a joint skeleton with its own measure and normal, and removed from the C/DG skeletons. Misaligned or overlapping segments are rejected. Since [PR#61](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/61).
- `hinge_grid` returns the interior connection lines of an `nfx × nfy` floater array as a `JointLineDomain`. Since [PR#61](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/61).
- `AbstractJointDomain`, the common supertype of `JointDomain` and `JointLineDomain`. [PR#61](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/61).
- `KirchhoffLovePlate.joints`: rotational springs (`JointRotationalSpring`, `kᵣ` per unit joint length divided by ρ) on plate line joints declared with a `JointLineDomain`. A free hinge only needs the `JointLineDomain`: its facets are excluded from the C/DG slope-continuity terms. Since [PR#61](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/61).
- `get_integration_domains` also stores each structure's C/DG skeleton data under its `domain_symbol` (`:dΛ_<sym>`, `:n_Λ_<sym>`, `:h_<sym>`), and `skeleton_keys(sym)` returns these keys. Since [PR#62](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/62).
- `time_integration_parameters` and `stabilization_αₕ` helpers in `ParameterHandler`; `stabilization_αₕ` returns `γ/(βΔt)/g · (1-βₕ)/βₕ` for the configured scheme. Since [PR#63](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/63).
- Spike test for coupling two separate plates across a shared edge (`test/Geometry/PlateInterfaceSkeletonSpikeTests.jl`): an interface `SkeletonTriangulation` with the plus side on one plate and the minus side on the other works for traces, gradients, normals and multi-field assembly (go decision for plate connections). Since [PR#68](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/68).
- `StructureConnection` and `TankDomain(structure_connections = …)`: the interface skeleton between two structures that have separate fields, with the plus side always in structure `a` and `n⁺` pointing from `a` to `b`; its measure and normal are stored under the connection's `domain_symbol` / `normal_symbol`. Since [PR#69](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/69).
- `get_integration_domains` also stores each structure's C/DG skeleton data under its `domain_symbol` (`:dΛ_<sym>`, `:n_Λ_<sym>`, `:h_<sym>`), and `skeleton_keys(sym)` returns these keys. Since [PR#71](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/71).
- `PlateConnection`, a field-less coupling entity between two `KirchhoffLovePlate`s with separate fields across a `StructureConnection`: shear as a spring or rigid (penalty), and rotation as rigid (C/DG slope continuity), free (hinge) or a rotational spring. Since [PR#71](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/71).
- `IncidentSea`, a linear multi-directional Airy sea (from explicit components, a WaveSpec `AiryRealization`, or an `AiryState`) with `incident_elevation`, `incident_potential`, `incident_vertical_velocity` and `incident_velocity` fields for `DampingZoneBC` and `PrescribedInletPotentialBC`, and an optional start-up `ramp`. Since [PR#76](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/76).
- Precomputed spectral forcing: when every time-dependent input comes from one `IncidentSea`, the time-domain operator assembles the forcing once per wave frequency (`F(t) = F₀ + ramp(t) Σ_ω [cos ωt F_c,ω + sin ωt F_s,ω]`, exact). Each step then costs a few sparse vector updates, instead of evaluating every wave component at every boundary quadrature point. Since [PR#76](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/76).
- `StructuralDampingZone` and `ramp_profile`: position-dependent damping zones ("sponges") on `Membrane`, `EulerBernoulliBeam`, `TensionedEulerBernoulliBeam` and `KirchhoffLovePlate` (new `damping_zones` field, default none), to absorb waves at the ends of a structure that models an infinite one. Each zone adds a viscous dashpot `∫ cᵨ σ v ηₜ dΓ`, which absorbs waves of every length, and/or a Kelvin-Voigt term with a space-dependent `τσ(x)`. Both act through the `damping` form, so they work in the frequency and time domain. A Kelvin-Voigt zone reproduces exactly the frequency-domain sponge built from a complex rigidity `EI(1 − iωτσ(x))`. Validated against the exact damped dispersion relation of a plate-covered channel: the damping-induced wavenumber shift is within 0.3 % (tolerance 1 %, `test/Physics/StructuralDampingZoneDispersionTests.jl`). In the time domain a run started on the frequency-domain steady state stays on it up to the (second-order) time-integration error, and on a 3D `KirchhoffLovePlate` (ν = 0, width-uniform forcing) the zone reproduces the 2D beam result to round-off. Since Since [PR#77](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/77).
- `stiffness_operator(s, dom, x, y, weight)`: the elastic operator with every material coefficient (bulk and C/DG skeleton) multiplied by a space function; `weight = nothing` is the unweighted operator. Since Since [PR#77](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/77).
- "Linear Solvers" guide: the default sparse LU, factorization reuse in time domain, and plugging MUMPS/PETSc or Pardiso solvers into `solver` for large 3D problems. Since [PR#78](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/78).
- `ResonatorArray.forced` / `resonator_array(...; forced = true)`: opt-in point forces on the resonator DOFs. When set, `has_rhs_form(ra)` is `true` and `rhs(ra, …)` assembles `Σᵢ δᵢ(Fᵢ ξᵢ⋅ê₁)` with `Fᵢ` read from the resonator field's entry of `rhs_fn`. `Fᵢ` is a dimensional force [N] (resonator rows are not divided by `ρw`, unlike structure rows). Default `forced = false` keeps the previous behaviour (resonator forcing ignored). Since [PR#79](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/79).

### Changed
- `KirchhoffLovePlate`: `has_damping_form` is `true` when the plate has enabled damping zones (still `false` otherwise), and `damping_parameter` returns `0.0`. Since [feat/damping_zone_structure](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/tree/feat/damping_zone_structure).
- CI runs the test suite at `-O1` (`Pkg.test(julia_args = ["-O1"])`). Almost all test time was LLVM optimisation of Gridap's generated code at the default `-O2`: the full suite drops from ~38 min to ~5 min locally with identical results. The duplicated Khabakhpasheva run in `TensionedEulerBernoulliBeamWeakFormTests.jl` was removed (the same case is checked in `KhabakhpashevaBeamJointTests.jl`).
- `Membrane` and `EulerBernoulliBeam` now subtype `AbstractHydroelasticStructure` instead of `Structure` directly. Their assembled weak forms are unchanged; `mass`, `damping`, `stiffness`, and `rhs` are now provided by the shared base type instead of being implemented per-structure. `EulerBernoulliBeam`'s C/DG bending operator and joint-penalty assembly are now shared helper functions (`_eb_bending_stiffness_operator`, `_joint_stiffness_form`), reused by `TensionedEulerBernoulliBeam`.
- `RadiationBC` now supports both frequency-domain and time-domain assembly contexts, fixing issue [#44](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/issues/44). Since [PR#46](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/46).
- Potential-flow boundary conditions fall back to the normal of the measure's own triangulation when no `:nΓ…` key is stored (e.g. `:dΓin`, `:dΓout`). Since [PR#60](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/60).
- `TankDomain{3}` accepts `JointLineDomain` joints; `JointDomain` remains 2D only. Since [PR#61](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/61).
- `KirchhoffLovePlate` reads its skeleton measure, normal and element size from its own `space_domain_symbol` (global `:dΛη`/`:n_Λ_η`/`:h_η` for `:Γη`, unchanged), so several plates with separate fields each get only their own interior facets. Since [PR#62](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/62).
- `TimeConfig.αₕ = nothing` is now computed automatically for time-domain problems with damping zones (previously an error); `αₕ = :auto` opts in for other problems. Problems without damping zones are unchanged. Since [PR#63](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/63).
- `TimeConfig.u0 = nothing` starts the simulation from rest (all initial states zero). Since [PR#63](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/63).
- Space/time forcing functions are resolved once per assembly instead of wrapping every quadrature-point evaluation in `try`/`catch`, which reduces the per-step cost of time-dependent forcing. Behaviour is unchanged. Since [PR#64](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/64).
- Zero body forcing (the default when no `rhs_fn` is given) no longer assembles `∫ v·0` volume and structure integrals at every step, and a problem without any forcing now gets an empty right-hand side instead of an error. Since [PR#65](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/65).
- `ResonatorArray` self and resonator↔structure forms no longer add a dummy `∫(ξ⋅q·0)` integral over the host surface; they are now pure point (Dirac) terms. Since [PR#66](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/66).
- `KirchhoffLovePlate` reads its skeleton measure, normal and element size from its own `space_domain_symbol` (global `:dΛη`/`:n_Λ_η`/`:h_η` for `:Γη`, unchanged), so several plates with separate fields each get only their own interior facets. Since [PR#71](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/71).
- `build_fe_spaces` skips physics entities without fields of their own (e.g. `PlateConnection`). Since [PR#71](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/71).
- Resonator ↔ structure coupling is restricted to the resonators whose `host_domain_symbol` equals the structure's `space_domain_symbol` (`attached_resonators`). With several structures that have separate fields, each resonator couples only to its own structure, and one `ResonatorArray` may span several structures (mixed hosts are now allowed). Since [PR#73](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/73).
- Linear transient residuals now use Gridap's native cached-form algebraic evaluation. HydroElasticFEM only wraps operators when it can additionally replace incident-sea forcing with precomputed spectral vectors. Since [PR#76](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/76).

- Resonator parameter contract. `ResonatorSingle`, `resonator_array` and
  `ResonatorField` raise `ArgumentError` for nonfinite `M`, `K`, `C` or `n`
  and for `ρw ≤ 0` or nonfinite `ρw`; signed and zero `M`, `K`, `C` and `n`
  remain allowed (negative `C` models active, energy-injecting damping).
  `ResonatorSingle.ωn1` is `√(K/M)` or `nothing` when `M = 0` or `K/M < 0`
  (previously `Inf` or a `DomainError` from `sqrt`); an explicit `ωn1` must
  be a finite real value. `resonator_array` checks the length of
  `variable_symbols`, and `effective_mass_density` raises `DomainError` at a
  singular frequency. Function-valued `ResonatorField` parameters are not
  validated pointwise.
- Resonator contract errors. An explicit `ResonatorSingle.ωn1` must also be
  nonnegative and must be `nothing` when `K/M < 0` (it was accepted with any
  sign). The vector `resonator_array` names the offending entry (e.g.
  `K[2]`) and both helpers name the argument whose length differs from `N`.
- `TimeConfig` rejects a nonfinite `Δt` (`Inf` was accepted) and a
  generalized-α `ρ∞` outside `[0, 1]`, including `NaN`, with an
  `AssertionError` that names the value. Gridap clamped such a `ρ∞` (with a
  warning, and passed `NaN` through), while `time_integration_parameters`,
  and so the automatic `αₕ`, used the unclamped value. The docstring states
  the ranges.

### Fixed
- `ResonatorSingle(M = …, K = …)` with a non-real `M` or `K` (e.g. a string,
  `nothing` or a complex number) raised a `MethodError` from the `ωn1`
  default before validation ran; it now raises the contract's
  `ArgumentError` naming the parameter and its value.
- `build_fe_spaces` (and so `build_problem`/`simulate`) rejects a
  `ResonatorArray` that would be the first of several FE fields (e.g.
  `[resonators, structure]`) with an `ArgumentError` that names the array and
  asks for host-first order. Before, Gridap 0.20.7 failed later in assembly
  with `UndefVarError: A not defined` (its `BlockMap` cannot mix the
  `ConstantFESpace` and Lagrangian cell-DOF types). Fields are not reordered,
  so the entity order still fixes the DOF order. A `ResonatorField` may come
  before its host.
- `CartesianDomain` (and `TankDomain`) rejects nonfinite or non-increasing
  bounds, nonpositive lengths and nonpositive cell counts with an
  `ArgumentError`, instead of building an invalid mesh. `ramp_profile`
  rejects a zero, empty or nonfinite `direction` instead of returning `NaN`.
- Documentation: `EulerBernoulliBeam.ωn1` is the first nonzero free-free
  frequency of a uniform dry beam (the docstring said clamped-free), and the
  membrane `mᵨ` has units of metres (the docstring said dimensionless).
- Physics residuals now subtract nonzero Gridap RHS contributions and accept
  absent zero-forcing contributions in single-entity and coupling forms.
- Integration domains not covered by a physics entity (C/DG skeletons such as `:Λη`, damping zones, `:Γlateral`, joints) now use the highest entity quadrature degree instead of 2, so higher-order plate skeletons are no longer under-integrated. Derived measure keys (`:dΓd_i`, `:dΛη_i`, joint measures) use the same value via a new `:default` entry of the degree dictionary instead of a hard-coded 4. Since [PR#59](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/59).
- `build_fe_spaces` builds the resonator `ConstantFESpace`s on the volume `:Ω`. With the default host `:Γη`, assembling resonator terms failed with a Gridap type-instability error. [PR#66](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/66).
- Frequency-domain `build_problem` with a `ResonatorArray` failed in assembly (`Cannot convert ArrayBlock{ComplexF64} to ArrayBlock{Float64}`) because the real stiffness cell data mixed with complex data. Frequency-domain stiffness terms are now complex, and the default zero forcing is `ComplexF64`. Since [PR#74](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/74).
- Switched sign in resonator-structure coupling damping term, force contribution to structure. Since [PR#75](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/75).

## [0.1.2 - 2026-06-17]

### Added

### Changed

### Fixed
- Enabled normal vectors of user-defined domains. Since [PR#40](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/40)

## [0.1.1] - 2026-06-05

### Added
- `GmshDomain` type for hydroelastic simulations on unstructured Gmsh meshes. Boundaries are identified by physical-group names; damping zones are detected automatically from `"damping_in"` / `"damping_out"` groups. Since [feature/gmsh_geometry](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/tree/feature/gmsh_geometry).
- `CartesianDomain{D}` and `TankDomain{D}` are now dimension-generic, replacing the old `TankDomain2D` / `TankDomain3D` specialised types. 3-D sloshing and hydroelastic frequency-domain simulations are now supported. Since [feature/gmsh_geometry](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/tree/feature/gmsh_geometry).
- Liu (2004) floating-beam benchmark on an unstructured Gmsh mesh (`examples/LiuBenchmarkGmsh.jl`). Since [PR#16](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/16).
- `KirchhoffLovePlate` struct and SIPG weak forms (`mass`, `stiffness`, `rhs`) in `src/Physics/Structures/KirchhoffLovePlate.jl`, with validation test against the Timoshenko simply-supported square plate reference. Since [PR#17](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/17).
- `build_kl_tensor` / `build_KL_tensor` helpers for the KL constitutive fourth-order tensor. Since [PR#17](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/17).
- 3-D frequency-domain sloshing example (`examples/YagoBenchmark3DFreq.jl`). Since [PR#17](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/17).
- `TimoshenkoBeam` struct with two-field (`w`, `θ`) formulation and mixed-order interpolation (order 2 / order 1) for shear-locking-free behaviour. Since [PR#18](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/18).
- Bibliography and academic references added to the documentation. Since [PR#23](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/23).
- `is_periodic` flag support in `CartesianDomain` and `TankDomain` to enable periodic boundary conditions along the horizontal direction. Since [PR#27](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/27).

### Changed
- `Membrane2D` renamed to `Membrane` throughout `src/`, `test/`, and `docs/`. Since [feature/gmsh_geometry](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/tree/feature/gmsh_geometry).
- `src/Geometry/` rewritten around an `AbstractDomain` interface that unifies `TankDomain` and `GmshDomain` under a single `build_model` → `build_triangulations` → `get_integration_domains` pipeline. Since [feature/gmsh_geometry](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/tree/feature/gmsh_geometry).
- `src/Physics/` reorganised: fluid entities (`PotentialFlow`, `FreeSurface`) moved to `src/Physics/Fluid/`; structural entities (`EulerBernoulliBeam`, `Membrane`, `Resonator`, `KirchhoffLovePlate`) moved to `src/Physics/Structures/`. The `Plate/` sub-subfolder is removed; `KirchhoffLovePlate` sits directly in `Structures/`. Since [PR#17](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/17).
- `FESpaceAssembly.build_fe_spaces` extended with `variable_symbols` / `field_fe_configs` protocol to support multi-field entities (e.g. `TimoshenkoBeam`). Single-field entities are unaffected (backward-compatible default implementations provided in `Physics.jl`). Since [PR#18](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/18).
- Improved documentation: expanded content, better structure, and corrected repository URLs. Since [PR#19](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/19), [PR#21](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/21), [PR#22](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/22).
- CI workflow updated: documentation now built and deployed via CI pipeline; `julia-actions/setup-julia` bumped from v2 to v3. Since [PR#20](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/20), [PR#24](https://github.com/CMOE-TUDelft/HydroElasticFEM.jl/pull/24).

### Fixed
- Hardcoded `src/Physics/PotentialFlow.jl` and `src/Physics/FreeSurface.jl` paths in `test/Simulation/SimulationTests.jl` updated to reflect the new `Fluid/` subfolder location.

## [0.1.0] - 2026-05-03

### Changed
- Previous changes were not tracked in the CHANGELOG.md file. Please, see commit history.
