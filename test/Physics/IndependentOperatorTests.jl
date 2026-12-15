using Test
using Gridap
using Gridap.FESpaces
using LinearAlgebra
import HydroElasticFEM.Geometry as G
import HydroElasticFEM.Physics as P
import HydroElasticFEM.ParameterHandler as PH
import HydroElasticFEM.Simulation as SM
import HydroElasticFEM.Simulation.FEOperators as FO
import HydroElasticFEM.AssemblyContexts as AC

@testset "Independent one-element operator references" begin
  L = 2.0
  model = CartesianDiscreteModel((0.0, L), (1,))
  Ω = Triangulation(model)
  Λ = Skeleton(Ω)
  dΩ = Measure(Ω, 4)
  dom = G.IntegrationDomains(dΩ=dΩ, dΓη=dΩ, dΓκ=dΩ, dΛη=Measure(Λ, 4),
                              n_Λ_η=get_normal_vector(Λ), h_η=L)
  reffe = ReferenceFE(lagrangian, Float64, 1)
  V = TestFESpace(model, reffe; conformity=:H1)
  U = TrialFESpace(V)
  X, Y = MultiFieldFESpace([U]), MultiFieldFESpace([V])
  mass_ref = L / 6 * [2.0 1.0; 1.0 2.0]
  grad_ref = 1 / L * [1.0 -1.0; -1.0 1.0]
  matrix(form, entity, symbol) = Matrix(assemble_matrix(
    ((u,), (v,)) -> form(entity, dom, FO.FieldMap((u,), Dict(symbol => 1)),
                         FO.FieldMap((v,), Dict(symbol => 1))), X, Y))

  @testset "potential and membrane" begin
    fluid = P.PotentialFlow()
    @test matrix(P.stiffness, fluid, :ϕ) ≈ grad_ref rtol=1e-12

    m, T, g, τ = 3.0, 5.0, 7.0, 0.4
    mem = P.Membrane(L=L, mᵨ=m, Tᵨ=T, g=g, τ=τ)
    @test matrix(P.mass, mem, :η_m) ≈ m * mass_ref rtol=1e-12
    @test matrix(P.stiffness_operator, mem, :η_m) ≈ T * grad_ref rtol=1e-12
    @test matrix(P.stiffness, mem, :η_m) ≈
          g * mass_ref + T * grad_ref rtol=1e-12
    @test matrix(P.damping, mem, :η_m) ≈ τ * T * grad_ref rtol=1e-12
    zone = P.StructuralDampingZone(profile=x -> 1.0, cᵨ=2.0, τ=0.3)
    damped = P.Membrane(L=L, mᵨ=m, Tᵨ=T, g=g, τ=τ,
                        damping_zones=[zone])
    @test matrix(P.damping, damped, :η_m) ≈
          2 * mass_ref + (τ + 0.3) * T * grad_ref rtol=1e-12
    disabled = P.StructuralDampingZone(profile=x -> 1.0, cᵨ=2.0, τ=0.3,
                                        enabled=false)
    mem_off = P.Membrane(L=L, mᵨ=m, Tᵨ=T, τ=0.0, damping_zones=[disabled])
    @test iszero(matrix(P.damping, mem_off, :η_m))
    load = Vector(assemble_vector(
      ((v,),) -> P.rhs(mem, dom, FO.FieldMap((x -> 3.0,), Dict(:η_m => 1)),
                       FO.FieldMap((v,), Dict(:η_m => 1))), Y))
    @test load ≈ fill(3 * L / 2, 2) rtol=1e-12
  end

  @testset "free-surface and fluid coupling" begin
    fluid = P.PotentialFlow()
    fs = P.FreeSurface(g=8.0, βₕ=0.25)
    @test matrix(P.stiffness, fs, :κ) ≈ 2 * mass_ref rtol=1e-12
    XX, YY = MultiFieldFESpace([U, U]), MultiFieldFESpace([V, V])
    fmap = Dict(:ϕ => 1, :κ => 2)
    fm(u) = FO.FieldMap(u, fmap)
    ctx = AC.FrequencyAssemblyContext(dom, 2.0, nothing)
    coupled(form) = Matrix(assemble_matrix(
      (u, v) -> form(fluid, fs, ctx, fm(u), fm(v)), XX, YY))
    Z = zeros(2, 2)
    @test coupled(P.mass) ≈ [0.75 / 8 * mass_ref Z; Z Z] rtol=1e-12
    @test coupled(P.damping) ≈ [Z -0.25 * mass_ref;
                                 0.25 * mass_ref Z] rtol=1e-12
  end

  @testset "continuous resonator blocks" begin
    mem = P.Membrane(L=L, mᵨ=1.0, Tᵨ=1.0)
    rf = P.ResonatorField(M=3.0, K=5.0, C=7.0, n=2.0, ρw=4.0)
    XX, YY = MultiFieldFESpace([U, U]), MultiFieldFESpace([V, V])
    fmap = Dict(:η_m => 1, :q => 2)
    fieldmap(u) = FO.FieldMap(u, fmap)
    coupled(self, cross) = Matrix(assemble_matrix(
      (u, v) -> self(rf, dom, fieldmap(u), fieldmap(v)) +
                cross(rf, mem, dom, fieldmap(u), fieldmap(v)), XX, YY))
    M = Matrix(assemble_matrix(
      (u, v) -> P.mass(rf, dom, fieldmap(u), fieldmap(v)), XX, YY))
    Z = zeros(2, 2)
    spring_ref = [mass_ref -mass_ref; -mass_ref mass_ref]
    @test M ≈ [Z Z; Z (2 * 3 / 4) * mass_ref] rtol=1e-12
    @test coupled(P.stiffness, P.stiffness) ≈ (2 * 5 / 4) * spring_ref rtol=1e-12
    C = coupled(P.damping, P.damping)
    @test C ≈ (2 * 7 / 4) * spring_ref rtol=1e-12
    @test minimum(eigvals(Symmetric(C))) ≥ -1e-12
    # Signed (active) dashpot: same hand-assembled block, negated.
    active = P.ResonatorField(M=3.0, K=5.0, C=-7.0, n=2.0, ρw=4.0)
    Cactive = Matrix(assemble_matrix(
      (u, v) -> P.damping(active, dom, fieldmap(u), fieldmap(v)) +
                P.damping(active, mem, dom, fieldmap(u), fieldmap(v)), XX, YY))
    @test Cactive ≈ -(2 * 7 / 4) * spring_ref rtol=1e-12
  end

  @testset "Timoshenko rigid rotation and inertia" begin
    beam = P.TimoshenkoBeam(E=12.0, ν=0.25, h_beam=2.0, b_beam=3.0,
                             ρ_s=4.0, ρ_w=2.0, κ=0.75, g=0.0,
                             tangent=VectorValue(1.0))
    XX, YY = MultiFieldFESpace([U, U]), MultiFieldFESpace([V, V])
    fmap = Dict(:w => 1, :θ => 2)
    fieldmap(u) = FO.FieldMap(u, fmap)
    K = Matrix(assemble_matrix(
      (u, v) -> P.stiffness_operator(beam, dom, fieldmap(u), fieldmap(v)),
      XX, YY))
    M = Matrix(assemble_matrix(
      (u, v) -> P.mass(beam, dom, fieldmap(u), fieldmap(v)), XX, YY))
    # w=x, θ=1 is a rigid rotation; w=x, θ=0 has unit shear.
    x = get_free_dof_values(interpolate(p -> p[1], V))
    shear = [x; zeros(2)]
    rigid = [x; ones(2)]
    κGAρ = 0.75 * (12.0 / (2 * 1.25)) * (3 * 2) / 2
    @test dot(shear, K * shear) ≈ κGAρ * L rtol=1e-12
    @test norm(K * rigid) ≤ 1e-12 * norm(K) * norm(rigid)
    mA, mI = 4 * (3 * 2) / 2, 4 * (3 * 2^3 / 12) / 2
    Z = zeros(2, 2)
    @test M ≈ [mA * mass_ref Z; Z mI * mass_ref] rtol=1e-12
  end

  @testset "bending and plate constitutive coefficients" begin
    V2 = TestFESpace(model, ReferenceFE(lagrangian, Float64, 2); conformity=:H1)
    U2 = TrialFESpace(V2)
    X2, Y2 = MultiFieldFESpace([U2]), MultiFieldFESpace([V2])
    quadratic = get_free_dof_values(interpolate(p -> p[1]^2, V2))
    for (beam, sym, tension) in (
      (P.EulerBernoulliBeam(L=L, mᵨ=2.0, EIᵨ=3.0, τ=0.4), :η_b, 0.0),
      (P.TensionedEulerBernoulliBeam(L=L, mᵨ=2.0, EIᵨ=3.0, Tᵨ=5.0,
                                     τ=0.4), :η_tb, 5.0))
      fmap = Dict(sym => 1)
      matrix2(form) = Matrix(assemble_matrix(
        ((u,), (v,)) -> form(beam, dom, FO.FieldMap((u,), fmap),
                               FO.FieldMap((v,), fmap)), X2, Y2))
      expected = 3.0 * 4 * L + tension * 4 * L^3 / 3
      @test dot(quadratic, matrix2(P.stiffness_operator) * quadratic) ≈
            expected rtol=1e-12
      @test dot(quadratic, matrix2(P.damping) * quadratic) ≈
            0.4 * expected rtol=1e-12
    end
    E, ν, h, ρ = 12.0, 0.25, 2.0, 4.0
    C = P.build_kl_tensor(3, 2, E, ν, h, ρ)
    D = E * h^3 / (12 * (1 - ν^2) * ρ)
    @test C[1, 1, 1, 1] ≈ D rtol=1e-12
    @test C[1, 1, 2, 2] ≈ ν * D rtol=1e-12
    @test C[1, 2, 1, 2] ≈ (1 - ν) * D / 2 rtol=1e-12
  end
end

@testset "Simply supported membrane frequency" begin
  L, m, T = 3.0, 2.0, 7.0
  exact = π / L * sqrt(T / m)
  errors = Float64[]
  for n in (8, 16)
    model = CartesianDiscreteModel((0.0, L), (n,))
    Ω = Triangulation(model)
    dom = G.IntegrationDomains(dΓη=Measure(Ω, 2))
    V = TestFESpace(model, ReferenceFE(lagrangian, Float64, 1);
                    conformity=:H1, dirichlet_tags="boundary")
    U = TrialFESpace(V, 0.0)
    X, Y = MultiFieldFESpace([U]), MultiFieldFESpace([V])
    mem = P.Membrane(L=L, mᵨ=m, Tᵨ=T, g=0.0)
    fmap = Dict(:η_m => 1)
    matrix(form) = Matrix(assemble_matrix(
      ((u,), (v,)) -> form(mem, dom, FO.FieldMap((u,), fmap),
                            FO.FieldMap((v,), fmap)), X, Y))
    ω = sqrt(minimum(eigvals(Symmetric(matrix(P.stiffness)),
                             Symmetric(matrix(P.mass)))))
    push!(errors, abs(ω / exact - 1))
  end
  @test errors[2] < errors[1] / 3.9
  @test errors[2] < 0.002
end

@testset "Point resonator element blocks" begin
  tank = G.TankDomain(L=4.0, H=2.0, nx=2, ny=1,
    structure_domains=[G.StructureDomain(L=4.0, x₀=[0.0, 2.0])],
    resonator_domains=[G.ResonatorDomain(location=[1.0, 2.0],
                                          delta_symbol=:δ1)])
  tr = G.build_triangulations(tank, G.build_model(tank))
  dom = G.get_integration_domains(tr; degree=2)
  fe = PH.FESpaceConfig(order=1, vector_type=Vector{Float64})
  mem = P.Membrane(L=4.0, mᵨ=1.0, Tᵨ=1.0, fe=fe)
  ra = P.resonator_array(1, 3.0, 5.0, 7.0;
                         ρw=4.0, delta_domain_symbols=[:δ1], fe=fe)
  X, Y, fmap = SM.build_fe_spaces(P.PhysicsParameters[mem, ra], tr,
                                   PH.TimeDomainConfig())
  U = X(0.0)
  fieldmap(u) = FO.FieldMap(u, fmap)
  coupled(form) = Matrix(assemble_matrix(
    (u, v) -> form(ra, dom, fieldmap(u), fieldmap(v)) +
              form(ra, mem, dom, fieldmap(u), fieldmap(v)), U, Y))
  M = Matrix(assemble_matrix(
    (u, v) -> P.mass(ra, dom, fieldmap(u), fieldmap(v)), U, Y))
  coords = get_free_dof_values(interpolate(p -> p[1], Y.spaces[fmap[:η_m]]))
  N = [isapprox(x, 0.0; atol=1e-12) || isapprox(x, 2.0; atol=1e-12) ?
       0.5 : 0.0 for x in coords]
  @test sum(N) ≈ 1.0
  @test size(M) == (length(N) + 1, length(N) + 1)
  Z = zeros(length(N), length(N))
  @test M ≈ [Z zeros(length(N), 1); zeros(1, length(N)) 3.0] rtol=1e-12
  block = [N * N' / 4 -N / 4; -N' 1.0]
  @test coupled(P.stiffness) ≈ 5.0 * block rtol=1e-12
  @test coupled(P.damping) ≈ 7.0 * block rtol=1e-12
  # Undo row normalisation: action-reaction and nonnegative spring energy.
  physical = Diagonal([fill(4.0, length(N)); 1.0]) * coupled(P.stiffness)
  @test physical ≈ physical' rtol=1e-12
  @test minimum(eigvals(Symmetric(physical))) ≥ -1e-12
  # Signed dashpot (policy allows C < 0): the row-rescaled damping matrix is
  # C b bᵀ with b = [N; −1], so its spectrum is {C(1 + |N|²), 0, …, 0},
  # negative semidefinite for C < 0. Budget as for the field: atol =
  # 1e-12 ‖Cphys‖₂ per eigenvalue (round-off of a rank-one 3×3 product).
  ra_neg = P.resonator_array(1, 3.0, 5.0, -7.0;
                             ρw=4.0, delta_domain_symbols=[:δ1], fe=fe)
  Cneg = Diagonal([fill(4.0, length(N)); 1.0]) * Matrix(assemble_matrix(
    (u, v) -> P.damping(ra_neg, dom, fieldmap(u), fieldmap(v)) +
              P.damping(ra_neg, mem, dom, fieldmap(u), fieldmap(v)), U, Y))
  @test Cneg ≈ Cneg' rtol=1e-12
  λ = eigvals(Symmetric(Cneg))
  expected = sort([-7.0 * (1 + sum(abs2, N)); zeros(length(N))])
  @test all(isapprox.(λ, expected; atol=1e-12 * opnorm(Cneg)))
end

# ---------------------------------------------------------------------------
# ResonatorField blocks (session s3-02). Shared notation: a field with number
# density n, per-resonator M, K, C and fluid density ρw on a host whose
# displacement η shares the field's triangulation. Hand-derived references:
#   q-q mass      ∫ nM/ρw Nᵢ Nⱼ
#   spring/dashpot (np/ρw)[H −H; −H H],  H = ∫ w Nᵢ Nⱼ,  w = n p / ρw,
# in (η, q) block order. Reference node coordinates come from interpolating
# the coordinate functions (DOF ordering only, never assembled values).
# ---------------------------------------------------------------------------

# Global DOF range of each field: consecutive blocks in field-index order.
function _rf_ranges(Y, fmap, syms)
  ordered = sort(collect(syms); by=s -> fmap[s])
  sizes = [num_free_dofs(Y.spaces[fmap[s]]) for s in ordered]
  starts = cumsum([0; sizes])
  Dict(s => (starts[i] + 1):starts[i + 1] for (i, s) in enumerate(ordered))
end

# Place reference blocks, keyed by (row field, column field), in that order.
function _rf_global(blocks, ranges)
  ndofs = maximum(last, values(ranges))
  A = zeros(ndofs, ndofs)
  for ((r, c), B) in blocks
    A[ranges[r], ranges[c]] .= B
  end
  A
end

# Evidence level: verification. Oracle: the Q1 bilinear mass matrix on an
# a×b rectangle, H_ij = (a/6)(1 + [xᵢ = xⱼ]) · (b/6)(1 + [yᵢ = yⱼ]), the
# tensor product of the two 1D P1 mass matrices. The element is the top
# face of a 3D tank, so the measure is the 2D surface measure embedded in
# 3D and n is a number per unit area [m⁻²]. Products Nᵢ Nⱼ are biquadratic;
# the package's default degree 4 uses 3×3 Gauss points (exact to degree 5
# per direction), so only round-off remains: rtol = 1e-12.
@testset "3D surface resonator field: one Q1 element" begin
  a, b, Hd = 2.0, 3.0, 1.0
  tank = G.TankDomain(L=a, W=b, H=Hd, nx=1, ny=1, nz=1,
    structure_domains=[G.StructureDomain(L=a, W=b, x₀=[0.0, 0.0, Hd])])
  tr = G.build_triangulations(tank, G.build_model(tank))
  dom = G.get_integration_domains(tr)
  @test num_cells(tr[:Γη]) == 1
  fe = PH.FESpaceConfig(order=1, vector_type=Vector{Float64})
  plate = P.KirchhoffLovePlate(E=1.0, ν=0.0, hb=0.1, ρ=1.0, ρb=1.0, fe=fe)
  n, Mr, Kr, Cr, ρw = 0.5, 3.0, 5.0, 7.0, 4.0     # n [m⁻²]
  rf = P.ResonatorField(M=Mr, K=Kr, C=Cr, n=n, ρw=ρw, fe=fe)
  X, Y, fmap = SM.build_fe_spaces(P.PhysicsParameters[plate, rf], tr,
                                  PH.TimeDomainConfig())
  U = X(0.0)
  fm(u) = FO.FieldMap(u, fmap)
  ranges = _rf_ranges(Y, fmap, (:η, :q))
  coords(s) = [get_free_dof_values(interpolate(p -> p[k], Y.spaces[fmap[s]]))
               for k in 1:3]
  xη, xq = coords(:η), coords(:q)
  @test length(xη[1]) == 4 && length(xq[1]) == 4
  @test all(z -> isapprox(z, Hd; atol=1e-12), [xη[3]; xq[3]])
  same(u, v) = isapprox(u, v; atol=1e-12)
  Hq1(r, c) = [(a / 6) * (1 + same(r[1][i], c[1][j])) *
               (b / 6) * (1 + same(r[2][i], c[2][j]))
               for i in 1:4, j in 1:4]
  Hηη, Hηq, Hqη, Hqq = Hq1(xη, xη), Hq1(xη, xq), Hq1(xq, xη), Hq1(xq, xq)
  @test sum(Hqq) ≈ a * b rtol=1e-14             # oracle self-check: area
  pair(w) = _rf_global(Dict((:η, :η) => w * Hηη, (:η, :q) => -w * Hηq,
                            (:q, :η) => -w * Hqη, (:q, :q) => w * Hqq),
                       ranges)
  asm(f) = Matrix(assemble_matrix((u, v) -> f(fm(u), fm(v)), U, Y))
  Mh = asm((u, v) -> P.mass(rf, dom, u, v))
  Kh = asm((u, v) -> P.stiffness(rf, dom, u, v) +
                     P.stiffness(rf, plate, dom, u, v))
  Ch = asm((u, v) -> P.damping(rf, dom, u, v) +
                     P.damping(rf, plate, dom, u, v))
  Mref = _rf_global(Dict((:q, :q) => (n * Mr / ρw) * Hqq), ranges)
  @test Mh ≈ Mref rtol=1e-12
  @test Kh ≈ pair(n * Kr / ρw) rtol=1e-12
  @test Ch ≈ pair(n * Cr / ρw) rtol=1e-12
  # total added mass n·M·(area)/ρw: the number of resonators times M/ρw
  @test sum(Mh) ≈ n * a * b * Mr / ρw rtol=1e-12
end

# Evidence level: verification. Oracle: an independent 4-point
# Gauss–Legendre rule (hard-coded nodes/weights, exact to degree 7) applied
# to the closed-form integrand w(x) Nᵢ(x) Nⱼ(x) on one P1 segment [0, L] of
# a 2D tank's structure, with n(x) = 1 + x/2 [m⁻¹], K(x) = 2 + x² [N/m],
# M = 3 kg. Degrees: n M Nᵢ Nⱼ is 3, n K Nᵢ Nⱼ is 5. The package's default
# measure degree 4 gives ceil((4+1)/2) = 3 Gauss points (pinned below),
# exact to degree 5, so both integrands are integrated exactly and only
# round-off differs (rtol = 1e-12). The coefficient CellField is evaluated
# at the quadrature points, not interpolated, so no interpolation error.
@testset "1D resonator field with variable n(x) and K(x)" begin
  L, Hd, ρw, Mr = 2.0, 1.0, 4.0, 3.0
  nfun(x) = 1 + x[1] / 2
  Kfun(x) = 2 + x[1]^2
  tank = G.TankDomain(L=L, H=Hd, nx=1, ny=1,
    structure_domains=[G.StructureDomain(L=L, x₀=[0.0, Hd])])
  tr = G.build_triangulations(tank, G.build_model(tank))
  dom = G.get_integration_domains(tr)
  @test num_cells(tr[:Γη]) == 1
  quad = first(Gridap.CellData.get_data(dom[:dΓη].quad))
  @test length(Gridap.ReferenceFEs.get_coordinates(quad)) == 3
  fe = PH.FESpaceConfig(order=1, vector_type=Vector{Float64})
  mem = P.Membrane(L=L, mᵨ=1.0, Tᵨ=1.0, fe=fe)
  rf = P.ResonatorField(M=Mr, K=Kfun, C=0.0, n=nfun, ρw=ρw, fe=fe)
  X, Y, fmap = SM.build_fe_spaces(P.PhysicsParameters[mem, rf], tr,
                                  PH.TimeDomainConfig())
  U = X(0.0)
  fm(u) = FO.FieldMap(u, fmap)
  ranges = _rf_ranges(Y, fmap, (:η_m, :q))
  xη = get_free_dof_values(interpolate(p -> p[1], Y.spaces[fmap[:η_m]]))
  xq = get_free_dof_values(interpolate(p -> p[1], Y.spaces[fmap[:q]]))
  @test sort(xη) ≈ [0.0, L] && sort(xq) ≈ [0.0, L]
  # Independent Gauss–Legendre on [-1, 1], mapped to [0, L].
  s = (0.3399810435848563, 0.8611363115940526)
  ws = (0.6521451548625461, 0.3478548451374538)
  gl_s = [-s[2], -s[1], s[1], s[2]]
  gl_w = [ws[2], ws[1], ws[1], ws[2]]
  for k in 0:7                                  # oracle self-check
    @test sum(gl_w .* gl_s .^ k) ≈ (iseven(k) ? 2 / (k + 1) : 0.0) atol=1e-14
  end
  N(node, x) = isapprox(node, 0.0; atol=1e-12) ? 1 - x / L : x / L
  function weighted(w, rows, cols)
    [sum(gl_w[g] * (L / 2) * w(L * (gl_s[g] + 1) / 2) *
         N(rows[i], L * (gl_s[g] + 1) / 2) * N(cols[j], L * (gl_s[g] + 1) / 2)
         for g in 1:4) for i in 1:2, j in 1:2]
  end
  wM(x) = nfun((x,)) * Mr / ρw
  wK(x) = nfun((x,)) * Kfun((x,)) / ρw
  asm(f) = Matrix(assemble_matrix((u, v) -> f(fm(u), fm(v)), U, Y))
  Mh = asm((u, v) -> P.mass(rf, dom, u, v))
  Kh = asm((u, v) -> P.stiffness(rf, dom, u, v) +
                     P.stiffness(rf, mem, dom, u, v))
  Mref = _rf_global(Dict((:q, :q) => weighted(wM, xq, xq)), ranges)
  Kref = _rf_global(Dict((:η_m, :η_m) => weighted(wK, xη, xη),
                         (:η_m, :q) => -weighted(wK, xη, xq),
                         (:q, :η_m) => -weighted(wK, xq, xη),
                         (:q, :q) => weighted(wK, xq, xq)), ranges)
  @test Mh ≈ Mref rtol=1e-12
  @test Kh ≈ Kref rtol=1e-12
  # Closed-form cross-check of one entry: ∫₀ᴸ n K N₂² dx / ρw with N₂ = x/L,
  # i.e. ∫₀² (2x² + x³ + x⁴ + x⁵/2)/4 dx / 4
  #      = (16/3 + 4 + 32/5 + 16/3)/16 = 79/60.
  iL = findfirst(x -> isapprox(x, L; atol=1e-12), xq)
  @test Kh[ranges[:q][iL], ranges[:q][iL]] ≈ 79 / 60 rtol=1e-12
  @test !P.has_damping_form(rf)                 # C = 0: no dashpot form
end

# Evidence level: verification (derived spectrum). The policy allows
# signed C, so the dashpot matrix is not asserted PSD in general. For a
# field on one P1 element [0, L] with constant n the assembled matrix is
#   Cmat = (n/ρw) [1 −1; −1 1] ⊗ H_c,   H_c = ∫ C(x) N Nᵀ dx,
# whose eigenvalues are 0 (multiplicity 2, the rigid modes q = η) and
# 2(n/ρw) λ(H_c). Constant C: H_c = C L/6 [2 1; 1 2], λ = {C L/2, C L/6},
# so spec = {0, 0, nCL/(3ρw), nCL/ρw}: PSD for C > 0, NSD for C < 0.
# C(x) = c₁(x − L/2): H_c = c₁L² diag(−1/12, 1/12), so
# spec = {0, 0, ±n c₁ L²/(6ρw)}: indefinite (active and passive regions).
# Budget: entries are exact up to round-off (degree ≤ 3 integrands, 3-point
# Gauss); the symmetric eigensolver is backward stable with error
# O(n_dofs · eps · ‖Cmat‖₂) ≈ 1e-15‖Cmat‖. We use atol = 1e-12 ‖Cmat‖₂
# for every eigenvalue (zero ones included) and no rtol.
@testset "Resonator field damping sign: derived spectra" begin
  L = 2.0
  model = CartesianDiscreteModel((0.0, L), (1,))
  Ω = Triangulation(model)
  dom = G.IntegrationDomains(dΓη=Measure(Ω, 4))
  V = TestFESpace(model, ReferenceFE(lagrangian, Float64, 1); conformity=:H1)
  U = TrialFESpace(V)
  XX, YY = MultiFieldFESpace([U, U]), MultiFieldFESpace([V, V])
  fmap = Dict(:η_m => 1, :q => 2)
  fm(u) = FO.FieldMap(u, fmap)
  mem = P.Membrane(L=L, mᵨ=1.0, Tᵨ=1.0)
  n, ρw, c₁ = 2.0, 4.0, 3.0
  function spectrum(rf)
    Cm = Matrix(assemble_matrix(
      (u, v) -> P.damping(rf, dom, fm(u), fm(v)) +
                P.damping(rf, mem, dom, fm(u), fm(v)), XX, YY))
    @test Cm ≈ Cm' rtol=1e-14
    eigvals(Symmetric(Cm)), opnorm(Cm)
  end
  for C in (7.0, -7.0)
    λ, nrm = spectrum(P.ResonatorField(M=1.0, K=1.0, C=C, n=n, ρw=ρw))
    expected = sort([0.0, 0.0, n * C * L / (3ρw), n * C * L / ρw])
    @test all(isapprox.(λ, expected; atol=1e-12 * nrm))
    C > 0 ? (@test minimum(λ) ≥ -1e-12 * nrm) :
            (@test maximum(λ) ≤ 1e-12 * nrm)
  end
  λ, nrm = spectrum(P.ResonatorField(M=1.0, K=1.0, C=x -> c₁ * (x[1] - L / 2),
                                     n=n, ρw=ρw))
  e = n * c₁ * L^2 / (6ρw)
  @test all(isapprox.(λ, [-e, 0.0, 0.0, e]; atol=1e-12 * nrm))
  @test minimum(λ) < -0.5e && maximum(λ) > 0.5e  # indefinite
end
