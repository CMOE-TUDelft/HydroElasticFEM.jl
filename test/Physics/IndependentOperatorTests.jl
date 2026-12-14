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
end
