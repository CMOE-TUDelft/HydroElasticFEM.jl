using Gridap
using Gridap.Geometry
using Gridap.CellData
using SparseArrays
using LinearAlgebra

import HydroElasticFEM
import HydroElasticFEM.Physics as Physics
import HydroElasticFEM.Geometry as Geometry
import HydroElasticFEM.Simulation.FEOperators as WF
import HydroElasticFEM.AssemblyContexts as AC

@testset "Coupling residual with damping-zone forcing" begin
  tank = Geometry.TankDomain(L=1., H=1., nx=1, ny=1,
    damping_zones=[Geometry.DampingZone(L=1., x₀=[0., 1.])])
  trians = Geometry.build_triangulations(tank, Geometry.build_model(tank))
  dom = Geometry.get_integration_domains(trians; degree=2)
  fs = Physics.FreeSurface(βₕ=0.5)
  for vz in (0., 3.)
    bc = Physics.DampingZoneBC(domain=:dΓd_1, μ₁=2., vz_in=vz)
    fluid = Physics.PotentialFlow(boundary_conditions=[bc])
    X, Y, fmap = HydroElasticFEM.Simulation.build_fe_spaces(
      [fluid, fs], trians, HydroElasticFEM.ParameterHandler.FreqDomainConfig())
    zero_state = FEFunction(X, zeros(ComplexF64, num_free_dofs(X)))
    state = WF.FieldMap(zero_state, fmap)
    ctx = AC.TimeAssemblyContext(dom, 0., nothing)
    r(y) = Physics.residual(fluid, fs, ctx, state, state, state, nothing,
      WF.FieldMap(y, fmap))
    # −β μ₁ vz ∫Nᵢ on the unit interval; each P1 basis integrates to 1/2.
    expected = [zeros(4); fill(-0.5 * vz, 2)]
    @test assemble_vector(r, Y) ≈ expected atol=1e-12 rtol=0
  end
end

# =========================================================================
# Mini mesh setup: 50m × 10m tank, membrane from x=15 to x=35
# =========================================================================

@testset "FEOperators" begin

  order = 1
  nx, ny = 20, 4
  domain = (0, 50, -10, 0)
  model = CartesianDiscreteModel(domain, (nx, ny))

  labels_Ω = get_face_labeling(model)
  add_tag_from_tags!(labels_Ω, "surface", [3, 4, 6])
  add_tag_from_tags!(labels_Ω, "bottom",  [1, 2, 5])
  add_tag_from_tags!(labels_Ω, "inlet",   [7])
  add_tag_from_tags!(labels_Ω, "outlet",  [8])
  add_tag_from_tags!(labels_Ω, "water",   [9])

  Ω = Interior(model)
  Γ = Boundary(model, tags="surface")
  Γin = Boundary(model, tags="inlet")
  Γot = Boundary(model, tags="outlet")

  # Surface masking
  xm₀, xm₁ = 15.0, 35.0
  is_mem(xs) = let n=length(xs); x=(1/n)*sum(xs); (xm₀ <= x[1] <= xm₁) * (x[2] ≈ 0.0) end

  xΓ = get_cell_coordinates(Γ)
  Γm_mask = lazy_map(is_mem, xΓ)
  Γm  = Triangulation(Γ, findall(Γm_mask))
  Γfs = Triangulation(Γ, findall(!, Γm_mask))
  Γη  = Triangulation(Γ, findall(Γm_mask))
  Γκ  = Triangulation(Γ, findall(!, Γm_mask))

  degree = 2 * order
  dΩ   = Measure(Ω, degree)
  dΓm  = Measure(Γm, degree)
  dΓfs = Measure(Γfs, degree)
  dΓin = Measure(Γin, degree)
  dΓot = Measure(Γot, degree)

  # FE spaces (3-field: phi, kappa, eta)
  reffe = ReferenceFE(lagrangian, Float64, order)
  V_Ω  = TestFESpace(Ω,  reffe, conformity=:H1, vector_type=Vector{ComplexF64})
  V_Γκ = TestFESpace(Γκ, reffe, conformity=:H1, vector_type=Vector{ComplexF64})
  V_Γη = TestFESpace(Γη, reffe, conformity=:H1, vector_type=Vector{ComplexF64})
  U_Ω  = TrialFESpace(V_Ω)
  U_Γκ = TrialFESpace(V_Γκ)
  U_Γη = TrialFESpace(V_Γη)
  X = MultiFieldFESpace([U_Ω, U_Γκ, U_Γη])
  Y = MultiFieldFESpace([V_Ω, V_Γκ, V_Γη])

  # Parameters
  ω   = 2.0
  ρw  = 1025.0
  g_  = 9.81
  βₕ  = 0.5

  # Physics entities
  fluid = Physics.PotentialFlow(ρw=ρw, g=g_)
  fsurf = Physics.FreeSurface(ρw=ρw, g=g_, βₕ=βₕ)
  mem   = Physics.Membrane(L=20.0, mᵨ=922.5/ρw, Tᵨ=98.1, g=g_)

  # Field mapping
  fmap = Dict(:ϕ => 1, :κ => 2, :η_m => 3)

  dom = Geometry.IntegrationDomains(dΩ=dΩ, dΓκ=dΓfs, dΓη=dΓm,
                                dΓin=dΓin, dΓout=dΓot)

  # =========================================================================
  # Test IntegrationDomains + FieldMap construction
  # =========================================================================

  @testset "IntegrationDomains construction" begin
    d = Geometry.IntegrationDomains(dΩ=dΩ, dΓη=dΓm)
    @test d[:dΩ] === dΩ
    @test haskey(d, :dΓη)
    @test !haskey(d, :dΓ_fs)
  end

  @testset "Independent fluid-membrane block assembly" begin
    let dom=nothing, fluid=nothing, mem=nothing, ω=nothing,
        X=nothing, Y=nothing, fmap=nothing
    # Two unit Q1 cells in [0,2] × [0,1], with a P1 membrane on the top.
    tank = Geometry.TankDomain(
      L=2.0, H=1.0, nx=2, ny=1,
      structure_domains=[Geometry.StructureDomain(L=2.0, x₀=[0.0, 1.0])],
    )
    trians = Geometry.build_triangulations(tank, Geometry.build_model(tank))
    dom = Geometry.get_integration_domains(trians; degree=2)
    fluid = Physics.PotentialFlow()
    mem = Physics.Membrane(L=2.0, mᵨ=2.0, Tᵨ=3.0, τ=0.25, g=4.0)
    entities = Physics.PhysicsParameters[fluid, mem]
    ω = 1.5
    X, Y, fmap = HydroElasticFEM.Simulation.build_fe_spaces(
      entities, trians, HydroElasticFEM.ParameterHandler.FreqDomainConfig(ω=ω))

    @test fmap == Dict(:ϕ => 1, :η_m => 2)
    @test [num_free_dofs(V) for V in Y.spaces] == [6, 3]
    @test num_free_dofs(X) == 9

    # Order by physical node rather than assuming Gridap's global numbering.
    coordinates(V, d) = real.(get_free_dof_values(interpolate(x -> x[d], V)))
    fx, fz = coordinates(Y[1], 1), coordinates(Y[1], 2)
    sx = coordinates(Y[2], 1)
    pf = sortperm(eachindex(fx); by=i -> (fz[i], fx[i]))
    ps = sortperm(sx)
    @test [(fx[i], fz[i]) for i in pf] ==
      [(0., 0.), (1., 0.), (2., 0.), (0., 1.), (1., 1.), (2., 1.)]
    @test sx[ps] == [0., 1., 2.]
    perm = [pf; 6 .+ ps]

    # The P1 cell incidences must share exactly the middle global DOF.
    cell_ids = Gridap.FESpaces.get_cell_dof_ids(Y[2])
    canonical_id = invperm(ps)
    incidence = sort([sort(canonical_id[collect(ids)]) for ids in cell_ids])
    @test incidence == [[1, 2], [2, 3]]

    # Exact elementary integrals for unit P1 intervals, assembled by hand.
    mx = [2. 1 0; 1 4 1; 0 1 2] / 6
    kx = [1. -1 0; -1 2 -1; 0 -1 1]
    mz = [2. 1; 1 2] / 6
    kz = [1. -1; -1 1]
    kfluid = kron(mz, kx) + kron(kz, mx)
    trace_mass = [zeros(3, 3) mx]
    kref = [kfluid zeros(6, 3); zeros(3, 6) 3kx + 4mx]
    mref = [zeros(6, 9); zeros(3, 6) 2mx]
    cref = [zeros(6, 6) -transpose(trace_mass);
            trace_mass 0.75kx]

    wrap(x) = WF.FieldMap(x, fmap)
    form_matrix(f) = Matrix(assemble_matrix(
      (x, y) -> f(wrap(x), wrap(y)), X, Y))[perm, perm]
    m = form_matrix((x, y) -> Physics.mass(mem, dom, x, y))
    k = form_matrix((x, y) ->
      Physics.stiffness(fluid, dom, x, y) +
      Physics.stiffness(mem, dom, x, y))
    c = form_matrix((x, y) ->
      Physics.damping(mem, dom, x, y) +
      Physics.damping(fluid, mem, dom, x, y))
    @test m ≈ mref atol=1e-12 rtol=0
    @test k ≈ kref atol=1e-12 rtol=0
    @test c ≈ cref atol=1e-12 rtol=0
    @test c[1:6, 7:9] ≈ -transpose(c[7:9, 1:6]) atol=1e-12
    @test kfluid * ones(6) ≈ zeros(6) atol=1e-12
    @test eigmin(Symmetric(kfluid)) >= -1e-12

    op = WF.build_fe_operator(entities, dom, ω, fmap, X, Y)
    aref = kref - im * ω * cref - ω^2 * mref
    a = Matrix(get_matrix(op))[perm, perm]
    @test a ≈ aref atol=1e-12 rtol=0
    @test get_vector(op) ≈ zeros(ComplexF64, 9) atol=1e-12

    # Independent nodal state: residual must be K*u + C*v + M*a.
    u = ComplexF64[1, 2, -1, 0.5, 3, -2, 1.2, -0.5, 2]
    v = ComplexF64[-1, 0, 2, 1, -3, 0.5, 2, 1, -1]
    acc = ComplexF64[0, 1, 2, -2, 1, 0, 0.3, -0.2, 0.7]
    native(z) = z[invperm(perm)]
    uh, vh, ah = (FEFunction(X, native(z)) for z in (u, v, acc))
    f = ones(ComplexF64, 2)
    residual_parts(y) = begin
      yy = wrap(y)
      xx, xt, xtt = wrap(uh), wrap(vh), wrap(ah)
      Physics.stiffness(fluid, dom, xx, yy) +
      Physics.stiffness(mem, dom, xx, yy) +
      Physics.damping(mem, dom, xt, yy) +
      Physics.damping(fluid, mem, dom, xt, yy) +
      Physics.mass(mem, dom, xtt, yy) +
      (-1) * Physics.rhs(fluid, dom, wrap(f), yy) +
      (-1) * Physics.rhs(mem, dom, wrap(f), yy)
    end
    r = assemble_vector(residual_parts, Y)[perm]
    load = [0.25, 0.5, 0.25, 0.25, 0.5, 0.25, 0.5, 1., 0.5]
    @test r ≈ kref * u + cref * v + mref * acc - load atol=1e-11 rtol=0
    residual(y, forcing) = Physics.residual(fluid, dom, wrap(uh),
      wrap(vh), wrap(ah), wrap(forcing), wrap(y))
    @test assemble_vector(y -> residual(y, f), Y)[perm] ≈
      [kfluid * u[1:6] - load[1:6]; zeros(3)] atol=1e-11 rtol=0
    @test assemble_vector(y -> residual(y, zero(f)), Y)[perm] ≈
      [kfluid * u[1:6]; zeros(3)] atol=1e-11 rtol=0
    for (forcing, applied_load) in ((f, load), (zero(f), zeros(9)))
      full_residual(y) = begin
        yy = wrap(y)
        singles = WF.assemble_residual(
          entities, dom, fmap, uh, vh, ah, forcing, y)
        coupling = Physics.residual(fluid, mem, dom, wrap(uh), wrap(vh),
          wrap(ah), wrap(forcing), yy)
        singles + coupling
      end
      expected = kref * u + cref * v + mref * acc - applied_load
      @test assemble_vector(full_residual, Y)[perm] ≈ expected atol=1e-11 rtol=0
    end
    @test a * u ≈ aref * u atol=1e-11 rtol=0
    end
  end

  @testset "FieldMap construction" begin
    fd = WF.FieldMap((1, 2, 3), fmap)
    @test fd[:ϕ] == 1
    @test fd[:κ] == 2
    @test fd[:η_m] == 3
    @test haskey(fd, :ϕ)
    @test !haskey(fd, :η_b)
  end

  @testset "variable_symbol dispatch" begin
    @test Physics.variable_symbol(fluid) == :ϕ
    @test Physics.variable_symbol(fsurf) == :κ
    @test Physics.variable_symbol(mem) == :η_m
    beam = Physics.EulerBernoulliBeam(L=20.0, mᵨ=922.5/ρw, EIᵨ=1e9*1e-4/ρw)
    @test Physics.variable_symbol(beam) == :η_b
  end

  # =========================================================================
  # Test single-variable Membrane weak forms (η_m only)
  # =========================================================================

  @testset "Membrane single-variable forms" begin
    l((w,u,v)) = ∫(0.0 * w)dΓin

    a_mass((ϕ,κ,η),(w,u,v)) = begin
      xd = WF.FieldMap((ϕ,κ,η), fmap)
      yd = WF.FieldMap((w,u,v), fmap)
      ∫(∇(w) ⋅ ∇(ϕ))dΩ + Physics.mass(mem, dom, xd, yd)
    end
    op_m = AffineFEOperator(a_mass, l, X, Y)
    @test nnz(get_matrix(op_m)) > 0

    a_stiff((ϕ,κ,η),(w,u,v)) = begin
      xd = WF.FieldMap((ϕ,κ,η), fmap)
      yd = WF.FieldMap((w,u,v), fmap)
      ∫(∇(w) ⋅ ∇(ϕ))dΩ + Physics.stiffness(mem, dom, xd, yd)
    end
    op_k = AffineFEOperator(a_stiff, l, X, Y)
    @test nnz(get_matrix(op_k)) > 0
  end

  # =========================================================================
  # Test PotentialFlow single-variable (Laplacian)
  # =========================================================================

  @testset "PotentialFlow single-variable stiffness" begin
    l((w,u,v)) = ∫(0.0 * w)dΓin

    a_fluid((ϕ,κ,η),(w,u,v)) = begin
      xd = WF.FieldMap((ϕ,κ,η), fmap)
      yd = WF.FieldMap((w,u,v), fmap)
      Physics.stiffness(fluid, dom, xd, yd)
    end
    op = AffineFEOperator(a_fluid, l, X, Y)
    @test nnz(get_matrix(op)) > 0
  end

  # =========================================================================
  # Test Fluid ↔ Structure coupling (damping only)
  # =========================================================================

  @testset "Fluid-Structure coupling damping" begin
    l((w,u,v)) = ∫(0.0 * w)dΓin

    a_coupling((ϕ,κ,η),(w,u,v)) = begin
      xd = WF.FieldMap((ϕ,κ,η), fmap)
      yd = WF.FieldMap((w,u,v), fmap)
      ∫(∇(w) ⋅ ∇(ϕ))dΩ + Physics.damping(fluid, mem, dom, xd, yd)
    end
    op = AffineFEOperator(a_coupling, l, X, Y)
    @test nnz(get_matrix(op)) > 0
  end

  # =========================================================================
  # Test composed weakform: fluid + structure + coupling
  # =========================================================================

  @testset "Composed weakform (fluid + free surface + membrane + coupling)" begin
    l((w,u,v)) = ∫(0.0 * w)dΓin

    a((ϕ,κ,η),(w,u,v)) = begin
      xd = WF.FieldMap((ϕ,κ,η), fmap)
      yd = WF.FieldMap((w,u,v), fmap)
      # single-variable
      Physics.weakform(fluid, dom, ω, xd, yd) +
      Physics.weakform(fsurf, dom, ω, xd, yd) +
      Physics.weakform(mem, dom, ω, xd, yd) +
      # coupling
      Physics.weakform(fluid, fsurf, dom, ω, xd, yd) +
      Physics.weakform(fluid, mem, dom, ω, xd, yd)
    end

    op = AffineFEOperator(a, l, X, Y)
    A  = get_matrix(op)
    @test size(A, 1) > 0
    @test nnz(A) > 0
  end

  # =========================================================================
  # Test assemble_weakform with fmap (single-variable terms)
  # =========================================================================

  @testset "assemble_weakform composition" begin
    terms = (fluid, fsurf, mem)

    a((ϕ,κ,η),(w,u,v)) =
      WF.assemble_weakform(terms, dom, ω, fmap, (ϕ,κ,η), (w,u,v)) +
      Physics.weakform(fluid, fsurf, dom, ω,
               WF.FieldMap((ϕ,κ,η), fmap), WF.FieldMap((w,u,v), fmap))

    l((w,u,v)) = ∫(0.0 * w)dΓin

    op = AffineFEOperator(a, l, X, Y)
    A  = get_matrix(op)
    @test size(A, 1) > 0
    @test nnz(A) > 0
  end

end

@testset "Point resonator interpolation and action-reaction" begin
  tank = Geometry.TankDomain(
    L=2., H=1., nx=2, ny=1,
    structure_domains=[Geometry.StructureDomain(L=2., x₀=[0., 1.])],
    resonator_domains=[
      Geometry.ResonatorDomain(location=[0.25, 1.], delta_symbol=:δ1)],
  )
  trians = Geometry.build_triangulations(tank, Geometry.build_model(tank))
  dom = Geometry.get_integration_domains(trians; degree=2)
  mem = Physics.Membrane(L=2., mᵨ=2., Tᵨ=3., g=4.)
  ra = Physics.resonator_array(
    1, 3., 6., 4.; ρw=2., delta_domain_symbols=[:δ1])
  entities = Physics.PhysicsParameters[mem, ra]
  X, Y, fmap = HydroElasticFEM.Simulation.build_fe_spaces(
    entities, trians, HydroElasticFEM.ParameterHandler.FreqDomainConfig())
  @test fmap == Dict(:η_m => 1, :q1 => 2)
  @test [num_free_dofs(V) for V in Y.spaces] == [3, 1]
  xs = real.(get_free_dof_values(interpolate(x -> x[1], Y[1])))
  perm = [4; sortperm(xs)]
  @test sort(xs) == [0., 1., 2.]

  # Linear shape values at x=0.25: q - η(x) = q - [3/4,1/4,0]η.
  n = [0.75, 0.25, 0.]
  spring = [6. -6transpose(n); -3n 3n * transpose(n)]
  dashpot = (4 / 6) * spring
  mass = zeros(4, 4)
  mass[1, 1] = 3.
  wrap(x) = WF.FieldMap(x, fmap)
  matrix(f) = Matrix(assemble_matrix(
    (x, y) -> f(wrap(x), wrap(y)), X, Y))[perm, perm]
  ks = matrix((x, y) -> Physics.stiffness(ra, dom, x, y) +
    Physics.stiffness(ra, mem, dom, x, y))
  cs = matrix((x, y) -> Physics.damping(ra, dom, x, y) +
    Physics.damping(ra, mem, dom, x, y))
  ms = matrix((x, y) -> Physics.mass(ra, dom, x, y))
  @test ks ≈ spring atol=1e-12 rtol=0
  @test cs ≈ dashpot atol=1e-12 rtol=0
  @test ms ≈ mass atol=1e-12 rtol=0
  # Structure equations are divided by ρw; restore dimensional row scaling.
  weighted = Diagonal([1., 2., 2., 2.]) * ks
  @test weighted ≈ transpose(weighted) atol=1e-12 rtol=0
  @test weighted * ones(4) ≈ zeros(4) atol=1e-12
  @test eigmin(Hermitian(weighted)) >= -1e-12

  # Resonator-first ordering is rejected up front. With a resonator
  # ConstantFESpace as the first multi-field block, Gridap 0.20.7's BlockMap
  # cannot type the mixed UnitRange/Vector cell-DOF blocks and assembly fails
  # with an UndefVarError deep in Gridap. Field order is the public
  # entity-order contract, so build_fe_spaces does not reorder.
  for cfg in (HydroElasticFEM.ParameterHandler.FreqDomainConfig(),
              HydroElasticFEM.ParameterHandler.TimeDomainConfig())
    err = @test_throws ArgumentError HydroElasticFEM.Simulation.build_fe_spaces(
      Physics.PhysicsParameters[ra, mem], trians, cfg)
    msg = sprint(showerror, err.value)
    @test occursin("ResonatorArray at position 1", msg)
    @test occursin(":q1", msg)
    @test occursin("after its host structure", msg)
  end
end

@testset "Resonator field before its host: ordering and P1 spring block" begin
  # Unlike ResonatorArray, a ResonatorField lives in a Lagrangian space, so
  # it may precede its host. Oracle (hand-derived): on Γη = [0,2] with two P1
  # cells of length 1, ∫NᵢNⱼ = (1/6)[2 1 0; 1 4 1; 0 1 2] =: Mg. With
  # nK/ρw = 1·6/2 = 3, k(q,η;ξ,v) = 3∫(q-η)(ξ-v) gives 3[Mg -Mg; -Mg Mg].
  tank = Geometry.TankDomain(L=2., H=1., nx=2, ny=1,
    structure_domains=[Geometry.StructureDomain(L=2., x₀=[0., 1.])])
  trians = Geometry.build_triangulations(tank, Geometry.build_model(tank))
  dom = Geometry.get_integration_domains(trians; degree=2)
  mem = Physics.Membrane(L=2., mᵨ=2., Tᵨ=3., g=4.)
  rf = Physics.ResonatorField(M=3., K=6., C=4., n=1., ρw=2.)
  X, Y, fmap = HydroElasticFEM.Simulation.build_fe_spaces(
    Physics.PhysicsParameters[rf, mem], trians,
    HydroElasticFEM.ParameterHandler.FreqDomainConfig())
  @test fmap == Dict(:q => 1, :η_m => 2)
  xs(i) = real.(get_free_dof_values(interpolate(x -> x[1], Y[i])))
  @test sort(xs(1)) == [0., 1., 2.] && sort(xs(2)) == [0., 1., 2.]
  perm = [sortperm(xs(1)); 3 .+ sortperm(xs(2))]
  w(x) = WF.FieldMap(x, fmap)
  K = Matrix(assemble_matrix((x, y) -> Physics.stiffness(rf, dom, w(x), w(y))
    + Physics.stiffness(rf, mem, dom, w(x), w(y)), X, Y))[perm, perm]
  Mg = [2. 1. 0.; 1. 4. 1.; 0. 1. 2.] / 6
  # Entries are O(1) sums of ≤2 exact Gauss-quadrature products: atol 1e-12.
  @test K ≈ 3 * [Mg -Mg; -Mg Mg] atol=1e-12 rtol=0
end
