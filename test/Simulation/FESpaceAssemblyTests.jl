using Gridap
using Gridap.Geometry
using Gridap.CellData
using SparseArrays

import HydroElasticFEM.Simulation.FESpaceAssembly as FEA
import HydroElasticFEM.ParameterHandler as PH
import HydroElasticFEM.Physics as P
import HydroElasticFEM.Simulation.FEOperators as FO
import HydroElasticFEM.Geometry as G


# =========================================================================
# FESpaceAssembly tests
# =========================================================================

@testset "FESpaceAssembly" begin

  # -----------------------------------------------------------------------
  # FESpaceConfig construction
  # -----------------------------------------------------------------------

  @testset "FESpaceConfig defaults and overrides" begin
    fe = PH.FESpaceConfig()
    @test fe.reffe_type == lagrangian
    @test fe.space_type == Float64
    @test fe.order == 1
    @test fe.conformity == :H1
    @test fe.vector_type == Vector{ComplexF64}
    @test fe.γ == 10.0
    @test fe.dirichlet_tags === nothing
    @test fe.dirichlet_value === nothing

    fe2 = PH.FESpaceConfig(order=2)
    @test fe2.order == 2
    @test fe2.γ == 40.0   # 10.0 * 2^2

    fe3 = PH.FESpaceConfig(order=3, γ=100.0, dirichlet_tags="boundary")
    @test fe3.order == 3
    @test fe3.γ == 100.0
    @test fe3.dirichlet_tags == "boundary"
  end

  @testset "Tiny constrained FE space and invalid inputs" begin
    model = CartesianDiscreteModel((0., 2.), (2,))
    trians = G.TankTriangulations(Dict(:Ω => Interior(model)))
    fe = PH.FESpaceConfig(
      order=1, dirichlet_tags="boundary", dirichlet_value=3.0)
    mem = P.Membrane(L=2., mᵨ=2., Tᵨ=3., g=4., fe=fe,
      space_domain_symbol=:Ω)
    X, Y, fmap = FEA.build_fe_spaces([mem], trians, PH.FreqDomainConfig())
    @test fmap == Dict(:η_m => 1)
    @test num_free_dofs(Y) == 1
    @test num_free_dofs(X) == 1
    ids = Gridap.FESpaces.get_cell_dof_ids(Y[1])
    @test sort([count(>(0), cell) for cell in ids]) == [1, 1]
    @test sort([count(<(0), cell) for cell in ids]) == [1, 1]

    dom = G.IntegrationDomains(dΩ=Measure(trians[:Ω], 2))
    a(x, y) = P.stiffness(mem, dom, FO.FieldMap(x, fmap),
      FO.FieldMap(y, fmap))
    l(y) = ∫(0.0 * y[1])dom[:dΩ]
    op = AffineFEOperator(a, l, X, Y)
    # K = 3*[1 -1; -1 1] + 4/6*[2 1; 1 2] per cell.
    @test Matrix(get_matrix(op)) ≈ reshape([26 / 3], 1, 1) atol=1e-12
    @test get_vector(op) ≈ [14.] atol=1e-12
    uh = FEFunction(X, ComplexF64[4])
    @test sort(real.(Gridap.FESpaces.get_dirichlet_dof_values(uh[1]))) ==
      [3., 3.]

    wrong_domain = P.Membrane(L=2., mᵨ=2., Tᵨ=3.,
      space_domain_symbol=:missing)
    @test_throws KeyError FEA.build_fe_spaces(
      [wrong_domain], trians, PH.FreqDomainConfig())
    real_fe = P.PotentialFlow(fe=PH.FESpaceConfig(vector_type=Vector{Float64}))
    @test_throws AssertionError FEA.build_fe_spaces(
      [real_fe], trians, PH.FreqDomainConfig())
    @test_throws ArgumentError FEA.build_fe_spaces(
      Any[42], trians, PH.FreqDomainConfig())
  end

  # -----------------------------------------------------------------------
  # Entity fe field backward compatibility
  # -----------------------------------------------------------------------

  @testset "Entity fe field defaults" begin
    fluid = P.PotentialFlow(ρw=1025.0, g=9.81)
    @test fluid.fe.order == 1

    fsurf = P.FreeSurface(ρw=1025.0, g=9.81, βₕ=0.5)
    @test fsurf.fe.order == 1

    mem = P.Membrane(L=20.0, mᵨ=1.0, Tᵨ=100.0)
    @test mem.fe.order == 1

    beam = P.EulerBernoulliBeam(L=1.0, mᵨ=1.0, EIᵨ=100.0)
    @test beam.fe.order == 1
    @test beam.fe.γ == 10.0
  end

  @testset "Entity fe field overrides" begin
    beam = P.EulerBernoulliBeam(L=1.0, mᵨ=1.0, EIᵨ=100.0,
                                fe=PH.FESpaceConfig(order=2))
    @test beam.fe.order == 2
    @test beam.fe.γ == 40.0
  end

  # -----------------------------------------------------------------------
  # build_fe_spaces: 3-field coupled problem
  # -----------------------------------------------------------------------

  @testset "build_fe_spaces — 3-field coupled" begin
    order = 1
    nx, ny = 10, 4
    domain = (0, 50, -10, 0)
    model = CartesianDiscreteModel(domain, (nx, ny))

    labels_Ω = get_face_labeling(model)
    add_tag_from_tags!(labels_Ω, "surface", [3, 4, 6])
    add_tag_from_tags!(labels_Ω, "bottom",  [1, 2, 5])

    Ω = Interior(model)
    Γ = Boundary(model, tags="surface")

    # Surface masking
    xm₀, xm₁ = 15.0, 35.0
    is_mem(xs) = let n=length(xs); x=(1/n)*sum(xs); (xm₀ <= x[1] <= xm₁) * (x[2] ≈ 0.0) end
    xΓ = get_cell_coordinates(Γ)
    Γm_mask = lazy_map(is_mem, xΓ)
    Γη  = Triangulation(Γ, findall(Γm_mask))
    Γκ  = Triangulation(Γ, findall(!, Γm_mask))

    fluid = P.PotentialFlow(ρw=1025.0, g=9.81, fe=PH.FESpaceConfig(order=order))
    fsurf = P.FreeSurface(ρw=1025.0, g=9.81, βₕ=0.5, fe=PH.FESpaceConfig(order=order), space_domain_symbol=:Γκ)
    mem   = P.Membrane(L=20.0, mᵨ=0.9, Tᵨ=98.1, fe=PH.FESpaceConfig(order=order), space_domain_symbol=:Γη)

    trians = G.TankTriangulations(Dict(:Ω => Ω, :Γκ => Γκ, :Γη => Γη))

    X, Y, fmap = FEA.build_fe_spaces([fluid, fsurf, mem], trians, PH.FreqDomainConfig(ω=2.0))

    # Check fmap
    @test fmap[:ϕ] == 1
    @test fmap[:κ] == 2
    @test fmap[:η_m] == 3
    @test length(fmap) == 3

    # Check spaces are valid MultiFieldFESpaces
    @test length(X) == 3
    @test length(Y) == 3
  end

  # -----------------------------------------------------------------------
  # build_fe_spaces: single beam with Dirichlet BCs
  # -----------------------------------------------------------------------

  @testset "build_fe_spaces — beam with Dirichlet" begin
    model = CartesianDiscreteModel((0, 1.0), (20,))

    beam = P.EulerBernoulliBeam(L=1.0, mᵨ=1.0, EIᵨ=100.0, g=0.0,
                                fe=PH.FESpaceConfig(order=2,
                                                     vector_type=Vector{ComplexF64},
                                                     dirichlet_tags="boundary",
                                                     dirichlet_value=0.0),
                                space_domain_symbol=:Ω)

    
    trians = G.TankTriangulations(Dict(:Ω => Interior(model)))
    X, Y, fmap = FEA.build_fe_spaces([beam], trians, PH.FreqDomainConfig())

    @test fmap[:η_b] == 1
    @test length(fmap) == 1
    @test length(X) == 1
    @test length(Y) == 1
  end

  @testset "build_fe_spaces — mixed entities with resonator array" begin
    model = CartesianDiscreteModel((0, 1, -1, 0), (8, 4))
    Ω = Interior(model)

    labels_Ω = get_face_labeling(model)
    add_tag_from_tags!(labels_Ω, "surface", [3, 4, 6])
    add_tag_from_tags!(labels_Ω, "bottom",  [1, 2, 5])

    Ω = Interior(model)
    Γ = Boundary(model, tags="surface")

    # Surface masking
    xm₀, xm₁ = 0.2, 0.8
    is_mem(xs) = let n=length(xs); x=(1/n)*sum(xs); (xm₀ <= x[1] <= xm₁) * (x[2] ≈ 0.0) end
    xΓ = get_cell_coordinates(Γ)
    Γm_mask = lazy_map(is_mem, xΓ)
    Γη  = Triangulation(Γ, findall(Γm_mask))
    Γκ  = Triangulation(Γ, findall(!, Γm_mask))
    trians = G.TankTriangulations(Dict(:Ω => Ω, :Γκ => Γκ, :Γη => Γη))

    fluid = P.PotentialFlow(fe=PH.FESpaceConfig(order=1), space_domain_symbol=:Ω)
    structure = P.Membrane(L=1.0, mᵨ=1.0, Tᵨ=100.0, fe=PH.FESpaceConfig(order=1), space_domain_symbol=:Γη)
    resn = P.resonator_array(2, 100.0, 500.0, 5.0)

    X, Y, fmap = FEA.build_fe_spaces(Any[fluid, structure, resn], trians, PH.FreqDomainConfig())

    @test fmap[:ϕ] == 1
    @test fmap[:η_m] == 2
    @test fmap[:q1] == 3
    @test fmap[:q2] == 4
    @test length(X) == 4
    @test length(Y) == 4

    # A resonator field may not be the first of several FE fields (Gridap
    # BlockMap limitation); the error names the entity and the fix.
    for cfg in (PH.FreqDomainConfig(), PH.TimeDomainConfig())
      err = @test_throws ArgumentError FEA.build_fe_spaces(
        Any[resn, fluid, structure], trians, cfg)
      msg = sprint(showerror, err.value)
      @test occursin("ResonatorArray at position 1", msg)
      @test occursin(":q1, :q2", msg)
    end
    # Two resonators alone already give two blocks: rejected too.
    @test_throws ArgumentError FEA.build_fe_spaces(
      Any[resn], trians, PH.FreqDomainConfig())
    # One resonator alone is a single block and needs no BlockMap mixing.
    X1, Y1, f1 = FEA.build_fe_spaces(Any[P.resonator_array(1, 1., 1., 0.)],
      trians, PH.FreqDomainConfig())
    @test f1 == Dict(:q1 => 1)
    @test num_free_dofs(Y1) == 1
  end

  # -----------------------------------------------------------------------
  # build_fe_spaces integrates with weak forms
  # -----------------------------------------------------------------------

  @testset "build_fe_spaces — integration with weak forms" begin
    order = 1
    nx, ny = 10, 4
    domain = (0, 50, -10, 0)
    model = CartesianDiscreteModel(domain, (nx, ny))

    labels_Ω = get_face_labeling(model)
    add_tag_from_tags!(labels_Ω, "surface", [3, 4, 6])
    add_tag_from_tags!(labels_Ω, "bottom",  [1, 2, 5])
    add_tag_from_tags!(labels_Ω, "inlet",   [7])

    Ω = Interior(model)
    Γ = Boundary(model, tags="surface")
    Γin = Boundary(model, tags="inlet")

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

    fluid = P.PotentialFlow(ρw=1025.0, g=9.81, fe=PH.FESpaceConfig(order=order, vector_type=Vector{ComplexF64}), space_domain_symbol=:Ω)
    fsurf = P.FreeSurface(ρw=1025.0, g=9.81, βₕ=0.5, fe=PH.FESpaceConfig(order=order, vector_type=Vector{ComplexF64}), space_domain_symbol=:Γκ)
    mem   = P.Membrane(L=20.0, mᵨ=0.9, Tᵨ=98.1, fe=PH.FESpaceConfig(order=order, vector_type=Vector{ComplexF64}), space_domain_symbol=:Γη)

    trians = G.TankTriangulations(Dict(:Ω => Ω, :Γκ => Γκ, :Γη => Γη))
    X, Y, fmap = FEA.build_fe_spaces([fluid, fsurf, mem], trians, PH.FreqDomainConfig())

    dΩ   = Measure(Ω, degree)
    dΓm  = Measure(Γm, degree)
    dΓfs = Measure(Γfs, degree)
    dΓin = Measure(Γin, degree)

    dom = G.IntegrationDomains(dΩ=dΩ, dΓκ=dΓfs, dΓη=dΓm, dΓin=dΓin)

    ω = 2.0

    a((ϕ,κ,η),(w,u,v)) = begin
      xd = FO.FieldMap((ϕ,κ,η), fmap)
      yd = FO.FieldMap((w,u,v), fmap)
      P.weakform(fluid, dom, ω, xd, yd) +
      P.weakform(fsurf, dom, ω, xd, yd) +
      P.weakform(mem, dom, ω, xd, yd) +
      P.weakform(fluid, fsurf, dom, ω, xd, yd) +
      P.weakform(fluid, mem, dom, ω, xd, yd)
    end

    l((w,u,v)) = ∫(0.0 * w)dΓin

    op = AffineFEOperator(a, l, X, Y)
    A  = get_matrix(op)
    @test size(A, 1) > 0
    @test nnz(A) > 0
  end

end

@testset "Mixed-order field ordering" begin
  model = CartesianDiscreteModel((0., 2.), (2,))
  trians = G.TankTriangulations(Dict(:Ω => Interior(model)))
  beam = P.TimoshenkoBeam(
    E=10., ν=0.25, h_beam=0.2, b_beam=1., ρ_s=2.,
    tangent=VectorValue(1.), space_domain_symbol=:Ω)
  fluid = P.PotentialFlow(space_domain_symbol=:Ω)
  X, Y, fmap = FEA.build_fe_spaces(
    [beam, fluid], trians, PH.FreqDomainConfig())
  @test fmap == Dict(:w => 1, :θ => 2, :ϕ => 3)
  @test [num_free_dofs(V) for V in Y.spaces] == [5, 3, 3]
  @test num_free_dofs(X) == 11
  xw = real.(get_free_dof_values(interpolate(x -> x[1], Y[1])))
  xθ = real.(get_free_dof_values(interpolate(x -> x[1], Y[2])))
  @test sort(xw) == [0., 0.5, 1., 1.5, 2.]
  @test sort(xθ) == [0., 1., 2.]
end
