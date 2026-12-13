using Test
using Gridap
import HydroElasticFEM.Geometry as G
import HydroElasticFEM.Physics as P

@testset "Independent geometry properties" begin
  # The expected values below are analytic rectangle/box measures, not
  # measurements of a second package-generated geometry.
  @testset "2D rectangle and its surface partition" begin
    beam = G.StructureDomain(L = 1.0, x₀ = [1.0, 1.0])
    damping = G.DampingZone(L = 0.5, x₀ = [0.0, 1.0])
    point = G.ResonatorDomain(location = [1.25, 1.0])
    tank = G.TankDomain(L = 4.0, H = 1.0, nx = 8, ny = 2,
      structure_domains = [beam], damping_zones = [damping],
      resonator_domains = [point])
    tr = G.build_triangulations(tank, G.build_model(tank))
    dom = G.get_integration_domains(tr)

    @test G.ambient_dimension(tank) == G.manifold_dimension(tank) == 2
    @test num_cells(tr[:Ω]) == 16
    @test num_cells(tr[:Γ]) == 8
    coords = collect(Iterators.flatten(get_cell_coordinates(tr[:Ω])))
    @test extrema(p[1] for p in coords) == (0.0, 4.0)
    @test extrema(p[2] for p in coords) == (0.0, 1.0)
    for (key, expected) in (:dΩ => 4.0, :dΓbot => 4.0, :dΓin => 1.0,
                            :dΓout => 1.0, :dΓη => 1.0, :dΓη_1 => 1.0,
                            :dΓd_1 => 0.5, :dΓfs => 2.5, :dΓκ => 3.0,
                            :dΛ∂η_1 => 2.0)
      @test sum(∫(1.0)dom[key]) ≈ expected atol = 1e-12 rtol = 0
    end
    @test num_cells(tr[:Λ_structures][1]) == 1
    @test sum(dom[:δ_p](x -> x[1] + 2x[2])) ≈ 3.25 atol = 1e-12 rtol = 0

    for (key, normal, expected) in (
      (:Γin, VectorValue(-1.0, 0.0), 1.0),
      (:Γout, VectorValue(1.0, 0.0), 1.0),
      (:Γbot, VectorValue(0.0, -1.0), 4.0),
      (:Γη, VectorValue(0.0, 1.0), 1.0),
      (:Γ_d, VectorValue(0.0, 1.0), 0.5),
      (:Γfs, VectorValue(0.0, 1.0), 2.5))
      n = get_normal_vector(tr[key])
      @test sum(∫(n ⋅ normal)Measure(tr[key], 2)) ≈ expected atol = 1e-12 rtol = 0
    end
  end

  @testset "3D extrusion and traces" begin
    plate = G.StructureDomain(L = 1.0, W = 1.0, x₀ = [1.0, -0.5, 0.0])
    damping = G.DampingZone(L = 0.5, x₀ = [0.0, -1.0, 0.0])
    box = G.CartesianDomain(mins = (0.0, -1.0, -1.0),
      maxs = (4.0, 1.0, 0.0), parts = (8, 4, 2))
    point = G.ResonatorDomain(location = [1.25, -0.25, 0.0])
    tank = G.TankDomain(box; structure_domains = [plate], damping_zones = [damping],
      resonator_domains = [point])
    tr = G.build_triangulations(tank, G.build_model(tank))
    dom = G.get_integration_domains(tr)

    @test G.ambient_dimension(tank) == G.manifold_dimension(tank) == 3
    @test num_cells(tr[:Ω]) == 64
    @test num_cells(tr[:Γ]) == 32
    @test num_cells(tr[:Γη]) == 4
    @test num_cells(tr[:Λη]) == 4
    @test num_cells(tr[:∂Γη]) == 8
    @test sum(dom[:δ_p](x -> x[1] + 2x[2] + x[3])) ≈ 0.75 atol = 1e-12 rtol = 0
    coords = collect(Iterators.flatten(get_cell_coordinates(tr[:Ω])))
    @test extrema(p[1] for p in coords) == (0.0, 4.0)
    @test extrema(p[2] for p in coords) == (-1.0, 1.0)
    @test extrema(p[3] for p in coords) == (-1.0, 0.0)
    for (key, expected) in (:dΩ => 8.0, :dΓbot => 8.0, :dΓin => 2.0,
                            :dΓout => 2.0, :dΓlateral => 8.0, :dΓη => 1.0,
                            :dΓη_1 => 1.0, :dΓd_1 => 1.0, :dΓfs => 6.0,
                            :dΓκ => 7.0, :dΛ∂η_1 => 4.0)
      @test sum(∫(1.0)dom[key]) ≈ expected atol = 1e-12 rtol = 0
    end
    for (key, normal, expected) in (
      (:Γin, VectorValue(-1.0, 0.0, 0.0), 2.0),
      (:Γout, VectorValue(1.0, 0.0, 0.0), 2.0),
      (:Γbot, VectorValue(0.0, 0.0, -1.0), 8.0),
      (:Γη, VectorValue(0.0, 0.0, 1.0), 1.0),
      (:Γ_d, VectorValue(0.0, 0.0, 1.0), 1.0),
      (:Γfs, VectorValue(0.0, 0.0, 1.0), 6.0))
      n = get_normal_vector(tr[key])
      @test sum(∫(n ⋅ normal)Measure(tr[key], 2)) ≈ expected atol = 1e-12 rtol = 0
    end
    # Each lateral wall has area 4 and its normal points away from y = 0.
    n = dom[:nΓlateral]
    sign_y(x) = sign(x[2])
    @test sum(∫(sign_y * (n ⋅ VectorValue(0.0, 1.0, 0.0)))dom[:dΓlateral]) ≈ 8.0 atol = 1e-12 rtol = 0
    for (name, expected) in ("fluid" => 8.0, "free_surface" => 8.0,
                             "seabed" => 8.0, "inlet" => 2.0,
                             "outlet" => 2.0, "lateral_walls" => 8.0)
      for domain in (box, tank)
        @test sum(∫(1.0)Measure(G.get_boundary(domain, name), 2)) ≈ expected atol = 1e-12 rtol = 0
      end
    end
    @test sum(∫(1.0)Measure(G.get_boundary(tank, "structure"), 2)) ≈ 1.0 atol = 1e-12 rtol = 0
  end

  @testset "Reversed 3D joint segment" begin
    plate = G.StructureDomain(L = 2.0, W = 1.0, x₀ = [1.0, 0.0, 1.0])
    for segment in (([2.0, 0.0, 1.0], [2.0, 1.0, 1.0]),
                    ([2.0, 1.0, 1.0], [2.0, 0.0, 1.0]))
      joint = G.JointLineDomain(segments = [segment], domain_symbol = :dΛjoint, normal_symbol = :njoint)
      tank = G.TankDomain(L = 4.0, W = 2.0, H = 1.0, nx = 8, ny = 4, nz = 2,
        structure_domains = [plate], joint_domains = [joint])
      tr = G.build_triangulations(tank, G.build_model(tank))
      dom = G.get_integration_domains(tr)
      @test num_cells(tr[:Λ_joints][1]) == 2
      @test sum(∫(1.0)dom[:dΛjoint]) ≈ 1.0 atol = 1e-12 rtol = 0
      @test sum(∫(abs(dom[:njoint].⁺ ⋅ VectorValue(1.0, 0.0, 0.0)))dom[:dΛjoint]) ≈ 1.0 atol = 1e-12 rtol = 0
    end
  end

  @testset "Validation and centroid selection" begin
    @test_throws ErrorException G.CartesianDomain(mins = (0.0, 0.0), maxs = (1.0,), parts = (2, 2))
    @test_throws ArgumentError G.CartesianDomain(L = 2.0, H = 1.0, nx = 4, ny = 2, is_periodic = (true,))
    @test_throws ErrorException G.CartesianDomain(L = 2.0, H = 1.0, W = 1.0, nx = 4, ny = 2)
    @test_throws ErrorException G.get_boundary(G.TankDomain(), "not-a-tag")
    for length in (0.0, -0.5)
      @test_throws ErrorException G.TankDomain(damping_zones = [G.DampingZone(L = length)])
      @test_throws ErrorException G.TankDomain(structure_domains = [G.StructureDomain(L = length)])
    end
    @test_throws ErrorException G.TankDomain(structure_domains = [
      G.StructureDomain(L = 1.0, x₀ = [0.0, 1.0], manifold_dim = 2)])
    outside = G.TankDomain(structure_domains = [G.StructureDomain(L = 1.0, x₀ = [5.0, 1.0])])
    @test_throws ErrorException G.build_triangulations(outside, G.build_model(outside))
    duplicate = G.TankDomain(structure_domains = [
      G.StructureDomain(L = 0.5, x₀ = [1.0, 1.0]),
      G.StructureDomain(L = 0.5, x₀ = [2.0, 1.0])])
    @test_throws ErrorException G.build_triangulations(duplicate, G.build_model(duplicate))
    bad_point = G.ResonatorDomain(location = [9.0, 1.0], trian_symbol = :Γfs)
    tank_with_bad_point = G.TankDomain(resonator_domains = [bad_point])
    bad_tr = G.build_triangulations(tank_with_bad_point, G.build_model(tank_with_bad_point))
    @test_throws AssertionError G.get_integration_domains(bad_tr)

    # The descriptor cuts cells; membership follows cell centroids, not clipping.
    beam = G.StructureDomain(L = 0.6, x₀ = [0.7, 1.0])
    tank = G.TankDomain(L = 2.0, H = 1.0, nx = 4, ny = 2, structure_domains = [beam])
    tr = G.build_triangulations(tank, G.build_model(tank))
    @test sum(∫(1.0)Measure(tr[:Γη], 2)) ≈ 1.0 atol = 1e-12 rtol = 0
    points = collect(Iterators.flatten(get_cell_coordinates(tr[:Γη])))
    @test extrema(p[1] for p in points) == (0.5, 1.5)
  end

  @testset "Overlapping zones are unions, not disjoint partitions" begin
    a = G.StructureDomain(L = 1.0, x₀ = [1.0, 1.0], domain_symbol = :Γa)
    b = G.StructureDomain(L = 1.0, x₀ = [1.5, 1.0], domain_symbol = :Γb)
    d = G.DampingZone(L = 1.0, x₀ = [1.5, 1.0])
    tank = G.TankDomain(L = 4.0, H = 1.0, nx = 8, ny = 2,
      structure_domains = [a, b], damping_zones = [d])
    tr = G.build_triangulations(tank, G.build_model(tank))
    for (key, expected) in (:Γa => 1.0, :Γb => 1.0, :Γη => 1.5,
                            :Γ_d => 1.0, :Γfs => 2.5, :Γκ => 2.5)
      @test sum(∫(1.0)Measure(tr[key], 2)) ≈ expected atol = 1e-12 rtol = 0
    end
  end

  @testset "Invalid box dimensions and ramp direction" begin
    @test_throws ArgumentError G.TankDomain(L = 0.0, H = 1.0, nx = 4, ny = 2)
    @test_throws ArgumentError G.TankDomain(L = 4.0, H = -1.0, nx = 4, ny = 2)
    @test_throws ArgumentError G.TankDomain(L = 4.0, H = 1.0, nx = 0, ny = 2)
    @test_throws ArgumentError G.CartesianDomain(
      mins = (1.0, 0.0), maxs = (0.0, 1.0), parts = (2, 2))
    @test_throws ArgumentError G.TankDomain(L = 4.0, W = 0.0, H = 1.0, nx = 4, ny = 2, nz = 2)
    @test_throws ArgumentError G.CartesianDomain(
      mins = (0.0, 0.0, 0.0), maxs = (1.0, 1.0, 1.0), parts = (1, 1, -1))
    @test_throws ArgumentError G.CartesianDomain(
      mins = (0.0, 0.0), maxs = (Inf, 1.0), parts = (2, 2))
    @test_throws ArgumentError P.ramp_profile(x_start = 0.0, x_end = 1.0, direction = (0.0, 0.0))
    @test_throws ArgumentError P.ramp_profile(x_start = 0.0, x_end = 1.0, direction = (Inf, 0.0))
    @test_throws ArgumentError P.ramp_profile(x_start = 0.0, x_end = 1.0, direction = ())
    tiny = P.ramp_profile(x_start = 0.0, x_end = 2.0, direction = (1e-300, 0.0))
    @test tiny((1.0, 0.0)) ≈ 0.25 atol = 1e-12 rtol = 0
  end

  @testset "Damping ramps" begin
    forward = P.ramp_profile(x_start = 1.0, x_end = 3.0)
    reverse = P.ramp_profile(x_start = 3.0, x_end = 1.0)
    for (x, a, b) in ((0.0, 0.0, 1.0), (1.0, 0.0, 1.0),
                      (2.0, 0.25, 0.25), (3.0, 1.0, 0.0), (4.0, 1.0, 0.0))
      @test forward((x, 0.0)) ≈ a atol = 1e-12 rtol = 0
      @test reverse((x, 0.0)) ≈ b atol = 1e-12 rtol = 0
    end
    diagonal = P.ramp_profile(x_start = 0.0, x_end = 2.0, direction = (0.0, 3.0))
    @test diagonal((100.0, 1.0)) ≈ 0.25 atol = 1e-12 rtol = 0
    @test_throws ArgumentError P.ramp_profile(x_start = 1.0, x_end = 1.0)
  end

  @testset "Manually specified Gmsh rectangle" begin
    if Sys.isapple() && Sys.ARCH == :aarch64
      @test_skip "GridapGmsh JIT crash on macOS ARM64"
    else
      mesh = joinpath(@__DIR__, "..", "fixtures", "meshes", "tank2d.msh")
      domain = G.GmshDomain(mesh)
      tr = G.build_triangulations(domain, G.build_model(domain))
      @test num_cells(tr[:Ω]) == 5
      for (key, expected) in (:Ω => 2.0, :Γbot => 2.0, :Γin => 1.0,
                              :Γout => 1.0, :Γη => 1.0, :Γfs => 1.0)
        @test sum(∫(1.0)Measure(tr[key], 2)) ≈ expected atol = 1e-12 rtol = 0
      end
      @test_throws ErrorException G.get_boundary(domain, "missing")
      missing = joinpath(@__DIR__, "..", "fixtures", "meshes", "tank2d_missing_tags.msh")
      @test_throws ErrorException G.GmshDomain(missing)
    end
  end
end
