using Test
using Gridap
import HydroElasticFEM.Physics as P

@testset "Physics - module interface" begin

  # Abstract base type exists
  @test P.PhysicsParameters isa Type

  # Default print_parameters throws for unknown subtypes
  struct _TestParams <: P.PhysicsParameters end
  @test_throws ErrorException P.print_parameters(_TestParams())

  # print_parameters works for concrete types
  ρw = 1025.0
  mem = P.Membrane(L=20.0, mᵨ=922.5/ρw, Tᵨ=98.1, τ=0.0)
  @test_nowarn P.print_parameters(mem)
  beam = P.EulerBernoulliBeam(L=20.0, mᵨ=192.956/ρw, EIᵨ=500e6*6.667e-4/ρw, τ=0.0)
  @test_nowarn P.print_parameters(beam)
  tbeam = P.TensionedEulerBernoulliBeam(L=20.0, mᵨ=192.956/ρw, EIᵨ=500e6*6.667e-4/ρw, Tᵨ=98.1, τ=0.0)
  @test_nowarn P.print_parameters(tbeam)
  resn = P.ResonatorSingle(M=1e3, K=5.9e3, C=0.0)
  @test_nowarn P.print_parameters(resn)
end

@testset "Physics - Physics modules" begin

  @testset "PotentialFlow" include("PotentialFlowTests.jl")
  @testset "Membrane" include("MembraneTests.jl")
  @testset "EulerBernoulliBeam" include("EulerBernoulliBeamTests.jl")
  @testset "TensionedEulerBernoulliBeam" include("TensionedEulerBernoulliBeamTests.jl")
  @testset "Resonator" include("ResonatorTests.jl")
  @testset "ResonatorArray forms" include("ResonatorArrayFormsTests.jl")
  @testset "Resonator host coupling" include("ResonatorHostCouplingTests.jl")
  @testset "FreeSurface" include("FreeSurfaceTests.jl")
  @testset "DampingZone consistency" include("DampingZoneConsistencyTests.jl")
  @testset "StructuralDampingZone" include("StructuralDampingZoneTests.jl")
  @testset "StructuralDampingZone dispersion" include("StructuralDampingZoneDispersionTests.jl")
  @testset "StructuralDampingZone time domain" include("StructuralDampingZoneTimeDomainTests.jl")
  @testset "StructuralDampingZone 3D plate" include("StructuralDampingZone3DTests.jl")
  @testset "Helpers" include("HelpersTests.jl")
  @testset "Velocity Neumann BC" include("VelocityNeumannBCTests.jl")

end

@testset "3D sloshing" include("Sloshing3DTests.jl")
@testset "Beam-plate consistency" include("BeamPlateConsistencyTests.jl")
@testset "KirchhoffLovePlate" include("KirchhoffLovePlateTests.jl")
@testset "KirchhoffLovePlate per-structure keys" include("KirchhoffLovePlatePerStructureTests.jl")
@testset "PlateConnection" include("PlateConnectionTests.jl")
@testset "KirchhoffLovePlate line joints" include("KirchhoffLovePlateJointTests.jl")
@testset "TimoshenkoBeam" include("TimoshenkoBeamTests.jl")
@testset "RigidBody spike" include("RigidBodySpikeTests.jl")
@testset "RigidBody" include("RigidBodyTests.jl")
@testset "RigidBody connections" include("RigidBodyConnectionTests.jl")
@testset "Rigid–elastic connections" include("RigidElasticConnectionTests.jl")
