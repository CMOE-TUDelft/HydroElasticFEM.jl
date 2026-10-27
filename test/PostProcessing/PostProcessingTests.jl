using Test

@testset "PostProcessing - wave decomposition" include("WaveDecompositionTests.jl")
@testset "PostProcessing - R/T/A coefficients" include("CoefficientsTests.jl")
@testset "PostProcessing - rigid-body coefficients" include("RigidBodyCoefficientsTests.jl")
@testset "PostProcessing - finite-draft barge" include("RigidBodyBargeTests.jl")
@testset "PostProcessing - two boxes with a gap" include("RigidBodyGapTests.jl")
@testset "PostProcessing - resonators on a rigid body" include("RigidBodyResonatorTests.jl")
@testset "PostProcessing - 3D rigid bodies" include("RigidBody3DTests.jl")
