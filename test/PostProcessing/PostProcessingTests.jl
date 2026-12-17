using Test

include("PostProcessingBenchmarkManifest.jl")

@testset "PostProcessing - wave decomposition" include("WaveDecompositionTests.jl")
@testset "PostProcessing - R/T/A coefficients" include("CoefficientsTests.jl")
