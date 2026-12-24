using SafeTestsets

@safetestset "GeneralizedPhase" begin
    using AxisKeys
    using GeneralizedPhase
    using Test
    using HTTP
    using CairoMakie

    @testset "Band-pass filter" begin
        fs = 1000
        t = 0:(1 / fs):10
        mid = 2000:8000 # Away from the edges
        x = sin.(2π * 20 .* t) # Inside the default band
        @test GeneralizedPhase._phasefilter(x, fs)[mid] ≈ x[mid] rtol = 1.0e-2
        y = sin.(2π * 100 .* t) # Outside
        @test maximum(abs, GeneralizedPhase._phasefilter(y, fs)[mid]) < 1.0e-2
    end

    @testset "Muller example" begin
        include("./example.jl")
    end
end
