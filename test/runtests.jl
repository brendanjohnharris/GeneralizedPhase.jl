using SafeTestsets

@safetestset "GeneralizedPhase" begin
    using AxisKeys
    using DSP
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

    @testset "Last sample" begin # It has no next sample, and so no frequency
        @test GeneralizedPhase.ifreq(ComplexF64[1, im, -1], 0.25) ≈ [1, 1, 0]
        t = 0.005:0.005:1
        x = cos.(2π * 20 .* t) .+ 0.5 .* cos.(2π * 27 .* t) # Never below 13 Hz, so there is nothing to correct
        for a in (-1, -1.0e5) # Negative at the end, in two units
            @test cis.(_generalized_phase(a .* x, 200)) ≈ sign.(hilbert(a .* x))
        end
        @test _generalized_phase(1.0e5 .* x, 200, 5) ≈ _generalized_phase(x, 200, 5)
    end

    @testset "Muller example" begin
        include("./example.jl")
    end
end
