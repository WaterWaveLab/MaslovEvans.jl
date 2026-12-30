# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using Test
using MaslovEvans

@testset "MaslovEvans.jl" begin
    @testset "Method ambiguities" begin
        @test isempty(Test.detect_ambiguities(MaslovEvans))
    end

    @testset "Pillar 1A/1B: Exterior algebra, symplectic Maslov, periodic, and fronts" begin
        include("test_symplectic_maslov.jl")
    end

    @testset "Pillar 1C/2A: Complex, symplectified, and continuous-orth Evans + Kato" begin
        include("test_evans_engines.jl")
    end

    @testset "Pillar 1D/2B: Transversality, Krein, edge, forced-KdV, SL, and benchmarks" begin
        include("test_transversality_benchmarks.jl")
    end

    @testset "Cross-pillar integration and multi-precision verification" begin
        include("test_integration.jl")
    end
end
