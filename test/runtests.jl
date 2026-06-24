using Test
using LinearAlgebra: I, diag

include(joinpath(@__DIR__, "..", "src", "JukesCantor.jl"))
using .JukesCantor

@testset "JukesCantor" begin
    α = 0.01
    ε = 0.01
    P = jc_matrix(α)

    @testset "transition matrix" begin
        @test size(P) == (4, 4)
        @test all(P .>= 0)
        @test all(isapprox.(vec(sum(P, dims = 2)), 1))          # rows sum to 1
        @test all(isapprox.(diag(P), 1 - 3α))
        @test P ≈ (1 - 4α) * Matrix(I, 4, 4) + α * ones(4, 4)   # P = (1-4α)I + αJ
    end

    @testset "stationary distribution" begin
        π = stationary(P)
        @test π ≈ fill(0.25, 4)
        @test P' * π ≈ π                                        # πP = π
    end

    @testset "eigenvalues" begin
        λ = eigenvalues(P)
        @test λ[1] ≈ 1
        @test all(isapprox.(λ[2:4], 1 - 4α))
        @test slem(α) ≈ abs(1 - 4α)
    end

    @testset "convergence time" begin
        @test nstar(0.01, 0.01) == 113                          # the headline result
        @test nstar(α, ε) == ceil(Int, log(ε) / log(slem(α)))
    end

    @testset "trajectory relaxes to uniform" begin
        H = trajectory(P, "A", 5000)
        @test H[1, :] == [1.0, 0.0, 0.0, 0.0]                   # starts as a spike on A
        @test H[end, :] ≈ fill(0.25, 4) atol = 1e-6            # ends uniform
        @test distribution_at(P, "A", 0) == [1.0, 0.0, 0.0, 0.0]
    end
end
