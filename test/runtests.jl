using Test
using LinearAlgebra: I, diag
using Random: MersenneTwister
using Statistics: mean, std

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
        for (rate, exact, bound) in ((0.001, 1078, 1149), (0.01, 106, 113), (0.05, 20, 21), (0.1, 9, 10))
            @test exact_nstar(rate, 0.01) == exact
            @test nstar(rate, 0.01) == bound
            # compare with the matrix powers themselves
            deviation(n) = maximum(abs.(distribution_at(jc_matrix(rate), "A", n) .- 0.25))
            @test deviation(exact) < 0.01 <= deviation(exact - 1)
        end
        @test [round(0.75 * 0.96^n; digits = 5) for n in (105, 106, 113)] == [0.01032, 0.00990, 0.00744]
        @test exact_nstar(1 / 4, ε) == nstar(1 / 4, ε) == 1     # uniform after one step
        @test exact_nstar(α, 0.8) == 0                          # already within tolerance
        @test_throws DomainError exact_nstar(0, ε)              # never mutates
        @test_throws DomainError nstar(0.4, ε)
    end

    @testset "n-step formula" begin
        for n in (1, 7, 50)
            same, other = distribution_at(P, "C", n)[[2, 1]]
            @test same ≈ 1 / 4 + 3 / 4 * (1 - 4α)^n
            @test other ≈ 1 / 4 - 1 / 4 * (1 - 4α)^n
            @test expected_difference(α, n) ≈ 1 - same
            @test estimate_generations(1 - same, α) ≈ n
        end
        @test isnan(estimate_generations(0.75, α))
        @test isnan(jc_distance(0.8))
        @test jc_distance(expected_difference(α, 1)) ≈ 0.0306 atol = 5e-5
        @test jc_distance(expected_difference(1e-6, 1000)) ≈ 3e-6 * 1000 rtol = 1e-5
    end

    @testset "simulated distances" begin
        # generations, expected q, uncorrected, mean estimate, sd, predicted sd, % undefined
        table = [
            (20, 0.4185, 14.0, 20.0, 1.1, 1.2, 0.0), (40, 0.6035, 20.1, 40.1, 2.6, 2.6, 0.0),
            (80, 0.7214, 24.0, 83.1, 16.1, 12.1, 1.6), (120, 0.7444, 24.8, 105.6, 22.0, 60.4, 36.5),
        ]
        for (n, p, raw, average, spread, predicted, undefined) in table
            rng = MersenneTwister(n)
            q = [simulate_differences(rng, α, n, 1000) for _ in 1:1000]
            est = filter(!isnan, estimate_generations.(q, α))
            p_n = expected_difference(α, n)
            @test p_n ≈ p atol = 5.1e-5
            @test mean(q) / 3α ≈ raw atol = 0.051
            @test mean(est) ≈ average atol = 0.051
            @test std(est) ≈ spread atol = 0.051
            @test 4 / 3 * sqrt(p_n * (1 - p_n) / 1000) / ((1 - 4p_n / 3) * abs(log(1 - 4α))) ≈ predicted atol = 0.051
            @test 100 * (1 - length(est) / 1000) ≈ undefined atol = 0.051
        end
    end

    @testset "trajectory relaxes to uniform" begin
        H = trajectory(P, "A", 5000)
        @test H[1, :] == [1.0, 0.0, 0.0, 0.0]                   # starts as a spike on A
        @test H[end, :] ≈ fill(0.25, 4) atol = 1e-6            # ends uniform
        @test distribution_at(P, "A", 0) == [1.0, 0.0, 0.0, 0.0]
    end
end
