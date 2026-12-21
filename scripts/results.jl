# Prints every number reported in the paper.
# Run with:  julia --project scripts/results.jl
using Printf, Random, Statistics
include(joinpath(@__DIR__, "..", "src", "JukesCantor.jl"))
using .JukesCantor

println("Convergence time, tolerance 0.01: rate, exact, bound")
for α in (0.001, 0.01, 0.05, 0.1)
    @printf("%6.3f %6d %6d\n", α, exact_nstar(α, 0.01), nstar(α, 0.01))
end
@printf("largest deviation at n = 105, 106, 113: %.5f %.5f %.5f\n", (0.75 * 0.96^n for n in (105, 106, 113))...)

const α, SITES, REPS = 0.01, 1000, 1000
println("\nEstimated generations from $SITES sites, $REPS data sets:")
println("  n   q expected   uncorrected   mean estimate   sd   predicted sd   % undefined")
for n in (20, 40, 80, 120)
    rng = MersenneTwister(n)
    q = [simulate_differences(rng, α, n, SITES) for _ in 1:REPS]
    est = filter(!isnan, estimate_generations.(q, α))
    p = expected_difference(α, n)
    sd = 4 / 3 * sqrt(p * (1 - p) / SITES) / ((1 - 4p / 3) * abs(log(1 - 4α)))
    @printf("%4d %8.4f %12.1f %14.1f %9.1f %10.1f %10.1f\n",
        n, p, mean(q) / 3α, mean(est), std(est), sd, 100 * (1 - length(est) / REPS))
end
