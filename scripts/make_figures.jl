#!/usr/bin/env julia
# Rebuilds the figures: PNG for the README, PDF for the paper.
# Run with:  julia --project scripts/make_figures.jl
ENV["GKSwstype"] = "100"                                 # no display needed
using Plots
include(joinpath(@__DIR__, "..", "src", "JukesCantor.jl"))
using .JukesCantor

const FIGDIR = joinpath(@__DIR__, "..", "figures")
const α = 0.01            # substitution rate per generation
const ε = 0.01            # tolerance
default(; fontfamily = "Computer Modern", size = (620, 340), grid = false, framestyle = :box,
    left_margin = 4Plots.mm, bottom_margin = 4Plots.mm)

function save(plt, name)
    savefig(plt, joinpath(FIGDIR, name * ".pdf"))
    plot!(plt; dpi = 200)
    savefig(plt, joinpath(FIGDIR, name * ".png"))
end

H = trajectory(jc_matrix(α), "A", 200)
n = exact_nstar(α, ε)
plt = plot(0:200, H[:, 1]; label = "A (starting base)", lw = 2, color = :seagreen,
    xlabel = "generation n", ylabel = "probability", ylims = (0, 1), legend = :topright)
plot!(plt, 0:200, H[:, 2]; label = "C, G, T (equal by symmetry)", lw = 2, color = :purple)
hline!(plt, [0.25]; ls = :dash, color = :gray, label = "stationary, 1/4")
vline!(plt, [n]; ls = :dot, lw = 1.5, color = :black, label = "within $ε from n = $n")
save(plt, "convergence")

plt = plot(0:150, 3α .* (0:150); label = "substitutions per site", lw = 2, ls = :dash,
    color = :firebrick, xlabel = "generation n", ylabel = "per site", ylims = (0, 1.5),
    legend = :topright)
plot!(plt, 0:150, expected_difference.(α, 0:150); label = "observed differences", lw = 2,
    color = :steelblue)
hline!(plt, [0.75]; ls = :dot, color = :gray, label = "saturation, 3/4")
save(plt, "saturation")
