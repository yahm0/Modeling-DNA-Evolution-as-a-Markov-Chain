#!/usr/bin/env julia
# Regenerate figures/convergence.png from the JukesCantor model.
# Run with:  julia --project scripts/make_figure.jl

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

using Plots
include(joinpath(@__DIR__, "..", "src", "JukesCantor.jl"))
using .JukesCantor: BASES, jc_matrix, trajectory, nstar, summary_table

const α = 0.01            # substitution rate per generation
const ε = 0.01            # stabilization tolerance
const START = "A"         # starting base
const NGEN = 300          # generations on the x-axis

P = jc_matrix(α)
H = trajectory(P, START, NGEN)
gen = 0:NGEN
si = findfirst(==(START), BASES)
others = setdiff(1:4, [si])
n_star = nstar(α, ε)
other_label = join(BASES[others], " = ") * "  (identical by symmetry)"

gr()
plt = plot(gen, H[:, si];
    label = "$START  (starting base)", lw = 3, color = :seagreen,
    legend = :right, size = (760, 440), dpi = 150)
plot!(plt, gen, H[:, others[1]]; label = other_label, lw = 3, color = :purple)
hline!(plt, [0.25]; ls = :dash, color = :gray, label = "stationary = ¼")
vline!(plt, [n_star]; ls = :dot, color = :gray, label = "n* ≈ $n_star")
xlabel!(plt, "generation n")
ylabel!(plt, "base probability")
title!(plt, "Jukes-Cantor: every base relaxes to ¼ in ~$n_star generations")
ylims!(plt, 0, 1)

outdir = joinpath(@__DIR__, "..", "figures")
mkpath(outdir)
outfile = joinpath(outdir, "convergence.png")
savefig(plt, outfile)
println("wrote ", outfile)
println(summary_table(α, ε))
