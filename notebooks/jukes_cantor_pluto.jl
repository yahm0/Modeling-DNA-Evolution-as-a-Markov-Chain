### A Pluto.jl notebook ###
# v0.19.46

using Markdown
using InteractiveUtils

# This Pluto notebook uses @bind for interactivity. When running this notebook outside of Pluto, the following 'mock version' of @bind gives bound variables a default value (instead of an error).
macro bind(def, element)
    #! format: off
    quote
        local iv = try Base.loaded_modules[Base.PkgId(Base.UUID("6e696c72-6542-2067-7265-42206c756150"), "AbstractPlutoDingetjes")].Bonds.initial_value catch; b -> missing; end
        local el = $(esc(element))
        global $(esc(def)) = Core.applicable(Base.get, el) ? Base.get(el) : iv(el)
        el
    end
    #! format: on
end

# ╔═╡ e14d438b-1ce8-4d58-9813-ff2f923400ac
md"""
# DNA Site Evolution: Jukes-Cantor (interactive Pluto)
### A discrete-time Markov chain on {A, C, G, T}

One DNA site mutating between the four bases over generations, via the **Jukes-Cantor (1969)** model: the **stationary distribution** (long-run base frequencies) and the **rate of convergence** (generations to stabilize).

Everything below is **reactive** — every control feeds the matrix, eigenvalues, and plots, which recompute live. Things to try:
- Drag **α** up → mutations are faster, so the site stabilizes in fewer generations (n\* drops).
- Change the **start base** → by symmetry it always lands on ¼ each; only which curve starts high changes.
- **Scrub** the generation slider → watch the four-base distribution morph from a spike toward uniform.
"""

# ╔═╡ b17b6b7b-72fe-464a-96d3-7405dc0f7f11
begin
    # Activating the repo environment also turns off Pluto's own package manager.
    import Pkg
    Pkg.activate(joinpath(@__DIR__, ".."))
    using Printf, Plots, PlutoUI
    include(joinpath(@__DIR__, "..", "src", "JukesCantor.jl"))
    using .JukesCantor
end

# ╔═╡ 9fcdc2d4-1377-4c8c-81d0-e215a67c4d57
md"""
### Controls — drag to explore

| parameter | control |
|:--|:--|
| **α** — substitution rate per generation | $(@bind α Slider(0.002:0.002:0.080, default=0.01, show_value=true)) |
| **ε** — stabilization tolerance | $(@bind ε Slider(0.001:0.001:0.050, default=0.01, show_value=true)) |
| **start base** | $(@bind start_base Select(["A", "C", "G", "T"], default="A")) |
| **generations (x-axis)** | $(@bind n_generations Slider(50:25:600, default=300, show_value=true)) |
"""

# ╔═╡ 7f66edcd-169e-478f-a469-744938da93e7
md"""
## 1 — The Markov chain
One site is a chain on {A, C, G, T}. **Markov property:** the next base depends only on the current base. All dynamics live in the **transition matrix** `P` with `P[i,j] = P(next = j | now = i)`, each row summing to 1. With column vectors, the distribution after `n` generations is `(P')^n * p₀`.
"""

# ╔═╡ cfc0bddb-8529-452c-a770-2c3b154af3f5
begin
    P_jc = jc_matrix(α)
    round.(P_jc, digits = 3)
end

# ╔═╡ 2c452093-c9a9-4168-b7fe-99397d3caacf
md"""
## 2 — Stationary distribution & rate of convergence
**Stationary.** By symmetry `π = (¼,¼,¼,¼)`: each row of `P` maps a uniform vector to a uniform vector, so `πP = π`.

**Convergence.** `P = (1−4α)·I + α·J`. Eigenvalues **1** and **(1−4α)** (×3). Deviations decay like `(1−4α)ⁿ`, so the **SLEM** is `|1−4α|` and the largest deviation is exactly `¾|1−4α|ⁿ`. `n*` is the first generation where it is below `ε`; dropping the ¾ gives the simpler bound `ln ε / ln|1−4α|`.
"""

# ╔═╡ 3263255e-626c-4c5a-8d95-40c54404fb4e
begin
    π_jc = stationary(P_jc)

    p_iter = distribution_at(P_jc, start_base, 5000)
    eig = eigenvalues(P_jc)
    n_star = exact_nstar(α, ε)

    println("stationary (eigenvector): ", round.(π_jc, digits = 4))
    println("stationary (iteration)  : ", round.(p_iter, digits = 4))
    println("eigenvalues: ", round.(eig, digits = 5), "   (1 and 1−4α = ", round(1 - 4α, digits = 5), " ×3)")
    @printf("SLEM = %.4f;   n* (deviation < ε) = %d generations;   bound = %d\n", slem(α), n_star, nstar(α, ε))
end

# ╔═╡ 3fd5315b-7e97-4459-87e2-d85d5e33caf6
md"""
## 3 — Watch it converge
Start at **$(start_base)** and track each base over generations. Every off-diagonal rate is the same `α`, so the three non-starting bases are **identical at every step** — they sit on top of one another. The dotted line marks **n\* = $(n_star)**.
"""

# ╔═╡ 0c2c7fc1-5e9a-4369-99d5-0925745b6c92
begin
    H   = trajectory(P_jc, start_base, n_generations)
    gen = 0:n_generations
    si  = findfirst(==(start_base), BASES)
    others      = setdiff(1:4, [si])
    other_label = join(BASES[others], " = ") * "  (identical by symmetry)"

    plt = plot(gen, H[:, si]; label = "$start_base  (starting base)", lw = 3,
        color = :seagreen, legend = :right, size = (760, 440))
    plot!(plt, gen, H[:, others[1]]; label = other_label, lw = 3, color = :purple)
    hline!(plt, [0.25]; ls = :dash, color = :gray, label = "stationary = ¼")
    vline!(plt, [n_star]; ls = :dot, color = :gray, label = "n* = $n_star")
    xlabel!(plt, "generation n"); ylabel!(plt, "base probability")
    title!(plt, "Jukes-Cantor: every base relaxes to ¼"); ylims!(plt, 0, 1)
    plt
end

# ╔═╡ a7df56be-b202-4151-9188-92ff63729823
md"""
## 4 — Step through the generations
Drag to any generation and watch the four-base distribution as bars — it starts as a spike on **$(start_base)** and flattens toward ¼ each.

generation  n =  $(@bind n_show Slider(0:n_generations, default=0, show_value=true))
"""

# ╔═╡ 40feeafe-a105-40f7-8389-de560ca84e2e
begin
    dist_n = distribution_at(P_jc, start_base, n_show)
    bp = bar(BASES, dist_n; legend = false, ylims = (0, 1), color = :seagreen,
        title = "Base distribution at generation n = $n_show", ylabel = "probability", size = (560, 340))
    hline!(bp, [0.25]; ls = :dash, color = :gray)
    bp
end

# ╔═╡ 4203b456-35bb-4d9f-bb56-ce5dad6e7b2e
md"""
## 5 — Summary
- **Stationary:** uniform `(¼,¼,¼,¼)` — by symmetry every base ends equally likely.
- **Speed:** the eigenvalue `1 − 4α` (the SLEM) sets the geometric decay rate; here SLEM = **$(round(abs(1-4α), digits=4))**.
- **Time to stabilize:** **$(n_star) generations** at α = $(α), ε = $(ε).
- A single DNA site is an **ergodic** Markov chain (irreducible + aperiodic): it converges to a unique stationary distribution regardless of the starting base.
"""

# ╔═╡ 188b5e1e-96ef-436e-8a8a-e616be927152
println(summary_table(α, ε))

# ╔═╡ Cell order:
# ╟─e14d438b-1ce8-4d58-9813-ff2f923400ac
# ╠═b17b6b7b-72fe-464a-96d3-7405dc0f7f11
# ╟─9fcdc2d4-1377-4c8c-81d0-e215a67c4d57
# ╟─7f66edcd-169e-478f-a469-744938da93e7
# ╠═cfc0bddb-8529-452c-a770-2c3b154af3f5
# ╟─2c452093-c9a9-4168-b7fe-99397d3caacf
# ╠═3263255e-626c-4c5a-8d95-40c54404fb4e
# ╟─3fd5315b-7e97-4459-87e2-d85d5e33caf6
# ╠═0c2c7fc1-5e9a-4369-99d5-0925745b6c92
# ╟─a7df56be-b202-4151-9188-92ff63729823
# ╠═40feeafe-a105-40f7-8389-de560ca84e2e
# ╟─4203b456-35bb-4d9f-bb56-ce5dad6e7b2e
# ╠═188b5e1e-96ef-436e-8a8a-e616be927152
