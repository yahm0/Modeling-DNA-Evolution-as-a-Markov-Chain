"""
    JukesCantor

Discrete-time Markov chain on the four DNA bases `{A, C, G, T}` under the
Jukes-Cantor (1969) substitution model.

A single site mutates between bases each generation with transition matrix

    P[i, j] = 1 - 3α   if i == j
    P[i, j] = α        otherwise

equivalently `P = (1 - 4α) I + α J` where `J` is the all-ones matrix. The chain
is ergodic: it converges to the uniform stationary distribution `(¼, ¼, ¼, ¼)`
regardless of the starting base. Deviations decay geometrically like `(1-4α)ⁿ`,
so the second-largest eigenvalue modulus (SLEM) `|1-4α|` sets the rate.
"""
module JukesCantor

using LinearAlgebra: I, eigen, eigvals
using Printf: @printf, @sprintf

export BASES, jc_matrix, stationary, trajectory, distribution_at,
       eigenvalues, slem, nstar, summary_table

"The four DNA bases, ordered to index rows/columns of the transition matrix."
const BASES = ["A", "C", "G", "T"]

"""
    jc_matrix(α) -> Matrix{Float64}

Jukes-Cantor transition matrix for substitution rate `α` per generation. Rows
sum to 1; the diagonal is `1 - 3α` and every off-diagonal entry is `α`.
"""
function jc_matrix(α::Real)
    P = [i == j ? 1 - 3α : float(α) for i in 1:4, j in 1:4]
    @assert all(P .>= 0) "α too large: transition probabilities went negative"
    @assert all(isapprox.(vec(sum(P, dims = 2)), 1)) "rows must sum to 1"
    return P
end

_base_index(base::AbstractString) = findfirst(==(base), BASES)

"""
    stationary(P) -> Vector{Float64}

Stationary distribution `π` solving `πP = π`, recovered from the eigenvector of
`P'` associated with eigenvalue 1 and normalised to sum to 1. For Jukes-Cantor
this is the uniform vector `(¼, ¼, ¼, ¼)`.
"""
function stationary(P::AbstractMatrix)
    F = eigen(Matrix(P'))
    k = argmin(abs.(F.values .- 1))
    s = real.(F.vectors[:, k])
    return s ./ sum(s)
end

"""
    eigenvalues(P) -> Vector{Float64}

Real eigenvalues of `P`, sorted descending. For Jukes-Cantor these are `1` and
`1-4α` (with multiplicity three).
"""
eigenvalues(P::AbstractMatrix) = sort(real.(eigvals(Matrix(P))), rev = true)

"""
    slem(α) -> Float64

Second-largest eigenvalue modulus, `|1 - 4α|`, the geometric rate at which the
distribution relaxes toward uniform.
"""
slem(α::Real) = abs(1 - 4α)

"""
    nstar(α, ε) -> Int

Number of generations for the deviation from stationarity to fall below `ε`,
`⌈ln ε / ln|1-4α|⌉`. With `α = 0.01`, `ε = 0.01` this is `113`.
"""
nstar(α::Real, ε::Real) = ceil(Int, log(ε) / log(slem(α)))

"""
    distribution_at(P, start, n) -> Vector{Float64}

Base distribution after `n` generations starting from a point mass on `start`,
i.e. `(Pᵀ)ⁿ e_start`.
"""
function distribution_at(P::AbstractMatrix, start::AbstractString, n::Integer)
    e0 = zeros(4)
    e0[_base_index(start)] = 1.0
    return (Matrix(P')^n) * e0
end

"""
    trajectory(P, start, n) -> Matrix{Float64}

`(n+1) × 4` matrix whose row `k+1` is the base distribution at generation `k`,
starting from a point mass on `start`.
"""
function trajectory(P::AbstractMatrix, start::AbstractString, n::Integer)
    p = zeros(4)
    p[_base_index(start)] = 1.0
    H = zeros(n + 1, 4)
    H[1, :] = p
    for k in 1:n
        p = P' * p
        H[k + 1, :] = p
    end
    return H
end

"""
    summary_table(α, ε) -> String

Formatted summary of the stationary distribution, SLEM, and generations to
stabilise for the given parameters.
"""
function summary_table(α::Real, ε::Real)
    io = IOBuffer()
    line = "="^46
    println(io, line)
    println(io, @sprintf("%-26s%20s", "", "Jukes-Cantor"))
    println(io, @sprintf("%-26s%20s", "stationary", "uniform 1/4"))
    println(io, @sprintf("%-26s%20.4f", "2nd eigenvalue (SLEM)", slem(α)))
    println(io, @sprintf("%-26s%20d", "generations to stable", nstar(α, ε)))
    print(io, line)
    return String(take!(io))
end

end # module
