# DNA Site Evolution: the Jukes-Cantor Markov Chain

[![CI](https://github.com/Adam-Nuccio/dna-markov-jukes-cantor/actions/workflows/ci.yml/badge.svg)](https://github.com/Adam-Nuccio/dna-markov-jukes-cantor/actions/workflows/ci.yml)
[![Binder](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/Adam-Nuccio/dna-markov-jukes-cantor/HEAD?labpath=notebooks%2Fjukes_cantor.ipynb)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

**A single DNA site, mutating under the Jukes-Cantor (1969) model, forgets its starting base and relaxes to a uniform $\tfrac14$ composition of A, C, G, T in about 113 generations.**

![Convergence of a single DNA site to uniform base composition](figures/convergence.png)

That curve is the whole story: start on `A` (green), and the probability of each base converges geometrically to $\tfrac14$ (gray dashed). By symmetry the three non-starting bases are identical at every step (purple). The dotted line marks $n^\* \approx 113$, the generation by which the site is within tolerance of its long-run distribution.

## The model

One DNA site is a discrete-time Markov chain on the state space $\{A, C, G, T\}$. The **Markov property** says the next base depends only on the current one, so all the dynamics live in a $4 \times 4$ transition matrix $P$ with $P_{ij} = \Pr(\text{next}=j \mid \text{now}=i)$ and each row summing to 1.

Jukes-Cantor assumes a single substitution rate $\alpha$ per generation: any base is equally likely to mutate into any other. So the diagonal is $P_{ii} = 1 - 3\alpha$ and every off-diagonal entry is $P_{ij} = \alpha$:

$$
P = \begin{pmatrix} 1-3\alpha & \alpha & \alpha & \alpha \\ \alpha & 1-3\alpha & \alpha & \alpha \\ \alpha & \alpha & 1-3\alpha & \alpha \\ \alpha & \alpha & \alpha & 1-3\alpha \end{pmatrix} = (1-4\alpha)\,I + \alpha\,J,
$$

where $I$ is the identity and $J$ is the all-ones matrix. The distribution after $n$ generations is $p_n = (P^{\top})^n\, p_0$.

### Stationary distribution

Because every row of $P$ maps a uniform vector to a uniform vector, the **stationary distribution** is uniform:

$$
\pi = \left(\tfrac14, \tfrac14, \tfrac14, \tfrac14\right), \qquad \pi P = \pi.
$$

### Rate of convergence

Since $J$ has eigenvalues $4$ (once) and $0$ (three times), the decomposition $P = (1-4\alpha)I + \alpha J$ gives the eigenvalues of $P$ directly:

$$
\lambda_1 = 1, \qquad \lambda_{2,3,4} = 1 - 4\alpha.
$$

Deviations from $\pi$ decay like $(1-4\alpha)^n$, so the **second-largest eigenvalue modulus (SLEM)** is $|1-4\alpha|$. The number of generations for the deviation to fall below a tolerance $\varepsilon$ is

$$
n^\* = \left\lceil \frac{\ln \varepsilon}{\ln |1-4\alpha|} \right\rceil.
$$

With the defaults $\alpha = 0.01$ and $\varepsilon = 0.01$, the SLEM is $0.96$ and $n^\* = \lceil \ln 0.01 / \ln 0.96 \rceil = 113$ generations. A single DNA site is an **ergodic** Markov chain (irreducible and aperiodic): it converges to this unique stationary distribution regardless of where it starts.

## How to run

You need [Julia](https://julialang.org/downloads/) (1.10+). The repo pins exact package versions in `Manifest.toml`, so you get a reproducible environment:

```bash
git clone https://github.com/Adam-Nuccio/dna-markov-jukes-cantor.git
cd dna-markov-jukes-cantor
julia --project -e 'using Pkg; Pkg.instantiate()'
```

Then regenerate the figure or run the tests:

```bash
julia --project scripts/make_figure.jl   # rebuilds figures/convergence.png
julia --project test/runtests.jl         # checks the math
```

## Notebooks

- **`notebooks/jukes_cantor.ipynb`** — Jupyter (Julia kernel). [GitHub renders it directly](notebooks/jukes_cantor.ipynb), or run it live in your browser via the [Binder badge](https://mybinder.org/v2/gh/Adam-Nuccio/dna-markov-jukes-cantor/HEAD?labpath=notebooks%2Fjukes_cantor.ipynb) above — no install required.
- **`notebooks/jukes_cantor_pluto.jl`** — a reactive [Pluto.jl](https://plutojl.org/) notebook: drag $\alpha$, $\varepsilon$, and the start base and watch the matrix, eigenvalues, and plots recompute live. Open it with `using Pluto; Pluto.run()`.

## Repository layout

```
.
├── README.md             the showcase (math + plot + result + how to run)
├── LICENSE               MIT
├── Project.toml          Julia dependencies
├── Manifest.toml         pinned versions for exact reproducibility
├── src/JukesCantor.jl    model functions, factored out of the notebooks
├── notebooks/            Jupyter + Pluto notebooks
├── scripts/make_figure.jl  regenerates the convergence figure
├── figures/convergence.png
├── test/runtests.jl      asserts the stationary distribution, eigenvalues, n*
└── docs/writeup.md       short narrative writeup
```

## Topics

`julia` · `markov-chains` · `jukes-cantor` · `bioinformatics` · `mathematical-modeling`

## License

[MIT](LICENSE) © Adam Nuccio
