# Modeling DNA Evolution as a Markov Chain

[![CI](https://github.com/yahm0/Modeling-DNA-Evolution-as-a-Markov-Chain/actions/workflows/ci.yml/badge.svg)](https://github.com/yahm0/Modeling-DNA-Evolution-as-a-Markov-Chain/actions/workflows/ci.yml)
[![Binder](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/yahm0/Modeling-DNA-Evolution-as-a-Markov-Chain/HEAD?labpath=notebooks%2Fjukes_cantor.ipynb)

**[Read the paper (PDF)](paper/jukes-cantor.pdf)**

As DNA is copied, the base at a given position (A, C, G or T) sometimes changes. The Jukes-Cantor model (1969) treats every change as equally likely, which makes the position a four-state Markov chain. How fast does it forget where it started, and how well can we work out the time that has passed from the differences we see?

## Results

- **Exact convergence time.** With a rate of 0.01 per generation to each other base, every base probability is within 0.01 of 1/4 from generation **106**. The usual eigenvalue estimate gives 113.
- **Counting differences undercounts change**, because a second change can hide the first. After 40 generations, a plain count suggests about 20. The corrected estimate gives 40.1.
- **The correction has a limit.** With 1,000 sites, it is reliable to about 40 generations. By 120, more than a third of simulated data sets are too scrambled to give any estimate.

![Convergence of base probabilities](figures/convergence.png)

![Observed differences level off while substitutions keep growing](figures/saturation.png)

## The model in brief

With rate $\alpha$ and $\lambda = 1 - 4\alpha$, the transition matrix is $P = \lambda I + \alpha J$, where $J$ is all ones. After $n$ generations the chance of seeing the original base is

$$
\tfrac14 + \tfrac34\lambda^n .
$$

The paper proves this, then derives the convergence time and the distance estimate from it.

## Run it

Needs [Julia](https://julialang.org/downloads/) 1.10 or later. Package versions are pinned for 1.12.

```bash
git clone https://github.com/yahm0/Modeling-DNA-Evolution-as-a-Markov-Chain.git
cd Modeling-DNA-Evolution-as-a-Markov-Chain
julia --project -e 'using Pkg; Pkg.instantiate()'
julia --project test/runtests.jl         # checks every number in the paper
julia --project scripts/results.jl       # prints them
julia --project scripts/make_figures.jl  # rebuilds the figures
```

To rebuild the paper, run `latexmk -pdf jukes-cantor.tex` in `paper/`.

## What's here

| Path | Contents |
|---|---|
| `paper/` | The paper: LaTeX source, bibliography, PDF |
| `src/JukesCantor.jl` | The model, convergence times, distance estimates and simulation |
| `notebooks/` | A Jupyter notebook and an interactive Pluto notebook, both using the module |
| `test/runtests.jl` | Tests |
| `scripts/` | Results and figures |
| `matlab/check_paper.m` | Independent MATLAB check of the exact results (Symbolic Math Toolbox) |

## License

[MIT](LICENSE) © Adam Nuccio
