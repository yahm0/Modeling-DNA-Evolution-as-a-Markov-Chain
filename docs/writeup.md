# Jukes-Cantor: a single DNA site as a Markov chain

## Motivation

Over evolutionary time, a single position (site) in a DNA sequence flips between
the four nucleotide bases A, C, G, and T as mutations accumulate. If we treat one
generation as a time step, the base at the next step depends only on the base
now, not on the full history. That memorylessness is exactly the **Markov
property**, so a DNA site is a discrete-time Markov chain on the state space
$\{A, C, G, T\}$. The **Jukes-Cantor (1969)** model is the simplest such chain:
it assumes every substitution is equally likely.

## The model

Let $\alpha$ be the probability per generation of a given base mutating into a
specific different base. The transition matrix $P$, with
$P_{ij} = \Pr(\text{next} = j \mid \text{now} = i)$, has $1 - 3\alpha$ on the
diagonal (no change) and $\alpha$ everywhere off-diagonal:

$$
P = (1 - 4\alpha)\, I + \alpha\, J,
$$

where $I$ is the $4\times4$ identity and $J$ is the all-ones matrix. Each row sums
to 1, as a transition matrix must. Writing the base distribution as a column
vector $p_n$, one generation advances it by $p_{n+1} = P^{\top} p_n$, so
$p_n = (P^{\top})^n p_0$.

## Two questions, two answers

**1. Where does it end up? (Stationary distribution.)**
Every row of $P$ is a permutation of the same numbers, so $P$ maps the uniform
vector to itself. The stationary distribution is therefore uniform:

$$
\pi = \left(\tfrac14, \tfrac14, \tfrac14, \tfrac14\right), \qquad \pi P = \pi.
$$

Intuitively, with all substitutions equally likely there is nothing to break the
symmetry between the four bases, so in the long run each is equally probable.

**2. How fast does it get there? (Rate of convergence.)**
The all-ones matrix $J$ has eigenvalues $4$ (once) and $0$ (three times). Because
$P = (1-4\alpha)I + \alpha J$ is just a shift and scale of $J$, its eigenvalues
are

$$
\lambda_1 = 1, \qquad \lambda_{2,3,4} = 1 - 4\alpha.
$$

The eigenvalue $1$ corresponds to the stationary distribution; the repeated
eigenvalue $1 - 4\alpha$ governs how deviations from uniformity shrink. Any
initial deviation decays geometrically like $(1-4\alpha)^n$, so the
**second-largest eigenvalue modulus (SLEM)** is $|1 - 4\alpha|$. Requiring the
deviation to drop below a tolerance $\varepsilon$ gives the number of generations

$$
n^\* = \left\lceil \frac{\ln \varepsilon}{\ln |1 - 4\alpha|} \right\rceil.
$$

## The headline result

With $\alpha = 0.01$ and $\varepsilon = 0.01$: the SLEM is $0.96$, and
$n^\* = \lceil \ln 0.01 / \ln 0.96 \rceil = 113$ generations. See
[`figures/convergence.png`](../figures/convergence.png): the starting base decays
from probability 1 and the other three rise together (they are identical at every
step by symmetry), all meeting at $\tfrac14$ around generation 113.

## Why it always converges

The chain is **irreducible** (any base can reach any other) and **aperiodic**
(there is positive probability of staying put, $1 - 3\alpha > 0$). An irreducible,
aperiodic finite Markov chain is **ergodic**: it has a unique stationary
distribution and converges to it from any starting state. So no matter which base
the site begins with, it relaxes to the same uniform composition.

## Reproducing this

All numbers and the figure are produced by the code in this repository. The model
itself is in [`src/JukesCantor.jl`](../src/JukesCantor.jl), and the same functions
drive both notebooks and the test suite. See the top-level
[`README`](../README.md) for setup instructions.

## Further material

The full presentation slides and walkthrough video are kept out of this public
repository to keep it lightweight (code, notebooks, and one figure).
