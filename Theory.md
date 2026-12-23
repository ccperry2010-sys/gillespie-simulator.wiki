# Theory of Stochastic Chemical Kinetics

This page summarizes the theory behind the simulator, based primarily on:

> Daniel T. Gillespie, **"Exact Stochastic Simulation of Coupled Chemical Reactions"**, *The Journal of Physical Chemistry* **81** (25), 2340–2361 (1977). DOI: [10.1021/j100540a008](https://doi.org/10.1021/j100540a008). (The attached `gillespie2.pdf` used to prepare this wiki.)

Equation numbers in parentheses refer to that paper.

## 1. Why a stochastic description?

Consider a fixed volume `V` containing a spatially homogeneous (well-mixed) mixture of `N` chemical species interacting through `M` reaction channels `R_1, ..., R_M`, with initial molecular counts `X_1, ..., X_N`.

The classical deterministic approach models the counts as continuous functions of time governed by coupled ordinary differential equations, the **reaction-rate equations** (paper eq. 1):

```
dX_i/dt = f_i(X_1, ..., X_N)      i = 1, ..., N
```

Gillespie argues that this description has two physical shortcomings:

1. **Populations are discrete.** Molecule counts change by whole integers, not continuously.
2. **The evolution is not deterministic in population space.** Even with classical mechanics, the exact future counts depend on the unobserved positions and velocities of every molecule; projecting onto the `N` population numbers yields a random-walk process.

In microscopic biological systems, ecological models, and nonlinear systems near instability, internal fluctuations and correlations can be essential. Moreover, except for simple linear systems, even the *average* populations need not obey a closed set of deterministic rate equations. The stochastic formulation has the firmer physical basis.

## 2. The fundamental hypothesis

Molecular collisions in a thermally equilibrated, well-mixed system occur randomly. For a particular pair of `S_1` and `S_2` molecules, kinetic theory gives a *collision probability per unit time* rather than a deterministic collision rate: the collision volume swept in time `dt` is small, and the probability that the partner molecule lies inside it is proportional to `dt`.

Extending this to reactive collisions, Gillespie postulates the **stochastic reaction constant** `c_μ` (paper eq. 4, the *fundamental hypothesis*):

```
c_μ dt = average probability that a particular combination of R_μ
         reactant molecules will react in the next infinitesimal
         time interval (t, t + dt)
```

The average is over molecular velocities and positions; `c_μ` depends only on the molecular properties and temperature, not on the current populations. The hypothesis is valid when the system is kept well-mixed, either by stirring or because non-reactive collisions are much more frequent than reactive ones.

Define `h_μ(X)` as the **number of distinct combinations of `R_μ` reactant molecules** present in state `X` (paper eq. 15). Examples:

| Reaction | `h_μ(X)` |
|----------|----------|
| `S_1 → ...` (unimolecular) | `X_1` |
| `S_1 + S_2 → ...` (different reactants) | `X_1 X_2` |
| `2 S_1 → ...` (two identical reactants) | `X_1 (X_1 − 1) / 2!` |
| `0 → ...` (zeroth order) | `1` |

The **propensity** (paper eqs. 16, 19a) is then

```
a_μ(X) = h_μ(X) c_μ
```

and `a_μ(X) dt` is the probability that reaction `R_μ` occurs somewhere in `V` during `(t, t + dt)`. The total propensity is `a_0(X) = Σ_{μ=1..M} a_μ(X)` (eq. 19b).

### Relation to the deterministic rate constant `k_μ`

For `S_1 + S_2 → 2 S_2`, paper eq. 5b gives `k_1 = V c_1` (concentrations are counts per volume). For `2 S_1 → S_1 + S_2`, the combinatorial factor `1/2 X_1(X_1 − 1)` instead leads to `k_2 = V c_2 / 2` (eq. 6b). In general, `c_μ` and `k_μ` differ by powers of `V` (one factor of `V` per reactant beyond the first) and by a factorial `n!` when a reaction consumes `n` identical molecules. Conceptually, though, `c_μ` is a *probability per unit time per reactant combination*, not a deterministic rate.

**In this simulator:** `c_μ` is supplied as the `rate_constant` `k_μ` (in molecule-count units). The propensity factor `h_μ` is computed as the falling factorial `x(x−1)...(x−c+1)/c!` for integer stoichiometry `c` — the correct generalization of the paper's combinatorial `h_μ`, and a fix for a bug in the original C++ `calc_XN` when `c ≥ 3`. As an extension to the 1977 formulation, reactions with **fractional** reactant coefficients (e.g. `0.5 A → B`) use the power-law propensity `a_μ = k_μ Π x_i^{c_i}`, and `v_constant` gives Arrhenius temperature dependence `k_μ(T) = μ_μ exp(−Ea_μ / T)` with an optional linear temperature ramp `T(t) = T_0 + βt`. See [Algorithms](Algorithms).

## 3. The master equation and its moments

The traditional stochastic approach defines the **grand probability function** (eq. 7):

```
P(X_1, ..., X_N; t) = probability that the system has counts (X_1, ..., X_N) at time t
```

Its moments (eq. 8) give ensemble quantities:

```
X_i^(k)(t) = Σ X_i^k P(X; t)
```

In particular the first moment `<X_i> = X_i^(1)(t)` is the mean molecular count, and the variance `<X_i^2> − <X_i>^2` measures the magnitude of fluctuations about it; the root-mean-square fluctuation is roughly one standard deviation. These are the quantities that a deterministic ODE usually approximates, and that repeated stochastic runs estimate.

By considering the `1 + M` ways the system can arrive at a state in `(t, t + dt)`, probability conservation gives the **master equation** (eq. 13):

```
∂P/∂t = Σ_{μ=1..M} [ B_μ(X) − a_μ(X) P(X; t) ]
```

where `B_μ` is the probability flux into `X` from the state one `R_μ` reaction removed. It is exact and elegant, but analytically solvable only for very simple networks. Numerically, the state space grows as the product of `(X_i + 1)` over all species, and moment equations are generally *not closed*: unless all reactions are monomolecular, the derivative of a low-order moment depends on higher-order moments, yielding an infinite hierarchy.

Crucially, the master equation plays **no role** in deriving or implementing the simulation algorithm — both are independent rigorous consequences of the fundamental hypothesis.

## 4. The reaction probability density function

Instead of solving for `P(X; t)`, simulate the process directly. Given the state `X` at time `t`, only two questions matter: **when** does the next reaction occur, and **which** reaction is it? Define the joint density `P(τ, μ)` (eq. 14):

```
P(τ, μ) dτ = probability that, given X at time t, the next reaction occurs
             in (t + τ, t + τ + dτ) and is of type R_μ
```

If `P_0(τ)` is the probability of *no* reaction in `(t, t + τ)`, then because the probability of no reaction in the next `dt` is `1 − a_0 dt`,

```
P_0(τ + dτ) = P_0(τ) [1 − a_0 dτ]   ⇒   P_0(τ) = exp(−a_0 τ)      (eq. 17c)
```

and therefore (eq. 18)

```
P(τ, μ) = a_μ exp(−a_0 τ)      (τ ≥ 0, μ = 1, ..., M)
```

This factorizes: the waiting time `τ` is exponentially distributed with rate `a_0`, and the reaction index `μ` has probability `a_μ / a_0`. The distribution depends on *all* reaction constants and on all reactant populations, through `a_0`.

## 5. Generating the next reaction

Let `r1` and `r2` be two independent uniform random numbers in `(0, 1]`. Standard inverse-CDF sampling applied to `P(τ, μ)` gives (paper eq. 21):

```
τ = (1 / a_0) ln(1 / r1)

μ = the smallest integer for which
    Σ_{ν=1..μ−1} a_ν  <  r2 a_0  ≤  Σ_{ν=1..μ} a_ν
```

In code the second rule is implemented by cumulatively summing `a_1, a_2, ...` until the sum reaches `r2 a_0`. This pair `(τ, μ)` is an exact sample from `P(τ, μ)`. The full simulation loop is:

* **Step 0:** input `c_1..c_M` and initial counts `X_1..X_N`; set `t = 0` and seed the uniform RNG.
* **Step 1:** compute `a_μ = h_μ c_μ` for all channels and `a_0 = Σ a_μ`.
* **Step 2:** draw `r1, r2` and compute `τ` and `μ` from eq. 21.
* **Step 3:** advance `t ← t + τ`, update the counts by the stoichiometry of `R_μ`, and return to Step 1.

If `a_0 = 0` there are no possible reactions: the system has reached an absorbing state and the simulation terminates. This is the **Gillespie direct method** implemented in `gillespieDirectGen`; see [Algorithms](Algorithms) for the next reaction variant and the code's handling of output grids.

## 6. Ensemble averages and fluctuations

A single stochastic trajectory is one realization of the Markov process. To estimate the mean and standard deviation of the molecular counts at time `t` — i.e. the first two moments of `P(X; t)` — run `C` independent simulations from the same initial state with different RNG seeds, and compute at each time point:

```
mean  = (1/C) Σ_c X_c(t)
sigma = sqrt( (1/C) Σ_c (X_c(t) − mean)^2 )
```

This is exactly what the **Cycles** parameter and the averaged (`_avg.txt`) output do. The `sigma` envelope corresponds to the one-standard-deviation band that Gillespie compares against master-equation solutions in section IV of the paper (see Figure 3 there for the simple isomerization `S_1 → S_2`, `c = 0.5`, `X_1(0) = 1000`). The population variance (`1/C`, not `1/(C−1)`) matches the original `Parse::MeanVar` averagetor.

## 7. Strengths and limitations

Gillespie lists both sides (section IIID):

**Advantages**

* Statistically exact within the stochastic formulation — no finite time-step approximation `Δt` to an infinitesimal `dt`.
* Captures fluctuations, correlations and multi-modal or extinction behavior that deterministic rate equations miss.
* Conceptually simple and easy to implement; little memory compared with solving the master equation.
* Monte-Carlo runs directly estimate ensemble moments and correlation functions.

**Limitations**

* Execution time is roughly proportional to the total number of reaction events, which restrict the feasible molecule counts and simulated time span.
* Requires a *reliable* unit-interval uniform random-number generator; correlations in the RNG bias the results. This simulator uses a Python-compatible MT19937 generator so runs are reproducible.
* Estimating accurate averages and standard deviations requires many independent cycles, especially for nonlinear or oscillatory systems.

## 8. Further reading

* [Algorithms](Algorithms) — the direct method, Gibson–Bruck next reaction method and implementation details
* [References](References) — full citations and related papers
