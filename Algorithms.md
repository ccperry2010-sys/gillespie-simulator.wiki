# Algorithms and Implementation

This page maps the theory in [Theory](Theory) onto the two algorithms implemented by the simulator and explains the numerical details in the code.

## 1. Gillespie direct method (SSA)

The direct method implements Gillespie's Step 0–3 loop directly. For one realization starting at `t = 0` with counts `x`:

```
while next output grid point t_out <= t_max:
    a  = [ propensity of each reaction j at (x, T) ]
    a0 = sum(a)
    if a0 <= 0:                 # absorbing state: no reaction possible
        fill remaining grid points with x
        break
    tau  = -ln(1 - r1) / a0     # exp(a0) waiting time
    mu   = smallest j with cumulative sum(a[0..j]) >= r2 * a0 and a[j] > 0
    record (t_out, T(t_out), x) for every grid point passed before t = t + tau
    apply reaction mu to x      # subtract left, add right stoichiometry
    t = t + tau
```

This is `gillespieDirectGen` in `js/ssa.js` and `gillespie_direct` in `gillespie/ssa.py` (refactor of `ALGOL::run` in the original `Algol7.h`). All `M` propensities are recomputed each event, giving O(M) work per reaction event.

## 2. Gibson–Bruck next reaction method (NRM)

The **next reaction method** reformulates Gillespie's **first reaction method** (which draws a putative time `τ_j = −ln(1 − r_j)/a_j` for every channel at every step and discards `M − 1` of them). Gibson and Bruck, *J. Phys. Chem. A* **104**, 1876–1889 (2000), DOI [10.1021/jp993732q](https://doi.org/10.1021/jp993732q), make it efficient by:

1. **Dependency graph** (`Network.dependencyGraph`). For each reaction `μ`, precompute the list `graph[μ] = [μ] ∪ { j : affects(μ) ∩ depends(j) ≠ ∅ }`, where `affects(μ)` are the species on either side of `μ` and `depends(j)` are the reactant species of `j`. Only these reactions can change propensity when `μ` fires.
2. **Putative times in a priority queue.** Each reaction `j` holds an authoritative firing time `τ_j` (`∞` if `a_j = 0`), stored in a binary min-heap.
3. **Fire the earliest event.** Pop the minimum `(τ_μ, μ)`, skipping stale heap entries (lazy deletion). Record all output grid points before `t_in = τ_μ`, then apply reaction `μ`.
4. **Reschedule with random-number reuse.** For the fired reaction draw a fresh `τ_μ = t_in + (−ln(1−r))/a_μ`. For each dependent `j`:
   * if the new `a_j ≤ 0`, set `τ_j = ∞`;
   * if the old `a_j ≤ 0`, draw a fresh `τ_j = t_in + (−ln(1−r))/a_j`;
   * otherwise **reuse the old random draw**:
     `τ_j = t_in + (a_old / a_new) · (τ_j − t_in)`.
   Push the updated `(τ_j, j)` onto the heap.

The reuse of the previous exponential sample is the key property that keeps the method exact while avoiding fresh random draws for every dependent channel. Updates cost O(log M) plus the O(degree) propensity recomputations. The implementation is `nextReactionGen` in `js/ssa.js` and `next_reaction` in `gillespie/ssa.py` (refactor of `NextReaction::GB_run` in `Algol8.h`).

Both methods sample the same continuous-time Markov process, so they give statistically equivalent results; for a given seed their individual trajectories differ because they consume random numbers in different orders.

## 3. Propensity functions in this code

`Reaction.propensity(x, T)` multiplies the rate constant by one factor per reactant `(species index i, coefficient c)`:

| Case | Factor `f(x_i, c)` | Meaning |
|------|--------------------|---------|
| `x_i < c` | `0` | insufficient material; reaction impossible |
| integer `c ≥ 1` | `x_i(x_i−1)...(x_i−c+1) / c!` | stochastic mass action (`h_μ` of the 1977 paper) |
| fractional `c` (any reactant non-integer in the channel) | `x_i^c` | power-law generalization |
| `c = 0` / empty reactant side | `1` | zeroth-order source, constant propensity |

Rate constants come from `rate_constant`, or from `v_constant` with Arrhenius temperature dependence:

```
k_μ(T) = mu_μ exp(−Ea_μ / T),      T(t) = T_0 + beta t     (temp_parm optional)
```

`Reaction.apply` decreases each reactant by its coefficient and increases each product by its coefficient, but only if every reactant has enough material; this prevents fractional coefficients from driving counts negative.

## 4. Output sampling, absorbed states and step size

Both algorithms record the state **as of** each grid point `t_out = 0, Δt, 2Δt, ... ≤ t_max` — i.e. the state *before* the reaction that occurs after `t_out`, matching the original `Display()` behavior. When all propensities vanish (or all putative times are infinite), the system is absorbed and the remaining grid is filled with the final state rather than dividing by zero or looping indefinitely.

The output step `Δt` comes from `initial_parm` and can be overridden in the UI/CLI. A coarse step (e.g. the original `testdata.txt` with `t_max = 10, step = 10`) yields only two points per run and cannot display the decay; use roughly `t_max / 200` to resolve the dynamics.

## 5. Random number generation

The browser edition uses `js/rng.js`, a port of CPython's `random.Random` (MT19937): integer seeds are split into 32-bit words and passed through `init_by_array`, and `random()` combines two tempered words into a 53-bit float `(a·2^26 + b)·2^−53`. The Python edition calls `random.Random(seed)` directly. Both algorithms draw random numbers in the same order, so identical input, method, seed and step produce byte-identical tab-separated output in both editions — an important reproducibility check for the port.

## 6. Multiple cycles and statistics

`runSimulationSync` / `runSimulationAsync` execute `cycles` independent realizations sharing one RNG stream (matching the original `TRAND.MSeed` usage), writing each cycle's block into one flat results file:

```
time    temp    A    B    C    D
...
0       298     100  0    0    0       <- cycle 1
...
0       298     100  0    0    0       <- cycle 2
...
```

`splitRuns` detects a new cycle wherever the time column decreases. `averageRuns` computes the mean and population standard deviation of each species column across cycles and writes interleaved columns `time, temp, A, A_sigma, B, B_sigma, ...`. The browser plots these means with ±1σ error bars (thinned to at most ~40 whiskers per series to keep dense grids readable).

## 7. Asynchronous execution in the browser

Both SSA functions are JavaScript generator functions that yield a progress fraction at each output grid point and return one cycle's rows. `runSimulationAsync` drives them, updating the progress bar roughly every 30 ms and checking a cancellation flag on each yield, so long Monte-Carlo runs do not freeze the browser. `runSimulationSync` drains the same generators without yielding, which is used for verification against Python.
