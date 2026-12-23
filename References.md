# References

## Primary papers

1. **Daniel T. Gillespie (1977)**, *"Exact Stochastic Simulation of Coupled Chemical Reactions"*, *The Journal of Physical Chemistry* **81** (25), 2340–2361. DOI: [10.1021/j100540a008](https://doi.org/10.1021/j100540a008).
   * The foundation of this simulator: the fundamental hypothesis, stochastic reaction constant `c_μ`, reaction probability density function `P(τ, μ)`, the direct method, the master equation connection, ensemble moments and limitations. The attached `gillespie2.pdf` is this paper; see [Theory](Theory).
2. **Daniel T. Gillespie (1976)**, *"A General Method for Numerically Simulating the Stochastic Time Evolution of Coupled Chemical Reactions"*, *Journal of Computational Physics* **22** (4), 403–434. DOI: [10.1016/0021-9991(76)90041-3](https://doi.org/10.1016/0021-9991(76)90041-3).
   * The earlier derivation of the stochastic simulation algorithm and the kinetic-theory arguments summarized in section II of the 1977 paper.
3. **Michael A. Gibson and Jehoshua Bruck (2000)**, *"Efficient Exact Stochastic Simulation of Chemical Systems with Many Species and Many Channels"*, *The Journal of Physical Chemistry A* **104** (9), 1876–1889. DOI: [10.1021/jp993732q](https://doi.org/10.1021/jp993732q).
   * The next reaction method (NRM) implemented as the second algorithm in this simulator; see [Algorithms](Algorithms).

## Background and related methods

* **D. T. Gillespie (2007)**, *"Stochastic Simulation of Chemical Kinetics"*, *Annual Review of Physical Chemistry* **58**, 35–55. DOI: [10.1146/annurev.physchem.58.032806.104637](https://doi.org/10.1146/annurev.physchem.58.032806.104637) — review of exact SSA and approximate τ-leaping methods.
* **D. T. Gillespie (2013)**, *"Perspective: Stochastic algorithms for chemical kinetics"*, *The Journal of Chemical Physics* **138**, 170901 — overview of SSA formulations including the direct and next reaction methods.
* **A. Cao, H. Li and L. R. Petzold (2004)**, *"Efficient formulation of the stochastic simulation algorithm for chemically reacting systems"*, *J. Chem. Phys.* **121**, 4059 — performance comparisons of SSA formulations.

## Project documentation

* [Repository README](https://github.com/ccperry2010-sys/gillespie-simulator/blob/main/README.md)
* [Browser app README](https://github.com/ccperry2010-sys/gillespie-simulator/blob/main/gillespie_web/README.md)
* [In-app Help page](https://github.com/ccperry2010-sys/gillespie-simulator/blob/main/gillespie_web/docs/index.html) (also bundled in the web release archive)
* [Full algorithm notes](https://github.com/ccperry2010-sys/gillespie-simulator/blob/main/gillespie_web/docs/algorithms.md)
* [Architecture](https://github.com/ccperry2010-sys/gillespie-simulator/blob/main/gillespie_web/docs/architecture.md)
* [Class and function API reference](https://github.com/ccperry2010-sys/gillespie-simulator/blob/main/gillespie_web/docs/api-reference.md)
* [Input format specification](https://github.com/ccperry2010-sys/gillespie-simulator/blob/main/gillespie_web/docs/input-format.md)
* [Releases](https://github.com/ccperry2010-sys/gillespie-simulator/releases)
