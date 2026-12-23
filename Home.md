# Gillespie / Next Reaction Simulator — Wiki

Welcome to the wiki of [**gillespie-simulator**](https://github.com/ccperry2010-sys/gillespie-simulator), a stochastic simulator for coupled chemical reaction networks.

The program implements two *statistically exact* algorithms for the time evolution of a well-mixed chemical system:

* the **Gillespie direct method** (stochastic simulation algorithm, SSA) — Gillespie, *J. Phys. Chem.* **81**, 2340 (1977), and
* the **Gibson–Bruck next reaction method** (NRM) — Gibson & Bruck, *J. Phys. Chem. A* **104**, 1876 (2000).

Unlike deterministic reaction-rate ODEs, both algorithms simulate individual discrete reaction events, so they capture the intrinsic fluctuations of small molecular populations without approximating infinitesimal time steps by finite ones.

## Wiki contents

| Page | What you'll find |
|------|------------------|
| [Theory](Theory) | Physical basis, fundamental hypothesis, propensities, master equation, reaction probability density function, ensemble moments, limitations — based on the 1977 paper |
| [Algorithms](Algorithms) | How the direct method and next reaction method work step by step, and how propensities, temperature dependence and averaging are computed |
| [Code Structure](Code-Structure) | Module design, data flow, and descriptions of every class and function in the Python and browser editions |
| [Using the Simulator](Using-the-Simulator) | Quick start for the browser app, Windows executables and Python CLI, plus examples and reproducibility tips |
| [References](References) | Papers and further reading |

## Editions and downloads

* **Browser edition:** pure JavaScript, no server or installation — unzip `gillespie-web-v1.0.0.zip` from the [latest release](https://github.com/ccperry2010-sys/gillespie-simulator/releases/latest) and open `index.html`. It includes an interactive reaction builder, plots, TSV downloads and a built-in Help page.
* **Windows edition:** `GillespieSim.exe` (main GUI) and `ReactionBuilder.exe` (reaction builder), no Python needed — in `gillespie-windows-v1.0.0.zip`.
* **Source edition:** Python CLI/GUI, browser source, documentation and build scripts — in the [repository](https://github.com/ccperry2010-sys/gillespie-simulator) or `gillespie-source-v1.0.0.zip`.

## Built-in example: lac operon

In addition to the simple decay chain, birth–death and dimerization examples, the app ships a **lac operon** network (`lac_operon.txt`, 78 reactions, 68 species). It combines LacI repressor / allolactose induction of the operator `Op`, translation of `LacZ`, `LacY`, `LacA`, lactose uptake and metabolism, and a **55-step consecutive transcription elongation chain**:

```
DNA + Op -> T1 + Op
T1 -> T2 -> T3 -> ... -> T55 -> T56      (55 consecutive steps)
T56 -> DNA + mRNA
```

Try it with `t_max = 100`, output step `0.25`, and 5–20 cycles to see operator repression followed by lactose induction.

## One-line summary of the mathematics

For a well-mixed system with molecular counts `X = (X1, ..., XN)` and `M` reaction channels, each channel has a propensity `a_μ(X)` (probability per unit time that reaction `μ` occurs). The total propensity `a_0 = Σ a_μ` determines the waiting time to the next reaction,

```
τ = (1 / a_0) ln(1 / r1)
```

and the channel `μ` that fires is selected from the cumulative propensities using a second uniform random number `r2`. That is the entire direct method; see [Theory](Theory) for the derivation and [Algorithms](Algorithms) for the implementation details.
