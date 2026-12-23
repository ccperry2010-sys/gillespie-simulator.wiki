# Using the Simulator

## Browser edition

1. Download `gillespie-web-v1.0.0.zip` from the [latest release](https://github.com/ccperry2010-sys/gillespie-simulator/releases/latest) and unzip it.
2. Open `index.html` in Chrome, Edge, Firefox or Safari. No Python, web server or internet connection is needed.
3. Choose one of two setup tabs:
   * **Input file** — paste the content of an input file, load one of the built-in examples (*Decay chain*, *Birth–death*, *Second-order dimerization*, **Lac operon**), or open a `.txt` file from disk.
     The lac operon example (also saved as `lac_operon.txt` in the repository root for the Python/Windows editions) has 78 reactions and 68 species: LacI repressor and allolactose induction controlling the operator `Op`, a **55-step consecutive transcription elongation chain** `T1 -> T2 -> ... -> T56` releasing `DNA + mRNA`, translation of `LacZ`/`LacY`/`LacA`, and lactose uptake/metabolism. Good starting settings: `t_max = 100`, `step = 0.25`, 5–20 cycles.
   * **Reaction builder** — edit the species table, type reaction lines such as `A -> B` or `2*A + B -> C`, enter one rate constant per reaction, set `t_max` and output step, and preview the generated input file.
4. Pick the algorithm (**Gillespie direct** or **Next reaction / Gibson–Bruck**), number of **Cycles**, **Seed** and optional **Output step**, then click **Run**.
5. Inspect the **Plot** (mean ± σ with error bars by default; switch to *All cycles* or *Single cycle* as needed), **Data** (statistics + table), and **Log** tabs.
6. Click **Results .txt** / **Averages .txt** / **Download input** to save tab-separated files compatible with the original program.

Click **Help** in the top bar for a formatted reference covering theory, architecture and every class/function.

## Windows edition

Unzip `gillespie-windows-v1.0.0.zip` on Windows 11 and double-click either executable:

* `GillespieSim.exe` — choose an input file, set method/cycles/seed/step, run with a progress bar, view averaged error-bar plots, and save results.
* `ReactionBuilder.exe` — build species, reactions and rates interactively, write the input file, run and plot.

Windows SmartScreen may show *More info → Run anyway* the first time an unsigned executable is opened. No Python installation is required.

The main executable also supports the CLI used by the Python edition, e.g.:

```
GillespieSim.exe run testdata.txt results.txt --method direct --cycles 100 --average
```

## Python command line

From the repository root (requires Python 3.9+, standard library only):

```sh
python run_gillespie.py                                 # Tkinter GUI
python run_gillespie.py run testdata.txt results.txt \
    --method direct --cycles 200 --seed 42 --average
python run_gillespie.py run testdata.txt results.txt --method nrm
python run_gillespie.py average results.txt results_avg.txt
```

`python build_reactions.py` starts the interactive Reaction Builder GUI.

## Choosing a good output step

`initial_parm` holds `<t_max> <step>`. With the original `testdata.txt` (`t_max = 10`, `step = 10`) only two points per run are recorded (`t = 0` and `t = 10`), so the decay cannot be seen even though the simulation is correct. Override the step in the app or with `--step 0.05` (roughly `t_max / 200`) for a smooth curve.

## Reproducibility

The browser edition ports CPython's `random.Random` (MT19937), so the same input file, algorithm, seed and step produce **byte-identical** tab-separated output in Python, the browser app and the Windows executables. For a given seed:

* the direct method and next reaction method follow statistically equivalent distributions, but their individual trajectories differ because they consume random numbers differently;
* increasing **Cycles** reduces the Monte-Carlo noise in the mean and σ estimates;
* leaving the seed blank in the browser seeds from `crypto.getRandomValues` (a fresh run each time).

## Input file example

```
rxn_sp
3 4

initial_parm
10 0.05
end

initial_conditions
A   100
B   0
C   0
D   0
end

rate_constant
1
2
3
end

reaction
A -> B
B -> C
C -> D
end
```

Fractional coefficients (`0.5 A -> B`), sources (`0 -> A`), sinks (`A -> 0`), Arrhenius `v_constant` rows (`mu Ea`) and `temp_parm` (`T0 beta`) are also supported. See [`docs/input-format.md`](https://github.com/ccperry2010-sys/gillespie-simulator/blob/main/gillespie_web/docs/input-format.md) for details.
