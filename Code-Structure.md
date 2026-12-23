# Code Structure and API

The simulator has three editions built on the same numerical model:

* **Python** (`gillespie/` + `run_gillespie.py`, `build_reactions.py`) — the refactor of the original MFC C++ program, with Tkinter GUIs and a CLI;
* **Browser** (`gillespie_web/`) — a self-contained JavaScript port that runs by opening `index.html`, with no server or dependencies;
* **Windows** (`dist/windows/`) — PyInstaller executables `GillespieSim.exe` and `ReactionBuilder.exe` built from the Python edition.

This page describes the browser edition's design; the Python modules have the same responsibilities. Full signatures are in [`gillespie_web/docs/api-reference.md`](https://github.com/ccperry2010-sys/gillespie-simulator/blob/main/gillespie_web/docs/api-reference.md) and [`gillespie_web/docs/architecture.md`](https://github.com/ccperry2010-sys/gillespie-simulator/blob/main/gillespie_web/docs/architecture.md).

## 1. Module layout and data flow

```
gillespie_web/
├── index.html          UI markup and script load order
├── css/styles.css      layout and styling
├── js/rng.js           Python-compatible seeded MT19937
├── js/model.js         Reaction / Network classes, reaction parsing
├── js/parser.js        input-file parser
├── js/ssa.js           simulation generators and run drivers
├── js/average.js       cycle splitting, mean/σ, TSV export
├── js/chart.js         dependency-free SVG plotting
└── js/app.js           UI wiring, examples, downloads
```

Classic `<script>` tags load the files in dependency order (`rng → model → parser → ssa → average → chart → app`), avoiding ES modules so `file://` works offline. Each file is an IIFE publishing its API on the global `window.GA` namespace; only `app.js` touches the DOM.

```
input text / builder fields
        │
        ▼  GA.Parser.parseInput()
     Network ──► GA.SSA.runSimulationAsync()
                    │  { header, rows }
                    ▼  GA.Average.splitRuns / averageRuns
              ┌─────┴─────┐
              ▼           ▼
        GA.Chart.render   rowsToText ──► TSV downloads
```

Python-to-JavaScript mapping:

| Python | JavaScript |
|--------|------------|
| `gillespie/model.py` | `js/model.js` |
| `gillespie/parser.py` | `js/parser.py` |
| `gillespie/ssa.py` | `js/ssa.js` |
| `gillespie/average.py` | `js/average.js` |
| `gillespie/gui.py`, `gillespie/builder.py` | `js/app.js` + `index.html` |
| `random.Random` | `js/rng.js` |
| matplotlib / Tk canvas | `js/chart.js` |

## 2. Classes

### `GA.RNG.MT19937(seed?)`

Mersenne Twister generator matching CPython's `random.Random`, so seeded results are identical to Python. `seed(value)` splits `abs(integer)` into 32-bit words; `initGenrand(s)` and `initByArray(key)` implement MT19937 initialization; `genrandUint32()` produces a tempered 32-bit word; `random()` combines two words into a 53-bit float in `[0, 1)`.

### `GA.Model.Reaction(index, left, right, rate, mu, energy, varT, label)`

One reaction channel. `left`/`right` are arrays of `[speciesIndex, coefficient]` pairs.
* `rateConstant(temp)` — constant `rate` or Arrhenius `mu * exp(-energy/temp)`.
* `_factor(xi, c)` — single-reactant propensity factor (falling factorial, power law, or 1).
* `propensity(x, temp)` — `a_μ = rateConstant(temp) * Π _factor(...)`.
* `affectsSpecies()` / `dependsSpecies()` — sets used to build the NRM dependency graph.
* `apply(x)` — fire in place; returns `false` if any reactant is insufficient.
* Property `frac` marks channels with non-integer coefficients.

### `GA.Model.Network(species, counts, reactions, tMax, tStep, temp?, hrate?)`

Container for one simulation. Read-only properties `nReactions`, `nSpecies`.
* `tempAt(t)` — linear ramp `temp + hrate * t`.
* `propensities(x, temp)` — propensity of every channel.
* `dependencyGraph()` — for each reaction, itself plus all dependents.
* `header()` — tab-separated `time\ttemp\t<species...>`.
* `copyCounts()` — fresh initial count vector for a new cycle.

### `GA.Parser.Section(lines, start, rest)` (internal)

Token collector mimicking the original C++ mixed `>>`/`getline` reads: `takeNumbers(count)` and `takeLines(count)` consume numbers or lines until `end` or a section keyword.

### `GA.Parser.InputError(message)`

Error type carrying parser diagnostics, e.g. `missing 'rxn_sp' section` or `unknown species 'X' in reaction #0 left side`.

### `GA.SSA.MinHeap` (internal)

Binary min-heap of `[time, index]` pairs (ordered by time then index like Python tuples) for the next reaction method: `size()`, `push(time, index)`, `pop()`. Stale entries are skipped by lazy deletion.

## 3. Functions

### Model and parsing

| Function | Description |
|----------|-------------|
| `GA.Model.parseSide(text, index, where)` | Parse `2*A + B`, `0.5A`, `0`, etc. into `[[speciesIndex, coefficient], ...]`; validates species names and positive coefficients. |
| `GA.Model.parseReaction(text, index, idx)` | Parse `"A -> B"` into a `Reaction`. |
| `GA.Parser.parseInput(text)` | Parse the full input file into a `Network`; validates section counts, positivity and species references. This is the UI's entry point. |

### Simulation (`GA.SSA`)

| Function | Description |
|----------|-------------|
| `gillespieDirectGen(net, rng)` | Generator for one direct-method cycle; yields progress fraction, returns output rows. |
| `nextReactionGen(net, rng)` | Generator for one Gibson–Bruck cycle; same yield/return protocol. |
| `runSimulationSync(net, cycles, method, seed, step)` | Synchronous driver; returns `{header, rows}`. |
| `runSimulationAsync(net, cycles, method, seed, step, onProgress, shouldCancel)` | Non-blocking driver with progress and cancellation; resolves to `{header, rows}`. |
| `formatG(v, p?)` | Python-style `%.6g` number formatting used in output rows and chart ticks. |
| `prepare`, `pickAlgorithm`, `row`, `fillAbsorbed` (internal) | Setup, method alias resolution, row formatting and absorbing-state grid filling. |

### Averaging and export (`GA.Average`)

| Function | Description |
|----------|-------------|
| `splitRuns(rows)` | Split flat rows into cycles wherever the time column decreases. |
| `averageRuns(runs)` | Return `{rows, ncols}` with mean and population σ interleaved. |
| `averagedHeader(header, nSpecies)` | Build `time\ttemp\tA\tA_sigma\t...`. |
| `rowsToText(header, rows, numeric)` | Serialize to tab-separated text for download. |

### Plotting (`GA.Chart`)

| Function | Description |
|----------|-------------|
| `render(container, options)` | Draw an SVG chart with `series` (`name, color, x, y, sigma`), optional `showSigma`, `xLabel`, `yLabel`; includes legend toggles, hover tooltip and resize redraw. |
| `clear(container)` | Restore the empty-state placeholder. |
| `PALETTE` | Default ten-colour series palette. |

### UI (`js/app.js`, private)

`startRun(mode)` reads controls, parses input and starts/cancels a run; `onDone(...)` stores `state.last` and refreshes all views; `renderPlot()`, `renderStats()`, `renderDataTable()` populate the Plot/Data tabs; `generateBuilderInput()` validates builder fields and emits the input file; `addSpecies()`, `removeSpecies()`, `renderSpecies()` manage the species table (removing a species cascade-removes reactions that use it); `initDownloads()` wires Blob downloads; `log()`, `setStatus()`, `setProgress()`, `showError()` provide feedback.

## 4. Input format in brief

Sections `rxn_sp`, `initial_parm`, `initial_conditions`, `rate_constant`, optional `temp_parm` and `v_constant`, and `reaction`, as in the original `testdata.txt`. See [Using the Simulator](Using-the-Simulator) and [`docs/input-format.md`](https://github.com/ccperry2010-sys/gillespie-simulator/blob/main/gillespie_web/docs/input-format.md) for the complete specification.
