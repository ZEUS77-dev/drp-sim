# JSS DRP Sim

Steady-state material and energy balance simulator for the JSS Midrex direct reduction plant. Every input change re-solves the full plant: gas loop, reformer, heat recovery, solids and water circuits. It is calibrated to the Rev C design balance (DWG 3821-P1-20 gas, -30 water, -40 solids).

**Live app:** `https://zeus77-dev.github.io/drp-sim/`

## Files
- `index.html`: the complete app (UI plus solver), runs entirely in the browser
- `engine.js`: the same solver as a standalone module (Node or browser)
- `calibrate.js`: refits the calibration constants to the design case (`node calibrate.js`)
- `stress.js`: random robustness test across all input ranges (`node stress.js`)

## Deploy to GitHub Pages
1. Create a repository and push these files to the `main` branch.
2. Go to **Settings → Pages**, set **Source** to *Deploy from a branch*, then choose *main* and */ (root)*.
3. The app appears at the URL above within a minute or two.

## Furnace pressure drop and hydrogen
- Reduction zone ΔP uses the Ergun equation (12.156 m × Ø6.73 m) in 40 slices, with burden from the oxide and HDRI sieve analyses (Sauter mean 12.6 mm and 10.5 mm), voidage 0.38, and one correction factor fitted to the design 1.145 bar. The bustle port loss covers 90 + 90 ports (Ø98 mm and Ø127 mm).
- Hydrogen can be injected at the feed gas mixer and at the bustle gas mixer, each with its own flow and temperature.

## Recalibrating
Edit targets in `calibrate.js`, run `node calibrate.js`, then paste the printed `CAL=` values into the `CAL` block of `engine.js`. Copy the updated engine into the `<script>` block of `index.html` that holds `MidrexSim`.

## Limits
Steady state only, calibrated to one design point. The water-circuit models are simplified trends. Equipment limits are checked against the maximum values in the balance PDFs, not vendor curves.
