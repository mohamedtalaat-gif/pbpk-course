# pbpk-course

A web component that draws the time course of a three-compartment brain model for a small molecule: plasma, brain and a lysosomal compartment after a dose into plasma. Under it the component draws the ratio of brain to plasma over time and marks the window in which a single Kp,uu value is read off. Sliders change the molecule (logP, TPSA, molecular weight, or the permeability itself), the length of the run and the parameters of the system. I wrote it to see what the number called Kp,uu in this model is, and how it depends on the choices made to compute it.

```html
<pbpk-course src="compounds.json"></pbpk-course>

<script type="module" src="https://cdn.jsdelivr.net/gh/mohamedtalaat-gif/pbpk-course@1.0.1/src/pbpk-course.js"></script>
```

The demo in `demo/` draws thirteen drugs and one molecule given by its permeability. It must be served over HTTP, because modules and `fetch` do not work from `file://`:

```bash
python3 -m http.server 8000   # then open http://localhost:8000/demo/
```

## The model

A dose of 1 goes into plasma at time zero. With Cp, Cb and Cl the concentrations in plasma, brain and lysosome:

```
dCp/dt = -(CLrenal + CLhepatic + CLin) Cp / Vp
dCb/dt = (CLin Cp - CLout Cb - CLglymph Cb) / Vb - kUp Cb + kEx Cl
dCl/dt = kUp Cb - kEx Cl

CLin  = Pm x A x 3.6        (L/h, with Pm in cm/s and the lumped barrier area A in cm2)
CLout = efflux x CLin
Pm    = 10^(0.53 logP - 0.012 TPSA - 6.1)
CLglymph = base x (MW / 200)^-exponent        (mL/min, converted to L/h)
```

The system is linear with constant coefficients, so the component solves it in closed form: plasma is one exponential, and brain and lysosome are the response of a 2x2 system to that exponential. There is no step size and no tolerance. The defaults are Vp 3 L, Vb 1.35 L, renal clearance 0.1 L/h, hepatic clearance 0.5 L/h, A 160 cm2, an efflux factor of 1.2, a glymphatic base of 3 mL/min with an exponent of 0.3, uptake 0.2 per hour and release 0.05 per hour.

The summary values are read off a grid of 500 points from 0 to the length of the run (24 h by default), as in the original calculation:

| Value | Definition |
|---|---|
| Kp,uu | mean brain divided by mean plasma over the last fifth of the grid |
| class | HIGH from 0.3, MODERATE from 0.1, otherwise LOW |
| half-life | from the fall of brain across the window, divided by a fifth of the run |
| Cmax | the largest brain value on the grid |
| lysosome | the mean lysosome value over the window |

## What Kp,uu is in this model

It is a ratio of two averages taken in a window at the end of a run, and the ratio is not constant in that window. The lower chart shows brain over plasma against time, the window as a shaded band, and the Kp,uu value as a dashed line. The component says, from the numbers of the molecule on the screen, whether the ratio changes by more than 10% across the window, and prints the factor. A table lists the same Kp,uu read off in the same way for runs of other lengths, so it can be seen at once how much the value and the class depend on when the run ends.

For molecules in the demo the ratio is still rising across the window and Kp,uu grows with the length of the run (`npm test` checks this for all thirteen). The value is then a number that belongs to a run of 24 h. It orders molecules by permeability, which is how I use it, and it is not a steady-state ratio that would hold at any time after dosing. The component also prints the half-life of plasma and of the slow brain-lysosome mode next to the half-life of the model, so that the three can be compared.

## Attributes

| Attribute | Meaning | Default |
|---|---|---|
| `src` | URL of a JSON list of molecules (see below) | none |
| `mw`, `logp`, `tpsa` | Starting molecule, without `src` | 300, 2.5, 45 |
| `horizon` | Length of the run, hours | `24` |
| `scale` | Scale of the concentration chart, `log` or `linear` | `log` |
| `theme` | `light` for a light card; dark is the default | dark |

An attribute that is not valid (`logp="abc"`, an empty `tpsa`, a `horizon` of zero or below, a `scale` that is neither `log` nor `linear`) is reported above the chart together with the value that is shown instead. Nothing is substituted silently.

The ratio chart is always logarithmic, because the ratio spans several decades. Colours, font and background come from custom properties: `--pc-bg`, `--pc-text`, `--pc-muted`, `--pc-rule`, `--pc-plasma`, `--pc-brain`, `--pc-lysosome`, `--pc-ratio`, `--pc-font`. The marker follows the pointer and the arrow keys (shift for larger steps, Home and End for the ends), and the charts scroll sideways on a narrow screen.

## The list of molecules

```json
[
  { "name": "caffeine", "mw": 194.19, "logp": -1.03, "tpsa": 61.82 },
  { "name": "my molecule", "mw": 300, "pm_cm_s": 2e-5 }
]
```

An entry needs a name and a molecular weight, and either logP and TPSA or the permeability in cm/s. The file is checked when it loads, and the component prints what is wrong with it (the first three problems) instead of drawing from bad input. A number given as text, an infinite number, a negative molecular weight or TPSA, a missing name and an entry that is not an object are each refused with the entry number and the reason. No entry is dropped without being reported.

When the molecule or the system parameters cannot be computed (for example a permeability so large that a rate overflows), the component says why and clears the readout, the table and the charts, so that no number from an earlier state stays beside the message. In the calculation itself such input raises a `RangeError`, and no value of the summary is ever not finite. The only undefined value is the ratio itself (NaN) at grid points where plasma has underflowed to zero.

## Script access

```js
const el = document.querySelector('pbpk-course');
el.addEventListener('pbpk-course-change', (e) => console.log(e.detail));
// { name, picked, edited, kpuu, class, guarded, tHalf, cmax, lysoSS, ratioGrowth, tEnd, permeability, inputSha256 }
el.set({ logp: 3.2, tpsa: 30, tEnd: 48, bbbSA: 320 });   // molecule fields and system parameters
el.setCompounds([{ name: 'x', mw: 300, pm_cm_s: 1e-5 }]);
el.getState();                                             // summary, parameters, permeability and the record (below)
```

Once a slider or `set()` has changed the numbers of the picked molecule, the picker reads "custom values", `getState().edited` is true and `picked` still names the list entry it started from. Picking the molecule again or the reset button brings its own numbers back.

`src/core.js` holds the calculation without any DOM, so it runs in Node (`npm install github:mohamedtalaat-gif/pbpk-course#1.0.1`):

```js
import { course, horizonTable, concentrationsAt } from 'pbpk-course/core';
const { summary } = course({ mw: 285, logp: 3.15, tpsa: 32.7 });   // Kp,uu, class, half-life, ...
horizonTable({ mw: 285, logp: 3.15, tpsa: 32.7 }, {}, [12, 24, 48]);  // Kp,uu for other run lengths
```

## The record of a calculation

`getState().provenance`, `provenance(mol, system)` in `core.js` and the panel "Record of this calculation" under the charts give the same record: the version, the molecule and every system parameter in force (so the defaults are written out), the SHA-256 of that input, and the SHA-256 of the model, which covers the expressions, the constants, the grid, the window, the class limits and the guard constant. The record has no date and no machine in it on purpose. The same input and version give the same two hashes in Node and in the browser, and a change to any constant or to the way the summary is read off changes the model hash (a test pins its value, so such a change has to be made in the open). The hash is of canonical text: keys sorted at every level, numbers as JavaScript writes them. The SHA-256 is written out in `src/sha256.js` so that it is synchronous in both places; tests compare it with the standard vectors and with `node:crypto`.

## Tests

`npm test` runs `scripts/check-test-count.mjs`, which does four things in one command:

- It runs every file in `test/` and counts the `test(` calls it finds in them. The count has to equal the number the runner reports as run and as passed. `node --test` alone accepts a test that never registers, for instance one inside a condition that is false. A skipped or todo test fails the check, and so does a count below the floor in `package.json`, so a test cannot disappear unnoticed. Raise the floor when tests are added.
- The reference tests (`core.test.js`) check the closed form against the three equations by central differences, against reference trajectories for thirteen drugs and twelve other conditions (other barrier areas, clearances, efflux factors, rates, volumes, a permeability given directly, a plasma rate equal to a brain rate), and against the values stored by the original calculation for the thirteen drugs. They also check that concentrations are never negative, that plasma only falls and that Kp,uu rises with permeability.
- The hostile input in `test/hostile.json` (text where a number belongs, infinities, negative values, entries that are not objects, rates that overflow, a run length of 1e300) must be refused with a message that names the problem, never with another kind of error and never with a number that is not finite.
- The seeded fuzz tests (`test/fuzz.test.js`) draw thousands of molecules, parameter sets and molecule lists, a quarter of the values taken from a list of awkward ones (zero, negative zero, 1e300, 5e-324, NaN, infinities, text, null, empty lists and objects). Each input must either be refused with a `RangeError` or give finite summary values, non-negative concentrations and a class that agrees with Kp,uu. The generator has to reach both outcomes many times, so a generator that stops being hostile fails. Inside the slider ranges the fuzz test also checks that plasma only falls, the starting state, and, at random times, that the closed form satisfies the three equations. The seeds are fixed in the file, so a failure repeats.

To see whether the tests would notice a mistake, I changed the code in twelve ways by hand (a coefficient, the point where the equal-rate case switches, the half-life normalisation, text accepted as a number, an invalid permeability falling back to logP, an entry dropped from a list, a constant in the SHA-256 table, the guard flag, the checks for non-finite values, a model constant) and ran the tests on each copy. Each was caught.

The size and speed budgets are in `test/budget.test.js`: the code shipped to the page is about 43 KB (15 KB gzipped) and the test fails above 44 KB raw or 16 KB gzipped; one redraw of the calculation takes 0.1 ms in Node and the test allows 5 ms; the component itself, calculation and redraw of both charts, readout, table and record together, took 0.6 ms at the median (1.1 ms at the 95th percentile) over 200 changes of the sliders in a desktop browser on one Mac. Nothing here is loaded from another origin, and a test checks that no import, fetch or script in the code or the demo points to one. I did not measure the load on a slow connection; the size is the figure to judge that by.

## Limits

- The molecule enters through its permeability, estimated from logP and TPSA, and through its molecular weight. Plasma clearance is the same for every molecule unless it is changed by hand, so the model does not know what a given drug does in plasma. Caffeine, which crosses the barrier freely, comes out LOW, and loperamide, which is kept out of the brain by efflux, comes out HIGH, because the only efflux in the model is one fixed factor. The component draws the model; it does not correct it.
- The model has no protein binding and no return path of the drug from brain to plasma, so Kp,uu here is a ratio of model concentrations. The barrier area is one lumped parameter that the original calculation describes as effective, not anatomical, and sets so that the ratio falls in a plausible range. Setting it to the anatomical area, about 120000 cm2, gives ratios many orders of magnitude too high in this model.
- Where plasma has fallen to almost nothing in the window (a very permeable molecule over a long run, far outside drug-sized values) the original calculation's added constant of 1e-12 decides the ratio, not the model. The summary then has `guarded: true`, the component says so in place of the usual sentence and marks the class as not meaningful, and the number itself is left as the original calculation would give it.
- Kp,uu belongs to the run length, as the table in the component shows. The class limits of 0.1 and 0.3 are cut points on that scale.
- The half-life of the model is taken from the fall of brain across the window. It mixes the fall of plasma, which drives brain, with the slow brain-lysosome mode, and lies between the two half-lives the component prints beside it. It is not the elimination half-life of the molecule from the brain. It is divided by a fifth of the run as in the original calculation, while the window spans one grid step less, so it reads about 0.8% high. A test fixes this.
- The original calculation integrated the equations numerically with an absolute tolerance of 1e-9. When plasma falls below that, far outside the range of drug-sized molecules, its numbers can differ from the exact solution that this component returns. The reference file marks those cases and uses the exact solution for them.
- The permeability expression and the constants are those of the original calculation. I did not fit or check them here.

## Data and credits

The demo molecules are drugs with public structures (caffeine, diazepam, morphine, haloperidol, fluoxetine, imipramine, carbamazepine, loperamide, atenolol, levodopa, phenytoin, dopamine, ibuprofen). Their descriptors were computed from the SMILES strings with RDKit 2023.09.6 (BSD-3-Clause, rdkit.org). The reference trajectories in `test/golden.json` come from the PBPK module of the Gabr Lab BBB Engine (Gabr Lab, Columbia University), from a copy of its equations integrated with SciPy, and, where that integration is not accurate, from the matrix exponential. The component does not read that file.

The equations, constants and summary values are those of the PBPK module of the Gabr Lab BBB Engine, whose source cites Hammarlund-Udenaes M (2017) Drug Metab Dispos 45:747-750 and Loryan I et al. (2016) Eur J Pharm Sci 88:2-11 for Kp,uu, and Ecker and Hajos (2013) for the permeability expression. I did not re-derive them from these papers. I checked that the code here reproduces the stored Kp,uu, half-life, Cmax and lysosome value and the class for every row of the engine's compound table, to the rounding of the stored values.

## Licence

MIT. See `LICENSE`.
