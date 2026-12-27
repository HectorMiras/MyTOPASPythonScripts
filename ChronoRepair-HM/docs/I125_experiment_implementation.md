# Implementation of the I-125 + gold nanoparticle experiment in ChronoRepair-HM

This document describes how ChronoDNARepair is used to simulate the irradiation of MDA-MB-231 cells
with ophthalmic I-125 brachytherapy seeds and gold nanoparticles, what has changed in that
implementation, and what results it gives. Changes to the core package are described separately
in `chronorepair_core_changes.md`.

- **Baseline ("before")**: commit `2abf860` (2025-09-22). **Current state ("after")**: branch
  `dev`, commit `1ecb62a` (2026-12-24).
- Files involved:
  - `examples/I125_cellsnp_exposure.py`
  - `examples/experiment_config.py` (new)
  - `examples/I125_cellsnp_exposure.ini` and `examples/I125_cellsnp_exposure_standard.ini` (new)
  - `docs/sf_error.py` (new)
  - In the parent repository: `dnadamage_sdd_manager.py` and `analize_cell_sim_results.py`
- The figures come from the commit records and `docs/resultados_I125_nanoparticulas.md`. They were
  not re-run for this document.

---

## 1. Simulated setup

| | |
|---|---|
| Cell line | MDA-MB-231 (p53 R280K) |
| Source | I-125, half-life 59.39 d, exponentially decaying dose rate, 24 h exposure |
| Dose | 3.55 Gy accumulated (cap per cell); dose actually read: 3.521–3.530 Gy |
| Damage | TOPAS-nBio; SDD files in `cellN/runM/`, 100 runs per cell |
| Scenarios | Control without NPs, and 4 with 15 nm gold NPs: two concentrations (`cell1`, `cell5`), each dispersed and clustered |
| Sample | 80 TOPAS cells × 10 model repeats per scenario |
| Time grid | 0–312 h, in steps of 1 h, then 3 h, then 12 h (89 points) |
| Cell cycle | Measured doubling time of 65 h; G1 0.426 · S 0.297 · G2 0.212 · M 0.065 |
| Experimental datum | SF = 0.56 at 0 mg/mL and 3.55 Gy (a single point) |

---

## 2. What changed compared with the previous version

### Structure

- **Parameters moved out of the code.** The script contains no parameters: an INI file is a
  required argument. `experiment_config.py` validates every value on load and names the key that
  fails. Among other things, it rejects unknown models, non-increasing time grids, cycle fractions
  that do not add up to 1 and non-monotone thresholds. It also derives what the core needs:
  absolute thresholds (base × factor), `q` from `misrejoins_at_half_lethality`, the list of time
  points and each cell's dose rate. The full configuration is appended to the summary of every run.
  The new script was checked bit for bit against the old one: 80 cells, 0 differences.
- **INI keys and core parameters.** The INI keys are not the names of the core parameters (the
  `cellpars` keys of `CellModel`). `experiment_config.py` translates them and converts units. The
  main correspondences:

  | INI (`[section] key`) | Core parameter (`cellpars`) | Conversion |
  |---|---|---|
  | `[checkpoint] integration_window_G1S_h` | `checkpointIntegrationWindowG1S` | h → s (× 3600) |
  | `[checkpoint] integration_window_G2M_h` | `checkpointIntegrationWindowG2M` | h → s (× 3600) |
  | `[mitotic_catastrophe] misrejoins_at_half_lethality` (or `q`) | `p_lethal_misrepair` | `q = 1 − 0.5^(1/M_half)` |
  | `[mitotic_catastrophe] mode` | `mitoticCatastropheMode` | none |
  | `[thresholds] necrosis_G2M`, … × `factor_necrosis`, … | `damageThresholdForNecrosisAtG2M`, … | base × factor |
  | `[cell_cycle] doubling_time_h` and `fraction_*` | `mu_G1`, `mu_S`, `mu_G2`, `mu_M` | fraction × doubling time |
  | `[death_times] mu_*_h` | `mu_necrosis`, `mu_apoptosis`, `mu_mitoticcat` | none (unit `'h'`) |

- **Parallel execution.** Each (repeat, cell) pair runs in its own process, through
  `RunSingleCell` and `multiprocessing`. Each cell gets a deterministic seed:
  `base_seed + 1000003·rep + 10007·cell`.
- **Shared run selection** (parent repository). Dose and damage are now computed on the same sample
  of runs (`select_run_dirs`). Before, each one picked its own.

### Dose and dose rate

| Before | Now |
|---|---|
| No cap (`maxDose = -1`): each cell received all of its TOPAS dose. | A cap per cell, proportional to the cell's own dose, so that the group mean equals `maximum_dose_Gy`. Dose is matched across scenarios while the spread between cells is kept. |
| One initial dose rate, computed from the mean dose. | One rate per cell (`per_cell = true`). With the mean rate, damage of cells above the mean was time-stamped 1e20 and never simulated. |
| The cap was checked after reading each run. | It is checked before (`_get_run_dose`), so it is no longer overshot. |
| Time grid from 0 to 240 h. | From 0 to 312 h. |

### Cell fate

| Parameter | Before | Now | Rationale |
|---|---|---|---|
| G1/S thresholds (necrosis / apoptosis / arrest) | 20 / 16.8 / 8 | out of reach (inactive) | p53 R280K: the p53 → p21 → CDK2 pathway *is* the G1 checkpoint. Decided before the fit. |
| G2/M thresholds (necrosis / apoptosis / arrest) | 16 / 9.6 / 5 | 48 / 24 / 15 | Arrest at 10–20 DSB, from the literature (Krempler 2007; Deckbar 2007). The death thresholds keep their ratio to the arrest threshold; this is a modelling choice. |
| Mitotic catastrophe | Hard threshold, M > 6 | `p = 1−(1−q)^M`, mode `per_misrejoin` | See the core document, §3 |
| G1/S and G2/M integration windows | — | 4 h / 1 h | G1/S is activated slowly and G2/M quickly (Deckbar, Jeggo & Löbrich 2011) |
| Stage durations | 27.7 / 19.3 / 13.8 / 4.15 h | Derived from the doubling time (65 h) and the stage fractions | Same source, now explicit |
| Colony criterion | Alive at the end | Alive, with ≥ 1 completed mitosis and no pending lethal misrejoin | Makes no difference with this configuration (§4) |

### Calibration

**Only one parameter is fitted**: `misrejoins_at_half_lethality`, against the single experimental
datum. Everything else is measured or taken from the literature.

| DSB model | M_half | q | SF (800 cells) |
|---|---|---|---|
| `standard` (the model the results rest on) | 9.0 ± 0.5 | 0.0741 | 0.5550 ± 0.024 |
| `foci_cycle` (not validated) | 2.3 ± 0.1 | 0.2602 | 0.5625 ± 0.019 |

`q` does not transfer between models: using one model's `q` with the other shifts survival by
about 0.18. **The default INI (`I125_cellsnp_exposure.ini`) uses `foci_cycle`**; `standard` has
its own file.

### Statistical error

The 10 repeats share the same damage, because reaching the cap uses 93–98 of each cell's 100 runs.
As a result, `sd/√10` underestimates the error by half. The script now splits the error into cell
sampling and model stochasticity (`docs/sf_error.py`). For the control, SEM = 0.0239, against
0.0120 from `sd/√10`. With 80 cells the floor is about 0.018 per point, and **it only falls with
more TOPAS cells, not with more repeats**.

### New outputs

In addition to the existing ones (remaining DSB, causes and times of death):

- The checkpoint that decided each cell's fate, with the instant and the DSB count at that moment.
- Completed mitoses per cell.
- Misrejoins per cell and per repeat, total and inter-chromosomal
  (`chronorepair_misrejoins_*.csv`).
- The corrected SEM.
- Colony arithmetic: how many divisions fit in the time grid.

---

## 3. Results

**At matched dose, no nanoparticle scenario can be told apart from the control.** This holds for
both repair models.

The misrejoin columns are from `standard` alone. `foci_cycle` draws its misrepair per focus,
without looking at which ends formed it, so its inter-chromosomal fraction is a structural zero
(§4, item 3) and tabulating it per scenario would mislead.

| Scenario | SF `standard` | Δ vs control | SF `foci_cycle` | Misrejoins/cell (`standard`) | Inter-chromosomal fraction f |
|---|---|---|---|---|---|
| control | 0.5550 ± 0.0239 | — | 0.5625 ± 0.0194 | 8.03 | 0.090 |
| cell1 dispersed | 0.5813 ± 0.0197 | +0.85 σ | 0.5675 ± 0.0197 | 7.31 | 0.072 |
| cell1 clustered | 0.5763 ± 0.0239 | +0.63 σ | 0.5850 ± 0.0219 | 7.92 | 0.089 |
| cell5 dispersed | 0.5375 ± 0.0237 | −0.52 σ | 0.5662 ± 0.0228 | 8.02 | 0.090 |
| cell5 clustered | 0.5537 ± 0.0188 | −0.04 σ | 0.5813 ± 0.0214 | 8.15 | 0.091 |

- **The cause lies upstream, in TOPAS.** The input damage is the same across scenarios:
  36.05–37.38 DSB/Gy, and 6.2–6.7 % of sites with complexity > 4. All 62 262 nanoparticles lie
  outside the nucleus, at least 17 nm from its edge.
- **Clustering does not increase misrejoins.** This extends the null result to the spatial
  arrangement of the damage, which is more than the damage figures alone can say: DSB yield and
  complexity are per-site summaries and carry no arrangement, whereas both repair models pair
  break ends by proximity, with the same σ = 0.25 µm. So the amount and the complexity of the
  damage come from the TOPAS figures with no repair model at all, the spatial arrangement from
  both models, and the breakdown by chromosome from `standard` alone.
- **Predictions recorded before the data exist**, for a planned experiment with weekly
  irradiations:
  - **Dose curve**: `−ln SF = 0.167·D`, with no shoulder. Misrejoins scale as D^1.005, meaning they
    form within a single track.
  - **Arm at matched dose with a 3.7× lower dose rate**: SF +0.05 (1.5 σ). The whole effect comes
    from the 9 % of inter-chromosomal misrejoins, which fall by 43 %.

---

## 4. Limitations

1. **One datum, one parameter.** The calibration point is no longer evidence: the model
   reproduces 0.56 by construction.
2. **In practice there is a single death mechanism.** With G1/S switched off and the G2/M death
   thresholds out of reach (the median DSB count at the decisive step is 1), 100 % of deaths in
   `standard` are mitotic catastrophe. There is no death in interphase.
3. **Too few exchanges between chromosomes, and what `q` really acts on.** With `standard`, only
   9 % of misrejoins are inter-chromosomal, which implies 0.18 dicentrics per cell against a
   published 0.35–0.70 at this dose and protraction. The other 91 % join neighbouring breaks on
   the same chromosome, below 1 kbp apart, so they are small interstitial deletions rather than
   exchanges. `q` therefore spreads over about eight such lesions a lethality that, on the
   assumption that only exchanges kill, would belong to the 0.72 inter-chromosomal ones. Note that
   this redistribution is an inference from that assumption, not an independent measurement.

   With `foci_cycle` the inter-chromosomal fraction is exactly 0 (0 of 1336 over 800 cells), and
   this is structural: `RepairThroughCycle` draws the failure per focus as
   `pMisrepair · complexity/2`, without looking at which ends formed the focus and without moving
   either end, so 61 of 68 instrumented misrejoins carry the same `DSBid` — the correct pair
   flagged as failed. What that model calls a misrejoin is a repair failure, not an exchange.

   The mechanism both models lack is the one MEDRAS has: a small fraction of *correctly* rejoined
   breaks fail anyway (1.46 %), and the ends are relocated to a fresh genomic position, which
   falls on another chromosome 13.48 % of the time and otherwise gives an intra-chromosomal
   deletion. It is the only route to lethality that does not need two DSBs to meet in space, which
   is what matters at the 0.15 Gy/h of this experiment. Two caveats: that 1.46 % is calibrated
   inside MEDRAS's own kinetics, with its own σ and rates, so it is not a parameter-free import;
   and whether it would close the factor of 2 to 4 is a prediction, not a result — it has not been
   run. See `docs/comparativa_chronorepair_medras_damaris.md`.
4. **The 312 h time grid** allows at most 4.8 divisions (about 28 cells). A countable colony needs
   about 50 cells, or roughly 367 h. Survivors reach about 8.5 cells.
5. **The foci models are not validated**: they did not work before December 2026. Only `standard`
   supports any result here.

---

## 5. How to reproduce

```bash
cd ChronoRepair-HM
../venv/bin/python examples/I125_cellsnp_exposure.py I125_cellsnp_exposure_standard.ini
```

The damage paths in the INI files are absolute paths on the local computing machine; the TOPAS SDD
files are not in the repository. Results are written to `<damage_path>/<output_subdir>/`.

Further detail, in Spanish:

- `docs/resultados_I125_nanoparticulas.md`: full report with figures.
- `docs/modelo_destino_celular.md`: the cell-fate model and its parameters, with references.
- `docs/seccion_chronorepair_paper.md`: text for the manuscript.
