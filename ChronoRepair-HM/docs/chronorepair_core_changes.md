# Changes to the ChronoDNARepair core in the ChronoRepair-HM fork

This document describes the changes made to the `ChronoDNARepair/` package and the reason for each
one. It is written so that the developers of the original package can assess them.

- **Baseline ("before")**: commit `2abf860` (2025-09-22), the last state before the work done with
  Claude Code.
- **Current state ("after")**: branch `dev`, commit `1ecb62a` (2026-12-24).
- **Original ChronoDNARepair code** (alejandrobertolet), as imported into the repository: commit
  `ff0c9b4` (2025-06-05).
- Core diff: `git diff 2abf860 1ecb62a -- ChronoRepair-HM/ChronoDNARepair`. It touches 5 files:
  `processes.py`, `running.py`, `models.py`, `custom_simulator.py` and `induction/damage.py`.

The verification figures come from the commit records and the repository notes (`CLAUDE.md`). They
were not re-run for this document, because the TOPAS damage files are not in the repository. The
only checks made here were that the package imports and that `Clock` and `Diffusion` behave as
described.

---

## 0. Changes made before the Claude Code work (Jun–Sep 2025)

Compared with the imported original (`ff0c9b4`), the baseline already had these local changes:

- `running.py`:
  - Damage subdirectories are found by their number, whatever their prefix (`_get_numbered_dirs`).
  - `TimeOfDeath` is added to the cell output.
  - Images and CSVs are written to `temp/`.
- `output.py`: `WriteCSV` has a default folder, and `plt.show()` is disabled.
- `damage.py`: `getDamageCount()` was added, and `plotComplexityDistribution` returns a dict.
- `repair/custom_simulator.py` (new): `CustomSimulator` reads damage laid out as `cellN/runM/`, so
  that each simulated cell takes its damage from its own TOPAS cell.

`processes.py` and `models.py` were identical to the original.

---

## 1. The models as implemented

This section describes the models in the current code, so that the fixes in §2 can be read in
context. Lengths are in µm and times in seconds unless stated otherwise.

### 1.1 Break ends and diffusion

Each DSB enters the simulation as two break-end tracks (`BeTrack`). A track carries a position, a
complexity, a `DSBid` and a `ChromosomeID`. It enters at the time step that contains its
`particletime`. At every step each end takes a Brownian step of size `sqrt(D·dt)` per axis, and a
step that would leave the nucleus is drawn again.

- `'free'`: every end moves.
- `'free_fixedends'`, formerly `'subdiffusion'`: ends already fixed in a repair focus
  (`IsFixed`) stay where they are. Despite the old name, neither model is sub-diffusive (§5).

### 1.2 DSB repair model `'standard'`

The model works on pairs of break ends. For every pair of unrepaired ends at distance d, the
probability of joining in a step of length dt is:

    P = (1 − exp(−r·dt)) · exp(−d² / 2σ²),     σ = 0.25 µm

| Case | Rate r (default) | Mean time |
|---|---|---|
| Both ends with complexity ≤ 4 | `rNCNC` = 2.0e-4 s⁻¹ | ≈ 1.4 h |
| Either end with complexity > 4 | `rComplex` = 1.0e-5 s⁻¹ | ≈ 28 h |
| Cell not competent in NHEJ | `rMMEJ` = 2.361e-7 s⁻¹ | — |

Each pair is drawn once against P. Each end then keeps at most one partner, the most probable one
(greedy pairing; the deduplication fix is in §2.1).

- If both ends of a pair come from the same DSB (`DSBid`), the DSB is repaired.
- Otherwise the pair is a **misrejoin**.

Misrepair is therefore purely geometric: it has no probability parameter of its own.
`InteractionRadius` is 1e8, so in practice there is no distance cutoff. Complexity enters only as
one bit (above or below 4).

### 1.3 DSB repair model `'foci_nocycle'`

The model forms a focus from a pair of free ends with probability `exp(−d²/2σ²)` times the protein
availability. The life of a focus has three steps, each with an exponentially distributed time:

1. **Formation**: mean `mu_form` = 1 min.
2. **Repair**: the mean grows with complexity over 19 levels, `mu_repair` = linspace(15, 600) min.
3. **Resolution**: mean `mu_resolve` = 90 min.

The ends in a focus become `IsFixed`. This model returns no misrepair matrix. The pathway is
always NHEJ.

### 1.4 DSB repair model `'foci_cycle'`

The foci work as in `'foci_nocycle'`, but the repair pathway depends on the cell-cycle stage and
on chromatin (`GetRepairMechanism`). The candidate pathways are tried in order, and each one is
accepted with probability (protein availability × heterochromatin accessibility):

- **G0/G1**: NHEJ, then MMEJ.
- **S/G2**: HR, then NHEJ, then MMEJ. HR is also weighted by the chance that a sister copy exists:
  a random number in S, and 1 in G2.
- **M**: no pathway is tried.

Each pathway has its own parameters:

| Pathway | `mu_form` | `mu_repair` (19 complexity levels) | `pMisrepair` |
|---|---|---|---|
| NHEJ | 10 min | 10–600 min | 0.01 |
| MMEJ | 1 min | 0.1–90 min | 0.1 |
| HR | 20 min | 50–900 min | 0.001 |

When a focus is repaired, a misrejoin is drawn with probability `pMisrepair · complexity / 2`. The
draw does not depend on which ends formed the focus, so a "misrejoin" in this model is usually the
correct pair flagged as failed (see §4.1).

### 1.5 SSB and BD repair, and the cell model

- **SSB and BD repair**: each lesion is repaired independently, with probability
  `1 − exp(−r·dt)`.
- **Cell model `'standard'`**: the cycle runs G1 → S → G2 → M, with exponentially distributed
  stage durations. Checkpoints are evaluated in G1 (G1/S) and G2 (G2/M) against the unrepaired DSB
  count. The thresholds are tested in the order necrosis, apoptosis, arrest. The G2/M checkpoint
  also decides mitotic catastrophe from the misrejoin count (§3).

**A verdict is only applied at the time step when the stage transition falls due.** Verdicts
drawn at every other step are discarded (§6).

---

## 2. Bug fixes (they change results)

| # | Location | Defect | Fix | Measured effect |
|---|---|---|---|---|
| 1 | `processes.py`: `RepairStandard`, `RepairThroughFoci`, `RepairThroughCycle` | Pair deduplication cleared the row of the matched partner but not its column, and did not check whether `i` had already been taken. One break end could end up in two accepted pairs. | A `matched` vector: each end joins at most one pair. | `standard` with real damage: 1.1 % of pairs, but **12.9 % of misrejoins**, were spurious (71 of 550, in 45 of 80 cells). After the fix: 0. |
| 2 | `processes.py`: `RepairThroughFoci` | A focus is created as `'Notformed'` and was never promoted to `'Ongoing'`, so no focus ever repaired anything. | Promotion copied from `RepairThroughCycle`. | `foci_nocycle` went from SF 0.00 to 0.69 (80 cells). |
| 3 | `models.py`: default `sigma` of `foci_nocycle` | `sigmaDistance = 0`, so `exp(−d²/2σ²)` gave 0 (or nan) and no focus ever formed. | 0.25 µm, the value the other two models use. | Needed for fix 2 to have any effect. |
| 4 | `processes.py`: `GetRepairMechanism` (`foci_cycle`) | In S/G2 the MMEJ fallback computed its probability but never returned `MMEJ`. Also, `stage == 'M'` compared an integer with a string. | The `return MMEJ` that the G0/G1 branch already has was added; the stage is compared with `M`. | `foci_cycle` went from SF 1.00 to 0.78 in short tests. |
| 5 | `running.py`: `InitializeNewTracks`, `DoDiffusion`, `DoDSB/SSB/BDRepair` | `Clock.CurrentTimeStep`, the step **ahead**, was used. On a grid that changes resolution, lesions were admitted twice where the grid coarsens and never where it refines, and repair and diffusion integrated over the wrong interval. | New property `Clock.ElapsedTimeStep`, the step that has just ended, used everywhere above. | No change on a uniform grid. On the 1 h / 3 h / 12 h I-125 grid, lesion admission is unchanged (the last lesion arrives at 20.9 h); the step given to repair and diffusion changes at 48 h and 120 h. |
| 6 | `running.py`: `RunManager.__init__` | `outputs=[...]` was a mutable default. `DoDSBRepair` removes `FOCI` from that list, and the removal carried over to every later `RunManager` in the same process. | `outputs=None`, and each instance keeps its own copy. | The first simulator in a process behaved differently from the rest. |
| 7 | `running.py`: `_checkPosWithinNucleus` | Returned `None` in the "inside" branch. This only worked because the one caller tests `is False`. | Explicit `return True`. | None today; prevents future errors. |
| 8 | `processes.py`: `EvolveOverCycle` | Returned `None` implicitly on a normal stage advance. | Explicit `return 0`. | None. |

---

## 3. Change to the default behaviour: probabilistic mitotic catastrophe

**This is the only change that alters the output of a script that sets none of the new
parameters.**

- **Before**: a hard threshold in `CheckpointG2M`:
  `misrepaired > misrepairThresholdForMitoticCatastrophe`.
- **Now**: the probability of mitotic catastrophe is `p = 1 − (1 − q)^M`, where M is the
  cumulative number of misrejoins and `q = p_lethal_misrepair`. When `q` is not given, it is
  derived from the old threshold so that `p = 0.5` at `M = threshold`.
- A new parameter, `mitoticCatastropheMode`, sets when the draw is made:
  - `'per_mitosis'` (default): drawn again at every G2/M verdict that is applied. Because
    `1 − [(1−q)^M]^k = 1 − (1−q)^(M·k)`, a cell that reaches mitosis k times is judged as if it
    carried k·M misrejoins. Measured: k ≈ 2.25, so a threshold of 8.5 acts like ≈ 3.7.
  - `'per_misrejoin'`: drawn once per misrejoin, when it forms (`RunManager._RegisterMisrepair`),
    so lethality does not depend on how many times the cell divides. This is the mode used for the
    I-125 case. `CheckpointG2M` raises `ValueError` if `lethalMisrepair` is not passed.
- Measured over 240 cells with identical seeds: hard threshold SF 0.600; `per_mitosis` 0.204;
  `per_misrejoin` 0.592. **Changing the mode requires recalibrating `q`.**

Keeping the original behaviour as the default would need a third mode, `'threshold'`, set as the
default. That mode does not exist yet.

---

## 4. New functionality

### 4.1 Classification of misrejoins by chromosome (`running.py`, `custom_simulator.py`)

Before this change the core recorded only the total number of misrejoins. `_RegisterMisrepair` now
classifies each misrejoin by the `ChromosomeID` of its two ends:

- `nInterChromosomeMisrepair`: the two ends are on different chromosomes. Only these can form a
  dicentric, which is the quantity measured in cytogenetic yields.
- `nUnknownChromosomeMisrepair`: at least one end has no `ChromosomeID`. These are kept apart
  because the attribute has no default. Without them, a driver that never sets the attribute would
  make every misrejoin look intra-chromosomal.

`RunSingleCell` returns `misrepair_total`, `misrepair_interchromosome` and
`misrepair_unknownchromosome`. The classification draws no random numbers and nothing branches on
it: two summaries of 6 cells with identical seeds match line for line, apart from the new block.

Results with `standard` (800 cells, ≈ 6400 misrejoins):

- **Only 9.0 % of misrejoins join different chromosomes** (f = 0.0897 ± 0.0037; 0.72 per cell).
- Most misrejoins join neighbouring DSBs on the same chromosome: consecutive `DSBid`s, a median
  separation below 1 kbp and distances of 23–620 nm. These are small interstitial deletions, not
  exchanges.
- The implied dicentric yield is 0.18 per cell, against a published 0.35–0.70 at this dose and
  protraction, so the model has 2 to 4 times **too few** exchanges.

With `foci_cycle`, f is exactly 0 (0 of 1336), and this is structural. 61 of 68 instrumented
misrejoins carry the same `DSBid`: the correct pair flagged as failed (§1.4).

### 4.2 Checkpoint integration window (`models.py`, `running.py`)

Two new parameters, `checkpointIntegrationWindowG1S` and `checkpointIntegrationWindowG2M`, in
seconds, default 0. With a window above 0 the checkpoint compares the time-weighted mean of the DSB
count over `[t − window, t]` instead of the instantaneous value (`_RecordDamageHistory`,
`_IntegratedDSB`).

These are the names of the core parameters, passed in the `cellparams` dict. The INI file of the
I-125 case states them in hours, as `[checkpoint] integration_window_G1S_h` and
`integration_window_G2M_h`, and `experiment_config.py` converts them.

The reason: a verdict is applied at a single instant, and during irradiation the DSB count swings
by about 6 between consecutive hours. Measured: 67 % of applied decisions would change if taken one
step earlier or later. With a window of 0, results are identical to before (80 cells, 0
differences).

### 4.3 `CustomSimulator` (`custom_simulator.py`)

- `RunSingleCell()` simulates one cell and returns a picklable dict, so cells can be spread over
  several processes.
- `maxDose` accepts a dict `{cell: dose cap}`.
- A run is no longer read if its dose would take the cell past its cap. Before, the cap was checked
  after reading the run, so it was overshot by up to one run.
- `doseratefunctionargsPerCell` gives each cell its own dose rate. With one rate computed from the
  mean dose, cells above the mean ran out of `irradiationTime` before running out of damage. Their
  remaining damage was time-stamped 1e20 and never simulated.
- `TracingRunManager` records the checkpoint, the instant, and the DSB and misrejoin counts at
  which each cell's fate was decided. It wraps `DoCellCycle` without modifying it.

### 4.4 Other diagnostic counters

These counters draw no random numbers and change no result:

- `nCompletedMitoses`: the number of M → G1 transitions.
- `nLethalMisrepair`: misrejoins drawn as lethal, in `per_misrejoin` mode.

---

## 5. Robustness and maintenance (no physical effect)

- `Clock._validateTimePoints()` rejects grids that have fewer than 2 points, contain non-finite
  values or are not strictly increasing. A step ≤ 0 would silently zero every repair probability.
  It also checks that the admission windows cover the whole time axis, with no gaps or overlaps.
- `Diffusion`: `'subdiffusion'` is renamed **`'free_fixedends'`**, because neither model is
  sub-diffusive: both use the same Brownian step (§1.1). The old name is still accepted, with a
  `DeprecationWarning`. An unknown model name now raises `ValueError`; before, it left `self.model`
  unset, and the run failed later with an `AttributeError`.
- `models.py` validates `mitoticCatastropheMode` and the integration windows (finite and ≥ 0).
- `damage.py` no longer forces `matplotlib.use('TkAgg')` at import. It respects `MPLBACKEND` or a
  backend chosen earlier, and falls back to `Agg` when there is no display. Before, `plt.show()`
  blocked batch runs.

---

## 6. Performance (bit-identical results)

The hot path is 3.74× faster: 80 cells take 23.9 s instead of 89.5 s. Fate, cause, time of death
and the SHA-256 hash of every DSB curve are unchanged.

- In `computeStrandBreaks`, `DSBMap` is built only for base pairs that still carry a live backbone
  lesion.
- `recomputeDamagesFromReadSites` no longer runs a second, identical `computeStrandBreaks` at every
  step.
- `SubcomponentLesion` uses `__slots__`.

---

## 7. Defects found and documented, but not fixed

- **The fate is decided at a single instant**, when the stage transition falls due. Verdicts from
  every other step are discarded: 74 held against 7 applied over 3 cells. The integration window
  (§4.2) softens this but does not remove it.
- **An arrest (`'Stalled'`) lasts one time step but costs a whole cycle.** The cell goes to G0
  without updating `nextTransitionScheduledAt`, returns to G1 at the next step and then has to go
  through a full cycle.
- **Unreachable code**:
  - The `fate == 'Continue'` branch of `DoCellCycle`, so `MadeCheckpointG1S/G2M` are always
    `True`.
  - With `dsbmodel='standard'`, `chromosomeAberrations` is never filled, so
    `if chromosomeAberrations > 0: return 'Apoptosis'` never runs.
- **Parameters that are never read**: `cycling`, every `sigma_*` in `cellpars` (stage durations are
  exponential), and `oxygen_concentration`, which reaches `RepairStandard` and is ignored there.
- `RunManager.AddCellOutput` is called outside the `nRuns` loop, so with `nRuns > 1` only the last
  cell is recorded.
- `Clock` ignores `timeOptions[1]` when custom time points are given.
- `TimeOfDeath` can fall after the last time point; such cells are still counted as dead.
- `RepairThroughFoci` sets `repairPathway = 'NHEJ'` as a string, where the rest of the code uses the
  integer constant. It has no effect today.
- **Greedy pairing.** Taking the most probable partner first, instead of sampling partners in
  proportion to their probability as MEDRAS does, may bias pairing towards the correct join. This
  is inferred from reading the code, not measured.

---

## 8. Open questions

1. Whether the deduplication fix (§2.1) matches the intended pairing algorithm.
2. Whether `ElapsedTimeStep` (§2.5) is the interval intended for repair and diffusion.
3. Which mitotic catastrophe mode should be the default (§3), and whether the hard threshold should
   stay available as an option.
4. Whether the foci models (§2.2–2.4) were used in any version with published results. In this
   copy they could not have worked.
5. How to address the shortfall of inter-chromosomal exchanges (§4.1). One option is the mechanism
   MEDRAS has and this package does not: a small fraction of *correctly* rejoined breaks fail
   anyway (MEDRAS: 1.46 %), and the ends are relocated to a fresh genomic position, which falls on
   another chromosome 13.48 % of the time and otherwise gives an intra-chromosomal deletion. This
   is the only route to lethality that does not require two DSBs to meet in space, which is what
   matters at the 0.15 Gy/h of the I-125 case.

**Testing**: there is no automated test suite. The unit tests mentioned in the commit records were
run ad hoc and were never added to the repository.

Further detail, in Spanish, in `ChronoRepair-HM/`:

- `CLAUDE.md`
- `docs/modelo_destino_celular.md`
- `docs/comparativa_chronorepair_medras_damaris.md`
