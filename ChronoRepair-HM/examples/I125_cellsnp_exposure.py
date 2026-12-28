#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on 9/1/25 3:48 PM

Simulates DNA repair and cell fate for a population of cells exposed to variable dose rates, using damage files from TOPAS. 
Reads per-cell and per-run damage, runs multiple simulation repeats, and outputs statistics on survival, death causes, and DSB remaining over time. 
Generates summary reports and plots for clonogenic survival and DNA damage kinetics.

@author: hectormiras
"""

import os, sys
import numpy as np
import csv
import random
import time
import io
import contextlib
import multiprocessing as mp


# Add both the parent directory and the ChronoDNARepair directory to the Python path
script_dir = os.path.dirname(os.path.abspath(__file__))
parent_dir = os.path.abspath(os.path.join(script_dir, '..'))
chrono_dir = os.path.abspath(os.path.join(script_dir, '../ChronoDNARepair'))
sys.path.insert(0, parent_dir)  # Add parent dir first
sys.path.insert(0, chrono_dir)  # Add ChronoDNARepair dir second
# And this script's own directory, so experiment_config and my_chronorepair_plots are found however
# the script is invoked, not only from inside examples/.
sys.path.insert(0, script_dir)

# Import our custom simulator that handles cell/run directory structure
from ChronoDNARepair.repair.custom_simulator import CustomSimulator

# This is a batch script: every figure is written with savefig, so keep matplotlib off any
# interactive backend, which would need a display even when nothing is shown on screen.
# (ChronoDNARepair.induction.damage used to force 'TkAgg' at import; it no longer does, but
# running from a desktop session with DISPLAY set would still pick an interactive backend.)
import matplotlib
matplotlib.use('Agg')
from my_chronorepair_plots import plot_timeofdeath_histogram, plot_DSBremaining

# ---------------------------------------------------------------------------------------------
# All parameters live in an INI configuration file, so a scenario can be set up without touching
# code. The file to use is named on the command line; there is no default, so that a run is always
# tied to a named configuration and can never pick one up by accident:
#     ../venv/bin/python I125_cellsnp_exposure.py I125_cellsnp_exposure.ini
# ---------------------------------------------------------------------------------------------
from experiment_config import ExperimentConfig, ConfigError

# Production configurations live beside this script; the diagnostic ones that scan a parameter or
# isolate a mechanism live in examples/scans/, so that the three that a result may rest on are not
# buried among thirty that no result rests on. A bare name is looked for in both. -- HM
_scanDir = os.path.join(script_dir, 'scans')
if len(sys.argv) != 2:
    _examples = sorted(f for f in os.listdir(script_dir) if f.endswith('.ini'))
    _scans = sorted(f for f in os.listdir(_scanDir) if f.endswith('.ini')) \
        if os.path.isdir(_scanDir) else []
    sys.exit(f"Usage: {os.path.basename(sys.argv[0])} <configuration.ini>\n"
             f"Production configurations in {script_dir}:\n"
             f"  {', '.join(_examples) if _examples else '(none)'}\n"
             f"Diagnostic configurations in {_scanDir} ({len(_scans)}), which scan a parameter or\n"
             f"isolate a mechanism and are NOT what any published result rests on:\n"
             f"  {', '.join(_scans) if _scans else '(none)'}")

# A bare file name is looked for next to this script, so the command above works from anywhere.
_configPath = sys.argv[1]
if not os.path.isfile(_configPath) and not os.path.isabs(_configPath):
    for _dir in (script_dir, _scanDir):
        _beside = os.path.join(_dir, _configPath)
        if os.path.isfile(_beside):
            _configPath = _beside
            break

try:
    cfg = ExperimentConfig(_configPath)
except ConfigError as e:
    sys.exit(f"Configuration error: {e}")
print(f"Configuration: {cfg.path}")

nCells = cfg.nCells
nRunsPerCell = cfg.nRunsPerCell
Nrepeats = cfg.Nrepeats

###############
# READ DAMAGE #
###############

damagepath = cfg.damagepath
maximumDose = cfg.maximumDose

def read_total_avg_dose_per_cell(damagepath, nCells, nRunsPerCell=80):
    """
    Reads the total delivered dose for each cell (by summing up to nRunsPerCell run# DNADamage.phsp files).

    Returns (avg_dose, doses_per_cell) where doses_per_cell is a {cell index: dose in Gy} dict.
    """
    doses_per_cell = {}
    total_doses = []
    for cell_idx in range(1, nCells+1):
        cell_dir = os.path.join(damagepath, f'cell{cell_idx}')
        if not os.path.isdir(cell_dir):
            print(f"Warning: {cell_dir} does not exist, skipping.")
            continue
        cell_dose = 0.0
        runs_found = 0
        for run_num in range(1, nRunsPerCell+1):
            run_dir = os.path.join(cell_dir, f'run{run_num}')
            phsp_path = os.path.join(run_dir, 'DNADamage.phsp')
            if not os.path.isfile(phsp_path):
                continue
            with open(phsp_path, 'r') as f:
                lines = f.readlines()
                if not lines:
                    continue
                try:
                    last_line = lines[-1]
                    split = last_line.split()
                    run_dose = float(split[1])
                    cell_dose += run_dose
                    runs_found += 1
                except Exception as e:
                    print(f"Error reading dose from {phsp_path}: {e}")
        if runs_found > 0:
            total_doses.append(cell_dose)
            doses_per_cell[cell_idx] = cell_dose
    if total_doses:
        avg_dose = sum(total_doses) / len(total_doses)
    else:
        avg_dose = 0.0
    print(f"Average dose per cell (using up to {nRunsPerCell} runs per cell): {avg_dose} Gy")
    return avg_dose, doses_per_cell

D_total_from_phsps, doses_per_cell = read_total_avg_dose_per_cell(damagepath, nCells, nRunsPerCell=nRunsPerCell)

# Individual dose limit per cell, proportional to the group mean.
#
# Using the same absolute limit for every cell would clip the high-dose cells down to a common
# value and flatten the cell-to-cell dose spread, which is one of the quantities being compared
# between NP concentrations. Scaling the limit by each cell's own dose keeps every cell at the
# same *fraction* of its delivered dose, so the group mean lands on maximumDose while the
# relative spread (sd/mean) of the delivered dose is preserved.
if maximumDose > 0 and D_total_from_phsps > 0:
    dose_scale = maximumDose / D_total_from_phsps
    maxDosePerCell = {ci: d * dose_scale for ci, d in doses_per_cell.items()}
    print(f"Per-cell dose limit: {maximumDose} Gy on average "
          f"({dose_scale:.3f} x each cell's delivered dose, "
          f"range {min(maxDosePerCell.values()):.3f}-{max(maxDosePerCell.values()):.3f} Gy)")
else:
    maxDosePerCell = maximumDose  # no limit: read all the damage of every cell

##############################
# SETUP OF REPAIR SIMULATION #
##############################

# Time points, nucleus geometry, models and dose rate: all from the configuration file.
timeOptions = cfg.timeOptions
simulation_end_s = cfg.simulationEnd
nucleusMaxRadius = cfg.nucleusMaxRadius

diffusionModel = cfg.diffusionModel
dsbModel = cfg.dsbModel
ssbModel = cfg.ssbModel
bdModel = cfg.bdModel

doseratefunction = cfg.doseRateFunction
halfLife = cfg.halfLife
lam = cfg.decayConstant
irradiationTime = cfg.irradiationTime

# Total dose is whatever the damage files actually hold, not a configured value.
D_total = D_total_from_phsps
initialDoseRate = D_total * lam / (1 - np.exp(-lam * irradiationTime))  # Gy/s
print("Initial dose rate (Gy/s): ", initialDoseRate)

# Initial dose rate per cell, from each cell's own delivered dose.
#
# The time at which a given accumulated dose was delivered is derived from the dose rate. With a
# single dose rate taken from the group mean, any cell that received more than the mean runs past
# irradiationTime before its damage is used up, and the rest of its damage is time stamped 1e20 and
# never enters the simulation. Scaling the dose rate to each cell's own dose makes every cell's
# full exposure span the irradiation time, so no damage is discarded.
if cfg.doseRatePerCell:
    doseRateArgsPerCell = {
        ci: [d * lam / (1 - np.exp(-lam * irradiationTime)), halfLife]
        for ci, d in doses_per_cell.items()
    }
    _rates = [a[0] for a in doseRateArgsPerCell.values()]
    if _rates:
        print(f"Per-cell initial dose rate (Gy/s): {min(_rates):.3e} - {max(_rates):.3e}")
else:
    # One rate for everybody, from the group mean dose.
    doseRateArgsPerCell = None
    print("Using a single dose rate for every cell (dose_rate.per_cell = false)")


########################
# INITIALIZE SIMULATOR #
########################
# Simulator uses the previously defined options to initialize the simulation
# doseratefunctionargs is a list with the arguments of the dose rate function
# irradiationTime indicates the maximum length of exposure, it has to be provided to the simulator, otherwise it
# interprets instantaneous exposures

# Cell parameters, assembled by the configuration loader from the doubling time, the stage
# fractions, the threshold base values and their fitted factors.
cellpars = cfg.cellpars
q_mc = cfg.qMitoticCatastrophe

# Ensure chronorepair output directory exists
chronorepair_dir = cfg.outputDir
os.makedirs(chronorepair_dir, exist_ok=True)

# For statistics
all_total_deaths = []
all_death_cause_counts = []
all_survival_fractions = []
all_total_cells = []
all_avgDSBremaining = []
all_varDSBremaining = []
all_times = []
all_time_of_death = []
all_dead_cell_info = []  # List of lists: for each repeat, a list of (cell_idx, time_of_death_h, cause)
all_state_counts = []  # For each repeat, a dict {state: number of cells}
all_clonogenic_fractions = []  # For each repeat, SF excluding cells that would not form a colony
all_DSBremaining_per_cell = []  # List of arrays: for each repeat, shape (nCells, nTimePoints)
dose_read_per_cell = {}  # {cell index: dose actually read, Gy} - to check the per-cell cap
decisions = []  # One entry per dead cell: which checkpoint settled its fate, when, with what damage
n_death_after_end = 0  # Deaths whose sampled TimeOfDeath falls past the last time point

# Each (repeat, cell) simulation is independent of every other one, so they are spread over worker
# processes. Nothing about the simulation changes, only the wall clock: one cell takes about 15 s,
# so 80 cells x 10 repeats is more than 3 hours in a single process.
nWorkers = cfg.nWorkers
baseSeed = cfg.baseSeed

cells_available = sorted(doses_per_cell.keys())
if not cells_available:
    raise ValueError(f"No cell with damage files found under {damagepath}")
if len(cells_available) < nCells:
    print(f"Warning: found {len(cells_available)} cells with damage data but {nCells} were requested; "
          f"their damage will be reused cyclically.")
cell_indices = [cells_available[i % len(cells_available)] for i in range(nCells)]
tasks = [(rep, ci) for rep in range(Nrepeats) for ci in cell_indices]


def simulate_one_cell(task):
    """Simulate a single cell for a single repeat. Runs inside a worker process."""
    rep, cell_idx = task
    # Forked workers inherit the parent's random state and would all draw the same numbers, so each
    # task seeds its own streams. Deriving the seed from (rep, cell) keeps the whole run reproducible.
    seed = (baseSeed + 1000003 * rep + 10007 * cell_idx) % (2 ** 31 - 1)
    np.random.seed(seed)
    random.seed(seed)
    sim = CustomSimulator(timeOptions=timeOptions, diffusionmodel=diffusionModel, dsbmodel=dsbModel,
                          ssbmodel=ssbModel, bdmodel=bdModel, nucleusMaxRadius=nucleusMaxRadius,
                          doseratefunction=doseratefunction,
                          doseratefunctionargs=[initialDoseRate, halfLife],
                          irradiationTime=irradiationTime, cellparams=cellpars,
                          dsbparams=cfg.dsbpars)
    # The repair code prints progress unconditionally, which is unreadable noise from many workers.
    with contextlib.redirect_stdout(io.StringIO()):
        res = sim.RunSingleCell(damagepath, cell_idx, maxDose=maxDosePerCell, verbose=0,
                                doseratefunctionargsPerCell=doseRateArgsPerCell)
    res['rep'] = rep
    return res


print(f"\nSimulating {len(tasks)} cell runs ({nCells} cells x {Nrepeats} repeats) on {nWorkers} processes...")
_t0 = time.time()
# 'fork' keeps the configuration above available in the workers without re-running this script.
with mp.get_context('fork').Pool(processes=nWorkers) as pool:
    results = pool.map(simulate_one_cell, tasks, chunksize=1)
print(f"Simulation finished in {time.time() - _t0:.1f} s")

# Group the results by repeat. pool.map preserves the task order, so each group keeps the cell order.
results_by_rep = [[] for _ in range(Nrepeats)]
for res in results:
    results_by_rep[res['rep']].append(res)

for rep, rep_results in enumerate(results_by_rep):
    total_cells = len(rep_results)
    total_deaths = sum(1 for r in rep_results if not r['surviving'])
    survival_fraction = (total_cells - total_deaths) / total_cells if total_cells > 0 else 0
    # Count by cause
    death_causes = {}
    rep_dead_cell_info = []
    for idx, r in enumerate(rep_results, start=1):
        dose_read_per_cell.setdefault(r['cell_idx'], r.get('dose_read', 0.0))
        if not r['surviving']:
            if r.get('decision_kind') == 'death':
                decisions.append(r)
            if r['timeofdeath'] > simulation_end_s:
                n_death_after_end += 1
            cause = r['causeofdeath'] or 'Unknown'
            time_of_death_h = r['timeofdeath'] / 3600 if r['timeofdeath'] >= 0 else None
            if time_of_death_h is not None:
                rep_dead_cell_info.append((idx, time_of_death_h, cause))
            death_causes[cause] = death_causes.get(cause, 0) + 1
    all_dead_cell_info.append(rep_dead_cell_info)
    all_total_deaths.append(total_deaths)
    all_death_cause_counts.append(death_causes)
    all_survival_fractions.append(survival_fraction)
    all_total_cells.append(total_cells)
    # DSB remaining output
    per_cell = np.array([r['dsb'] for r in rep_results])  # shape (nCells, nTimePoints)
    all_times.append(rep_results[0]['times'])
    all_DSBremaining_per_cell.append(per_cell)
    # Same per-curve normalisation that AverageTimeCurveOverRuns.DoStatistics applies
    _maxima = per_cell.max(axis=1, keepdims=True)
    _normalised = np.divide(per_cell, _maxima, out=np.zeros_like(per_cell), where=_maxima > 0)
    all_avgDSBremaining.append(_normalised.mean(axis=0))
    all_varDSBremaining.append(_normalised.var(axis=0))
    # Classify the final state of every cell, not just alive/dead.
    #
    # A cell is counted as clonogenic only if it is alive AND would still go on to found a colony.
    # Three things disqualify an undead cell, in the order they are tested:
    #   - it ends with more unrepaired DSB than the G2/M arrest threshold, so it would be held at
    #     its next checkpoint;
    #   - it carries a misrejoin already drawn as lethal, so it dies at its next mitosis, which
    #     falls after the last time point;
    #   - it never completed a division, so it has not shown it can still proliferate.
    # The last two are switched off by default and enabled from [clonogenic]; see the INI for why
    # "alive at the end" overcounts on a grid that is shorter than the assay.
    # Cells that were arrested at some point but recovered are counted as clonogenic, and reported
    # separately: in the current model arrest is transient, so recovery is always possible.
    arrest_threshold = cfg.arrestThresholdG2M
    state_counts = {}
    n_clonogenic = 0
    for r in rep_results:
        if not r['surviving']:
            state = 'Dead-' + (r['causeofdeath'] or 'Unknown')
        elif r['dsb'][-1] > arrest_threshold:
            state = 'ArrestedAtEnd'
        elif cfg.excludePendingLethal and r.get('lethal_misrepair_pending', 0) > 0:
            state = 'Alive-doomedAtNextMitosis'
        elif r.get('completed_mitoses', 0) < cfg.minCompletedMitoses:
            state = 'Alive-neverDivided'
        elif r['senescence']:
            state = 'Alive-wasArrested'
            n_clonogenic += 1
        else:
            state = 'Alive-neverArrested'
            n_clonogenic += 1
        state_counts[state] = state_counts.get(state, 0) + 1
    all_state_counts.append(state_counts)
    all_clonogenic_fractions.append(n_clonogenic / total_cells if total_cells > 0 else 0)
    # Time of death for all dead cells in this repeat
    rep_time_of_death = [info[1] for info in rep_dead_cell_info]
    all_time_of_death.append(rep_time_of_death)

# Aggregate DSB remaining (mean and std over all cells in all repeats)
if all_DSBremaining_per_cell:
    all_DSB_cells = np.concatenate(all_DSBremaining_per_cell, axis=0)  # shape (Nrepeats*nCells, nTimePoints)
    mean_DSB_cells = np.mean(all_DSB_cells, axis=0)
    std_DSB_cells = np.std(all_DSB_cells, axis=0)
    # Also calculate std of the mean (std of per-repeat means)
    per_repeat_means = np.array([np.mean(per_cell, axis=0) for per_cell in all_DSBremaining_per_cell])  # shape (Nrepeats, nTimePoints)
    std_mean_DSB_cells = np.std(per_repeat_means, axis=0)
    ref_times = all_times[0]
else:
    mean_DSB_cells = np.zeros_like(all_avgDSBremaining[0])
    std_DSB_cells = np.zeros_like(all_avgDSBremaining[0])
    std_mean_DSB_cells = np.zeros_like(all_avgDSBremaining[0])
    ref_times = all_times[0]

# Save DSB remaining mean/std as CSV (cell-to-cell variability and std of mean)
dsb_csv_path = os.path.join(chronorepair_dir, f'chronorepair_DSBremaining_{nCells}cells_{Nrepeats}repeats.csv')
with open(dsb_csv_path, 'w', newline='') as csvfile:
    writer = csv.writer(csvfile)
    writer.writerow(['Time (h)', 'Mean Fraction DSB Remaining', 'Std Fraction DSB Remaining', 'Std_mean Fraction DSB Remaining'])
    for t, mean_val, std_val, std_mean_val in zip(ref_times, mean_DSB_cells, std_DSB_cells, std_mean_DSB_cells):
        writer.writerow([t, mean_val, std_val, std_mean_val])
print(f"DSB remaining mean/std CSV saved to: {dsb_csv_path}")

# Aggregate time of death for all repeats (flattened)
flat_time_of_death = [t for rep_list in all_time_of_death for t in rep_list]

# Aggregate death causes
from collections import Counter, defaultdict

def aggregate_death_cause_stats(all_death_cause_counts):
    all_causes = set()
    for d in all_death_cause_counts:
        all_causes.update(d.keys())
    stats = {}
    # Ordenado: iterar el set directamente dejaba el listado del resumen en un orden que cambia
    # entre corridas, porque Python aleatoriza el hash de las cadenas en cada proceso. Los valores
    # eran siempre los mismos, pero dos resumenes de corridas identicas no se podian comparar con
    # diff, que es justo como se verifica aqui que un cambio no altera la fisica. -- HM
    for cause in sorted(all_causes):
        vals = [d.get(cause, 0) for d in all_death_cause_counts]
        stats[cause] = {
            'mean': np.mean(vals),
            'std': np.std(vals),
            'all': vals
        }
    return stats

# Count of deaths by (checkpoint, cause), e.g. 'G2M -> MitoticCatastrophe'
decision_counts = {}
for d in decisions:
    k = f"{d['decision_checkpoint']} -> {d['causeofdeath'] or 'Unknown'}"
    decision_counts[k] = decision_counts.get(k, 0) + 1

death_cause_stats = aggregate_death_cause_stats(all_death_cause_counts)
state_stats = aggregate_death_cause_stats(all_state_counts)
mean_clonogenic_fraction = np.mean(all_clonogenic_fractions)
std_clonogenic_fraction = np.std(all_clonogenic_fractions)
mean_total_deaths = np.mean(all_total_deaths)
std_total_deaths = np.std(all_total_deaths)
mean_survival_fraction = np.mean(all_survival_fractions)
std_survival_fraction = np.std(all_survival_fractions)

# Standard error of the mean SF, decomposed. The repeats run over the SAME nCells damage
# directories, and at the I-125 dose cap a cell's whole pool of runs is nearly exhausted, so the
# repeats share their damage and differ only in the repair/diffusion/fate draws. That makes
# std(all_survival_fractions)/sqrt(Nrepeats) the WRONG error bar for comparing scenarios: it
# measures how precisely the model's answer is known for this fixed set of cells and tends to
# zero as repeats are added. The uncertainty that actually separates one scenario from another
# comes from having sampled only nCells cells, and it does not shrink with more repeats.
#
#   var_between(observed) = var(p_i), p_i = fraction of repeats in which cell i died
#   var_within            = mean(p_i (1 - p_i))          (binomial noise inflating the above)
#   var_between(true)     = var(p_i) - var_within/Nrepeats
#   sem^2 = var_between(true)/nCells + var_within/(nCells*Nrepeats)
_died_per_cell = {}
for _r in results:
    _died_per_cell.setdefault(_r['cell_idx'], []).append(0 if _r['surviving'] else 1)
_p_die = np.array([np.mean(v) for v in _died_per_cell.values()], dtype=float)
if _p_die.size > 1:
    _var_within = float(np.mean(_p_die * (1.0 - _p_die)))
    _var_between = max(float(np.var(_p_die, ddof=1)) - _var_within / Nrepeats, 0.0)
    sem_cell_sampling = float(np.sqrt(_var_between / _p_die.size))
    sem_model_noise = float(np.sqrt(_var_within / (_p_die.size * Nrepeats)))
    sem_survival_fraction = float(np.sqrt(sem_cell_sampling**2 + sem_model_noise**2))
else:
    sem_cell_sampling = sem_model_noise = sem_survival_fraction = float('nan')

# Reporting
#
# Built once as a list of lines, then both printed and written to file. It used to be written out
# twice, once per destination, so every addition had to be made in two places and the two could
# drift apart.
R = []
R.append(f"===== Statistical Summary over {Nrepeats} repeats =====")
R.append(f"nCells: {nCells}")
R.append(f"nRunsPerCell: {nRunsPerCell}")
R.append(f"Nrepeats: {Nrepeats}")
R.append(f"baseSeed: {baseSeed}   (per-cell seed = baseSeed + 1000003*rep + 10007*cell)")
R.append(f"config file: {cfg.path}")
R.append(f"damagepath: {damagepath}")
R.append(f"D_total: {D_total} Gy")
R.append(f"maximumDose (per-cell limit, mean): {maximumDose} Gy")
if dose_read_per_cell:
    _dr = np.array(sorted(dose_read_per_cell.values()))
    R.append(f"Dose actually read per cell: mean {_dr.mean():.3f} Gy, sd {_dr.std():.3f}, "
             f"range {_dr.min():.3f}-{_dr.max():.3f} Gy")
    if maximumDose > 0:
        _short = [ci for ci, d in dose_read_per_cell.items() if maxDosePerCell.get(ci, -1) > 0
                  and d < 0.9 * maxDosePerCell[ci]]
        R.append(f"  cells left more than 10% below their own cap: {len(_short)} of {len(dose_read_per_cell)}")
R.append(f"timeOptions: initial={timeOptions[0]}, final={timeOptions[1]}, nSteps={timeOptions[2]}")
if len(timeOptions) > 3:
    R.append(f"  Custom time points: {len(timeOptions[3])} points, first={timeOptions[3][0]}, last={timeOptions[3][-1]}")
    R.append(f"  NOTE: timeOptions[1] is ignored when custom time points are given; the simulation "
             f"ends at {simulation_end_s/3600:g} h")

# Thresholds, with the base value and the factor that produced each one. The breakdown comes from
# the configuration loader, so the report cannot drift from what was actually used.
# misrepairThresholdForMitoticCatastrophe is deliberately absent: since mitotic catastrophe became
# probabilistic it is read nowhere in the package, and listing it as a threshold was misleading.
R.append("Thresholds on unrepaired DSB at the checkpoints (absolute value with multiplicative factor):")
for key, base, factorName, factorValue, absolute in cfg.thresholdBreakdown:
    R.append(f"  {key}: {absolute:.3f} ({base:g} * {factorName}={factorValue:g})")
R.append(f"  p_lethal_misrepair (q): {q_mc:.4f}  ->  p(MitoticCatastrophe) = 1-(1-q)^misrepaired, "
         f"reaching 0.5 at {cfg.misrejoinsAtHalfLethality:g} misrejoins")
R.append(f"Cell cycle: doubling time {cfg.doublingTime:g} h split as " +
         ", ".join(f"{k} {v:g}" for k, v in cfg.stageFractions.items()))

R.append(f"Mean total cell deaths: {mean_total_deaths:.2f} ± {std_total_deaths:.2f}")
R.append(f"Mean survival fraction (alive at end): {mean_survival_fraction:.4f} ± {std_survival_fraction:.4f}")
R.append(f"  SEM of the mean SF: {sem_survival_fraction:.4f}  "
         f"(cell sampling {sem_cell_sampling:.4f}, model stochasticity {sem_model_noise:.4f})")
R.append(f"  Use this SEM to compare scenarios, NOT sd/sqrt(Nrepeats) = "
         f"{std_survival_fraction / np.sqrt(Nrepeats):.4f}: the repeats share the same {nCells}")
R.append( "  damage realisations, so that figure omits the cell-sampling term and understates the")
R.append( "  uncertainty, here by about a factor of two.")
R.append(f"Mean clonogenic surviving fraction: {mean_clonogenic_fraction:.4f} ± {std_clonogenic_fraction:.4f}")
R.append(f"  (excludes cells alive but still holding > {arrest_threshold:g} unrepaired DSB at the end"
         + (", carrying a lethal misrejoin" if cfg.excludePendingLethal else "")
         + (f", or with fewer than {cfg.minCompletedMitoses} completed divisions"
            if cfg.minCompletedMitoses > 0 else "") + ")")
# How far the run is from the assay it stands in for: a countable colony needs ~50 cells.
_divisions = simulation_end_s / 3600.0 / cfg.doublingTime
R.append(f"Divisions the grid allows: {_divisions:.2f} ({simulation_end_s/3600:.0f} h / {cfg.doublingTime:g} h), "
         f"so at most {2**_divisions:.0f} cells; a countable colony needs ~50, i.e. "
         f"{np.log2(50):.1f} divisions = {np.log2(50)*cfg.doublingTime:.0f} h")
_mitoses = np.array([r.get('completed_mitoses', 0) for r in results], dtype=float)
R.append(f"Completed divisions per cell: mean {_mitoses.mean():.2f}, max {int(_mitoses.max())}, "
         f"never divided {int((_mitoses == 0).sum())} of {len(_mitoses)}")
_pending = np.array([r.get('lethal_misrepair_pending', 0) for r in results], dtype=float)
_alive_pending = sum(1 for r in results if r['surviving'] and r.get('lethal_misrepair_pending', 0) > 0)
R.append(f"Alive at the end but carrying a lethal misrejoin: {_alive_pending} of {len(results)}")
# How the misrejoins split by chromosome, and what that implies for a quantity the literature has
# measured for sixty years. The model calls every union of ends from different DSB a misrejoin
# without looking at where they came from, but ONLY an exchange between different chromosomes can
# form a dicentric, so this split is what makes the model comparable with published cytogenetic
# yields. See docs/comparativa_chronorepair_medras_damaris.md, section P0, for the target and for
# the two conversion steps spelt out. -- HM
_mis_tot = np.array([r.get('misrepair_total', 0) for r in results], dtype=float)
_mis_inter = np.array([r.get('misrepair_interchromosome', 0) for r in results], dtype=float)
_mis_unk = int(sum(r.get('misrepair_unknownchromosome', 0) for r in results))
# Of those, the ones that came from an isolated rejoining failure (P3) rather than a wrong pairing.
# Both are zero unless [repair] p_fail_isolated is set, and the two mechanisms are reported apart
# because they do not convert to a dicentric yield the same way: see below. -- HM
_mis_iso = np.array([r.get('misrepair_isolatedfailure', 0) for r in results], dtype=float)
_mis_decl = np.array([r.get('misrepair_declaredfailure', 0) for r in results], dtype=float)
_mis_decl_int = np.array([r.get('misrepair_declaredfailure_interchromosome', 0) for r in results],
                         dtype=float)
_mis_iso_int = np.array([r.get('misrepair_isolatedfailure_interchromosome', 0) for r in results],
                        dtype=float)


def _sem_per_cell(values_by_cell, nRepeats):
    """SEM of a per-cell quantity, split into cell sampling and model stochasticity.

    Same logic as for the survival fraction above, for a continuous quantity: the repeats share
    their damage, so their spread alone understates the uncertainty of a scenario comparison.
    Returns (sem_total, sem_cell_sampling, sem_model_noise). The binary case above uses the exact
    binomial within-cell variance p(1-p) instead of the sample variance used here; the two differ
    by n/(n-1) and are kept apart so the published SF figures do not shift.
    """
    medias = np.array([np.mean(v) for v in values_by_cell], dtype=float)
    n = medias.size
    if n < 2:
        return float('nan'), float('nan'), float('nan')
    dentro = np.array([np.var(v, ddof=1) if len(v) > 1 else 0.0 for v in values_by_cell])
    var_dentro = float(np.mean(dentro))
    var_entre = max(float(np.var(medias, ddof=1)) - var_dentro / nRepeats, 0.0)
    c = np.sqrt(var_entre / n)
    m = np.sqrt(var_dentro / (n * nRepeats))
    return float(np.sqrt(c**2 + m**2)), float(c), float(m)


# Per-cell misrejoins, so their error can be decomposed like the SF's. Until 2026-12-24 only the
# aggregate mean was kept, which is why no sigma could be quoted for f.
_mis_by_cell = {}
for _r in results:
    _mis_by_cell.setdefault(_r['cell_idx'], []).append(
        (float(_r.get('misrepair_total', 0)), float(_r.get('misrepair_interchromosome', 0)),
         int(_r.get('misrepair_unknownchromosome', 0)), int(_r['rep']),
         int(_r.get('misrepair_isolatedfailure', 0)),
         int(_r.get('misrepair_isolatedfailure_interchromosome', 0)),
         int(_r.get('misrepair_declaredfailure', 0)),
         int(_r.get('misrepair_declaredfailure_interchromosome', 0))))
_cells_mis = sorted(_mis_by_cell)
_tot_by_cell = [[v[0] for v in _mis_by_cell[c]] for c in _cells_mis]
_int_by_cell = [[v[1] for v in _mis_by_cell[c]] for c in _cells_mis]
# Misrejoins from wrong pairing only, which is the denominator f needs: its numerator,
# _int_by_cell, counts geometric exchanges alone. Identical to _tot_by_cell with both options off.
# v[4] is the P3 count and v[6] the declared-failure count; both are failures, not wrong pairings.
# The P3 events are ADDED to the total by their mechanism, the declared ones are a SUBSET of it, but
# either way they have to leave the denominator of f, whose numerator counts geometric exchanges
# alone. Both are 0 unless their option is on. -- HM
_bin_by_cell = [[v[0] - v[4] - v[6] for v in _mis_by_cell[c]] for c in _cells_mis]

_mis_binary = _mis_tot - _mis_iso - _mis_decl
if _mis_tot.sum() > 0:
    _f = _mis_inter.sum() / max(_mis_binary.sum(), 1)
    _sem_tot = _sem_per_cell(_tot_by_cell, Nrepeats)
    _sem_int = _sem_per_cell(_int_by_cell, Nrepeats)
    # Ratio estimator for f = mean(inter)/mean(total): linearise around the cell means, which
    # keeps cells carrying no misrejoin at all (a per-cell f would be undefined for them). Mildly
    # conservative, since the cell means still carry 1/Nrepeats of the model's own noise.
    _u = np.array([np.mean(v) for v in _int_by_cell])
    _v = np.array([np.mean(v) for v in _bin_by_cell])
    if _v.mean() > 0 and _v.size > 1:
        _resid = _u - _f * _v
        _sem_f = float(np.std(_resid, ddof=1) / (np.sqrt(_v.size) * _v.mean()))
    else:
        _sem_f = float('nan')
    # f is the fraction of BINARY misrejoins that join different chromosomes, so its denominator
    # excludes the P3 events, whose chromosome assignment is drawn rather than geometric. Quoting
    # 0.75 over a total that includes them would mix the two mechanisms in one ratio. -- HM
    R.append(f"Misrejoins per cell: {_mis_tot.mean():.2f} total, of which {_mis_binary.mean():.2f} "
             f"from wrong pairing with {_mis_inter.mean():.2f} between different chromosomes "
             f"(fraction f = {_f:.3f} of the binary ones)")
    if _mis_iso.sum() > 0 or _mis_decl.sum() > 0:
        R.append(f"  all exchanges between different chromosomes, every mechanism: "
                 f"{(_mis_inter + _mis_iso_int + _mis_decl_int).mean():.2f} per cell")
    R.append(f"  SEM: total {_sem_tot[0]:.3f}, interchromosomal {_sem_int[0]:.3f}, f {_sem_f:.4f}"
             f"   (same decomposition as the SF: cell sampling {_sem_tot[1]:.3f} and {_sem_int[1]:.3f},")
    R.append(f"   model stochasticity {_sem_tot[2]:.3f} and {_sem_int[2]:.3f}; f by the ratio "
             f"estimator, mildly conservative)")
    # Two junctions make one complete exchange (the dicentric and its acentric fragment), and about
    # half of interchromosomal exchanges are asymmetric, i.e. dicentric rather than translocation
    # (Loucas et al. 2004, doi 10.1667/rr3245: the ratio of simple translocations to simple
    # dicentrics is near unity in acute exposures).
    # A binary exchange is recorded once per reciprocal junction, so its interchromosomal count is
    # halved; an isolated rejoining failure is recorded once per event, so it is not. Mixing the
    # two in one formula would undercount the second by a factor 2. -- HM
    #
    # _mis_inter counts ONLY the binary exchanges: _RegisterMisrepair is called with
    # classifyByChromosome=False for a P3 event, whose chromosome is drawn and counted by
    # _DrawIsolatedRejoiningFailure instead. So the two are already disjoint and the P3 term is
    # added, not substituted. (An earlier version of this line subtracted it first, which counted
    # those events at half weight.)
    # A declared failure (reassignChromosomeOnFailure) is one junction, like a P3 event, so it
    # carries the same weight and not the binary one. -- HM
    _dic = (_mis_inter.mean() / 2.0 * 0.5 + _mis_iso_int.mean() * 0.5
            + _mis_decl_int.mean() * 0.5)
    if _mis_decl.sum() > 0:
        R.append(f"  implied dicentrics per cell: {_dic:.2f} (= binary interchromosomal / 2 x 0.5 "
                 f"+ reassigned-failure interchromosomal x 0.5)")
        R.append(f"  of which from declared repair failure with chromosome reassignment: "
                 f"{_mis_decl.mean():.2f} misrejoins per cell "
                 f"({_mis_decl.sum() / max(_mis_tot.sum(), 1) * 100:.1f}% of all misrejoins), "
                 f"{_mis_decl_int.mean():.2f} interchromosomal")
        R.append(f"  interchrom_rate_on_failure = {cfg.interChromRateOnFailure:g}. These events are "
                 f"NOT extra misrejoins: the model had already counted and weighted them, and this "
                 f"only moves them out of the intra-chromosomal column. Lethality and DSB kinetics "
                 f"are untouched, so any movement in SF against a run without it is stream noise.")
    elif _mis_iso.sum() > 0:
        R.append(f"  implied dicentrics per cell: {_dic:.2f} (= binary interchromosomal / 2 x 0.5 "
                 f"+ isolated-failure interchromosomal x 0.5)")
        R.append(f"  of which from isolated rejoining failure (P3): {_mis_iso.mean():.2f} misrejoins "
                 f"per cell, {_mis_iso_int.mean():.2f} interchromosomal "
                 f"({_mis_iso.sum() / max(_mis_tot.sum(), 1) * 100:.1f}% of all misrejoins)")
        R.append(f"  p_fail_isolated = {cfg.pFailIsolated:g}, interchrom_rate_on_failure = "
                 f"{cfg.interChromRateOnFailure:g}. BORROWED calibration: these are MEDRAS values, "
                 f"fitted inside its kinetics and its proportional pairing, not ours.")
    else:
        R.append(f"  implied dicentrics per cell: {_dic:.2f} (= interchromosomal / 2 x 0.5)")
    # --- Proposal C: did the checkpoint hold anything? ----------------------------------------
    if getattr(cfg, 'checkpointHolds', False):
        _hep = np.array([int(r.get('hold_episodes', 0)) for r in results])
        _ht = np.array([float(r.get('held_time', 0.0)) for r in results]) / 3600.0
        _hr = np.array([int(r.get('hold_releases', 0)) for r in results])
        _hd = np.array([bool(r.get('died_of_hold', False)) for r in results])
        R.append("")
        R.append("Checkpoint hold (proposal C):")
        R.append(f"  hold_predicate = {cfg.holdPredicate}, max_hold = {cfg.maxHoldG1S_h:g} h (G1/S) "
                 f"/ {cfg.maxHoldG2M_h:g} h (G2/M), terminal verdict {cfg.holdTerminalVerdict}")
        R.append(f"  cells ever held: {int(np.sum(_hep > 0))} of {len(_hep)}; "
                 f"episodes per cell {_hep.mean():.2f}; held for {_ht.mean():.1f} h on average, "
                 f"max {_ht.max():.1f} h")
        R.append(f"  releases (damage cleared) {_hr.sum()}, tolerance ran out in "
                 f"{int(np.sum(_hd))} cells")
        if np.sum(_hep > 0) == 0:
            R.append("  WARNING. The hold NEVER fired, so this run is identical to one with")
            R.append("  holds = false and says nothing about proposal C. With hold_predicate =")
            R.append("  arrest_threshold that is the expected outcome here: the branch asks for")
            R.append("  15 DSB and the decisive instant carries 0-2. Use lethality_consistent.")
    # --- Karyotype classification, when the run used it --------------------------------------
    _abs = [r.get('aberrations') for r in results if r.get('aberrations') is not None]
    if _abs:
        _m = lambda k: float(np.mean([a[k] for a in _abs]))
        R.append("")
        R.append("Chromosome aberrations ('aberrations' mode), per cell at the deciding instant:")
        R.append(f"  multicentrics {_m('multicentrics'):.2f}, rings {_m('rings'):.2f}, "
                 f"excess acentric fragments {_m('excessFragments'):.2f}  "
                 f"-> total {_m('totalAberrations'):.2f}")
        R.append(f"  built from {_m('nJunctions'):.1f} junctions and {_m('nFreeEnds'):.2f} ends "
                 f"still unrejoined, over {_m('nFragments'):.1f} chromosome fragments")
        R.append(f"  large_fragment_mbp = {cfg.largeFragmentSizeMbp:g}, centromere_position = "
                 f"{cfg.centromerePosition:g}, include_residual_breaks = "
                 f"{str(cfg.includeResidualBreaks).lower()}, scored at "
                 f"{cfg.aberrationScoringPoint}")
        R.append(f"  p_lethal per class: multicentric {cfg.pLethalMulticentric:g}, ring "
                 f"{cfg.pLethalRing:g}, acentric {cfg.pLethalAcentric:g}"
                 + ("  (all 1: the original 'any aberration kills' rule, no draw)"
                    if min(cfg.pLethalMulticentric, cfg.pLethalRing,
                           cfg.pLethalAcentric) >= 1.0 else
                    "  (drawn ONCE per aberration over the cell's life, not once per mitosis)"))
        # A cell never scored survives by default, which would inflate the survival silently. With
        # scoring at the exit from M that happens to any cell that does not reach M inside the grid.
        # Over EVERY cell, not only those with a karyotype attached: a cell never scored has
        # aberrations = None, so filtering on that first would discard exactly the cells this
        # check exists to count. That bug made the line read '0 of 52' where 119 of 240 cells had
        # never been scored. -- HM
        _nsc = [int(r.get('aberration_scorings', 0)) for r in results]
        _never = sum(1 for n in _nsc if n == 0)
        _neverAlive = sum(1 for r in results
                          if int(r.get('aberration_scorings', 0)) == 0 and r.get('surviving'))
        R.append(f"  karyotype verdicts read: {np.mean(_nsc):.2f} per cell; never scored: "
                 f"{_never} of {len(_nsc)}, of which {_neverAlive} END ALIVE, i.e. alive only "
                 f"because the criterion was never applied to them")
        if _neverAlive > 0.05 * max(1, len(_nsc)):
            R.append("  WARNING. More than 5% of the cells were never scored, so this survival is")
            R.append("  partly cells that escaped the criterion rather than cells that repaired.")
            R.append("  With scoring at the exit from M, lengthen [time] schedule_h or compare")
            R.append("  against aberration_scoring_point = g2m_gate before reading it.")
        R.append("  NOTE. In this mode q (misrejoins_at_half_lethality) is not read at all: the")
        R.append("  verdict is the karyotype, not a draw. What takes its place is large_fragment_mbp")
        R.append("  plus the centromere-at-midpoint assumption, so the lethality is not parameter-")
        R.append("  free, it is parameter-IMPORTED. The survival below is therefore a prediction in")
        R.append("  a way the other two modes' is not, and has to be reported as it comes out.")
        R.append(f"  Multicentrics here, {_m('multicentrics'):.2f} per cell, are directly comparable")
        R.append("  with the dicentric estimate quoted above, which is computed from the misrejoin")
        R.append("  counters by a different route and knows nothing of this reconstruction.")
    R.append(f"  published target at {cfg.maximumDose:g} Gy over {irradiationTime/3600:g} h: ~0.35-0.70 "
             f"dicentrics+rings per cell, from the linear-quadratic coefficients of Vinnikov & "
             f"Maznyk 2013 (doi 10.1093/rpd/ncs200) with the quadratic term reduced for protraction")
    R.append("  CAVEAT. Those coefficients are for human peripheral lymphocytes, normal 46-chromosome")
    R.append("  karyotype; this line is aneuploid. Dicentrics are scored at the first mitosis after")
    R.append("  exposure, whereas the count above is cumulative over the whole run. The factor 2 per")
    R.append("  exchange is the textbook approximation, not a reconstructed karyotype. Treat the")
    R.append("  comparison as an order of magnitude between different cell types, not an equality.")
if _mis_unk:
    R.append(f"  WARNING: {_mis_unk} misrejoins had no chromosome ID on at least one end and are in "
             f"NEITHER count above; the fraction f is computed over the rest")
# The core's cause strings name cytological modalities the model does not actually simulate. The
# report prints what the mechanism IS, so a reader does not take "MitoticCatastrophe: 100%" as a
# claim about how the cells die. Only the report is relabelled; the core strings and the CSVs keep
# their names, so nothing downstream breaks. -- HM
CAUSE_LABEL = {
    'MitoticCatastrophe': 'MitoticCatastrophe [misrejoin-dependent reproductive death, judged at mitosis]',
    'Apoptosis': 'Apoptosis [DSB count over threshold at a checkpoint]',
    'Necrosis': 'Necrosis [DSB count over threshold at a checkpoint]',
}
R.append("Deaths by cause (mean ± std):")
for cause, stats in death_cause_stats.items():
    R.append(f"  {CAUSE_LABEL.get(cause, cause)}: {stats['mean']:.2f} ± {stats['std']:.2f}")
R.append("  NOTE ON THE LABELS. These name mechanisms in the model, not modalities of cell death.")
R.append("  Mitotic catastrophe is not itself a way of dying: it is an aberrant mitosis that goes on")
R.append("  to apoptosis, necrosis or senescence, none of which this model distinguishes. Read")
R.append("  'MitoticCatastrophe' as lethality that scales with accumulated misrejoins and is judged")
R.append("  on entering mitosis, whatever executes it. Read q the same way: an effective probability")
R.append("  of losing reproductive capacity per misrejoin, standing in for several real mechanisms.")
R.append("  GAP, with the G1/S checkpoint switched off: dying requires reaching the G2/M checkpoint,")
R.append("  so this configuration has NO interphase death route. p53-independent apoptosis and")
R.append("  replication-error death are not represented, and a cell that never cycles cannot die.")
R.append("  The damage-driven route does exist (the G2/M thresholds) but is nearly always inert: the")
R.append("  median DSB count at the decisive step is 1, because that step typically falls long after")
R.append("  the damage is repaired. That is the single-instant problem, not a missing mechanism.")
R.append("Final state of all cells (mean ± std):")
for state, stats in state_stats.items():
    R.append(f"  {state}: {stats['mean']:.2f} ± {stats['std']:.2f}")

# Where and when each cell's fate was settled. A cell's fate is decided at the single instant when
# its stage transition falls due while a checkpoint holds it, so the damage at that instant - not
# the peak damage, nor the final damage - is what the thresholds act on.
if decisions:
    R.append("Checkpoint that settled the fate (deaths only):")
    for key, n in sorted(decision_counts.items(), key=lambda kv: -kv[1]):
        R.append(f"  {key}: {n}")
    _dt = np.array([d['decision_time'] for d in decisions]) / 3600
    R.append(f"  time of the decisive step: median {np.median(_dt):.1f} h, "
             f"{100*np.mean(_dt <= irradiationTime/3600):.0f}% during irradiation (<= {irradiationTime/3600:g} h)")
    for cause in sorted({d['causeofdeath'] for d in decisions if d['causeofdeath']}):
        sub = [d for d in decisions if d['causeofdeath'] == cause]
        R.append(f"  {cause}: n={len(sub)}, at the decisive step median DSB "
                 f"{np.median([d['decision_dsb'] for d in sub]):.0f} and median misrejoins "
                 f"{np.median([d['decision_misrepair'] for d in sub]):.0f}, "
                 f"median time {np.median([d['decision_time'] for d in sub])/3600:.0f} h")
if n_death_after_end:
    R.append(f"Deaths scheduled after the end of the simulation: {n_death_after_end} of "
             f"{int(sum(all_total_deaths))} (counted as dead; TimeOfDeath is the decision instant "
             f"plus a sampled delay, which can fall past the final time point)")

print()
for line in R:
    print(line)

# Save reporting section to text file
stats_txt_path = os.path.join(chronorepair_dir, 'chronorepair_stats_summary.txt')
with open(stats_txt_path, 'w') as f:
    f.write('\n'.join(R) + '\n')
    # The whole configuration verbatim, so a result can always be traced back to its inputs.
    f.write('\n===== Configuration used =====\n')
    f.write('\n'.join(cfg.describe()) + '\n')
print(f"Statistical summary saved to: {stats_txt_path}")

# Prepare all_causes for summary table
all_causes = set()
for d in all_death_cause_counts:
    all_causes.update(d.keys())
all_causes = sorted(all_causes)
# Save summary CSV in the requested per-iteration table format (no printing)
summary_csv_path = os.path.join(chronorepair_dir, f'chronorepair_summary_{nCells}cells_{Nrepeats}repeats.csv')
with open(summary_csv_path, 'w', newline='') as csvfile:
    writer = csv.writer(csvfile, delimiter='\t')
    # Header
    header = ['Death type'] + [f'Iteration {i+1}' for i in range(Nrepeats)]
    writer.writerow(header)
    # Total deaths row
    writer.writerow(['Total'] + all_total_deaths)
    # Per-cause rows
    for cause in all_causes:
        row = [cause]
        for d in all_death_cause_counts:
            row.append(d.get(cause, 0))
        writer.writerow(row)

# Save the final state of the cells, per repeat, including the cells that stay alive
all_states = sorted({s for d in all_state_counts for s in d.keys()})
states_csv_path = os.path.join(chronorepair_dir, f'chronorepair_states_{nCells}cells_{Nrepeats}repeats.csv')
with open(states_csv_path, 'w', newline='') as csvfile:
    writer = csv.writer(csvfile, delimiter='\t')
    writer.writerow(['Final state'] + [f'Iteration {i+1}' for i in range(Nrepeats)])
    for state in all_states:
        writer.writerow([state] + [d.get(state, 0) for d in all_state_counts])
    writer.writerow(['Clonogenic fraction'] + [f'{sf:.4f}' for sf in all_clonogenic_fractions])
    writer.writerow(['Alive fraction'] + [f'{sf:.4f}' for sf in all_survival_fractions])
print(f"Final cell states saved to: {states_csv_path}")

# Save all time of death values for all repeats in the same structure as the provided CSV
all_timeofdeath_csv = os.path.join(chronorepair_dir, f'chronorepair_timeofdeath_{nCells}cells_{Nrepeats}repeats.csv')
with open(all_timeofdeath_csv, 'w', newline='') as csvfile:
    writer = csv.writer(csvfile)
    writer.writerow(['Cell Index', 'Time of Death (h)', 'Type of Death'])
    for rep_dead_cell_info in all_dead_cell_info:
        for idx, time_of_death_h, cause in rep_dead_cell_info:
            writer.writerow([idx, time_of_death_h, cause])
print(f"All time of death values saved to: {all_timeofdeath_csv}")

# Per-cell, per-repeat misrejoins. Written so their error can be decomposed the way the SF's is
# (docs/sf_error.py); before 2026-12-24 only the aggregate mean survived the run, so no sigma
# could be put on f.
misrejoins_csv = os.path.join(chronorepair_dir,
                              f'chronorepair_misrejoins_{nCells}cells_{Nrepeats}repeats.csv')
with open(misrejoins_csv, 'w', newline='') as csvfile:
    writer = csv.writer(csvfile)
    writer.writerow(['Cell Index', 'Repeat', 'Misrejoins total', 'Interchromosome',
                     'Unknown chromosome', 'Isolated failure', 'Isolated failure interchromosome',
                     'Declared failure', 'Declared failure interchromosome'])
    for _c in _cells_mis:
        for _t, _i, _u, _rep, _if, _ifi, _df, _dfi in sorted(_mis_by_cell[_c], key=lambda z: z[3]):
            writer.writerow([_c, _rep, int(_t), int(_i), _u, _if, _ifi, _df, _dfi])
print(f"Per-cell misrejoins saved to: {misrejoins_csv}")

# Optionally, plot DSB remaining
plot_DSBremaining(dsb_csv_path, std_type='std')
# Optionally, plot histogram of all time of death values
plot_timeofdeath_histogram(all_timeofdeath_csv, nbin=6)

