#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import random
import numpy as np
from ChronoDNARepair.repair.running import Simulator as BaseSimulator
from ChronoDNARepair.repair.running import RunManager as BaseRunManager
from ChronoDNARepair.repair import output
from ChronoDNARepair.induction.damage import DamageToDNA


class TracingRunManager(BaseRunManager):
    """RunManager that records which checkpoint decided the cell's fate, and when.

    A cell's fate is settled at a single instant: the step where the stage transition falls due
    while a checkpoint is holding it (see CellEvolution.EvolveOverCycle). Nothing downstream keeps
    that instant, so the output says that a cell died without saying at which checkpoint, with how
    much damage or with how many misrejoins. That is exactly what is needed to calibrate the
    thresholds, so this subclass captures it.

    DoCellCycle is wrapped, not reimplemented: the core logic runs untouched and this only reads
    state before and after it, so there is no behaviour to drift out of step with upstream.
    """

    STAGE_NAMES = {0: 'G0', 1: 'G1', 2: 'S', 3: 'G2', 4: 'M'}

    decisionRecord = None

    def InitializeNewRun(self):
        super().InitializeNewRun()
        self.decisionRecord = None

    def DoCellCycle(self):
        stageBefore = self.cell.Stage
        aliveBefore = self.cell.Surviving
        senescentBefore = self.celloutput.Senescence
        # The same quantities EvaluateCheckpoint is about to compare against the thresholds.
        dsbAtDecision = self.damage.numDSB
        misrepairAtDecision = len(self.misrepairedlist)
        super().DoCellCycle()
        if aliveBefore and not self.cell.Surviving:
            # A cell dies at most once (DoCellCycle returns early once it is dead), and the death
            # is what we want reported even if the cell had been arrested earlier.
            self._recordDecision('death', stageBefore, dsbAtDecision, misrepairAtDecision)
        elif self.decisionRecord is None and self.celloutput.Senescence and not senescentBefore:
            self._recordDecision('arrest', stageBefore, dsbAtDecision, misrepairAtDecision)

    def _recordDecision(self, kind, stage, dsb, misrepair):
        self.decisionRecord = {
            'kind': kind,
            'checkpoint': 'G1S' if stage == 1 else ('G2M' if stage == 3 else self.STAGE_NAMES.get(stage, str(stage))),
            'time': float(self.clock.CurrentTime),
            'dsb': int(dsb),
            'misrepair': int(misrepair),
        }


class CustomSimulator(BaseSimulator):
    """Custom simulator that handles cellX/runY directory structure.
    
    This simulator version expects a directory structure where damage data is organized as:
    basepath/cell1/run1/{damage files}
    basepath/cell1/run2/{damage files}
    ...
    basepath/cell2/run1/{damage files}
    ...
    
    It allows simulating repair for each cell based on its specific damage files.
    """

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        # Swap in the tracing run manager. Re-parenting the instance avoids restating the whole
        # RunManager argument list here, which would have to be kept in step with the core.
        # TracingRunManager adds no constructor state of its own.
        self.runManager.__class__ = TracingRunManager
        self.runManager.decisionRecord = None


    def _get_cell_dirs(self, path):
        """Get directories that represent cells (named cellX)"""
        cell_dirs = []
        try:
            for item in os.listdir(path):
                if item.startswith('cell') and os.path.isdir(os.path.join(path, item)):
                    cell_dirs.append(item)
        except Exception as e:
            print(f"Error reading directory {path}: {e}")
        
        # Sort cell directories numerically (cell1, cell2, etc.)
        def extract_cell_num(cell_dir):
            try:
                return int(cell_dir[4:])  # Extract number after 'cell'
            except ValueError:
                return 0
                
        return sorted(cell_dirs, key=extract_cell_num)
    
    def _get_run_dirs(self, cell_path):
        """Get all run directories within a cell directory that contain valid damage data"""
        run_dirs = []
        try:
            for item in os.listdir(cell_path):
                if item.startswith('run'):  # Filter for run directories
                    run_path = os.path.join(cell_path, item)
                    if os.path.isdir(run_path):
                        # Check if directory contains required files
                        damage_file = os.path.join(run_path, 'DNADamage_sdd.txt')
                        phsp_file = os.path.join(run_path, 'DNADamage.phsp')
                        if os.path.exists(damage_file) and os.path.exists(phsp_file):
                            if os.path.getsize(damage_file) > 0:  # only those with actual data
                                run_dirs.append(item)
                else:
                    # If naming convention is different (without 'run' prefix)
                    run_path = os.path.join(cell_path, item)
                    if os.path.isdir(run_path):
                        damage_file = os.path.join(run_path, 'DNADamage_sdd.txt')
                        phsp_file = os.path.join(run_path, 'DNADamage.phsp')
                        if os.path.exists(damage_file) and os.path.exists(phsp_file):
                            if os.path.getsize(damage_file) > 0:
                                run_dirs.append(item)
        except Exception as e:
            print(f"Error reading directory {cell_path}: {e}")
        
        # Sort run directories - try to extract numerical part for proper sorting
        def extract_run_num(run_dir):
            if run_dir.startswith('run'):
                try:
                    return int(run_dir[3:])  # Extract number after 'run'
                except ValueError:
                    pass
            try:
                # Try to extract any numerical part
                return int(''.join(filter(str.isdigit, run_dir)))
            except ValueError:
                return 0
                
        return sorted(run_dirs, key=extract_run_num)
        
    def _get_run_dose(self, run_path, namephsp='DNADamage.phsp'):
        """Dose (Gy) delivered by a single run, read from the last line of its phsp file.

        This is the same quantity that readSDDAndDose accumulates for the run, so it can be
        used to decide whether reading the run would exceed the dose limit *before* reading it.
        Returns 0.0 if the dose cannot be determined.
        """
        phsp_path = os.path.join(run_path, namephsp)
        if not os.path.isfile(phsp_path):
            return 0.0
        try:
            with open(phsp_path, 'r') as f:
                lines = [l for l in f.readlines() if l.strip()]
            if not lines:
                return 0.0
            return float(lines[-1].split()[1])
        except Exception as e:
            print(f"Error reading dose from {phsp_path}: {e}")
            return 0.0

    def ReadDamage(self, basepath, maxDose=2.0, version='2.0', recalculatePerEachTrack=False, cell_idx=None):
        """Read damage from the given base path with cell/run structure.

        Args:
            basepath: Base directory containing cell directories
            maxDose: Maximum dose to read. Either a single value, a list (one per radiation type),
                     or a dict {cell index: dose limit} to apply an individual limit per cell.
            version: SDD format version
            recalculatePerEachTrack: Whether to recalculate damage for each track
            cell_idx: Specific cell index to read (None means use any available cell)
        """
        damage = DamageToDNA(messages=self.messages)

        # A dict of per-cell dose limits: pick the one for the cell being read. This keeps the
        # cell-to-cell dose spread instead of clipping every cell at the same absolute value.
        if isinstance(maxDose, dict):
            maxDose = maxDose.get(cell_idx, -1)

        # Handle path and dose as lists or single values
        npaths = 1
        if isinstance(basepath, list):
            npaths = len(basepath)
            if not isinstance(maxDose, list) or len(maxDose) != npaths:
                print('Doses have to match the number of radiations. The same dose will be used for all')
                if not isinstance(maxDose, list):
                    maxDose = [maxDose] * npaths
                else:
                    maxDose = [maxDose[0]] * npaths
        else:
            basepath = [basepath]
            maxDose = [maxDose]

        totalaccumulateddose = 0
        
        for ib, bpath in enumerate(basepath):
            # Get cell directories
            cell_dirs = self._get_cell_dirs(bpath)
            
            if not cell_dirs:
                raise ValueError(f"No cell directories found in {bpath}")
            
            # Use specific cell if requested, otherwise use first available
            if cell_idx is not None:
                target_cell = f"cell{cell_idx}" 
                if target_cell in cell_dirs:
                    cell_dirs = [target_cell]
                else:
                    raise ValueError(f"Cell {target_cell} not found in {bpath}")
            else:
                # Just use the first cell found
                cell_dirs = [cell_dirs[0]]
            
            # Process each cell directory
            for cell_dir in cell_dirs:
                cell_path = os.path.join(bpath, cell_dir)
                run_dirs = self._get_run_dirs(cell_path)
                
                if not run_dirs:
                    print(f"Warning: No valid run directories found in {cell_path}")
                    continue
                    
                print(f"Reading damage from {cell_dir} with {len(run_dirs)} run directories")
                
                # Process each run in the cell
                accumulatedose = 0
                for run_dir in run_dirs:
                    run_path = os.path.join(cell_path, run_dir)

                    # Stop *before* reading a run that would take the cell past its dose limit.
                    # Checking after reading let the limit be overshot by one run's worth of dose.
                    if maxDose[ib] > 0:
                        run_dose = self._get_run_dose(run_path)
                        if accumulatedose + run_dose > maxDose[ib]:
                            break

                    # Calculate time for this dose contribution based on accumulated dose so far
                    time = self._getTimeForDose(accumulatedose)
                    if 0 < self.irradiationTime < time:
                        time = 1e20

                    # Read damage data from this run
                    damage.readSDDAndDose(run_path, version=version, particleTime=time, lesionTime=time)

                    # Update accumulated dose
                    accumulatedose = damage.accumulateDose - totalaccumulateddose
            
            totalaccumulateddose += accumulatedose
        
        # Populate damages
        damage.populateDamages(getVideo=False, stopAtDose=-1, stopAtTime=0, recalculatePerEachTrack=recalculatePerEachTrack)
        self.runManager.damage = damage
        return damage
    
    def _setDoseRateArgsForCell(self, cell_idx, argsPerCell, defaultArgs):
        """Give a cell its own dose rate function arguments before its damage is read.

        _getTimeForDose turns an accumulated dose into the time at which it was delivered using
        self.doseratefunctionargs. With a single set of arguments derived from the group mean dose,
        every cell that received more than the mean reaches the end of the irradiation before its
        damage is exhausted, and the remaining damage is time stamped 1e20 and never simulated.
        Giving each cell the dose rate that matches its own delivered dose makes its whole exposure
        span the irradiation time, whatever dose it received.
        """
        if argsPerCell is None:
            return
        self.doseratefunctionargs = argsPerCell.get(cell_idx, defaultArgs)

    def RunSingleCell(self, basepath, cell_idx, maxDose=-1, version='2.0', verbose=0, getVideo=False,
                      doseratefunctionargsPerCell=None):
        """Read and simulate the damage of one cell, returning plain picklable results.

        Run() walks every cell inside a single process. The cells are independent of each other,
        so this method does the work for one of them and returns only data, which lets a caller
        spread the cells over several processes without changing anything about the simulation.

        Returns a dict with the cell's fate and its remaining DSB curve.
        """
        self._setDoseRateArgsForCell(cell_idx, doseratefunctionargsPerCell, self.doseratefunctionargs)
        damage = self.ReadDamage(basepath, maxDose, version, False, cell_idx)
        doseRead = float(getattr(damage, 'accumulateDose', 0.0))
        doseCap = maxDose.get(cell_idx, -1) if isinstance(maxDose, dict) else maxDose

        self.nRuns = 1
        self.runManager.nRuns = 1
        self.runManager.TotalRuns = 1
        self.runManager.currentrun = 0
        self.runManager.plotflag = False
        self.runManager.runoutputDSB = output.AverageTimeCurveOverRuns()
        self.runManager.runoutputFoci = output.AverageTimeCurveOverRuns()
        self.runManager.runoutputMisrepairedDSB = output.AverageTimeCurveOverRuns()
        self.runManager.Run(verbose=verbose, outputnorm=True, getVideo=getVideo)

        cell = self.runManager.cellcultureoutput.celllist[0]
        curve = self.runManager.runoutputDSB.runlist[0]
        decision = getattr(self.runManager, 'decisionRecord', None) or {}
        return {
            'cell_idx': cell_idx,
            'surviving': bool(cell.Surviving),
            'causeofdeath': getattr(cell, '_causeofdeath', None),
            'timeofdeath': float(getattr(cell, 'TimeOfDeath', -1)),
            'senescence': bool(getattr(cell, 'Senescence', False)),
            'times': np.array(curve.times, dtype=float),
            'dsb': np.array(curve.yvalues, dtype=float),
            # Dose actually read for this cell and the limit it was held to, to check the cap.
            'dose_read': doseRead,
            'dose_cap': float(doseCap),
            # Which checkpoint settled the cell's fate, when, and with what damage in hand.
            'decision_kind': decision.get('kind'),
            'decision_checkpoint': decision.get('checkpoint'),
            'decision_time': float(decision.get('time', -1)),
            'decision_dsb': int(decision.get('dsb', -1)),
            'decision_misrepair': int(decision.get('misrepair', -1)),
            # What a colony needs, beyond simply not being dead: that the cell still divides, and
            # that it is not already carrying a misrejoin drawn as lethal, which would kill it at
            # its next mitosis, possibly after the last time point. -- HM
            'completed_mitoses': int(getattr(self.runManager, 'nCompletedMitoses', 0)),
            'lethal_misrepair_pending': int(getattr(self.runManager, 'nLethalMisrepair', 0)),
            # How the cell's misrejoins split by chromosome. Only exchanges between different
            # chromosomes can form a dicentric, so this is the quantity that can be put against
            # published cytogenetic yields; see docs/comparativa_chronorepair_medras_damaris.md. -- HM
            'misrepair_total': int(len(getattr(self.runManager, 'misrepairedlist', []))),
            'misrepair_interchromosome': int(getattr(self.runManager, 'nInterChromosomeMisrepair', 0)),
            'misrepair_unknownchromosome': int(getattr(self.runManager, 'nUnknownChromosomeMisrepair', 0)),
            # Of the total, how many came from an isolated rejoining failure (P3) instead of a wrong
            # pairing, and how many of those were drawn onto another chromosome. Both are 0 unless
            # p_fail_isolated is set. -- HM
            'misrepair_isolatedfailure': int(getattr(self.runManager, 'nIsolatedFailureMisrepair', 0)),
            'misrepair_isolatedfailure_interchromosome': int(getattr(self.runManager, 'nIsolatedFailureInterChromosome', 0)),
            # Declared repair failures reassigned by chromosome (reassignChromosomeOnFailure, only
            # 'foci_cycle' produces them). A SUBSET of misrepair_total, not an addition to it. -- HM
            'misrepair_declaredfailure': int(getattr(self.runManager, 'nDeclaredFailureMisrepair', 0)),
            'misrepair_declaredfailure_interchromosome': int(getattr(self.runManager, 'nDeclaredFailureInterChromosome', 0)),
            # Karyotype classification. None unless mitoticCatastropheMode is 'aberrations': the
            # reconstruction is only run when a verdict needs it. -- HM
            'aberration_scorings': self.runManager.nAberrationScorings,
            # Proposal C: how long the checkpoint actually held this cell, and how it ended.
            'held_time': self.runManager.totalHeldTime,
            'hold_episodes': self.runManager.nHoldEpisodes,
            'hold_releases': self.runManager.nHoldReleases,
            'died_of_hold': self.runManager.diedOfHold,
            'aberrations': (self.runManager.aberrationCounts.AsDict()
                            if getattr(self.runManager, 'aberrationCounts', None) is not None
                            else None),
        }

    def Run(self, nCells, rereadDamageForNewRuns=True, basepath=None, maxDose=-1, version='2.0', verbose=1, getVideo=False,
            doseratefunctionargsPerCell=None):
        """
        Run the simulation for multiple cells.

        In this custom version, if rereadDamageForNewRuns is True and basepath contains a cell-based structure,
        we will try to use different cell directories for each simulation to better represent cell variations.

        doseratefunctionargsPerCell: optional {cell index: dose rate function arguments} dict, to give
        each cell the dose rate matching its own delivered dose instead of the group mean.
        """
        defaultDoseRateArgs = self.doseratefunctionargs
        # Check if we can use multiple cells from the cell structure
        if rereadDamageForNewRuns and basepath is not None:
            # Get available cell directories
            if isinstance(basepath, list):
                cell_dirs = self._get_cell_dirs(basepath[0])
            else:
                cell_dirs = self._get_cell_dirs(basepath)
            
            # If we have multiple cell directories available, use them for simulation
            if len(cell_dirs) >= 1:
                # Determine how many cells we can simulate
                available_cells = min(len(cell_dirs), nCells)
                
                if available_cells < nCells:
                    print(f"Warning: Found {available_cells} cell directories, but {nCells} were requested.")
                    print(f"Will simulate {available_cells} cells with different damage data, and reuse some if needed.")
                
                # Initialize necessary properties for output storage
                self.nRuns = nCells  # Store nCells at the simulator level
                self.runManager.TotalRuns = nCells  # Set total runs for progress display
                self.runManager.runoutputDSB = output.AverageTimeCurveOverRuns()
                self.runManager.runoutputFoci = output.AverageTimeCurveOverRuns()
                self.runManager.runoutputMisrepairedDSB = output.AverageTimeCurveOverRuns()
                
                # Initially set plotflag to False - we'll only enable it for the last cell
                self.runManager.plotflag = False
                
                # Track how many cells we've simulated
                simulated_cells = 0
                
                # First simulate with actual cell directories
                for i in range(available_cells):
                    cell_idx = int(cell_dirs[i][4:])  # Extract number from cellX
                    simulated_cells += 1
                    if verbose > 0:
                        print(f"Running cell {simulated_cells}/{nCells} using damage from {cell_dirs[i]}")

                    # Read damage from specific cell directory
                    self._setDoseRateArgsForCell(cell_idx, doseratefunctionargsPerCell, defaultDoseRateArgs)
                    self.ReadDamage(basepath, maxDose, version, False, cell_idx)
                    
                    # Set runManager to simulate only 1 cell
                    self.runManager.nRuns = 1
                    self.runManager.currentrun = simulated_cells - 1
                    
                    # Only plot for the last cell (when we've reached nCells)
                    plot_this_cell = (simulated_cells == nCells)
                   # self.runManager.plotflag = plot_this_cell
                    
                    # Run for this cell - note the proper capitalization of 'Run'
                    self.runManager.Run(verbose=verbose, 
                                       outputnorm=True,
                                       getVideo=getVideo)
                    
                # If more cells needed than directories available, reread some cells
                for i in range(available_cells, nCells):
                    # Reuse cells in a cycling manner
                    cell_idx = int(cell_dirs[i % available_cells][4:])
                    simulated_cells += 1
                    if verbose > 0:
                        print(f"Running cell {simulated_cells}/{nCells} using reused damage from {cell_dirs[i % available_cells]}")

                    # Read damage from specific cell directory
                    self._setDoseRateArgsForCell(cell_idx, doseratefunctionargsPerCell, defaultDoseRateArgs)
                    self.ReadDamage(basepath, maxDose, version, False, cell_idx)
                    
                    # Set runManager to simulate only 1 cell
                    self.runManager.nRuns = 1
                    self.runManager.currentrun = simulated_cells - 1
                    
                    # Only plot for the last cell (when we've reached nCells)
                    plot_this_cell = (simulated_cells == nCells)
                    self.runManager.plotflag = plot_this_cell
                    
                    # Run for this cell - note the proper capitalization of 'Run'
                    self.runManager.Run(verbose=verbose,
                                       outputnorm=True,
                                       getVideo=getVideo)
                
                # Set the final output attributes so they can be accessed from the main script
                self.avgRemainingDSBOverTime = self.runManager.runoutputDSB
                self.avgRemainFociOverTime = self.runManager.runoutputFoci
                self.avgMisrepairedDSBOverTime = self.runManager.runoutputMisrepairedDSB
                self.celloutput = self.runManager.cellcultureoutput
                
                return
        
        # If we can't use the cell structure, fall back to the original behavior
        super().Run(nCells, rereadDamageForNewRuns, basepath, maxDose, version, verbose, getVideo)