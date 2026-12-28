#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on 11/6/22 3:15 PM

@author: alejandrobertolet
"""

import numpy as np
from copy import deepcopy, copy

from ChronoDNARepair.repair import tracking, output, processes
from ChronoDNARepair.induction.damage import DamageToDNA
from ChronoDNARepair.repair import aberrations as aberrationmodel

import random
import os

DAMAGED = 1
REPAIRED = 2
MISREPAIRED = 3

# Outputs
DSB = 0
MISREPDSB = 1
SSB = 2
BD = 3
SURVIVAL = 4
FOCI = 5

class Simulator:
    def __init__(self, timeOptions=[], cellmodel='standard', diffusionmodel='free', dsbmodel='standard', ssbmodel='standard', bdmodel='standard', nucleusMaxRadius=None,
                 irradiationTime=0, doseratefunction=None, doseratefunctionargs=None, cellparams=None, diffusionparams=None, dsbparams=None, ssbparams=None, bdparams=None,
                 p_lethal_aberration=0.1, p_apoptosis=0.1, time_to_G1S_checkpoint=10 * 3600, time_to_G2M_checkpoint=24 * 3600):
        self.messages = []
        self.irradiationTime = irradiationTime
        self.doseratefunction = doseratefunction
        self.doseratefunctionargs = doseratefunctionargs
        self.runManager = RunManager(timeOptions=timeOptions, cellmodel=cellmodel, diffusionmodel=diffusionmodel, cellParameters=cellparams,
                                     dsbrepairmodel=dsbmodel, ssbrepairmodel=ssbmodel, bdrepairmodel=bdmodel, nucleusMaxRadius=nucleusMaxRadius,
                                     messages=self.messages, diffusionParameters=diffusionparams, dsbrepairParameters=dsbparams, ssbrepairParameters=ssbparams,
                                     bdrepairParameters=bdparams, p_lethal_aberration=p_lethal_aberration, p_apoptosis=p_apoptosis, time_to_G1S_checkpoint=time_to_G1S_checkpoint,
                                     time_to_G2M_checkpoint=time_to_G2M_checkpoint)

    def Run(self, nRuns, rereadDamageForNewRuns=True, basepath=None, maxDose=-1, version='2.0', plot=True, outputnorm=True, verbose=0, getVideo=False):
        self.nRuns = nRuns
        self.runManager.nRuns = nRuns
        self.runManager.maxDose = maxDose
        self.runManager.plotflag = False
        if plot:
            self.runManager.plotflag = True
        if not rereadDamageForNewRuns:
            self.runManager.Run(verbose=verbose, outputnorm=outputnorm, getVideo=getVideo)
        else:
            self.runManager.TotalRuns = self.nRuns
            self.runManager.plotflag = False
            for i in range(self.nRuns):
                self.runManager.nRuns = 1
                if i == self.nRuns - 1 and plot:
                    self.runManager.plotflag = True
                if i == 0:
                    self.runManager.Run(verbose=verbose, outputnorm=outputnorm, getVideo=getVideo)
                else:
                    self.ReadDamage(basepath, maxDose, version)
                    self.runManager.Run(verbose=verbose, outputnorm=outputnorm, getVideo=getVideo)
        self.avgRemainingDSBOverTime = self.runManager.runoutputDSB
        self.avgRemainFociOverTime = self.runManager.runoutputFoci
        self.avgMisrepairedDSBOverTime = self.runManager.runoutputMisrepairedDSB
        self.celloutput = self.runManager.cellcultureoutput

    def _get_numbered_dirs(self, path):
        """Get all numbered directories regardless of prefix"""
        numbered_dirs = []
        try:
            for d in os.listdir(path):
                full_path = os.path.join(path, d)
                if os.path.isdir(full_path):
                    # Extract number from directory name using last digits
                    number = ''.join(filter(str.isdigit, d))
                    if number:  # Only add if there are digits in the name
                        numbered_dirs.append((int(number), d))
        except OSError:
            print(f"Error accessing directory: {path}")
            return []
        
        # Sort by the numeric value
        numbered_dirs.sort(key=lambda x: x[0])
        return [d[1] for d in numbered_dirs]  # Return only directory names

    def ReadDamage(self, basepath, maxDose=2.0, version='2.0', recalculatePerEachTrack=False):
        damage = DamageToDNA(messages=self.messages)
        npaths = 1
        if type(basepath) == list:
            npaths = len(basepath)
            if type(maxDose) is not list or len(maxDose) != npaths:
                print('Doses have to match the number of radiations. The same dose will be used for all')
                if type(maxDose) is not list:
                    maxDose = [maxDose] * npaths
                else:
                    maxDose = [maxDose[0]] * npaths
        else:
            basepath = [basepath]
            maxDose = [maxDose]
        totalaccumulateddose = 0
        for ib, bpath in enumerate(basepath):
            # Section to get what directories actually contains both dose and SDD. Disregard others!
            listOfAvailableDirs = []
            for dir_name in self._get_numbered_dirs(bpath):
                newpath = os.path.join(bpath, dir_name) 
                files = os.listdir(newpath)
                if 'DNADamage_sdd.txt' in files and 'DNADamage.phsp' in files:
                    if os.path.getsize(os.path.join(newpath, 'DNADamage_sdd.txt')) > 0:  # only those with actual data
                        listOfAvailableDirs.append(dir_name)
        
            if not listOfAvailableDirs:
                raise ValueError(f"No valid damage files found in directory {bpath}")

            accumulatedose = 0  # Initialize before the loop
            neworder = random.sample(listOfAvailableDirs, len(listOfAvailableDirs))
            for i, e in enumerate(neworder):
                accumulatedose = damage.accumulateDose - totalaccumulateddose
                if accumulatedose > maxDose[ib]:
                    break
                time = self._getTimeForDose(accumulatedose)
                if 0 < self.irradiationTime < time:
                    time = 1e20
                path = os.path.join(bpath, e)
                damage.readSDDAndDose(os.path.join(path, ''), version=version, particleTime=time, lesionTime=time)
            totalaccumulateddose += accumulatedose
        
        damage.populateDamages(getVideo=False, stopAtDose=-1, stopAtTime=0, recalculatePerEachTrack=recalculatePerEachTrack)
        self.runManager.damage = damage

    def LoadDamageFromMGM(self, listOfDamageSites):
        self.runManager.mgmFlag = True
        self.runManager.mgmDamage = listOfDamageSites
        self.runManager.damage = None

    def _getTimeForDose(self, d):
        if d == 0:
            return 0
        if self.irradiationTime == 0:
            return 0
        if self.doseratefunction is None:
            return 0
        if self.doseratefunction == 'uniform':
            return d / self.doseratefunctionargs[0]
        if self.doseratefunction == 'linear':
            return (-self.doseratefunction[0] + np.sqrt(self.doseratefunction[0] ** 2 + 4 * self.doseratefunction[1] * d)) / (2 * self.doseratefunction[1])
        if self.doseratefunction == 'exponential':
            constant = np.log(2) / self.doseratefunctionargs[1]
            initialdoserate = self.doseratefunctionargs[0]
            return -1/constant * np.log(1-constant*d/initialdoserate)

    def GetSurvivalFraction(self):
        return self.runManager.GetSurvivalFraction()

class RunManager:
    def __init__(self, timeOptions = [], cellmodel='standard', diffusionmodel='free', dsbrepairmodel='standard', ssbrepairmodel='standard',
                 bdrepairmodel='standard', nucleusMaxRadius = None, outputs=None, messages=[],
                 cellParameters=None, diffusionParameters=None, dsbrepairParameters=None, ssbrepairParameters=None, bdrepairParameters=None,
                 p_lethal_aberration=0.1, p_apoptosis=0.1, time_to_G1S_checkpoint=10 * 3600, time_to_G2M_checkpoint=24 * 3600):
        self.messages = messages
        self.maxDose = -1
        self._diffusionactivated = False
        self._dsbrepactivated = False
        self._ssbrepactivated = False
        self._bdrepactivated = False
        self._cellActivated = False
        self.trackid = 0
        self.mgmFlag = False
        self.mgmDamage = None
        self.p_lethal_aberration = p_lethal_aberration
        self.p_apoptosis = p_apoptosis
        self.time_to_G1S_checkpoint = time_to_G1S_checkpoint
        self.time_to_G2M_checkpoint = time_to_G2M_checkpoint
        if cellmodel is not None:
            if cellmodel.lower() != 'none':
                self.CellActivated = True
                self.cell = processes.CellEvolution(cellmodel, cellParameters)
        if diffusionmodel is not None:
            if diffusionmodel.lower() != 'none':
                self.DiffusionActivated = True
                self.diffusionModel = processes.Diffusion(diffusionmodel, diffusionParameters)
        if dsbrepairmodel is not None:
            if dsbrepairmodel.lower() != 'none':
                self.DSBRepairActivated = True
                self.dsbRepairModel = processes.DSBRepair(dsbrepairmodel, dsbrepairParameters)
        if ssbrepairmodel is not None:
            if ssbrepairmodel.lower() != 'none':
                self.SSBRepairActivated = True
                self.ssbRepairModel = processes.SSBRepair(ssbrepairmodel, ssbrepairParameters)
        if bdrepairmodel is not None:
            if bdrepairmodel.lower() != 'none':
                self.BDRepairActivated = True
                self.bdRepairModel = processes.BDRepair(bdrepairmodel, bdrepairParameters)
        if len(timeOptions) > 3:
            self.clock = Clock(timeOptions[0], timeOptions[1], timeOptions[2], timeOptions[3])
        else:
            self.clock = Clock(timeOptions[0], timeOptions[1], timeOptions[2])
        self.nucleusMaxRadius = nucleusMaxRadius
        # Own copy of the output list. DoDSBRepair removes FOCI from it when the repair model does
        # not produce foci; with a shared default list that removal leaked into every RunManager
        # built afterwards in the same process, so the first simulator behaved differently from
        # the rest. -- HM
        if outputs is None:
            self.outputs = [DSB, FOCI, MISREPDSB, SSB, BD, SURVIVAL]
        else:
            self.outputs = list(outputs)
        self.runoutputDSB = output.AverageTimeCurveOverRuns()
        self.runoutputFoci = output.AverageTimeCurveOverRuns()
        self.runoutputMisrepairedDSB = output.AverageTimeCurveOverRuns()
        self.cellcultureoutput = output.CellCulture(cellmodel)
        self.outputsurvival = []
        self.plotflag = True
        self.currentrun = 0
        # Defined here as well as per run, so any driver that reaches the checkpoint without going
        # through Run() still finds it. -- HM
        self.nLethalMisrepair = 0
        self.damageHistory = []
        self.nCompletedMitoses = 0
        self.nLethalAberrations = 0
        self._aberrationsJudged = {'multicentrics': 0, 'rings': 0, 'excessFragments': 0}
        self.totalHeldTime = 0.0
        self.nHoldEpisodes = 0
        self.nHoldReleases = 0
        self.diedOfHold = False
        self._wasHeld = False
        # How many times the karyotype was actually scored. With scoring at the exit from M a cell
        # that never reaches M is never scored, and so survives by default: this makes that visible
        # instead of letting it inflate the survival silently. -- HM
        self.nAberrationScorings = 0
        # How the misrejoins split by chromosome. Only an exchange between DIFFERENT chromosomes can
        # form a dicentric, which is what published cytogenetic yields count, so the two cases are
        # kept apart. Purely additive: nothing branches on these, so a run is bit-identical with and
        # without them. -- HM
        self.nInterChromosomeMisrepair = 0
        self.nUnknownChromosomeMisrepair = 0
        # Misrejoins that came from an isolated rejoining failure (P3) rather than from a wrong
        # pairing, and how many of those landed on another chromosome. Kept apart from the two
        # counters above because the two mechanisms are not interchangeable: see
        # _DrawIsolatedRejoiningFailure. -- HM
        self.nIsolatedFailureMisrepair = 0
        self.nIsolatedFailureInterChromosome = 0
        # Declared repair failures (the `misrepaired` matrix of 'foci_cycle') whose two ends come
        # from the same DSB, and how many of those were reassigned to another chromosome. Only
        # populated when reassignChromosomeOnFailure is on. -- HM
        self.nDeclaredFailureMisrepair = 0
        self.nDeclaredFailureInterChromosome = 0
        # Karyotype classification ('aberrations' mode). _aberrationCache keys on how much has
        # happened, so the reconstruction is redone only when the junction set has actually
        # changed, not at every one of the ~300 steps. -- HM
        self.aberrationCounts = None
        self._aberrationCache = None

    def InitializeNewRun(self):
        self.betracks = []
        self.ssbdamages = []
        self.bdamages = []
        self.foci = []
        if self.CellActivated:
            self.cell.Initialize()
            self.celloutput = output.CellOutput()

    def InitializeNewTracks(self, dam):
        if not self.mgmFlag:
            for iCh in dam.DSBMap:
                for iBp in dam.DSBMap[iCh]:
                    for iCo in dam.DSBMap[iCh][iBp]:
                        if dam.DSBMap[iCh][iBp][iCo].type > 0:
                            pos = dam.DSBMap[iCh][iBp][iCo].position
                            time = dam.DSBMap[iCh][iBp][iCo].particletime
                            if time <= self.clock.CurrentTime and time > self.clock.CurrentTime - self.clock.ElapsedTimeStep:
                                newBeStep = tracking.BeStep(pos, time, complexity=dam.DSBMap[iCh][iBp][iCo].complexity)
                                # Sample heterochromain vs euchromatin
                                if self.CellActivated:
                                    p = self.cell.GetCurrentProportionOfHeterochromatin()
                                    if np.random.rand() < p:
                                        newBeStep.IsHeterochromatin = True
                                newBeTrack = tracking.BeTrack(self.trackid, dam.DSBMap[iCh][iBp][iCo].dsbID)
                                newBeTrack.ChromosomeID = iCh
                                newBeTrack.BasePairID = iBp
                                newBeTrack.StrandID = iCo
                                # Which cut this end belongs to. DSBid alone does NOT identify one:
                                # the damage map is rebuilt as the protracted exposure accumulates
                                # and its counter restarts, so over a run the same (chromosome,
                                # DSBid) is reused -- measured on one cell, groups of up to 14 ends.
                                # Adding the admission time makes it unique: 2 ends in every one of
                                # 159 groups, in that same cell. Purely additive, nothing reads it
                                # unless the aberration classification does. -- HM
                                newBeTrack.CutId = (time, iCh, dam.DSBMap[iCh][iBp][iCo].dsbID)
                                newBeTrack.AddNewStep(newBeStep)
                                self.betracks.append(newBeTrack)
                                self.trackid += 1
            for iCh in dam.SSBMap:
                for iBp in dam.SSBMap[iCh]:
                    for iCo in dam.SSBMap[iCh][iBp]:
                        if dam.SSBMap[iCh][iBp][iCo].type > 0:
                            pos = dam.SSBMap[iCh][iBp][iCo].position
                            time = dam.SSBMap[iCh][iBp][iCo].particletime
                            if time <= self.clock.CurrentTime and time > self.clock.CurrentTime - self.clock.ElapsedTimeStep:
                                newSSBDamage = tracking.DamageTrack(self.trackid)
                                newSSBDamage.Time = time
                                newSSBDamage.Position = pos
                                newSSBDamage.ChromosomeID = iCh
                                newSSBDamage.BasePairID = iBp
                                newSSBDamage.StrandID = iCo
                                newSSBDamage.Complexity = dam.SSBMap[iCh][iBp][iCo].complexity
                                self.ssbdamages.append(newSSBDamage)
                                self.trackid += 1
            for iCh in dam.BDMap:
                for iBp in dam.BDMap[iCh]:
                    for iCo in dam.BDMap[iCh][iBp]:
                        if dam.BDMap[iCh][iBp][iCo].type > 0:
                            pos = dam.BDMap[iCh][iBp][iCo].position
                            time = dam.BDMap[iCh][iBp][iCo].particletime
                            if time <= self.clock.CurrentTime and time > self.clock.CurrentTime - self.clock.ElapsedTimeStep:
                                newBDDamage = tracking.DamageTrack(self.trackid)
                                newBDDamage.Time = time
                                newBDDamage.Position = pos
                                newBDDamage.ChromosomeID = iCh
                                newBDDamage.BasePairID = iBp
                                newBDDamage.StrandID = iCo
                                newBDDamage.Complexity = dam.BDMap[iCh][iBp][iCo].complexity
                                self.bdamages.append(newBDDamage)
                                self.trackid += 1
        else:
            if self.clock.CurrentTime == self.clock.InitialTime:
                for i in range(len(self.mgmDamage)):
                    # First break end. Move it randomly in a 3 nm radius
                    position = self.mgmDamage[i][0] + np.random.normal(0, 3, 3) * 1e-3
                    complexity = self.mgmDamage[i][1]
                    time = 0.0
                    newBeStep = tracking.BeStep(position, time, complexity=complexity)
                    # Sample heterochromain vs euchromatin
                    if self.CellActivated:
                        p = self.cell.GetCurrentProportionOfHeterochromatin()
                        if np.random.rand() < p:
                            newBeStep.IsHeterochromatin = True
                    newBeTrack = tracking.BeTrack(self.trackid, i)
                    newBeTrack.ChromosomeID = np.random.randint(0, 46)
                    newBeTrack.BasePairID = i
                    newBeTrack.StrandID = 1
                    newBeTrack.AddNewStep(newBeStep)
                    self.betracks.append(newBeTrack)
                    self.trackid += 1
                    # Second break end. Move it randomly in a 3 nm radius
                    position = self.mgmDamage[i][0] + np.random.normal(0, 3, 3) * 1e-3
                    complexity = self.mgmDamage[i][1]
                    time = 0.0
                    newBeStep = tracking.BeStep(position, time, complexity=complexity)
                    newBeTrack = tracking.BeTrack(self.trackid, i)
                    newBeTrack.ChromosomeID = np.random.randint(0, 46)
                    newBeTrack.BasePairID = i
                    newBeTrack.StrandID = 0
                    newBeTrack.AddNewStep(newBeStep)
                    self.betracks.append(newBeTrack)
                    self.trackid += 1

    def Run(self, verbose=0, outputnorm=True, getVideo=False):
        if not self.mgmFlag:
            self.originaldamage = deepcopy(self.damage)
        for i in range(self.nRuns):
            self.InitializeNewRun()
            self.InitializeNewTracks(self.damage)
            self.CountCurrentDSB()
            if getVideo:
                self._storeImages()
            self.repairedList = []
            self.misrepairedlist = []
            self.chromosomeAberrations = []
            # How many of those misrejoins were drawn as lethal, in 'per_misrejoin' mode. -- HM
            self.nLethalMisrepair = 0
            # How they split by chromosome; see the comment in __init__. -- HM
            self.nInterChromosomeMisrepair = 0
            self.nUnknownChromosomeMisrepair = 0
            self.nIsolatedFailureMisrepair = 0
            self.nIsolatedFailureInterChromosome = 0
            self.nDeclaredFailureMisrepair = 0
            self.nDeclaredFailureInterChromosome = 0
            self.aberrationCounts = None
            self._aberrationCache = None
            # (time, numDSB) for the checkpoint integration window. -- HM
            self.damageHistory = []
            # Divisions the cell actually completed, i.e. M -> G1 transitions. -- HM
            self.nCompletedMitoses = 0
            self.nAberrationScorings = 0
            self.nLethalAberrations = 0
            self._aberrationsJudged = {'multicentrics': 0, 'rings': 0, 'excessFragments': 0}
            self.totalHeldTime = 0.0
            self.nHoldEpisodes = 0
            self.nHoldReleases = 0
            self.diedOfHold = False
            self._wasHeld = False
            self.currentrun += 1
            self.messages.append('Cell ' + str(self.currentrun) + ' of ' + str(self.TotalRuns) + '...')
            if verbose > 0:
                print(self.messages[-1])
            if DSB in self.outputs:
                self.outDSB = output.TimeCurveForSingleRun('Remaining DSB')
                self.misrepDSB = output.TimeCurveForSingleRun('Misrepaired DSB')
                self.DSBEvolution()
            if FOCI in self.outputs:
                self.outFoci = output.TimeCurveForSingleRun('Foci')
                self.FociEvolution()
            while self.clock.CurrentTime != self.clock.FinalTime:
                if verbose > 1:
                    if not self.mgmFlag:
                        print("Time " + str(round(self.clock.CurrentTime/3600,2)) + " h - Dose: " + str(round(self.damage.cumulativeDose, 2)) + " Gy. Number of DSB: " + str(self.damage.numDSB))
                    else:
                        print("Time " + str(round(self.clock.CurrentTime/3600,2)) + " h. Number of DSB: " + str(self.numDSB))
                self.clock.AdvanceTimeStep()
                self.DoOneStep()
                if not self.mgmFlag:
                    self.InitializeNewTracks(self.damage)
                if getVideo:
                    self._storeImages()
            if DSB in self.outputs:
                self.runoutputDSB.AddTimeCurveForSingleRun(self.outDSB)
                self.runoutputMisrepairedDSB.AddTimeCurveForSingleRun(self.misrepDSB)
                #self.outDSB.Plot()
                #self.outDSB.WriteCSV()
            if SURVIVAL in self.outputs:
                if not self.CellActivated:
                    self.outputsurvival.append(self.DetermineCellFateForRun())
                else:
                    self.outputsurvival.append(self.cell.Surviving)
                if self.outputsurvival[-1] == 0:
                    print('Cell died')
                else:
                    print('Cell survived')
            if FOCI in self.outputs:
                self.runoutputFoci.AddTimeCurveForSingleRun(self.outFoci)
            self.messages.append('Repaired: ' + str(len(self.repairedList)) + ' - Misrepaired: ' + str(len(self.misrepairedlist)))
            if verbose > 0:
                print(self.messages[-1])
            self.clock.Reset()
            self.resetDamage()
        if DSB in self.outputs:
            self.runoutputDSB.DoStatistics(outputnorm)
            self.runoutputMisrepairedDSB.DoStatistics(False)
            if self.plotflag:
                self.runoutputDSB.Plot()
                self.runoutputDSB.WriteCSV()
                self.runoutputMisrepairedDSB.Plot()
                self.runoutputMisrepairedDSB.WriteCSV()
        if FOCI in self.outputs:
            self.runoutputFoci.DoStatistics(outputnorm)
            if self.plotflag:
                self.runoutputFoci.Plot()
                self.runoutputFoci.WriteCSV()
        if SURVIVAL in self.outputs and self.CellActivated:
            self.AddCellOutput()

    def DetermineCellFateForRun(self):
        # Get number of misrepaired DSB
        numMisrepDSB = int(self.misrepDSB.yvalues[-1])
        # Check if cell is dead
        for i in range(numMisrepDSB):
            if np.random.rand() < self.p_lethal_aberration:
                return 0
        # Get number of unresolved DSB at the checkpoints
        numDSBcheckpoint1 = int(self.outDSB.GetValueForTimePoint(self.time_to_G1S_checkpoint))
        for i in range(numDSBcheckpoint1):
            if np.random.rand() < self.p_apoptosis:
                return 0
        numDSBcheckpoint2 = int(self.outDSB.GetValueForTimePoint(self.time_to_G2M_checkpoint))
        for i in range(numDSBcheckpoint2):
            if np.random.rand() < self.p_apoptosis:
                return 0
        # The cell survived!
        return 1

    def GetSurvivalFraction(self):
        return np.sum(self.outputsurvival)/len(self.outputsurvival)

    def resetDamage(self):
        if not self.mgmFlag:
            self.damage = deepcopy(self.originaldamage)

    def DoOneStep(self):
        if self.DiffusionActivated:
            self.DoDiffusion()
        if self.DSBRepairActivated:
            self.DoDSBRepair()
        if self.SSBRepairActivated:
            self.DoSSBRepair()
        if self.BDRepairActivated:
            self.DoBDRepair()
        if self.CellActivated:
            self.DoCellCycle()
        self.UpdateDamageMaps()
        self._RecordDamageHistory()
        if DSB in self.outputs:
            self.DSBEvolution()
        if FOCI in self.outputs:
            self.FociEvolution()

    def DoDiffusion(self):
        for i, t in enumerate(self.betracks):
            newpos = self.diffusionModel.Diffuse(t, self.clock.ElapsedTimeStep)
            while self._checkPosWithinNucleus(newpos) is False:
                newpos = self.diffusionModel.Diffuse(t, self.clock.ElapsedTimeStep)
            newstep = tracking.BeStep(newpos, self.clock.CurrentTime, complexity=self.betracks[i].GetLastStep().Complexity)
            newstep.Status = self.betracks[i].GetLastStep().Status
            self.betracks[i].AddNewStep(newstep)

    def DoDSBRepair(self):
        if self.CellActivated:
            repair, self.foci, fociformed, misrepaired = self.dsbRepairModel.Repair(self.betracks, self.clock.PreviousTime, self.clock.ElapsedTimeStep, self.foci, self.cell.Stage, self.cell.OxygenConcentration)
        else:
            repair, self.foci, fociformed, misrepaired = self.dsbRepairModel.Repair(self.betracks, self.clock.PreviousTime, self.clock.ElapsedTimeStep, self.foci)
        if self.foci is None:
            try: self.outputs.remove(FOCI)
            except: pass
        for i in range(repair.shape[0]):
            for j in range(i+1, repair.shape[1]):
                if fociformed is not None and fociformed[i, j]:
                    self.betracks[i].IsFixed = True
                    self.betracks[j].IsFixed = True
                if repair[i, j] and misrepaired is None:
                    if self._SameCut(self.betracks[i], self.betracks[j]):
                        self.betracks[i].GetLastStep().Status = REPAIRED
                        self.betracks[j].GetLastStep().Status = REPAIRED
                        if self._DrawIsolatedRejoiningFailure(self.betracks[i], self.betracks[j]):
                            continue
                        self.repairedList.append([self.betracks[i], self.betracks[j]])
                    else:
                        self.betracks[i].GetLastStep().Status = MISREPAIRED
                        self.betracks[j].GetLastStep().Status = MISREPAIRED
                        self._RegisterMisrepair(self.betracks[i], self.betracks[j])
                elif repair[i, j] and misrepaired is not None and misrepaired[i, j]:
                    self.betracks[i].GetLastStep().Status = MISREPAIRED
                    self.betracks[j].GetLastStep().Status = MISREPAIRED
                    if (self._SameCut(self.betracks[i], self.betracks[j])
                            and getattr(self.dsbRepairModel.model,
                                        'reassignChromosomeOnFailure', False)):
                        self._RegisterDeclaredFailure(self.betracks[i], self.betracks[j])
                    else:
                        self._RegisterMisrepair(self.betracks[i], self.betracks[j])
                    if not self._SameCut(self.betracks[i], self.betracks[j]):
                        self.chromosomeAberrations.append([self.betracks[i], self.betracks[j]])
                elif repair[i, j] and misrepaired is not None and not misrepaired[i, j]:
                    self.betracks[i].GetLastStep().Status = REPAIRED
                    self.betracks[j].GetLastStep().Status = REPAIRED
                    if self._SameCut(self.betracks[i], self.betracks[j]):
                        if self._DrawIsolatedRejoiningFailure(self.betracks[i], self.betracks[j]):
                            continue
                    self.repairedList.append([self.betracks[i], self.betracks[j]])

    def _DrawIsolatedRejoiningFailure(self, betrackA, betrackB):
        """Draw whether a CORRECTLY rejoined junction fails anyway, MEDRAS-style (P3). -- HM

        Called only for pairs whose two ends come from the same DSB, i.e. the rejoinings this model
        considers successful. With probability p_fail_isolated the junction is reclassified as a
        misrejoin, and the relocation of the ends is represented by drawing, with probability
        interChromRateOnFailure, that the new site lies on a different chromosome. The ends
        themselves are not moved: their genomic coordinates are not used downstream, only their
        chromosome identity is, and that is what the draw supplies.

        Returns True when the junction failed, so the caller does not also record it as repaired.

        Three properties worth keeping in mind when reading the output:

        - It changes NO repair kinetics. UpdateDamageMaps clears the damage map for both REPAIRED
          and MISREPAIRED ends, so the DSB count falls exactly as before; what changes is the
          misrejoin tally and hence the lethality.
        - Nothing is drawn when p_fail_isolated is 0, so the default leaves the random stream
          untouched and every earlier result reproduces bit for bit.
        - One failure event counts as ONE misrejoin here, whereas a binary exchange is normally
          recorded twice, once per reciprocal junction. The two mechanisms therefore carry a factor
          2 of difference in lethality weight per aberration, and the dicentric yield has to be
          estimated per mechanism. That is why they are counted separately below instead of being
          folded into nInterChromosomeMisrepair.
        """
        pFail = getattr(self.dsbRepairModel.model, 'p_fail_isolated', 0.0)
        if pFail <= 0:
            return False
        if np.random.random() >= pFail:
            return False
        betrackA.GetLastStep().Status = MISREPAIRED
        betrackB.GetLastStep().Status = MISREPAIRED
        interChrom = np.random.random() < getattr(self.dsbRepairModel.model,
                                                  'interChromRateOnFailure', 0.1348)
        self.nIsolatedFailureMisrepair += 1
        if interChrom:
            self.nIsolatedFailureInterChromosome += 1
        self._RelocateFailedEnd(betrackB, interChrom)
        self._RegisterMisrepair(betrackA, betrackB, classifyByChromosome=False)
        return True

    def _ShouldHold(self, fate):
        """Proposal C: whether the cell must wait at this boundary instead of crossing it. -- HM

        An outright death verdict is applied as before and is never held: holding exists to give
        repair a chance, and necrosis or apoptosis at the threshold is not waiting for anything.
        """
        model = self.cell.model
        if not getattr(model, 'checkpointHolds', False):
            return False
        if self.cell.Stage not in (1, 3):
            return False
        if fate == 'Apoptosis' or fate == 'Necrosis':
            return False
        if fate == 'Stalled':
            # The arrest verdict already says 'this cell should not proceed'. Honouring it is the
            # whole of 'arrest_threshold', and it introduces no new threshold.
            return True
        if getattr(model, 'holdPredicate', 'arrest_threshold') == 'lethality_consistent':
            # Only at G2/M, and this follows from what the predicate means rather than being a
            # patch: the criterion it is consistent with, the karyotype, is read at mitosis, so G2/M
            # is the gate that must not be crossed with open breaks. Letting it hold at G1/S as well
            # would override the p53-defective configuration of this line, where the G1/S checkpoint
            # is deliberately put out of reach (see docs/modelo_destino_celular.md section 3.4) --
            # measured before this restriction: cells held at G1/S and died of the G1/S tolerance,
            # which is arrest by the back door in a line chosen for not having it. At G1/S the hold
            # stays governed by the arrest threshold, which in that configuration never fires. -- HM
            if self.cell.Stage != 3:
                return False
            return self._OpenDamageWouldBePunished()
        return False

    def _OpenDamageWouldBePunished(self):
        """Whether the lethality criterion in force punishes damage that waiting could still clear.

        Only the aberration criterion does, and only when it counts residual breaks: there one open
        break end costs a chromosome arm. The misrejoin-count modes punish junctions already formed,
        which waiting does not undo, so this returns False and the predicate degenerates to the
        arrest threshold.

        The test uses the integrated count over the checkpoint's own window rather than the
        instantaneous one, which IS the hysteresis the hold needs: the DSB count oscillates step to
        step while dose is still being delivered, and without it the cell would enter and leave the
        hold on alternate steps. Reuses _IntegratedDSB rather than adding a release threshold. -- HM
        """
        model = self.cell.model
        if getattr(model, 'mitoticCatastropheMode', '') != 'aberrations':
            return False
        if not getattr(model, 'includeResidualBreaks', True):
            return False
        window = getattr(model, 'checkpointIntegrationWindowG2M' if self.cell.Stage == 3
                         else 'checkpointIntegrationWindowG1S', 0.0)
        return self._IntegratedDSB(window, self.numDSB) > 0

    def _ApplyHoldTerminalVerdict(self):
        """The tolerance ran out: the held cell commits. -- HM"""
        verdict = getattr(self.cell.model, 'holdTerminalVerdict', 'Apoptosis')
        self.cell.Held = False
        self.cell.HeldSince = None
        self.diedOfHold = True
        if verdict == 'Senescence':
            # Leaves the cell ALIVE. It shows up in the clonogenic fraction through the division
            # count, not in the survival.
            self.celloutput.Senescence = True
            self.celloutput.TimeOfSenescence = self.clock.CurrentTime
            return
        self.cell.Surviving = False
        if verdict == 'Necrosis':
            self.cell.Necrosis = True
            self.cell.TimeOfDeath = self.clock.CurrentTime + self.cell.SampleTimeToNecrosis()
        else:
            self.cell.Apoptosis = True
            self.cell.TimeOfDeath = self.clock.CurrentTime + self.cell.SampleTimeToApoptosis()
        self.celloutput.CauseOfDeath = verdict

    def _ScoreKaryotype(self):
        """How many aberrations this cell carries that cost it its reproductive capacity. -- HM

        With the three per-class probabilities at 1 this is just the aberration count, computed with
        no random number at all, which is the original rule and keeps the stream untouched.

        Below 1, each aberration is judged ONCE over the cell's life, not once per mitosis. The
        bookkeeping is a high-water mark per class: a scoring draws only for aberrations in excess of
        those already judged. Re-drawing every mitosis would make lethality depend on how often the
        cell divides, which is exactly the defect that 'per_mitosis' has and that 'per_misrejoin' was
        introduced to avoid; and a count that falls (a residual break finally rejoined) must not hand
        out fresh chances to die either. An aberration already judged lethal stays lethal.
        """
        self.nAberrationScorings += 1
        counts = self.ClassifyAberrations()
        model = self.cell.model
        pByClass = (('multicentrics', getattr(model, 'pLethalMulticentric', 1.0)),
                    ('rings', getattr(model, 'pLethalRing', 1.0)),
                    ('excessFragments', getattr(model, 'pLethalAcentric', 1.0)))
        if all(p >= 1.0 for _, p in pByClass):
            return counts.totalAberrations
        for name, p in pByClass:
            n = int(getattr(counts, name))
            new = n - self._aberrationsJudged[name]
            if new > 0:
                self._aberrationsJudged[name] = n
                if p > 0.0:
                    self.nLethalAberrations += int(np.sum(np.random.rand(new) < p))
        return self.nLethalAberrations

    def _SameCut(self, betrackA, betrackB):
        """Whether two break ends are the two ends of one DSB. -- HM

        This decides whether a junction is a correct rejoin or a misrejoin, so getting it wrong
        miscounts the quantity the lethality is built on.

        It used to compare DSBid, and that OVER-MATCHES. The damage map is rebuilt as dose
        accumulates during a protracted exposure and its counter restarts, so the same
        (chromosome, DSBid) comes back: measured on one cell, groups of 2, 4, 6 and 14 break ends
        sharing an identifier, and 2 of 154 'correct' pairs joining ends admitted at different
        times, i.e. the ends of two genuinely different DSB.

        CutId = (admission time, chromosome, DSBid) does identify a cut: exactly two ends in all 159
        groups of that cell. DSBid remains the fallback for the mgmDamage path, which builds no cut
        identity at all and where nothing better is available.

        This was fixed outright rather than offered as an option: the old test is a defect, not a
        modelling choice, so the package should not keep it reachable. It does change results, and
        the measured effect is recorded in CLAUDE.md.
        """
        cutA = getattr(betrackA, 'CutId', None)
        cutB = getattr(betrackB, 'CutId', None)
        if cutA is not None and cutB is not None:
            return cutA == cutB
        return betrackA.DSBid == betrackB.DSBid

    def _AberrationModeActive(self):
        """Whether the karyotype has to be reconstructed at all. -- HM

        Gates the extra random draws of _RelocateFailedEnd, so that with any other mode the random
        stream is exactly what it was before this code existed.
        """
        cell = getattr(self, 'cell', None)
        if cell is None:
            return False
        return getattr(cell.model, 'mitoticCatastropheMode', '') == 'aberrations'

    def _RelocateFailedEnd(self, betrack, interChromosome):
        """Give a failed junction's end the new locus the mechanism implies. -- HM

        A rejoining failure does not leave the ends where they were: MEDRAS relocates them
        (repairFailureLocation, misrepaircalculator.py:144), which is the step that turns a failure
        into an exchange rather than a simple break. Only the chromosome of the new site matters for
        the misrejoin counters, and that has already been drawn by the caller; what the karyotype
        reconstruction needs in addition is a POSITION, because whether the result is a dicentric or
        a translocation depends on which side of the centromere the ends fall.

        The position is drawn uniformly along the destination chromosome. That is an invention, and
        it is only made when the aberration mode is active, so no other configuration pays for it in
        the random stream. The end keeps its own identity; the new locus is stored beside it, and
        aberrations.EndFromTrack prefers it when present.

        Note what this implies topologically, and it is MEDRAS's implication too: the destination
        chromosome acquires a cut, one side of which is joined to the relocated end and the other
        side of which is left free. ClassifyAberrations emits that free end.
        """
        if not self._AberrationModeActive():
            return
        sizes = getattr(getattr(self, 'damage', None), 'Chromosomesizes', None)
        if sizes is None:
            return
        nChromosomes = len(sizes) - 1
        origin = getattr(betrack, 'ChromosomeID', None)
        if interChromosome and nChromosomes > 1:
            destination = int(np.random.randint(1, nChromosomes + 1))
            while destination == origin:
                destination = int(np.random.randint(1, nChromosomes + 1))
        else:
            destination = origin
        betrack.RelocatedChromosomeID = destination
        betrack.RelocatedBasePairID = float(np.random.random() * sizes[destination] * 1e6)
        betrack.RelocatedCutId = ('reloc', self.trackid, betrack.TrackID)
        self.trackid += 1

    def ClassifyAberrations(self):
        """Reassemble this cell's chromosomes and count the scoreable aberrations. -- HM

        Junctions are every pair the run has joined, correct rejoins included, because a correct
        rejoin restores the chromosome and so has to be present for the reconstruction to come out
        whole. Free ends are the break ends still unrejoined, which leave the chromosome in pieces:
        a cell entering mitosis with an open DSB loses the acentric piece.

        Cached on how much has happened, so that evaluating the checkpoint at every step costs one
        comparison rather than a reconstruction.
        """
        sizes = getattr(getattr(self, 'damage', None), 'Chromosomesizes', None)
        if sizes is None:
            return aberrationmodel.AberrationCounts()
        free = [b for b in self.betracks if b.GetLastStep().Status == DAMAGED]
        key = (len(self.repairedList), len(self.misrepairedlist), len(free), len(self.betracks))
        if self._aberrationCache == key and self.aberrationCounts is not None:
            return self.aberrationCounts
        karyotype = aberrationmodel.Karyotype(
            sizes, centromerePosition=getattr(self.cell.model, 'centromerePosition', 0.5))
        junctions = []
        virtualFreeEnds = []
        for pair in list(self.repairedList) + list(self.misrepairedlist):
            endA = aberrationmodel.EndFromTrack(pair[0])
            endB = aberrationmodel.EndFromTrack(pair[1])
            junctions.append((endA, endB))
            # A relocated end sits at a fresh cut on the destination chromosome, whose other side is
            # nobody's end. Without it the reconstruction would join a chromosome to the middle of an
            # intact one and silently lose a fragment.
            for track, end in ((pair[0], endA), (pair[1], endB)):
                if getattr(track, 'RelocatedChromosomeID', None) is not None:
                    virtualFreeEnds.append(aberrationmodel.BreakEnd(
                        end.chromosome, end.position, 1 - end.side, end.cutId))
        if getattr(self.cell.model, 'includeResidualBreaks', True):
            freeEnds = [aberrationmodel.EndFromTrack(b) for b in free] + virtualFreeEnds
        else:
            # The virtual ends stay: they are part of a junction's topology, not residual damage.
            freeEnds = list(virtualFreeEnds)
        self.aberrationCounts = aberrationmodel.Classify(
            karyotype, junctions, freeEnds,
            largeFragmentSizeMbp=getattr(self.cell.model, 'largeFragmentSizeMbp', 3.0))
        self._aberrationCache = key
        return self.aberrationCounts

    def _RegisterDeclaredFailure(self, betrackA, betrackB):
        """Reassign the chromosome of a failure the repair model declared itself. -- HM

        Called only when reassignChromosomeOnFailure is on, and only for a pair that the model
        flagged through its `misrepaired` matrix while both ends came from the same DSB. Of the
        three DSB models only 'foci_cycle' produces that matrix.

        Why those events need this. RepairThroughCycle draws failure per focus with
        pMisrepair * complexity/2, without consulting which ends formed the focus, so the typical
        event is the CORRECT pair flagged as failed - 61 of 68 instrumented events share a DSBid.
        Both ends then sit on the same chromosome by construction, and _RegisterMisrepair's
        comparison labelled every one of them intra-chromosomal: measured f = 0.000 exactly, 0 of
        1336 misrejoins over 800 cells. That zero was an artefact of the bookkeeping, not a
        prediction. A rejoining failure relocates the ends, and the new site may lie on another
        chromosome; MEDRAS puts that at interChromRateOnFailure = 13.48%
        (repairFailureLocation, misrepaircalculator.py:144), and this draws the same.

        What it deliberately does not do: it adds no misrejoin (the event was already counted), it
        does not touch lethality (already decided by the same count), and it changes no kinetics
        (the ends are already MISREPAIRED and UpdateDamageMaps clears them either way). The only
        systematic effect is which column the event is counted in. The draw does advance the random
        stream, so a run with the option on is not bit-identical to one without; any movement in
        survival is stream noise, not mechanism.

        Counted apart from nInterChromosomeMisrepair for the same reason P3's events are: one
        failure is ONE junction, whereas a binary exchange appears twice, once per reciprocal
        junction, so the two carry different weights in a dicentric estimate.
        """
        interChrom = np.random.random() < getattr(self.dsbRepairModel.model,
                                                  'interChromRateOnFailure', 0.1348)
        self.nDeclaredFailureMisrepair += 1
        if interChrom:
            self.nDeclaredFailureInterChromosome += 1
        self._RelocateFailedEnd(betrackB, interChrom)
        self._RegisterMisrepair(betrackA, betrackB, classifyByChromosome=False)

    def _RegisterMisrepair(self, betrackA, betrackB, classifyByChromosome=True):
        """Record one misrejoin and, in 'per_misrejoin' mode, draw once whether it is lethal.

        Drawing here instead of at the checkpoint is what makes the verdict idempotent: a cell that
        passes through mitosis several times is no longer judged afresh each time. In the default
        'per_mitosis' mode nothing is drawn here, so the random stream is untouched. -- HM
        """
        self.misrepairedlist.append([betrackA, betrackB])
        # Classify the misrejoin by chromosome, before anything else, so the count is kept whatever
        # the cell model is. Published dicentric yields count exchanges between different
        # chromosomes, and this model otherwise calls every union of ends from different DSB a
        # misrejoin without looking at where they came from.
        #
        # DamageTrack.ChromosomeID has no default, so reading it on a track that never had one
        # raises AttributeError; getattr with a default turns that into None. A driver that never
        # assigns it would otherwise make every misrejoin look intra-chromosomal, which is the kind
        # of silent miscount this package has been bitten by before, so those pairs are counted
        # apart instead. -- HM
        #
        # classifyByChromosome is False for a rejoining failure, drawn (P3, _DrawIsolatedRejoining-
        # Failure) or declared by the model (_RegisterDeclaredFailure): both ends come from
        # the same DSB and so from the same chromosome, but the mechanism relocates them, and the
        # chromosome of the new site has already been drawn by the caller, which keeps its own
        # counters. Comparing the two ends here would label every one of those events
        # intra-chromosomal. -- HM
        if classifyByChromosome:
            chrA = getattr(betrackA, 'ChromosomeID', None)
            chrB = getattr(betrackB, 'ChromosomeID', None)
            if chrA is None or chrB is None:
                self.nUnknownChromosomeMisrepair += 1
            elif chrA != chrB:
                self.nInterChromosomeMisrepair += 1
        # getattr: with cellmodel 'none' there is no self.cell at all, and an older pars dict has no
        # mitoticCatastropheMode. Both must keep working.
        cell = getattr(self, 'cell', None)
        if cell is None:
            return
        if getattr(cell.model, 'mitoticCatastropheMode', 'per_mitosis') != 'per_misrejoin':
            return
        if np.random.random() < cell.model.p_lethal_misrepair:
            self.nLethalMisrepair += 1

    def DoSSBRepair(self):
        for i in range(len(self.ssbdamages)):
            if self.ssbdamages[i].Status == DAMAGED:
                if self.ssbRepairModel.Repair(self.ssbdamages[i], self.clock.ElapsedTimeStep):
                    self.ssbdamages[i].Status = REPAIRED

    def DoBDRepair(self):
        for i in range(len(self.bdamages)):
            if self.bdamages[i].Status == DAMAGED:
                if self.bdRepairModel.Repair(self.clock.ElapsedTimeStep):
                    self.bdamages[i].Status = REPAIRED

    def DoCellCycle(self):
        if self.cell.Surviving:
            stage = self.cell.Stage
            fate = self.EvaluateCheckpoint()
            hold = self._ShouldHold(fate)
            if fate == 'Stalled':
                inCheckpoint = self.cell.EvolveOverCycle(self.clock.CurrentTime, True, hold=hold)
            elif fate == 'Apoptosis' or fate == 'Necrosis' or fate == 'MitoticCatastrophe':
                inCheckpoint = self.cell.EvolveOverCycle(self.clock.CurrentTime, True, hold=hold)
            else:
                inCheckpoint = self.cell.EvolveOverCycle(self.clock.CurrentTime, False, hold=hold)
            # Proposal C bookkeeping, and the tolerance. -- HM
            if self.cell.Held:
                if not self._wasHeld:
                    self.nHoldEpisodes += 1
                self.totalHeldTime += self.clock.ElapsedTimeStep
                maxHold = (self.cell.model.maxHoldTimeG2M if self.cell.Stage == 3
                           else self.cell.model.maxHoldTimeG1S)
                if self.clock.CurrentTime - self.cell.HeldSince >= maxHold:
                    self._ApplyHoldTerminalVerdict()
            elif self._wasHeld:
                self.nHoldReleases += 1
            self._wasHeld = self.cell.Held
            # if in checkpoint, fate can be definite
            if inCheckpoint:
                if fate == 'Apoptosis':
                    self.cell.Surviving = False
                    self.cell.Apoptosis = True
                    self.cell.TimeOfDeath = self.clock.CurrentTime + self.cell.SampleTimeToApoptosis()
                    self.celloutput.CauseOfDeath = 'Apoptosis'
                elif fate == 'Necrosis':
                    self.cell.Surviving = False
                    self.cell.Necrosis = True
                    self.cell.TimeOfDeath = self.clock.CurrentTime + self.cell.SampleTimeToNecrosis()
                    self.celloutput.CauseOfDeath = 'Necrosis'
                elif fate == 'MitoticCatastrophe':
                    self.cell.Surviving = False
                    self.cell.MitoticCatastrophe = True
                    self.cell.TimeOfDeath = self.clock.CurrentTime + self.cell.SampleTimeToMitoticCatastrophe()
                    self.celloutput.CauseOfDeath = 'MitoticCatastrophe'
                elif fate == 'Stalled':
                    self.celloutput.Senescence = True
                    self.celloutput.TimeOfSenescence = self.clock.CurrentTime
                elif fate == 'Continue':
                    if self.cell.Stage == 1:
                        self.celloutput.MadeCheckpointG1S = True
                    elif self.cell.Stage == 3:
                        self.celloutput.MadeCheckpointG2M = True

            newstage = self.cell.Stage
            # Leaving M for G1 is one division completed. Counted because a cell that is merely
            # alive has not shown it can still proliferate, which is what a colony needs. -- HM
            if stage == 4 and newstage == 1:
                self.nCompletedMitoses += 1
                # Score the karyotype on leaving M, if that is where this configuration scores it.
                # The aberration has to be read when the acentric fragment is actually lost, which is
                # at anaphase, not at the gate hours earlier. -- HM
                if (getattr(self.cell.model, 'mitoticCatastropheMode', '') == 'aberrations'
                        and getattr(self.cell.model, 'aberrationScoringPoint',
                                    'g2m_gate') == 'mitosis_exit'
                        and self._ScoreKaryotype() > 0):
                    self.cell.Surviving = False
                    self.cell.MitoticCatastrophe = True
                    self.cell.TimeOfDeath = (self.clock.CurrentTime
                                             + self.cell.SampleTimeToMitoticCatastrophe())
                    self.celloutput.CauseOfDeath = 'MitoticCatastrophe'
            if stage != newstage:
                print('Cell stage: ' + str(stage) + ' -> ' + str(newstage) + ' at time ' + str(self.clock.CurrentTime/3600) + ' hours')
                # Update heterochromatin status
                for i in range(len(self.betracks)):
                    # Sample heterochromain vs euchromatin
                    if self.CellActivated:
                        p = self.cell.GetCurrentProportionOfHeterochromatin()
                        if np.random.rand() < p:
                            self.betracks[i].GetLastStep().IsHeterochromatin = True

    def _RecordDamageHistory(self):
        """Append (time, numDSB) and drop what has fallen out of the longest integration window.

        Recorded every step, whatever the stage, so the window is never broken by a passage through
        S or M. Costs nothing when the windows are 0: the list is then kept one entry long. -- HM
        """
        n = self.numDSB if self.mgmFlag else self.damage.numDSB
        self.damageHistory.append((self.clock.CurrentTime, n))
        cell = getattr(self, 'cell', None)
        if cell is None:
            window = 0.0
        else:
            window = max(getattr(cell.model, 'checkpointIntegrationWindowG1S', 0.0),
                         getattr(cell.model, 'checkpointIntegrationWindowG2M', 0.0))
        cutoff = self.clock.CurrentTime - window
        # Keep one entry before the cutoff: it is the value that held at the start of the window.
        keep = 0
        for i, (t, _d) in enumerate(self.damageHistory):
            if t < cutoff:
                keep = i
            else:
                break
        if keep > 0:
            del self.damageHistory[:keep]

    def _IntegratedDSB(self, window, instantaneous):
        """Time-weighted mean of the DSB count over [now-window, now].

        Entry i, recorded at t_i, is the count that held from t_i until the next entry, so each is
        weighted by the length of its own interval clipped to the window. With window 0, or with no
        history yet, the instantaneous count is returned unchanged, which is what makes a window of
        0 reproduce the previous behaviour exactly. -- HM
        """
        if window <= 0 or not self.damageHistory:
            return instantaneous
        now = self.clock.CurrentTime
        start = now - window
        pts = self.damageHistory
        acc = 0.0
        wsum = 0.0
        for i, (t, d) in enumerate(pts):
            tEnd = pts[i + 1][0] if i + 1 < len(pts) else now
            a = max(t, start)
            b = min(tEnd, now)
            if b > a:
                acc += d * (b - a)
                wsum += (b - a)
        if wsum <= 0:
            return instantaneous
        return acc / wsum

    def EvaluateCheckpoint(self):
        # Check the remaining damage and assign probabilities to stall the cell cycle
        self.CountCurrentDSB()
        if self.cell.Stage == 1:
            dsb = self._IntegratedDSB(getattr(self.cell.model, 'checkpointIntegrationWindowG1S', 0.0),
                                      self.numDSB)
            self.numDSBAtCheckpoint = dsb
            return self.cell.CheckpointG1S(dsb)
        if self.cell.Stage == 3:
            dsb = self._IntegratedDSB(getattr(self.cell.model, 'checkpointIntegrationWindowG2M', 0.0),
                                      self.numDSB)
            self.numDSBAtCheckpoint = dsb
            lethalAberrations = None
            if getattr(self.cell.model, 'mitoticCatastropheMode', '') == 'aberrations':
                if getattr(self.cell.model, 'aberrationScoringPoint', 'g2m_gate') == 'mitosis_exit':
                    # Scored after the division instead, in DoCellCycle. Zero here so that the
                    # checkpoint returns 'Continue' on this account; the DSB thresholds above are
                    # untouched and still decide at the gate. -- HM
                    lethalAberrations = 0
                else:
                    lethalAberrations = self._ScoreKaryotype()
            return self.cell.CheckpointG2M(dsb, len(self.misrepairedlist), len(self.chromosomeAberrations),
                                           self.nLethalMisrepair, lethalAberrations)

    def CountCurrentDSB(self):
        self.numDSB = self.damage.numDSB
        # for be in self.betracks:
        #     if be.GetLastStep().Status == DAMAGED:
        #         self.numDSB += 0.5
        # self.numDSB = int(self.numDSB)

    def UpdateDamageMaps(self):
        if not self.mgmFlag:
            for be in self.betracks:
                if be.GetLastStep().Status == REPAIRED or be.GetLastStep().Status == MISREPAIRED:
                    iCh = be.ChromosomeID
                    iBp = be.BasePairID
                    iCo = be.StrandID + 1
                    self.damage.damageMap[iCh][iBp][iCo].type = 0
            for ssb in self.ssbdamages:
                if ssb.Status == REPAIRED:
                    iCh = ssb.ChromosomeID
                    iBp = ssb.BasePairID
                    iCo = ssb.StrandID + 1
                    self.damage.damageMap[iCh][iBp][iCo].type = 0
            for bd in self.bdamages:
                if bd.Status == REPAIRED:
                    iCh = bd.ChromosomeID
                    iBp = bd.BasePairID
                    iCo = bd.StrandID
                    if iCo == 2:
                        iCo = 4
                    self.damage.damageMap[iCh][iBp][iCo].type = 0
            self.damage.recomputeDamagesFromReadSites(stopAtTime=self.clock.CurrentTime, stopAtDose=self.maxDose)

    def DSBEvolution(self):
        self.CountCurrentDSB()
        self.outDSB.AddTimePoint(self.clock.CurrentTime, self.numDSB)
        self.misrepDSB.AddTimePoint(self.clock.CurrentTime, len(self.misrepairedlist))

    def FociEvolution(self):
        unresolvedFoci = 0
        for f in self.foci:
            if f.status != 'Resolved' and f.status != 'Notformed':
                unresolvedFoci += 1
        self.outFoci.AddTimePoint(self.clock.CurrentTime, unresolvedFoci)

    def AddCellOutput(self):
        self.celloutput.Surviving = self.cell.Surviving
        self.celloutput.DoseExposure = self.damage.cumulativeDose
        self.celloutput.TimeOfDeath = getattr(self.cell, 'TimeOfDeath', -1)
        self.cellcultureoutput.AddCell(self.celloutput)

    def _storeImages(self):
        # Get the root temp directory location
        repo_root = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../..'))
        temp_dir = os.path.join(repo_root, 'temp')
        folder_path = os.path.join(temp_dir, 'images2D')
        if not os.path.exists(folder_path):
            os.makedirs(folder_path)
        folder_path_3D = os.path.join(temp_dir, 'images3D')
        if not os.path.exists(folder_path_3D):
            os.makedirs(folder_path_3D)
        time = str(np.round(self.clock.CurrentTime / 3600, 2))
        name = os.path.join(folder_path, '2D_' + str(self.currentrun) + '_' + time + '.png')
        name_3D = os.path.join(folder_path_3D, '3D_' + str(self.currentrun) + '_' + time + '.png')
        self.damage.produce2DImages(saveFile=name, onlyz=True, title= time + ' hours - Dose: ' + str(np.round(self.damage.cumulativeDose, 2)) + ' Gy - DSB: ' + str(self.numDSB))
        self.damage.produce3DImage(show=False, saveFile=name_3D, title= time + ' hours - Dose: ' + str(np.round(self.damage.cumulativeDose, 2)) + ' Gy - DSB: ' + str(self.numDSB))

    def _checkPosWithinNucleus(self, pos):
        if self.nucleusMaxRadius is None:
            return True
        else:
            pos = np.array(pos)
            if np.sqrt(np.sum(np.power(pos, 2))) > self.nucleusMaxRadius:
                return False
            # Used to fall through returning None, which only works because the single caller
            # tests `is False`. Any `if _checkPosWithinNucleus(p):` would have been always false. -- HM
            return True

    @property
    def CellActivated(self):
        if self._cellActivated is False:
            return self._cellActivated
        else:
            return True
    @CellActivated.setter
    def CellActivated(self, b):
        self._cellActivated = b


    @property
    def DiffusionActivated(self):
        if self._diffusionactivated is False:
            return self._diffusionactivated
        else:
            return True
    @DiffusionActivated.setter
    def DiffusionActivated(self, b):
        self._diffusionactivated = b

    @property
    def DSBRepairActivated(self):
        if self._dsbrepactivated is False:
            return self._dsbrepactivated
        else:
            return True
    @DSBRepairActivated.setter
    def DSBRepairActivated(self, b):
        self._dsbrepactivated = b

    @property
    def SSBRepairActivated(self):
        if self._ssbrepactivated is False:
            return self._ssbrepactivated
        else:
            return True
    @SSBRepairActivated.setter
    def SSBRepairActivated(self, b):
        self._ssbrepactivated = b

    @property
    def BDRepairActivated(self):
        if self._bdrepactivated is False:
            return self._bdrepactivated
        else:
            return True
    @BDRepairActivated.setter
    def BDRepairActivated(self, b):
        self._bdrepactivated = b

    @property
    def TotalRuns(self):
        try:
            return self._totalruns
        except:
            return self.nRuns
    @TotalRuns.setter
    def TotalRuns(self, t):
        self._totalruns = t


class Clock:
    def __init__(self, initialTime, finalTime, nSteps, listOfTimePoints = None):
        self.CurrentIndex = 0
        if listOfTimePoints is None:
            self.timepoints = np.linspace(initialTime, finalTime, nSteps)
        else:
            self.timepoints = listOfTimePoints
        self._validateTimePoints()

    def _validateTimePoints(self):
        """Reject a time grid that would silently corrupt the simulation, and check the invariant
        the lesion-admission window depends on.

        Two different things are checked here, and they are worth different amounts:

        1. The grid itself must be at least two finite, strictly increasing points. A duplicated or
           out-of-order point yields a zero or negative time step, which makes every repair
           probability `1 - exp(-rate * dt)` zero or negative and the diffusion step a NaN, with no
           error anywhere. This is the check that can actually catch a bad input.
        2. The admission windows `(CurrentTime - ElapsedTimeStep, CurrentTime]` must tile the axis
           with no gap and no overlap. For ElapsedTimeStep this is close to a tautology, so it
           catches no input: it is a regression guard. InitializeNewTracks admits a lesion exactly
           once because of this property, and using CurrentTimeStep there instead - the interval
           ahead rather than the one just closed - breaks it wherever the grid changes resolution:
           a coarsening grid admits lesions twice and a refining one never admits them at all.
        -- HM
        """
        tp = np.asarray(self.timepoints, dtype=float)
        if tp.size < 2:
            raise ValueError(f"Clock needs at least 2 time points, got {tp.size}. With custom time "
                             f"points, pass the list as the 4th element of timeOptions.")
        if not np.all(np.isfinite(tp)):
            raise ValueError("Clock time points must all be finite.")
        diffs = np.diff(tp)
        if np.any(diffs <= 0):
            i = int(np.argmin(diffs))
            raise ValueError(f"Clock time points must be strictly increasing: point {i} is {tp[i]} "
                             f"and point {i+1} is {tp[i+1]}. A non-increasing grid gives a zero or "
                             f"negative time step, which silently zeroes every repair probability.")
        savedIndex = self.CurrentIndex
        try:
            for i in range(1, tp.size):
                self.CurrentIndex = i
                if abs((self.CurrentTime - self.ElapsedTimeStep) - tp[i - 1]) > 1e-6:
                    raise AssertionError(
                        f"Lesion-admission windows no longer tile the time axis at index {i}: the "
                        f"window of the step ending at {tp[i]} s opens at "
                        f"{self.CurrentTime - self.ElapsedTimeStep} s instead of {tp[i-1]} s. "
                        f"Lesions would be admitted twice or not at all. Check ElapsedTimeStep.")
        finally:
            self.CurrentIndex = savedIndex

    def AdvanceTimeStep(self):
        self.CurrentIndex = self._currentindex + 1

    def Reset(self):
        self.CurrentIndex = 0

    @property
    def CurrentIndex(self):
        return self._currentindex
    @CurrentIndex.setter
    def CurrentIndex(self, i):
        self._currentindex = i

    @property
    def CurrentTime(self):
        return self.timepoints[self.CurrentIndex]

    @property
    def CurrentTimeStep(self):
        """Length of the interval that STARTS at the current time point (the one ahead)."""
        if self.CurrentIndex < len(self.timepoints) - 1:
            return self.timepoints[self.CurrentIndex + 1] - self.timepoints[self.CurrentIndex]
        else:
            return self.timepoints[-1] - self.timepoints[-2]

    @property
    def ElapsedTimeStep(self):
        """Length of the interval that just ENDED at the current time point.

        This is the time the processes of a step have actually had to act, and it is what the
        repair, diffusion and damage-repair steps use. It differs from CurrentTimeStep only where
        a custom list of time points changes resolution: with the 1 h / 3 h / 12 h schedule of the
        I-125 script, CurrentTimeStep hands the step at 48 h the 3 h interval that is still to come
        instead of the 1 h just elapsed, and likewise at 120 h. -- HM
        """
        if self.CurrentIndex <= 0:
            return self.timepoints[1] - self.timepoints[0]
        return self.timepoints[self.CurrentIndex] - self.timepoints[self.CurrentIndex - 1]

    @property
    def PreviousTime(self):
        return self.timepoints[self.CurrentIndex - 1]

    @property
    def InitialTime(self):
        return self.timepoints[0]

    @property
    def FinalTime(self):
        return self.timepoints[-1]

