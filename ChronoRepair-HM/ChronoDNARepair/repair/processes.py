#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on 11/6/22 3:00 PM

@author: alejandrobertolet
"""
import warnings

import numpy as np
import scipy.stats as stats
from ChronoDNARepair.repair.models import DiffusionModel, DSBRepairModel, SSBRepairModel, BDRepairModel, CellModel
from ChronoDNARepair.repair.tracking import *

DAMAGED = 1
REPAIRED = 2
MISREPAIRED = 3

# Mechanisms
HR = 1
NHEJ = 2
MMEJ = 3

# Cell cycle stages
G0 = 0
G1 = 1
S = 2
G2 = 3
M = 4

class CellEvolution:
    def __init__(self, model='standard', pars=None):
        if model == 'standard':
            self.model = CellModel('standard', pars)
            self.Initialize()

    def Initialize(self):
        self.Stage = self.model.initialStage
        self.nextTransitionScheduledAt = self.SampleTimeForNextTransition()
        self.Stalled = False
        # Proposal C. Held is True while the cell is waiting at a stage boundary whose transition
        # has already fallen due; HeldSince is when the wait began. -- HM
        self.Held = False
        self.HeldSince = None
        self.Apoptotic = False
        self.Necrotic = False
        self.MitoticCatastrophe = False
        self.Surviving = True
        self.OxygenConcentration = self.model.oxygen_concentration

    def GetCurrentProportionOfHeterochromatin(self):
        if self.Stage == 0:
            return self.model.propHeterochromatin_G1
        if self.Stage == 1:
            return self.model.propHeterochromatin_G1
        if self.Stage == 2:
            return self.model.propHeterochromatin_S
        if self.Stage == 3:
            return self.model.propHeterochromatin_G2
        if self.Stage == 4:
            return self.model.propHeterochromatin_M

    def SampleTimeForNextTransition(self):
        if self.Stage == 1:
            dist = TimeDistribution('exp', [self.model.mu_G1, self.model.unit_G1])
            return dist.SampleTime()
        if self.Stage == 2:
            dist = TimeDistribution('exp', [self.model.mu_S, self.model.unit_S])
            return dist.SampleTime()
        if self.Stage == 3:
            dist = TimeDistribution('exp', [self.model.mu_G2, self.model.unit_G2])
            return dist.SampleTime()
        if self.Stage == 4:
            dist = TimeDistribution('exp', [self.model.mu_M, self.model.unit_M])
            return dist.SampleTime()
        else:
            return np.inf

    def EvolveOverCycle(self, currenttime, stalled, hold=False):
        """Advance the cycle one step. The return value is what DoCellCycle reads as 'inCheckpoint':
        it is 1, and only then is a fate applied, when the cell is BOTH held (stalled, i.e. the
        checkpoint returned a death or arrest verdict) AND due to leave its current stage. So the
        fate of the cell is decided by the damage present at the single instant when the stage
        transition falls due; verdicts drawn at any other step are discarded. -- HM

        `hold` is proposal C: with it the cell waits at the boundary instead of crossing it. The
        transition is NOT rescheduled while it waits, so it stays due and the cell is re-examined
        every step until the damage clears (release) or the tolerance runs out (DoCellCycle applies
        the terminal verdict). Returns 0 while held, because nothing is settled yet. The default
        False leaves this method exactly as it was. -- HM
        """
        self.Stalled = stalled
        if currenttime < self.nextTransitionScheduledAt:
            return 0
        if hold:
            if not self.Held:
                self.Held = True
                self.HeldSince = currenttime
            return 0
        if self.Held:
            # Released: the damage cleared. Fall through and let the cell cross the boundary.
            self.Held = False
            self.HeldSince = None
        if self.Stalled:
            self.Stage = 0
            return 1
        else:
            if self.Stage == 4:
                self.Stage = 1
            else:
                self.Stage = self.Stage + 1
            self.nextTransitionScheduledAt = max(self.nextTransitionScheduledAt, currenttime) + self.SampleTimeForNextTransition()
            # Was an implicit None. Explicit 0: a normal stage advance is not a checkpoint. -- HM
            return 0

    def CheckpointG1S(self, remainingdsb):
        if remainingdsb > self.model.damageThresholdForNecrosisAtG1S:
            return 'Necrosis'
        elif remainingdsb > self.model.damageThresholdForApoptosisAtG1S:
            return 'Apoptosis'
        elif remainingdsb > self.model.damageThresholdForArrestAtG1S:
            return 'Stalled'
        else:
            return 'Continue'

    def CheckpointG2M(self, remainingdsb, misrepaired, chromosomeAberrations, lethalMisrepair=None,
                      lethalAberrations=None):
        """The G2/M checkpoint.

        lethalMisrepair is how many of the cell's misrejoins have already been drawn as lethal. It
        is read only when the model is in 'per_misrejoin' mode, and is optional so that every
        existing caller keeps working unchanged. -- HM

        lethalAberrations is how many scoreable aberrations the cell's reassembled karyotype carries
        (multicentrics + rings + excess acentric fragments). Read only in 'aberrations' mode, and
        optional for the same reason. -- HM
        """
        if chromosomeAberrations > 0:
            return 'Apoptosis'
        if remainingdsb > self.model.damageThresholdForNecrosisAtG2M:
            return 'Necrosis'
        elif remainingdsb > self.model.damageThresholdForApoptosisAtG2M:
            return 'Apoptosis'
        elif remainingdsb > self.model.damageThresholdForArrestAtG2M:
            return 'Stalled'
        # --- Probabilistic Mitotic Catastrophe --- HM
        # Every misrejoined DSB is independently lethal with probability q, so p = 1-(1-q)^M. This
        # is exactly 0 with no misrepair and rises monotonically with the number of misrejoins, and
        # q is the only parameter. What the mode changes is WHEN that draw is made; see
        # CellModel.mitoticCatastropheMode.
        if self.model.mitoticCatastropheMode == 'per_misrejoin':
            # The draw already happened, once per misrejoin, as each one formed. Here the verdict is
            # deterministic, so re-evaluating it cannot add lethality.
            if lethalMisrepair is None:
                raise ValueError(
                    "mitoticCatastropheMode is 'per_misrejoin' but CheckpointG2M was called without "
                    "lethalMisrepair, so the per-misrejoin draws are not being tracked. Either pass "
                    "the number of misrejoins drawn as lethal, or use mode 'per_mitosis'.")
            return 'MitoticCatastrophe' if lethalMisrepair > 0 else 'Continue'
        if self.model.mitoticCatastropheMode == 'aberrations':
            # No draw at all: the karyotype either carries a lethal rearrangement or it does not.
            # The verdict keeps the label 'MitoticCatastrophe' so that the output machinery and the
            # cause strings stay unchanged, and because the label already named a mechanism rather
            # than a modality of death: an aberrant mitosis that goes on to die some other way.
            if lethalAberrations is None:
                raise ValueError(
                    "mitoticCatastropheMode is 'aberrations' but CheckpointG2M was called without "
                    "lethalAberrations, so the karyotype is not being classified. Either pass the "
                    "number of scoreable aberrations, or use mode 'per_mitosis'.")
            return 'MitoticCatastrophe' if lethalAberrations > 0 else 'Continue'
        q = self.model.p_lethal_misrepair
        p_mc = 1.0 - (1.0 - q) ** misrepaired
        if np.random.random() < p_mc:
            return 'MitoticCatastrophe'
        else:
            return 'Continue'

    def SampleTimeToNecrosis(self):
        dist = TimeDistribution('exp', [self.model.mu_necrosis, self.model.unit_necrosis])
        return dist.SampleTime()

    def SampleTimeToApoptosis(self):
        dist = TimeDistribution('exp', [self.model.mu_apoptosis, self.model.unit_apoptosis])
        return dist.SampleTime()

    def SampleTimeToMitoticCatastrophe(self):
        dist = TimeDistribution('exp', [self.model.mu_mitoticCatastrophe, self.model.unit_mitoticCatastrophe])
        return dist.SampleTime()

    @property
    def Stage(self):
        return self._stage
    @Stage.setter
    def Stage(self, s):
        if s == 'G0' or s == 0:
            self._stage = 0
        if s == 'G1' or s == 1:
            self._stage = 1
        if s == 'S' or s == 2:
            self._stage = 2
        if s == 'G2' or s == 3:
            self._stage = 3
        if s == 'M' or s == 4:
            self._stage = 4

    @property
    def TimeOfDeath(self):
        return self._timeOfDeath
    @TimeOfDeath.setter
    def TimeOfDeath(self, t):
        self._timeOfDeath = t

    @property
    def DoseExposure(self):
        return self._doseExposure
    @DoseExposure.setter
    def DoseExposure(self, d):
        self._doseExposure = d

class Diffusion:
    """Mobility of the break ends.

    Two models, and **neither is sub-diffusive**. Both apply the same Brownian step,
    sqrt(D*dt) per axis with D constant, so the mean squared displacement grows linearly with
    time (MSD ~ t), not as MSD ~ t^alpha with alpha < 1. The only difference between them is
    whether an end that is already bound in a repair complex still wanders:

    - 'free': every end takes the step, bound or not.
    - 'free_fixedends': an end with IsFixed set stays exactly where it is; the rest take the
      step. This is the one that used to be called 'subdiffusion'.

    The old name promised a model that was never here, which is why it was changed. Real
    sub-diffusion -- a continuous-time random walk with waiting times, as DaMaRiS implements --
    would be a third model, not a rename of this one. 'subdiffusion' is still accepted as a
    deprecated alias so that existing scripts keep working, and it maps to 'free_fixedends'.
    See docs/comparativa_chronorepair_medras_damaris.md (P1). -- HM
    """
    # The canonical name first, the deprecated alias second. -- HM
    FIXED_ENDS = 'free_fixedends'
    DEPRECATED_ALIASES = {'subdiffusion': FIXED_ENDS}

    def __init__(self, model='free', pars=None):
        model = self.CanonicalModelName(model)
        if model == 'free':
            self.ActivateFreeDiffusion(pars)
        elif model == self.FIXED_ENDS:
            self.ActivateDiffusionWithFixedEnds(pars)
        else:
            # Used to fall through leaving self.model unset, so the failure surfaced much later
            # as an AttributeError inside Diffuse, on a different line and a different step. -- HM
            raise ValueError(f"Unknown diffusion model '{model}'. Valid: 'free', "
                             f"'{self.FIXED_ENDS}' (alias 'subdiffusion').")

    @classmethod
    def CanonicalModelName(cls, model):
        """Map a deprecated model name onto the current one, warning once per call site. -- HM"""
        if model in cls.DEPRECATED_ALIASES:
            new = cls.DEPRECATED_ALIASES[model]
            warnings.warn(f"Diffusion model '{model}' has been renamed to '{new}', because it is "
                          f"not sub-diffusive: it applies the same Brownian step as 'free' and "
                          f"only freezes ends that are already fixed in a repair complex. The old "
                          f"name still works and selects the same model.",
                          DeprecationWarning, stacklevel=3)
            return new
        return model

    def ActivateFreeDiffusion(self, pars):
        self.model = DiffusionModel('free', pars)

    def ActivateDiffusionWithFixedEnds(self, pars):
        self.model = DiffusionModel(self.FIXED_ENDS, pars)

    # Kept so that a caller reaching for the old method name still gets the model it asked
    # for, rather than an AttributeError. -- HM
    def ActivateSubdiffusion(self, pars):
        self.CanonicalModelName('subdiffusion')
        self.ActivateDiffusionWithFixedEnds(pars)

    def Diffuse(self, track, timestep):
        pos = np.array(track.GetLastStep().Position)
        if self.model.Model == 'free':
            Ns = np.random.normal(0, 1, 3)
            return pos + Ns * np.sqrt(self.model.diffusionCoefficient * timestep)
        elif self.model.Model == self.FIXED_ENDS:
            if track.IsFixed:
                return pos
            else:
                pos = np.array(track.GetLastStep().Position)
                Ns = np.random.normal(0, 1, 3)
                return pos + Ns * np.sqrt(self.model.diffusionCoefficient * timestep)
        else:
            return pos

class TrackPairProcess:
    def __init__(self):
        pass

    @property
    def InteractionRadius(self):
        return self._intradius
    @InteractionRadius.setter
    def InteractionRadius(self, r):
        self._intradius = r

    def _getDistance(self, betrack1, betrack2):
        pos1 = betrack1.GetLastStep().Position
        pos2 = betrack2.GetLastStep().Position
        return np.sqrt(np.power(pos1[0] - pos2[0], 2) + np.power(pos1[1] - pos2[1], 2) + np.power(pos1[2] - pos2[2], 2))

class DSBRepair(TrackPairProcess):
    def __init__(self, model='standard', pars=None):
        if model == 'standard':
            self.ActivateDSBRepairStandard(pars)
        elif model == 'foci_nocycle':
            self.ActivateDSBRepairFoci(pars)
        elif model == 'foci_cycle':
            self.ActivateDSBRepairFociCycle(pars)

    def ActivateDSBRepairStandard(self, pars=None):
        self.model = DSBRepairModel('standard', pars)
        self.InteractionRadius = 1e8

    def ActivateDSBRepairFoci(self, pars=None):
        self.model = DSBRepairModel('foci_nocycle', pars)
        self.InteractionRadius = 1e8

    def ActivateDSBRepairFociCycle(self, pars=None):
        self.model = DSBRepairModel('foci_cycle', pars)
        self.InteractionRadius = 1e8

    def Repair(self, tracklist, currenttime, timestep, foci=None, currentcyclestage=None, oxygenperc=1.0):
        if self.model.Model == 'foci_cycle':
            return self.RepairThroughCycle(tracklist, currenttime, timestep, foci, currentcyclestage, oxygenperc)
        if self.model.Model == 'foci_nocycle':
            return self.RepairThroughFoci(tracklist, currenttime, timestep, foci)
        if self.model.Model == 'standard':
            return self.RepairStandard(tracklist, timestep)

    def RepairThroughCycle(self, tracklist, currenttime, timestep, focilist, currentcyclestage, oxygenperc=1.0):
        ntracks = len(tracklist)
        fociformmatrix = np.zeros([ntracks, ntracks])
        repairmechanisms = np.zeros([ntracks, ntracks])
        for i in range(ntracks):
            for j in range(i + 1, ntracks):
                if not tracklist[i].IsFixed and not tracklist[j].IsFixed:
                    # Pick the repair mechanism
                    mechanism = self.GetRepairMechanism(tracklist[i], tracklist[j], currentcyclestage)
                    if mechanism != 0:
                        fociformmatrix[i, j] = self.GetFociFormationProbability(tracklist[i], tracklist[j])
                        repairmechanisms[i, j] = mechanism
                else:
                    fociformmatrix[i, j] = 0.0
        rs = np.random.random([ntracks, ntracks])
        rs[fociformmatrix == 0.0] = 1.0
        fociformed = rs <= fociformmatrix
        # Avoid multiple uses of the same break end: for each end in turn, keep only its most
        # probable partner among those still free. One focus consumes the two ends it pairs.
        #
        # The previous version cleared row `repj` so that end could not be reused as a FIRST index,
        # but nothing stopped a later `i` from picking it again as a SECOND index: `fociformed[i',
        # repj]` survived. It also never checked whether `i` itself had already been taken by an
        # earlier end. Either way a break end could land in two accepted foci. Same defect, and the
        # same fix, as RepairStandard, where it was measured at 1.1% of pairs but 12.9% of all
        # misrejoins; here it matters even more, because in the foci models the misrepair
        # probability scales with complexity instead of being flat. -- HM
        matched = np.zeros(ntracks, dtype=bool)
        for i in range(ntracks):
            if matched[i]:
                fociformed[i, :] = False
                continue
            maxFori = 0.0
            repj = -1
            for j in range(i + 1, ntracks):
                if fociformed[i, j] and not matched[j] and fociformmatrix[i, j] > maxFori:
                    maxFori = fociformmatrix[i, j]
                    repj = j
            fociformed[i, :] = False
            if repj >= 0:
                fociformed[i, repj] = True
                matched[i] = True
                matched[repj] = True
        # Sample the times of new foci formation
        for i in range(ntracks):
            for j in range(i + 1, ntracks):
                if fociformed[i, j]:
                    # Sample formation time
                    if repairmechanisms[i, j] == NHEJ:
                        dist = TimeDistribution('exp', [self.model.NHEJ.mu_form, self.model.NHEJ.unit_form])
                    elif repairmechanisms[i, j] == HR:
                        dist = TimeDistribution('exp', [self.model.HR.mu_form, self.model.HR.unit_form])
                    elif repairmechanisms[i, j] == MMEJ:
                        dist = TimeDistribution('exp', [self.model.MMEJ.mu_form, self.model.MMEJ.unit_form])
                    formationTime = currenttime + dist.SampleTime()
                    location = (tracklist[i].GetLastStep().Position + tracklist[j].GetLastStep().Position) / 2
                    complexity = int(np.round((tracklist[i].GetLastStep().Complexity + tracklist[j].GetLastStep().Complexity) / 2))
                    resolutionTime = -1
                    cellContext = currentcyclestage
                    tracks = [tracklist[i], tracklist[j]]
                    newFoci = RepairFoci(location, complexity, repairmechanisms[i, j], formationTime, resolutionTime, cellContext, tracks)
                    if formationTime <= currenttime + timestep:
                        newFoci.status = 'Ongoing'
                    focilist.append(newFoci)
        # For those foci formed, sample whether they are repaired
        repaired = np.zeros([ntracks, ntracks], dtype=bool)
        misrepaired = np.zeros([ntracks, ntracks], dtype=bool)
        for i, f in enumerate(focilist):
            if f.status == 'Notformed' and f.formationTime <= currenttime + timestep:
                f.status = 'Ongoing'
            if f.status == 'Ongoing':
                if f.repairPathway == NHEJ:
                    dist = TimeDistribution('exp', [self.model.NHEJ.mu_repair[min(f.complexity - 2, 18)], self.model.NHEJ.unit_repair])
                elif f.repairPathway == HR:
                    dist = TimeDistribution('exp', [self.model.HR.mu_repair[min(f.complexity - 2, 18)], self.model.HR.unit_repair])
                elif f.repairPathway == MMEJ:
                    dist = TimeDistribution('exp', [self.model.MMEJ.mu_repair[min(f.complexity - 2, 18)], self.model.MMEJ.unit_repair])
                prob = dist.SampleProbabilityForAGivenTime(timestep)
                if np.random.random() < prob:
                    indexi = tracklist.index(f.tracks[0])
                    indexj = tracklist.index(f.tracks[1])
                    repaired[indexi, indexj] = True
                    # Sample misrepair probability
                    if f.repairPathway == NHEJ:
                        pMisrepair = self.model.NHEJ.pMisrepair * f.complexity/2
                    elif f.repairPathway == HR:
                        pMisrepair = self.model.HR.pMisrepair * f.complexity/2
                    elif f.repairPathway == MMEJ:
                        pMisrepair = self.model.MMEJ.pMisrepair * f.complexity/2
                    if np.random.random() < pMisrepair:
                        misrepaired[indexi, indexj] = True
                    focilist[i].repairTime = currenttime
                    focilist[i].Repair()
                    # Sample a resolution time
                    if f.repairPathway == NHEJ:
                        dist = TimeDistribution('exp', [self.model.NHEJ.mu_resolve, self.model.NHEJ.unit_resolve])
                    elif f.repairPathway == HR:
                        dist = TimeDistribution('exp', [self.model.HR.mu_resolve, self.model.HR.unit_resolve])
                    elif f.repairPathway == MMEJ:
                        dist = TimeDistribution('exp', [self.model.MMEJ.mu_resolve, self.model.MMEJ.unit_resolve])
                    resolutionTime = currenttime + timestep + dist.SampleTime()
                    focilist[i].resolutionTime = resolutionTime
        # Resolve foci
        for i, f in enumerate(focilist):
            if f.status == 'Repaired' and f.resolutionTime <= currenttime + timestep:
                focilist[i].Resolve()
        return repaired, focilist, fociformed, misrepaired

    def GetRepairMechanism(self, track1, track2, stage):
        # Get heterochromatin status
        h = 0
        if track1.IsHeterochromatin: h += 1
        if track2.IsHeterochromatin: h += 1
        if h == 0: pAccessibility = 1
        if stage == G0 or stage == G1:
            # Try NHEJ
            pProteinAvailability = self.model.NHEJ.proteinAvailability
            if h == 2: pAccessibility = self.model.NHEJ.prob_NHEJ_heterochromatin
            if h == 1: pAccessibility = (1+self.model.NHEJ.prob_NHEJ_heterochromatin)/2
            p = pProteinAvailability * pAccessibility
            if np.random.random() < p:
                return NHEJ
            # Try MMEJ
            pProteinAvailability = self.model.MMEJ.proteinAvailability
            if h == 2: pAccessibility = self.model.MMEJ.prob_MMEJ_heterochromatin
            if h == 1: pAccessibility = (1+self.model.MMEJ.prob_MMEJ_heterochromatin)/2
            p = pProteinAvailability * pAccessibility
            if np.random.random() < p:
                return MMEJ
        if stage == S or stage == G2:
            if stage == S: pAvailableCopy = np.random.random()
            if stage == G2: pAvailableCopy = 1
            # Try HR
            pProteinAvailability = self.model.HR.proteinAvailability
            if h == 2: pAccessibility = self.model.HR.prob_HR_heterochromatin
            if h == 1: pAccessibility = (1+self.model.HR.prob_HR_heterochromatin)/2
            p = pProteinAvailability * pAccessibility * pAvailableCopy
            if np.random.random() < p:
                return HR
            # Try NHEJ
            pProteinAvailability = self.model.NHEJ.proteinAvailability
            if h == 2: pAccessibility = self.model.NHEJ.prob_NHEJ_heterochromatin
            if h == 1: pAccessibility = (1+self.model.NHEJ.prob_NHEJ_heterochromatin)/2
            p = pProteinAvailability * pAccessibility
            if np.random.random() < p:
                return NHEJ
            # Try MMEJ
            pProteinAvailability = self.model.MMEJ.proteinAvailability
            if h == 2: pAccessibility = self.model.MMEJ.prob_MMEJ_heterochromatin
            if h == 1: pAccessibility = (1+self.model.MMEJ.prob_MMEJ_heterochromatin)/2
            p = pProteinAvailability * pAccessibility
            # This return was missing, so in S and G2 the MMEJ fallback computed its probability and
            # then fell through to `return 0`: when HR and NHEJ both failed their draws no mechanism
            # was chosen and no focus formed, even though MMEJ should have been tried. The G0/G1
            # branch above has the same three lines followed by exactly this return. -- HM
            if np.random.random() < p:
                return MMEJ
        if stage == M:
            return 0
        return 0

    def RepairThroughFoci(self, tracklist, currenttime, timestep, focilist):
        ntracks = len(tracklist)
        fociformmatrix = np.zeros([ntracks, ntracks])
        for i in range(ntracks):
            for j in range(i + 1, ntracks):
                if not tracklist[i].IsFixed and not tracklist[j].IsFixed:
                    fociformmatrix[i, j] = self.GetFociFormationProbability(tracklist[i], tracklist[j], self.model.proteinAvailability)
                else:
                    fociformmatrix[i, j] = 0.0
        rs = np.random.random([ntracks, ntracks])
        rs[fociformmatrix == 0.0] = 1.0
        fociformed = rs <= fociformmatrix
        # Avoid multiple uses of the same break end: for each end in turn, keep only its most
        # probable partner among those still free. One focus consumes the two ends it pairs.
        #
        # The previous version cleared row `repj` so that end could not be reused as a FIRST index,
        # but nothing stopped a later `i` from picking it again as a SECOND index: `fociformed[i',
        # repj]` survived. It also never checked whether `i` itself had already been taken by an
        # earlier end. Either way a break end could land in two accepted foci. Same defect, and the
        # same fix, as RepairStandard, where it was measured at 1.1% of pairs but 12.9% of all
        # misrejoins; here it matters even more, because in the foci models the misrepair
        # probability scales with complexity instead of being flat. -- HM
        matched = np.zeros(ntracks, dtype=bool)
        for i in range(ntracks):
            if matched[i]:
                fociformed[i, :] = False
                continue
            maxFori = 0.0
            repj = -1
            for j in range(i + 1, ntracks):
                if fociformed[i, j] and not matched[j] and fociformmatrix[i, j] > maxFori:
                    maxFori = fociformmatrix[i, j]
                    repj = j
            fociformed[i, :] = False
            if repj >= 0:
                fociformed[i, repj] = True
                matched[i] = True
                matched[repj] = True
        # Sample the times of new foci formation
        for i in range(ntracks):
            for j in range(i + 1, ntracks):
                if fociformed[i, j]:
                    # Sample formation time
                    dist = TimeDistribution('exp', [self.model.mu_form, self.model.unit_form])
                    formationTime = currenttime + dist.SampleTime()
                    location = (tracklist[i].GetLastStep().Position + tracklist[j].GetLastStep().Position) / 2
                    complexity = int(np.round((tracklist[i].GetLastStep().Complexity + tracklist[j].GetLastStep().Complexity) / 2))
                    repairPathway = 'NHEJ'
                    resolutionTime = -1
                    cellContext = None
                    tracks = [tracklist[i], tracklist[j]]
                    newFoci = RepairFoci(location, complexity, repairPathway, formationTime, resolutionTime, cellContext, tracks)
                    focilist.append(newFoci)
        # For those foci formed, sample whether they are repaired
        repaired = np.zeros([ntracks, ntracks], dtype=bool)
        for i, f in enumerate(focilist):
            # Promote a focus whose formation time has arrived. This was missing BOTH here and at
            # the creation block above, where RepairThroughCycle sets 'Ongoing' when the sampled
            # formation time falls inside the step. RepairFoci starts at 'Notformed', so nothing
            # ever moved a focus out of it and the test below could never pass: no focus in
            # foci_nocycle ever repaired. Break ends still got locked into foci (IsFixed), so the
            # DSB count never fell and every cell died of necrosis -- measured SF 0.0000, with all
            # 158 foci of a cell sitting at 'Notformed' though all had formationTime inside the
            # step. These two lines are copied from RepairThroughCycle, which has them. -- HM
            if f.status == 'Notformed' and f.formationTime <= currenttime + timestep:
                f.status = 'Ongoing'
            if f.status == 'Ongoing':
                dist = TimeDistribution('exp', [self.model.mu_repair[min(f.complexity - 2, 18)], self.model.unit_repair])
                prob = dist.SampleProbabilityForAGivenTime(timestep)
                if np.random.random() < prob:
                    indexi = tracklist.index(f.tracks[0])
                    indexj = tracklist.index(f.tracks[1])
                    repaired[indexi, indexj] = True
                    focilist[i].repairTime = currenttime
                    focilist[i].Repair()
                    # Sample a resolution time
                    dist = TimeDistribution('exp', [self.model.mu_resolve, self.model.unit_resolve])
                    resolutionTime = currenttime + timestep + dist.SampleTime()
                    focilist[i].resolutionTime = resolutionTime
        # Resolve foci
        for i, f in enumerate(focilist):
            if f.status == 'Repaired' and f.resolutionTime <= currenttime + timestep:
                focilist[i].Resolve()
        return repaired, focilist, fociformed, None

    def GetFociFormationProbability(self, track1, track2, proteinAvailability=1):
        distance = self._getDistance(track1, track2)
        if distance > self.InteractionRadius:
            return 0.0
        else:
            fd = np.exp(-distance ** 2 / (2 * self.model.sigmaDistance ** 2))
            return fd * proteinAvailability

    def RepairStandard(self, tracklist, timestep):
        if getattr(self.model, 'pairingMode', 'greedy') == 'proportional':
            return self.RepairStandardProportional(tracklist, timestep)
        ntracks = len(tracklist)
        probmatrix = np.zeros([ntracks, ntracks])
        for i in range(ntracks):
            for j in range(i+1, ntracks):
                if tracklist[i].GetLastStep().Status == DAMAGED and tracklist[j].GetLastStep().Status == DAMAGED:
                    probmatrix[i, j] = self.GetPairwiseProbabilityForStandardModel(tracklist[i], tracklist[j], timestep)
                else:
                    probmatrix[i, j] = 0.0
        rs = np.random.random([ntracks, ntracks])
        rs[probmatrix == 0.0] = 1.0
        repaired = rs <= probmatrix
        # Avoid multiple uses of the same break end: for each end in turn, keep only its most
        # probable partner among those still free.
        #
        # The previous version cleared row `repj` to stop that end being reused as a first index,
        # but nothing stopped a later `i` from picking it again as a second index, so a break end
        # could end up in two accepted pairs. DoDSBRepair then set its status twice and appended
        # two entries to repairedList/misrepairedlist. Measured over 80 cells: 1.1% of all pairs,
        # but 12.9% of all misrejoins, which is what drives the mitotic catastrophe probability.
        # -- HM
        matched = np.zeros(ntracks, dtype=bool)
        for i in range(ntracks):
            if matched[i]:
                repaired[i, :] = False
                continue
            maxFori = 0.0
            repj = -1
            for j in range(i + 1, ntracks):
                if repaired[i, j] and not matched[j] and probmatrix[i, j] > maxFori:
                    maxFori = probmatrix[i, j]
                    repj = j
            repaired[i, :] = False
            if repj >= 0:
                repaired[i, repj] = True
                matched[i] = True
                matched[repj] = True
        return repaired, None, None, None

    def RepairStandardProportional(self, tracklist, timestep):
        """Rejoining with the partner sampled in proportion to the kernel (P2). -- HM

        The default `RepairStandard` draws a Bernoulli per pair and then keeps, for each end, its
        MOST PROBABLE free partner. Since the two ends of one DSB are born almost on top of each
        other, that heuristic nearly always selects the correct partner, which biases the model
        systematically towards correct rejoining; the shortfall of misrejoins is then absorbed by
        the lethality parameter q downstream.

        This mode follows MEDRAS instead (`singleRepair` and `pickRepair`,
        misrepaircalculator.py:90-97 and 245-247): an end rejoins at a hazard proportional to its
        TOTAL interaction with every other free end, and when it does, the partner is drawn in
        proportion to the kernel. The correct partner is then the most likely outcome, not a
        certainty.

        Two things follow, and both have to be checked rather than assumed:

        - It is not bit-identical, and it changes the DSB kinetics as well as the misrejoin
          fraction, because the hazard now grows with the number of neighbours. In the isolated
          limit, one DSB whose two ends sit at d = 0 and no neighbour within reach, the hazard is
          `1 - exp(-rate*dt)`, exactly the pairwise probability of the default mode, so the repair
          rates keep their meaning for sparse damage.
        - It almost certainly requires q to be recalibrated.

        Enabled with dsbparams['pairingMode'] = 'proportional'; the default 'greedy' is the
        behaviour of every run before this option.
        """
        ntracks = len(tracklist)
        repaired = np.zeros([ntracks, ntracks], dtype=bool)
        if ntracks < 2:
            return repaired, None, None, None
        # Kernel and per-pair base rate, kept apart: the first decides WITH WHOM, the second WHEN.
        kernel = np.zeros([ntracks, ntracks])
        rate = np.zeros([ntracks, ntracks])
        for i in range(ntracks):
            if tracklist[i].GetLastStep().Status != DAMAGED:
                continue
            for j in range(i + 1, ntracks):
                if tracklist[j].GetLastStep().Status != DAMAGED:
                    continue
                k, r = self.GetKernelAndRateForStandardModel(tracklist[i], tracklist[j])
                kernel[i, j] = kernel[j, i] = k
                rate[i, j] = rate[j, i] = r
        matched = np.zeros(ntracks, dtype=bool)
        # Random order, so that no end gets a systematic advantage from its index, which in this
        # package is the order the lesions were read from the SDD file.
        for i in np.random.permutation(ntracks):
            if matched[i] or tracklist[i].GetLastStep().Status != DAMAGED:
                continue
            free = (~matched) & (kernel[i] > 0)
            free[i] = False
            if not free.any():
                continue
            hazard = float(np.sum(rate[i][free] * kernel[i][free]))
            if hazard <= 0:
                continue
            if np.random.random() >= 1.0 - np.exp(-hazard * timestep):
                continue
            # Partner proportional to the kernel, as pickRepair does.
            weights = np.where(free, kernel[i], 0.0)
            cumulative = np.cumsum(weights)
            j = int(np.searchsorted(cumulative, np.random.random() * cumulative[-1]))
            j = min(j, ntracks - 1)
            if j == i or matched[j]:
                continue
            lo, hi = (i, j) if i < j else (j, i)
            repaired[lo, hi] = True
            matched[i] = True
            matched[j] = True
        return repaired, None, None, None

    def GetKernelAndRateForStandardModel(self, betrack1, betrack2):
        """The two factors of GetPairwiseProbabilityForStandardModel, separately. -- HM

        Returns (kernel, rate), such that the pairwise probability of the default mode is
        `(1 - exp(-rate*timestep)) * kernel`. Split so that the proportional mode can use the
        kernel as a sampling weight and the rate as a hazard, without either duplicating the
        parameter choices made here or changing them.
        """
        distance = self._getDistance(betrack1, betrack2)
        if distance > self.InteractionRadius:
            return 0.0, 0.0
        kernel = np.exp(-distance ** 2 / (2 * self.model.sigmaDistance ** 2))
        if not self.model.competentInNHEJ:
            return kernel, self.model.repairMMEJ
        if betrack1.GetLastStep().Complexity <= 4 and betrack2.GetLastStep().Complexity <= 4:
            return kernel, self.model.repairRateNCNC
        return kernel, self.model.repairRateComplex

    def GetPairwiseProbabilityForStandardModel(self, betrack1, betrack2, timestep):
        distance = self._getDistance(betrack1, betrack2)
        if distance > self.InteractionRadius:
            return 0.0
        else:
            fd = np.exp(-distance**2 / (2*self.model.sigmaDistance**2))
            if self.model.competentInNHEJ:
                if betrack1.GetLastStep().Complexity <= 4 and betrack2.GetLastStep().Complexity <= 4:
                    return (1.0 - np.exp(-self.model.repairRateNCNC * timestep)) * fd
                else:
                    return (1.0 - np.exp(-self.model.repairRateComplex * timestep)) * fd
            else:
                return (1.0 - np.exp(-self.model.repairMMEJ * timestep)) * fd

    @property
    def CompetentInNHEJ(self):
        return self._nhej
    @CompetentInNHEJ.setter
    def CompetentInNHEJ(self, v):
        self._nhej = v

class SSBRepair:
    def __init__(self, model='standard', pars=None):
        if model == 'standard':
            self.ActivateSSBRepairStandard(pars)

    def ActivateSSBRepairStandard(self, pars):
        self.model = SSBRepairModel('standard', pars)

    def Repair(self, damtrack, timestep):
        if self.model.Model == 'standard':
            if damtrack.Complexity >= 2:
                prob = 1 - np.exp(-self.model.repairRateComplex * timestep)
            else:
                prob = 1 - np.exp(-self.model.repairRateNoComplex * timestep)
            r = np.random.random()
            return r <= prob

class BDRepair:
    def __init__(self, model='standard', pars=None):
        if model == 'standard':
            self.ActivateBDRepairStandard(pars)

    def ActivateBDRepairStandard(self, pars):
        self.model = BDRepairModel('standard', pars)

    def Repair(self, timestep):
        if self.model.Model == 'standard':
            prob = 1 - np.exp(-self.model.repairRate * timestep)
            r = np.random.random()
            return r <= prob

class TimeDistribution:
    def __init__(self, typeofdist='lognorm', pars=[0, 1, 'min']):
        if typeofdist == 'lognorm':
            mu = pars[0]
            sigma = pars[1]
            if len(pars) > 2:
                self.unit = pars[2]
            else:
                self.unit = 's'
            self.dist = stats.lognorm(sigma, scale=mu)
        if typeofdist == 'exp':
            mu = pars[0]
            if len(pars) > 1:
                self.unit = pars[1]
            else:
                self.unit = 's'
            self.dist = stats.expon(scale=mu)

    def SampleTime(self):
        if self.unit == 'min':
            return self.dist.rvs() * 60
        elif self.unit == 's':
            return self.dist.rvs()
        elif self.unit == 'h':
            return self.dist.rvs() * 3600

    def SampleProbabilityForAGivenTime(self, t):
        if self.unit == 'min':
            return self.dist.cdf(t / 60)
        elif self.unit == 's':
            return self.dist.cdf(t)
        elif self.unit == 'h':
            return self.dist.cdf(t / 3600)