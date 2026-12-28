#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on 1/22/23 2:47 PM

@author: alejandrobertolet
"""

import warnings

import numpy as np

class CellModel:
    def __init__(self, name, pars=None):
        self.Model = name
        self.SetParameters(pars)

    def SetParameters(self, pars=None):
        if self.Model == 'standard':
            # Cell cycle parameters
            if pars is None or 'cycling' not in pars: self.cycling = True
            else: self.cycling = pars['cycling']
            if pars is None or 'initialStage' not in pars: self.initialStage = 'G1'
            else: self.initialStage = pars['initialStage']
            if pars is None or 'mu_G1' not in pars: self.mu_G1 = 10.0
            else: self.mu_G1 = pars['mu_G1']
            if pars is None or 'sigma_G1' not in pars: self.sigma_G1 = 0.1 # Not necessary for exp distributions
            else: self.sigma_G1 = pars['sigma_G1']
            if pars is None or 'unit_G1' not in pars: self.unit_G1 = 'h'
            else: self.unit_G1 = pars['unit_G1']
            if pars is None or 'mu_S' not in pars: self.mu_S = 7.0
            else: self.mu_S = pars['mu_S']
            if pars is None or 'sigma_S' not in pars: self.sigma_S = 0.1 # Not necessary for exp distributions
            else: self.sigma_S = pars['sigma_S']
            if pars is None or 'unit_S' not in pars: self.unit_S = 'h'
            else: self.unit_S = pars['unit_S']
            if pars is None or 'mu_G2' not in pars: self.mu_G2 = 5.0
            else: self.mu_G2 = pars['mu_G2']
            if pars is None or 'sigma_G2' not in pars: self.sigma_G2 = 0.1 # Not necessary for exp distributions
            else: self.sigma_G2 = pars['sigma_G2']
            if pars is None or 'unit_G2' not in pars: self.unit_G2 = 'h'
            else: self.unit_G2 = pars['unit_G2']
            if pars is None or 'mu_M' not in pars: self.mu_M = 1.5
            else: self.mu_M = pars['mu_M']
            if pars is None or 'sigma_M' not in pars: self.sigma_M = 0.1 # Not necessary for exp distributions
            else: self.sigma_M = pars['sigma_M']
            if pars is None or 'unit_M' not in pars: self.unit_M = 'h'
            else: self.unit_M = pars['unit_M']
            if pars is None or 'propHeterochromatin_G1' not in pars: self.propHeterochromatin_G1 = 0.1
            else: self.propHeterochromatin_G1 = pars['propHeterochromatin_G1']
            if pars is None or 'propHeterochromatin_S' not in pars: self.propHeterochromatin_S = 0.25
            else: self.propHeterochromatin_S = pars['propHeterochromatin_S']
            if pars is None or 'propHeterochromatin_G2' not in pars: self.propHeterochromatin_G2 = 0.5
            else: self.propHeterochromatin_G2 = pars['propHeterochromatin_G2']
            if pars is None or 'propHeterochromatin_M' not in pars: self.propHeterochromatin_M = 0.9
            else: self.propHeterochromatin_M = pars['propHeterochromatin_M']
            # Damage at the checkpoints
            if pars is None or 'damageThresholdForNecrosisAtG1S' not in pars: self.damageThresholdForNecrosisAtG1S = 20
            else: self.damageThresholdForNecrosisAtG1S = pars['damageThresholdForNecrosisAtG1S']
            if pars is None or 'damageThresholdForApoptosisAtG1S' not in pars: self.damageThresholdForApoptosisAtG1S = 14
            else: self.damageThresholdForApoptosisAtG1S = pars['damageThresholdForApoptosisAtG1S']
            if pars is None or 'damageThresholdForArrestAtG1S' not in pars: self.damageThresholdForArrestAtG1S = 8
            else: self.damageThresholdForArrestAtG1S = pars['damageThresholdForArrestAtG1S']
            if pars is None or 'damageThresholdForNecrosisAtG2M' not in pars: self.damageThresholdForNecrosisAtG2M = 16
            else: self.damageThresholdForNecrosisAtG2M = pars['damageThresholdForNecrosisAtG2M']
            if pars is None or 'damageThresholdForApoptosisAtG2M' not in pars: self.damageThresholdForApoptosisAtG2M = 8
            else: self.damageThresholdForApoptosisAtG2M = pars['damageThresholdForApoptosisAtG2M']
            if pars is None or 'damageThresholdForArrestAtG2M' not in pars: self.damageThresholdForArrestAtG2M = 5
            else: self.damageThresholdForArrestAtG2M = pars['damageThresholdForArrestAtG2M']
            if pars is None or 'misrepairThresholdForMitoticCatastrophe' not in pars: self.misrepairThresholdForMitoticCatastrophe = 5
            else: self.misrepairThresholdForMitoticCatastrophe = pars['misrepairThresholdForMitoticCatastrophe']
            # Probability that a single misrejoined DSB is lethal at mitosis, used by
            # CheckpointG2M as p = 1 - (1 - q)^misrepaired. When it is not given it is derived from
            # misrepairThresholdForMitoticCatastrophe so that p = 0.5 when the number of misrejoins
            # equals that threshold, which keeps the behaviour of a configuration tuned for it.
            if pars is None or 'p_lethal_misrepair' not in pars:
                if self.misrepairThresholdForMitoticCatastrophe > 0:
                    self.p_lethal_misrepair = 1.0 - 0.5 ** (1.0 / self.misrepairThresholdForMitoticCatastrophe)
                else:
                    self.p_lethal_misrepair = 1.0
            else: self.p_lethal_misrepair = pars['p_lethal_misrepair']
            # When the lethality of a misrejoin is drawn. -- HM
            #   'per_mitosis'   (default): CheckpointG2M draws against p = 1-(1-q)^M every time a
            #                   G2/M verdict is applied. Because 1-[(1-q)^M]^k = 1-(1-q)^(M*k), a
            #                   cell that reaches mitosis k times is treated as carrying k*M
            #                   misrejoins, so the lethality depends on how often it divides.
            #   'per_misrejoin': each misrejoin is drawn once, when it forms, and the cell dies at
            #                   its next applied G2/M verdict if it carries any lethal one. Over the
            #                   cell's life p = 1-(1-q)^M exactly once, independent of the number of
            #                   mitoses. The caller must then supply lethalMisrepair to
            #                   CheckpointG2M; RunManager does.
            #   'aberrations':  the verdict is not a draw at all. The junctions the cell has formed
            #                   are reassembled into chromosomes and the cell is lethal if it carries
            #                   a multicentric, a ring or an excess acentric fragment. See
            #                   ChronoDNARepair/repair/aberrations.py and proposal P4 of
            #                   docs/comparativa_chronorepair_medras_damaris.md. The caller must then
            #                   supply lethalAberrations to CheckpointG2M; RunManager does.
            # The default reproduces the previous behaviour exactly, including the random stream.
            if pars is None or 'mitoticCatastropheMode' not in pars:
                self.mitoticCatastropheMode = 'per_mitosis'
            else:
                self.mitoticCatastropheMode = pars['mitoticCatastropheMode']
            if self.mitoticCatastropheMode not in ('per_mitosis', 'per_misrejoin', 'aberrations'):
                raise ValueError("mitoticCatastropheMode must be 'per_mitosis', 'per_misrejoin' or "
                                 f"'aberrations', got {self.mitoticCatastropheMode!r}")
            # --- Parameters of the 'aberrations' mode --- HM
            # Both are read whatever the mode, so that a configuration can be validated without
            # being run, but neither is consulted unless the mode is 'aberrations'.
            #
            # largeFragmentSizeMbp: the size from which an acentric fragment counts as an aberration.
            # MEDRAS's largeDelSize is 3 Mbp (analyzeAberrations.py:39). THIS IS THE PARAMETER WITH
            # THE MOST LEVERAGE IN THE MODE: on the measured spectrum of genomic separations it moves
            # the predicted survival between ~0.001 (any deletion counts) and ~0.77 (only dicentrics
            # count). It takes q's place rather than abolishing it, and any result has to say so.
            #
            # centromerePosition: where the centromere sits along a chromosome, as a fraction.
            # analyzeAberrations assumes the midpoint (centricCount, pos=0.5) and so does this.
            # Telling a dicentric from a translocation depends on it.
            if pars is None or 'largeFragmentSizeMbp' not in pars:
                self.largeFragmentSizeMbp = 3.0
            else:
                self.largeFragmentSizeMbp = float(pars['largeFragmentSizeMbp'])
            if self.largeFragmentSizeMbp < 0 or not np.isfinite(self.largeFragmentSizeMbp):
                raise ValueError('largeFragmentSizeMbp must be a non-negative size in Mbp, got '
                                 f'{self.largeFragmentSizeMbp}')
            # Where the karyotype is scored, in 'aberrations' mode only. -- HM
            #   'mitosis_exit' (default): when the cell leaves M for G1, i.e. after the division
            #                 rather than before it. The mechanistically right instant: an acentric
            #                 fragment is lost at anaphase, not at the gate, and in the hours between
            #                 the two a break can still be rejoined, so scoring at the gate
            #                 over-counts open breaks.
            #   'g2m_gate': at the G2/M transition, where every other verdict is read. What the mode
            #                 did when first written; kept for comparison.
            # CAUTION with 'mitosis_exit': a cell that never reaches M inside the time grid is never
            # scored at all, and so survives by default. RunManager.nAberrationScorings counts the
            # verdicts actually read, so that this cannot inflate the survival unnoticed.
            # The DSB thresholds (necrosis, apoptosis, arrest) are unaffected and stay at the gate.
            if pars is None or 'aberrationScoringPoint' not in pars:
                self.aberrationScoringPoint = 'mitosis_exit'
            else:
                self.aberrationScoringPoint = str(pars['aberrationScoringPoint'])
            if self.aberrationScoringPoint not in ('g2m_gate', 'mitosis_exit'):
                raise ValueError("aberrationScoringPoint must be 'g2m_gate' or 'mitosis_exit', got "
                                 f"{self.aberrationScoringPoint!r}")
            # Per-class probability that one aberration costs the cell its reproductive capacity.
            # All three at 1 (the default) reproduces the original rule, 'any aberration kills', and
            # draws no random number at all, so the stream is untouched. -- HM
            #
            # They exist because the three classes behave very differently when transmitted, and the
            # original rule treated them alike:
            #   multicentric  anaphase bridge, breaks, lethal at the first or second division --
            #                 killing the founder is approximately right.
            #   ring          the same, plus loss through interlocking.
            #   acentric      the fragment is lost at the first anaphase and the DAUGHTERS are
            #                 deleted, not dead. Treating it as founder-lethal is the weakest of the
            #                 three assumptions, and it is also the dominant term: with
            #                 includeResidualBreaks it is 1.93 of the 2.25 aberrations per cell.
            #
            # pLethalAcentric is therefore the continuous version of what includeResidualBreaks does
            # as a binary: the whole difference between its two settings is this one class.
            for _k, _d in (('pLethalMulticentric', 1.0), ('pLethalRing', 1.0),
                           ('pLethalAcentric', 1.0)):
                _v = _d if (pars is None or _k not in pars) else float(pars[_k])
                if not 0.0 <= _v <= 1.0:
                    raise ValueError(f"{_k} must lie in [0, 1], got {_v}")
                setattr(self, _k, _v)
            # includeResidualBreaks: whether a break end still unrejoined when the verdict is read
            # fragments the chromosome. MEDRAS includes residual breaks in its break list, and
            # biologically a cell entering mitosis with an open DSB does lose the acentric piece, so
            # True is the faithful default. It matters far more than it looks: measured on the I-125
            # configuration the lethality in this mode is DOMINATED by residual breaks, not by
            # misrejoins, because the verdict is read at a single sampled instant at which ~2.4 DSB
            # are typically still open. Setting it False isolates the misrejoin-driven aberrations,
            # which is the composition this mode exists to expose. -- HM
            if pars is None or 'includeResidualBreaks' not in pars:
                self.includeResidualBreaks = True
            else:
                self.includeResidualBreaks = bool(pars['includeResidualBreaks'])
            # --- Proposal C: the checkpoint actually holds the cell --- HM
            # Without this the checkpoint does not hold at all. An arrest verdict ('Stalled') sends the
            # cell to G0 WITHOUT updating nextTransitionScheduledAt, so it returns to G1 on the very
            # next step and traverses a whole fresh cycle: the arrest lasts one time step and costs one
            # cycle. The cell therefore crosses the gate carrying whatever damage it has, and its fate
            # is read at a single sampled instant.
            # checkpointHolds = False reproduces every earlier run bit for bit.
            if pars is None or 'checkpointHolds' not in pars: self.checkpointHolds = False
            else: self.checkpointHolds = bool(pars['checkpointHolds'])
            # What the hold looks at. This is the part that decides whether C does anything at all:
            #   'arrest_threshold' reuses the existing arrest verdict, i.e. holds while
            #                 DSB > damageThresholdForArrestAtG1S / ...AtG2M. Introduces no new
            #                 threshold, and is the coherent choice for the misrejoin-count modes of
            #                 lethality, where waiting undoes nothing: the misrejoins are already made.
            #   'lethality_consistent' holds while the cell still carries the damage that the lethality
            #                 criterion in force would punish. In 'aberrations' mode with
            #                 includeResidualBreaks that means any unrejoined break end, since one open
            #                 break costs a chromosome arm. In the other modes it degenerates to
            #                 'arrest_threshold'.
            # The second exists because the naive C is INERT: it holds at 15 DSB (arrest_G2M) and meets
            # 2.4, while the aberration criterion kills with 1. Two independent thresholds on the same
            # count, one at 15 and one at 1, is the defect rather than the fix, so the hold predicate has
            # to look at the same quantity the lethality criterion punishes.
            if pars is None or 'holdPredicate' not in pars: self.holdPredicate = 'arrest_threshold'
            else: self.holdPredicate = str(pars['holdPredicate'])
            if self.holdPredicate not in ('arrest_threshold', 'lethality_consistent'):
                raise ValueError("holdPredicate must be 'arrest_threshold' or 'lethality_consistent', "
                                 f"got {self.holdPredicate!r}")
            # How long a cell may stay held before it commits to the terminal verdict, in seconds.
            # NOT CONSTRAINED BY THE LITERATURE: docs/modelo_destino_celular.md section 5.4 records that
            # no value was found for the time after which a held cell commits to dying. Section 5.3 does
            # give G2 arrest durations, hours to tens of hours, which bound the order of magnitude only.
            # Declare it as a free parameter wherever a result depends on it.
            if pars is None or 'maxHoldTimeG1S' not in pars: self.maxHoldTimeG1S = 24 * 3600.0
            else: self.maxHoldTimeG1S = float(pars['maxHoldTimeG1S'])
            if pars is None or 'maxHoldTimeG2M' not in pars: self.maxHoldTimeG2M = 24 * 3600.0
            else: self.maxHoldTimeG2M = float(pars['maxHoldTimeG2M'])
            for _k in ('maxHoldTimeG1S', 'maxHoldTimeG2M'):
                if getattr(self, _k) <= 0:
                    raise ValueError(f"{_k} must be positive (seconds), got {getattr(self, _k)}")
            # What happens when the tolerance runs out. 'Senescence' leaves the cell ALIVE, so it shows
            # up in the clonogenic fraction only through min_completed_mitoses, not in the survival.
            if pars is None or 'holdTerminalVerdict' not in pars:
                self.holdTerminalVerdict = 'Apoptosis'
            else: self.holdTerminalVerdict = str(pars['holdTerminalVerdict'])
            if self.holdTerminalVerdict not in ('Apoptosis', 'Necrosis', 'Senescence'):
                raise ValueError("holdTerminalVerdict must be 'Apoptosis', 'Necrosis' or 'Senescence', "
                                 f"got {self.holdTerminalVerdict!r}")

                if pars is None or 'centromerePosition' not in pars:
                    self.centromerePosition = 0.5
                else:
                    self.centromerePosition = float(pars['centromerePosition'])
                if not 0.0 < self.centromerePosition < 1.0:
                    raise ValueError('centromerePosition must lie strictly between 0 and 1, got '
                                     f'{self.centromerePosition}')
                # How far back each checkpoint integrates the DSB count, in SECONDS. -- HM
            #
            # With a window of 0 the checkpoint compares the instantaneous count at the single
            # instant its stage transition falls due, which is the behaviour of every run before
            # this parameter existed. While damage is being delivered that count swings from step to
            # step, so the verdict depends on where in the swing the cycle clock happens to expire.
            # A window > 0 compares a time-weighted mean over [t-window, t] instead, which is what a
            # signalling pathway with a finite response time actually integrates.
            #
            # The two checkpoints get separate windows because they respond at different speeds:
            # the G1/S checkpoint is slowly activated and the G2/M checkpoint quickly (Deckbar,
            # Jeggo & Löbrich, Crit Rev Biochem Mol Biol 2011).
            if pars is None or 'checkpointIntegrationWindowG1S' not in pars:
                self.checkpointIntegrationWindowG1S = 0.0
            else:
                self.checkpointIntegrationWindowG1S = float(pars['checkpointIntegrationWindowG1S'])
            if pars is None or 'checkpointIntegrationWindowG2M' not in pars:
                self.checkpointIntegrationWindowG2M = 0.0
            else:
                self.checkpointIntegrationWindowG2M = float(pars['checkpointIntegrationWindowG2M'])
            for _k, _v in (('checkpointIntegrationWindowG1S', self.checkpointIntegrationWindowG1S),
                           ('checkpointIntegrationWindowG2M', self.checkpointIntegrationWindowG2M)):
                if _v < 0 or not np.isfinite(_v):
                    raise ValueError(f"{_k} must be a finite number of seconds >= 0, got {_v}")
            # Times for death times
            if pars is None or 'mu_necrosis' not in pars: self.mu_necrosis = 2.0
            else: self.mu_necrosis = pars['mu_necrosis']
            if pars is None or 'sigma_necrosis' not in pars: self.sigma_necrosis = 0.75 # Not necessary for exp distributions
            else: self.sigma_necrosis = pars['sigma_necrosis']
            if pars is None or 'unit_necrosis' not in pars: self.unit_necrosis = 'h'
            else: self.unit_necrosis = pars['unit_necrosis']
            if pars is None or 'mu_apoptosis' not in pars: self.mu_apoptosis = 3.0
            else: self.mu_apoptosis = pars['mu_apoptosis']
            if pars is None or 'sigma_apoptosis' not in pars: self.sigma_apoptosis = 0.5 # Not necessary for exp distributions
            else: self.sigma_apoptosis = pars['sigma_apoptosis']
            if pars is None or 'unit_apoptosis' not in pars: self.unit_apoptosis = 'h'
            else: self.unit_apoptosis = pars['unit_apoptosis']
            if pars is None or 'mu_mitoticcat' not in pars: self.mu_mitoticCatastrophe = 10.0
            else: self.mu_mitoticCatastrophe = pars['mu_mitoticcat']
            if pars is None or 'sigma_mitoticcat' not in pars: self.sigma_mitoticCatastrophe = 0.75 # Not necessary for exp distributions
            else: self.sigma_mitoticCatastrophe = pars['sigma_mitoticcat']
            if pars is None or 'unit_mitoticcat' not in pars: self.unit_mitoticCatastrophe = 'h'
            else: self.unit_mitoticCatastrophe = pars['unit_mitoticcat']
            if pars is None or 'oxygen_concentration' not in pars: self.oxygen_concentration = 1.0
            else: self.oxygen_concentration = pars['oxygen_concentration']

class DiffusionModel:
    def __init__(self, name, pars=None):
        self.Model = name
        self.SetParameters(pars)

    def SetParameters(self, pars=None):
        # pars is a dictionary with the parameters
        # 'free_fixedends' es el nombre actual de lo que se llamaba 'subdiffusion'; se aceptan
        # los dos porque DiffusionModel puede construirse directamente. -- HM
        if self.Model in ('free', 'free_fixedends', 'subdiffusion'):
            if pars is None or 'D' not in pars.keys(): self.diffusionCoefficient = 5.0e-8
            else: self.diffusionCoefficient = pars['D']
            if pars is None or 'Dunits' not in pars.keys(): self.diffusionCoefficientUnits = 'um^2/s'
            else: self.diffusionCoefficientUnits = pars['Dunits']


class DSBRepairModel:
    def __init__(self, name, pars=None):
        self.Model = name
        self.SetParameters(pars)

    def SetParameters(self, pars=None):
        # pars is a dictionary with the parameters
        if self.Model == 'standard':
            if pars is None or 'NHEJ' not in pars.keys(): self.competentInNHEJ = True
            else: self.competentInNHEJ = pars['NHEJ']
            if pars is None or 'rNCNC' not in pars.keys(): self.repairRateNCNC = 2.0e-4
            else: self.repairRateNCNC = pars['rNCNC']
            if pars is None or 'rNCNCunits' not in pars.keys(): self.repairRateNCNCUnits = 'rep/s'
            else: self.repairRateNCNCUnits = pars['rNCNCunits']
            if pars is None or 'rComplex' not in pars.keys(): self.repairRateComplex = 1.0e-5
            else: self.repairRateComplex = pars['rComplex']
            if pars is None or 'rComplexunits' not in pars.keys(): self.repairRateComplexUnits = 'rep/s'
            else: self.repairRateComplexUnits = pars['rComplexunits']
            if pars is None or 'rMMEJ' not in pars.keys(): self.repairMMEJ = 2.361e-7
            else: self.repairMMEJ = pars['rMMEJ']
            if pars is None or 'rMMEJunits' not in pars.keys(): self.repairMMEJUnits = 'rep/s'
            else: self.repairMMEJUnits = pars['rMMEJunits']
            if pars is None or 'sigma' not in pars.keys(): self.sigmaDistance = 0.25
            else: self.sigmaDistance = pars['sigma']
            if pars is None or 'sigmaunits' not in pars.keys(): self.sigmaDistanceUnits = 'um'
            else: self.sigmaDistanceUnits = pars['sigmaunits']
            if pars is None or 'competentInNHEJ' not in pars.keys(): self.competentInNHEJ = True
            else: self.competentInNHEJ = pars['NHEJ']
        if self.Model == 'foci_nocycle':
            if pars is None or 'mu_form' not in pars.keys(): self.mu_form = 1.0
            else: self.mu_form = pars['mu_form']
            if pars is None or 'sigma_form' not in pars.keys(): self.sigma_form = 0.5 # Not necessary for exp distributions
            else: self.sigma_form = pars['sigma_form']
            if pars is None or 'unit_form' not in pars.keys(): self.unit_form = 'min'
            else: self.unit_form = pars['unit_form']
            if pars is None or 'mu_repair' not in pars.keys(): self.mu_repair = np.linspace(15, 600, 19)
            else: self.mu_repair = pars['mu_repair']
            if pars is None or 'sigma_repair' not in pars.keys(): self.sigma_repair = 0.5 # Not necessary for exp distributions
            else: self.sigma_repair = pars['sigma_repair']
            if pars is None or 'unit_repair' not in pars.keys(): self.unit_repair = 'min'
            else: self.unit_repair = pars['unit_repair']
            if pars is None or 'mu_resolve' not in pars.keys(): self.mu_resolve = 90.0
            else: self.mu_resolve = pars['mu_resolve']
            if pars is None or 'sigma_resolve' not in pars.keys(): self.sigma_resolve = 0.5 # Not necessary for exp distributions
            else: self.sigma_resolve = pars['sigma_resolve']
            if pars is None or 'unit_resolve' not in pars.keys(): self.unit_resolve = 'min'
            else: self.unit_resolve = pars['unit_resolve']
            if pars is None or 'proteinAvailability' not in pars.keys(): self.proteinAvailability = 1.0
            else: self.proteinAvailability = pars['proteinAvailability']
            if pars is None or 'sigma' not in pars.keys(): self.sigmaDistance = 0.25
            # 0.25 um, was 0. -- not a width but an unset default. GetFociFormationProbability
            # computes exp(-d^2/(2*sigma^2)), so a sigma of zero silently makes every pair's
            # formation probability 0 (nan at d=0, since numpy does not raise): no focus ever
            # forms, no DSB is ever repaired, and every cell dies of necrosis once the count
            # passes that threshold. Measured before the fix: SF 0.0000. 0.25 um is what both
            # 'standard' and 'foci_cycle' use. -- HM
            else: self.sigmaDistance = pars['sigma']
            if pars is None or 'sigmaunits' not in pars.keys(): self.sigmaDistanceUnits = 'um'
            else: self.sigmaDistanceUnits = pars['sigmaunits']
        if self.Model == 'foci_cycle':
            if pars is None or 'sigma' not in pars.keys(): self.sigmaDistance = 0.25
            else: self.sigmaDistance = pars['sigma']
            if pars is None or 'sigmaunits' not in pars.keys(): self.sigmaDistanceUnits = 'um'
            else: self.sigmaDistanceUnits = pars['sigmaunits']
            self.NHEJ = NHEJ(pars)
            self.HR = HR(pars)
            self.MMEJ = MMEJ(pars)
        # --- How a break end chooses its partner (P2) --- HM
        # 'greedy' (default, and the behaviour of every earlier run): a Bernoulli per pair, then
        # each end keeps its most probable free partner. Biased towards correct rejoining, because
        # the two ends of one DSB are born almost on top of each other.
        # 'proportional': MEDRAS's rule, hazard proportional to the total interaction and partner
        # drawn in proportion to the kernel (pickRepair, misrepaircalculator.py:90-97). Not
        # bit-identical, changes the DSB kinetics as well, and needs q recalibrating. It is the
        # prerequisite for MEDRAS's own numbers, such as p_fail_isolated below, to mean here what
        # they mean there. Only 'standard' implements it; the foci models ignore it.
        if pars is None or 'pairingMode' not in pars: self.pairingMode = 'greedy'
        else: self.pairingMode = str(pars['pairingMode'])
        if self.pairingMode not in ('greedy', 'proportional'):
            raise ValueError("pairingMode must be 'greedy' or 'proportional', got "
                             f"{self.pairingMode!r}")
        # Warn rather than fail: the parameter is legal, it simply has no effect on a model that
        # does its own pairing. Silence here was a real trap -- a scan could be run with
        # 'proportional' against a foci model and the output would look like a result. -- HM
        if self.pairingMode != 'greedy' and self.Model != 'standard':
            warnings.warn(
                f"pairingMode={self.pairingMode!r} is ignored by the {self.Model!r} DSB repair "
                "model: only 'standard' implements it. The foci models choose which ends share a "
                "focus with their own greedy loop over GetFociFormationProbability, so this run "
                "behaves as if pairingMode were 'greedy'.",
                RuntimeWarning, stacklevel=2)
        # --- Rejoining failure of isolated breaks (P3) --- HM
        # Outside the per-model branches on purpose: the mechanism does not belong to any one repair
        # model. It acts on the pairs the model has declared CORRECTLY rejoined (both ends from the
        # same DSB), which every model produces, and RunManager applies it, so all three get it from
        # one implementation.
        #
        # Why it exists: every misrejoin this package produces needs two DSB to coincide in space,
        # so at a low dose rate, where that is rare, the model has no route to an exchange at all.
        # MEDRAS adds one: a correctly matched junction still fails with probability
        # repairFailRate = 1 - 0.98537 ~ 1.46%, and the ends are then relocated, landing on a
        # DIFFERENT chromosome 13.48% of the time (misrepaircalculator.py:54-56, repairFailureLocation
        # at line 144). That reassignment is distance-independent, which is what no proximity kernel
        # of ours can reproduce.
        #
        # p_fail_isolated defaults to 0, which disables the mechanism and reproduces the previous
        # behaviour exactly, random stream included: RunManager draws nothing when it is 0.
        #
        # CAUTION, to be written next to any result that uses it: MEDRAS's 1.46% was fitted inside
        # MEDRAS's own kinetics and proportional pairing. Imported into the greedy pairing used here
        # it is a borrowed constant, not a calibrated one. See
        # docs/comparativa_chronorepair_medras_damaris.md (P2, P3).
        if pars is None or 'p_fail_isolated' not in pars: self.p_fail_isolated = 0.0
        else: self.p_fail_isolated = float(pars['p_fail_isolated'])
        if pars is None or 'interChromRateOnFailure' not in pars: self.interChromRateOnFailure = 0.1348
        else: self.interChromRateOnFailure = float(pars['interChromRateOnFailure'])
        for _k, _v in (('p_fail_isolated', self.p_fail_isolated),
                       ('interChromRateOnFailure', self.interChromRateOnFailure)):
            if not 0.0 <= _v <= 1.0 or not np.isfinite(_v):
                raise ValueError(f"{_k} must be a probability in [0, 1], got {_v}")
        # --- Chromosome reassignment of a declared repair failure --- HM
        # For a model that reports its own failures through the `misrepaired` matrix, which of the
        # three is 'foci_cycle' alone. RepairThroughCycle draws failure per focus with
        # pMisrepair * complexity/2 WITHOUT looking at which ends formed the focus, so most of what
        # it calls a misrejoin is the correct pair flagged as failed: 61 of 68 instrumented events
        # carry the same DSBid. Those are MEDRAS-style rejoining failures in disguise, and they were
        # being classified as intra-chromosomal because both ends do sit on the same chromosome,
        # which is why f came out as 0.000 exactly over 800 cells.
        #
        # What this option adds is the part MEDRAS has and that model lacks: the ends of a failed
        # junction are relocated, and the new site lies on a DIFFERENT chromosome with probability
        # interChromRateOnFailure. It is the same rule as p_fail_isolated applies, minus the drawing
        # of the failure itself, because this model has already drawn it.
        #
        # It does NOT add misrejoins and does NOT touch lethality or kinetics: the event was already
        # counted and already fatal-or-not. It only moves it from the intra-chromosomal column to
        # the inter-chromosomal one. The draw does consume the random stream, so a run with it on is
        # not bit-identical, but the only systematic change is the chromosome classification.
        #
        # Off by default, so every earlier run reproduces exactly.
        if pars is None or 'reassignChromosomeOnFailure' not in pars:
            self.reassignChromosomeOnFailure = False
        else:
            self.reassignChromosomeOnFailure = bool(pars['reassignChromosomeOnFailure'])
        if self.reassignChromosomeOnFailure and self.Model != 'foci_cycle':
            warnings.warn(
                f"reassignChromosomeOnFailure is ignored by the {self.Model!r} DSB repair model: "
                "it acts on the failures a model reports through its `misrepaired` matrix, and "
                f"{self.Model!r} returns None there. In 'standard' and 'foci_nocycle' every "
                "misrejoin already pairs ends from different DSB, so there is no declared failure "
                "to reassign; use p_fail_isolated instead.",
                RuntimeWarning, stacklevel=2)


class SSBRepairModel:
    def __init__(self, name, pars=None):
        self.Model = name
        self.SetParameters(pars)

    def SetParameters(self, pars=None):
        # pars is a dictionary with the parameters
        if self.Model == 'standard':
            if pars is None or 'rNC' not in pars.keys(): self.repairRateNoComplex = 1.774e-3
            else: self.repairRateNoComplex = pars['rNC']
            if pars is None or 'rC' not in pars.keys(): self.repairRateComplex = 2.247e-16
            else: self.repairRateComplex = pars['rC']
            if pars is None or 'rNCunits' not in pars.keys(): self.repairRateNoComplexUnits = 'rep/s'
            else: self.repairRateNoComplexUnits = pars['rNCunits']
            if pars is None or 'rCunits' not in pars.keys(): self.repairRateComplexUnits = 'rep/s'
            else: self.repairRateComplexUnits = pars['rCunits']

class BDRepairModel:
    def __init__(self, name, pars=None):
        self.Model = name
        self.SetParameters(pars)

    def SetParameters(self, pars=None):
        # pars is a dictionary with the parameters
        if self.Model == 'standard':
            if pars is None or 'r' not in pars.keys(): self.repairRate = 1.774e-3
            else: self.repairRate = pars['r']
            if pars is None or 'runits' not in pars.keys(): self.repairRateUnits = 'rep/s'
            else: self.repairRateUnits = pars['runits']

class RepairMechanism:
    def __init__(self, pars=None):
        if pars is None or 'prob_NHEJ_heterochromatin' not in pars.keys(): self.prob_NHEJ_heterochromatin = 0.6
        else: self.prob_NHEJ_heterochromatin = pars['prob_NHEJ_heterochromatin']
        if pars is None or 'prob_HR_heterochromatin' not in pars.keys(): self.prob_HR_heterochromatin = 0.3
        else: self.prob_HR_heterochromatin = pars['prob_HR_heterochromatin']
        if pars is None or 'prob_MMEJ_heterochromatin' not in pars.keys(): self.prob_MMEJ_heterochromatin = 0.8
        else: self.prob_MMEJ_heterochromatin = pars['prob_MMEJ_heterochromatin']

class NHEJ(RepairMechanism):
    def __init__(self, pars=None):
        super().__init__(pars)
        if pars is None or 'mu_repair_NHEJ' not in pars.keys(): self.mu_repair = np.linspace(10, 600, 19)  # Mu of the lognormal dist as a function of complexity
        else: self.mu_repair = np.linspace(pars['mu_repair_NHEJ_min'], pars['mu_repair_NHEJ_max'], 19)
        if pars is None or 'sigma_repair_NHEJ' not in pars.keys(): self.sigma_repair = 0.5  # Sigma of the lognormal dist as a function of complexity  # Not necessary for exp distributions
        else: self.sigma_repair = pars['sigma_repair_NHEJ']
        if pars is None or 'unit_repair_NHEJ' not in pars.keys(): self.unit_repair = 'min'
        else: self.unit_repair = pars['unit_repair_NHEJ']
        if pars is None or 'mu_form_NHEJ' not in pars.keys(): self.mu_form = 10.0
        else: self.mu_form = pars['mu_form_NHEJ']
        if pars is None or 'sigma_form_NHEJ' not in pars.keys(): self.sigma_form = 0.5 # Not necessary for exp distributions
        else: self.sigma_form = pars['sigma_form_NHEJ']
        if pars is None or 'unit_form_NHEJ' not in pars.keys(): self.unit_form = 'min'
        else: self.unit_form = pars['unit_form_NHEJ']
        if pars is None or 'mu_resolve_NHEJ' not in pars.keys(): self.mu_resolve = 90.0
        else: self.mu_resolve = pars['mu_resolve_NHEJ']
        if pars is None or 'sigma_resolve_NHEJ' not in pars.keys(): self.sigma_resolve = 0.5 # Not necessary for exp distributions
        else: self.sigma_resolve = pars['sigma_resolve_NHEJ']
        if pars is None or 'unit_resolve_NHEJ' not in pars.keys(): self.unit_resolve = 'min'
        else: self.unit_resolve = pars['unit_resolve_NHEJ']
        if pars is None or 'proteinAvailability_NHEJ' not in pars.keys(): self.proteinAvailability = 1.0
        else: self.proteinAvailability = pars['proteinAvailability_NHEJ']
        if pars is None or 'pMisrepair_NHEJ' not in pars.keys(): self.pMisrepair = 0.01
        else: self.pMisrepair = pars['pMisrepair_NHEJ']

class MMEJ(RepairMechanism):
    def __init__(self, pars=None):
        super().__init__(pars)
        if pars is None or 'mu_repair_MMEJ' not in pars.keys(): self.mu_repair = np.linspace(0.1, 90, 19)  # Mu of the lognormal dist as a function of complexity
        else: self.mu_repair = np.linspace(pars['mu_repair_MMEJ_min'], pars['mu_repair_MMEJ_max'], 19)
        if pars is None or 'sigma_repair_MMEJ' not in pars.keys(): self.sigma_repair = 0.5  # Sigma of the lognormal dist as a function of complexity  # Not necessary for exp distributions
        else: self.sigma_repair = pars['sigma_repair_MMEJ']
        if pars is None or 'unit_repair_MMEJ' not in pars.keys(): self.unit_repair = 'min'
        else: self.unit_repair = pars['unit_repair_MMEJ']
        if pars is None or 'mu_form_MMEJ' not in pars.keys(): self.mu_form = 1.0
        else: self.mu_form = pars['mu_form_MMEJ']
        if pars is None or 'sigma_form_MMEJ' not in pars.keys(): self.sigma_form = 0.5 # Not necessary for exp distributions
        else: self.sigma_form = pars['sigma_form_MMEJ']
        if pars is None or 'unit_form_MMEJ' not in pars.keys(): self.unit_form = 'min'
        else: self.unit_form = pars['unit_form_MMEJ']
        if pars is None or 'mu_resolve_MMEJ' not in pars.keys(): self.mu_resolve = 90.0
        else: self.mu_resolve = pars['mu_resolve_MMEJ']
        if pars is None or 'sigma_resolve_MMEJ' not in pars.keys(): self.sigma_resolve = 0.5 # Not necessary for exp distributions
        else: self.sigma_resolve = pars['sigma_resolve_MMEJ']
        if pars is None or 'unit_resolve_MMEJ' not in pars.keys(): self.unit_resolve = 'min'
        else: self.unit_resolve = pars['unit_resolve_MMEJ']
        if pars is None or 'proteinAvailability_MMEJ' not in pars.keys(): self.proteinAvailability = 1.0
        else: self.proteinAvailability = pars['proteinAvailability_MMEJ']
        if pars is None or 'pMisrepair_MMEJ' not in pars.keys(): self.pMisrepair = 0.1
        else: self.pMisrepair = pars['pMisrepair_MMEJ']

class HR(RepairMechanism):
    def __init__(self, pars=None):
        super().__init__(pars)
        if pars is None or 'mu_repair_HR' not in pars.keys(): self.mu_repair = np.linspace(50, 900, 19)  # Mu of the lognormal dist as a function of complexity
        else: self.mu_repair = np.linspace(pars['mu_repair_HR_min'], pars['mu_repair_HR_max'], 19)
        if pars is None or 'sigma_repair_HR' not in pars.keys(): self.sigma_repair = 0.5  # Sigma of the lognormal dist as a function of complexity  # Not necessary for exp distributions
        else: self.sigma_repair = pars['sigma_repair_HR']
        if pars is None or 'unit_repair_HR' not in pars.keys(): self.unit_repair = 'min'
        else: self.unit_repair = pars['unit_repair_HR']
        if pars is None or 'mu_form_HR' not in pars.keys(): self.mu_form = 20.0
        else: self.mu_form = pars['mu_form_HR']
        if pars is None or 'sigma_form_HR' not in pars.keys(): self.sigma_form = 0.5 # Not necessary for exp distributions
        else: self.sigma_form = pars['sigma_form_HR']
        if pars is None or 'unit_form_HR' not in pars.keys(): self.unit_form = 'min'
        else: self.unit_form = pars['unit_form_HR']
        if pars is None or 'mu_resolve_HR' not in pars.keys(): self.mu_resolve = 90.0
        else: self.mu_resolve = pars['mu_resolve_HR']
        if pars is None or 'sigma_resolve_HR' not in pars.keys(): self.sigma_resolve = 0.5 # Not necessary for exp distributions
        else: self.sigma_resolve = pars['sigma_resolve_HR']
        if pars is None or 'unit_resolve_HR' not in pars.keys(): self.unit_resolve = 'min'
        else: self.unit_resolve = pars['unit_resolve_HR']
        if pars is None or 'proteinAvailability_HR' not in pars.keys(): self.proteinAvailability = 1.0
        else: self.proteinAvailability = pars['proteinAvailability_HR']
        if pars is None or 'pMisrepair_HR' not in pars.keys(): self.pMisrepair = 0.001
        else: self.pMisrepair = pars['pMisrepair_HR']

