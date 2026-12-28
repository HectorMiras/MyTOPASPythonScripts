#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Reads a simulation configuration from an INI file, so an experiment can be set up without
touching code.

INI is used rather than YAML or TOML because it is in the standard library of Python 3.10 (there is
no `tomllib` before 3.11 and PyYAML is not installed in the project venv), and because it supports
comments, which a file of physical parameters that gets edited by hand really needs.

The file holds the *inputs* of the experiment. Everything derived from them - the absolute cell
fate thresholds, the lethality per misrejoin, the list of time points, the per-cell dose rates -
is computed here, in one place, so the script itself holds no parameters at all.

Use:
    cfg = ExperimentConfig('I125_cellsnp_exposure.ini')   # the name is given on the script's command line
    cfg.damagepath, cfg.cellpars, cfg.timeOptions, ...

Every value is validated on load: a typo in a model name or a negative number fails immediately,
with the offending key named, instead of surfacing as odd physics hours later.

@author: hectormiras (refactor)
"""

import configparser
import os

import numpy as np


class ConfigError(Exception):
    """Raised when the configuration file is missing a value or holds an impossible one."""


# Model names accepted by the package, checked so a typo cannot silently disable a process.
# 'none' (or an empty value) switches a process off, which the core understands.
_VALID = {
    'diffusion': {'free', 'free_fixedends', 'subdiffusion', 'none'},  # subdiffusion: alias en desuso
    'dsb': {'standard', 'foci_nocycle', 'foci_cycle', 'none'},
    'ssb': {'standard', 'none'},
    'bd': {'standard', 'none'},
    'cell': {'standard', 'none'},
    'dose_rate_function': {'uniform', 'linear', 'exponential'},
    'initial_stage': {'G0', 'G1', 'S', 'G2', 'M'},
    'mitotic_catastrophe_mode': {'per_mitosis', 'per_misrejoin', 'aberrations'},
    'aberration_scoring_point': {'g2m_gate', 'mitosis_exit'},
    'pairing': {'greedy', 'proportional'},
    'hold_predicate': {'arrest_threshold', 'lethality_consistent'},
    'hold_terminal_verdict': {'Apoptosis', 'Necrosis', 'Senescence'},
}


class ExperimentConfig:
    def __init__(self, path):
        self.path = os.path.abspath(path)
        if not os.path.isfile(self.path):
            raise ConfigError(f"Configuration file not found: {self.path}")
        parser = configparser.ConfigParser(inline_comment_prefixes=('#', ';'))
        # Keep keys as written, so the error messages match the file.
        parser.optionxform = str
        read = parser.read(self.path)
        if not read:
            raise ConfigError(f"Could not parse configuration file: {self.path}")
        self._p = parser
        self._load()

    # ---------------------------------------------------------------- helpers

    def _get(self, section, key, cast=str, default=None):
        # A default falls through to the same cast as a value read from the file, so that a numeric
        # default does not come back as the string it is written as. -- HM
        if not self._p.has_section(section) or not self._p.has_option(section, key):
            if default is None:
                if not self._p.has_section(section):
                    raise ConfigError(f"Missing section [{section}] in {self.path}")
                raise ConfigError(f"Missing key '{key}' in section [{section}] of {self.path}")
            raw = str(default).strip()
        else:
            raw = self._p.get(section, key).strip()
        try:
            if cast is bool:
                if raw.lower() not in ('true', 'false', 'yes', 'no', '1', '0'):
                    raise ValueError(raw)
                return raw.lower() in ('true', 'yes', '1')
            return cast(raw)
        except (ValueError, TypeError):
            raise ConfigError(f"[{section}] {key} = '{raw}' in {self.path} is not a valid "
                              f"{cast.__name__}")

    def _choice(self, section, key, kind, default=None):
        """Accept the value whatever its case, and return it in the spelling the core expects
        (lowercase for model names, 'G1'-style for cycle stages)."""
        value = self._get(section, key, str, default)
        value = (value or 'none').strip()
        canonical = {v.lower(): v for v in _VALID[kind]}
        if value.lower() not in canonical:
            raise ConfigError(f"[{section}] {key} = '{value}' in {self.path} is not one of "
                              f"{sorted(_VALID[kind])}")
        return canonical[value.lower()]

    def _positive(self, section, key, cast=float, allow_zero=False, default=None):
        v = self._get(section, key, cast, default)
        if v < 0 or (v == 0 and not allow_zero):
            raise ConfigError(f"[{section}] {key} must be {'>= 0' if allow_zero else '> 0'}, got {v}")
        return v

    def _probability(self, section, key, default=None):
        v = self._get(section, key, float, default)
        if not 0.0 <= v <= 1.0:
            raise ConfigError(f"[{section}] {key} must be a probability in [0, 1], got {v}")
        return v

    # ------------------------------------------------------------------ load

    def _load(self):
        # ---- paths -------------------------------------------------------
        self.damagepath = self._get('paths', 'damage_path')
        if not os.path.isdir(self.damagepath):
            raise ConfigError(f"[paths] damage_path does not exist: {self.damagepath}")
        self.outputSubdir = self._get('paths', 'output_subdir', str, 'chronorepair')
        self.outputDir = os.path.join(self.damagepath, self.outputSubdir)

        # ---- experiment size --------------------------------------------
        self.nCells = int(self._positive('experiment', 'n_cells', int))
        self.nRunsPerCell = int(self._positive('experiment', 'n_runs_per_cell', int))
        self.Nrepeats = int(self._positive('experiment', 'n_repeats', int))
        # A dose limit of -1 (or any negative value) means "read all the damage there is".
        self.maximumDose = self._get('experiment', 'maximum_dose_Gy', float)

        # ---- time points -------------------------------------------------
        self.timePoints = self._buildTimePoints()
        self.simulationEnd = self.timePoints[-1]
        # The core's Clock ignores timeOptions[1] whenever a list of points is given, so the second
        # entry is the end of the list and not an independent setting.
        self.timeOptions = [self.timePoints[0], self.simulationEnd, len(self.timePoints),
                            self.timePoints]

        # ---- geometry and models ----------------------------------------
        self.nucleusMaxRadius = self._positive('geometry', 'nucleus_max_radius_um')
        self.diffusionModel = self._choice('models', 'diffusion', 'diffusion', 'free')
        self.dsbModel = self._choice('models', 'dsb', 'dsb', 'standard')
        self.ssbModel = self._choice('models', 'ssb', 'ssb', 'standard')
        self.bdModel = self._choice('models', 'bd', 'bd', 'standard')
        self.cellModel = self._choice('models', 'cell', 'cell', 'standard')

        # ---- dose rate ---------------------------------------------------
        self.doseRateFunction = self._choice('dose_rate', 'function', 'dose_rate_function')
        self.halfLife = self._positive('dose_rate', 'half_life_days') * 24 * 3600
        self.irradiationTime = self._positive('dose_rate', 'irradiation_time_h') * 3600
        # Scaling the dose rate to each cell's own delivered dose keeps every cell's exposure inside
        # irradiationTime; with a single rate from the group mean, cells above the mean run past it
        # and the rest of their damage is time stamped 1e20 and never simulated.
        self.doseRatePerCell = self._get('dose_rate', 'per_cell', bool, 'true')
        self.decayConstant = np.log(2) / self.halfLife

        # ---- compute -----------------------------------------------------
        workers = self._get('compute', 'workers', str, 'auto').strip().lower()
        if workers == 'auto':
            # Leave two cores for the rest of the machine.
            self.nWorkers = max(1, (os.cpu_count() or 1) - 2)
        else:
            try:
                self.nWorkers = int(workers)
            except ValueError:
                raise ConfigError(f"[compute] workers = '{workers}' must be a whole number or 'auto'")
            if self.nWorkers < 1:
                raise ConfigError(f"[compute] workers must be at least 1, got {self.nWorkers}")
        self.baseSeed = self._get('compute', 'base_seed', int, '12345')

        # ---- DSB repair parameters --------------------------------------
        # Rejoining failure of isolated breaks (P3). Both default to the MEDRAS values except
        # p_fail_isolated itself, which defaults to 0 and so leaves the mechanism off and every
        # earlier result reproducible. See the INI for the caveat on borrowed calibration.
        self.pFailIsolated = self._probability('repair', 'p_fail_isolated', default='0')
        self.interChromRateOnFailure = self._probability('repair', 'interchrom_rate_on_failure',
                                                         default='0.1348')
        # 'greedy' (default) or 'proportional': how a break end picks its partner. See the INI.
        self.pairingMode = self._choice('repair', 'pairing_mode', 'pairing', default='greedy')
        # Range of the proximity kernel, exp(-d^2/(2*sigma^2)), in microns. 0.25 is what all three
        # DSB models default to. MEDRAS derives its own as 0.04187 x the nuclear radius
        # (medrasrepair.py:46), which for this 4.65 um nucleus would be 0.195 um.
        self.sigmaDistance = self._positive('repair', 'sigma_um', default='0.25')
        # Give a declared repair failure the chromosome reassignment it lacks. Only 'foci_cycle'
        # reports its own failures, so only it is affected; the core warns when another model is
        # asked for this. Off by default. See the INI.
        self.reassignChromosomeOnFailure = self._get('repair', 'reassign_chromosome_on_failure',
                                                     bool, 'false')
        self.dsbpars = {
            'sigma': self.sigmaDistance,
            'pairingMode': self.pairingMode,
            'p_fail_isolated': self.pFailIsolated,
            'interChromRateOnFailure': self.interChromRateOnFailure,
            'reassignChromosomeOnFailure': self.reassignChromosomeOnFailure,
        }

        # ---- cell parameters ---------------------------------------------
        self.cellpars = self._buildCellPars()

    # ------------------------------------------------------------ time grid

    def _buildTimePoints(self):
        """Build the list of time points, in seconds.

        Two ways to write it:

            schedule_h = 0:49:1, 51:121:3, 132:313:12   (start:stop:step, stop excluded, as range)
            uniform_h = 0, 168, 48                      (start, end, number of points)

        The resulting grid must be strictly increasing; Clock rejects it otherwise, since a
        non-increasing grid silently zeroes every repair probability.
        """
        hasSchedule = self._p.has_option('time', 'schedule_h')
        hasUniform = self._p.has_option('time', 'uniform_h')
        if hasSchedule and hasUniform:
            raise ConfigError("[time] give either schedule_h or uniform_h, not both")
        if not hasSchedule and not hasUniform:
            raise ConfigError("[time] needs either schedule_h or uniform_h")

        if hasUniform:
            parts = [p.strip() for p in self._p.get('time', 'uniform_h').split(',') if p.strip()]
            if len(parts) != 3:
                raise ConfigError("[time] uniform_h must be 'start, end, number_of_points'")
            try:
                start, end, n = float(parts[0]), float(parts[1]), int(parts[2])
            except ValueError:
                raise ConfigError(f"[time] uniform_h = '{self._p.get('time', 'uniform_h')}' is not "
                                  f"'start, end, number_of_points'")
            if n < 2:
                raise ConfigError(f"[time] uniform_h needs at least 2 points, got {n}")
            if end <= start:
                raise ConfigError(f"[time] uniform_h end ({end}) must be after start ({start})")
            return [float(t) * 3600 for t in np.linspace(start, end, n)]

        hours = []
        raw = self._p.get('time', 'schedule_h')
        for block in [b.strip() for b in raw.split(',') if b.strip()]:
            fields = block.split(':')
            if len(fields) != 3:
                raise ConfigError(f"[time] schedule_h block '{block}' must be start:stop:step")
            try:
                start, stop, step = (int(f) for f in fields)
            except ValueError:
                raise ConfigError(f"[time] schedule_h block '{block}' must hold whole hours")
            if step <= 0:
                raise ConfigError(f"[time] schedule_h block '{block}' has a non-positive step")
            if stop <= start:
                raise ConfigError(f"[time] schedule_h block '{block}' does not advance")
            hours.extend(range(start, stop, step))
        if len(hours) < 2:
            raise ConfigError(f"[time] schedule_h gave {len(hours)} time point(s); at least 2 needed")
        if any(b <= a for a, b in zip(hours, hours[1:])):
            raise ConfigError(f"[time] schedule_h blocks must be in order and must not overlap; got "
                              f"{hours[:12]}{'...' if len(hours) > 12 else ''}")
        return [h * 3600 for h in hours]

    # ------------------------------------------------------- cell parameters

    def _buildCellPars(self):
        """Assemble the `cellparams` dict the core expects.

        Stage durations come from the doubling time and the fraction of the cycle each stage takes,
        which is how they are actually calibrated; the thresholds come from a base value and a
        multiplicative factor, so the factors can be fitted without editing the base values.
        """
        tDup = self._positive('cell_cycle', 'doubling_time_h')
        fractions = {}
        for stage in ('G1', 'S', 'G2', 'M'):
            fractions[stage] = self._positive('cell_cycle', f'fraction_{stage}')
        total = sum(fractions.values())
        if abs(total - 1.0) > 0.02:
            raise ConfigError(f"[cell_cycle] the stage fractions add up to {total:.3f}; they should "
                              f"add up to 1 (they split the doubling time between G1, S, G2 and M)")

        factorNecrosis = self._positive('thresholds', 'factor_necrosis')
        factorApoptosis = self._positive('thresholds', 'factor_apoptosis')
        factorArrest = self._positive('thresholds', 'factor_arrest')

        # Record what went into each threshold, for the run report.
        self.thresholdBreakdown = []
        thresholds = {}
        for key, baseKey, factorName, factor in (
                ('damageThresholdForNecrosisAtG1S', 'necrosis_G1S', 'factor_necrosis', factorNecrosis),
                ('damageThresholdForApoptosisAtG1S', 'apoptosis_G1S', 'factor_apoptosis', factorApoptosis),
                ('damageThresholdForArrestAtG1S', 'arrest_G1S', 'factor_arrest', factorArrest),
                ('damageThresholdForNecrosisAtG2M', 'necrosis_G2M', 'factor_necrosis', factorNecrosis),
                ('damageThresholdForApoptosisAtG2M', 'apoptosis_G2M', 'factor_apoptosis', factorApoptosis),
                ('damageThresholdForArrestAtG2M', 'arrest_G2M', 'factor_arrest', factorArrest)):
            base = self._positive('thresholds', baseKey)
            thresholds[key] = base * factor
            self.thresholdBreakdown.append((key, base, factorName, factor, base * factor))

        # The checkpoints test necrosis -> apoptosis -> arrest in that order, so a non-monotone set
        # of thresholds silently makes a branch unreachable instead of failing. -- HM
        for ck in ('G1S', 'G2M'):
            nec = thresholds[f"damageThresholdForNecrosisAt{ck}"]
            apo = thresholds[f"damageThresholdForApoptosisAt{ck}"]
            arr = thresholds[f"damageThresholdForArrestAt{ck}"]
            if not (nec > apo > arr):
                raise ConfigError(
                    f"[thresholds] the {ck} thresholds must satisfy necrosis > apoptosis > arrest "
                    f"after the factors are applied, or the later branches become unreachable; got "
                    f"necrosis={nec:g}, apoptosis={apo:g}, arrest={arr:g}")

        # ---- what counts as a colony -------------------------------------
        # The assay counts a colony of at least ~50 cells, which at a 65 h doubling time needs about
        # 5.6 divisions, or 367 h. This grid ends at 312 h, so "alive at the end" is already an
        # extrapolation; these two make the criterion say what it means. Both default to the old
        # behaviour (alive, below the arrest threshold).
        self.minCompletedMitoses = self._positive('clonogenic', 'min_completed_mitoses', int,
                                                  allow_zero=True, default='0')
        self.excludePendingLethal = self._get('clonogenic', 'exclude_pending_lethal', bool, 'false')

        self.qMitoticCatastrophe = self._mitoticCatastropheLethality()
        # When the lethality of each misrejoin is drawn; see CellModel.mitoticCatastropheMode.
        self.mitoticCatastropheMode = self._choice('mitotic_catastrophe', 'mode',
                                                   'mitotic_catastrophe_mode', 'per_mitosis')
        # Parameters of the 'aberrations' mode. Read whatever the mode, so a configuration is
        # validated even when it is not the one being run, but consulted only in that mode.
        # large_fragment_mbp is the key with the most leverage in the whole mode; see the INI.
        self.largeFragmentSizeMbp = self._positive('mitotic_catastrophe', 'large_fragment_mbp',
                                                   default='3.0')
        self.centromerePosition = self._get('mitotic_catastrophe', 'centromere_position', float,
                                            '0.5')
        self.includeResidualBreaks = self._get('mitotic_catastrophe', 'include_residual_breaks',
                                               bool, 'true')
        self.aberrationScoringPoint = self._choice('mitotic_catastrophe', 'aberration_scoring_point',
                                                   'aberration_scoring_point', default='mitosis_exit')
        # Per-class lethality. All three at 1 is the original 'any aberration kills' rule.
        self.pLethalMulticentric = self._get('mitotic_catastrophe', 'p_lethal_multicentric',
                                             float, '1.0')
        self.pLethalRing = self._get('mitotic_catastrophe', 'p_lethal_ring', float, '1.0')
        self.pLethalAcentric = self._get('mitotic_catastrophe', 'p_lethal_acentric', float, '1.0')
        for _k in ('pLethalMulticentric', 'pLethalRing', 'pLethalAcentric'):
            if not 0.0 <= getattr(self, _k) <= 1.0:
                raise ConfigError(f"[mitotic_catastrophe] {_k}: must lie in [0, 1], got "
                                  f"{getattr(self, _k)}")
        if not 0.0 < self.centromerePosition < 1.0:
            raise ConfigError("[mitotic_catastrophe] centromere_position must lie strictly between "
                              f"0 and 1, got {self.centromerePosition}")
        # How far back each checkpoint integrates the DSB count, in hours in the file and seconds
        # in the model. Optional, defaulting to 0, which is the instantaneous comparison every run
        # before this parameter did.
        self.integrationWindowG1S = self._positive('checkpoint', 'integration_window_G1S_h',
                                                   allow_zero=True, default='0') * 3600
        # --- Proposal C: the checkpoint holds the cell ---
        self.checkpointHolds = self._get('checkpoint', 'holds', bool, 'false')
        self.holdPredicate = self._choice('checkpoint', 'hold_predicate', 'hold_predicate',
                                          default='arrest_threshold')
        self.maxHoldG1S_h = self._get('checkpoint', 'max_hold_G1S_h', float, '24.0')
        self.maxHoldG2M_h = self._get('checkpoint', 'max_hold_G2M_h', float, '24.0')
        for _k in ('maxHoldG1S_h', 'maxHoldG2M_h'):
            if getattr(self, _k) <= 0:
                raise ConfigError(f"[checkpoint] {_k}: must be positive hours, got "
                                  f"{getattr(self, _k)}")
        self.holdTerminalVerdict = self._choice('checkpoint', 'hold_terminal_verdict',
                                                'hold_terminal_verdict', default='Apoptosis')
        self.integrationWindowG2M = self._positive('checkpoint', 'integration_window_G2M_h',
                                                   allow_zero=True, default='0') * 3600

        pars = {
            'cycling': True,
            'initialStage': self._choice('cell_cycle', 'initial_stage', 'initial_stage', 'G1'),
            'mu_G1': fractions['G1'] * tDup, 'sigma_G1': 0.1, 'unit_G1': 'h',
            'mu_S': fractions['S'] * tDup, 'sigma_S': 0.1, 'unit_S': 'h',
            'mu_G2': fractions['G2'] * tDup, 'sigma_G2': 0.1, 'unit_G2': 'h',
            'mu_M': fractions['M'] * tDup, 'sigma_M': 0.1, 'unit_M': 'h',
            'propHeterochromatin_G1': self._positive('chromatin', 'heterochromatin_G1', allow_zero=True),
            'propHeterochromatin_S': self._positive('chromatin', 'heterochromatin_S', allow_zero=True),
            'propHeterochromatin_G2': self._positive('chromatin', 'heterochromatin_G2', allow_zero=True),
            'propHeterochromatin_M': self._positive('chromatin', 'heterochromatin_M', allow_zero=True),
            'p_lethal_misrepair': self.qMitoticCatastrophe,
            'mu_necrosis': self._positive('death_times', 'mu_necrosis_h'),
            'sigma_necrosis': 0.75, 'unit_necrosis': 'h',
            'mu_apoptosis': self._positive('death_times', 'mu_apoptosis_h'),
            'sigma_apoptosis': 0.5, 'unit_apoptosis': 'h',
            'mu_mitoticcat': self._positive('death_times', 'mu_mitoticcat_h'),
            'sigma_mitoticcat': 0.75, 'unit_mitoticcat': 'h',
            'oxygen_concentration': self._positive('cell_cycle', 'oxygen_concentration', allow_zero=True),
            'mitoticCatastropheMode': self.mitoticCatastropheMode,
            'largeFragmentSizeMbp': self.largeFragmentSizeMbp,
            'centromerePosition': self.centromerePosition,
            'includeResidualBreaks': self.includeResidualBreaks,
            'aberrationScoringPoint': self.aberrationScoringPoint,
            'checkpointHolds': self.checkpointHolds,
            'holdPredicate': self.holdPredicate,
            'maxHoldTimeG1S': self.maxHoldG1S_h * 3600.0,
            'maxHoldTimeG2M': self.maxHoldG2M_h * 3600.0,
            'holdTerminalVerdict': self.holdTerminalVerdict,
            'pLethalMulticentric': self.pLethalMulticentric,
            'pLethalRing': self.pLethalRing,
            'pLethalAcentric': self.pLethalAcentric,
            'checkpointIntegrationWindowG1S': self.integrationWindowG1S,
            'checkpointIntegrationWindowG2M': self.integrationWindowG2M,
        }
        pars.update(thresholds)
        self.doublingTime = tDup
        self.stageFractions = fractions
        # Used by the script to decide which surviving cells would still form a colony.
        self.arrestThresholdG2M = pars['damageThresholdForArrestAtG2M']
        return pars

    def _mitoticCatastropheLethality(self):
        """q in p(MitoticCatastrophe) = 1 - (1 - q)^misrepaired.

        Either given directly as `q`, or, more readably, as the number of misrejoined DSB at which
        the probability reaches one half. With mode = per_mitosis the draw is repeated at each G2
        exit, which is equivalent to multiplying the misrejoin count by the number of mitoses, so
        that half-lethality figure is reached at fewer misrejoins than it names; with
        mode = per_misrejoin it means exactly what it says.
        """
        hasQ = self._p.has_option('mitotic_catastrophe', 'q')
        hasHalf = self._p.has_option('mitotic_catastrophe', 'misrejoins_at_half_lethality')
        if hasQ and hasHalf:
            raise ConfigError("[mitotic_catastrophe] give either q or misrejoins_at_half_lethality, "
                              "not both")
        if hasQ:
            q = self._get('mitotic_catastrophe', 'q', float)
            if not 0.0 <= q <= 1.0:
                raise ConfigError(f"[mitotic_catastrophe] q must be between 0 and 1, got {q}")
            self.misrejoinsAtHalfLethality = (np.log(0.5) / np.log(1.0 - q)) if 0 < q < 1 else float('nan')
            return q
        if hasHalf:
            m = self._positive('mitotic_catastrophe', 'misrejoins_at_half_lethality')
            self.misrejoinsAtHalfLethality = m
            return 1.0 - 0.5 ** (1.0 / m)
        raise ConfigError("[mitotic_catastrophe] needs q or misrejoins_at_half_lethality")

    # ------------------------------------------------------------- reporting

    def describe(self):
        """The configuration as report lines, so a result can be traced back to its inputs."""
        lines = [f"Configuration file: {self.path}"]
        for section in self._p.sections():
            lines.append(f"[{section}]")
            for key, value in self._p.items(section):
                lines.append(f"  {key} = {value}")
        return lines
