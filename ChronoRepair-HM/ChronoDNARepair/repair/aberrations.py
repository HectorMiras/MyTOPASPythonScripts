#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Chromosome-aberration classification from the junctions a repair run produced. -- HM

WHAT THIS IS. Given the break ends a cell carried, which of them were joined to which, and which
were left unrejoined, this rebuilds the resulting chromosomes and classifies them: multicentrics,
rings and excess acentric fragments. A cell is scored unviable if it carries any of the three.

ORIGIN OF THE RULES, AND WHAT IS AND IS NOT BORROWED. The classification rules, the companion-
fragment bookkeeping and the 3 Mbp default for a 'large' fragment follow MEDRAS's
`analyzeAberrations.py` (S. McMahon, simplified BSD licence), and the comparison in
`docs/comparativa_chronorepair_medras_damaris.md` calls this proposal P4. **No code is imported.**
This is an original implementation against our own data structures, for three concrete reasons:

- That module is written as a report generator, not a library: it computes the aberration counts as
  locals inside `doRepair` and only prints them, returning the fragment lists instead.
- It expects its own break format and a module-level global for the size threshold, so using it
  would mean either patching it, which breaks the licence's "unmodified" cleanliness, or wrapping it
  in a translation layer as large as this file.
- Its fragment-splicing loop carries state we do not need. Our break ends already know their
  chromosome, their base pair and which DSB they came from, which turns the whole reconstruction
  into a union-find over segments (see `Classify`), with no splicing at all.

WHAT IT ASSUMES, all of it visible and none of it fitted here:

- **The centromere sits at the midpoint of each chromosome** (`centromerePosition`, default 0.5).
  Telling a dicentric from a translocation depends on this. Real centromere positions per chromosome
  would be a strict improvement and are not in the SDD header.
- **`StrandID` names the side of the cut.** The two ends of one DSB come from the two strands of the
  damage map (`RunManager.InitializeNewTracks` sets `StrandID = iCo`), which is not the same thing as
  the two sides of the break. The mapping here is a convention, uniform over every DSB, which is what
  keeps the topology consistent: a junction between the 'left' end of one DSB and the 'right' end of
  another then yields a well-defined rearrangement. See `_SideOfEnd`.
- **A fragment counts as an aberration only above `largeFragmentSizeMbp`.** This is the parameter
  with by far the most leverage in the whole mode: on the measured spectrum of genomic separations it
  moves the predicted survival between ~0.001 (any deletion counts) and ~0.77 (only dicentrics
  count). It replaces `q`; it does not abolish it. Say so next to any result.
"""

import numpy as np


class BreakEnd:
    """One end of one DSB, as the aberration pass needs to see it.

    chromosome: 1-based chromosome id, as BeTrack.ChromosomeID carries it.
    position:   position along that chromosome in Mbp.
    side:       0 or 1, which side of the cut this end is. See the module docstring.
    cutId:      identifies the cut; the two ends of one DSB share it. BeTrack.DSBid, normally, but
                a relocated end gets a fresh one because it lands at a new locus.
    """

    __slots__ = ('chromosome', 'position', 'side', 'cutId')

    def __init__(self, chromosome, position, side, cutId):
        self.chromosome = int(chromosome)
        self.position = float(position)
        self.side = int(side)
        self.cutId = cutId

    def __repr__(self):
        return (f'BreakEnd(chr={self.chromosome}, pos={self.position:.4f} Mbp, '
                f'side={self.side}, cut={self.cutId})')


class Karyotype:
    """Chromosome sizes in Mbp, with the centromere at a fixed fraction of each.

    sizes is taken exactly as `DamageToDNA.Chromosomesizes` provides it: a list whose element 0 is
    the NUMBER of chromosomes and whose elements 1..n are the sizes in Mbp, so that a 1-based
    ChromosomeID indexes it directly. A plain list of sizes is also accepted, in which case a leading
    count is synthesised, so that callers that build a karyotype by hand need not know the quirk.
    """

    def __init__(self, sizes, centromerePosition=0.5):
        sizes = list(sizes)
        if len(sizes) > 1 and abs(sizes[0] - (len(sizes) - 1)) < 1e-9:
            self._sizes = [float(s) for s in sizes]      # already count-first
        else:
            self._sizes = [float(len(sizes))] + [float(s) for s in sizes]
        if not 0.0 < float(centromerePosition) < 1.0:
            raise ValueError('centromerePosition must lie strictly between 0 and 1, got '
                             f'{centromerePosition}')
        self.centromerePosition = float(centromerePosition)

    @property
    def nChromosomes(self):
        return len(self._sizes) - 1

    def Size(self, chromosome):
        """Size of a 1-based chromosome id, in Mbp."""
        if not 1 <= chromosome <= self.nChromosomes:
            raise KeyError(f'chromosome {chromosome} outside 1..{self.nChromosomes}')
        return self._sizes[chromosome]

    def Centromere(self, chromosome):
        """Position of the centromere along a 1-based chromosome id, in Mbp."""
        return self.centromerePosition * self.Size(chromosome)


class AberrationCounts:
    """What one cell's karyotype came to.

    The three that decide viability:
      multicentrics    linear or ring chromosomes carrying two or more centromeres
      rings            rings that would be scored as such
      excessFragments  large acentric linear fragments beyond those that merely accompany a
                       multicentric or a ring

    The rest are reported because they are what the three are built from, and because a run that
    produces no aberrations at all should be distinguishable from one that was never classified.
    """

    __slots__ = ('multicentrics', 'rings', 'excessFragments', 'normalChromosomes',
                 'acentricFragments', 'largeAcentricFragments', 'centricRings', 'acentricRings',
                 'largeAcentricRings', 'multicentricRings', 'nFragments', 'nJunctions',
                 'nFreeEnds')

    def __init__(self, **kwargs):
        for name in self.__slots__:
            setattr(self, name, int(kwargs.get(name, 0)))

    @property
    def totalAberrations(self):
        return self.multicentrics + self.rings + self.excessFragments

    @property
    def viable(self):
        return self.totalAberrations == 0

    def AsDict(self):
        d = {name: getattr(self, name) for name in self.__slots__}
        d['totalAberrations'] = self.totalAberrations
        d['viable'] = self.viable
        return d

    def __repr__(self):
        return (f'AberrationCounts(multicentrics={self.multicentrics}, rings={self.rings}, '
                f'excessFragments={self.excessFragments}, viable={self.viable})')


class _Segments:
    """Union-find over the chromosome segments that the cuts leave behind.

    Why union-find and not the fragment splicing MEDRAS does: every segment has exactly two ports,
    its left and right boundary, and every junction consumes two ports, so each connected component
    has maximum degree 2 and is therefore either a path or a cycle. Nothing about the ORDER of the
    segments along a rearranged chromosome affects any of the counts below, only which segments share
    a component, how many ports of it are free, how many centromeres it carries and how long it is.
    Union-find gives exactly those and cannot get the order wrong because it never computes one.
    """

    def __init__(self):
        self._parent = {}
        self._free = {}
        self._centromeres = {}
        self._length = {}

    def Add(self, key, length, hasCentromere):
        self._parent[key] = key
        self._free[key] = 2                      # both ports free until a junction takes one
        self._centromeres[key] = 1 if hasCentromere else 0
        self._length[key] = float(length)

    def Find(self, key):
        root = key
        while self._parent[root] != root:
            root = self._parent[root]
        while self._parent[key] != root:         # path compression
            self._parent[key], key = root, self._parent[key]
        return root

    def Join(self, keyA, keyB):
        """Consume one port on each side and merge the two components."""
        rootA, rootB = self.Find(keyA), self.Find(keyB)
        if rootA == rootB:
            self._free[rootA] -= 2               # the component closed on itself: a ring
            return
        self._parent[rootB] = rootA
        self._free[rootA] += self._free[rootB] - 2
        self._centromeres[rootA] += self._centromeres[rootB]
        self._length[rootA] += self._length[rootB]

    def Components(self):
        """(freePorts, centromeres, lengthMbp) per connected component."""
        out = []
        for key in self._parent:
            if self.Find(key) == key:
                out.append((self._free[key], self._centromeres[key], self._length[key]))
        return out


def _SideOfEnd(strandID):
    """Map a BeTrack's StrandID onto which side of the cut the end is. -- HM

    The damage map keys the two strand lesions of a DSB as 1 and 2, and the repair model treats those
    two tracks as the break's two ends. Strand is not side, so this is a convention; what matters is
    that it is the SAME convention for every DSB, which makes a junction between the ends of two
    different cuts a well-defined rearrangement. With a uniform convention both outcomes a pair of
    cuts on one chromosome can give -- the interstitial deletion and the ring of the piece between
    them -- do arise, each from one of the two ways of pairing the four ends.
    """
    return 0 if int(strandID) == 1 else 1


def Classify(karyotype, junctions, freeEnds=(), largeFragmentSizeMbp=3.0):
    """Rebuild the chromosomes and count the aberrations.

    junctions: pairs (endA, endB) of BreakEnd, one per junction actually formed.
    freeEnds:  BreakEnd still unrejoined when the cell was scored.
    Returns an AberrationCounts.

    A chromosome carrying no cut at all is not represented: it contributes one normal chromosome and
    nothing else, so it cannot change any of the three counts, and building 46 untouched segments per
    cell would dominate the cost for nothing.
    """
    largeFragmentSizeMbp = float(largeFragmentSizeMbp)
    allEnds = [e for pair in junctions for e in pair] + list(freeEnds)
    if not allEnds:
        return AberrationCounts()

    # ---- 1. The cuts, chromosome by chromosome, in genomic order.
    cutsByChromosome = {}
    for end in allEnds:
        # The two ends of one DSB sit a few base pairs apart, not at the same base pair, so a cut has
        # two candidate positions. The smaller is taken, deterministically; they differ by less than
        # the base-pair resolution of anything downstream.
        cuts = cutsByChromosome.setdefault(end.chromosome, {})
        if end.cutId not in cuts or end.position < cuts[end.cutId]:
            cuts[end.cutId] = end.position
    cutOrder = {}            # (chromosome, cutId) -> index of the cut along that chromosome
    for chromosome, cuts in cutsByChromosome.items():
        for index, cutId in enumerate(sorted(cuts, key=lambda c: (cuts[c], str(c)))):
            cutOrder[(chromosome, cutId)] = index

    # ---- 2. The segments those cuts leave behind, with centromere and length.
    segments = _Segments()
    for chromosome, cuts in cutsByChromosome.items():
        size = karyotype.Size(chromosome)
        centromere = karyotype.Centromere(chromosome)
        # Positions can sit a few base pairs outside [0, size] when a lesion spans the telomere.
        bounds = [0.0] + sorted(min(max(p, 0.0), size) for p in cuts.values()) + [size]
        for index in range(len(bounds) - 1):
            start, stop = bounds[index], bounds[index + 1]
            segments.Add((chromosome, index), stop - start, start < centromere <= stop)

    # ---- 3. Every junction consumes one port on each of the two segments it joins.
    # Side 0 is the piece to the LEFT of the cut, so the junction takes that piece's right-hand
    # port; side 1 is the piece to its right. Both map onto the same segment index arithmetic:
    # cut number k separates segment k from segment k+1.
    def _segmentOf(end):
        index = cutOrder[(end.chromosome, end.cutId)]
        return (end.chromosome, index if end.side == 0 else index + 1)

    nJunctions = 0
    for endA, endB in junctions:
        segments.Join(_segmentOf(endA), _segmentOf(endB))
        nJunctions += 1

    # ---- 4. Classify each component. Maximum degree 2, so a component with no free port is a ring
    # and one with two free ports is linear.
    counts = dict(nJunctions=nJunctions, nFreeEnds=len(freeEnds))
    normal = acentric = largeAcentric = multicentricLinear = 0
    centricRings = acentricRings = largeAcentricRings = multicentricRings = 0
    components = segments.Components()
    for freePorts, centromeres, length in components:
        isRing = freePorts <= 0
        if isRing:
            if centromeres >= 2:
                multicentricRings += 1
            elif centromeres == 1:
                centricRings += 1
            else:
                acentricRings += 1
                if length >= largeFragmentSizeMbp:
                    largeAcentricRings += 1
        else:
            if centromeres >= 2:
                multicentricLinear += 1
            elif centromeres == 1:
                normal += 1
            else:
                acentric += 1
                if length >= largeFragmentSizeMbp:
                    largeAcentric += 1

    # ---- 5. The three counts that decide viability.
    #
    # Each of these corrections exists because one rearrangement shows up as several objects, and
    # counting the objects would count the aberration more than once:
    #
    # - A dicentric is formed together with an acentric fragment, its reciprocal product. Scoring
    #   both would double the yield, so the fragments are reduced by the number of multicentrics.
    # - A centric ring likewise comes with an acentric fragment, and an acentric ring can only have
    #   arisen alongside something else, hence the two reductions below.
    multicentrics = multicentricLinear + multicentricRings
    rings = centricRings + max(0, largeAcentricRings - centricRings)
    excessFragments = max(0, largeAcentric - multicentrics - rings)

    counts.update(multicentrics=multicentrics, rings=rings, excessFragments=excessFragments,
                  normalChromosomes=normal, acentricFragments=acentric,
                  largeAcentricFragments=largeAcentric, centricRings=centricRings,
                  acentricRings=acentricRings, largeAcentricRings=largeAcentricRings,
                  multicentricRings=multicentricRings, nFragments=len(components))
    return AberrationCounts(**counts)


def EndFromTrack(betrack, chromosomeSizes=None):
    """Build a BreakEnd from a BeTrack, honouring a relocation if one was drawn. -- HM

    A rejoining failure (p_fail_isolated, or foci_cycle's declared failure with
    reassignChromosomeOnFailure) relocates the ends, so the junction lands at a new locus. When
    RunManager has drawn one it stores it on the track as RelocatedChromosomeID / RelocatedBasePairID
    / RelocatedCutId, and that is what is used here. Without a relocation the track's own
    coordinates are used, which is every end in a default run.
    """
    chromosome = getattr(betrack, 'RelocatedChromosomeID', None)
    if chromosome is None:
        chromosome = betrack.ChromosomeID
        basepair = betrack.BasePairID
        # CutId, not DSBid: see RunManager.InitializeNewTracks. DSBid is reused over a protracted
        # run, so using it here merged unrelated cuts and turned restored chromosomes into rings
        # (measured: 31 of 159 junctions closed a component, 12-20 spurious rings per cell).
        cutId = getattr(betrack, 'CutId', None)
        if cutId is None:
            cutId = betrack.DSBid
    else:
        basepair = betrack.RelocatedBasePairID
        cutId = getattr(betrack, 'RelocatedCutId', ('reloc', id(betrack)))
    return BreakEnd(chromosome, basepair / 1.0e6, _SideOfEnd(betrack.StrandID), cutId)
