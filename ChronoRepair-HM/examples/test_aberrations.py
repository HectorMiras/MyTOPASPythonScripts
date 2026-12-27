#!/usr/bin/env python3
"""Synthetic checks for ChronoDNARepair.repair.aberrations. -- HM

Configurations whose outcome is known by inspection, so that the classification is validated before
it is ever connected to the simulator. Run:

    ../venv/bin/python examples/test_aberrations.py
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))

from ChronoDNARepair.repair.aberrations import BreakEnd, Karyotype, Classify

# Two chromosomes of 100 Mbp, centromere at 50 Mbp.
KARYOTYPE = Karyotype([100.0, 100.0], centromerePosition=0.5)


def ends(chromosome, position, cutId):
    """The two ends of one cut: side 0 is the piece to its left, side 1 the piece to its right."""
    return (BreakEnd(chromosome, position, 0, cutId),
            BreakEnd(chromosome, position, 1, cutId))


CASES = []


def case(name, junctions, freeEnds, **expected):
    CASES.append((name, junctions, freeEnds, expected))


# 1. A correct rejoin restores the chromosome.
a0, a1 = ends(1, 30.0, 'A')
case('correct rejoin', [(a0, a1)], [],
     multicentrics=0, rings=0, excessFragments=0, viable=True, normalChromosomes=1)

# 2. Reciprocal interchromosomal exchange, breaks on OPPOSITE sides of the centromere:
#    one dicentric plus its acentric fragment, scored as one aberration.
a0, a1 = ends(1, 30.0, 'A')
b0, b1 = ends(2, 70.0, 'B')
case('reciprocal exchange, opposite sides -> dicentric', [(a0, b1), (a1, b0)], [],
     multicentrics=1, rings=0, excessFragments=0, viable=False, largeAcentricFragments=1)

# 3. The same exchange with both breaks on the SAME side of the centromere: a balanced
#    translocation, two monocentric chromosomes, no aberration.
a0, a1 = ends(1, 30.0, 'A')
b0, b1 = ends(2, 30.0, 'B')
case('reciprocal exchange, same side -> translocation', [(a0, b1), (a1, b0)], [],
     multicentrics=0, rings=0, excessFragments=0, viable=True, normalChromosomes=2)

# 4. Interstitial deletion of 10 Mbp: the excised piece is a large acentric fragment.
a0, a1 = ends(1, 30.0, 'A')
b0, b1 = ends(1, 40.0, 'B')
case('interstitial deletion, 10 Mbp', [(a0, b1)], [a1, b0],
     multicentrics=0, rings=0, excessFragments=1, viable=False)

# 5. The same deletion 200 bp long: below the size threshold, no aberration.
a0, a1 = ends(1, 30.0, 'A')
b0, b1 = ends(1, 30.0002, 'B')
case('interstitial deletion, 200 bp', [(a0, b1)], [a1, b0],
     multicentrics=0, rings=0, excessFragments=0, viable=True)

# 6. The excised piece closing on itself: an acentric ring.
a0, a1 = ends(1, 30.0, 'A')
b0, b1 = ends(1, 40.0, 'B')
case('acentric ring', [(a1, b0)], [a0, b1],
     multicentrics=0, rings=1, viable=False, acentricRings=1)

# 7. A ring spanning the centromere: a centric ring.
a0, a1 = ends(1, 30.0, 'A')
b0, b1 = ends(1, 70.0, 'B')
case('centric ring', [(a1, b0)], [a0, b1],
     multicentrics=0, rings=1, viable=False, centricRings=1)

# 8. An unrejoined break on its own: the chromosome is in two pieces, one of them a large acentric
#    fragment. A cell entering mitosis with an open DSB is not viable.
a0, a1 = ends(1, 30.0, 'A')
case('unrejoined break', [], [a0, a1],
     multicentrics=0, rings=0, excessFragments=1, viable=False)

# 9. Nothing at all.
case('no damage', [], [], multicentrics=0, rings=0, excessFragments=0, viable=True)

# 10. Three cuts, two correct rejoins and one deletion: the correct ones must not contribute.
a0, a1 = ends(1, 10.0, 'A')
b0, b1 = ends(1, 30.0, 'B')
c0, c1 = ends(1, 40.0, 'C')
case('two correct rejoins plus one deletion', [(a0, a1), (b0, c1)], [b1, c0],
     multicentrics=0, rings=0, excessFragments=1, viable=False)


def main():
    failures = 0
    for name, junctions, freeEnds, expected in CASES:
        got = Classify(KARYOTYPE, junctions, freeEnds, largeFragmentSizeMbp=3.0)
        bad = {k: (v, getattr(got, k) if k != 'viable' else got.viable)
               for k, v in expected.items()
               if (got.viable if k == 'viable' else getattr(got, k)) != v}
        if bad:
            failures += 1
            print(f'FAIL  {name}')
            for k, (want, have) in bad.items():
                print(f'        {k}: expected {want}, got {have}')
            print(f'        full: {got.AsDict()}')
        else:
            print(f'ok    {name}  ->  {got}')
    print()
    if failures:
        print(f'{failures} of {len(CASES)} cases FAILED')
        return 1
    print(f'all {len(CASES)} cases pass')
    return 0


if __name__ == '__main__':
    sys.exit(main())
