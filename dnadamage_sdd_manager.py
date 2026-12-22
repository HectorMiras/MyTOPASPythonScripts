import pandas as pd
import numpy as np
import re
import os
import random
import sys
import matplotlib.pyplot as plt


# Add ChronoRepair-HM paths
current_dir = os.path.dirname(os.path.abspath(__file__))
chrono_dir = os.path.join(current_dir, 'ChronoRepair-HM')
sys.path.insert(0, chrono_dir)
chrono_dna_dir = os.path.join(chrono_dir, 'ChronoDNARepair')
sys.path.insert(0, chrono_dna_dir)

try:
    from ChronoDNARepair.induction.damage import DamageToDNA
except ImportError:
    print("Warning: ChronoDNARepair module not found. Make sure ChronoRepair-HM is properly installed.")



# Helper function to get numbered directories
def get_numbered_dirs(path):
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

def select_run_dirs(damagepath='', maxruns=0, random_sampling=True, seed=None):
    """Pick the run directories to process, so that several analyses can share one selection.

    Returns the directory NAMES (not paths), keeping only those that hold both DNADamage_sdd.txt
    and DNADamage.phsp with a non-empty SDD file, then sampling and truncating to maxruns.

    Pass the result to process_multirun_dnadamage(run_dirs=...) and use it to build the run paths
    for any other per-run quantity, so damage and dose refer to the SAME runs. With each caller
    sampling on its own, a damage figure and a dose figure in the same table come from different
    subsets whenever maxruns is below the number of runs available.

    seed makes the selection reproducible; None keeps the previous behaviour.
    """
    listOfAvailableDirs = []
    for dir_name in get_numbered_dirs(damagepath):
        newpath = os.path.join(damagepath, dir_name)
        files = os.listdir(newpath)
        if 'DNADamage_sdd.txt' in files and 'DNADamage.phsp' in files:
            if os.path.getsize(os.path.join(newpath, 'DNADamage_sdd.txt')) > 0:
                listOfAvailableDirs.append(dir_name)

    if len(listOfAvailableDirs) == 0:
        return []

    if random_sampling:
        rng = random.Random(seed) if seed is not None else random
        neworder = rng.sample(listOfAvailableDirs, len(listOfAvailableDirs))
    else:
        neworder = listOfAvailableDirs.copy()

    if maxruns > 0 and maxruns < len(neworder):
        neworder = neworder[:maxruns]
    return neworder


def process_multirun_dnadamage(damagepath='', maxruns=0, dose=-1, random_sampling=True,
                               run_dirs=None, seed=None):
    """
    Process multi-run DNA damage simulations from SDD files
    
    Args:
        damagepath: Path to the parent directory containing run subdirectories
        maxruns: Maximum number of runs to process (default=100, use -1 for all available)
        dose: Target dose to stop at (-1 for all available data)
        random_sampling: Whether to sample runs randomly (default=True)
        run_dirs: Directory names to process, as select_run_dirs returns them. Given, they are used
                  exactly as they are and maxruns, random_sampling and seed are ignored. This is how
                  a caller makes the damage refer to the same runs as its other per-run quantities.
        seed: Seed for the sampling, for a reproducible selection. Ignored when run_dirs is given.
        
    Returns:
        Dictionary containing aggregated damage statistics
    """
    # Define colormap for visualization
    MyColorMap = 'viridis'

    # Initialize damage object
    damage = DamageToDNA()
    
    # Which directories to process: the caller's selection, or make one here as before.
    if run_dirs is not None:
        neworder = list(run_dirs)
        print(f"Processing {len(neworder)} directories given by the caller.")
    else:
        neworder = select_run_dirs(damagepath, maxruns=maxruns,
                                   random_sampling=random_sampling, seed=seed)
        if maxruns > 0 and len(neworder) == maxruns:
            print(f"Processing {maxruns} directories (limited by maxruns).")
        else:
            print(f"Processing all {len(neworder)} available directories.")

    if len(neworder) == 0:
        print("No valid directories found.")
        return None
        
    # Process each directory
    print(f"Number of directories with damage data to process: {len(neworder)}")
    for i, e in enumerate(neworder):
        path = os.path.join(damagepath, e) + '/'
        #print(f"Reading run {i+1}/{len(neworder)}: {e}")
        # Read SDD file and dose
        damage.readSDDAndDose(path)

    # Populate damage object with damage induced
    # Options: getVideo to see how damage is populated track by track (then recalculatePerEachTrack has to be True);
    # stopAtDose to get to certain dose; stopAtTime is only relevant when simulating repair or assigning times to damage
    damage.populateDamages(getVideo=False, stopAtDose=dose, stopAtTime=0.0, recalculatePerEachTrack=False)

    ###############################
    # METHODS TO VISUALIZE DAMAGE #
    ###############################
    # Print damage count
    cell_damagecount = damage.getDamageCount()
    #damage.printDamageCount()
    # Show complexity distribution
    cell_complexitydist= damage.getComplexityDistribution(plot=False)
    for key, value in cell_complexitydist.items():
        cell_damagecount[f'Complexity{key}'] = value


    # Joining damage in a single SDD file
    sddfile = os.path.join(damagepath, 'test.sdd')
    damage.writeSDD(sddfile)

    return cell_damagecount