# Updated script that:
# - Loads multiple target coordinates
# - Labels them (Coord_1, Coord_2, ...)
# - Each coordinate is analyzed independently in parallel using concurrent.futures.ProcessPoolExecutor
# - For each coordinate, it checks every frame of the trajectory to see if any water oxygen atom (WAT residue, atom name O) is within a given cutoff distance.
# - Writes separate output files for each coordinate (both .out and .csv)
# - Optimized for large frame counts

import MDAnalysis as mda
import numpy as np
import os
import csv
from tqdm import tqdm
from concurrent.futures import ProcessPoolExecutor

# === Configuration ===
topology_file = "../system_no_water.top"
trajectory_file = "../md005_autoimage.nc"
output_dir = "coord_outputs"
os.makedirs(output_dir, exist_ok=True)

# Target coordinates (label, numpy array)
target_coords_list = [
    ("Watsite_2", np.array([1.679, -0.143, -11.143])),
    ("Watsite_4", np.array([13.250, -14.750, -9.550])),
    ("Watsite_10", np.array([-0.750, 6.950, -1.950])),
    ("Watsite_15", np.array([-8.875, 2.083, 12.583])),
    ("Watsite_17", np.array([-5.750, 10.194, -0.694])),
    ("Watsite_19", np.array([-1.750, -1.250, -12.750])),
    ("Watsite_20", np.array([0.750, -9.750, -12.250])),
    ("Watsite_27", np.array([-1.250, 3.750, 5.932])),
    ("Watsite_28", np.array([1.250, 4.250, 9.750])),
    ("Watsite_30", np.array([1.417, 7.833, 11.833])),
    ("Watsite_32", np.array([2.250, 5.250, 12.250]))
    # Add more as needed
]

# Settings
distance_cutoff = 1.4  # Angstrom
check_exact_match = False  # Optional toggle
exact_match_tolerance = 0.01  # For float comparison
generate_pdb = False  # Optional toggle

## === Coordinate Processor Function ===
def process_coordinate(label_coord_tuple):
    label, target_coords = label_coord_tuple

    print(f"[{label}] Starting processing...")
    ## Create a Universe for this process (separate from others)
    u = mda.Universe(topology_file, trajectory_file)
    water_oxygens = u.select_atoms("resname WAT and name O")

    coord_csv = os.path.join(output_dir, f"{label}_matches.csv")
    coord_out = os.path.join(output_dir, f"{label}_matches.out")

    with open(coord_csv, "w", newline="") as csvfile, open(coord_out, "w") as outfile:
        writer = csv.writer(csvfile)
        writer.writerow(["Frame", "Residue ID"])
        outfile.write(f"Frame       Residue ID ({label})\n")

        ## Loop through each frame in trajectory
        for ts in u.trajectory:
            
            ## Every 10,000 frames, print simple progress update
            if ts.frame % 10000 == 0:
                print(f"[{label}] Reached frame {ts.frame}")

            matches = []
            
            ## Check each water oxygen against the target coordinate
            for atom in water_oxygens:
                dist = np.linalg.norm(atom.position - target_coords)
                if dist <= distance_cutoff:
                    matches.append(atom)

                ## Optional: exact coordinate match
                if check_exact_match and np.allclose(atom.position, target_coords, atol=exact_match_tolerance):
                    matches.append(atom)

            ## Write results for any matches in this frame
            if matches:
                for match_atom in matches:
                    res_id = match_atom.resid
                    writer.writerow([ts.frame + 1, res_id])
                    outfile.write(f"{ts.frame + 1:5d}          {res_id}\n")

                ## Optional PDB output of matched waters for this frame
                if generate_pdb:
                    pdb_filename = os.path.join(output_dir, f"{label}_frame_{ts.frame + 1}.pdb")
                    with mda.Universe(topology_file, trajectory_file) as single_u:
                        single_u.trajectory[ts.frame]  # Go to that frame
                        match_resids = list(set(atom.resid for atom in matches))
                        atoms_to_write = single_u.select_atoms(
                            "resname WAT and name O and (" + " or ".join(f"resid {r}" for r in match_resids) + ")"
                        )
                        atoms_to_write.write(pdb_filename)

## === Run the script in parallel ===
if __name__ == "__main__":

    # Each process will handle one coordinate independently
    with ProcessPoolExecutor(max_workers=len(target_coords_list)) as executor:
        executor.map(process_coordinate, target_coords_list)