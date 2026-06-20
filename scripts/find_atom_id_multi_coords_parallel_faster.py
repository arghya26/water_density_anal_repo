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
import warnings
warnings.filterwarnings("ignore", category=SyntaxWarning)

# === Configuration ===
topology_file = "../system_no_water.top"
trajectory_file = "../md003_autoimage.nc"
output_dir = "coord_outputs"
os.makedirs(output_dir, exist_ok=True)

# Toggle: load trajectory into memory (faster but RAM-intensive)
in_memory = False

# Settings
distance_cutoff = 1.4  # Angstrom
check_exact_match = False
exact_match_tolerance = 0.01
generate_pdb = False
batch_write_size = 5000  # Batch write every N matches
max_workers = min(8, os.cpu_count())  # Adjust for your CPU

# === Target Coordinates ===
target_coords_list = [
    ("Watsite_29", np.array([-4.483, -5.250, -6.317])),
    ("Watsite_30", np.array([3.312, -5.281, -3.344])),
    ("Watsite_31", np.array([-8.464, 5.536, -1.036])),
    ("Watsite_32", np.array([10.096, -8.750, 3.788])),
    ("Watsite_33", np.array([0.333, 3.389, 3.583])),
    ("Watsite_34", np.array([4.083, 2.217, 9.717])),
    ("Watsite_35", np.array([-5.207, -9.337, 10.880])),
    ("Watsite_36", np.array([5.281, -10.438, 11.594])),
    ("Watsite_37", np.array([12.477, 0.523, 14.977])),
    ("Watsite_38", np.array([-0.125, -6.312, -5.250])),
    ("Watsite_39", np.array([-10.194, -0.194, 0.194])),
    ("Watsite_40", np.array([7.750, -10.667, 4.292])),
    ("Watsite_41", np.array([-2.083, -1.250, 4.972])),
    ("Watsite_42", np.array([9.667, -10.833, 12.000])),
    ("Watsite_43", np.array([16.477, -7.295, 15.750])),
    ("Watsite_44", np.array([15.800, -5.200, 17.200])),
    ("Watsite_45", np.array([-4.250, -7.036, 10.107])),
    ("Watsite_46", np.array([8.650, -4.400, 15.750])),
    ("Watsite_47", np.array([-8.519, 10.173, -10.750])),
    ("Watsite_48", np.array([-10.295, 13.523, -9.477])),
    ("Watsite_49", np.array([5.750, -3.188, -0.312])),
    ("Watsite_50", np.array([-8.750, 3.750, 1.250])),
    ("Watsite_51", np.array([11.250, -14.250, 11.250]))
]

# === Worker Function ===
def process_coordinate(label_coord_tuple):
    label, target_coords = label_coord_tuple
    tqdm.write(f"[{label}] Starting...")

    u = mda.Universe(topology_file, trajectory_file, in_memory=in_memory)
    water_oxygens = u.select_atoms("resname WAT and name O")
    oxygen_indices = water_oxygens.indices
    target_coords = target_coords.reshape(1, 3)  # For broadcasting

    coord_csv = os.path.join(output_dir, f"{label}_matches.csv")
    coord_out = os.path.join(output_dir, f"{label}_matches.out")

    csv_buffer = []
    out_buffer = []

    with open(coord_csv, "w", newline="") as csvfile, open(coord_out, "w") as outfile:
        writer = csv.writer(csvfile)
        writer.writerow(["Frame", "Residue ID"])
        outfile.write(f"Frame       Residue ID ({label})\n")

        for ts in u.trajectory:
            if ts.frame % 10000 == 0:
                tqdm.write(f"[{label}] Frame {ts.frame}")

            positions = ts.positions[oxygen_indices]
            dists = np.linalg.norm(positions - target_coords, axis=1)
            matched_indices = np.where(dists <= distance_cutoff)[0]

            if check_exact_match:
                close_match = np.where(np.all(np.isclose(positions, target_coords, atol=exact_match_tolerance), axis=1))[0]
                matched_indices = np.unique(np.concatenate([matched_indices, close_match]))

            if matched_indices.size > 0:
                for idx in matched_indices:
                    res_id = water_oxygens[idx].resid
                    csv_buffer.append([ts.frame + 1, res_id])
                    out_buffer.append(f"{ts.frame + 1:5d}          {res_id}\n")

            if len(csv_buffer) >= batch_write_size:
                writer.writerows(csv_buffer)
                outfile.writelines(out_buffer)
                csv_buffer.clear()
                out_buffer.clear()

        # Final flush
        if csv_buffer:
            writer.writerows(csv_buffer)
        if out_buffer:
            outfile.writelines(out_buffer)

    tqdm.write(f"[{label}] Done.")

# === Parallel Execution ===
if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=max_workers) as executor:
        list(tqdm(executor.map(process_coordinate, target_coords_list), total=len(target_coords_list), desc="Total Sites"))
