# -*- coding: utf-8 -*-
# This script checks for similar atoms within a single PDB file and across multiple PDB files.
import os
import sys
import numpy as np

# Parse the PDB file and extract atom number, XYZ coordinates, and occupancy
def parse_pdb(pdb_file):
    atoms = []
    with open(pdb_file, 'r') as f:
        for line in f:
            if line.startswith("ATOM"):
                atom_number = int(line[6:11].strip())
                x = float(line[30:38].strip())
                y = float(line[38:46].strip())
                z = float(line[46:54].strip())
                occupancy = float(line[54:60].strip())  # Parse occupancy value
                atoms.append((pdb_file, atom_number, np.array([x, y, z]), occupancy, line.strip()))
    return atoms

# Compare atoms and group by XYZ coordinates with a given tolerance
def compare_atoms(pdb_files, tolerance=1.4):
    all_atoms = []

    # Parse each PDB file
    for pdb_file in pdb_files:
        atoms = parse_pdb(pdb_file)
        all_atoms.extend(atoms)

    # Group atoms with similar XYZ coordinates
    matches = []
    matched_atoms = set()  # Keep track of already matched atoms

    for i, (file1, atom_num1, coord1, occupancy1, line1) in enumerate(all_atoms):
        if i in matched_atoms:
            continue
        current_match = [(file1, atom_num1, coord1, occupancy1, line1)]
        matched_atoms.add(i)

        for j, (file2, atom_num2, coord2, occupancy2, line2) in enumerate(all_atoms):
            if j in matched_atoms or i == j:
                continue
            if np.linalg.norm(coord1 - coord2) <= tolerance:
                current_match.append((file2, atom_num2, coord2, occupancy2, line2))
                matched_atoms.add(j)

        # Check for further matches within the current match
        for k, (file3, atom_num3, coord3, occupancy3, line3) in enumerate(all_atoms):
            if k in matched_atoms or k in [m[1] for m in current_match]:
                continue
            if any(np.linalg.norm(coord - coord3) <= tolerance for _, _, coord, _, _ in current_match):
                current_match.append((file3, atom_num3, coord3, occupancy3, line3))
                matched_atoms.add(k)

        if len(current_match) > 1:
            matches.append(current_match)

    # Output the grouped matches in the desired format, and calculate average XYZ and occupancy
    for match_num, match in enumerate(matches, start=1):
        print(f"Match {match_num}:")
        x_coords, y_coords, z_coords, occupancies = [], [], [], []

        for file, atom_num, coord, occupancy, line in match:
            print(f"{file} {line}")
            x_coords.append(coord[0])
            y_coords.append(coord[1])
            z_coords.append(coord[2])
            occupancies.append(occupancy)

        # Calculate and print average XYZ and occupancy
        avg_x = np.mean(x_coords)
        avg_y = np.mean(y_coords)
        avg_z = np.mean(z_coords)
        avg_occupancy = np.mean(occupancies)
        #print(f"Average XYZ : Match {match_num} ATOM Match XX GRID {avg_x:.3f} {avg_y:.3f} {avg_z:.3f} {avg_occupancy:.3f} 0.00")
        print(f"Average XYZ : ATOM Match{match_num}  XX GRID {avg_x:.3f}  {avg_y:.3f}  {avg_z:.3f}  {avg_occupancy:.3f} 0.00")
        print()

if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: script.py file1.pdb file2.pdb ...")
        sys.exit(1)
    
    pdb_files = sys.argv[1:]
    compare_atoms(pdb_files, tolerance=1.4)
