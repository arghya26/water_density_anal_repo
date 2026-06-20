# Detailed Workflow Walkthrough

This document expands on the README with a concrete, replica-by-replica example. It assumes you have N independent MD replicas of the same system (RNA, protein, or complex) in Amber format.

## 0. Inputs you need

| Input | Description |
|-------|-------------|
| `<system>.top` | Amber topology (parm7) |
| `md0XX.nc` | trajectory for each replica (NetCDF) |
| solute residue range | e.g. `:1-32` for a 32-residue RNA |

## 1. Per-replica grid density (CPPTRAJ)

For **each** replica, copy `cpptraj/watden.in`, edit the `parm`, `trajin`, and residue selections, and run:

```bash
cpptraj -i watden_rep1.in
```

Key line:

```
grid wat.grid 100 0.5 100 0.5 100 0.5 :WAT@O pdb wat_grid_50_new.pdb max .5
```

- `100 0.5` (×3): 100 bins of 0.5 Å along each axis → a 50 Å cube centered on the system.
- `:WAT@O`: only water oxygens are histogrammed.
- `max .5`: write only grid points with density ≥ 50% of the maximum (the high-occupancy hydration shell). The occupancy column in the PDB is the normalized density.

Rename the output per replica, e.g. `wat_grid_50_new_rep1.pdb`.

## 2. Remove HETATM

```bash
for i in 1 2 3; do
  grep -v "^HETATM" wat_grid_50_new_rep${i}.pdb > noHETATM_wat_grid_50_new_rep${i}.pdb
done
```

Each line is now one water site:

```
ATOM      8  XX GRID     8      13.250 -14.750  -8.750  0.52  0.00
```
Columns: record · atom# · name(`XX`) · resname(`GRID`) · res# · X · Y · Z · occupancy · 0.00

## 3. Consensus sites (intra + inter replica)

```bash
python scripts/find_wat_sites_intra-inter_with_worked.py \
    noHETATM_wat_grid_50_new_rep1.pdb \
    noHETATM_wat_grid_50_new_rep2.pdb \
    noHETATM_wat_grid_50_new_rep3.pdb \
    > consensus_water_sites.txt
```

- Points within **1.4 Å** of each other are grouped into one site, whether they come from the same file (intra) or different files (inter).
- Each `Average XYZ : ATOM Match<n> ...` line gives the representative coordinate for that site.
- Sites supported by multiple replicas are your most reproducible hydration sites.

Pull the `Average XYZ` coordinates of the sites you want to track forward.

## 4. Water identity per site (per frame)

> **⚠️ Use the autoimaged `.nc` trajectory.** The site coordinates come from the
> `autoimage origin` reference frame in `watden.in` (Step 1). The trajectory passed
> to these scripts **must be imaged the same way** (e.g. `md005_autoimage.nc`), or the
> waters and the grid sites will be in different frames of reference and the 1.4 Å test
> will return wrong/empty matches. Create it first with:
> ```
> parm system.top
> trajin md005.nc
> autoimage origin
> trajout md005_autoimage.nc
> ```

Edit the `Configuration` and `target_coords_list` blocks in
`scripts/find_atom_id_multi_coords_parallel.py` (or `..._faster.py`), then:

```bash
python scripts/find_atom_id_multi_coords_parallel_faster.py
```

For every site and every frame, water oxygens within `distance_cutoff` (1.4 Å) are recorded:

```
coord_outputs/Watsite_4_matches.out
coord_outputs/Watsite_4_matches.csv
```

`.out` format:

```
Frame       Residue ID (Watsite_4)
   12          1532
   13          1532
   55           987
```

### Which Step-4 script?

- **`find_atom_id_multi_coords_parallel.py`** — straightforward per-atom loop; one process per site. Easiest to read and modify.
- **`find_atom_id_multi_coords_parallel_faster.py`** — vectorized NumPy distance over all oxygens at once, buffered batch writes (`batch_write_size`), worker cap `min(8, os.cpu_count())`, optional `in_memory`. Use this for 100k+ frames.

## 5. Unique residues per site

```bash
cd coord_outputs
python ../scripts/find_unique_residueID_frames.py
```

Produces `unique_ids_<site>.txt` per site:

```
Residue Analysis Report for Watsite_4_matches.out
==================================================

Total unique residues: 6
Unique IDs: 211,987,1003,1532,1900,2044

Top 5 Residues by Frame Occurrence:
1. Residue 1532 (8421 frames)
   Frames: 1-120,140-160,...
```

This tells you **which actual water molecules** occupy a site and **for how long** — i.e. whether a single water sits there persistently or many waters exchange.

## 6. Frames common to all sites

```bash
cd coord_outputs
python ../scripts/find_common_frames_with_totalcount.py
```

`common_frames_15printed.txt` lists frames in which **every** site is occupied at once, with the residue IDs at each. Use these frames to render a single snapshot that shows the **entire hydration network** around the solute in a viewer (PyMOL/VMD/ChimeraX).

## Visualizing

- Load the solute reference (`first.pdb` / `avg_*.pdb` from Step 1) plus the consensus site coordinates as pseudo-atoms.
- Or load a representative common frame (Step 6) of the full trajectory and select the WAT residue IDs reported for each site to show the real waters in place.
