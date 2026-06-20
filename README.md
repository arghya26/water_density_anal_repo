# Water Density Analysis for Biomolecular MD Simulations

A pipeline to **objectively identify conserved hydration sites** around biomolecules (RNA, protein, protein–ligand complexes, etc.) from Amber molecular dynamics (MD) trajectories, and to track the **identity and lifetime of the water molecules** that occupy those sites.

The workflow combines an Amber **CPPTRAJ** grid-density calculation with a set of lightweight Python tools that turn the resulting water-density grids into a list of high-occupancy hydration sites, then map each site back to the specific water residues and trajectory frames that visit it.

---

## Table of Contents

- [Scientific background](#scientific-background)
- [Pipeline overview](#pipeline-overview)
- [Repository layout](#repository-layout)
- [Requirements](#requirements)
- [Installation](#installation)
- [Step-by-step usage](#step-by-step-usage)
  - [1. Compute the 3D water-density grid (CPPTRAJ)](#1-compute-the-3d-water-density-grid-cpptraj)
  - [2. Strip HETATM records](#2-strip-hetatm-records)
  - [3. Find consensus water sites within / across replicas](#3-find-consensus-water-sites-within--across-replicas)
  - [4. Map each site to water oxygens in every frame](#4-map-each-site-to-water-oxygens-in-every-frame)
  - [5. Extract the unique water residues per site](#5-extract-the-unique-water-residues-per-site)
  - [6. Find frames common to all sites](#6-find-frames-common-to-all-sites)
- [Output files at a glance](#output-files-at-a-glance)
- [Tips and notes](#tips-and-notes)
- [Citing this work](#citing-this-work)
- [License](#license)

---

## Scientific background

Water is not a passive solvent. Specific, long-lived "structural" waters mediate folding, recognition, and catalysis in RNA and proteins. To pinpoint these hydration sites **objectively** (rather than by eye), this pipeline uses a **3D grid-based approach**:

1. The entire trajectory is **voxelized** — space around the solute is divided into a fine 3D grid (here, 0.5 Å spacing).
2. Every water-oxygen visit to each voxel is **counted** across all frames.
3. Only voxels where water spends the **majority of the simulation time** are retained.

Each retained voxel represents the **probability of a water oxygen occupying that point in space** around the RNA/protein. The result is a spatial map of the most persistent hydration sites. Running this across **multiple independent replicas** and keeping only the sites that reproduce gives a robust, replica-consistent set of hydration sites.

---

## Pipeline overview

```
                 Amber MD trajectory(ies)
                 (one per replica: rep1..repN)
                            │
                            ▼
   ┌─────────────────────────────────────────────────┐
   │ 1. CPPTRAJ: watden.in                            │
   │    grid density of WAT@O over the trajectory     │
   │    → wat_grid_50_new.pdb  (one per replica)      │
   └─────────────────────────────────────────────────┘
                            │   (manually remove HETATM lines)
                            ▼
   ┌─────────────────────────────────────────────────┐
   │ 2. noHETATM_wat_grid_50_new_rep{1..N}.pdb        │
   │    XYZ grid point + occupancy per water site     │
   └─────────────────────────────────────────────────┘
                            │
                            ▼
   ┌─────────────────────────────────────────────────┐
   │ 3. find_wat_sites_intra-inter_with_worked.py     │
   │    cluster grid points within & across replicas  │
   │    (1.4 Å tol) → consensus sites + average XYZ   │
   └─────────────────────────────────────────────────┘
                            │  (copy average XYZ of consensus sites)
                            ▼
   ┌─────────────────────────────────────────────────┐
   │ 4. find_atom_id_multi_coords_parallel(_faster).py│
   │    for each site, scan every frame for WAT@O     │
   │    within 1.4 Å → Watsite_*_matches.out / .csv   │
   └─────────────────────────────────────────────────┘
                   │                         │
                   ▼                         ▼
   ┌───────────────────────────┐  ┌──────────────────────────────┐
   │ 5. find_unique_residue    │  │ 6. find_common_frames_with_   │
   │    ID_frames.py           │  │    totalcount.py              │
   │  unique WAT resIDs / site │  │  frames common to ALL sites   │
   │  → unique_ids_*.txt       │  │  → common_frames_*.txt        │
   └───────────────────────────┘  └──────────────────────────────┘
```

---

## Repository layout

```
water_density_anal_repo/
├── README.md
├── LICENSE
├── requirements.txt
├── .gitignore
├── cpptraj/
│   └── watden.in                                  # CPPTRAJ grid-density input
├── scripts/
│   ├── find_wat_sites_intra-inter_with_worked.py  # Step 3: consensus sites
│   ├── find_atom_id_multi_coords_parallel.py      # Step 4: per-site water IDs
│   ├── find_atom_id_multi_coords_parallel_faster.py  # Step 4 (vectorized, batched)
│   ├── find_unique_residueID_frames.py            # Step 5: unique residues / site
│   └── find_common_frames_with_totalcount.py      # Step 6: frames common to all sites
├── examples/
│   ├── wat_grid_50_new.pdb                         # raw CPPTRAJ grid output (with HETATM)
│   ├── noHETATM_wat_grid_50_new_rep1.pdb           # cleaned grid, replica 1
│   ├── noHETATM_wat_grid_50_new_rep2.pdb           # cleaned grid, replica 2
│   └── noHETATM_wat_grid_50_new_rep3.pdb           # cleaned grid, replica 3
└── docs/
    └── WORKFLOW.md                                 # detailed walkthrough
```

---

## Requirements

**For the density grid (Step 1):**
- [AmberTools](https://ambermd.org/) (CPPTRAJ) — any recent version.

**For the Python analysis (Steps 3–6):**
- Python ≥ 3.8
- [MDAnalysis](https://www.mdanalysis.org/) (Step 4 only)
- NumPy
- tqdm (Step 4 only)

Standard-library modules `os`, `sys`, `csv`, `glob`, and `concurrent.futures` are also used (no install needed).

All Python dependencies are listed in [`requirements.txt`](requirements.txt).

---

## Installation

The repository lives at **https://github.com/arghya26/water_density_anal_repo**. Clone it and set up the environment:

```bash
# clone the repository
git clone https://github.com/arghya26/water_density_anal_repo.git
cd water_density_anal_repo

# (recommended) create an isolated environment
python -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate

# install Python dependencies
pip install -r requirements.txt
```

CPPTRAJ is part of AmberTools and is installed/loaded separately (e.g. `source $AMBERHOME/amber.sh` or `module load amber`).

---

## Step-by-step usage

> The pipeline is run **once per replica** for Steps 1–2, then the cleaned grids are combined in Step 3. Steps 4–6 operate on the full trajectory of a given replica (or a merged trajectory), using the consensus sites from Step 3.

### 1. Compute the 3D water-density grid (CPPTRAJ)

Edit [`cpptraj/watden.in`](cpptraj/watden.in) to point at **your** topology, trajectory, and solute residue range, then run:

```bash
cpptraj -i cpptraj/watden.in
```

What the supplied input does:

```
parm  <topology>.top
trajin md001.nc                                   # your trajectory (per replica)
autoimage origin                                  # re-image so the solute stays centered
rms first :1-32                                   # align on solute (residues 1–32 here)
grid wat.grid 100 0.5 100 0.5 100 0.5 :WAT@O \    # 100×100×100 grid, 0.5 Å spacing
     pdb wat_grid_50_new.pdb max .5               # write voxels ≥ 50% of max density
strip :33-99999                                   # drop everything but the solute
trajout first.pdb PDB :1-32 start 1 stop 1        # a reference frame of the solute
average avg_1g70.pdb PDB :1-32                     # average solute structure
```

- **`:1-32`** is the solute residue range in the example (a 32-residue RNA). **Change this** to match your system.
- **`max .5`** keeps only grid points whose density is at least 50% of the maximum — i.e. the high-occupancy hydration sites. The 5th PDB column (occupancy) holds the normalized density (≈0.5–1.0).
- Output of interest: **`wat_grid_50_new.pdb`** — one per replica.

> Rename per replica as you go (e.g. `wat_grid_50_new_rep1.pdb`, `_rep2.pdb`, …) so they don't overwrite each other.

### 2. Strip HETATM records

CPPTRAJ may write the grid points with `HETATM` records mixed in. Remove them so only `ATOM ... XX GRID` lines remain, and save as `noHETATM_wat_grid_50_new_rep<N>.pdb`:

```bash
grep -v "^HETATM" wat_grid_50_new_rep1.pdb > noHETATM_wat_grid_50_new_rep1.pdb
```

Each cleaned file contains one line per water site: an `XX GRID` pseudo-atom with XYZ and occupancy. See [`examples/`](examples/) for the expected format.

### 3. Find consensus water sites within / across replicas

[`scripts/find_wat_sites_intra-inter_with_worked.py`](scripts/find_wat_sites_intra-inter_with_worked.py) reads one **or more** cleaned grid PDBs and clusters grid points that fall within a tolerance (**1.4 Å** by default) — both **within** a single replica (intra) and **across** replicas (inter). For each cluster it reports the member points and their **average XYZ + average occupancy**.

```bash
python scripts/find_wat_sites_intra-inter_with_worked.py \
    examples/noHETATM_wat_grid_50_new_rep1.pdb \
    examples/noHETATM_wat_grid_50_new_rep2.pdb \
    examples/noHETATM_wat_grid_50_new_rep3.pdb \
    > consensus_water_sites.txt
```

Example block in the output:

```
Match 12:
noHETATM_..._rep1.pdb ATOM   8  XX GRID   8   13.250 -14.750  -8.750  0.52  0.00
noHETATM_..._rep2.pdb ATOM  21  XX GRID  21   13.250 -14.750  -9.550  0.61  0.00
Average XYZ : ATOM Match12  XX GRID 13.250  -14.750  -9.150  0.565 0.00
```

The **average XYZ coordinates** of the consensus matches are what you carry into Step 4.

### 4. Map each site to water oxygens in every frame

> ### ⚠️ CRITICAL: use the **autoimaged** trajectory here
> The site coordinates from Step 3 are defined in the **`autoimage origin`** frame of reference used by `watden.in` (Step 1). Therefore the trajectory you give to `find_atom_id_multi_coords_parallel.py` / `..._faster.py` **must be the autoimaged Amber `.nc` trajectory** — the same imaging applied in `watden.in` (`autoimage origin`), e.g. `md005_autoimage.nc`.
>
> If you feed in a **raw, non-imaged** `.nc` trajectory, the water oxygens will be in a different frame of reference than the grid sites, the 1.4 Å distance test will fail, and you will get **wrong or empty matches**.
>
> Generate the autoimaged trajectory in CPPTRAJ first, for example:
> ```
> parm  system.top
> trajin  md005.nc
> autoimage origin
> trajout md005_autoimage.nc
> ```
> then set `trajectory_file = "../md005_autoimage.nc"` in the script.

Open [`scripts/find_atom_id_multi_coords_parallel.py`](scripts/find_atom_id_multi_coords_parallel.py) (or the faster variant) and edit the `Configuration` block:

```python
topology_file   = "../your_system.top"
trajectory_file = "../md005_autoimage.nc"
distance_cutoff = 1.4   # Angstrom

target_coords_list = [
    ("Watsite_2",  np.array([ 1.679,  -0.143, -11.143])),
    ("Watsite_4",  np.array([13.250, -14.750,  -9.550])),
    # ... paste the average XYZ of each consensus site from Step 3 ...
]
```

Then run:

```bash
python scripts/find_atom_id_multi_coords_parallel.py
```

Each site is processed **independently in parallel** (one process per site). For every site, every trajectory frame is scanned for water oxygens (`resname WAT and name O`) within `distance_cutoff` of the site. Results are written to `coord_outputs/`:

- `Watsite_<label>_matches.out` — `Frame  Residue ID` (whitespace-aligned)
- `Watsite_<label>_matches.csv` — same data as CSV

**Two implementations are provided:**

| Script | Best for | How it works |
|---|---|---|
| `find_atom_id_multi_coords_parallel.py` | clarity / smaller trajectories | per-atom Python loop |
| `find_atom_id_multi_coords_parallel_faster.py` | 100,000+ frames | vectorized NumPy distances, buffered batch writes, capped worker count |

### 5. Extract the unique water residues per site

[`scripts/find_unique_residueID_frames.py`](scripts/find_unique_residueID_frames.py) parses every `Watsite_*_matches.out` file in the current directory and, per site, reports the **unique WAT residue IDs**, the **top 5 residues by frame count**, and the **frame ranges** in which they appear.

```bash
cd coord_outputs
python ../scripts/find_unique_residueID_frames.py
```

> Example: if a site is visited by WAT residues `111, 100, 200, 100, 100` across 5 frames, the report lists unique residues `100, 111, 200` and flags `100` as most frequent. One `unique_ids_<site>.txt` is written per site.

### 6. Find frames common to all sites

[`scripts/find_common_frames_with_totalcount.py`](scripts/find_common_frames_with_totalcount.py) finds the trajectory frames that appear in **every** `*.out` file (i.e. frames in which **all** hydration sites are simultaneously occupied) and reports the residue IDs at those frames. This is handy for picking representative frames to **visualize all hydration sites at once** alongside your RNA/protein.

```bash
cd coord_outputs
python ../scripts/find_common_frames_with_totalcount.py
```

Writes `common_frames_15printed.txt` with the total count of common frames, a condensed frame-range string, and a sample (first/middle/last 5) of frames with their per-site residue IDs.

---

## Output files at a glance

| Step | Script / tool | Key output |
|------|---------------|------------|
| 1 | `watden.in` (CPPTRAJ) | `wat_grid_50_new.pdb` (per replica) |
| 2 | manual / `grep -v HETATM` | `noHETATM_wat_grid_50_new_rep<N>.pdb` |
| 3 | `find_wat_sites_intra-inter_with_worked.py` | `consensus_water_sites.txt` (avg XYZ per site) |
| 4 | `find_atom_id_multi_coords_parallel[_faster].py` | `coord_outputs/Watsite_*_matches.{out,csv}` |
| 5 | `find_unique_residueID_frames.py` | `unique_ids_*.txt` |
| 6 | `find_common_frames_with_totalcount.py` | `common_frames_15printed.txt` |

---

## Tips and notes

- **Residue ranges are system-specific.** The `:1-32` selections in `watden.in` correspond to the example 32-residue RNA. Update every residue selection to match your solute.
- **`autoimage` matters.** The trajectory passed to Step 4 should already be imaged/centered consistently with the grid in Step 1 (the example uses `md005_autoimage.nc`). Inconsistent imaging will misalign sites and waters.
- **Cutoff = grid spacing-aware.** The 1.4 Å clustering/matching tolerance is roughly the radius of a water oxygen and pairs naturally with the 0.5 Å grid. Adjust consistently if you change the grid.
- **Frame indexing.** Step 4 writes 1-based frame numbers (`ts.frame + 1`); Steps 5–6 read them as-is, so the whole pipeline stays 1-based.
- **Parallelism.** The basic Step-4 script spawns one worker per site; the faster script caps workers at `min(8, os.cpu_count())`. Tune `max_workers` to your machine.

---

## Citing this work

If you use this pipeline in your research, please cite this repository and the underlying tools:

- **This pipeline** — Arghya P. Ghosh, *Water Density Analysis for Biomolecular MD Simulations*, https://github.com/arghya26/water_density_anal_repo
- **AmberTools / CPPTRAJ** — Roe, D. R.; Cheatham, T. E. *J. Chem. Theory Comput.* **2013**, 9, 3084–3095.
- **MDAnalysis** — Michaud-Agrawal, N. et al. *J. Comput. Chem.* **2011**, 32, 2319–2327; Gowers, R. et al. *Proc. 15th Python in Science Conf.* **2016**.

> A `CITATION.cff` can be added once the associated paper is available.

## License

Released under the [MIT License](LICENSE). You are free to use, modify, and distribute with attribution.

---

*Author: Arghya P. Ghosh — Stony Brook University. GitHub: [@arghya26](https://github.com/arghya26)*
