# IBDock Provenire

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24651228.svg)](https://doi.org/10.5281/zenodo.24651228)

![IBDock Provenire](docs/screenshots/00_logo.png)

**IBDock Provenire** is a browser-based graphical interface for batch molecular
docking using AutoDock Vina. It integrates the full virtual-screening
pipeline — protein preparation, ligand preparation, grid-box generation,
parallel docking, and results analysis — into a single zero-command-line
application, while recording search-space provenance as persistent project
state and validating poses through two independent atom-correspondence
routes (symmetry-aware graph correspondence via sPyRMSD, and a
provenance-aware coordinate bridge).

On the 85-complex Astex Diverse Set, four search-space strategies evaluated
under an otherwise fixed Vina protocol (3 seeds, 3 exhaustiveness levels)
gave mean Top-1 success rates of 59.6% (co-crystallized ligand), 52.5%
(fpocket), 35.7% (P2Rank), and 29.0% (blind docking), showing that
search-space definition is an unreported variable that can shift docking
outcomes. These are operating points under one protocol, not a comparison
with other docking tools. See the accompanying manuscript for the full
benchmark, the cross-docking set, and the repurposing case.

## Table of Contents

- [Features](#features)
- [Screenshots](#screenshots)
- [System Requirements](#system-requirements)
- [Installation](#installation)
- [Usage](#usage)
- [Project Structure](#project-structure)
- [Repository Contents](#repository-contents)
- [Reproducing the Benchmark and Manuscript Analyses](#reproducing-the-benchmark-and-manuscript-analyses)
- [Citation](#citation)
- [License](#license)
- [Acknowledgments](#acknowledgments)

## Features

- **Automated and manual search-space selection** — a reproducible
  auto-cascade (co-crystallized ligand → P2Rank → fpocket → blind docking)
  or explicit, user-directed selection of crystallographic ligand instances.
- **Persistent search-space provenance** — every generated grid is stored
  together with the method and ligand instances that produced it
  (`grid_config.txt`, `grid_source.txt`), independently of the graphical
  interface.
- **Batch docking** with AutoDock Vina, dispatched in parallel via a
  thread-pool execution layer; configurable exhaustiveness, saved modes,
  energy range, worker count, CPU allocation, and random seed.
- **Interactive 3D pose viewer** (py3Dmol / 3Dmol.js) with a binding-site
  contact layer and exportable 2D interaction diagrams.
- **Dual-route, reference-based pose validation** — symmetry-aware graph
  correspondence (sPyRMSD) and a provenance-aware coordinate bridge; cases
  with no complete correspondence are retained as unresolved rather than
  assigned approximate mappings.
- **Downloadable PDF reports** summarizing search-space strategy, docking
  scores, and reference-based RMSD outcomes for a selected run.
- **Cross-platform**: Windows, macOS, Linux. The packaged Windows build
  bundles MGLTools, Vina, Open Babel, P2Rank, and fpocket as native Windows
  tools, with no separate installation required.

## Screenshots

![Home screen](docs/screenshots/01_home.png)
*Landing page: project-directory setup, tool-path configuration, and the expected input folder structure.*

The application workflow runs across seven tabs: **Protein Prep → Ligand
Prep → Docking → Results → Pose Viewer → Validation → About & Cite**.

| | |
|---|---|
| ![Protein Prep tab — cleaning options, grid-box settings, and the five search-space strategies (Auto, Co-crystallised ligand, fpocket, P2Rank, Blind docking)](docs/screenshots/02_protein_prep.png) | ![Ligand Prep tab — protonation state, pH, 3D-coordinate generation, PDBQT conversion settings](docs/screenshots/03_ligand_prep.png) |
| ![Docking tab — pre-docking checklist, Vina parameters (exhaustiveness, modes, parallel jobs, fixed seed)](docs/screenshots/04_docking.png) | ![Results tab — ranked docking results table with best affinity, energy gap, and ligand efficiency](docs/screenshots/05_results.png) |
| ![Pose Viewer tab — interactive 3D pose viewer with binding-site residues and H-bond/contact annotations](docs/screenshots/06_pose_viewer.png) | ![Validation tab — re-docking RMSD vs. reference ligand, sPyRMSD and coordinate-bridge agreement](docs/screenshots/07_validation.png) |

The Pose Viewer tab also generates publication-ready 2D ligand-interaction
diagrams, and the Results tab includes an affinity-heatmap/plots view,
both with PNG/SVG/PDF export from the same session:

| | |
|---|---|
| ![2D ligand-interaction diagram — residue contacts, H-bonds, and π-π stacking, generated from the Pose Viewer tab](docs/screenshots/08_2d_interaction.png) | ![Results tab — Plots sub-view: binding-affinity heatmap and per-ligand affinity bar charts across all search-space strategies](docs/screenshots/09_results_plots.png) |

## System Requirements

IBDock Provenire orchestrates several external tools that are **not**
installed via `pip` — these must be available on your system path (or
bundled, in the packaged Windows build). Versions below match the
environment used for the Astex Diverse Set benchmark reported in the
manuscript (see SI Table S3); other recent versions of these tools are
likely compatible but have not been benchmarked.

| Tool | Version used in benchmark | Role |
|---|---|---|
| Python | 3.11.9 | Application runtime |
| AutoDock Vina | 1.2.7 | Docking engine |
| MGLTools / AutoDockTools | 1.5.7 | Receptor/ligand PDBQT preparation |
| Open Babel | 3.1.1 | Chemical-format conversion |
| Meeko | 0.7.1 | Ligand-preparation fallback (on MGLTools failure) |
| P2Rank | 2.5.1 | Pocket prediction |
| fpocket | 4.0 | Pocket prediction |

- [AutoDock Vina](https://vina.scripps.edu/)
- [MGLTools](https://ccsb.scripps.edu/mgltools/)
- [Open Babel](https://openbabel.org/)
- [P2Rank](https://github.com/rdk/p2rank)
- [fpocket](https://github.com/Discngine/fpocket)

## Installation

### Option 1 — Packaged Windows build (no setup required)

Download the portable Windows archive from the
[v1.0.0 release](https://github.com/mohdbilalsiddiqui927/IBDock/releases/tag/v1.0.0)
and run the bundled executable directly — MGLTools, Vina, Open Babel,
P2Rank, and fpocket are bundled, no separate installation required.

### Option 2 — Run from source (Windows / macOS / Linux)

```bash
git clone https://github.com/mohdbilalsiddiqui927/IBDock.git
cd IBDock
pip install -r requirements.txt
```

Then install the external tools listed in
[System Requirements](#system-requirements) separately and ensure they are
reachable on your system path (or configure their paths from within the
app — tool paths are persisted in `IBDock_config.json`).

## Usage

```bash
streamlit run "IBDock provenire.py"
```

This opens IBDock Provenire in your default web browser. Enter your project
directory path in the sidebar — IBDock Provenire creates all required
subfolders automatically.

## Project Structure

Each screening campaign is represented by a project directory containing:

```
<project_dir>/
├── IBDock_config.json      # persisted tool paths
├── grid_config.txt         # per-protein grid definition (Vina-compatible)
├── grid_source.txt         # search-space method, selection mode, ligand labels
├── dock/                   # docking-stage configs and outputs
├── grid/                   # pocket-prediction scratch outputs (P2Rank/fpocket runs)
└── ...                     # prepared structures, logs, result tables
```

## Repository Contents

```
IBDock provenire.py            the application (Streamlit)
requirements.txt               Python packages for the application
benchmark/                     everything behind the manuscript's numbers
├── README.md                  data dictionary, run order, provenance of every file
├── requirements-analysis.txt  packages for the analysis scripts
├── data/
│   ├── astex/inputs/          85 input proteins and ligands, prepared files, and the search box (grid_config.txt) for each strategy
│   ├── astex/raw_runs/        36 raw docking_results.csv (3 exhaustiveness x 3 seeds x 4 strategies)
│   ├── astex/analysis/        merged sPyRMSD / bridge / naive-baseline / box-geometry tables
│   ├── astex/provenance_roundtrip/  round-trip test of the stored search boxes (SI Table S16)
│   ├── cross_docking/         pair manifest, prepared inputs, scored results (1,320 pairs)
│   ├── repurposing/           imatinib inputs, raw docking outputs, reference poses, activity record
│   └── aging_case_study/      7 aging-associated complexes: inputs, 4 strategies, 49 cross-protein dockings (Table S5, S5b, S5c; Figure 8)
└── scripts/                   analysis, statistics, and figure scripts
figures/                       Figures 1-10 (main) and S1-S4 (SI); every panel as SVG + PDF + PNG, plus composites, numbered as in the paper
example/                       a single-complex example project (6SFO)
docs/screenshots/              interface screenshots used above
archive_v1.0.0_analysis/       original single-run analysis from v1.0.0 (superseded, kept for the record)
```

## Reproducing the Benchmark and Manuscript Analyses

All tables, statistics, and figures in the manuscript and SI are derived from the files in
[`benchmark/data/`](benchmark/data/). See [`benchmark/README.md`](benchmark/README.md) for the
data dictionary and run order. In brief:

1. **Docking** was run through the IBDock Provenire application (Vina 1.2.7; settings in manuscript
   Table 1). Raw per-run outputs are in `benchmark/data/astex/raw_runs/`. The docked PDBQT poses
   (about 1.9 GB) are not stored in this repository or in the v1.1.0 archive. The benchmark can be regenerated
   from the inputs and search boxes in `benchmark/data/astex/inputs/`, and the poses are available
   from the corresponding author on request.
2. **Scoring and statistics** (sPyRMSD, coordinate bridge, naive-assignment baseline, box
   geometry, logistic GEE, cross-docking bootstrap) are scripted in `benchmark/scripts/`.
   Scripts contain path constants at the top; edit them to point to your copy of `benchmark/data/`.
3. **Figures** are in `figures/`; `figures/FIGURES_INDEX.md` lists every panel. Figures 4-7, 9, 10 and S1-S4
   are rebuilt from `benchmark/data/` with `python benchmark/scripts/make_pub_figures.py benchmark/data figures`.
   Figures 1-3 and 8 are artwork.

Scope note: the benchmark characterizes how the search-space strategy and the atom-correspondence
method affect results under one fixed Vina protocol. It is not a comparison of IBDock with other
docking platforms.

## Citation

If you use IBDock Provenire in published research, see
[`CITATION.cff`](CITATION.cff) or cite:

> Siddiqui B., Tiwari S., Khan I. A., Abdin M. Z. IBDock Provenire:
> Search-Space Capture and Pose Validation for Molecular Docking.
> Manuscript submitted to *J. Chem. Inf. Model.* (2026).
> Archived software release: see the Zenodo DOI badge above.

IBDock Provenire orchestrates several third-party tools. If you use it in
published research, please also cite the underlying tools it depends on:

<details>
<summary>AutoDock Vina</summary>

```
Eberhardt J, Santos-Martins D, Tillack AF, Forli S. (2021).
AutoDock Vina 1.2.0: New Docking Methods, Expanded Force Field,
and Python Bindings. J Chem Inf Model. 61(8):3891-3898.
DOI: 10.1021/acs.jcim.1c00203

Trott O, Olson AJ. (2010). AutoDock Vina: Improving the speed
and accuracy of docking with a new scoring function, efficient
optimization, and multithreading. J Comput Chem. 31(2):455-461.
DOI: 10.1002/jcc.21334
```
</summary>
</details>

<details>
<summary>MGLTools / AutoDockTools</summary>

```
Morris GM, Huey R, Lindstrom W, Sanner MF, Belew RK, Goodsell DS, Olson AJ. (2009).
AutoDock4 and AutoDockTools4: Automated docking with selective receptor flexibility.
J Comput Chem. 30(16):2785-2791. DOI: 10.1002/jcc.21256
```
</details>

<details>
<summary>Open Babel</summary>

```
O'Boyle NM, Banck M, James CA, Morley C, Vandermeersch T, Hutchison GR. (2011).
Open Babel: An open chemical toolbox. J Cheminform. 3:33.
DOI: 10.1186/1758-2946-3-33
```
</details>

<details>
<summary>P2Rank</summary>

```
Krivák R, Hoksza D. (2018). P2Rank: machine learning based tool
for rapid and accurate prediction of ligand binding sites from
protein structure. J Cheminform. 10:39. DOI: 10.1186/s13321-018-0285-8
```
</details>

<details>
<summary>fpocket</summary>

```
Le Guilloux V, Schmidtke P, Tuffery P. (2009). Fpocket: An open
source platform for ligand pocket detection. BMC Bioinformatics. 10:168.
DOI: 10.1186/1471-2105-10-168
```
</details>

## License

IBDock Provenire is released under the [MIT License](LICENSE).

AutoDock Vina, MGLTools, Open Babel, P2Rank, and fpocket are each subject to
their own respective licenses — see each tool's own repository/distribution
for terms.

## Acknowledgments

Developed by Bilal Siddiqui, Sakshi Tiwari, Imran A. Khan, and M. Z. Abdin
(Jamia Hamdard, New Delhi). The authors thank Jamia Hamdard for providing
resources and facilities.
