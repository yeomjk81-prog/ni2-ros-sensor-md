# Ni²⁺ ROS Sensor Protein — MD Simulation Analysis Code

## Overview

This repository contains the molecular dynamics (MD) simulation analysis code accompanying the manuscript:

> **[Title: Oxidation-State-Dependent Conformational Switching in a Designed Ni²⁺ Reactive Oxygen Species Sensor Protein: A Molecular Dynamics Study]**
>
> [Authors, Journal, Year]

The analysis compares three redox states of a 108-amino acid Ni²⁺-responsive ROS sensor protein:
- **Apo** — metal-free state
- **Ni²⁺-bound** — reduced (resting) state
- **Ni³⁺-bound** — oxidized state

## Repository Structure

```
code_deposition/
├── README.md                      # This file
├── analysis_3state.py             # Main analysis script (standalone)
├── requirements.txt               # Python dependencies
└── example_usage.sh               # Example command-line usage
```

## System Requirements

- **Python** >= 3.9
- **Operating System**: Linux (tested on Ubuntu 22.04)
- **GPU**: Not required for analysis (simulations were run on NVIDIA A100)

### Python Dependencies

```
mdtraj>=1.9.7
MDAnalysis>=2.0
numpy>=1.21
matplotlib>=3.5
scikit-learn>=1.0
```

Install with:
```bash
pip install -r requirements.txt
```

## Input Data

The analysis script expects the following files in a single directory:

| File | Description |
|------|-------------|
| `apo_topology.pdb` | Topology file for the Apo state |
| `apo_traj.dcd` | Trajectory file for the Apo state (50 ns, 5000 frames) |
| `ni2_topology.pdb` | Topology file for the Ni²⁺-bound state |
| `ni2_traj.dcd` | Trajectory file for the Ni²⁺-bound state |
| `ni3_topology.pdb` | Topology file for the Ni³⁺-bound state |
| `ni3_traj.dcd` | Trajectory file for the Ni³⁺-bound state |

Trajectory files are available upon request from the corresponding author.

## Usage

```bash
python analysis_3state.py \
    --data-dir /path/to/trajectory/files \
    --output-dir /path/to/output/figures \
    --sim-ns 50 \
    --save-ps 10
```

### Arguments

| Argument | Default | Description |
|----------|---------|-------------|
| `--data-dir` | (required) | Directory containing .pdb and .dcd files |
| `--output-dir` | (required) | Directory for output figures (created automatically) |
| `--sim-ns` | 50 | Total simulation time in nanoseconds |
| `--save-ps` | 10 | Trajectory save interval in picoseconds |

## Output Figures

### Main Figures (Manuscript)

| Output File | Figure | Analysis |
|-------------|--------|----------|
| `rmsd_3state.png` | Fig. 2 | Overall Cα and binding site RMSD |
| `rmsf_delta_3state.png` | Fig. 3 | ΔRMSF (Ni³⁺ − Ni²⁺) |
| `pca_3state.png` | Fig. 4 | PCA of Cα dynamics |
| `sasa_3state.png` | Fig. 5 | Total SASA and per-residue SASA |
| `contact_diff_ni3_ni2.png` | Fig. 6 | Differential contact map |

### Supplementary Figures

| Output File | Figure | Analysis |
|-------------|--------|----------|
| `ni_coord_comparison.png` | Fig. S1 | Ni–His coordination distances |
| `coordination_angles.png` | Fig. S2 | N–Ni–N angle distributions |
| `contact_maps.png` | Fig. S4 | Individual contact maps |
| `rg_ss_3state.png` | Fig. S5 | Radius of gyration & secondary structure |

## Simulation Parameters

| Parameter | Value |
|-----------|-------|
| Software | OpenMM 8.4 |
| Force field | AMBER ff14SB |
| Water model | TIP3P |
| Temperature | 300 K (Langevin integrator) |
| Pressure | 1 bar (Monte Carlo barostat) |
| Time step | 2 fs |
| Simulation length | 50 ns per state |
| Trajectory save interval | 10 ps (5,000 frames) |
| Electrostatics | PME |
| Non-bonded cutoff | 1.2 nm |
| Ni²⁺ parameters | Li & Merz 12-6 LJ, IOD set, q = +2.0 |
| Ni³⁺ parameters | Custom 12-6 LJ, q = +3.0, σ = 0.1168 nm, ε = 0.0135 kJ/mol |

## Known Limitations

1. **Non-bonded metal model**: The 12-6 LJ model does not capture the covalent character of Ni–His coordination bonds, resulting in overestimated coordination distances (5–12 Å vs. expected ~2.0–2.2 Å). Protein-level analyses (RMSD, RMSF, PCA, SASA, Rg, contact maps) remain informative for evaluating the electrostatic effects of +2 vs. +3 charge.

2. **Single replica**: Each state was simulated once for 50 ns. Future work should include ≥3 replicas × ≥100 ns for statistical validation.

3. **Structure prediction**: The initial structure was predicted by ESMFold rather than solved experimentally. Results should be interpreted in the context of the predicted fold.

## License

MIT License

## Citation

If you use this code, please cite:

```
[Citation to be added upon publication]
```
