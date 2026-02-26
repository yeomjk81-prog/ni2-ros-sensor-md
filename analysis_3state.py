#!/usr/bin/env python3
"""
===============================================================================
Ni2+ ROS Sensor Protein — Three-State MD Simulation Analysis
===============================================================================

Description
-----------
This script performs comprehensive comparative structural analysis of molecular
dynamics (MD) simulations of a 108-amino acid Ni2+-responsive reactive oxygen
species (ROS) sensor protein in three redox states:
  - Apo (metal-free)
  - Ni2+-bound (reduced, resting state)
  - Ni3+-bound (oxidized state)

Analyses Performed
------------------
  1. RMSD — overall Cα and binding site (His58/61/62/64)
  2. RMSF — per-residue fluctuation & ΔRMSF (Ni3+ − Ni2+)
  3. Ni coordination distances (Ni–His Nε)
  4. Ni coordination angles (N–Ni–N)
  5. SASA — total and per-residue solvent accessible surface area
  6. Contact maps — average Cα distance matrices & differential map
  7. PCA — principal component analysis of Cα dynamics
  8. Rg & secondary structure

Usage
-----
  python analysis_3state_deposition.py \\
      --data-dir /path/to/trajectory/files \\
      --output-dir /path/to/output/figures \\
      --sim-ns 50 --save-ps 10

Input Files Required (in --data-dir)
------------------------------------
  apo_topology.pdb, apo_traj.dcd
  ni2_topology.pdb, ni2_traj.dcd
  ni3_topology.pdb, ni3_traj.dcd

Dependencies
------------
  Python >= 3.9
  mdtraj >= 1.9.7
  MDAnalysis >= 2.0
  numpy >= 1.21
  matplotlib >= 3.5
  scikit-learn >= 1.0

Reference
---------
  [Paper citation to be added upon publication]

License
-------
  MIT License

Authors
-------
  [Author names to be added]
  Date: 2026
===============================================================================
"""

import os
import sys
import argparse
import itertools
import numpy as np
import matplotlib.pyplot as plt
import mdtraj as md
import MDAnalysis as mda
from sklearn.decomposition import PCA

# =============================================================================
# Configuration
# =============================================================================

# Binding site histidine residues (1-indexed)
NI_BINDING_HIS = [58, 61, 62, 64]

# Color scheme for three states
COLORS = {
    "Apo":  "#3b82f6",   # blue
    "Ni2+": "#22c55e",   # green
    "Ni3+": "#ef4444",   # red
}

# Plot configuration
plt.rcParams.update({
    "font.size": 11,
    "axes.labelsize": 12,
    "axes.titlesize": 13,
    "legend.fontsize": 10,
    "figure.dpi": 150,
    "savefig.dpi": 150,
    "savefig.bbox_inches": "tight",
})


# =============================================================================
# Helper Functions
# =============================================================================

def load_trajectory(topo_path, traj_path, label=""):
    """Load trajectory using MDTraj and print basic info."""
    traj = md.load(traj_path, top=topo_path)
    print(f"  Loaded {label}: {traj.n_frames} frames, "
          f"{traj.n_atoms} atoms, {traj.n_residues} residues")
    return traj


def time_axis(n_frames, save_ps):
    """Generate time axis in nanoseconds."""
    return np.arange(n_frames) * save_ps / 1000.0


# =============================================================================
# Analysis 1: RMSD (Overall Cα & Binding Site)
# =============================================================================

def compute_rmsd(trajectories, save_ps, binding_his, output_dir):
    """
    Compute and plot RMSD for overall Cα and binding site residues.

    Parameters
    ----------
    trajectories : dict
        {state_label: (topology_path, trajectory_path)}
    save_ps : float
        Trajectory save interval in picoseconds.
    binding_his : list of int
        1-indexed residue numbers of binding site histidines.
    output_dir : str
        Directory to save output figure.

    Returns
    -------
    dict : {label: {"overall": array, "binding": array, "time": array}}
    """
    print("\n[1/8] Computing RMSD...")
    fig, axes = plt.subplots(2, 1, figsize=(12, 7), sharex=True)
    results = {}

    for label, (topo, traj_path) in trajectories.items():
        color = COLORS[label]
        traj = load_trajectory(topo, traj_path, label)

        # Overall Cα RMSD
        ca = traj.topology.select("name CA")
        traj_ca = traj.atom_slice(ca)
        rmsd_overall = md.rmsd(traj_ca, traj_ca, frame=0) * 10  # nm → Å
        t = time_axis(len(rmsd_overall), save_ps)
        axes[0].plot(t, rmsd_overall, color=color, alpha=0.8, lw=0.8, label=label)

        # Binding site RMSD
        bind_sel = " or ".join(
            [f"(resid {r-1} and name CA)" for r in binding_his]
        )
        bind_idx = traj.topology.select(bind_sel)
        rmsd_bind = md.rmsd(
            traj.atom_slice(bind_idx), traj.atom_slice(bind_idx), frame=0
        ) * 10
        axes[1].plot(t[:len(rmsd_bind)], rmsd_bind, color=color,
                     alpha=0.8, lw=0.8, label=label)

        # Statistics (last 60%)
        stable = rmsd_overall[int(len(rmsd_overall) * 0.4):]
        print(f"    {label} overall Cα RMSD (last 60%): "
              f"{np.mean(stable):.2f} ± {np.std(stable):.2f} Å")

        results[label] = {
            "overall": rmsd_overall, "binding": rmsd_bind, "time": t
        }

    # Format axes
    axes[0].set_ylabel("RMSD (Å)")
    axes[0].set_title("Overall Cα RMSD")
    axes[0].legend()
    axes[0].grid(alpha=0.3)

    axes[1].set_ylabel("RMSD (Å)")
    axes[1].set_xlabel("Time (ns)")
    axes[1].set_title(f"Binding Site RMSD (His {binding_his})")
    axes[1].legend()
    axes[1].grid(alpha=0.3)

    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, "rmsd_3state.png"))
    plt.close()
    return results


# =============================================================================
# Analysis 2: RMSF & ΔRMSF
# =============================================================================

def compute_rmsf(trajectories, save_ps, binding_his, output_dir):
    """
    Compute per-residue RMSF and differential ΔRMSF (Ni3+ − Ni2+).

    Returns
    -------
    dict : {label: rmsf_array}
    """
    print("\n[2/8] Computing RMSF & ΔRMSF...")
    fig, axes = plt.subplots(2, 1, figsize=(14, 8))
    rmsf_data = {}

    for label, (topo, traj_path) in trajectories.items():
        color = COLORS[label]
        traj = load_trajectory(topo, traj_path, label)
        ca = traj.topology.select("name CA")
        traj_ca = traj.atom_slice(ca)
        traj_ca.superpose(traj_ca, frame=0)
        rmsf = md.rmsf(traj_ca, traj_ca, frame=0) * 10  # nm → Å
        resids = np.arange(1, len(rmsf) + 1)
        axes[0].plot(resids, rmsf, color=color, alpha=0.8, lw=1.2, label=label)
        rmsf_data[label] = rmsf

    # Highlight binding site
    axes[0].axvspan(
        min(binding_his) - 1, max(binding_his) + 1,
        alpha=0.15, color="orange", label="Ni binding site"
    )
    axes[0].set_ylabel("RMSF (Å)")
    axes[0].set_title("Per-Residue Flexibility (3-State)")
    axes[0].legend()
    axes[0].grid(alpha=0.3)

    # ΔRMSF (Ni3+ − Ni2+)
    if "Ni2+" in rmsf_data and "Ni3+" in rmsf_data:
        n_res = min(len(rmsf_data["Ni2+"]), len(rmsf_data["Ni3+"]))
        delta = rmsf_data["Ni3+"][:n_res] - rmsf_data["Ni2+"][:n_res]
        resids = np.arange(1, n_res + 1)
        bar_colors = ["#ef4444" if v > 0 else "#3b82f6" for v in delta]
        axes[1].bar(resids, delta, color=bar_colors, alpha=0.7, width=1.0)
        axes[1].axhline(y=0, color="black", lw=0.5)
        axes[1].axvspan(
            min(binding_his) - 1, max(binding_his) + 1,
            alpha=0.15, color="orange"
        )
        axes[1].set_xlabel("Residue Number")
        axes[1].set_ylabel("ΔRMSF (Å)")
        axes[1].set_title(
            "ΔRMSF (Ni³⁺ − Ni²⁺): Red = increased flexibility, "
            "Blue = decreased"
        )
        axes[1].grid(alpha=0.3)

        # Binding site statistics
        bs_idx = [r - 1 for r in binding_his if r - 1 < n_res]
        print(f"    Binding site ΔRMSF (mean): "
              f"{np.mean(delta[bs_idx]):.3f} Å")

    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, "rmsf_delta_3state.png"))
    plt.close()
    return rmsf_data


# =============================================================================
# Analysis 3: Ni Coordination Distances
# =============================================================================

def compute_ni_coordination(trajectories, sim_ns, binding_his, output_dir):
    """
    Monitor Ni–His Nε distances over time for Ni2+ and Ni3+ states.

    Note: The non-bonded 12-6 LJ model overestimates these distances.
    See Methods section for discussion of this limitation.
    """
    print("\n[3/8] Computing Ni coordination distances...")
    metal_states = {k: v for k, v in trajectories.items() if k != "Apo"}
    if len(metal_states) < 2:
        print("    Skipping: requires both Ni2+ and Ni3+ states")
        return

    fig, axes = plt.subplots(1, 2, figsize=(14, 5), sharey=True)
    his_colors = ["#ef4444", "#f97316", "#22c55e", "#3b82f6"]

    for ax_idx, (label, (topo, traj_path)) in enumerate(metal_states.items()):
        u = mda.Universe(topo, traj_path)
        for i, rid in enumerate(binding_his):
            dists = []
            for ts in u.trajectory:
                ni = u.select_atoms("resname NI")
                his_n = u.select_atoms(
                    f"resid {rid} and (name NE2 or name ND1)"
                )
                if len(ni) > 0 and len(his_n) > 0:
                    dists.append(
                        np.linalg.norm(ni[0].position - his_n[0].position)
                    )
            if dists:
                t = np.linspace(0, sim_ns, len(dists))
                axes[ax_idx].plot(
                    t, dists, color=his_colors[i], alpha=0.7, lw=0.8,
                    label=f"Ni–His{rid}"
                )
                print(f"    {label} Ni–His{rid}: "
                      f"{np.mean(dists):.2f} ± {np.std(dists):.2f} Å")

        axes[ax_idx].axhline(
            y=2.1, color="gray", ls="--", alpha=0.5,
            label="Ideal Ni–N (2.1 Å)"
        )
        axes[ax_idx].set_xlabel("Time (ns)")
        axes[ax_idx].set_ylabel("Distance (Å)")
        axes[ax_idx].set_title(label)
        axes[ax_idx].legend(fontsize=9)
        axes[ax_idx].grid(alpha=0.3)
        axes[ax_idx].set_ylim(0, 12)

    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, "ni_coord_comparison.png"))
    plt.close()


# =============================================================================
# Analysis 4: Coordination Angle Distribution
# =============================================================================

def compute_coordination_angles(trajectories, binding_his, output_dir):
    """
    Compute His(Nε)–Ni–His(Nε) angle distributions.

    Note: Results reflect limitations of the non-bonded model.
    """
    print("\n[4/8] Computing coordination angles...")
    metal_states = {k: v for k, v in trajectories.items() if k != "Apo"}
    if len(metal_states) < 2:
        print("    Skipping: requires both Ni2+ and Ni3+ states")
        return

    fig, axes = plt.subplots(1, 2, figsize=(14, 5))

    for ax_idx, (label, (topo, traj_path)) in enumerate(metal_states.items()):
        u = mda.Universe(topo, traj_path)
        all_angles = []

        # Sample every 10th frame for efficiency
        for ts in u.trajectory[::10]:
            ni = u.select_atoms("resname NI")
            if len(ni) == 0:
                continue
            ni_pos = ni[0].position

            his_positions = []
            for rid in binding_his:
                his_n = u.select_atoms(
                    f"resid {rid} and (name NE2 or name ND1)"
                )
                if len(his_n) > 0:
                    his_positions.append(his_n[0].position)

            if len(his_positions) >= 2:
                for p1, p2 in itertools.combinations(his_positions, 2):
                    v1 = p1 - ni_pos
                    v2 = p2 - ni_pos
                    cos_a = np.dot(v1, v2) / (
                        np.linalg.norm(v1) * np.linalg.norm(v2) + 1e-10
                    )
                    angle = np.degrees(np.arccos(np.clip(cos_a, -1, 1)))
                    all_angles.append(angle)

        if all_angles:
            color = "#22c55e" if ax_idx == 0 else "#ef4444"
            axes[ax_idx].hist(
                all_angles, bins=60, range=(0, 180), alpha=0.7,
                color=color, edgecolor="white", lw=0.5
            )
            # Reference angles for ideal geometries
            axes[ax_idx].axvline(
                90, color="blue", ls="--", alpha=0.5,
                label="90° (sq-planar/oct)"
            )
            axes[ax_idx].axvline(
                109.5, color="orange", ls="--", alpha=0.5,
                label="109.5° (tetrahedral)"
            )
            axes[ax_idx].axvline(
                180, color="red", ls="--", alpha=0.5, label="180° (trans)"
            )
            axes[ax_idx].set_xlabel("N–Ni–N Angle (°)")
            axes[ax_idx].set_ylabel("Count")
            axes[ax_idx].set_title(f"{label} Coordination Angle Distribution")
            axes[ax_idx].legend(fontsize=9)
            axes[ax_idx].grid(alpha=0.3)

            angles_arr = np.array(all_angles)
            print(f"    {label}: mean {np.mean(angles_arr):.1f}°")

    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, "coordination_angles.png"))
    plt.close()


# =============================================================================
# Analysis 5: SASA
# =============================================================================

def compute_sasa(trajectories, save_ps, binding_his, output_dir):
    """
    Compute total and per-residue SASA using Shrake-Rupley algorithm.
    """
    print("\n[5/8] Computing SASA...")
    fig, axes = plt.subplots(2, 1, figsize=(14, 7))

    # Total SASA time series
    for label, (topo, traj_path) in trajectories.items():
        color = COLORS[label]
        traj = load_trajectory(topo, traj_path, label)
        prot = traj.topology.select("protein")
        traj_p = traj.atom_slice(prot)
        sasa = md.shrake_rupley(traj_p, mode="residue")
        total_sasa = sasa.sum(axis=1) * 100  # nm² → Å²
        t = time_axis(len(total_sasa), save_ps)
        axes[0].plot(t, total_sasa, color=color, alpha=0.7, lw=0.8,
                     label=label)
        print(f"    {label} SASA: "
              f"{np.mean(total_sasa):.0f} ± {np.std(total_sasa):.0f} Å²")

    axes[0].set_ylabel("Total SASA (Å²)")
    axes[0].set_xlabel("Time (ns)")
    axes[0].set_title("Total Solvent-Accessible Surface Area")
    axes[0].legend()
    axes[0].grid(alpha=0.3)

    # Per-residue SASA (second half average)
    for label, (topo, traj_path) in trajectories.items():
        color = COLORS[label]
        traj = md.load(traj_path, top=topo)
        prot = traj.topology.select("protein")
        traj_p = traj.atom_slice(prot)
        half = traj_p.n_frames // 2
        sasa = md.shrake_rupley(traj_p[half:], mode="residue")
        avg_sasa = sasa.mean(axis=0) * 100
        resids = np.arange(1, len(avg_sasa) + 1)
        axes[1].plot(resids, avg_sasa, color=color, alpha=0.7, lw=1.0,
                     label=label)

    axes[1].axvspan(
        min(binding_his) - 1, max(binding_his) + 1,
        alpha=0.15, color="orange", label="Binding site"
    )
    axes[1].set_xlabel("Residue Number")
    axes[1].set_ylabel("SASA (Å²)")
    axes[1].set_title("Per-Residue SASA (Second Half Average)")
    axes[1].legend()
    axes[1].grid(alpha=0.3)

    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, "sasa_3state.png"))
    plt.close()


# =============================================================================
# Analysis 6: Contact Maps & Differential Contact Map
# =============================================================================

def compute_contact_maps(trajectories, save_ps, binding_his, output_dir):
    """
    Compute average Cα–Cα distance matrices and differential contact map.
    Averages are computed over the second half (25–50 ns) of each trajectory.

    Returns
    -------
    dict : {label: contact_matrix (2D array)}
    """
    print("\n[6/8] Computing contact maps...")

    # Individual contact maps
    fig, axes = plt.subplots(1, 3, figsize=(18, 5))
    contact_maps = {}

    for idx, (label, (topo, traj_path)) in enumerate(trajectories.items()):
        traj = load_trajectory(topo, traj_path, label)
        ca = traj.topology.select("name CA")
        traj_ca = traj.atom_slice(ca)
        n_res = traj_ca.n_atoms

        # Use second half of trajectory
        half = traj_ca.n_frames // 2
        pairs = [(i, j) for i in range(n_res) for j in range(i + 1, n_res)]
        distances = md.compute_distances(traj_ca[half:], pairs)
        avg_dist = distances.mean(axis=0)

        # Build symmetric distance matrix
        cmap = np.zeros((n_res, n_res))
        for k, (i, j) in enumerate(pairs):
            cmap[i, j] = avg_dist[k] * 10  # nm → Å
            cmap[j, i] = cmap[i, j]

        contact_maps[label] = cmap
        im = axes[idx].imshow(
            cmap, cmap="RdYlBu_r", vmin=0, vmax=30, origin="lower"
        )
        axes[idx].set_title(label)
        axes[idx].set_xlabel("Residue")
        axes[idx].set_ylabel("Residue")
        for r in binding_his:
            axes[idx].axhline(y=r - 1, color="lime", lw=0.5, alpha=0.5)
            axes[idx].axvline(x=r - 1, color="lime", lw=0.5, alpha=0.5)

    plt.colorbar(
        im, ax=axes.tolist(), label="Mean Cα Distance (Å)", shrink=0.8
    )
    plt.suptitle(
        "Inter-Residue Cα Distance Maps (Second Half Average)", y=1.02
    )
    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, "contact_maps.png"))
    plt.close()

    # Differential contact map (Ni3+ − Ni2+)
    if "Ni2+" in contact_maps and "Ni3+" in contact_maps:
        n = min(
            contact_maps["Ni2+"].shape[0], contact_maps["Ni3+"].shape[0]
        )
        diff = contact_maps["Ni3+"][:n, :n] - contact_maps["Ni2+"][:n, :n]

        fig2, ax2 = plt.subplots(figsize=(7, 6))
        im2 = ax2.imshow(
            diff, cmap="RdBu_r", vmin=-5, vmax=5, origin="lower"
        )
        ax2.set_title(
            "ΔContact (Ni³⁺ − Ni²⁺): "
            "Red = increased distance, Blue = decreased"
        )
        ax2.set_xlabel("Residue")
        ax2.set_ylabel("Residue")
        for r in binding_his:
            ax2.axhline(y=r - 1, color="lime", lw=0.5, alpha=0.5)
            ax2.axvline(x=r - 1, color="lime", lw=0.5, alpha=0.5)
        plt.colorbar(im2, label="ΔDistance (Å)")
        plt.tight_layout()
        plt.savefig(os.path.join(output_dir, "contact_diff_ni3_ni2.png"))
        plt.close()

    return contact_maps


# =============================================================================
# Analysis 7: PCA — Principal Component Analysis
# =============================================================================

def compute_pca(trajectories, save_ps, output_dir):
    """
    PCA on Cα coordinates to identify dominant collective motions.
    """
    print("\n[7/8] Computing PCA...")
    fig, axes = plt.subplots(1, 3, figsize=(18, 5))

    for idx, (label, (topo, traj_path)) in enumerate(trajectories.items()):
        traj = load_trajectory(topo, traj_path, label)
        ca = traj.topology.select("name CA")
        traj_ca = traj.atom_slice(ca)
        traj_ca.superpose(traj_ca, frame=0)

        # Flatten coordinates: (n_frames, n_atoms * 3)
        coords = traj_ca.xyz.reshape(traj_ca.n_frames, -1)
        pca = PCA(n_components=3)
        proj = pca.fit_transform(coords)

        # Time-colored scatter plot (nm → Å)
        t_color = np.arange(len(proj)) * save_ps / 1000
        sc = axes[idx].scatter(
            proj[:, 0] * 10, proj[:, 1] * 10, c=t_color,
            cmap="viridis", s=3, alpha=0.5
        )
        var1 = pca.explained_variance_ratio_[0] * 100
        var2 = pca.explained_variance_ratio_[1] * 100
        axes[idx].set_xlabel(f"PC1 ({var1:.1f}%)")
        axes[idx].set_ylabel(f"PC2 ({var2:.1f}%)")
        axes[idx].set_title(label)
        axes[idx].grid(alpha=0.3)
        print(f"    {label}: PC1={var1:.1f}%, PC2={var2:.1f}%")

    plt.colorbar(sc, ax=axes.tolist(), label="Time (ns)", shrink=0.8)
    plt.suptitle("PCA — Principal Motion Modes (Cα)", y=1.02)
    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, "pca_3state.png"))
    plt.close()


# =============================================================================
# Analysis 8: Radius of Gyration & Secondary Structure
# =============================================================================

def compute_rg_ss(trajectories, save_ps, output_dir):
    """
    Compute radius of gyration (Rg) and secondary structure (DSSP).
    """
    print("\n[8/8] Computing Rg & secondary structure...")
    fig, axes = plt.subplots(1, 2, figsize=(14, 5))

    # Rg time series
    for label, (topo, traj_path) in trajectories.items():
        color = COLORS[label]
        traj = load_trajectory(topo, traj_path, label)
        prot = traj.topology.select("protein")
        traj_p = traj.atom_slice(prot)
        rg = md.compute_rg(traj_p) * 10  # nm → Å
        t = time_axis(len(rg), save_ps)
        axes[0].plot(t, rg, color=color, alpha=0.7, lw=0.8, label=label)
        print(f"    {label} Rg: {np.mean(rg):.1f} ± {np.std(rg):.1f} Å")

    axes[0].set_xlabel("Time (ns)")
    axes[0].set_ylabel("Rg (Å)")
    axes[0].set_title("Radius of Gyration")
    axes[0].legend()
    axes[0].grid(alpha=0.3)

    # Secondary structure (DSSP)
    ss_labels = ["Helix", "Strand", "Coil"]
    x = np.arange(len(ss_labels))
    width = 0.25

    for idx, (label, (topo, traj_path)) in enumerate(trajectories.items()):
        color = COLORS[label]
        traj = md.load(traj_path, top=topo)
        n_f = min(100, traj.n_frames)
        dssp = md.compute_dssp(traj[-n_f:])
        h = np.mean(dssp == "H") * 100
        e = np.mean(dssp == "E") * 100
        c = np.mean((dssp == "C") | (dssp == "NA")) * 100
        axes[1].bar(
            x + idx * width - width, [h, e, c], width,
            color=color, alpha=0.8, label=label
        )
        print(f"    {label} SS: H={h:.1f}% E={e:.1f}% C={c:.1f}%")

    axes[1].set_xticks(x)
    axes[1].set_xticklabels(ss_labels)
    axes[1].set_ylabel("Fraction (%)")
    axes[1].set_title("Secondary Structure Composition")
    axes[1].legend()
    axes[1].grid(alpha=0.3)

    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, "rg_ss_3state.png"))
    plt.close()


# =============================================================================
# Main
# =============================================================================

def main():
    parser = argparse.ArgumentParser(
        description="Ni2+ ROS Sensor — 3-State MD Analysis",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument(
        "--data-dir", type=str, required=True,
        help="Directory containing topology (.pdb) and trajectory (.dcd) files"
    )
    parser.add_argument(
        "--output-dir", type=str, required=True,
        help="Directory to save output figures (created if not exists)"
    )
    parser.add_argument(
        "--sim-ns", type=float, default=50,
        help="Total simulation time in nanoseconds (default: 50)"
    )
    parser.add_argument(
        "--save-ps", type=float, default=10,
        help="Trajectory save interval in picoseconds (default: 10)"
    )
    args = parser.parse_args()

    # Create output directory
    os.makedirs(args.output_dir, exist_ok=True)

    # Define trajectory file paths
    data = args.data_dir
    trajectories = {
        "Apo":  (f"{data}/apo_topology.pdb", f"{data}/apo_traj.dcd"),
        "Ni2+": (f"{data}/ni2_topology.pdb", f"{data}/ni2_traj.dcd"),
        "Ni3+": (f"{data}/ni3_topology.pdb", f"{data}/ni3_traj.dcd"),
    }

    # Verify all files exist
    for label, (topo, traj) in trajectories.items():
        for f in [topo, traj]:
            if not os.path.exists(f):
                print(f"ERROR: File not found: {f}")
                sys.exit(1)

    # Header
    print("=" * 65)
    print("  Ni2+ ROS Sensor — 3-State Comparative Analysis")
    print("=" * 65)
    print(f"  Data directory:   {args.data_dir}")
    print(f"  Output directory: {args.output_dir}")
    print(f"  Simulation time:  {args.sim_ns} ns")
    print(f"  Save interval:    {args.save_ps} ps")
    print(f"  Binding site:     His {NI_BINDING_HIS}")
    print("=" * 65)

    # Run all analyses
    compute_rmsd(trajectories, args.save_ps, NI_BINDING_HIS, args.output_dir)
    compute_rmsf(trajectories, args.save_ps, NI_BINDING_HIS, args.output_dir)
    compute_ni_coordination(
        trajectories, args.sim_ns, NI_BINDING_HIS, args.output_dir
    )
    compute_coordination_angles(
        trajectories, NI_BINDING_HIS, args.output_dir
    )
    compute_sasa(trajectories, args.save_ps, NI_BINDING_HIS, args.output_dir)
    compute_contact_maps(
        trajectories, args.save_ps, NI_BINDING_HIS, args.output_dir
    )
    compute_pca(trajectories, args.save_ps, args.output_dir)
    compute_rg_ss(trajectories, args.save_ps, args.output_dir)

    # Summary
    print("\n" + "=" * 65)
    print("  All analyses complete!")
    print("=" * 65)
    print(f"\n  Output figures saved to: {args.output_dir}/")
    print("    rmsd_3state.png          — RMSD (Main Fig. 2)")
    print("    rmsf_delta_3state.png    — ΔRMSF (Main Fig. 3)")
    print("    pca_3state.png           — PCA (Main Fig. 4)")
    print("    sasa_3state.png          — SASA (Main Fig. 5)")
    print("    contact_diff_ni3_ni2.png — ΔContact (Main Fig. 6)")
    print("    ni_coord_comparison.png  — Coordination dist. (Suppl. S1)")
    print("    coordination_angles.png  — Coordination angles (Suppl. S2)")
    print("    contact_maps.png         — Contact maps (Suppl. S4)")
    print("    rg_ss_3state.png         — Rg & SS (Suppl. S5)")
    print("=" * 65)


if __name__ == "__main__":
    main()
