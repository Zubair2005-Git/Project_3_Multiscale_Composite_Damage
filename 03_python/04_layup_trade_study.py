"""
Project 3: Multiscale Modelling of Damage Development in Fibre-Reinforced Composites
Script 04: Composite Stacking Sequence Design Trade Study (AS4 / 3501-6, H = 1.00 mm)

Compares three 8-ply symmetric laminates (t_ply = 0.125 mm, total thickness H = 1.00 mm):
  1. Quasi-Isotropic : [0/+45/-45/90]s   (balanced multi-axial stiffness)
  2. Cross-Ply       : [0/90]2s          (high biaxial normal stiffness, low shear rigidity)
  3. Axial-Biased    : [0_2/+45/-45]s    (high axial stiffness & FPF resistance, no 90 deg plies)

Outputs:
  - 03_python/results/layup_trade_study.csv
  - 05_verification_outputs/fig6_layup_design_trade_study.png (300 DPI)
"""

import csv
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt


# AS4 / 3501-6 WWFE-I Lamina Properties (Soden et al., 1998)
LAMINA_PROPS = {
    "E1": 126000.0,     # MPa
    "E2": 11000.0,      # MPa
    "G12": 6600.0,      # MPa
    "nu12": 0.28,
    "XT": 1950.0,       # MPa
    "XC": 1480.0,       # MPa
    "YT": 48.0,         # MPa
    "YC": 200.0,        # MPa
    "S12": 79.0,        # MPa
}

# Continuum Damage Mechanics (CDM) Degradation Factors (matching Scale 3)
D_F = 0.99
D_M = 0.95
D_S = 0.90


def reduced_stiffness_q(e1: float, e2: float, g12: float, nu12: float) -> np.ndarray:
    """Computes plane-stress orthotropic stiffness matrix [Q] in material coordinates."""
    nu21 = nu12 * (e2 / e1)
    denom = 1.0 - nu12 * nu21
    return np.array([
        [e1 / denom, nu12 * e2 / denom, 0.0],
        [nu12 * e2 / denom, e2 / denom, 0.0],
        [0.0, 0.0, g12],
    ], dtype=float)


def transform_q_bar(q: np.ndarray, theta_deg: float) -> np.ndarray:
    """Transforms [Q] to global laminate coordinates [Q_bar] for ply angle theta (deg)."""
    th = np.deg2rad(theta_deg)
    c, s = np.cos(th), np.sin(th)
    c2, s2, c3, s3, c4, s4 = c**2, s**2, c**3, s**3, c**4, s**4

    q11, q12, q22, q66 = q[0, 0], q[0, 1], q[1, 1], q[2, 2]
    qb11 = q11 * c4 + 2.0 * (q12 + 2.0 * q66) * s2 * c2 + q22 * s4
    qb12 = (q11 + q22 - 4.0 * q66) * s2 * c2 + q12 * (s4 + c4)
    qb22 = q11 * s4 + 2.0 * (q12 + 2.0 * q66) * s2 * c2 + q22 * c4
    qb16 = (q11 - q12 - 2.0 * q66) * s * c3 + (q12 - q22 + 2.0 * q66) * s3 * c
    qb26 = (q11 - q12 - 2.0 * q66) * s3 * c + (q12 - q22 + 2.0 * q66) * s * c3
    qb66 = (q11 + q22 - 2.0 * q12 - 2.0 * q66) * s2 * c2 + q66 * (s4 + c4)

    return np.array([
        [qb11, qb12, qb16],
        [qb12, qb22, qb26],
        [qb16, qb26, qb66],
    ], dtype=float)


def global_to_local_strain(eps_global: np.ndarray, theta_deg: float) -> np.ndarray:
    """Transforms global engineering strain [ex, ey, gxy] to ply material strain [e1, e2, g12]."""
    th = np.deg2rad(theta_deg)
    c, s = np.cos(th), np.sin(th)
    c2, s2, cs = c**2, s**2, c * s
    t_eps = np.array([
        [c2, s2, cs],
        [s2, c2, -cs],
        [-2.0 * cs, 2.0 * cs, c2 - s2],
    ], dtype=float)
    return t_eps @ eps_global


def hashin_indices(sig_loc: np.ndarray, props: dict) -> tuple[float, float]:
    """Evaluates Hashin (1980) tensile/compressive fiber and matrix failure indices."""
    s1, s2, t12 = sig_loc
    if s1 >= 0.0:
        ff = (s1 / props["XT"]) ** 2 + (t12 / props["S12"]) ** 2
    else:
        ff = (abs(s1) / props["XC"]) ** 2

    if s2 >= 0.0:
        fm = (s2 / props["YT"]) ** 2 + (t12 / props["S12"]) ** 2
    else:
        fm = (s2 / (2.0 * props["S12"])) ** 2 + (
            (props["YC"] / (2.0 * props["S12"])) ** 2 - 1.0
        ) * (s2 / props["YC"]) + (t12 / props["S12"]) ** 2

    return float(ff), float(fm)


def simulate_laminate(angles_deg: list[float], t_ply: float = 0.125, max_eps_pct: float = 1.75) -> dict:
    """Runs strain-controlled CLT progressive failure simulation for a symmetric layup."""
    n_plies = len(angles_deg)
    h_tot = n_plies * t_ply

    # Undamaged in-plane stiffness matrix [A] and initial engineering constants
    q0 = reduced_stiffness_q(
        LAMINA_PROPS["E1"], LAMINA_PROPS["E2"], LAMINA_PROPS["G12"], LAMINA_PROPS["nu12"]
    )
    a0 = sum(transform_q_bar(q0, th) * t_ply for th in angles_deg)
    a0_inv = np.linalg.inv(a0)
    ex0 = 1.0 / (h_tot * a0_inv[0, 0]) / 1000.0   # GPa
    ey0 = 1.0 / (h_tot * a0_inv[1, 1]) / 1000.0   # GPa
    gxy0 = 1.0 / (h_tot * a0_inv[2, 2]) / 1000.0  # GPa
    nuxy0 = -a0_inv[0, 1] / a0_inv[0, 0]

    # Progressive Failure Sweep (1751 points -> 0.001% strain resolution)
    eps_grid_pct = np.linspace(0.0, max_eps_pct, 1751)
    sig_x_hist = np.zeros_like(eps_grid_pct)
    fiber_failed = [False] * n_plies
    matrix_failed = [False] * n_plies

    fpf_eps, fpf_sig, fpf_ply = None, None, None
    ulf_eps, ulf_sig = None, None

    for idx, ex_pct in enumerate(eps_grid_pct):
        if idx == 0:
            continue
        ex = ex_pct / 100.0

        # Iterate damage state at current strain until equilibrium
        for _ in range(5):
            a_mat = np.zeros((3, 3), dtype=float)
            q_loc_list, q_bar_list = [], []
            for k, th in enumerate(angles_deg):
                e1_k = LAMINA_PROPS["E1"] * (1.0 - D_F if fiber_failed[k] else 1.0)
                e2_k = LAMINA_PROPS["E2"] * (1.0 - D_M if matrix_failed[k] else 1.0)
                g12_k = LAMINA_PROPS["G12"] * (1.0 - D_S if (matrix_failed[k] or fiber_failed[k]) else 1.0)
                nu12_k = LAMINA_PROPS["nu12"] * (1.0 - D_M if matrix_failed[k] else 1.0)
                qk = reduced_stiffness_q(e1_k, e2_k, g12_k, nu12_k)
                qbk = transform_q_bar(qk, th)
                q_loc_list.append(qk)
                q_bar_list.append(qbk)
                a_mat += qbk * t_ply

            # Uniaxial loading (N_y = N_xy = 0) -> solve transverse/shear strains
            sub_k = a_mat[1:, 1:]
            sub_rhs = -a_mat[1:, 0] * ex
            ey, gxy = np.linalg.solve(sub_k, sub_rhs)
            eps_glob = np.array([ex, ey, gxy], dtype=float)

            new_damage = False
            for k, th in enumerate(angles_deg):
                eps_loc = global_to_local_strain(eps_glob, th)
                sig_loc = q_loc_list[k] @ eps_loc
                ff, fm = hashin_indices(sig_loc, LAMINA_PROPS)

                if not matrix_failed[k] and fm >= 1.0:
                    matrix_failed[k] = True
                    new_damage = True
                    if fpf_eps is None:
                        fpf_eps = ex_pct
                        fpf_ply = f"{int(th)}°"
                if not fiber_failed[k] and ff >= 1.0:
                    fiber_failed[k] = True
                    new_damage = True
                    if ulf_eps is None:
                        ulf_eps = ex_pct

            if not new_damage:
                break

        # Final stress at converged damage state for step idx
        a_mat = np.zeros((3, 3), dtype=float)
        for k, th in enumerate(angles_deg):
            e1_k = LAMINA_PROPS["E1"] * (1.0 - D_F if fiber_failed[k] else 1.0)
            e2_k = LAMINA_PROPS["E2"] * (1.0 - D_M if matrix_failed[k] else 1.0)
            g12_k = LAMINA_PROPS["G12"] * (1.0 - D_S if (matrix_failed[k] or fiber_failed[k]) else 1.0)
            nu12_k = LAMINA_PROPS["nu12"] * (1.0 - D_M if matrix_failed[k] else 1.0)
            a_mat += transform_q_bar(reduced_stiffness_q(e1_k, e2_k, g12_k, nu12_k), th) * t_ply

        ey, gxy = np.linalg.solve(a_mat[1:, 1:], -a_mat[1:, 0] * ex)
        nx = a_mat[0, 0] * ex + a_mat[0, 1] * ey + a_mat[0, 2] * gxy
        sig_x_hist[idx] = nx / h_tot

    fpf_idx = int(round(fpf_eps * 1000))
    fpf_sig = float(sig_x_hist[fpf_idx])
    ulf_sig = float(np.max(sig_x_hist))
    ulf_eps = float(eps_grid_pct[int(np.argmax(sig_x_hist))])

    return {
        "Ex0_GPa": ex0,
        "Ey0_GPa": ey0,
        "Gxy0_GPa": gxy0,
        "nuxy0": nuxy0,
        "FPF_ply": fpf_ply,
        "FPF_eps_pct": fpf_eps,
        "FPF_sig_MPa": fpf_sig,
        "ULF_eps_pct": ulf_eps,
        "ULF_sig_MPa": ulf_sig,
        "eps_pct": eps_grid_pct,
        "sig_MPa": sig_x_hist,
    }


def main() -> None:
    script_dir = Path(__file__).resolve().parent
    project_root = script_dir
    while project_root.name != "Project_3_Multiscale_Composite_Damage" and project_root.parent != project_root:
        project_root = project_root.parent

    results_dir = project_root / "03_python" / "results"
    out_dir = project_root / "05_verification_outputs"
    results_dir.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)

    layups = [
        ("Quasi-Isotropic [0/+45/-45/90]s", [0, 45, -45, 90, 90, -45, 45, 0], "#1f77b4", "-"),
        ("Cross-Ply [0/90]2s", [0, 90, 0, 90, 90, 0, 90, 0], "#ff7f0e", "--"),
        ("Axial-Biased [0_2/+45/-45]s", [0, 0, 45, -45, -45, 45, 0, 0], "#2ca02c", "-."),
    ]

    summaries = []
    for name, stack, color, ls in layups:
        res = simulate_laminate(stack, t_ply=0.125, max_eps_pct=1.75)
        res["name"] = name
        res["color"] = color
        res["ls"] = ls
        summaries.append(res)

    # Export Trade Study Summary CSV
    csv_path = results_dir / "layup_trade_study.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow([
            "Layup_Name", "Ex0_GPa", "Ey0_GPa", "Gxy0_GPa", "nuxy0",
            "FPF_Ply", "FPF_Strain_pct", "FPF_Stress_MPa",
            "ULF_Strain_pct", "Ultimate_Strength_MPa"
        ])
        for r in summaries:
            writer.writerow([
                r["name"], f"{r['Ex0_GPa']:.2f}", f"{r['Ey0_GPa']:.2f}", f"{r['Gxy0_GPa']:.2f}",
                f"{r['nuxy0']:.4f}", r["FPF_ply"], f"{r['FPF_eps_pct']:.2f}",
                f"{r['FPF_sig_MPa']:.2f}", f"{r['ULF_eps_pct']:.2f}", f"{r['ULF_sig_MPa']:.2f}"
            ])

    # Generate Figure 6 (300 DPI)
    plt.rcParams.update({
        "font.size": 10,
        "axes.titlesize": 11,
        "axes.titleweight": "bold",
        "axes.labelsize": 10,
        "legend.fontsize": 8.5,
        "axes.grid": True,
        "grid.alpha": 0.3,
        "grid.linestyle": "--",
    })

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.0, 4.8), dpi=300)

    # Panel (a): Progressive Failure Stress-Strain Curves Across Stacking Sequences
    for r in summaries:
        ax1.plot(r["eps_pct"], r["sig_MPa"], color=r["color"], ls=r["ls"], lw=2.2, label=r["name"])
        ax1.scatter([r["FPF_eps_pct"]], [r["FPF_sig_MPa"]], color=r["color"], s=45, zorder=5)

    ax1.set_xlabel(r"Applied Laminate Axial Strain, $\varepsilon_x$ (%)")
    ax1.set_ylabel(r"Laminate Axial Stress, $\bar{\sigma}_x$ (MPa)")
    ax1.set_xlim(0.0, 1.75)
    ax1.set_ylim(0.0, 1180.0)
    ax1.set_title("(a) Progressive Failure Response by Layup (H = 1.00 mm)")
    ax1.legend(loc="upper left", framealpha=0.92)

    # Panel (b): Multi-Objective Stiffness & Strength Design Trade-Off
    labels = ["Quasi-Isotropic\n[0/+45/-45/90]s", "Cross-Ply\n[0/90]2s", "Axial-Biased\n[0_2/+45/-45]s"]
    x = np.arange(len(labels))
    width = 0.25

    ex_vals = [r["Ex0_GPa"] for r in summaries]
    fpf_vals = [r["FPF_sig_MPa"] / 10.0 for r in summaries]   # Scaled x0.1 (tens of MPa)
    ult_vals = [r["ULF_sig_MPa"] / 10.0 for r in summaries]   # Scaled x0.1 (tens of MPa)

    b1 = ax2.bar(x - width, ex_vals, width, color="#1f77b4", label=r"Axial Modulus $E_{x,0}$ (GPa)")
    b2 = ax2.bar(x, fpf_vals, width, color="#ff7f0e", label=r"FPF Stress ($\times 10$ MPa)")
    b3 = ax2.bar(x + width, ult_vals, width, color="#2ca02c", label=r"Ultimate Strength ($\times 10$ MPa)")

    for bars in (b1, b2, b3):
        for bar in bars:
            h = bar.get_height()
            ax2.annotate(f"{h:.1f}", xy=(bar.get_x() + bar.get_width() / 2, h),
                         xytext=(0, 3), textcoords="offset points", ha="center", fontsize=7.8)

    ax2.set_xticks(x)
    ax2.set_xticklabels(labels)
    ax2.set_ylabel("Normalized Performance Metric")
    ax2.set_ylim(0.0, 125.0)
    ax2.set_title("(b) Stiffness vs. Damage Threshold Design Trade-Off")
    ax2.legend(loc="upper left", framealpha=0.92)

    fig.tight_layout()
    fig6_path = out_dir / "fig6_layup_design_trade_study.png"
    fig.savefig(fig6_path)
    plt.close(fig)

    # Console Summary Table
    print("=" * 98)
    print("PROJECT 3 — STACKING SEQUENCE DESIGN TRADE STUDY (8 PLIES, H = 1.00 mm)")
    print("=" * 98)
    print(f"{'Layup':<32} | {'Ex0':>6} | {'Ey0':>6} | {'Gxy0':>6} | {'FPF Ply':>7} | {'FPF (%, MPa)':>15} | {'ULF (%, MPa)':>16}")
    print("-" * 98)
    for r in summaries:
        fpf_str = f"{r['FPF_eps_pct']:.2f}%, {r['FPF_sig_MPa']:.1f}"
        ulf_str = f"{r['ULF_eps_pct']:.2f}%, {r['ULF_sig_MPa']:.1f}"
        print(
            f"{r['name']:<32} | {r['Ex0_GPa']:6.2f} | {r['Ey0_GPa']:6.2f} | {r['Gxy0_GPa']:6.2f} | "
            f"{r['FPF_ply']:>7} | {fpf_str:>15} | {ulf_str:>16}"
        )
    print("-" * 98)
    print(f"Saved CSV      : {csv_path}")
    print(f"Saved Figure 6 : {fig6_path}")
    print("=" * 98)


if __name__ == "__main__":
    main()