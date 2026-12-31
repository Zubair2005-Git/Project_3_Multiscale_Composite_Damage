"""
Project 3: Multiscale Modelling of Damage Development in Fibre-Reinforced Composites
Script 02: Scale 2 (Ply Failure Initiation) & Scale 3 (Laminate Progressive Damage)

Implements:
  1. Scale 2: Hashin (1980) mode-separated failure indices (F_ft, F_fc, F_mt, F_mc)
     and Tsai-Wu (1971) quadratic interaction envelope in (sigma_22, tau_12) and
     (sigma_11, sigma_22) stress planes for AS4 / 3501-6 UD lamina.
  2. Scale 3: Classical Laminate Theory (CLT) Progressive Failure Analysis (PFA)
     for a symmetric quasi-isotropic [0/+45/-45/90]_s laminate under uniaxial
     tension, tracking First-Ply Failure (FPF), stiffness degradation, ply stress
     redistribution, and Ultimate Laminate Failure (ULF).
"""

import csv
import math
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt


# -----------------------------------------------------------------------------
# 1. Scale 2: Mesoscale Ply Failure Criteria (Hashin 1980 & Tsai-Wu 1971)
# -----------------------------------------------------------------------------
def hashin_indices(
    s1: float, s2: float, t12: float,
    xt: float, xc: float, yt: float, yc: float, s12: float, s23: float,
    alpha: float = 1.0
) -> dict:
    """Evaluates mode-separated Hashin (1980) failure exposure indices."""
    if s1 >= 0.0:
        f_ft = (s1 / xt) ** 2 + alpha * (t12 / s12) ** 2
        f_fc = 0.0
    else:
        f_ft = 0.0
        f_fc = (s1 / xc) ** 2

    if s2 >= 0.0:
        f_mt = (s2 / yt) ** 2 + (t12 / s12) ** 2
        f_mc = 0.0
    else:
        f_mt = 0.0
        f_mc = (s2 / (2.0 * s23)) ** 2 + (((yc / (2.0 * s23)) ** 2) - 1.0) * (s2 / yc) + (t12 / s12) ** 2

    return {"F_ft": f_ft, "F_fc": f_fc, "F_mt": f_mt, "F_mc": f_mc}


def tsai_wu_index(
    s1: float, s2: float, t12: float,
    xt: float, xc: float, yt: float, yc: float, s12: float,
    f12_star: float = -0.5
) -> float:
    """Evaluates Tsai-Wu (1971) quadratic plane-stress failure index."""
    f1 = 1.0 / xt - 1.0 / xc
    f2 = 1.0 / yt - 1.0 / yc
    f11 = 1.0 / (xt * xc)
    f22 = 1.0 / (yt * yc)
    f66 = 1.0 / (s12 ** 2)
    f12 = f12_star * math.sqrt(f11 * f22)
    return f1 * s1 + f2 * s2 + f11 * (s1 ** 2) + f22 * (s2 ** 2) + f66 * (t12 ** 2) + 2.0 * f12 * s1 * s2


def radial_failure_radius(eval_fn, cos_phi: float, sin_phi: float, r_max: float = 5000.0) -> float:
    """Finds radial distance R > 0 where failure index f(R*cos_phi, R*sin_phi) = 1.0."""
    lo, hi = 0.0, r_max
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if eval_fn(mid * cos_phi, mid * sin_phi) < 1.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


# -----------------------------------------------------------------------------
# 2. Scale 3: Classical Laminate Theory & Continuum Damage Stiffness Matrix
# -----------------------------------------------------------------------------
def damaged_reduced_stiffness_q(
    e1: float, e2: float, g12: float, nu12: float,
    df: float, dm: float, ds: float
) -> np.ndarray:
    """
    Computes damaged plane-stress reduced stiffness matrix Q_d in local (1, 2)
    coordinates with internal damage variables df, dm, ds in [0, 1).
    """
    e1_d = (1.0 - df) * e1
    e2_d = (1.0 - dm) * e2
    g12_d = (1.0 - ds) * g12
    nu12_d = (1.0 - df) * (1.0 - dm) * nu12
    nu21_d = nu12_d * (e2_d / e1_d)

    denom = 1.0 - nu12_d * nu21_d
    q11 = e1_d / denom
    q22 = e2_d / denom
    q12 = (nu12_d * e2_d) / denom
    q66 = g12_d
    return np.array([
        [q11, q12, 0.0],
        [q12, q22, 0.0],
        [0.0, 0.0, q66],
    ], dtype=float)


def strain_transform_matrix(theta_deg: float) -> np.ndarray:
    """Transforms global engineering strain [ex, ey, gxy]^T to local [e1, e2, g12]^T."""
    th = math.radians(theta_deg)
    c = math.cos(th)
    s = math.sin(th)
    c2, s2, cs = c * c, s * s, c * s
    return np.array([
        [c2, s2, cs],
        [s2, c2, -cs],
        [-2.0 * cs, 2.0 * cs, c2 - s2],
    ], dtype=float)


def transform_q_bar(q_local: np.ndarray, theta_deg: float) -> np.ndarray:
    """Transforms local Q_d to global laminate coordinates: Q_bar = T_eps^T @ Q_d @ T_eps."""
    t_eps = strain_transform_matrix(theta_deg)
    return t_eps.T @ q_local @ t_eps


def main() -> None:
    # -------------------------------------------------------------------------
    # 1. Directory Setup
    # -------------------------------------------------------------------------
    script_dir = Path(__file__).resolve().parent
    project_root = script_dir
    while project_root.name != "Project_3_Multiscale_Composite_Damage" and project_root.parent != project_root:
        project_root = project_root.parent

    results_dir = project_root / "03_python" / "results"
    out_dir = project_root / "05_verification_outputs"
    results_dir.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)

    # -------------------------------------------------------------------------
    # 2. AS4 / 3501-6 UD Lamina Elastic & Strength Properties (Soden et al., 1998)
    # -------------------------------------------------------------------------
    E1 = 126000.0   # MPa (126.0 GPa)
    E2 = 11000.0    # MPa (11.0 GPa)
    G12 = 6600.0    # MPa (6.60 GPa)
    nu12 = 0.28     # -

    XT = 1950.0     # MPa (Longitudinal tensile strength)
    XC = 1480.0     # MPa (Longitudinal compressive strength)
    YT = 48.0       # MPa (Transverse tensile strength)
    YC = 200.0      # MPa (Transverse compressive strength)
    S12 = 79.0      # MPa (In-plane shear strength)
    S23 = 79.0      # MPa (Transverse shear strength)

    # -------------------------------------------------------------------------
    # 3. Automated Scale 2 Uniaxial Strength Recovery Checks
    # -------------------------------------------------------------------------
    assert abs(hashin_indices(XT, 0.0, 0.0, XT, XC, YT, YC, S12, S23)["F_ft"] - 1.0) < 1e-12
    assert abs(hashin_indices(-XC, 0.0, 0.0, XT, XC, YT, YC, S12, S23)["F_fc"] - 1.0) < 1e-12
    assert abs(hashin_indices(0.0, YT, 0.0, XT, XC, YT, YC, S12, S23)["F_mt"] - 1.0) < 1e-12
    assert abs(hashin_indices(0.0, -YC, 0.0, XT, XC, YT, YC, S12, S23)["F_mc"] - 1.0) < 1e-12
    assert abs(tsai_wu_index(XT, 0.0, 0.0, XT, XC, YT, YC, S12) - 1.0) < 1e-12
    assert abs(tsai_wu_index(0.0, -YC, 0.0, XT, XC, YT, YC, S12) - 1.0) < 1e-12

    # -------------------------------------------------------------------------
    # 4. Generate Scale 2 Biaxial Failure Envelopes
    # -------------------------------------------------------------------------
    angles = np.linspace(0.0, 2.0 * math.pi, 361)

    # Plane A: (sigma_22, tau_12) transverse-shear interaction
    s2_hashin, t12_hashin = [], []
    s2_tw, t12_tw = [], []
    for phi in angles:
        c, s = math.cos(phi), math.sin(phi)
        r_h = radial_failure_radius(
            lambda x, y: max(hashin_indices(0.0, x, y, XT, XC, YT, YC, S12, S23).values()),
            c, s, r_max=400.0
        )
        r_t = radial_failure_radius(
            lambda x, y: tsai_wu_index(0.0, x, y, XT, XC, YT, YC, S12),
            c, s, r_max=400.0
        )
        s2_hashin.append(r_h * c)
        t12_hashin.append(r_h * s)
        s2_tw.append(r_t * c)
        t12_tw.append(r_t * s)

    # Plane B: (sigma_11, sigma_22) longitudinal-transverse biaxial interaction
    s1_hashin, s2b_hashin = [], []
    s1_tw, s2b_tw = [], []
    for phi in angles:
        c, s = math.cos(phi), math.sin(phi)
        r_h = radial_failure_radius(
            lambda x, y: max(hashin_indices(x, y, 0.0, XT, XC, YT, YC, S12, S23).values()),
            c, s, r_max=2500.0
        )
        r_t = radial_failure_radius(
            lambda x, y: tsai_wu_index(x, y, 0.0, XT, XC, YT, YC, S12),
            c, s, r_max=2500.0
        )
        s1_hashin.append(r_h * c)
        s2b_hashin.append(r_h * s)
        s1_tw.append(r_t * c)
        s2b_tw.append(r_t * s)

    env_csv = results_dir / "biaxial_failure_envelopes.csv"
    with env_csv.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow([
            "Angle_deg",
            "PlaneA_s22_Hashin_MPa", "PlaneA_t12_Hashin_MPa",
            "PlaneA_s22_TsaiWu_MPa", "PlaneA_t12_TsaiWu_MPa",
            "PlaneB_s11_Hashin_MPa", "PlaneB_s22_Hashin_MPa",
            "PlaneB_s11_TsaiWu_MPa", "PlaneB_s22_TsaiWu_MPa"
        ])
        for i, ang in enumerate(np.degrees(angles)):
            writer.writerow([
                f"{ang:.1f}",
                f"{s2_hashin[i]:.3f}", f"{t12_hashin[i]:.3f}",
                f"{s2_tw[i]:.3f}", f"{t12_tw[i]:.3f}",
                f"{s1_hashin[i]:.3f}", f"{s2b_hashin[i]:.3f}",
                f"{s1_tw[i]:.3f}", f"{s2b_tw[i]:.3f}",
            ])

    # -------------------------------------------------------------------------
    # 5. Scale 3: Progressive Failure Analysis of [0/+45/-45/90]_s Laminate
    # -------------------------------------------------------------------------
    layup_deg = [0.0, 45.0, -45.0, 90.0, 90.0, -45.0, 45.0, 0.0]
    n_plies = len(layup_deg)
    t_ply = 0.125  # mm
    h_total = n_plies * t_ply  # 1.00 mm

    # Continuum Damage Mechanics (CDM) degradation factors upon mode initiation
    # Matches standard instantaneous/stiffness-reduction ply discounting (ANSYS / Camanho)
    DM_DEGRADED = 0.95   # 95% transverse matrix stiffness loss (5% residual)
    DS_DEGRADED = 0.90   # 90% in-plane shear stiffness loss (10% residual)
    DF_DEGRADED = 0.99   # 99% longitudinal fiber stiffness loss (1% residual)

    # Verify initial symmetric quasi-isotropic stiffness (Ex0 == Ey0)
    q0_local = damaged_reduced_stiffness_q(E1, E2, G12, nu12, 0.0, 0.0, 0.0)
    a_star_0 = sum(transform_q_bar(q0_local, th) * t_ply for th in layup_deg) / h_total
    s_star_0 = np.linalg.inv(a_star_0)
    ex_0 = 1.0 / s_star_0[0, 0]
    ey_0 = 1.0 / s_star_0[1, 1]
    nuxy_0 = -s_star_0[0, 1] / s_star_0[0, 0]
    assert abs(ex_0 - ey_0) < 1e-8, f"Quasi-isotropic mismatch: Ex0={ex_0}, Ey0={ey_0}"

    # Damage state arrays per ply
    df_ply = np.zeros(n_plies)
    dm_ply = np.zeros(n_plies)
    ds_ply = np.zeros(n_plies)

    eps_x_grid = np.linspace(0.0, 0.0175, 1751)  # 0.001% strain increment
    pfa_records = []
    damage_events = []

    for eps_x in eps_x_grid:
        # Sub-iterate at fixed eps_x until internal damage state & lateral equilibrium converge
        for _ in range(6):
            q_bars = [
                transform_q_bar(
                    damaged_reduced_stiffness_q(E1, E2, G12, nu12, df_ply[k], dm_ply[k], ds_ply[k]),
                    layup_deg[k]
                )
                for k in range(n_plies)
            ]
            a_star = sum(qb * t_ply for qb in q_bars) / h_total

            # Uniaxial global membrane loading: sigma_y = 0, tau_xy = 0
            a_sub = a_star[1:, 1:]
            rhs = -eps_x * a_star[1:, 0]
            eps_y, gamma_xy = np.linalg.solve(a_sub, rhs)
            eps_global = np.array([eps_x, eps_y, gamma_xy])
            sig_global = a_star @ eps_global
            sig_x = float(sig_global[0])

            newly_damaged = False
            ply_s1 = np.zeros(n_plies)
            ply_s2 = np.zeros(n_plies)
            ply_t12 = np.zeros(n_plies)
            ply_fft = np.zeros(n_plies)
            ply_fmt = np.zeros(n_plies)

            for k, th in enumerate(layup_deg):
                eps_loc = strain_transform_matrix(th) @ eps_global
                q_loc = damaged_reduced_stiffness_q(E1, E2, G12, nu12, df_ply[k], dm_ply[k], ds_ply[k])
                sig_loc = q_loc @ eps_loc
                s1, s2, t12 = float(sig_loc[0]), float(sig_loc[1]), float(sig_loc[2])
                ply_s1[k], ply_s2[k], ply_t12[k] = s1, s2, t12

                idx_h = hashin_indices(s1, s2, t12, XT, XC, YT, YC, S12, S23)
                ply_fft[k] = idx_h["F_ft"]
                ply_fmt[k] = max(idx_h["F_mt"], idx_h["F_mc"])

                # Trigger matrix/shear cracking if intact
                if dm_ply[k] == 0.0 and ply_fmt[k] >= 1.0:
                    dm_ply[k] = DM_DEGRADED
                    ds_ply[k] = DS_DEGRADED
                    newly_damaged = True
                    mode_lbl = "Matrix Tension (F_mt >= 1)" if idx_h["F_mt"] >= 1.0 else "Matrix Compression (F_mc >= 1)"
                    damage_events.append({
                        "eps_x_pct": eps_x * 100.0,
                        "sig_x_MPa": sig_x,
                        "ply_angle": th,
                        "mode": mode_lbl,
                    })

                # Trigger longitudinal fiber rupture if intact
                if df_ply[k] == 0.0 and (idx_h["F_ft"] >= 1.0 or idx_h["F_fc"] >= 1.0):
                    df_ply[k] = DF_DEGRADED
                    dm_ply[k] = max(dm_ply[k], DM_DEGRADED)
                    ds_ply[k] = max(ds_ply[k], DS_DEGRADED)
                    newly_damaged = True
                    mode_lbl = "Fiber Tension Rupture (F_ft >= 1)" if idx_h["F_ft"] >= 1.0 else "Fiber Compression (F_fc >= 1)"
                    damage_events.append({
                        "eps_x_pct": eps_x * 100.0,
                        "sig_x_MPa": sig_x,
                        "ply_angle": th,
                        "mode": mode_lbl,
                    })

            if not newly_damaged:
                break

        secant_ex = (sig_x / eps_x) if eps_x > 0.0 else ex_0
        pfa_records.append({
            "eps_x": eps_x,
            "eps_x_pct": eps_x * 100.0,
            "sig_x_MPa": sig_x,
            "secant_Ex_GPa": secant_ex / 1000.0,
            "s1_0deg_MPa": ply_s1[0],
            "s2_90deg_MPa": ply_s2[3],
            "t12_45deg_MPa": abs(ply_t12[1]),
            "s2_45deg_MPa": ply_s2[1],
            "df_0deg": df_ply[0],
            "dm_45deg": dm_ply[1],
            "dm_90deg": dm_ply[3],
        })

    # Extract headline FPF and ULF milestones
    unique_events = []
    seen_keys = set()
    for ev in damage_events:
        key = (abs(ev["ply_angle"]), ev["mode"])
        if key not in seen_keys:
            seen_keys.add(key)
            unique_events.append(ev)

    fpf_event = unique_events[0]
    ulf_event = [ev for ev in unique_events if "Fiber" in ev["mode"]][0]
    peak_stress_mpa = max(r["sig_x_MPa"] for r in pfa_records)

    assert fpf_event["ply_angle"] == 90.0, f"Expected 90 deg FPF first, got {fpf_event}"
    assert ulf_event["ply_angle"] == 0.0, f"Expected 0 deg fiber rupture at ULF, got {ulf_event}"
    assert fpf_event["sig_x_MPa"] < peak_stress_mpa

    # Export Scale 3 Progressive Failure CSV
    pfa_csv = results_dir / "laminate_pfa_response.csv"
    with pfa_csv.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(pfa_records[0].keys()))
        writer.writeheader()
        writer.writerows(pfa_records)

    # -------------------------------------------------------------------------
    # 6. Publication-Grade Figures (300 DPI)
    # -------------------------------------------------------------------------
    plt.rcParams.update({
        "font.size": 10,
        "axes.titlesize": 11,
        "axes.titleweight": "bold",
        "axes.labelsize": 10,
        "legend.fontsize": 8.5,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "axes.grid": True,
        "grid.alpha": 0.3,
        "grid.linestyle": "--",
    })

    # --- FIGURE 3: Scale 2 Biaxial Failure Envelopes ---
    fig3, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(11.5, 4.7), dpi=300)

    ax_a.plot(s2_hashin, t12_hashin, color="#1f77b4", lw=2.2, label="Hashin (1980) Mode-Separated")
    ax_a.plot(s2_tw, t12_tw, color="#ff7f0e", ls="--", lw=1.9, label=r"Tsai–Wu ($F_{12}^* = -0.5$)")
    ax_a.axvline(0.0, color="#7f7f7f", lw=0.9)
    ax_a.axhline(0.0, color="#7f7f7f", lw=0.9)
    ax_a.scatter([YT, -YC, 0.0], [0.0, 0.0, S12], color="#d62728", s=50, zorder=5,
                 label=rf"UD Strengths ($Y_T={YT:.0f}$, $Y_C={YC:.0f}$, $S_{{12}}={S12:.0f}$ MPa)")
    ax_a.set_xlabel(r"Transverse Normal Stress, $\sigma_{22}$ (MPa)")
    ax_a.set_ylabel(r"In-Plane Shear Stress, $\tau_{12}$ (MPa)")
    ax_a.set_title(r"(a) Transverse–Shear Envelope ($\sigma_{22}\text{–}\tau_{12}$)")
    ax_a.legend(loc="upper left", framealpha=0.92)

    ax_b.plot(s1_hashin, s2b_hashin, color="#1f77b4", lw=2.2, label="Hashin (1980) Mode-Separated")
    ax_b.plot(s1_tw, s2b_tw, color="#ff7f0e", ls="--", lw=1.9, label=r"Tsai–Wu ($F_{12}^* = -0.5$)")
    ax_b.axvline(0.0, color="#7f7f7f", lw=0.9)
    ax_b.axhline(0.0, color="#7f7f7f", lw=0.9)
    ax_b.scatter([XT, -XC, 0.0, 0.0], [0.0, 0.0, YT, -YC], color="#d62728", s=50, zorder=5,
                 label=rf"UD Strengths ($X_T={XT:.0f}$, $X_C={XC:.0f}$ MPa)")
    ax_b.set_xlabel(r"Longitudinal Fiber Stress, $\sigma_{11}$ (MPa)")
    ax_b.set_ylabel(r"Transverse Normal Stress, $\sigma_{22}$ (MPa)")
    ax_b.set_title(r"(b) Biaxial Normal Envelope ($\sigma_{11}\text{–}\sigma_{22}$)")
    ax_b.legend(loc="lower left", framealpha=0.92)

    fig3.tight_layout()
    fig3_path = out_dir / "fig3_ply_failure_envelopes.png"
    fig3.savefig(fig3_path)
    plt.close(fig3)

    # --- FIGURE 4: Scale 3 Progressive Laminate Stress-Strain & Ply Load Redistribution ---
    fig4, (ax_l, ax_r) = plt.subplots(1, 2, figsize=(11.6, 4.7), dpi=300)

    eps_pct = np.array([r["eps_x_pct"] for r in pfa_records])
    sig_laminate = np.array([r["sig_x_MPa"] for r in pfa_records])
    s1_0 = np.array([r["s1_0deg_MPa"] for r in pfa_records])
    s2_90 = np.array([r["s2_90deg_MPa"] for r in pfa_records])
    t12_45 = np.array([r["t12_45deg_MPa"] for r in pfa_records])

    # (a) Macroscopic Laminate Stress-Strain Response
    ax_l.plot(eps_pct, sig_laminate, color="#1f77b4", lw=2.3, label=r"$[0/+45/-45/90]_s$ Progressive Damage")
    ax_l.plot(eps_pct, (ex_0 / 1000.0) * (eps_pct / 100.0) * 1000.0, color="#7f7f7f", ls=":", lw=1.4,
              label=rf"Undamaged Linear CLT ($E_{{x,0}} = {ex_0/1000.0:.2f}$ GPa)")

    for ev, col, dy in [
        (unique_events[0], "#2ca02c", 45),
        (unique_events[1], "#ff7f0e", 55),
        (ulf_event, "#d62728", -75),
    ]:
        ax_l.scatter([ev["eps_x_pct"]], [ev["sig_x_MPa"]], color=col, s=65, zorder=5)
        lbl_short = (
            f"FPF (90° Matrix)\n({ev['eps_x_pct']:.2f}%, {ev['sig_x_MPa']:.0f} MPa)"
            if ev["ply_angle"] == 90.0 else
            f"±45° Matrix/Shear\n({ev['eps_x_pct']:.2f}%, {ev['sig_x_MPa']:.0f} MPa)"
            if abs(ev["ply_angle"]) == 45.0 else
            f"ULF (0° Fiber)\n({ev['eps_x_pct']:.2f}%, {peak_stress_mpa:.0f} MPa)"
        )
        ax_l.annotate(
            lbl_short,
            xy=(ev["eps_x_pct"], ev["sig_x_MPa"]),
            xytext=(ev["eps_x_pct"] - 0.18 if ev["ply_angle"] == 0.0 else ev["eps_x_pct"] + 0.06,
                    ev["sig_x_MPa"] + dy),
            arrowprops=dict(arrowstyle="->", color=col, lw=1.1),
            fontsize=8.2, fontweight="bold", color=col
        )

    ax_l.set_xlabel(r"Applied Laminate Axial Strain, $\varepsilon_x$ (%)")
    ax_l.set_ylabel(r"Laminate Axial Stress, $\bar{\sigma}_x$ (MPa)")
    ax_l.set_ylim(0, 740)
    ax_l.set_title(r"(a) Macroscale $[0/+45/-45/90]_s$ Stress–Strain Curve")
    ax_l.legend(loc="upper left", framealpha=0.92)

    # (b) Mesoscale Ply Stress Evolution & Load Shedding
    ax_r.plot(eps_pct, s1_0 / 10.0, color="#1f77b4", lw=2.1, label=r"$0^\circ$ Ply $\sigma_{11} / 10$ (MPa)")
    ax_r.plot(eps_pct, t12_45, color="#ff7f0e", lw=2.0, label=r"$\pm 45^\circ$ Ply $|\tau_{12}|$ (MPa)")
    ax_r.plot(eps_pct, s2_90, color="#2ca02c", lw=2.0, label=r"$90^\circ$ Ply $\sigma_{22}$ (MPa)")
    ax_r.axhline(YT, color="#2ca02c", ls="--", lw=1.1, alpha=0.75, label=rf"$Y_T = {YT:.0f}$ MPa")
    ax_r.axhline(S12, color="#ff7f0e", ls="--", lw=1.1, alpha=0.75, label=rf"$S_{{12}} = {S12:.0f}$ MPa")
    ax_r.set_xlabel(r"Applied Laminate Axial Strain, $\varepsilon_x$ (%)")
    ax_r.set_ylabel("Local Ply Stress Component (MPa)")
    ax_r.set_ylim(0, 220)
    ax_r.set_title("(b) Ply Stress Evolution & Load Shedding")
    ax_r.legend(loc="upper left", framealpha=0.92)

    fig4.tight_layout()
    fig4_path = out_dir / "fig4_laminate_progressive_failure.png"
    fig4.savefig(fig4_path)
    plt.close(fig4)

    # -------------------------------------------------------------------------
    # 7. Console Summary Report
    # -------------------------------------------------------------------------
    print("=" * 80)
    print("PROJECT 3 — SCALES 2 & 3: PLY FAILURE & [0/+45/-45/90]_s LAMINATE PFA")
    print("=" * 80)
    print(f"Layup            : [0/+45/-45/90]_s (8 plies, t_ply = {t_ply:.3f} mm, H = {h_total:.2f} mm)")
    print(f"Initial Laminate : Ex0 = {ex_0/1000.0:.2f} GPa, Ey0 = {ey_0/1000.0:.2f} GPa, nu_xy0 = {nuxy_0:.4f}")
    print("-" * 80)
    print("[PROGRESSIVE DAMAGE MILESTONES]")
    for ev in unique_events:
        print(
            f"  eps_x = {ev['eps_x_pct']:5.2f}% | sigma_x = {ev['sig_x_MPa']:6.2f} MPa | "
            f"Ply {ev['ply_angle']:+5.1f} deg | {ev['mode']}"
        )
    print(f"  Peak Laminate Ultimate Strength (ULF): {peak_stress_mpa:.2f} MPa")
    print("-" * 80)
    print("ALL MESOSCALE & MACROSCALE PROGRESSIVE DAMAGE CHECKS PASSED.")
    print(f"Saved Envelopes CSV : {env_csv}")
    print(f"Saved Laminate CSV  : {pfa_csv}")
    print(f"Saved Figure 3      : {fig3_path}")
    print(f"Saved Figure 4      : {fig4_path}")
    print("=" * 80)


if __name__ == "__main__":
    main()