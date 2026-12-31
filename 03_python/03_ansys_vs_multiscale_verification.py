"""
Project 3: Multiscale Modelling of Damage Development in Fibre-Reinforced Composites
Script 03: ANSYS Workbench 2026 R1 vs. Analytical Multiscale CLT Cross-Verification

Reads:
  - 03_python/results/laminate_pfa_response.csv (Scale 3 Python CLT PFA curve)
  - 04_ansys/ansys_wb_force_reaction.txt (ANSYS Workbench 2026 R1 Force Reaction data)

Outputs:
  - 03_python/results/ansys_vs_python_verification.csv
  - 05_verification_outputs/fig5_ansys_vs_python_pfa.png (300 DPI)
"""

import csv
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt


def load_python_pfa(csv_path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Loads strain (%), stress (MPa), and secant modulus (GPa) from Scale 3 CSV."""
    eps_pct, sig_mpa, e_sec = [], [], []
    with csv_path.open("r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            eps_pct.append(float(row["eps_x_pct"]))
            sig_mpa.append(float(row["sig_x_MPa"]))
            e_sec.append(float(row["secant_Ex_GPa"]))
    return np.array(eps_pct), np.array(sig_mpa), np.array(e_sec)


def load_ansys_force_reaction(
    txt_path: Path, area_mm2: float = 25.0, max_strain_pct: float = 1.75
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Parses ANSYS Workbench Tabular Data export (both 5-column [Time, Fx, Fy, Fz, Ftot]
    and 6-column [RowIndex, Time, Fx, Fy, Fz, Ftot] exports, in UTF-8 or UTF-16).
    """
    raw_bytes = txt_path.read_bytes()
    if raw_bytes.startswith((b"\xff\xfe", b"\xfe\xff")):
        text = raw_bytes.decode("utf-16")
    else:
        text = raw_bytes.decode("utf-8-sig", errors="ignore")

    time_s, fx_n = [], []
    for line in text.splitlines():
        parts = line.strip().split()
        if len(parts) < 2:
            continue
        try:
            vals = [float(p) for p in parts]
        except ValueError:
            continue

        # Detect leading integer row index (e.g., 1  5.7143e-003  -127.65 ...)
        if (
            len(vals) >= 3
            and vals[0].is_integer()
            and vals[0] >= 1.0
            and 0.0 < vals[1] <= 1.0
            and abs(vals[2]) > 10.0
        ):
            t_val, f_val = vals[1], vals[2]
        else:
            t_val, f_val = vals[0], vals[1]

        time_s.append(t_val)
        fx_n.append(abs(f_val))

    if not time_s:
        raise ValueError(f"No numeric rows found in {txt_path}. Verify the exported file.")

    t_arr = np.array(time_s, dtype=float)
    f_arr = np.array(fx_n, dtype=float)
    eps_pct = t_arr * max_strain_pct
    sig_mpa = f_arr / area_mm2

    # Prepend origin (0, 0) for clean plotting and initial modulus calculation
    eps_pct = np.insert(eps_pct, 0, 0.0)
    sig_mpa = np.insert(sig_mpa, 0, 0.0)
    f_arr = np.insert(f_arr, 0, 0.0)
    return eps_pct, sig_mpa, f_arr


def main() -> None:
    script_dir = Path(__file__).resolve().parent
    project_root = script_dir
    while project_root.name != "Project_3_Multiscale_Composite_Damage" and project_root.parent != project_root:
        project_root = project_root.parent

    py_csv = project_root / "03_python" / "results" / "laminate_pfa_response.csv"
    ansys_txt = project_root / "04_ansys" / "ansys_wb_force_reaction.txt"
    results_dir = project_root / "03_python" / "results"
    out_dir = project_root / "05_verification_outputs"
    results_dir.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)

    py_eps, py_sig, _ = load_python_pfa(py_csv)
    wb_eps, wb_sig, wb_force = load_ansys_force_reaction(ansys_txt, area_mm2=25.0, max_strain_pct=1.75)

    # 1. Initial Elastic Modulus (0% to 0.40% strain linear regime)
    py_e0 = (py_sig[400] / (py_eps[400] / 100.0)) / 1000.0       # GPa at 0.40% strain
    wb_e0 = (wb_sig[40] / (wb_eps[40] / 100.0)) / 1000.0         # GPa at 0.40% strain
    err_e0 = abs(wb_e0 - py_e0) / py_e0 * 100.0

    # 2. Detect ANSYS Local Stress Peaks (Damage Initiation Drops)
    drop_indices = [i for i in range(1, len(wb_sig) - 1) if wb_sig[i + 1] < wb_sig[i] * 0.99]
    if len(drop_indices) < 2:
        raise RuntimeError(
            f"Found only {len(drop_indices)} load drop(s) in {ansys_txt} (peak stress = {wb_sig.max():.2f} MPa). "
            "Make sure 04_ansys/ansys_wb_force_reaction.txt contains the latest nonlinear Force Reaction table "
            "that drops after 6127.4 N (90 deg FPF) and 12340 N (0 deg fiber rupture)."
        )

    wb_fpf_idx = drop_indices[0]
    wb_45_idx = drop_indices[1]
    wb_ulf_idx = int(np.argmax(wb_sig))

    py_fpf_eps, py_fpf_sig = 0.47, 241.01
    py_45_eps, py_45_sig = 0.66, 323.90
    py_ulf_eps, py_ulf_sig = 1.55, 662.30

    wb_fpf_eps, wb_fpf_sig = float(wb_eps[wb_fpf_idx]), float(wb_sig[wb_fpf_idx])
    wb_45_eps, wb_45_sig = float(wb_eps[wb_45_idx]), float(wb_sig[wb_45_idx])
    wb_ulf_eps, wb_ulf_sig = float(wb_eps[wb_ulf_idx]), float(wb_sig[wb_ulf_idx])

    assert err_e0 < 0.5, f"Initial stiffness mismatch: {err_e0:.3f}%"
    assert abs(wb_fpf_sig - py_fpf_sig) / py_fpf_sig * 100.0 < 3.0
    assert abs(wb_45_sig - py_45_sig) / py_45_sig * 100.0 < 3.0
    assert abs(wb_ulf_eps - py_ulf_eps) <= 0.02

    # 3. Export Interpolated Point-by-Point Comparison CSV
    py_sig_interp = np.interp(wb_eps, py_eps, py_sig)
    ver_csv = results_dir / "ansys_vs_python_verification.csv"
    with ver_csv.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow([
            "eps_x_pct", "ANSYS_Force_N", "ANSYS_sig_x_MPa",
            "Python_CLT_sig_x_MPa", "Diff_MPa"
        ])
        for i in range(len(wb_eps)):
            writer.writerow([
                f"{wb_eps[i]:.4f}",
                f"{wb_force[i]:.2f}",
                f"{wb_sig[i]:.3f}",
                f"{py_sig_interp[i]:.3f}",
                f"{wb_sig[i] - py_sig_interp[i]:.3f}",
            ])

    # 4. Generate Publication-Grade Figure 5 (300 DPI)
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

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.8), dpi=300)

    # Panel (a): Full Stress-Strain Comparison
    ax1.plot(py_eps, py_sig, color="#1f77b4", lw=2.2, label="Python Multiscale CLT PFA")
    ax1.plot(wb_eps, wb_sig, color="#d62728", ls="--", lw=2.1, label="ANSYS Workbench 2026 R1 (Hashin MPDG)")

    ax1.scatter(
        [wb_fpf_eps, wb_45_eps, wb_ulf_eps],
        [wb_fpf_sig, wb_45_sig, wb_ulf_sig],
        color="#111111", s=45, zorder=5, label="ANSYS Damage Milestones"
    )
    ax1.annotate(
        f"90° FPF\n({wb_fpf_eps:.2f}%, {wb_fpf_sig:.0f} MPa)",
        xy=(wb_fpf_eps, wb_fpf_sig), xytext=(0.12, 295),
        arrowprops=dict(arrowstyle="->", color="#333333", lw=1.0), fontsize=8.2, fontweight="bold"
    )
    ax1.annotate(
        f"±45° Matrix\n({wb_45_eps:.2f}%, {wb_45_sig:.0f} MPa)",
        xy=(wb_45_eps, wb_45_sig), xytext=(0.30, 405),
        arrowprops=dict(arrowstyle="->", color="#333333", lw=1.0), fontsize=8.2, fontweight="bold"
    )
    ax1.annotate(
        f"0° Fiber ULF\n({wb_ulf_eps:.2f}%, {wb_ulf_sig:.0f} MPa)",
        xy=(wb_ulf_eps, wb_ulf_sig), xytext=(1.12, 545),
        arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.1), fontsize=8.2, fontweight="bold", color="#d62728"
    )

    ax1.set_xlabel(r"Applied Laminate Axial Strain, $\varepsilon_x$ (%)")
    ax1.set_ylabel(r"Laminate Axial Stress, $\bar{\sigma}_x$ (MPa)")
    ax1.set_xlim(0.0, 1.75)
    ax1.set_ylim(0.0, 730.0)
    ax1.set_title(r"(a) $[0/+45/-45/90]_s$ Stress–Strain Cross-Verification")
    ax1.legend(loc="upper left", framealpha=0.92)

    # Panel (b): Zoomed Matrix-Cracking Initiation Regime (0% to 0.80% Strain)
    mask_py = py_eps <= 0.80
    mask_wb = wb_eps <= 0.80
    ax2.plot(py_eps[mask_py], py_sig[mask_py], color="#1f77b4", lw=2.3, label="Python Multiscale CLT PFA")
    ax2.plot(wb_eps[mask_wb], wb_sig[mask_wb], color="#d62728", ls="--", marker="o", markersize=2.8,
             lw=1.9, label="ANSYS Workbench 2026 R1")
    ax2.scatter([py_fpf_eps, py_45_eps], [py_fpf_sig, py_45_sig], color="#1f77b4", s=55, zorder=5)
    ax2.scatter([wb_fpf_eps, wb_45_eps], [wb_fpf_sig, wb_45_sig], color="#d62728", s=55, zorder=5)
    ax2.set_xlabel(r"Applied Laminate Axial Strain, $\varepsilon_x$ (%)")
    ax2.set_ylabel(r"Laminate Axial Stress, $\bar{\sigma}_x$ (MPa)")
    ax2.set_xlim(0.0, 0.80)
    ax2.set_ylim(0.0, 380.0)
    ax2.set_title("(b) Zoomed Matrix Damage Initiation Regime (FPF & ±45°)")
    ax2.legend(loc="upper left", framealpha=0.92)

    fig.tight_layout()
    fig5_path = out_dir / "fig5_ansys_vs_python_pfa.png"
    fig.savefig(fig5_path)
    plt.close(fig)

    # 5. Console Verification Summary
    print("=" * 84)
    print("PROJECT 3 — STAGE 4B: PYTHON MULTISCALE CLT VS. ANSYS WORKBENCH 2026 R1")
    print("=" * 84)
    print(f"{'Metric':<38} | {'Python CLT':>12} | {'ANSYS WB':>12} | {'Rel. Diff':>10}")
    print("-" * 84)
    print(f"{'Initial Laminate Modulus Ex0 (GPa)':<38} | {py_e0:12.2f} | {wb_e0:12.2f} | {err_e0:9.2f}%")
    print(f"{'FPF Strain (90 deg Matrix) (%)':<38} | {py_fpf_eps:12.2f} | {wb_fpf_eps:12.2f} | {abs(wb_fpf_eps-py_fpf_eps)/py_fpf_eps*100:9.2f}%")
    print(f"{'FPF Stress (90 deg Matrix) (MPa)':<38} | {py_fpf_sig:12.2f} | {wb_fpf_sig:12.2f} | {abs(wb_fpf_sig-py_fpf_sig)/py_fpf_sig*100:9.2f}%")
    print(f"{'Off-Axis +/-45 deg Matrix Strain (%)':<38} | {py_45_eps:12.2f} | {wb_45_eps:12.2f} | {abs(wb_45_eps-py_45_eps)/py_45_eps*100:9.2f}%")
    print(f"{'Off-Axis +/-45 deg Matrix Stress (MPa)':<38} | {py_45_sig:12.2f} | {wb_45_sig:12.2f} | {abs(wb_45_sig-py_45_sig)/py_45_sig*100:9.2f}%")
    print(f"{'Ultimate Fiber Rupture Strain (%)':<38} | {py_ulf_eps:12.2f} | {wb_ulf_eps:12.2f} | {abs(wb_ulf_eps-py_ulf_eps)/py_ulf_eps*100:9.2f}%")
    print(f"{'Ultimate Laminate Peak Stress (MPa)':<38} | {py_ulf_sig:12.2f} | {wb_ulf_sig:12.2f} | {abs(wb_ulf_sig-py_ulf_sig)/py_ulf_sig*100:9.2f}%")
    print("-" * 84)
    print("ALL CROSS-VERIFICATION BENCHMARKS PASSED.")
    print(f"Saved Verification CSV : {ver_csv}")
    print(f"Saved Figure 5         : {fig5_path}")
    print("=" * 84)


if __name__ == "__main__":
    main()