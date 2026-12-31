
"""
Project 3: Multiscale Modelling of Damage Development in Fibre-Reinforced Composites
Script 01: Scale 1 Microscale Homogenization (Constituents -> UD Lamina)

Models implemented across fiber volume fraction V_f in [0.0, 0.80]:
  1. Voigt-Reuss (Rule of Mixtures bounds)
  2. Halpin-Tsai semi-empirical equations (xi_E2 = 2.0, xi_G12 = 1.0)
  3. Chamis square-array micromechanical formulation (sqrt(V_f) scaling)
  4. Mori-Tanaka mean-field Eshelby/Hill closure for aligned transversely
     isotropic cylindrical fibers in an isotropic matrix

Benchmark Material: AS4 / 3501-6 Carbon-Epoxy (Soden, Hinton, & Kaddour, 1998)
"""

import csv
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt


def voigt_reuss(vf: np.ndarray, ef1: float, ef2: float, gf12: float, nuf12: float,
                em: float, gm: float, num: float) -> dict:
    vm = 1.0 - vf
    e1_voigt = vf * ef1 + vm * em
    nu12_voigt = vf * nuf12 + vm * num
    e2_voigt = vf * ef2 + vm * em
    g12_voigt = vf * gf12 + vm * gm

    e2_reuss = 1.0 / (vf / ef2 + vm / em)
    g12_reuss = 1.0 / (vf / gf12 + vm / gm)
    return {
        "E1_voigt": e1_voigt,
        "nu12_voigt": nu12_voigt,
        "E2_voigt": e2_voigt,
        "G12_voigt": g12_voigt,
        "E2_reuss": e2_reuss,
        "G12_reuss": g12_reuss,
    }


def halpin_tsai(vf: np.ndarray, ef1: float, ef2: float, gf12: float, nuf12: float,
                em: float, gm: float, num: float, xi_e2: float = 2.0, xi_g12: float = 1.0) -> dict:
    vm = 1.0 - vf
    e1 = vf * ef1 + vm * em
    nu12 = vf * nuf12 + vm * num

    eta_e2 = ((ef2 / em) - 1.0) / ((ef2 / em) + xi_e2)
    e2 = em * (1.0 + xi_e2 * eta_e2 * vf) / (1.0 - eta_e2 * vf)

    eta_g12 = ((gf12 / gm) - 1.0) / ((gf12 / gm) + xi_g12)
    g12 = gm * (1.0 + xi_g12 * eta_g12 * vf) / (1.0 - eta_g12 * vf)
    return {"E1": e1, "E2": e2, "G12": g12, "nu12": nu12}


def chamis_model(vf: np.ndarray, ef1: float, ef2: float, gf12: float, gf23: float, nuf12: float,
                 em: float, gm: float, num: float) -> dict:
    vm = 1.0 - vf
    sqrt_vf = np.sqrt(vf)
    e1 = vf * ef1 + vm * em
    nu12 = vf * nuf12 + vm * num
    e2 = em / (1.0 - sqrt_vf * (1.0 - em / ef2))
    g12 = gm / (1.0 - sqrt_vf * (1.0 - gm / gf12))
    g23 = gm / (1.0 - sqrt_vf * (1.0 - gm / gf23))
    nu23 = e2 / (2.0 * g23) - 1.0
    return {"E1": e1, "E2": e2, "G12": g12, "G23": g23, "nu12": nu12, "nu23": nu23}


def mori_tanaka_transversely_isotropic(
    vf: np.ndarray,
    ef1: float, ef2: float, gf12: float, gf23: float, nuf12: float,
    em: float, gm: float, num: float
) -> dict:
    """
    Exact closed-form Mori-Tanaka / Hill moduli homogenization for aligned
    transversely isotropic cylindrical fibers in an isotropic matrix.
    """
    vm = 1.0 - vf

    # Fiber transverse Poisson's ratio and Hill moduli (k_f, l_f, n_f, m_f, p_f)
    nuf23 = ef2 / (2.0 * gf23) - 1.0
    kf = ef2 / (2.0 * (1.0 - nuf23 - 2.0 * (nuf12 ** 2) * (ef2 / ef1)))
    lf = 2.0 * kf * nuf12
    nf = ef1 + (lf ** 2) / kf
    mf = gf23
    pf = gf12

    # Isotropic matrix Hill moduli (k_m, l_m, n_m, m_m, p_m)
    km = em / (2.0 * (1.0 + num) * (1.0 - 2.0 * num))
    lm = 2.0 * km * num
    nm = em + (lm ** 2) / km
    mm = gm
    pm = gm

    # Effective plane-strain bulk modulus k*
    k_eff = km + vf / (1.0 / (kf - km) + vm / (km + mm))

    # Hill's exact universal connections for l* and n*
    slope = (lf - lm) / (kf - km)
    l_eff = lm + slope * (k_eff - km)
    n_eff = nm + vf * (nf - nm) + (slope ** 2) * (k_eff - km - vf * (kf - km))

    # Effective axial shear modulus p* = G12*
    p_eff = pm + vf / (1.0 / (pf - pm) + vm / (2.0 * pm))

    # Effective transverse shear modulus m* = G23*
    denom_m = 1.0 / (mf - mm) + (vm * (km + 2.0 * mm)) / (2.0 * mm * (km + mm))
    m_eff = mm + vf / denom_m

    # Recover effective engineering constants
    e1 = n_eff - (l_eff ** 2) / k_eff
    nu12 = l_eff / (2.0 * k_eff)
    g12 = p_eff
    g23 = m_eff
    e2 = (4.0 * m_eff) / (1.0 + m_eff * (1.0 / k_eff + 4.0 * (nu12 ** 2) / e1))
    nu23 = e2 / (2.0 * g23) - 1.0

    return {"E1": e1, "E2": e2, "G12": g12, "G23": g23, "nu12": nu12, "nu23": nu23}


def main() -> None:
    script_dir = Path(__file__).resolve().parent
    project_root = script_dir
    while project_root.name != "Project_3_Multiscale_Composite_Damage" and project_root.parent != project_root:
        project_root = project_root.parent

    results_dir = project_root / "03_python" / "results"
    out_dir = project_root / "05_verification_outputs"
    results_dir.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)

    Ef1 = 225.0
    Ef2 = 15.0
    Gf12 = 15.0
    Gf23 = 7.0
    nuf12 = 0.20

    Em = 4.20
    num = 0.34
    Gm = Em / (2.0 * (1.0 + num))

    vf_ref = 0.60
    exp_ud = {"E1": 126.0, "E2": 11.0, "G12": 6.60, "nu12": 0.28}

    vf_grid = np.linspace(0.0, 0.80, 161)
    vr = voigt_reuss(vf_grid, Ef1, Ef2, Gf12, nuf12, Em, Gm, num)
    ht = halpin_tsai(vf_grid, Ef1, Ef2, Gf12, nuf12, Em, Gm, num)
    ch = chamis_model(vf_grid, Ef1, Ef2, Gf12, Gf23, nuf12, Em, Gm, num)
    mt = mori_tanaka_transversely_isotropic(vf_grid, Ef1, Ef2, Gf12, Gf23, nuf12, Em, Gm, num)

    idx_60 = int(np.argmin(np.abs(vf_grid - vf_ref)))
    assert abs(vf_grid[idx_60] - vf_ref) < 1e-12

    assert abs(mt["E1"][0] - Em) < 1e-10 and abs(mt["E2"][0] - Em) < 1e-10
    assert abs(mt["G12"][0] - Gm) < 1e-10 and abs(mt["nu12"][0] - num) < 1e-10

    interior = slice(1, None)
    assert np.all(vr["E2_reuss"][interior] < mt["E2"][interior])
    assert np.all(mt["E2"][interior] < Ef2)
    assert np.all(vr["G12_reuss"][interior] < mt["G12"][interior])
    assert np.all(mt["G12"][interior] < vr["G12_voigt"][interior])
    assert np.allclose(mt["G12"], ht["G12"], rtol=1e-12)

    nu21_mt = mt["nu12"][idx_60] * (mt["E2"][idx_60] / mt["E1"][idx_60])
    assert 1.0 - mt["nu12"][idx_60] * nu21_mt > 0.0

    csv_path = results_dir / "micromechanics_vf_sweep.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow([
            "Vf", "E1_Voigt_GPa", "E1_MT_GPa", "E2_Reuss_GPa", "E2_HT_GPa", "E2_MT_GPa",
            "E2_Chamis_GPa", "E2_Voigt_GPa", "G12_Reuss_GPa", "G12_HT_GPa", "G12_MT_GPa",
            "G12_Chamis_GPa", "G12_Voigt_GPa", "nu12_Voigt", "nu12_MT", "G23_MT_GPa", "nu23_MT"
        ])
        for i in range(len(vf_grid)):
            writer.writerow([
                f"{vf_grid[i]:.4f}", f"{vr['E1_voigt'][i]:.4f}", f"{mt['E1'][i]:.4f}",
                f"{vr['E2_reuss'][i]:.4f}", f"{ht['E2'][i]:.4f}", f"{mt['E2'][i]:.4f}",
                f"{ch['E2'][i]:.4f}", f"{vr['E2_voigt'][i]:.4f}", f"{vr['G12_reuss'][i]:.4f}",
                f"{ht['G12'][i]:.4f}", f"{mt['G12'][i]:.4f}", f"{ch['G12'][i]:.4f}",
                f"{vr['G12_voigt'][i]:.4f}", f"{vr['nu12_voigt'][i]:.5f}",
                f"{mt['nu12'][i]:.5f}", f"{mt['G23'][i]:.4f}", f"{mt['nu23'][i]:.5f}"
            ])

    plt.rcParams.update({
        "font.size": 10, "axes.titlesize": 11, "axes.titleweight": "bold",
        "axes.labelsize": 10, "legend.fontsize": 8.5,
        "xtick.labelsize": 9, "ytick.labelsize": 9,
        "axes.grid": True, "grid.alpha": 0.3, "grid.linestyle": "--",
    })

    fig1, axes = plt.subplots(2, 2, figsize=(11.5, 8.2), dpi=300)

    ax = axes[0, 0]
    ax.plot(vf_grid, vr["E1_voigt"], color="#1f77b4", lw=2.0, label="Rule of Mixtures (Voigt)")
    ax.plot(vf_grid, mt["E1"], color="#2ca02c", ls="--", lw=1.8, label="Mori–Tanaka Exact")
    ax.scatter([vf_ref], [exp_ud["E1"]], color="#d62728", s=70, zorder=5,
               label=rf"Soden et al. (1998) UD ($V_f=0.60$: {exp_ud['E1']:.1f} GPa)")
    ax.set_xlabel(r"Fiber Volume Fraction, $V_f")
    ax.set_ylabel(r"Longitudinal Modulus, $E_1$ (GPa)")
    ax.set_title(r"(a) Longitudinal Stiffness $E_1(V_f)$")
    ax.legend(loc="upper left", framealpha=0.92)

    ax = axes[0, 1]
    ax.fill_between(vf_grid, vr["E2_reuss"], vr["E2_voigt"], color="#7f7f7f", alpha=0.12,
                    label="Voigt–Reuss Envelope")
    ax.plot(vf_grid, vr["E2_reuss"], color="#7f7f7f", ls=":", lw=1.4, label="Reuss Lower Bound")
    ax.plot(vf_grid, ht["E2"], color="#ff7f0e", ls="-.", lw=1.8, label=r"Halpin–Tsai ($\xi=2$)")
    ax.plot(vf_grid, mt["E2"], color="#2ca02c", lw=2.1, label="Mori–Tanaka")
    ax.plot(vf_grid, ch["E2"], color="#1f77b4", ls="--", lw=1.8, label="Chamis")
    ax.scatter([vf_ref], [exp_ud["E2"],], color="#d62728", s=70, zorder=5,
               label=rf"Soden et al. (1998) UD ({exp_ud['E2']:.1f} GPa)")
    ax.set_xlabel(r"Fiber Volume Fraction, $V_f")
    ax.set_ylabel(r"Transverse Modulus, $E_2$ (GPa)")
    ax.set_title(r"(b) Transverse Stiffness $E_2(V_f)$")
    ax.legend(loc="upper left", framealpha=0.92)

    ax = axes[1, 0]
    ax.fill_between(vf_grid, vr["G12_reuss"], vr["G12_voigt"], color="#7f7f7f", alpha=0.12,
                    label="Voigt–Reuss Envelope")
    ax.plot(vf_grid, vr["G12_reuss"], color="#7f7f7f", ls=":", lw=1.4, label="Reuss Lower Bound")
    ax.plot(vf_grid, mt["G12"], color="#2ca02c", lw=2.1, label=r"Mori–Tanaka / Halpin–Tsai ($\xi=1$)")
    ax.plot(vf_grid, ch["G12"], color="#1f77b4", ls="--", lw=1.8, label="Chamis")
    ax.scatter([vf_ref], [exp_ud["G12"]], color="#d62728", s=70, zorder=5,
               label=rf"Soden et al. (1998) UD ({exp_ud['G12']:.2f} GPa)")
    ax.set_xlabel(r"Fiber Volume Fraction, $V_f")
    ax.set_ylabel(r"In-Plane Shear Modulus, $G_{12}$ (GPa)")
    ax.set_title(r"(c) In-Plane Shear Stiffness $G_{12}(V_f)$")
    ax.legend(loc="upper left", framealpha=0.92)

    ax = axes[1, 1]
    ax.plot(vf_grid, vr["nu12_voigt"], color="#1f77b4", lw=2.0, label="Rule of Mixtures")
    ax.plot(vf_grid, mt["nu12"], color="#2ca02c", ls="--", lw=1.8, label="Mori–Tanaka Exact")
    ax.scatter([vf_ref], [exp_ud["nu12"]], color="#d62728", s=70, zorder=5,
               label=rf"Soden et al. (1998) UD ({exp_ud['nu12']:.2f})")
    ax.set_xlabel(r"Fiber Volume Fraction, $V_f")
    ax.set_ylabel(r"Major Poisson's Ratio, $\nu_{12}$ (-)")
    ax.set_title(r"(d) Major Poisson's Ratio $\nu_{12}(V_f)$")
    ax.legend(loc="upper right", framealpha=0.92)

    fig1.tight_layout()
    fig1_path = out_dir / "fig1_homogenization_vf_sweep.png"
    fig1.savefig(fig1_path)
    plt.close(fig1)

    fig2, (ax_e2, ax_g12) = plt.subplots(1, 2, figsize=(11.0, 4.5), dpi=300)

    models = ["Reuss\n(Lower)", "Halpin–Tsai", "Mori–Tanaka", "Chamis", "WWFE-I\nMeasured"]
    e2_vals = [vr["E2_reuss"][idx_60], ht["E2"][idx_60], mt["E2"][idx_60], ch["E2"][idx_60], exp_ud["E2"]]
    g12_vals = [vr["G12_reuss"][idx_60], ht["G12"][idx_60], mt["G12"][idx_60], ch["G12"][idx_60], exp_ud["G12"]]
    colors = ["#7f7f7f", "#ff7f0e", "#2ca02c", "#1f77b4", "#d62728"]

    for ax, vals, title, ylabel, ylim in [
        (ax_e2, e2_vals, r"(a) Transverse Modulus $E_2$ at $V_f = 0.60$", r"$E_2$ (GPa)", 13.0),
        (ax_g12, g12_vals, r"(b) In-Plane Shear Modulus $G_{12}$ at $V_f = 0.60$", r"$G_{12}$ (GPa)", 8.0),
    ]:
        bars = ax.bar(models, vals, color=colors, width=0.55)
        ax.axhline(vals[-1], color="#d62728", ls="--", lw=1.2, alpha=0.8)
        for b in bars:
            h = b.get_height()
            ax.annotate(f"{h:.2f}", xy=(b.get_x() + b.get_width() / 2, h),
                        xytext=(0, 3), textcoords="offset points",
                        ha="center", va="bottom", fontsize=8.8, fontweight="bold")
        ax.set_ylim(0, ylim)
        ax.set_ylabel(ylabel)
        ax.set_title(title)

    fig2.tight_layout()
    fig2_path = out_dir / "fig2_wwfe1_model_comparison.png"
    fig2.savefig(fig2_path)
    plt.close(fig2)

    print("=" * 78)
    print("PROJECT 3 — SCALE 1: MICROSCALE HOMOGENIZATION (AS4 / 3501-6, Vf = 0.60)")
    print("=" * 78)
    print(f"Fiber (AS4)    : Ef1 = {Ef1:.1f} GPa, Ef2 = {Ef2:.1f} GPa, Gf12 = {Gf12:.1f} GPa, nuf12 = {nuf12:.2f}")
    print(f"Matrix (3501-6): Em  = {Em:.2f} GPa, Gm  = {Gm:.4f} GPa, num = {num:.2f}")
    print("-" * 78)
    print(f"{'Model / Source':<24} | {'E1 (GPa)':>9} | {'E2 (GPa)':>9} | {'G12 (GPa)':>10} | {'nu12 (-)':>9}")
    print("-" * 78)
    rows_summary = [
        ("Voigt (Upper Bound)", vr["E1_voigt"][idx_60], vr["E2_voigt"][idx_60], vr["G12_voigt"][idx_60], vr["nu12_voigt"][idx_60]),
        ("Reuss (Lower Bound)", vr["E1_voigt"][idx_60], vr["E2_reuss"][idx_60], vr["G12_reuss"][idx_60], vr["nu12_voigt"][idx_60]),
        ("Halpin-Tsai", ht["E1"][idx_60], ht["E2"][idx_60], ht["G12"][idx_60], ht["nu12"][idx_60]),
        ("Mori-Tanaka Exact", mt["E1"][idx_60], mt["E2"][idx_60], mt["G12"][idx_60], mt["nu12"][idx_60]),
        ("Chamis Square-Array", ch["E1"][idx_60], ch["E2"][idx_60], ch["G12"][idx_60], ch["nu12"][idx_60]),
        ("Soden et al. (1998) Exp", exp_ud["E1"], exp_ud["E2"], exp_ud["G12"], exp_ud["nu12"]),
    ]
    for name, e1_v, e2_v, g12_v, nu_v in rows_summary:
        print(f"{name:<24} | {e1_v:9.2f} | {e2_v:9.2f} | {g12_v:10.2f} | {nu_v:9.4f}")
    print("-" * 78)
    print("ALL MICROSCALE THERMODYNAMIC & BOUNDING CHECKS PASSED.")
    print(f"Saved CSV sweep : {csv_path}")
    print(f"Saved Figure 1  : {fig1_path}")
    print(f"Saved Figure 2  : {fig2_path}")
    print("=" * 78)


if __name__ == "__main__":
    main()
