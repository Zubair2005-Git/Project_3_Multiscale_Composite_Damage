# Multiscale Modelling of Damage Development in Fibre-Reinforced Composites (AS4 / 3501-6)

A three-scale computational mechanics framework connecting **constituent micromechanics** (Scale 1), **mesoscale ply failure envelopes** (Scale 2), and **macroscale Classical Laminate Theory (CLT) progressive damage** (Scale 3) for an 8-ply quasi-isotropic **$[0/+45/-45/90]_s$ AS4 / 3501-6** carbon–epoxy laminate, benchmarked against Soden et al. (1998) WWFE-I experimental data and cross-verified in **ANSYS Workbench 2026 R1**.

---

## Repository Structure

```text
Project_3_Multiscale_Composite_Damage/
├── 01_literature/
│   └── references.bib                              # BibTeX references (Soden, Hashin, Tsai-Wu, Mori-Tanaka)
├── 02_analytical/
│   └── multiscale_formulation.md                   # Complete analytical equations across Scales 1–3
├── 03_python/
│   ├── 01_micromechanics_homogenization.py         # Voigt, Reuss, Halpin-Tsai, Mori-Tanaka & Chamis models
│   ├── 02_ply_failure_and_laminate_pfa.py          # Hashin/Tsai-Wu envelopes & [0/+45/-45/90]_s CLT PFA
│   ├── 03_ansys_vs_multiscale_verification.py      # Python CLT vs. ANSYS Workbench 2026 R1 verification
│   └── results/                                    # Exported CSV datasets
├── 04_ansys/
│   ├── QI_AS4_3501_6_PFA.wbpj                      # ANSYS Workbench 2026 R1 layered-shell project
│   └── ansys_wb_force_reaction.txt                 # Exported 175-substep uniaxial reaction force history
├── 05_verification_outputs/
│   ├── fig1_homogenization_vf_sweep.png            # Moduli vs. fiber volume fraction (Vf = 0 to 0.75)
│   ├── fig2_wwfe1_model_comparison.png             # Model comparison vs. Soden et al. (1998) at Vf = 0.60
│   ├── fig3_ply_failure_envelopes.png              # Hashin vs. Tsai-Wu biaxial failure surfaces
│   ├── fig4_laminate_progressive_failure.png       # Laminate stress-strain & ply load redistribution
│   └── fig5_ansys_vs_python_pfa.png                # ANSYS Workbench 2026 R1 vs. Python CLT comparison
├── 06_report/
│   └── Project_3_Technical_Report.md               # Complete engineering technical report
└── README.md