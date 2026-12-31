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
│   ├── 04_layup_trade_study.py                     # Stacking sequence stiffness & FPF design trade study
│   └── results/                                    # Exported CSV datasets
├── 04_ansys/
│   ├── QI_AS4_3501_6_PFA.wbpj                      # ANSYS Workbench 2026 R1 layered-shell project
│   └── ansys_wb_force_reaction.txt                 # Exported 175-substep uniaxial reaction force history
├── 05_verification_outputs/
│   ├── fig1_homogenization_vf_sweep.png            # Moduli vs. fiber volume fraction (Vf = 0 to 0.75)
│   ├── fig2_wwfe1_model_comparison.png             # Model comparison vs. Soden et al. (1998) at Vf = 0.60
│   ├── fig3_ply_failure_envelopes.png              # Hashin vs. Tsai-Wu biaxial failure surfaces
│   ├── fig4_laminate_progressive_failure.png       # Laminate stress-strain & ply load redistribution
│   ├── fig5_ansys_vs_python_pfa.png                # ANSYS Workbench 2026 R1 vs. Python CLT comparison
│   └── fig6_layup_design_trade_study.png           # Quasi-isotropic vs. cross-ply vs. axial-biased layups
├── 06_report/
│   └── Project_3_Technical_Report.md               # Complete engineering technical report
├── LICENSE                                         # MIT License
├── README.md
└── requirements.txt                                # Python package dependencies
```

---

## Key Verification Results (`[0/+45/-45/90]_s`, $H = 1.00\,\text{mm}$)

| Metric | Python Multiscale CLT | ANSYS Workbench 2026 R1 | Relative Difference |
| :--- | ---: | ---: | ---: |
| **Initial Laminate Modulus ($E_{x,0}$)** | 51.06 GPa | 51.06 GPa | 0.00% |
| **First-Ply Failure Strain ($90^\circ$ Matrix)** | 0.47% | 0.48% | 2.13% |
| **First-Ply Failure Stress ($90^\circ$ Matrix)** | 241.01 MPa | 245.10 MPa | 1.70% |
| **Off-Axis $\pm 45^\circ$ Matrix Strain** | 0.66% | 0.67% | 1.52% |
| **Off-Axis $\pm 45^\circ$ Matrix Stress** | 323.90 MPa | 327.19 MPa | 1.02% |
| **Ultimate $0^\circ$ Fiber Rupture Strain** | 1.55% | 1.54% | 0.65% |

---

## Verification Figures

| Microscale Homogenization (Scale 1) | Mesoscale Envelopes (Scale 2) |
| :---: | :---: |
| ![WWFE-I Comparison](05_verification_outputs/fig2_wwfe1_model_comparison.png) | ![Failure Envelopes](05_verification_outputs/fig3_ply_failure_envelopes.png) |

| Macroscale Laminate PFA (Scale 3) | ANSYS Workbench Cross-Verification |
| :---: | :---: |
| ![Laminate PFA](05_verification_outputs/fig4_laminate_progressive_failure.png) | ![ANSYS Verification](05_verification_outputs/fig5_ansys_vs_python_pfa.png) |

| Stacking Sequence Design Trade Study |
| :---: |
| ![Layup Design Trade Study](05_verification_outputs/fig6_layup_design_trade_study.png) |

---

## Reproduction

```bash
pip install -r requirements.txt
python 03_python/01_micromechanics_homogenization.py
python 03_python/02_ply_failure_and_laminate_pfa.py
python 03_python/03_ansys_vs_multiscale_verification.py
python 03_python/04_layup_trade_study.py
```