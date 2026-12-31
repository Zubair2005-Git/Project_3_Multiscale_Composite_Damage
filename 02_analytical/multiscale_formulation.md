# Multiscale Formulation & Assumptions Ledger (AS4 / 3501-6 Carbon–Epoxy)

## 1. Modeling Assumptions Ledger
* **Constituent Symmetry:** AS4 carbon fibers are transversely isotropic ($E_{f1} = 225.0\,\text{GPa}$, $E_{f2} = 15.0\,\text{GPa}$, $G_{f12} = 15.0\,\text{GPa}$, $G_{f23} = 7.0\,\text{GPa}$, $\nu_{f12} = 0.20$, $\nu_{f23} = \frac{E_{f2}}{2G_{f23}} - 1 = 0.0714$); 3501-6 epoxy matrix is isotropic ($E_m = 4.20\,\text{GPa}$, $\nu_m = 0.34$, $G_m = 1.5672\,\text{GPa}$).
* **Microstructure & Interface:** Continuous aligned cylindrical fibers with perfect fiber–matrix displacement continuity during linear elastic homogenization across $V_f \in [0.0, 0.80]$ (nominal prepreg benchmark $V_f = 0.60$).
* **Thin-Plate Plane Stress (Meso/Macro Scales):** Out-of-plane stresses vanish ($\sigma_{33} = \tau_{13} = \tau_{23} = 0$) in Classical Laminate Theory (CLT) and 2D layered composite FEA verification.

## 2. Scale 1: Microscale Homogenization ($V_f \rightarrow E_1, E_2, G_{12}, \nu_{12}$)
* **Voigt–Reuss Bounds:** $E_{1,\text{Voigt}} = V_f E_{f1} + V_m E_m$, $E_{2,\text{Reuss}} = (V_f/E_{f2} + V_m/E_m)^{-1}$.
* **Halpin–Tsai:** $M/M_m = (1 + \xi\eta V_f)/(1 - \eta V_f)$ with $\xi_{E2} = 2.0$ and $\xi_{G12} = 1.0$.
* **Chamis Square-Array Model:** $E_2 = E_m / [1 - \sqrt{V_f}(1 - E_m/E_{f2})]$, $G_{12} = G_m / [1 - \sqrt{V_f}(1 - G_m/G_{f12})]$.
* **Mori–Tanaka–Hill Mean-Field Closure:** Evaluates Hill's plane-strain bulk modulus ($k^*$), axial–transverse coupling ($l^*$), axial modulus ($n^*$), transverse shear ($m^* = G_{23}^*$), and axial shear ($p^* = G_{12}^*$).

## 3. Scale 2 & Scale 3: Hashin Ply Initiation & CLT Progressive Damage
* Mode-separated Hashin (1980) indices ($F_{ft}, F_{fc}, F_{mt}, F_{mc}$) trigger selective stiffness degradation ($d_f, d_m, d_s$) in the reduced stiffness matrix $\mathbf{Q}_d^{(k)}$ of each lamina in a $[0/+45/-45/90]_s$ quasi-isotropic laminate.