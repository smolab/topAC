# topAC: Conserved Phase-Field Augmented Lagrangian Topology Optimization

[![Paper](https://img.shields.io/badge/Paper-Engineering%20with%20Computers%20(Under%20Review)-007ec6.svg)](https://link.springer.com/)
[![License: AGPL v3](https://img.shields.io/badge/License-AGPL_v3-blue.svg)](LICENSE)
[![MATLAB Compatibility](https://img.shields.io/badge/MATLAB-R2020a+-orange.svg)]()

**topAC** is a standalone, compact MATLAB implementation of the conserved phase-field topology optimization framework using the **Allen--Cahn Augmented Lagrangian Method (AC-ALM)**.

This software package accompanies the paper:
> **Run Du, Xuan Xiao, Wenming Cheng, Zeqiang Zhang.**  
> *Allen--Cahn Residual-Constrained Topology Optimization via an Augmented Lagrangian Method.*  
> **Engineering with Computers**, 2026.

---

## 🌟 Key Highlights

- **Intrinsic Diffuse-Interface Regularization**: Operates without requiring external density or sensitivity filters ($r_{\min} \leqslant \frac{\sqrt{2}}{2}\Delta x$). Across resolved meshes, the core transition width is regulated by the Allen--Cahn parameters:
  $$\xi_{0.1 \to 0.9} = \sqrt{2}\ln 9\,\ell_{\text{AC}} \approx 3.11\frac{\epsilon}{\sqrt{\beta}}$$
- **Volume-Compatible Conserved Residual**: Closed-form chemical potential projection eliminates the constant residual mode ($\mathbf{1}^\top\mathbf{h} \equiv 0$), ensuring algebraic compatibility with external volume targets.
- **Matrix-Free Sensitivity without Additional Adjoint PDEs**: The residual Jacobian has a symmetric-plus-rank-one structure; its transpose action $\mathbf{H}^\top\mathbf{z}$ is evaluated matrix-free via Gauss quadrature with **zero additional adjoint PDE solves**.
- **Mass-Weighted ALM + MMA**: Solved via an inexact continuation mass-weighted Augmented Lagrangian Method coupled with adaptive MMA, converging within 240--370 iterations across all 32 rectangular benchmark configurations.
- **Full Reproducibility**: Reproduces all 32 rectangular benchmark cases (MBB and cantilever beams) in Table 9 of the accompanying paper to $< 0.001\%$ compliance tolerance with zero iteration count deviation.

---

## 📁 Repository Structure

```text
topAC/
├── README.md                      # This documentation
├── LICENSE                        # GNU Affero General Public License v3 (AGPLv3)
├── PATENT.md                      # Patent and intellectual property notice
├── CITATION.cff                   # Machine-readable citation metadata
├── topAC.m                        # [Main Solver] Standalone 2D solver for the AC-ALM framework
├── mma/                           # Bundled Method of Moving Asymptotes solver
│   ├── mmasub_adaptive.m          # Adaptive MMA subproblem solver (Svanberg GPLv3)
│   ├── subsolv.m                  # Primal-dual interior point solver (Svanberg GPLv3)
│   └── COPYING                    # GNU GPL v3 license
└── examples/                      # Runnable example scripts
    ├── run_mbb_beam.m             # MBB beam benchmark (rmin=0.1 vs rmin=2.0)
    ├── run_cantilever.m          # Mid-load cantilever beam benchmark
    └── run_table9_benchmark.m     # Automated verification against Paper Table 9
```

---

## 🚀 Quick Start in MATLAB

### 1. Minimal Working Example (MBB Beam)
Run directly from the repository folder in MATLAB:
```matlab
% topAC(nelx, nely, volfrac, penal, rmin, length_scale, ac_mode, problem_type)
[c, iters] = topAC(120, 80, 0.30, 3.0, 0.1, 1.0, 'standard', 'MBB');
```
*Result: Final Compliance $\mathcal{J} = 80.747$, converged in 363 iterations.*

### 2. Cantilever Beam Example
```matlab
% Mid-load cantilever beam with domain length Lx = 120
[c, iters] = topAC(180, 120, 0.30, 3.0, 2.0, 120/180, 'standard', 'cantilever');
```
*Result: Final Compliance $\mathcal{J} = 64.806$, converged in 265 iterations.*

---

## 🔬 Mathematical Formulation

The optimization problem minimizes structural compliance subject to the discrete conserved Allen--Cahn residual constraint (enforced to a finite dimensionless tolerance $\|\mathbf{h}\|_\ast \leqslant \delta$) and a global volume limit:

$$\begin{aligned}
\min_{\boldsymbol{\phi}} \quad & \mathcal{J}(\boldsymbol{\phi}) = \mathbf{F}^\top \mathbf{U}(\boldsymbol{\phi}) \\
\text{s.t.} \quad & \mathbf{h}(\boldsymbol{\phi}) = \mathbf{r}_W(\boldsymbol{\phi}) + \epsilon^2 \mathbf{K}_{\text{lap}}\boldsymbol{\phi} - \mu(\boldsymbol{\phi})\,\mathbf{m} = \mathbf{0} \\
& G_{\text{v}}(\boldsymbol{\phi}) = \mathbf{v}^\top \boldsymbol{\phi} - V \leqslant 0 \\
& 0 \leqslant \phi_i \leqslant 1, \quad i = 1, \dots, N
\end{aligned}$$

where:
- $\mathbf{K}_{\text{lap}}$ is the Q4 finite-element Laplacian stiffness matrix with $(\mathbf{K}_{\text{lap}})_{ij} = \int_\Omega \nabla S_i \cdot \nabla S_j\,\text{d}\Omega$, and $\mathbf{m}$ is the lumped mass vector with $m_i = \int_\Omega S_i\,\text{d}\Omega$ ($\mathbf{M} = \operatorname{diag}(\mathbf{m})$).
- $r_{W,i}(\boldsymbol{\phi}) = \int_\Omega W'(\phi_h) S_i\,\text{d}\Omega$ is the reaction vector for the double-well derivative $W'(\phi) = \beta(4\phi^3 - 6\phi^2 + 2\phi)$.
- $\mu(\boldsymbol{\phi}) = \frac{1}{|\Omega|}\int_\Omega W'(\phi_h)\,\text{d}\Omega = \frac{\mathbf{1}^\top \mathbf{r}_W(\boldsymbol{\phi})}{|\Omega|}$ is the closed-form chemical potential enforcing zero-mean compatibility ($\mathbf{1}^\top \mathbf{h} \equiv 0$).
- The residual constraint is enforced via the **mass-weighted augmented Lagrangian functional**:
  $$\mathcal{L}_{\text{A}}(\boldsymbol{\phi}; \boldsymbol{\lambda}_{\text{h}}) = \mathcal{J}(\boldsymbol{\phi}) + w_{\text{h}}\left(\boldsymbol{\lambda}_{\text{h}}^\top \mathbf{h}(\boldsymbol{\phi}) + \frac{\rho_{\text{h}}}{2}\mathbf{h}(\boldsymbol{\phi})^\top \mathbf{M}^{-1}\mathbf{h}(\boldsymbol{\phi})\right)$$

---

## 📊 Benchmark Verification (Table 9 in Paper)

All 32 test cases from the paper have been verified using this codebase with exact agreement:

| Problem | Mesh | $V$ | $r_{\min}$ | Paper $\mathcal{J}$ | topAC $\mathcal{J}$ | Paper Iter | Run Iter | Status |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **MBB** | $120\times 80$ | 0.30 | 0.1 | 80.747 | 80.7475 | 363 | 363 | **EXACT** |
| **MBB** | $180\times 120$ | 0.30 | 0.1 | 80.644 | 80.6438 | 305 | 305 | **EXACT** |
| **MBB** | $240\times 160$ | 0.30 | 0.1 | 81.462 | 81.4621 | 323 | 323 | **EXACT** |
| **MBB** | $300\times 200$ | 0.30 | 0.1 | 82.650 | 82.6498 | 321 | 321 | **EXACT** |
| **MBB** | $120\times 80$ | 0.30 | 2.0 | 81.612 | 81.6119 | 335 | 335 | **EXACT** |
| **MBB** | $180\times 120$ | 0.30 | 2.0 | 82.261 | 82.2609 | 327 | 327 | **EXACT** |
| **Cantilever** | $120\times 80$ | 0.30 | 0.1 | 63.752 | 63.7523 | 297 | 297 | **EXACT** |
| **Cantilever** | $180\times 120$ | 0.30 | 0.1 | 62.363 | 62.3630 | 276 | 276 | **EXACT** |
| **Cantilever** | $120\times 80$ | 0.30 | 2.0 | 65.432 | 65.4318 | 294 | 294 | **EXACT** |
| **Cantilever** | $180\times 120$ | 0.30 | 2.0 | 64.806 | 64.8059 | 265 | 265 | **EXACT** |

To run the verification suite yourself:
```matlab
run('examples/run_table9_benchmark.m')
```

---

## 📖 How to Cite

If you use **topAC** in your research, educational courses, or commercial projects, please cite:

```bibtex
@article{Du2026topAC,
  title={Allen--Cahn Residual-Constrained Topology Optimization via an Augmented Lagrangian Method},
  author={Du, Run and Xiao, Xuan and Cheng, Wenming and Zhang, Zeqiang},
  journal={Engineering with Computers},
  year={2026}
}
```

---

## 📜 License and Attribution

- **Open Source / Academic License**: The core solver `topAC.m` and example scripts are released under the [GNU Affero General Public License v3](LICENSE) (AGPLv3).
- **Bundled MMA Routines**: The Method of Moving Asymptotes (MMA) routines in `mma/` (`subsolv.m` and `mmasub_adaptive.m`) are authored by Prof. Krister Svanberg (KTH) and distributed under the [GNU General Public License v3](mma/COPYING).
- **Patent Protection & Commercial Licensing (商业专有授权)**: The underlying AC-ALM methodology and numerical formulations are protected under Chinese Patent Application **CN202611186972.3**. Commercial software vendors, CAE developers, and industrial entities wishing to integrate `topAC` into closed-source or proprietary software must obtain a separate commercial patent and software license from Southwest Jiaotong University. See [PATENT.md](PATENT.md) for details.
