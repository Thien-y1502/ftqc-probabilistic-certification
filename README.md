# Limits and guarantees for logical quantum certification from syndrome data

[![Supplementary Information: PDF](https://img.shields.io/badge/Supplementary%20Information-PDF%20(18%20pp.)-0072B2.svg)](docs/Supplementary_Information.pdf)
[![Hardware Test: QuTech Tuna-17 (107,520 Shots)](https://img.shields.io/badge/Hardware%20Test-QuTech%20Tuna--17%20(107%2C520%20shots)-009E73.svg)](#superconducting-processor-tests-qutech-tuna-17)
[![License: MIT](https://img.shields.io/badge/License-MIT-333333.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/Python-3.10%2B-3776AB.svg)](requirements.txt)

**Maintainer:** Nguyen Minh Tuan (Department of Information Security, Faculty of Information Technology, Posts and Telecommunications Institute of Technology, Ho Chi Minh City, Viet Nam)

This companion repository hosts the **Supplementary Information** ([docs/Supplementary_Information.pdf](docs/Supplementary_Information.pdf)), complete plot-ready source CSV data for **Figures 4–8 and Tables 1–2**, high-resolution figure previews, an independent symbolic proof verifier, and a standalone pedagogical demonstrator accompanying the manuscript:

> **Limits and guarantees for logical quantum certification from syndrome data**

*(Note: This clean repository release supersedes the preliminary archive snapshot `f5a5f51` referenced inside `docs/Supplementary_Information.pdf`, aligning all figure labels and providing the complete Figure 4–8 and Table 1–2 source CSV tables directly under `data/source_data/`. See [docs/README.md](docs/README.md) for the exact correspondence and environment note including `ldpc 2.4.1`.)*

---

## Overview and Scientific Scope

Quantum error correction produces a syndrome record alongside each decoded logical outcome $m \in \{-1, +1\}$, yet certifying an interval for an ideal logical expectation $z = \mathrm{Tr}(\rho_L Z_L)$ requires connecting observed syndrome records to the underlying logical response:

- **Sign symmetry and excess second moment:** For odd-distance Calderbank–Shor–Steane (CSS) codes ($d_X = 2t + 1 \ge 3$) with even-weight $X$ stabilizers under independent single-axis noise $\mathcal{E}_{p,h}(\rho) = (1-p)\rho + pX\rho X - ih[X,\rho]$, syndrome probabilities $q_s(p,h)$ and target responses $u_s(p,h)$ are even in $h$, whereas the logical cross-term $v_s(p,h)$ coupling to $y = \mathrm{Tr}(\rho_L Y_L)$ is odd in $h$. Removing the cross-term across unknown logical states changes the low-noise excess second moment from $\Gamma_{\mathrm{P}} - 1 = \Theta(p^{t+1})$ (known Pauli noise) to $\Gamma_{\mathrm{g}} - 1 = K_{\mathcal{C}}(\kappa)\,p^t + O(p^{t+1})$, with stabilizer-degeneracy amplification on rotated surface codes (`+36.0%` at $d_X=3$, `+84.2%` at $d_X=5$) and an exact Steane $[[7,1,3]]$ collinearity singularity at $p^* = \sin^2(\pi/8)$.
- **Finite-sample certificate and abstention:** Using an independent syndrome-only calibration split to fix estimator weights $w_0$ and calibration envelope $b_{\mathrm{cal}}$, combined with an empirical-Bernstein radius $r_{\mathrm{EB}}$ and explicit physical mismatch bounds $b_{\mathrm{phys}} = 2W(\delta_{\mathrm{DEM}} + \Lambda_{\mathrm{leak}}^{\mathrm{eff}}) + 2|\sin\phi|$, yields the joint-soundness bound $\Pr\{\mathrm{CERTIFY}\text{ and }z \notin I\} \le \alpha_{\mathrm{cal}} + \alpha_{\mathrm{est}}$ (with abstention recorded separately from coverage of issued intervals).
- **Physical perturbations, sequential monitoring, and access limits:** Exact 243-dimensional five-qutrit calculations, sequential betting confidence sequences with a detector-drift e-process, Stim/PyMatching rotated surface-code tests (up to $d=7$, 97 active qubits), BP-OSD $[[18,2,3]]$ hypergraph-product qLDPC tests, and 15 IBM calibration-snapshot simulations (`FakeFez`, `FakeTorino`, `FakeSherbrooke`; all simulations, `hardware_executed = false`) separate exact guarantees from model-assisted empirical tests and identify when passive syndrome data cannot bound an unobserved commuting logical rotation $U_\phi = \exp(-i\phi X_L)$.

---

## Supplementary Information

All complete mathematical proofs, experimental configurations, statistical unit definitions, and parameter tables are hosted directly in this repository:

- **[docs/Supplementary_Information.pdf](docs/Supplementary_Information.pdf)** (18 pages):
  - **Supplementary Notes 1–5:** Full derivations of CSS coset symmetry, optimal weights and small-$p$ expansion ($K_{\mathrm{surf},3}, K_{\mathrm{surf},5}$ and the Steane singularity), finite-sample calibration and fixed-time certification, physical perturbation bounds and passive impossibility, and sequential betting supermartingales / detector e-process analysis.
  - **Supplementary Methods 1–8 & Supplementary Tables 1–5:** Complete experimental configurations, seeds, statistical units, 5-qubit IBM snapshot paths, `Tuna-17` preparation/acquisition/scout protocol, and reproducibility details.
- **[docs/README.md](docs/README.md):** Companion index mapping Supplementary Table 5 to the complete CSV files now supplied in `data/source_data/` and recording the installed `ldpc 2.4.1` package version.

---

## Superconducting Processor Tests (`QuTech Tuna-17`)

Shallow repetition-code encodings ($d_X = 3, 5$) were executed on two disjoint regions of the 17-qubit superconducting processor **QuTech `Tuna-17`** (`Quantum Inspire 2.0`; `107,520` total recorded shots comprising `86,016` shots across 26 selected certification conditions, `16,384` shots across four frame/logical-rotation control settings, and `5,120` independent full-chip scout shots; ten ordered batches `972279–972320`):

- **Cleaner region (`Sweet-Spot`, qubits `{2, 0, 4, 1, 8}`):** `16/16` selected conditions return model-assisted intervals containing the ideal expectation (`0` abstained, `0` uncovered).
- **Degraded region (`Off-Sweet-Spot`, qubits `{5, 3, 9, 6, 12}`):** `6/10` conditions return covered intervals (`5/5` at $d_X=3$, `1/5` at $d_X=5$), `4/10` abstain (`d_X=5`), and `0` return uncovered intervals — yielding **`22` covered intervals, `4` abstentions, and `0` uncovered intervals across all 26 tested conditions** under the scout-derived model-dependent allowance.
- **Frame and logical-rotation controls:** Separate frame settings on the cleaner region differ by `0.3068 ± 0.0266` ($d_X=3$, ratio `11.52`) and `0.0615 ± 0.0269` ($d_X=5$, ratio `2.28`); the logical-rotation control ($\phi = 0.12\,\mathrm{rad}$) shifts gauge-weighted expectations by `0.2677` ($d_X=3$) and `0.2118` ($d_X=5$) with small syndrome TV distances (`0.0334` and `0.0313`).
- **Cross-region change-point replay:** Joining `1,024` cleaner-region shots to `2,048` degraded-region shots triggers the detector e-process at shot `1,699` (delay `675` shots after the join), while all four within-region control streams remain below threshold.

---

## Visual Summary of Figures 1–8

| | |
|---|---|
| ![Figure 1: Hidden response and estimation cost](assets/figures/fig1_hidden_response_cost.png)<br>**Figure 1:** Coherent sign symmetry, cross-term constraint, and low-noise excess second-moment scaling. | ![Figure 2: From calibration records to a finite-sample certificate](assets/figures/fig2_calibration_certificate.png)<br>**Figure 2:** Independent syndrome-only calibration, convex weight proxy, perturbation allowance, and certify/abstain rule. |
| ![Figure 3: Limits of passive records and additional experimental access](assets/figures/fig3_passive_limits_access.png)<br>**Figure 3:** Passive logical-rotation counterexample, separately acquired frame test, and evidence-level boundaries. | ![Figure 4: Symmetry constraints across codes](assets/figures/fig4_symmetry_constraints.png)<br>**Figure 4:** Code-capacity scaling across CSS codes, surface-code degeneracy amplification (`+36.0%`, `+84.2%`), uniform-$h$ cost, and Steane singularity $p^* = \sin^2(\pi/8)$. |
| ![Figure 5: Finite-sample certificate design and component tests](assets/figures/fig5_finite_sample_ablation.png)<br>**Figure 5:** Finite-sample proxy trade-offs, complete 14-cell split-calibration checks (`R1–R8`, `S1–S6`), and 7-configuration component ablation. | ![Figure 6: Physical perturbations and sequential limits](assets/figures/fig6_perturbations_sequential.png)<br>**Figure 6:** Exact 5-qutrit leakage bounds, logical-rotation control, and 5-regime sequential confidence-sequence / drift-monitor comparison. |
| ![Figure 7: Circuit and error-model comparisons, and device-calibrated simulations](assets/figures/fig7_circuit_ibm_comparisons.png)<br>**Figure 7:** Stim surface ($d=3,5,7$) and HGP `[[18,2,3]]` qLDPC comparisons alongside 15 IBM calibration-snapshot simulations (`hardware_executed = false`). | ![Figure 8: Superconducting-processor tests and observed limitations](assets/figures/fig8_tuna17_hardware_tests.png)<br>**Figure 8:** QuTech `Tuna-17` 17-qubit scout, 26-condition outcomes (`22` covered, `4` abstained), coherent-sign gaps, frame test, logical-rotation control, and cross-region replay. |

---

## Quick Verification (< 15 Seconds, Lightweight Dependencies Only)

Install the lightweight dependencies (`numpy`, `scipy`, `sympy`, `mpmath`):

```bash
pip install -r requirements.txt
```

1. **Run the standalone symbolic & algebraic verifier** (checks exact rational $K_{\mathcal{C}}(\kappa)$ coefficients through surface `[[25,1,5]]`, exact Steane singularity $p^* = (2 - \sqrt{2})/4 = \sin^2(\pi/8)$ at 50-digit working precision, binomial identities, scaled-magnetization checks, and betting range bounds):

```bash
python verification/sympy_proof_audit.py
```

2. **Run the standalone pedagogical demonstrator** (illustrates repetition-code sign-flip symmetry, SLSQP variance-and-tail proxy weighting, a seeded detector e-process, and prints the structured `Tuna-17` summary from `data/results_summary.json`):

```bash
python examples/minimal_certifier_demo.py
```

---

## Repository Structure

```text
ftqc-probabilistic-certification/
├── README.md                                        # Overview, figure gallery, and verification guide
├── LICENSE                                          # MIT License
├── CITATION.cff                                     # Citation metadata
├── requirements.txt                                 # Lightweight dependencies (numpy, scipy, sympy, mpmath)
├── docs/
│   ├── Supplementary_Information.pdf                # Full Supplementary Information (Notes 1-5, Methods 1-8, Tables 1-5)
│   └── README.md                                    # Source-data mapping and environment version note (ldpc 2.4.1)
├── assets/figures/                                  # High-resolution PNG previews of Figures 1-8
├── data/
│   ├── results_summary.json                         # Structured summary of key metrics across numerical and hardware tests
│   └── source_data/                                 # Complete source CSV tables for Figures 4-8 and Tables 1-2
│       ├── table1_code_coefficients.csv
│       ├── table2_tuna17_summary.csv
│       ├── fig4_symmetry_constraints.csv
│       ├── fig5_finite_sample_ablation.csv
│       ├── fig6_perturbations_sequential.csv
│       ├── fig7_circuit_ibm_comparisons.csv
│       └── fig8_tuna17_hardware_tests.csv
├── verification/
│   └── sympy_proof_audit.py                         # Independent SymPy + mpmath algebraic verification suite
└── examples/
    └── minimal_certifier_demo.py                    # Standalone pedagogical demonstrator
```

---

## Data and Code Release Policy

This public companion repository supplies the complete **Supplementary Information**, complete **plot and table source CSV data** (`Figures 4–8` and `Tables 1–2`), the standalone symbolic verification suite, and the pedagogical core demonstrator for immediate inspection during peer review.

The complete production simulation engines (exact 5-qutrit density-matrix solver, Stim/PyMatching and BP-OSD circuit pipelines, 500-trajectory component harness, IBM calibration-snapshot benchmark, and publication figure-generation scripts) and the full raw ordered hardware shot archives (`QuTech Tuna-17`, `102,400` ordered shots across batches `972279–972320` plus `5,120` scout shots) are available to editors and peer reviewers upon reasonable request during peer review and will be deposited publicly in this repository upon publication.

---

## Citation

If you use these verification scripts, source data, or supplementary derivations, please cite using [CITATION.cff](CITATION.cff).
