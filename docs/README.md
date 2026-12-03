# Supplementary Information & Source-Data Index

This folder hosts the complete Supplementary Information accompanying:

> **Limits and guarantees for logical quantum certification from syndrome data**

## Files

- [`Supplementary_Information.pdf`](Supplementary_Information.pdf) (18 pages):
  - **Supplementary Notes 1–5:** Complete mathematical proofs for CSS parity-sign symmetry, optimal constrained scores and $O(p^t)$ excess second-moment scaling (including $K_{\mathrm{surf},3}$, $K_{\mathrm{surf},5}$ and the exact Steane singularity at $p^* = \sin^2(\pi/8)$), finite-sample calibration and fixed-time joint soundness, physical perturbation bounds and passive impossibility, and sequential betting supermartingales / detector e-process monitoring.
  - **Supplementary Methods 1–8 & Supplementary Tables 1–5:** Complete experimental configurations, random seeds, statistical unit definitions, IBM snapshot chain mappings, QuTech `Tuna-17` circuit/scout details, and computational environment documentation.

## Synchronization Notes Relative to `Supplementary_Information.pdf`

1. **Superseding Preliminary Snapshot `f5a5f51`:** Pages 16–17 of `Supplementary_Information.pdf` reference an earlier preliminary repository snapshot (`f5a5f51`) that used older repository-internal figure filenames (`fig2..fig7`) and omitted selected auxiliary series noted in Supplementary Table 5. This clean repository release supersedes `f5a5f51` with figure numbering aligned 1-to-1 to the manuscript (`Figures 1–8` and `Tables 1–2`) and provides **all previously omitted figure/table series** directly in `../data/source_data/`:
   - `../data/source_data/table1_code_coefficients.csv` — Complete Table 1 coefficients plus dense $\kappa \in [0, 1]$ analytic curves for Figure 4b.
   - `../data/source_data/table2_tuna17_summary.csv` — Complete Table 2 hardware condition and shot accounting (`107,520` total shots).
   - `../data/source_data/fig4_symmetry_constraints.csv` — Complete Figure 4a, 4b, 4c, and **4d** (maximum score weight series $\|w\|_\infty$ on both sides of the Steane singularity).
   - `../data/source_data/fig5_finite_sample_ablation.csv` — Complete Figure 5a, 5b, **all 14 calibration cells (`R1–R8`, `S1–S6`) across all 6 rows (including `Raw` and `certify rate`) with full parameter keys** for Figure 5c, and all 7 component-ablation configurations with 95% Clopper–Pearson intervals for Figure 5d,e.
   - `../data/source_data/fig6_perturbations_sequential.csv` — Complete Figure 6a exact 5-qutrit leakage series, **Figure 6b** logical-rotation bias and syndrome KL divergence series, and Figure 6c,d sequential regimes, delays, and stationary false-alarm counts.
   - `../data/source_data/fig7_circuit_ibm_comparisons.csv` — Complete **all 15** surface-code and HGP qLDPC settings (including `S3 equator`) across all 5 methods for Figure 7a,b, and **all 15** IBM calibration-snapshot configurations (including the `FakeTorino` tail chain certify rate `0.000` and uncapped mean radius `0.6875`) for Figure 7c,d.
   - `../data/source_data/fig8_tuna17_hardware_tests.csv` — Complete Figure 8a 17-qubit scout, Figure 8b all 26 condition counts, **all distances and regions (`d=3, 5`, cleaner and degraded)** for Figure 8c–e, and **all 5 replay streams (including both zero-injection within-region controls)** for Figure 8f.
2. **Exact Package Version Clarification (Supplementary Methods 8):** The installed qLDPC BP-OSD package recorded in the computation environment is **`ldpc 2.4.1`** (`BpOsdDecoder`), alongside `NumPy 2.2.6`, `SciPy 1.18.1`, `SymPy 1.14.0`, `mpmath 1.3.0`, `Stim 1.16.0`, `PyMatching 2.4.0`, `Qiskit 2.5.2`, `Qiskit IBM Runtime 0.50.0`, and (in the isolated hardware acquisition environment) `Quantum Inspire 4.2.0`, `Qiskit Quantum Inspire 0.18.2`, and `Qiskit 2.1.2`. All listed versions are the exact installed package releases used for the calculations and hardware runs.
3. **Raw Shot Archives & Production Engines:** The full 102,400 ordered `Tuna-17` raw shot logs and full production simulation/figure-generation scripts remain available to editors and peer reviewers upon request during peer review and will be deposited in this repository upon publication.
