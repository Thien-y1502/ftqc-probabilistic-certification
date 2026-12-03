"""Standalone Pedagogical Demonstrator for:
  "Limits and guarantees for logical quantum certification from syndrome data"

Runs in < 2 seconds using only NumPy and SciPy (zero external QEC/QPU SDKs).
Illustrates:
  1. CSS sign symmetry: identical syndrome probabilities under opposite coherent signs +h and -h
     with opposite logical cross-term biases on odd-distance repetition codes.
  2. Finite-sample weight design: convex variance-and-tail proxy minimization vs. minimum-second-moment
     weights for the Maurer-Pontil empirical-Bernstein radius (range factor 14*W/3).
  3. Detector-drift e-process: nonnegative supermartingale mixture detecting a mid-stream syndrome
     rate shift while controlling null false-alarm probability.
  4. Hardware test summary: prints structured QuTech Tuna-17 metrics from data/results_summary.json.
"""
from __future__ import annotations

import json
import math
from pathlib import Path
import numpy as np
from scipy.optimize import minimize


def rep_sector_arrays(d: int, p: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Exact syndrome sector probabilities q, target response u, and odd coherent vector v
    for an odd-distance d = 2t + 1 repetition code under independent single-axis noise."""
    t = (d - 1) // 2
    k = np.arange(t + 1)
    n_k = np.array([math.comb(d, int(j)) for j in k], dtype=float)
    a = ((1.0 - p) ** (d - k)) * (p ** k)
    b = ((1.0 - p) ** k) * (p ** (d - k))
    q = n_k * (a + b)
    u = n_k * (a - b)
    v = n_k * ((-1.0) ** (t + k))
    return q, u, v


def solve_proxy_weights(
    q: np.ndarray,
    u: np.ndarray,
    v: np.ndarray,
    n_eval: int,
    alpha_est: float = 0.025,
) -> tuple[np.ndarray, np.ndarray, float, float]:
    """Compare minimum-second-moment weights against variance-and-tail proxy weights."""
    A = float(np.sum(u * u / q))
    B = float(np.sum(u * v / q))
    C = float(np.sum(v * v / q))
    w_cr = (1.0 / (A - B * B / C)) * (u - (B / C) * v) / q

    log_term = math.log(4.0 / alpha_est)
    c_var = math.sqrt(2.0 * log_term / n_eval)
    c_tail = 14.0 * log_term / (3.0 * (n_eval - 1))

    def proxy(w: np.ndarray) -> float:
        return c_var * math.sqrt(max(float(np.dot(q, w * w)), 1e-18)) + c_tail * float(np.max(np.abs(w)))

    def obj(x: np.ndarray) -> float:
        w, W = x[:-1], x[-1]
        return c_var * math.sqrt(max(float(np.dot(q, w * w)), 1e-18)) + c_tail * W

    M_eq = np.vstack([u, v])
    constraints = [
        {"type": "eq", "fun": lambda x: float(np.dot(u, x[:-1]) - 1.0)},
        {"type": "eq", "fun": lambda x: float(np.dot(v, x[:-1]))},
        {"type": "ineq", "fun": lambda x: x[-1] - x[:-1]},
        {"type": "ineq", "fun": lambda x: x[-1] + x[:-1]},
    ]
    x0 = np.append(w_cr, float(np.max(np.abs(w_cr))))
    res = minimize(obj, x0, method="SLSQP", constraints=constraints, options={"ftol": 1e-12, "maxiter": 400})
    w_opt = res.x[:-1]
    resid = np.array([1.0 - float(np.dot(u, w_opt)), -float(np.dot(v, w_opt))])
    w_opt = w_opt + M_eq.T @ np.linalg.solve(M_eq @ M_eq.T, resid)
    return w_cr, w_opt, proxy(w_cr), proxy(w_opt)


def demo_sign_symmetry() -> None:
    print("=== 1. CSS Sign Symmetry & Coherent Cross-Term Cancellation ===")
    p = 0.20
    h = math.sqrt(p * (1.0 - p))
    for d in (3, 5):
        q, u, v = rep_sector_arrays(d, p)
        m_pos = 2.0 * (h ** d) * v
        m_neg = -m_pos
        w_pauli = (u / q) / float(np.sum(u * u / q))
        _, w_gauge, _, _ = solve_proxy_weights(q, u, v, n_eval=2000)
        print(
            f"  Repetition d={d}, p={p:.2f} (true z=0.000, syndrome TV=0.000):"
            f" Raw={np.sum(m_pos):+.4f}/{np.sum(m_neg):+.4f} |"
            f" Pauli={np.dot(w_pauli, m_pos):+.4f}/{np.dot(w_pauli, m_neg):+.4f} |"
            f" Constrained={np.dot(w_gauge, m_pos):+.4f}/{np.dot(w_gauge, m_neg):+.4f}"
        )


def demo_proxy_design() -> None:
    print("\n=== 2. Finite-Sample Variance-and-Tail Proxy vs. Second-Moment Optimum (Repetition d=5) ===")
    q, u, v = rep_sector_arrays(5, 0.15)
    w_cr, w_opt, r_cr, r_opt = solve_proxy_weights(q, u, v, n_eval=300, alpha_est=0.025)
    W_cr = float(np.max(np.abs(w_cr)))
    W_opt = float(np.max(np.abs(w_opt)))
    print(f"  N_eval=300, p=0.15 -> max |w|: {W_cr:.4f} (CR) -> {W_opt:.4f} (proxy-optimized)")
    print(f"  Empirical-Bernstein proxy J(w): {r_cr:.4f} (CR) -> {r_opt:.4f} (proxy-optimized)")
    print(f"  Constraint residuals: |u^T w - 1|={abs(float(np.dot(u, w_opt)) - 1.0):.1e}, |v^T w|={abs(float(np.dot(v, w_opt))):.1e}")


def demo_detector_eprocess() -> None:
    print("\n=== 3. Sequential Detector-Drift E-Process (Seeded Bernoulli Example) ===")
    rng = np.random.default_rng(20261203)
    q_upper = 0.25
    alpha_drift = 0.01
    thresh = math.log(1.0 / alpha_drift)
    q_alts = np.clip(q_upper + np.geomspace(0.015, 0.30, 10), q_upper + 1e-4, 0.98)
    eta_grid = np.minimum((q_alts - q_upper) / (q_upper * (1.0 - q_upper)), 0.90 / q_upper)
    log_prior = -math.log(len(eta_grid))

    stream = np.concatenate([rng.binomial(1, 0.22, size=500), rng.binomial(1, 0.36, size=1000)]).astype(float)
    factors = 1.0 + (stream[:, None] - q_upper) * eta_grid[None, :]
    assert np.all(factors > 0.0)
    cum_log = np.cumsum(np.log(factors), axis=0)
    m = np.max(cum_log, axis=1, keepdims=True)
    log_E = log_prior + m[:, 0] + np.log(np.sum(np.exp(cum_log - m), axis=1))

    hits = np.where(log_E >= thresh)[0]
    tau = int(hits[0]) + 1 if len(hits) > 0 else None
    print(f"  Threshold log(1/alpha_drift) = {thresh:.3f}; pre-shift max log E = {float(np.max(log_E[:500])):.3f}")
    print(f"  Shift at t_0 = 500 -> alarm at tau_D = {tau} (delay {None if tau is None else tau - 500} shots)")


def demo_tuna17_summary() -> None:
    print("\n=== 4. Superconducting-Processor Summary (QuTech Tuna-17, 107,520 Recorded Shots) ===")
    summary_path = Path(__file__).resolve().parents[1] / "data" / "results_summary.json"
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    t17 = summary["tuna17_hardware_tests"]
    print(f"  Backend: {t17['backend']} ({t17['num_qubits']} qubits), total_recorded_shots={t17['total_recorded_shots']:,}, hardware_executed={t17['hardware_executed']}")
    print(
        f"  Selected conditions (26 total): {t17['all_selected_conditions']['covered_intervals']} covered, "
        f"{t17['all_selected_conditions']['abstained']} abstained, "
        f"{t17['all_selected_conditions']['uncovered_intervals']} uncovered"
    )
    print(
        f"  Frame test (cleaner region): d=3 gap={t17['frame_test_cleaner']['d3_gap']:.4f} +/- {t17['frame_test_cleaner']['d3_se']:.4f} "
        f"(ratio {t17['frame_test_cleaner']['d3_ratio']:.2f}), "
        f"d=5 gap={t17['frame_test_cleaner']['d5_gap']:.4f} +/- {t17['frame_test_cleaner']['d5_se']:.4f} "
        f"(ratio {t17['frame_test_cleaner']['d5_ratio']:.2f})"
    )
    print(
        f"  Cross-region replay: alarm at shot {t17['cross_region_replay']['alarm_shot']} "
        f"(delay {t17['cross_region_replay']['delay_after_join']} shots after join at {t17['cross_region_replay']['join_position']})"
    )


if __name__ == "__main__":
    demo_sign_symmetry()
    demo_proxy_design()
    demo_detector_eprocess()
    demo_tuna17_summary()
