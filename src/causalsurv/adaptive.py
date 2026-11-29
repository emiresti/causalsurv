"""Bayesian Adaptive Clinical Trial & O'Brien-Fleming Group-Sequential Simulator.

Compares classical Fixed 1:1 RCT vs. Bayesian Thompson-Sampling Response-Adaptive
Randomization (RAR) with O'Brien-Fleming / Posterior Efficacy & Futility stopping rules.
"""

from __future__ import annotations

import math
import random
from dataclasses import dataclass
from typing import Dict, List

from .stats_math import beta_pdf, norm_cdf


@dataclass(frozen=True)
class InterimLook:
    look: int
    n_enrolled: int
    info_fraction: float
    z_stat: float
    obf_boundary: float
    posterior_prob_superior: float
    treat_allocation_frac: float


@dataclass(frozen=True)
class AdaptiveTrialReport:
    p_control: float
    p_treat: float
    max_n: int
    n_looks: int
    randomization_mode: str        # "bayesian_rar" | "fixed_1to1"
    n_simulations: int
    empirical_power_h1: float      # % declaring efficacy under H1 (p_treat vs p_control)
    empirical_alpha_h0: float      # % false positive under H0 (p_control vs p_control)
    mean_n_h1: float
    sample_size_saved_pct: float
    early_efficacy_pct: float
    early_futility_pct: float
    patients_on_superior_arm_pct: float
    patients_spared_inferior: float
    fixed_rct_patients_on_superior_pct: float
    sample_trajectory: List[InterimLook]
    posterior_grid_x: List[float]
    posterior_treat_pdf: List[float]
    posterior_ctrl_pdf: List[float]
    final_treat_rate: float
    final_ctrl_rate: float


def posterior_prob_treat_beats_ctrl(a_t: float, b_t: float, a_c: float, b_c: float, steps: int = 80) -> float:
    """Compute P(Beta(a_t, b_t) > Beta(a_c, b_c)) via exact Gauss/midpoint quadrature."""
    # Exact 1D numerical integration using cumulative density of Control Beta
    dx = 1.0 / steps
    cdf_c = 0.0
    prob = 0.0
    # Normalize pdf integrals cleanly
    c_pdfs = [beta_pdf((k + 0.5) * dx, a_c, b_c) for k in range(steps)]
    t_pdfs = [beta_pdf((k + 0.5) * dx, a_t, b_t) for k in range(steps)]
    sum_c = sum(c_pdfs) * dx or 1.0
    sum_t = sum(t_pdfs) * dx or 1.0
    for k in range(steps):
        p_c = (c_pdfs[k] * dx) / sum_c
        p_t = (t_pdfs[k] * dx) / sum_t
        prob += p_t * (cdf_c + 0.5 * p_c)
        cdf_c += p_c
    return max(0.0, min(1.0, prob))


def _obf_boundary(info_fraction: float, z_alpha: float = 2.02) -> float:
    """O'Brien-Fleming group-sequential efficacy Z-boundary at information fraction t ∈ (0, 1]."""
    return round(z_alpha / math.sqrt(max(0.15, info_fraction)), 3)


def _two_prop_z(s_t: int, n_t: int, s_c: int, n_c: int) -> float:
    if n_t < 2 or n_c < 2:
        return 0.0
    p_t = s_t / n_t
    p_c = s_c / n_c
    p_pool = (s_t + s_c) / (n_t + n_c)
    se = math.sqrt(max(1e-9, p_pool * (1.0 - p_pool) * (1.0 / n_t + 1.0 / n_c)))
    return (p_t - p_c) / se


def _simulate_single_trial(
    rng: random.Random,
    p_ctrl: float,
    p_treat: float,
    max_n: int,
    n_looks: int,
    mode: str,
    efficacy_prob: float,
    futility_prob: float,
    record_trajectory: bool = False,
) -> Dict[str, object]:
    """Simulate one group-sequential Bayesian adaptive or fixed 1:1 trial."""
    batch = max(10, max_n // n_looks)
    n_t = n_c = s_t = s_c = 0
    decision = "max_n_null"
    traj: List[InterimLook] = []

    for look in range(1, n_looks + 1):
        # Compute allocation probability for this cohort block
        if mode == "bayesian_rar" and look > 1:
            # Thompson-inspired allocation clipped to [0.22, 0.78] to preserve estimation power
            post_p = posterior_prob_treat_beats_ctrl(1.0 + s_t, 1.0 + (n_t - s_t), 1.0 + s_c, 1.0 + (n_c - s_c), steps=40)
            p_alloc = max(0.22, min(0.78, (post_p ** 0.75) / ((post_p ** 0.75) + ((1.0 - post_p) ** 0.75))))
        else:
            p_alloc = 0.50

        enrolled_now = min(batch, max_n - (n_t + n_c))
        for _ in range(enrolled_now):
            if rng.random() < p_alloc:
                n_t += 1
                if rng.random() < p_treat:
                    s_t += 1
            else:
                n_c += 1
                if rng.random() < p_ctrl:
                    s_c += 1

        tot = n_t + n_c
        info = tot / max_n
        z = _two_prop_z(s_t, n_t, s_c, n_c)
        obf = _obf_boundary(info)
        # Fast normal approximation inside Monte Carlo loop; exact quadrature for recorded trajectory
        if record_trajectory:
            post_sup = posterior_prob_treat_beats_ctrl(1.0 + s_t, 1.0 + (n_t - s_t), 1.0 + s_c, 1.0 + (n_c - s_c), steps=60)
        else:
            post_sup = norm_cdf(z)

        if record_trajectory:
            traj.append(
                InterimLook(
                    look=look,
                    n_enrolled=tot,
                    info_fraction=round(info, 2),
                    z_stat=round(z, 3),
                    obf_boundary=obf,
                    posterior_prob_superior=round(post_sup, 4),
                    treat_allocation_frac=round(n_t / max(1, tot), 3),
                )
            )

        if z >= obf and post_sup >= efficacy_prob:
            decision = "early_efficacy" if look < n_looks else "final_efficacy"
            break
        if look < n_looks and info >= 0.35 and post_sup <= futility_prob:
            decision = "early_futility"
            break

    return {
        "decision": decision,
        "n_total": n_t + n_c,
        "n_t": n_t,
        "n_c": n_c,
        "s_t": s_t,
        "s_c": s_c,
        "trajectory": traj,
    }


def run_adaptive_trial_simulation(
    p_control: float = 0.32,
    p_treat: float = 0.52,
    max_n: int = 240,
    n_looks: int = 5,
    mode: str = "bayesian_rar",
    efficacy_prob: float = 0.96,
    futility_prob: float = 0.12,
    n_simulations: int = 250,
    seed: int = 42,
) -> AdaptiveTrialReport:
    """Run Monte Carlo operating characteristics under H1 (true effect) & H0 (null) + sample trial."""
    p_c = max(0.05, min(0.95, float(p_control)))
    p_t = max(0.05, min(0.95, float(p_treat)))
    max_n = max(40, min(1200, int(max_n)))
    n_looks = max(2, min(10, int(n_looks)))
    n_sims = max(50, min(600, int(n_simulations)))

    rng = random.Random(seed)
    h1_eff = h1_early_eff = h1_fut = 0
    total_n_h1 = 0
    total_sup_h1 = 0

    for _ in range(n_sims):
        out = _simulate_single_trial(rng, p_c, p_t, max_n, n_looks, mode, efficacy_prob, futility_prob)
        dec = str(out["decision"])
        if dec in ("early_efficacy", "final_efficacy"):
            h1_eff += 1
        if dec == "early_efficacy":
            h1_early_eff += 1
        elif dec == "early_futility":
            h1_fut += 1
        total_n_h1 += int(out["n_total"])
        total_sup_h1 += int(out["n_t"]) if p_t >= p_c else int(out["n_c"])

    # Empirical Type-I Error under exact Null Hypothesis (p_treat == p_control)
    h0_fp = 0
    for _ in range(n_sims):
        out0 = _simulate_single_trial(rng, p_c, p_c, max_n, n_looks, mode, efficacy_prob, futility_prob)
        if str(out0["decision"]) in ("early_efficacy", "final_efficacy"):
            h0_fp += 1

    # Generate one clean illustrative trial trajectory with exact Beta posterior curves
    sample = _simulate_single_trial(
        random.Random(seed + 99), p_c, p_t, max_n, n_looks, mode, efficacy_prob, futility_prob, record_trajectory=True
    )
    a_t = 1.0 + int(sample["s_t"])
    b_t = 1.0 + (int(sample["n_t"]) - int(sample["s_t"]))
    a_c = 1.0 + int(sample["s_c"])
    b_c = 1.0 + (int(sample["n_c"]) - int(sample["s_c"]))

    grid_x = [round(k / 80.0, 4) for k in range(1, 80)]
    pdf_t = [round(beta_pdf(x, a_t, b_t), 4) for x in grid_x]
    pdf_c = [round(beta_pdf(x, a_c, b_c), 4) for x in grid_x]

    mean_n = total_n_h1 / n_sims
    saved_pct = max(0.0, (1.0 - mean_n / max_n) * 100.0)
    sup_pct = (total_sup_h1 / max(1, total_n_h1)) * 100.0
    # Patients spared receiving the inferior arm compared to a fixed max_n 1:1 trial
    fixed_inferior = 0.5 * max_n
    actual_inferior = (total_n_h1 - total_sup_h1) / n_sims
    spared = max(0.0, fixed_inferior - actual_inferior)

    return AdaptiveTrialReport(
        p_control=p_c,
        p_treat=p_t,
        max_n=max_n,
        n_looks=n_looks,
        randomization_mode=mode,
        n_simulations=n_sims,
        empirical_power_h1=round((h1_eff / n_sims) * 100.0, 1),
        empirical_alpha_h0=round((h0_fp / n_sims) * 100.0, 1),
        mean_n_h1=round(mean_n, 1),
        sample_size_saved_pct=round(saved_pct, 1),
        early_efficacy_pct=round((h1_early_eff / n_sims) * 100.0, 1),
        early_futility_pct=round((h1_fut / n_sims) * 100.0, 1),
        patients_on_superior_arm_pct=round(sup_pct, 1),
        patients_spared_inferior=round(spared, 1),
        fixed_rct_patients_on_superior_pct=50.0,
        sample_trajectory=sample["trajectory"],  # type: ignore[arg-type]
        posterior_grid_x=grid_x,
        posterior_treat_pdf=pdf_t,
        posterior_ctrl_pdf=pdf_c,
        final_treat_rate=round(int(sample["s_t"]) / max(1, int(sample["n_t"])), 3),
        final_ctrl_rate=round(int(sample["s_c"]) / max(1, int(sample["n_c"])), 3),
    )
