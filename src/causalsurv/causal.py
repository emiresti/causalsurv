"""Counterfactual Causal Inference Engine for Observational Survival Studies.

Implements:
  - Logistic Regression Propensity Score model e(X) = P(T=1 | X) via exact Newton-Raphson IRLS
  - Stabilized Inverse Probability of Treatment Weighting (IPTW) with overlap trimming & Kish ESS
  - Covariate Balance Love Plot (Standardized Mean Differences BEFORE vs AFTER weighting)
  - Marginal Structural Survival Model (IPTW-Weighted Kaplan-Meier, Log-Rank & Cox Hazard Ratio)
  - Automatic Simpson's Paradox / Confounding-by-Indication Reversal Detector
  - VanderWeele & Ding (Annals of Internal Medicine 2017) E-Value for Unmeasured Confounding
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Dict, List, Tuple

from .datasets import PatientRecord
from .stats_math import sigmoid, solve_linear_system, weighted_mean_var
from .survival import KMCurve, LogRankResult, fit_cox_ph, fit_kaplan_meier, log_rank_test


@dataclass(frozen=True)
class CovariateBalance:
    covariate: str
    smd_unweighted: float     # absolute Standardized Mean Difference before IPTW
    smd_weighted: float       # absolute Standardized Mean Difference after IPTW (< 0.10 = balanced!)
    mean_treat_raw: float
    mean_ctrl_raw: float
    mean_treat_iptw: float
    mean_ctrl_iptw: float


@dataclass(frozen=True)
class PropensityBin:
    bin_center: float
    treat_density: float
    control_density: float


@dataclass(frozen=True)
class CausalAuditReport:
    dataset_name: str
    naive_hr: float
    naive_ci: Tuple[float, float]
    naive_p: float
    iptw_hr: float
    iptw_ci: Tuple[float, float]
    iptw_p: float
    simpson_paradox_detected: bool
    confounding_bias_pct: float
    e_value_point: float
    e_value_ci: float
    effective_sample_size_treat: float
    effective_sample_size_ctrl: float
    max_smd_before: float
    max_smd_after: float
    balance_achieved: bool
    covariate_balance: List[CovariateBalance]
    propensity_overlap: List[PropensityBin]
    km_treat_iptw: KMCurve
    km_control_iptw: KMCurve
    log_rank_iptw: LogRankResult


def vanderweele_e_value(hr: float, ci_lower: float, ci_upper: float) -> Tuple[float, float]:
    """Exact VanderWeele & Ding (2017) E-Value for unmeasured confounding sensitivity.

    For a protective Hazard Ratio (HR < 1), transforms to RR* = 1/HR >= 1.
    Returns (e_value_point, e_value_ci_bound). If the 95% CI crosses 1.0, e_value_ci = 1.0.
    """
    if hr <= 0.0:
        return 1.0, 1.0

    def _ev(rr: float) -> float:
        if rr <= 1.0:
            return 1.0
        return round(rr + math.sqrt(rr * (rr - 1.0)), 2)

    if hr >= 1.0:
        e_pt = _ev(hr)
        e_ci = 1.0 if ci_lower <= 1.0 else _ev(ci_lower)
    else:
        e_pt = _ev(1.0 / hr)
        e_ci = 1.0 if ci_upper >= 1.0 else _ev(1.0 / ci_upper)
    return e_pt, e_ci


def _fit_propensity_logistic(records: List[PatientRecord], ridge: float = 1e-2) -> List[float]:
    """Fit Logistic Regression Propensity Score e(X) = P(T=1 | X) via exact Newton-Raphson IRLS."""
    X = [
        [1.0, (r.age - 60.0) / 10.0, float(r.stage_high), float(r.biomarker) / 3.0, float(r.comorbidity)]
        for r in records
    ]
    y = [float(r.treatment) for r in records]
    n = len(records)
    p = 5
    beta = [0.0] * p

    for _ in range(25):
        grad = [0.0] * p
        hess = [[0.0] * p for _ in range(p)]
        for i in range(n):
            xi = X[i]
            eta = sum(beta[k] * xi[k] for k in range(p))
            prob = sigmoid(eta)
            err = y[i] - prob
            w = max(1e-6, prob * (1.0 - prob))
            for a in range(p):
                grad[a] += err * xi[a]
                for b in range(a, p):
                    hess[a][b] += w * xi[a] * xi[b]

        for a in range(p):
            reg = ridge if a > 0 else 1e-5
            hess[a][a] += reg
            grad[a] -= reg * beta[a]
            for b in range(a + 1, p):
                hess[b][a] = hess[a][b]

        step = solve_linear_system(hess, grad)
        for a in range(p):
            beta[a] += step[a]
        if max(abs(s) for s in step) < 1e-7:
            break

    # Clip extreme propensities to preserve positivity assumption
    return [max(0.05, min(0.95, sigmoid(sum(beta[k] * xi[k] for k in range(p))))) for xi in X]


def _compute_smd(
    vals: List[float],
    treats: List[int],
    weights: List[float],
) -> Tuple[float, float, float]:
    vt = [v for v, t in zip(vals, treats) if t == 1]
    wt = [w for w, t in zip(weights, treats) if t == 1]
    vc = [v for v, t in zip(vals, treats) if t == 0]
    wc = [w for w, t in zip(weights, treats) if t == 0]
    mt, vart = weighted_mean_var(vt, wt)
    mc, varc = weighted_mean_var(vc, wc)
    pooled_sd = math.sqrt(0.5 * (vart + varc))
    smd = abs(mt - mc) / max(1e-6, pooled_sd)
    return round(smd, 4), round(mt, 2), round(mc, 2)


def run_causal_iptw_audit(
    records: List[PatientRecord],
    dataset_name: str = "Clinical Cohort",
    tau: float | None = None,
) -> CausalAuditReport:
    """Execute full Propensity-Score IPTW Causal Survival Audit + Love Plot + E-Value."""
    ps = _fit_propensity_logistic(records)
    n = len(records)
    p_treat = sum(r.treatment for r in records) / n
    p_ctrl = 1.0 - p_treat

    # Stabilized IPTW weights
    weights = [
        (p_treat / e) if r.treatment == 1 else (p_ctrl / (1.0 - e))
        for r, e in zip(records, ps)
    ]

    # Kish Effective Sample Size per arm
    w_t = [w for r, w in zip(records, weights) if r.treatment == 1]
    w_c = [w for r, w in zip(records, weights) if r.treatment == 0]
    ess_t = (sum(w_t) ** 2) / max(1e-9, sum(w * w for w in w_t))
    ess_c = (sum(w_c) ** 2) / max(1e-9, sum(w * w for w in w_c))

    # Covariate balance (Love Plot SMDs before vs after IPTW)
    treats = [r.treatment for r in records]
    ones = [1.0] * n
    cov_specs: List[Tuple[str, List[float]]] = [
        ("Age (years)", [r.age for r in records]),
        ("Advanced Stage (III–IV)", [float(r.stage_high) for r in records]),
        ("Baseline Biomarker", [r.biomarker for r in records]),
        ("High Comorbidity", [float(r.comorbidity) for r in records]),
    ]
    balance_rows: List[CovariateBalance] = []
    for label, vals in cov_specs:
        smd_raw, mt_raw, mc_raw = _compute_smd(vals, treats, ones)
        smd_wt, mt_wt, mc_wt = _compute_smd(vals, treats, weights)
        balance_rows.append(
            CovariateBalance(
                covariate=label,
                smd_unweighted=smd_raw,
                smd_weighted=smd_wt,
                mean_treat_raw=mt_raw,
                mean_ctrl_raw=mc_raw,
                mean_treat_iptw=mt_wt,
                mean_ctrl_iptw=mc_wt,
            )
        )

    # Propensity score overlap histogram (10 bins in [0, 1])
    t_bins = [0] * 10
    c_bins = [0] * 10
    n_t = sum(treats) or 1
    n_c = (n - sum(treats)) or 1
    for r, e in zip(records, ps):
        idx = min(9, max(0, int(e * 10)))
        if r.treatment == 1:
            t_bins[idx] += 1
        else:
            c_bins[idx] += 1
    overlap = [
        PropensityBin(
            bin_center=round((b + 0.5) / 10.0, 2),
            treat_density=round(t_bins[b] / n_t, 4),
            control_density=round(c_bins[b] / n_c, 4),
        )
        for b in range(10)
    ]

    # Naive vs Marginal Structural (IPTW-Weighted) Cox HR & Weighted KM
    cox_naive = fit_cox_ph(records, covariate_names=["treatment"]).covariates[0]
    cox_iptw = fit_cox_ph(records, covariate_names=["treatment"], weights=weights).covariates[0]

    treat_pairs = [(r, w) for r, w in zip(records, weights) if r.treatment == 1]
    ctrl_pairs = [(r, w) for r, w in zip(records, weights) if r.treatment == 0]
    max_t = min(max(r.time for r, _ in treat_pairs), max(r.time for r, _ in ctrl_pairs))
    horizon = round(min(tau, max_t) if tau is not None else max_t * 0.90, 1)

    km_t_w = fit_kaplan_meier([r for r, _ in treat_pairs], "New Therapy (IPTW)", tau=horizon, weights=[w for _, w in treat_pairs])
    km_c_w = fit_kaplan_meier([r for r, _ in ctrl_pairs], "Control (IPTW)", tau=horizon, weights=[w for _, w in ctrl_pairs])
    lr_w = log_rank_test(records, weights=weights)

    paradox = (cox_naive.hazard_ratio - 1.0) * (cox_iptw.hazard_ratio - 1.0) < 0.0 and abs(cox_naive.hazard_ratio - cox_iptw.hazard_ratio) >= 0.20
    bias_pct = round(((cox_naive.hazard_ratio - cox_iptw.hazard_ratio) / max(0.05, cox_iptw.hazard_ratio)) * 100.0, 1)
    ev_pt, ev_ci = vanderweele_e_value(cox_iptw.hazard_ratio, cox_iptw.ci_lower, cox_iptw.ci_upper)

    max_before = max(b.smd_unweighted for b in balance_rows)
    max_after = max(b.smd_weighted for b in balance_rows)

    return CausalAuditReport(
        dataset_name=dataset_name,
        naive_hr=cox_naive.hazard_ratio,
        naive_ci=(cox_naive.ci_lower, cox_naive.ci_upper),
        naive_p=cox_naive.p_value,
        iptw_hr=cox_iptw.hazard_ratio,
        iptw_ci=(cox_iptw.ci_lower, cox_iptw.ci_upper),
        iptw_p=cox_iptw.p_value,
        simpson_paradox_detected=paradox,
        confounding_bias_pct=bias_pct,
        e_value_point=ev_pt,
        e_value_ci=ev_ci,
        effective_sample_size_treat=round(ess_t, 1),
        effective_sample_size_ctrl=round(ess_c, 1),
        max_smd_before=max_before,
        max_smd_after=max_after,
        balance_achieved=(max_after < 0.12),
        covariate_balance=balance_rows,
        propensity_overlap=overlap,
        km_treat_iptw=km_t_w,
        km_control_iptw=km_c_w,
        log_rank_iptw=lr_w,
    )
