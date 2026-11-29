"""Exact Survival Biostatistics Engine: Kaplan-Meier (Greenwood CI), Mantel-Cox Log-Rank,
Restricted Mean Survival Time (RMST), and Multivariable Cox Proportional Hazards (Newton-Raphson).
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

from .datasets import PatientRecord
from .stats_math import chi2_sf_df1, invert_matrix, norm_ppf, solve_linear_system, two_sided_z_pvalue


@dataclass(frozen=True)
class KMPoint:
    time: float
    survival: float
    ci_lower: float
    ci_upper: float
    at_risk: float
    events: float
    censored: float


@dataclass(frozen=True)
class KMCurve:
    label: str
    n_patients: int
    n_events: int
    median_survival: Optional[float]
    rmst: float
    rmst_se: float
    points: List[KMPoint]


@dataclass(frozen=True)
class LogRankResult:
    chi2_stat: float
    p_value: float
    observed_treat: float
    expected_treat: float
    observed_control: float
    expected_control: float
    weighted: bool


@dataclass(frozen=True)
class RMSTComparison:
    tau_horizon: float
    rmst_treat: float
    rmst_control: float
    diff_months: float       # RMST_treat - RMST_control (positive = life-months gained!)
    ci_lower: float
    ci_upper: float
    p_value: float


@dataclass(frozen=True)
class CoxCovariate:
    name: str
    beta: float
    se: float
    hazard_ratio: float
    ci_lower: float
    ci_upper: float
    z_stat: float
    p_value: float


@dataclass(frozen=True)
class CoxModelResult:
    covariates: List[CoxCovariate]
    concordance_index: float
    log_likelihood: float
    ph_test_p_value: float       # time-interaction check for proportional hazards assumption
    ph_assumption_ok: bool


@dataclass(frozen=True)
class SurvivalReport:
    dataset_name: str
    n_total: int
    n_treat: int
    n_control: int
    total_events: int
    km_treat: KMCurve
    km_control: KMCurve
    log_rank: LogRankResult
    rmst: RMSTComparison
    cox_unadjusted_hr: float
    cox_unadjusted_ci: Tuple[float, float]
    cox_unadjusted_p: float
    cox_multivariable: CoxModelResult


def fit_kaplan_meier(
    records: List[PatientRecord],
    label: str,
    tau: Optional[float] = None,
    weights: Optional[List[float]] = None,
) -> KMCurve:
    """Exact (weighted or unweighted) Kaplan-Meier estimator with Greenwood log-log 95% CI & RMST."""
    if not records:
        return KMCurve(label, 0, 0, None, 0.0, 0.0, [])

    w_list = weights if weights is not None else [1.0] * len(records)
    paired = sorted(zip(records, w_list), key=lambda x: x[0].time)
    times = sorted({r.time for r, _ in paired})
    horizon = tau if tau is not None else max(times)

    total_w = sum(w_list)
    at_risk = total_w
    surv = 1.0
    gw_sum = 0.0
    median: Optional[float] = None

    points: List[KMPoint] = [KMPoint(0.0, 1.0, 1.0, 1.0, round(at_risk, 2), 0.0, 0.0)]

    # Track intervals for exact RMST and Greenwood RMST variance
    step_times = [0.0]
    step_surv = [1.0]
    step_gw_inc = [0.0]

    idx = 0
    m = len(paired)
    for t in times:
        d_t = 0.0
        c_t = 0.0
        while idx < m and paired[idx][0].time == t:
            rec, wt = paired[idx]
            if rec.event == 1:
                d_t += wt
            else:
                c_t += wt
            idx += 1

        if d_t > 0.0 and at_risk > 1e-9:
            surv *= max(0.0, 1.0 - d_t / at_risk)
            denom = at_risk * max(1e-6, at_risk - d_t)
            gw_inc = d_t / denom
            gw_sum += gw_inc
            if median is None and surv <= 0.5:
                median = round(t, 2)
        else:
            gw_inc = 0.0

        # Log-log transformed 95% CI (stays strictly inside [0, 1])
        if 0.0 < surv < 1.0 and gw_sum > 0.0:
            se_loglog = math.sqrt(gw_sum) / abs(math.log(surv))
            z = 1.959964
            lo = surv ** math.exp(z * se_loglog)
            hi = surv ** math.exp(-z * se_loglog)
        else:
            lo = hi = surv

        points.append(
            KMPoint(
                time=round(t, 3),
                survival=round(surv, 4),
                ci_lower=round(max(0.0, min(1.0, lo)), 4),
                ci_upper=round(max(0.0, min(1.0, hi)), 4),
                at_risk=round(at_risk, 2),
                events=round(d_t, 2),
                censored=round(c_t, 2),
            )
        )
        step_times.append(t)
        step_surv.append(surv)
        step_gw_inc.append(gw_inc)
        at_risk = max(0.0, at_risk - d_t - c_t)

    # Exact Restricted Mean Survival Time (area under KM up to tau) + Greenwood variance
    rmst = 0.0
    # Compute area remaining after each event time t_j <= tau
    trunc_t = [0.0]
    trunc_s = [1.0]
    trunc_inc = [0.0]
    for t_val, s_val, g_inc in zip(step_times[1:], step_surv[1:], step_gw_inc[1:]):
        if t_val <= horizon:
            trunc_t.append(t_val)
            trunc_s.append(s_val)
            trunc_inc.append(g_inc)
        else:
            break
    if trunc_t[-1] < horizon:
        trunc_t.append(horizon)
        trunc_s.append(trunc_s[-1])
        trunc_inc.append(0.0)

    for k in range(len(trunc_t) - 1):
        rmst += trunc_s[k] * (trunc_t[k + 1] - trunc_t[k])

    # Exact Greenwood variance of RMST: sum_j (Area_after_j)^2 * d_j / (n_j (n_j - d_j))
    rmst_var = 0.0
    rem_area = rmst
    for k in range(len(trunc_t) - 1):
        rem_area = max(0.0, rem_area - trunc_s[k] * (trunc_t[k + 1] - trunc_t[k]))
        if k + 1 < len(trunc_inc) and trunc_inc[k + 1] > 0.0:
            rmst_var += (rem_area * rem_area) * trunc_inc[k + 1]

    return KMCurve(
        label=label,
        n_patients=len(records),
        n_events=sum(r.event for r in records),
        median_survival=median,
        rmst=round(rmst, 3),
        rmst_se=round(math.sqrt(max(0.0, rmst_var)), 3),
        points=points,
    )


def log_rank_test(
    records: List[PatientRecord],
    weights: Optional[List[float]] = None,
) -> LogRankResult:
    """Exact Mantel-Cox Log-Rank test (supports unweighted or IPTW-weighted survival comparisons)."""
    w_list = weights if weights is not None else [1.0] * len(records)
    paired = sorted(zip(records, w_list), key=lambda x: x[0].time)
    event_times = sorted({r.time for r, _ in paired if r.event == 1})

    n1 = sum(w for r, w in paired if r.treatment == 1)
    n0 = sum(w for r, w in paired if r.treatment == 0)

    obs1 = obs0 = exp1 = exp0 = var_sum = 0.0
    idx = 0
    m = len(paired)

    for t in event_times:
        # Remove censored observations strictly before t
        while idx < m and paired[idx][0].time < t:
            rec, wt = paired[idx]
            if rec.treatment == 1:
                n1 = max(0.0, n1 - wt)
            else:
                n0 = max(0.0, n0 - wt)
            idx += 1

        d1 = d0 = c1 = c0 = 0.0
        while idx < m and paired[idx][0].time == t:
            rec, wt = paired[idx]
            if rec.treatment == 1:
                if rec.event == 1:
                    d1 += wt
                else:
                    c1 += wt
            else:
                if rec.event == 1:
                    d0 += wt
                else:
                    c0 += wt
            idx += 1

        n_tot = n1 + n0
        d_tot = d1 + d0
        if n_tot > 1.0 and d_tot > 0.0:
            e1 = d_tot * (n1 / n_tot)
            e0 = d_tot * (n0 / n_tot)
            obs1 += d1
            obs0 += d0
            exp1 += e1
            exp0 += e0
            denom = n_tot * n_tot * max(1.0, n_tot - 1.0)
            var_sum += (n1 * n0 * d_tot * max(0.0, n_tot - d_tot)) / denom

        n1 = max(0.0, n1 - d1 - c1)
        n0 = max(0.0, n0 - d0 - c0)

    chi2 = ((obs1 - exp1) ** 2 / var_sum) if var_sum > 1e-12 else 0.0
    return LogRankResult(
        chi2_stat=round(chi2, 4),
        p_value=float(f"{chi2_sf_df1(chi2):.4g}"),
        observed_treat=round(obs1, 2),
        expected_treat=round(exp1, 2),
        observed_control=round(obs0, 2),
        expected_control=round(exp0, 2),
        weighted=weights is not None,
    )


def _harrell_c_index(records: List[PatientRecord], risk_scores: List[float]) -> float:
    """Compute exact Harrell's Concordance Index (C-index) on survival pairs."""
    n = len(records)
    concordant = 0.0
    comparable = 0.0
    for i in range(n):
        if records[i].event != 1:
            continue
        ti = records[i].time
        ri = risk_scores[i]
        for j in range(n):
            if records[j].time > ti:
                comparable += 1.0
                rj = risk_scores[j]
                if ri > rj:
                    concordant += 1.0
                elif abs(ri - rj) < 1e-12:
                    concordant += 0.5
    return round((concordant / comparable) if comparable > 0 else 0.5, 4)


def fit_cox_ph(
    records: List[PatientRecord],
    covariate_names: Optional[List[str]] = None,
    weights: Optional[List[float]] = None,
    ridge: float = 1e-4,
) -> CoxModelResult:
    """Fit Multivariable Cox Proportional Hazards model via exact Newton-Raphson Partial Likelihood."""
    cov_names = covariate_names or ["treatment", "age_10y", "stage_high", "biomarker", "comorbidity"]
    w_list = weights if weights is not None else [1.0] * len(records)

    # Sort descending by follow-up time so cumulative risk-set sums run in O(N) per iteration!
    order = sorted(range(len(records)), key=lambda i: records[i].time, reverse=True)
    recs = [records[i] for i in order]
    wts = [w_list[i] for i in order]

    def extract_x(r: PatientRecord) -> List[float]:
        mapping: Dict[str, float] = {
            "treatment": float(r.treatment),
            "age_10y": (r.age - 60.0) / 10.0,
            "stage_high": float(r.stage_high),
            "biomarker": float(r.biomarker),
            "comorbidity": float(r.comorbidity),
        }
        return [mapping[nm] for nm in cov_names]

    X = [extract_x(r) for r in recs]
    n = len(recs)
    p = len(cov_names)
    beta = [0.0] * p
    loglik = 0.0

    # Newton-Raphson iterations maximizing Breslow weighted partial log-likelihood
    for _ in range(25):
        grad = [0.0] * p
        hess = [[0.0] * p for _ in range(p)]
        loglik = 0.0

        s0 = 0.0
        s1 = [0.0] * p
        s2 = [[0.0] * p for _ in range(p)]

        i = 0
        while i < n:
            t_cur = recs[i].time
            # Collect tied observations at exact time t_cur
            j = i
            while j < n and recs[j].time == t_cur:
                eta = max(-20.0, min(20.0, sum(beta[k] * X[j][k] for k in range(p))))
                ew = wts[j] * math.exp(eta)
                s0 += ew
                xj = X[j]
                for a in range(p):
                    s1[a] += ew * xj[a]
                    for b in range(a, p):
                        s2[a][b] += ew * xj[a] * xj[b]
                j += 1

            # Update log-likelihood, score, and Fisher information for events at t_cur
            for m in range(i, j):
                if recs[m].event != 1 or s0 <= 1e-12:
                    continue
                wm = wts[m]
                xm = X[m]
                eta_m = max(-20.0, min(20.0, sum(beta[k] * xm[k] for k in range(p))))
                loglik += wm * (eta_m - math.log(s0))
                for a in range(p):
                    mean_a = s1[a] / s0
                    grad[a] += wm * (xm[a] - mean_a)
                    for b in range(a, p):
                        mean_b = s1[b] / s0
                        info_ab = (s2[a][b] / s0) - mean_a * mean_b
                        hess[a][b] += wm * info_ab
            i = j

        # Mirror symmetric information matrix + tiny ridge stability guard
        for a in range(p):
            hess[a][a] += ridge
            grad[a] -= ridge * beta[a]
            for b in range(a + 1, p):
                hess[b][a] = hess[a][b]

        step = solve_linear_system(hess, grad)
        # Damped step if huge jump
        max_step = max(abs(s) for s in step) if step else 0.0
        scale = min(1.0, 2.0 / max_step) if max_step > 2.0 else 1.0
        for a in range(p):
            beta[a] += scale * step[a]
        if max_step < 1e-7:
            break

    cov_mat = invert_matrix(hess)
    z95 = norm_ppf(0.975)

    nice_labels = {
        "treatment": "Treatment (Drug vs Control)",
        "age_10y": "Age (+10 years)",
        "stage_high": "Advanced Stage (III–IV)",
        "biomarker": "Baseline Biomarker (+1 unit)",
        "comorbidity": "High Comorbidity",
    }

    cov_results: List[CoxCovariate] = []
    for a, nm in enumerate(cov_names):
        se = math.sqrt(max(1e-10, cov_mat[a][a]))
        b_val = beta[a]
        hr = math.exp(max(-10.0, min(10.0, b_val)))
        lo = math.exp(max(-10.0, min(10.0, b_val - z95 * se)))
        hi = math.exp(max(-10.0, min(10.0, b_val + z95 * se)))
        z_stat = b_val / se
        cov_results.append(
            CoxCovariate(
                name=nice_labels.get(nm, nm),
                beta=round(b_val, 4),
                se=round(se, 4),
                hazard_ratio=round(hr, 3),
                ci_lower=round(lo, 3),
                ci_upper=round(hi, 3),
                z_stat=round(z_stat, 3),
                p_value=float(f"{two_sided_z_pvalue(z_stat):.4g}"),
            )
        )

    risks = [sum(beta[k] * X[i][k] for k in range(p)) for i in range(n)]
    c_idx = _harrell_c_index(recs, risks)

    # Schoenfeld-inspired time-correlation test on treatment residuals to detect crossing hazards!
    ph_p = _test_ph_time_correlation(recs, X, beta, cov_names)

    return CoxModelResult(
        covariates=cov_results,
        concordance_index=c_idx,
        log_likelihood=round(loglik, 2),
        ph_test_p_value=ph_p,
        ph_assumption_ok=(ph_p >= 0.05),
    )


def _test_ph_time_correlation(
    recs: List[PatientRecord],
    X: List[List[float]],
    beta: List[float],
    cov_names: List[str],
) -> float:
    """Compute Schoenfeld residual correlation with log(event time) for treatment arm."""
    if "treatment" not in cov_names:
        return 1.0
    t_col = cov_names.index("treatment")
    n = len(recs)
    p = len(cov_names)
    s0 = 0.0
    s1_t = 0.0
    res_pairs: List[Tuple[float, float]] = []

    for i in range(n):
        eta = max(-20.0, min(20.0, sum(beta[k] * X[i][k] for k in range(p))))
        ew = math.exp(eta)
        s0 += ew
        s1_t += ew * X[i][t_col]
        if recs[i].event == 1 and s0 > 1e-12:
            schoenfeld = X[i][t_col] - (s1_t / s0)
            res_pairs.append((math.log(max(0.1, recs[i].time)), schoenfeld))

    m = len(res_pairs)
    if m < 8:
        return 1.0
    mx = sum(a for a, _ in res_pairs) / m
    my = sum(b for _, b in res_pairs) / m
    num = sum((a - mx) * (b - my) for a, b in res_pairs)
    dx = math.sqrt(sum((a - mx) ** 2 for a, _ in res_pairs))
    dy = math.sqrt(sum((b - my) ** 2 for _, b in res_pairs))
    if dx < 1e-12 or dy < 1e-12:
        return 1.0
    r = num / (dx * dy)
    z = r * math.sqrt(max(1.0, m - 2.0) / max(1e-6, 1.0 - r * r))
    return float(f"{two_sided_z_pvalue(z):.4g}")


def run_survival_analysis(
    records: List[PatientRecord],
    dataset_name: str = "Clinical Cohort",
    tau: Optional[float] = None,
) -> SurvivalReport:
    """Run complete exact survival analysis: KM, Log-Rank, RMST, unadjusted & multivariable Cox PH."""
    treat_recs = [r for r in records if r.treatment == 1]
    ctrl_recs = [r for r in records if r.treatment == 0]
    max_t = min(max(r.time for r in treat_recs), max(r.time for r in ctrl_recs))
    horizon = round(min(tau, max_t) if tau is not None else max_t * 0.90, 1)

    km_t = fit_kaplan_meier(treat_recs, "New Therapy", tau=horizon)
    km_c = fit_kaplan_meier(ctrl_recs, "Standard Control", tau=horizon)
    lr = log_rank_test(records)

    diff = km_t.rmst - km_c.rmst
    se_diff = math.sqrt(km_t.rmst_se ** 2 + km_c.rmst_se ** 2)
    z_rmst = (diff / se_diff) if se_diff > 1e-9 else 0.0
    rmst_comp = RMSTComparison(
        tau_horizon=horizon,
        rmst_treat=km_t.rmst,
        rmst_control=km_c.rmst,
        diff_months=round(diff, 2),
        ci_lower=round(diff - 1.96 * se_diff, 2),
        ci_upper=round(diff + 1.96 * se_diff, 2),
        p_value=float(f"{two_sided_z_pvalue(z_rmst):.4g}"),
    )

    cox_uni = fit_cox_ph(records, covariate_names=["treatment"])
    u0 = cox_uni.covariates[0]
    cox_multi = fit_cox_ph(records)

    return SurvivalReport(
        dataset_name=dataset_name,
        n_total=len(records),
        n_treat=len(treat_recs),
        n_control=len(ctrl_recs),
        total_events=sum(r.event for r in records),
        km_treat=km_t,
        km_control=km_c,
        log_rank=lr,
        rmst=rmst_comp,
        cox_unadjusted_hr=u0.hazard_ratio,
        cox_unadjusted_ci=(u0.ci_lower, u0.ci_upper),
        cox_unadjusted_p=u0.p_value,
        cox_multivariable=cox_multi,
    )
