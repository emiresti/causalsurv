"""Multiplicity Control (Benjamini-Hochberg FDR, Holm, Bonferroni), Simonsohn P-Curve
P-Hacking Forensic Detector, Optional-Stopping Simulator & Schoenfeld Survival Power Calculator.
"""

from __future__ import annotations

import math
import random
from dataclasses import dataclass
from typing import Dict, List, Tuple

from .stats_math import norm_cdf, norm_ppf, two_sided_z_pvalue


@dataclass(frozen=True)
class MultipleTestingRow:
    feature: str
    raw_p: float
    bonferroni_p: float
    holm_p: float
    bh_fdr_q: float
    sig_raw: bool
    sig_fdr: bool
    sig_bonf: bool


@dataclass(frozen=True)
class PCurveResult:
    n_significant: int
    bin_labels: List[str]
    bin_counts: List[int]
    bin_percents: List[float]
    stouffer_z_right_skew: float
    right_skew_p: float
    bump_04_05_pct: float
    verdict_en: str
    verdict_tr: str
    risk_flag: str           # "genuine" | "suspicious" | "null"


@dataclass(frozen=True)
class OptionalStoppingPoint:
    n_peeks: int
    empirical_fpr_pct: float
    nominal_alpha_pct: float


@dataclass(frozen=True)
class SchoenfeldPoint:
    hazard_ratio: float
    events_required: int
    total_patients_required: int


@dataclass(frozen=True)
class ForensicsReport:
    panel_name: str
    alpha: float
    n_tests: int
    n_sig_raw: int
    n_sig_fdr: int
    n_sig_holm: int
    n_sig_bonf: int
    rows: List[MultipleTestingRow]
    p_curve: PCurveResult
    optional_stopping: List[OptionalStoppingPoint]
    power_curve: List[SchoenfeldPoint]


FORENSIC_PANELS: Dict[str, Tuple[str, List[Tuple[str, float]]]] = {
    "genuine_oncology": (
        "Genuine Oncology Biomarker Discovery Panel (24 genes)",
        [
            ("TP53_mut", 0.00012), ("KRAS_G12C", 0.00038), ("EGFR_L858R", 0.00085),
            ("PDL1_TPS", 0.0014), ("TMB_high", 0.0029), ("STK11_loss", 0.0042),
            ("KEAP1_mut", 0.0068), ("ALK_fusion", 0.0091), ("MET_amp", 0.0135),
            ("BRAF_V600E", 0.019), ("ROS1_fus", 0.028), ("RET_fus", 0.041),
            ("ERBB2_amp", 0.068), ("PIK3CA", 0.11), ("PTEN_loss", 0.16),
            ("RB1_mut", 0.24), ("CDKN2A", 0.31), ("NF1_mut", 0.42),
            ("SMAD4", 0.51), ("ARID1A", 0.63), ("APC_mut", 0.71),
            ("CTNNB1", 0.79), ("FBXW7", 0.88), ("ATM_mut", 0.94),
        ],
    ),
    "phacked_lab": (
        "Suspected P-Hacked / Selective-Reporting Literature Set (22 studies)",
        [
            ("Study_01_CRP", 0.048), ("Study_02_IL6", 0.046), ("Study_03_TNF", 0.044),
            ("Study_04_VEGF", 0.049), ("Study_05_MMP9", 0.042), ("Study_06_IGF1", 0.047),
            ("Study_07_LDHA", 0.039), ("Study_08_HIF1A", 0.045), ("Study_09_MYC", 0.043),
            ("Study_10_BCL2", 0.037), ("Study_11_AKT1", 0.041), ("Study_12_MTOR", 0.048),
            ("Study_13_STAT3", 0.033), ("Study_14_JAK2", 0.026), ("Study_15_CDK4", 0.049),
            ("Study_16_NOTCH", 0.082), ("Study_17_WNT1", 0.19), ("Study_18_FOXO", 0.34),
            ("Study_19_SIRT1", 0.48), ("Study_20_AMPK", 0.62), ("Study_21_NRF2", 0.77),
            ("Study_22_PPAR", 0.91),
        ],
    ),
    "null_gwas": (
        "Pure Null Noise Biomarker Screen (24 false leads)",
        [
            (f"Biomarker_{i + 1:02d}", p)
            for i, p in enumerate(
                [
                    0.021, 0.044, 0.072, 0.115, 0.158, 0.204, 0.249, 0.295,
                    0.341, 0.388, 0.432, 0.479, 0.525, 0.571, 0.618, 0.664,
                    0.710, 0.755, 0.802, 0.847, 0.891, 0.928, 0.961, 0.989,
                ]
            )
        ],
    ),
}


def adjust_multiple_testing(
    items: List[Tuple[str, float]],
    alpha: float = 0.05,
) -> List[MultipleTestingRow]:
    """Compute exact Bonferroni, Holm-Bonferroni step-down, and Benjamini-Hochberg FDR q-values."""
    m = len(items)
    if m == 0:
        return []

    indexed = sorted(enumerate(items), key=lambda x: x[1][1])
    bonf = [0.0] * m
    holm = [0.0] * m
    bh = [0.0] * m

    # Holm-Bonferroni step-down (monotone non-decreasing)
    running_max = 0.0
    for rank, (orig_i, (_name, p)) in enumerate(indexed, start=1):
        p_clamped = max(1e-300, min(1.0, p))
        bonf[orig_i] = min(1.0, p_clamped * m)
        h_val = min(1.0, p_clamped * (m - rank + 1))
        running_max = max(running_max, h_val)
        holm[orig_i] = running_max

    # Benjamini-Hochberg FDR step-up (monotone non-increasing backwards)
    running_min = 1.0
    for rank in range(m, 0, -1):
        orig_i, (_name, p) = indexed[rank - 1]
        p_clamped = max(1e-300, min(1.0, p))
        q_val = min(1.0, (p_clamped * m) / rank)
        running_min = min(running_min, q_val)
        bh[orig_i] = running_min

    rows = [
        MultipleTestingRow(
            feature=items[i][0],
            raw_p=float(f"{items[i][1]:.4g}"),
            bonferroni_p=float(f"{bonf[i]:.4g}"),
            holm_p=float(f"{holm[i]:.4g}"),
            bh_fdr_q=float(f"{bh[i]:.4g}"),
            sig_raw=(items[i][1] < alpha),
            sig_fdr=(bh[i] < alpha),
            sig_bonf=(bonf[i] < alpha),
        )
        for i in range(m)
    ]
    rows.sort(key=lambda r: r.raw_p)
    return rows


def analyze_p_curve(p_values: List[float]) -> PCurveResult:
    """Simonsohn, Nelson & Simmons (JEP:G 2014) P-Curve Forensic Diagnostic on p < 0.05."""
    sig = [p for p in p_values if 0.0 < p < 0.05]
    labels = ["<0.01", "0.01–0.02", "0.02–0.03", "0.03–0.04", "0.04–0.05"]
    counts = [0, 0, 0, 0, 0]
    for p in sig:
        idx = min(4, int(p / 0.01))
        counts[idx] += 1

    k = len(sig)
    percs = [round((c / k) * 100.0, 1) if k else 0.0 for c in counts]
    bump = percs[4]

    if k < 3:
        return PCurveResult(
            n_significant=k,
            bin_labels=labels,
            bin_counts=counts,
            bin_percents=percs,
            stouffer_z_right_skew=0.0,
            right_skew_p=1.0,
            bump_04_05_pct=bump,
            verdict_en="Too few significant results (k < 3) for P-curve evidential diagnosis (consistent with Null).",
            verdict_tr="P-eğrisi tanısı için yeterli anlamlı sonuç yok (k < 3 — boş hipotez / gürültü ile uyumlu).",
            risk_flag="null",
        )

    # Exact Stouffer Z-test on pp-values = p / 0.05 (negative Z = strong right-skew = true effect!)
    z_vals = [norm_ppf(max(1e-6, min(0.999999, p / 0.05))) for p in sig]
    stouffer_z = sum(z_vals) / math.sqrt(k)
    right_p = norm_cdf(stouffer_z)  # one-sided test for right-skew (pp concentrated near 0)

    if right_p < 0.05 and bump < 35.0:
        flag = "genuine"
        v_en = f"Strong Evidential Value (Right-skewed P-curve, Z={stouffer_z:.2f}, p={right_p:.3g}) — consistent with genuine biological effects."
        v_tr = f"Güçlü Kanıt Değeri (Sağa çarpık P-eğrisi, Z={stouffer_z:.2f}, p={right_p:.3g}) — gerçek biyolojik etkilerle tutarlı."
    elif bump >= 35.0 or stouffer_z > 1.0:
        flag = "suspicious"
        v_en = f"ALERT: Left-Skewed / 0.04–0.05 Bump ({bump}% near cutoff, Z={stouffer_z:+.2f}) — classic signature of P-hacking or selective reporting!"
        v_tr = f"UYARI: 0.04–0.05 Sınır Yığılması (%{bump} eşik dibinde, Z={stouffer_z:+.2f}) — P-hacking veya seçici raporlama şüphesi!"
    else:
        flag = "null"
        v_en = f"Flat P-Curve (Z={stouffer_z:+.2f}, p={right_p:.3g}) — lacks clear evidential value above random noise."
        v_tr = f"Düz P-Eğrisi (Z={stouffer_z:+.2f}, p={right_p:.3g}) — rastgele gürültü üzerinde belirgin kanıt değeri bulunamadı."

    return PCurveResult(
        n_significant=k,
        bin_labels=labels,
        bin_counts=counts,
        bin_percents=percs,
        stouffer_z_right_skew=round(stouffer_z, 3),
        right_skew_p=float(f"{right_p:.4g}"),
        bump_04_05_pct=bump,
        verdict_en=v_en,
        verdict_tr=v_tr,
        risk_flag=flag,
    )


def simulate_optional_stopping(
    alpha: float = 0.05,
    n_trials: int = 400,
    seed: int = 101,
) -> List[OptionalStoppingPoint]:
    """Monte Carlo proof of how unadjusted data peeking inflates Type-I error under exact H0."""
    rng = random.Random(seed)
    z_crit = abs(norm_ppf(1.0 - alpha / 2.0))
    peek_grid = [1, 2, 3, 5, 10, 20]
    results: List[OptionalStoppingPoint] = []

    for peeks in peek_grid:
        false_pos = 0
        block = 10
        for _ in range(n_trials):
            cum_sum = 0.0
            n_obs = 0
            hit = False
            for _pk in range(peeks):
                for _i in range(block):
                    cum_sum += rng.gauss(0.0, 1.0)
                    n_obs += 1
                z = abs(cum_sum / math.sqrt(n_obs))
                if z >= z_crit:
                    hit = True
                    break
            if hit:
                false_pos += 1
        results.append(
            OptionalStoppingPoint(
                n_peeks=peeks,
                empirical_fpr_pct=round((false_pos / n_trials) * 100.0, 1),
                nominal_alpha_pct=round(alpha * 100.0, 1),
            )
        )
    return results


def compute_schoenfeld_power_curve(
    alpha: float = 0.05,
    power: float = 0.80,
    event_rate: float = 0.60,
    alloc_ratio: float = 0.50,
) -> List[SchoenfeldPoint]:
    """Exact Schoenfeld (Biometrika 1983) required events & sample size across Hazard Ratios."""
    z_a = abs(norm_ppf(1.0 - alpha / 2.0))
    z_b = abs(norm_ppf(power))
    p1 = max(0.1, min(0.9, alloc_ratio))
    p0 = 1.0 - p1
    ev_rate = max(0.15, min(0.99, event_rate))

    hrs = [0.45, 0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85]
    out: List[SchoenfeldPoint] = []
    for hr in hrs:
        log_hr = math.log(hr)
        d_req = math.ceil(((z_a + z_b) ** 2) / (p1 * p0 * log_hr * log_hr))
        n_req = math.ceil(d_req / ev_rate)
        out.append(SchoenfeldPoint(hazard_ratio=hr, events_required=d_req, total_patients_required=n_req))
    return out


def run_forensics_audit(
    panel_id: str = "genuine_oncology",
    custom_pvalues: List[Tuple[str, float]] | None = None,
    alpha: float = 0.05,
    power: float = 0.80,
    event_rate: float = 0.60,
) -> ForensicsReport:
    if custom_pvalues:
        name = f"Uploaded Biomarker Panel ({len(custom_pvalues)} tests)"
        items = custom_pvalues
    elif panel_id in FORENSIC_PANELS:
        name, items = FORENSIC_PANELS[panel_id]
    else:
        raise ValueError(f"Unknown forensics panel '{panel_id}'.")

    rows = adjust_multiple_testing(items, alpha=alpha)
    pcurve = analyze_p_curve([r.raw_p for r in rows])
    opt_stop = simulate_optional_stopping(alpha=alpha)
    pwr = compute_schoenfeld_power_curve(alpha=alpha, power=power, event_rate=event_rate)

    return ForensicsReport(
        panel_name=name,
        alpha=alpha,
        n_tests=len(rows),
        n_sig_raw=sum(1 for r in rows if r.sig_raw),
        n_sig_fdr=sum(1 for r in rows if r.sig_fdr),
        n_sig_holm=sum(1 for r in rows if r.holm_p < alpha),
        n_sig_bonf=sum(1 for r in rows if r.sig_bonf),
        rows=rows,
        p_curve=pcurve,
        optional_stopping=opt_stop,
        power_curve=pwr,
    )
