"""Command-line interface for CausalSurv Biostatistics Studio."""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Optional

from .adaptive import run_adaptive_trial_simulation
from .causal import run_causal_iptw_audit
from .datasets import CLINICAL_PRESETS, parse_survival_csv
from .forensics import FORENSIC_PANELS, run_forensics_audit
from .survival import run_survival_analysis
from .web.server import run_server


def _load_records(preset: str, csv_path: Optional[str]):
    if csv_path:
        return parse_survival_csv(Path(csv_path).read_text(encoding="utf-8"))
    p = CLINICAL_PRESETS[preset]
    return p.name, p.records


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        prog="causalsurv",
        description="CausalSurv — Causal Survival, IPTW Confounding, Bayesian Adaptive Trials & P-Curve Studio",
    )
    sub = parser.add_subparsers(dest="cmd", required=True)

    p_surv = sub.add_parser("survival", help="Run exact Kaplan-Meier, Log-Rank, RMST & Multivariable Cox PH.")
    p_surv.add_argument("--preset", choices=sorted(CLINICAL_PRESETS), default="oncology_confounded")
    p_surv.add_argument("--csv", default=None, help="Path to clinical survival CSV.")

    p_cau = sub.add_parser("causal", help="Run Propensity-Score IPTW Causal Audit, Love Plot SMDs & E-Value.")
    p_cau.add_argument("--preset", choices=sorted(CLINICAL_PRESETS), default="oncology_confounded")
    p_cau.add_argument("--csv", default=None)

    p_adp = sub.add_parser("adaptive", help="Simulate Bayesian Thompson-Sampling Adaptive Clinical Trial.")
    p_adp.add_argument("--p-control", type=float, default=0.32)
    p_adp.add_argument("--p-treat", type=float, default=0.52)
    p_adp.add_argument("--max-n", type=int, default=240)
    p_adp.add_argument("--looks", type=int, default=5)
    p_adp.add_argument("--mode", choices=["bayesian_rar", "fixed_1to1"], default="bayesian_rar")

    p_for = sub.add_parser("forensics", help="Run BH-FDR multiplicity, Simonsohn P-Curve & Schoenfeld power.")
    p_for.add_argument("--panel", choices=sorted(FORENSIC_PANELS), default="phacked_lab")
    p_for.add_argument("--alpha", type=float, default=0.05)

    p_srv = sub.add_parser("serve", help="Launch interactive CausalSurv web laboratory.")
    p_srv.add_argument("--host", default="127.0.0.1")
    p_srv.add_argument("--port", type=int, default=8790)
    p_srv.add_argument("--open", action="store_true")

    args = parser.parse_args(argv)

    if args.cmd == "serve":
        run_server(host=args.host, port=args.port, open_browser=args.open)
        return 0

    if args.cmd == "survival":
        name, recs = _load_records(args.preset, args.csv)
        rep = run_survival_analysis(recs, dataset_name=name)
        print(f"\nCausalSurv Survival Report — {rep.dataset_name}")
        print(f"n={rep.n_total} (Treat={rep.n_treat}, Ctrl={rep.n_control}) | Events={rep.total_events}")
        print(f"Log-Rank chi2={rep.log_rank.chi2_stat:.2f}, p={rep.log_rank.p_value} | RMST diff={rep.rmst.diff_months:+.2f} mo (p={rep.rmst.p_value})")
        print(f"Unadjusted HR={rep.cox_unadjusted_hr} (95%% CI {rep.cox_unadjusted_ci[0]}–{rep.cox_unadjusted_ci[1]})")
        print(f"Multivariable Cox PH (C-index={rep.cox_multivariable.concordance_index}, PH p={rep.cox_multivariable.ph_test_p_value}):")
        for c in rep.cox_multivariable.covariates:
            print(f"  {c.name:<30} HR={c.hazard_ratio:5.3f} ({c.ci_lower:5.3f}-{c.ci_upper:5.3f}) p={c.p_value}")
        return 0

    if args.cmd == "causal":
        name, recs = _load_records(args.preset, args.csv)
        aud = run_causal_iptw_audit(recs, dataset_name=name)
        print(f"\nCausalSurv IPTW Causal Audit — {aud.dataset_name}")
        print(f"Naive HR : {aud.naive_hr} ({aud.naive_ci[0]}–{aud.naive_ci[1]}, p={aud.naive_p})")
        print(f"IPTW HR  : {aud.iptw_hr} ({aud.iptw_ci[0]}–{aud.iptw_ci[1]}, p={aud.iptw_p})")
        print(f"Simpson's Paradox Detected: {aud.simpson_paradox_detected} | Confounding Bias: {aud.confounding_bias_pct:+.1f}%")
        print(f"VanderWeele E-Value: {aud.e_value_point} (CI bound: {aud.e_value_ci}) | Max SMD: {aud.max_smd_before:.3f} -> {aud.max_smd_after:.3f}")
        return 0

    if args.cmd == "adaptive":
        ad = run_adaptive_trial_simulation(
            p_control=args.p_control, p_treat=args.p_treat, max_n=args.max_n, n_looks=args.looks, mode=args.mode
        )
        print(f"\nCausalSurv Adaptive Trial ({ad.randomization_mode}) — p0={ad.p_control}, p1={ad.p_treat}, Nmax={ad.max_n}")
        print(f"Power (H1): {ad.empirical_power_h1}% | Type-I Error (H0): {ad.empirical_alpha_h0}%")
        print(f"Mean N: {ad.mean_n_h1} (Saved {ad.sample_size_saved_pct}%) | Patients Spared Inferior Arm: {ad.patients_spared_inferior}")
        return 0

    if args.cmd == "forensics":
        fr = run_forensics_audit(panel_id=args.panel, alpha=args.alpha)
        print(f"\nCausalSurv Statistical Forensics — {fr.panel_name}")
        print(f"Significant: Raw={fr.n_sig_raw} | BH-FDR={fr.n_sig_fdr} | Holm={fr.n_sig_holm} | Bonf={fr.n_sig_bonf}")
        print(f"P-Curve: {fr.p_curve.verdict_en}")
        return 0

    return 0
