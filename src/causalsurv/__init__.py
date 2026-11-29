"""CausalSurv: Zero-Dependency Causal Survival, Adaptive Clinical Trial & Forensics Biostatistics Studio."""

from .adaptive import AdaptiveTrialReport, run_adaptive_trial_simulation
from .causal import CausalAuditReport, run_causal_iptw_audit, vanderweele_e_value
from .datasets import CLINICAL_PRESETS, PatientRecord, parse_survival_csv
from .forensics import (
    ForensicsReport,
    MultipleTestingRow,
    PCurveResult,
    compute_schoenfeld_power_curve,
    run_forensics_audit,
    simulate_optional_stopping,
)
from .survival import (
    CoxModelResult,
    KMCurve,
    LogRankResult,
    RMSTComparison,
    SurvivalReport,
    fit_cox_ph,
    fit_kaplan_meier,
    log_rank_test,
    run_survival_analysis,
)

__version__ = "1.0.0"

__all__ = [
    "AdaptiveTrialReport",
    "CLINICAL_PRESETS",
    "CausalAuditReport",
    "CoxModelResult",
    "ForensicsReport",
    "KMCurve",
    "LogRankResult",
    "MultipleTestingRow",
    "PCurveResult",
    "PatientRecord",
    "RMSTComparison",
    "SurvivalReport",
    "compute_schoenfeld_power_curve",
    "fit_cox_ph",
    "fit_kaplan_meier",
    "log_rank_test",
    "parse_survival_csv",
    "run_adaptive_trial_simulation",
    "run_causal_iptw_audit",
    "run_forensics_audit",
    "run_survival_analysis",
    "simulate_optional_stopping",
    "vanderweele_e_value",
]
