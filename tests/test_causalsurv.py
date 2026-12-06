"""Rigorous mathematical & biostatistical validation tests for CausalSurv."""

from __future__ import annotations

import io
import math
import unittest
from contextlib import redirect_stdout

from causalsurv.adaptive import posterior_prob_treat_beats_ctrl, run_adaptive_trial_simulation
from causalsurv.causal import run_causal_iptw_audit, vanderweele_e_value
from causalsurv.cli import main as cli_main
from causalsurv.datasets import CLINICAL_PRESETS, PatientRecord, parse_survival_csv
from causalsurv.forensics import adjust_multiple_testing, analyze_p_curve, run_forensics_audit
from causalsurv.stats_math import chi2_sf, norm_cdf, norm_ppf
from causalsurv.survival import fit_kaplan_meier, run_survival_analysis
from causalsurv.web.server import get_metadata_payload, handle_api_post


class TestStatisticalSpecialFunctions(unittest.TestCase):
    def test_normal_cdf_and_ppf_precision(self) -> None:
        self.assertAlmostEqual(norm_cdf(1.959964), 0.975, places=5)
        self.assertAlmostEqual(norm_ppf(0.975), 1.959964, places=5)
        self.assertAlmostEqual(norm_ppf(0.025), -1.959964, places=5)
        # Chi-square df=1 at 3.841459 == 0.05
        self.assertAlmostEqual(chi2_sf(3.841459, 1), 0.05, places=4)
        # Chi-square df=2 at 5.991465 == 0.05
        self.assertAlmostEqual(chi2_sf(5.991465, 2), 0.05, places=4)

    def test_vanderweele_e_value_exact_formula(self) -> None:
        # For RR = 2.0, exact E-value = 2 + sqrt(2) = 3.414 -> 3.41
        e_pt, e_ci = vanderweele_e_value(2.0, 1.5, 2.7)
        self.assertAlmostEqual(e_pt, 3.41, places=2)
        self.assertAlmostEqual(e_ci, 2.37, places=2)
        # Protective HR = 0.50 -> RR* = 2.0 -> E = 3.41
        e_pt2, e_ci2 = vanderweele_e_value(0.50, 0.30, 1.10)
        self.assertAlmostEqual(e_pt2, 3.41, places=2)
        self.assertEqual(e_ci2, 1.0)

    def test_vanderweele_e_value_null_and_monotonicity(self) -> None:
        e_null, e_ci_null = vanderweele_e_value(1.0, 0.8, 1.25)
        self.assertEqual(e_null, 1.0)
        self.assertEqual(e_ci_null, 1.0)
        e_mod, _ = vanderweele_e_value(1.5, 1.1, 2.0)
        e_strong, _ = vanderweele_e_value(3.0, 2.0, 4.5)
        self.assertGreater(e_strong, e_mod)
        self.assertGreater(e_mod, 1.0)


class TestSurvivalAndCausalEngine(unittest.TestCase):
    def test_exact_textbook_kaplan_meier(self) -> None:
        # 4 patients: events at t=2, t=6; censored at t=4, t=10
        recs = [
            PatientRecord("1", 2.0, 1, 1, 60, 0, 2.0, 0),
            PatientRecord("2", 4.0, 0, 1, 60, 0, 2.0, 0),
            PatientRecord("3", 6.0, 1, 1, 60, 0, 2.0, 0),
            PatientRecord("4", 10.0, 0, 1, 60, 0, 2.0, 0),
        ]
        km = fit_kaplan_meier(recs, "Test", tau=10.0)
        # S(2)=3/4=0.75, S(6)=0.75*(1/2)=0.375 -> median=6.0
        self.assertEqual(km.median_survival, 6.0)
        self.assertAlmostEqual(km.points[-1].survival, 0.375, places=3)

    def test_simpsons_paradox_reversal_on_confounded_oncology_cohort(self) -> None:
        p = CLINICAL_PRESETS["oncology_confounded"]
        surv = run_survival_analysis(p.records, dataset_name=p.name)
        causal = run_causal_iptw_audit(p.records, dataset_name=p.name)

        # Unadjusted naive HR must look HARMFUL (> 1.0) due to confounding by indication!
        self.assertGreater(causal.naive_hr, 1.05)
        # IPTW Causal HR must flip to PROTECTIVE (< 0.80) matching true causal effect!
        self.assertLess(causal.iptw_hr, 0.80)
        self.assertTrue(causal.simpson_paradox_detected)
        # Covariate balance must dramatically improve after IPTW
        self.assertGreater(causal.max_smd_before, 0.40)
        self.assertLess(causal.max_smd_after, 0.12)
        self.assertGreater(causal.e_value_point, 1.8)
        # Multivariable Cox must also recover protective treatment HR (< 0.75) with good C-index
        treat_cov = surv.cox_multivariable.covariates[0]
        self.assertLess(treat_cov.hazard_ratio, 0.75)
        self.assertGreater(surv.cox_multivariable.concordance_index, 0.65)

    def test_csv_upload_parser(self) -> None:
        lines = ["time,event,treatment,age,stage_high,biomarker,comorbidity"]
        for i in range(20):
            lines.append(f"{5.0 + i},{i % 2},{i % 2},{55 + i % 10},{i % 2},{3.0 + (i % 3)},0")
        name, recs = parse_survival_csv("\n".join(lines))
        self.assertEqual(len(recs), 20)
        self.assertIn("20", name)

    def test_invalid_csv_rejected(self) -> None:
        with self.assertRaises(ValueError):
            parse_survival_csv("col_a,col_b\n1,2\n")

    def test_all_clinical_presets_invariants_and_ci_bounds(self) -> None:
        for pid, preset in CLINICAL_PRESETS.items():
            surv = run_survival_analysis(preset.records, dataset_name=preset.name)
            causal = run_causal_iptw_audit(preset.records, dataset_name=preset.name)
            # Survival curves must be monotonically non-increasing and bounded in [0, 1]
            for km in (surv.km_treat, surv.km_control):
                vals = [pt.survival for pt in km.points]
                self.assertTrue(all(vals[i] >= vals[i + 1] - 1e-9 for i in range(len(vals) - 1)), pid)
                for pt in km.points:
                    self.assertGreaterEqual(pt.ci_lower, 0.0, pid)
                    self.assertLessEqual(pt.ci_upper, 1.0, pid)
                    self.assertLessEqual(pt.ci_lower, pt.survival + 1e-6, pid)
                    self.assertGreaterEqual(pt.ci_upper, pt.survival - 1e-6, pid)
            self.assertGreater(causal.effective_sample_size_treat, 5.0, pid)
            self.assertGreater(causal.effective_sample_size_ctrl, 5.0, pid)
            self.assertGreaterEqual(causal.e_value_point, 1.0, pid)
            self.assertGreater(surv.cox_multivariable.concordance_index, 0.50, pid)

    def test_crossing_hazards_rmst_positive_benefit(self) -> None:
        p = CLINICAL_PRESETS["checkpoint_crossing"]
        surv = run_survival_analysis(p.records, dataset_name=p.name)
        self.assertGreater(surv.rmst.rmst_treat, surv.rmst.rmst_control)
        self.assertGreater(surv.rmst.diff_months, 0.0)
        self.assertLess(surv.rmst.p_value, 0.01)

    def test_balanced_cardio_rct_no_false_simpsons_paradox(self) -> None:
        p = CLINICAL_PRESETS["cardio_rct"]
        causal = run_causal_iptw_audit(p.records, dataset_name=p.name)
        self.assertFalse(causal.simpson_paradox_detected)
        self.assertLess(causal.max_smd_after, 0.15)


class TestAdaptiveTrialAndForensics(unittest.TestCase):
    def test_bayesian_adaptive_trial_saves_sample_size_and_patients(self) -> None:
        prob = posterior_prob_treat_beats_ctrl(30, 20, 15, 35)
        self.assertGreater(prob, 0.99)
        rep = run_adaptive_trial_simulation(
            p_control=0.30, p_treat=0.55, max_n=220, n_looks=5, mode="bayesian_rar", n_simulations=120
        )
        self.assertGreater(rep.empirical_power_h1, 75.0)
        self.assertLess(rep.empirical_alpha_h0, 12.0)
        self.assertGreater(rep.patients_on_superior_arm_pct, 52.0)
        self.assertGreater(rep.sample_size_saved_pct, 5.0)

    def test_bh_fdr_and_p_curve_distinguish_genuine_vs_phacked(self) -> None:
        gen = run_forensics_audit(panel_id="genuine_oncology")
        phk = run_forensics_audit(panel_id="phacked_lab")
        self.assertEqual(gen.p_curve.risk_flag, "genuine")
        self.assertEqual(phk.p_curve.risk_flag, "suspicious")
        self.assertGreater(phk.p_curve.bump_04_05_pct, 40.0)
        # Verify monotonicity of BH q-values sorted by raw p
        qs = [r.bh_fdr_q for r in gen.rows]
        self.assertTrue(all(qs[i] <= qs[i + 1] + 1e-12 for i in range(len(qs) - 1)))
        # Optional stopping must inflate FPR monotonically
        self.assertGreater(gen.optional_stopping[-1].empirical_fpr_pct, gen.optional_stopping[0].empirical_fpr_pct)

    def test_multiplicity_ordering_raw_bh_holm_bonferroni_and_power(self) -> None:
        gen = run_forensics_audit(panel_id="genuine_oncology")
        for r in gen.rows:
            self.assertLessEqual(r.raw_p, r.bh_fdr_q + 1e-12)
            self.assertLessEqual(r.bh_fdr_q, r.holm_p + 1e-12)
            self.assertLessEqual(r.holm_p, r.bonferroni_p + 1e-12)
            self.assertLessEqual(r.bonferroni_p, 1.0 + 1e-12)
        # Schoenfeld required events must increase sharply as HR approaches 1.0
        self.assertGreaterEqual(len(gen.power_curve), 4)
        self.assertGreater(gen.power_curve[-1].events_required, gen.power_curve[0].events_required)
        self.assertGreater(gen.power_curve[-1].total_patients_required, gen.power_curve[0].total_patients_required)


class TestAPIAndCLI(unittest.TestCase):
    def test_web_api_and_cli_subcommands(self) -> None:
        meta = get_metadata_payload()
        self.assertEqual(len(meta["presets"]), 4)

        s1, r1 = handle_api_post("/api/cohort", {"preset": "oncology_confounded"})
        self.assertEqual(s1, 200)
        self.assertTrue(r1["causal"]["simpson_paradox_detected"])

        s2, r2 = handle_api_post("/api/adaptive", {"p_control": 0.32, "p_treat": 0.52, "n_simulations": 80})
        self.assertEqual(s2, 200)
        self.assertIn("adaptive", r2)

        s3, r3 = handle_api_post("/api/forensics", {"panel": "phacked_lab"})
        self.assertEqual(s3, 200)
        self.assertEqual(r3["forensics"]["p_curve"]["risk_flag"], "suspicious")

        for argv in [
            ["survival", "--preset", "checkpoint_crossing"],
            ["causal", "--preset", "oncology_confounded"],
            ["adaptive", "--max-n", "120"],
            ["forensics", "--panel", "genuine_oncology"],
        ]:
            buf = io.StringIO()
            with redirect_stdout(buf):
                self.assertEqual(cli_main(argv), 0)
            self.assertTrue(buf.getvalue().strip())


if __name__ == "__main__":
    unittest.main()
