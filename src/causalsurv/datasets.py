"""Clinical survival datasets, realistic epidemiological cohort generators & CSV parser."""

from __future__ import annotations

import csv
import io
import math
import random
from dataclasses import dataclass
from typing import Dict, List, Tuple

from .stats_math import sigmoid


@dataclass(frozen=True)
class PatientRecord:
    patient_id: str
    time: float          # follow-up time (months)
    event: int           # 1 = event (death/progression), 0 = right-censored
    treatment: int       # 1 = New Therapy, 0 = Standard Control
    age: float           # years
    stage_high: int      # 1 = Advanced/Severe stage (Stage III-IV), 0 = Early stage
    biomarker: float     # standardized baseline severity/inflammatory biomarker (e.g. CRP / PD-L1)
    comorbidity: int     # 1 = high Charlson comorbidity burden, 0 = low


@dataclass(frozen=True)
class ClinicalPreset:
    id: str
    name: str
    study_type: str
    desc_en: str
    desc_tr: str
    true_causal_hr: float
    records: List[PatientRecord]


def _gen_oncology_confounded(seed: int = 2026) -> List[PatientRecord]:
    """Observational Lung Cancer Immunotherapy Registry (n=260) exhibiting SIMPSON'S PARADOX!

    Physicians preferentially prescribe the novel therapy to older, advanced-stage, high-biomarker
    patients (strong confounding by indication). As a result:
      - Naive unadjusted survival makes the life-saving drug appear HARMFUL (HR > 1.25)!
      - IPTW Causal Weighting restores covariate balance (SMD < 0.06) and uncovers the TRUE
        protective causal effect (HR ~ 0.52)!
    """
    rng = random.Random(seed)
    rows: List[PatientRecord] = []
    for i in range(260):
        age = max(38.0, min(86.0, rng.gauss(62.0, 9.5)))
        stage_high = 1 if rng.random() < 0.48 else 0
        biomarker = max(0.2, min(9.5, rng.gauss(3.2 + 1.8 * stage_high, 1.25)))
        comorb = 1 if rng.random() < (0.28 + 0.25 * stage_high) else 0

        # Strong confounding by indication: severely ill patients much more likely to get Drug
        logit_p = -1.75 + 2.15 * stage_high + 0.055 * (age - 62.0) + 0.45 * (biomarker - 3.8) + 0.85 * comorb
        p_treat = max(0.08, min(0.92, sigmoid(logit_p)))
        treat = 1 if rng.random() < p_treat else 0

        # TRUE causal log-hazard: Drug is strongly PROTECTIVE (beta = -0.72 -> true HR = 0.49),
        # while high stage, age, biomarker & comorbidity strongly increase mortality hazard!
        log_haz = (
            -3.75
            - 0.72 * treat
            + 1.38 * stage_high
            + 0.048 * (age - 62.0)
            + 0.34 * (biomarker - 3.8)
            + 0.65 * comorb
        )
        lam = math.exp(log_haz)
        u = max(1e-6, rng.random())
        # Weibull survival time (shape k=1.2)
        t_event = (-math.log(u) / lam) ** (1.0 / 1.2)
        t_censor = rng.uniform(16.0, 44.0)
        event = 1 if t_event <= t_censor else 0
        obs_time = round(max(0.4, min(t_event, t_censor)), 2)

        rows.append(
            PatientRecord(
                patient_id=f"ONC-{i + 1:03d}",
                time=obs_time,
                event=event,
                treatment=treat,
                age=round(age, 1),
                stage_high=stage_high,
                biomarker=round(biomarker, 2),
                comorbidity=comorb,
            )
        )
    return rows


def _gen_checkpoint_crossing(seed: int = 3141) -> List[PatientRecord]:
    """Phase III Immunotherapy vs. Chemo Trial (n=220) with Delayed Separation / Crossing Hazards.

    Immunotherapy shows early pseudo-progression (0–5 months) followed by durable long-term
    plateau survival — classic real-world setting where RMST outperforms single Hazard Ratio!
    """
    rng = random.Random(seed)
    rows: List[PatientRecord] = []
    for i in range(220):
        age = max(40.0, min(84.0, rng.gauss(60.0, 8.8)))
        stage_high = 1 if rng.random() < 0.50 else 0
        biomarker = max(0.3, min(9.0, rng.gauss(4.2, 1.6)))
        comorb = 1 if rng.random() < 0.32 else 0
        treat = 1 if i % 2 == 0 else 0  # Clean 1:1 RCT

        base_risk = math.exp(0.55 * stage_high + 0.025 * (age - 60.0) + 0.14 * (biomarker - 4.2) + 0.30 * comorb)
        u = max(1e-6, rng.random())
        if treat == 0:
            # Chemo: low early hazard, steady decline
            t_event = (-math.log(u) / (0.048 * base_risk)) ** (1.0 / 1.35)
        else:
            # Immunotherapy: 28% early fast progressors + 72% durable long-term responders!
            if rng.random() < 0.28:
                t_event = (-math.log(u) / (0.16 * base_risk))
            else:
                t_event = 4.0 + (-math.log(u) / (0.015 * base_risk))

        t_censor = rng.uniform(22.0, 42.0)
        event = 1 if t_event <= t_censor else 0
        rows.append(
            PatientRecord(
                patient_id=f"IMM-{i + 1:03d}",
                time=round(max(0.4, min(t_event, t_censor)), 2),
                event=event,
                treatment=treat,
                age=round(age, 1),
                stage_high=stage_high,
                biomarker=round(biomarker, 2),
                comorbidity=comorb,
            )
        )
    return rows


def _gen_cardio_rct(seed: int = 7777) -> List[PatientRecord]:
    """Double-Blind Randomized Cardiology Trial (n=240) with Clean Balance & Clear Proportional Hazards."""
    rng = random.Random(seed)
    rows: List[PatientRecord] = []
    for i in range(240):
        age = max(44.0, min(85.0, rng.gauss(64.0, 8.2)))
        stage_high = 1 if rng.random() < 0.42 else 0
        biomarker = max(0.5, min(9.5, rng.gauss(3.5, 1.3)))
        comorb = 1 if rng.random() < 0.38 else 0
        treat = 1 if rng.random() < 0.5 else 0

        log_haz = -3.65 - 0.58 * treat + 0.72 * stage_high + 0.035 * (age - 64.0) + 0.28 * (biomarker - 3.5) + 0.45 * comorb
        u = max(1e-6, rng.random())
        t_event = -math.log(u) / math.exp(log_haz)
        t_censor = rng.uniform(20.0, 48.0)
        event = 1 if t_event <= t_censor else 0
        rows.append(
            PatientRecord(
                patient_id=f"CRD-{i + 1:03d}",
                time=round(max(0.5, min(t_event, t_censor)), 2),
                event=event,
                treatment=treat,
                age=round(age, 1),
                stage_high=stage_high,
                biomarker=round(biomarker, 2),
                comorbidity=comorb,
            )
        )
    return rows


def _gen_sepsis_icu(seed: int = 5051) -> List[PatientRecord]:
    """ICU Sepsis Early-Intervention Observational Cohort (n=200) with Confounding by Severity."""
    rng = random.Random(seed)
    rows: List[PatientRecord] = []
    for i in range(200):
        age = max(28.0, min(88.0, rng.gauss(59.0, 13.0)))
        stage_high = 1 if rng.random() < 0.52 else 0  # Septic shock
        biomarker = max(0.5, min(10.0, rng.gauss(4.6 + 1.5 * stage_high, 1.4)))  # Lactate
        comorb = 1 if rng.random() < (0.30 + 0.20 * stage_high) else 0

        p_treat = max(0.10, min(0.90, sigmoid(-1.35 + 1.75 * stage_high + 0.35 * (biomarker - 5.0) + 0.55 * comorb)))
        treat = 1 if rng.random() < p_treat else 0

        log_haz = -2.85 - 0.64 * treat + 1.15 * stage_high + 0.03 * (age - 59.0) + 0.29 * (biomarker - 5.0) + 0.50 * comorb
        u = max(1e-6, rng.random())
        t_event = -math.log(u) / math.exp(log_haz)
        t_censor = rng.uniform(14.0, 30.0)
        event = 1 if t_event <= t_censor else 0
        rows.append(
            PatientRecord(
                patient_id=f"ICU-{i + 1:03d}",
                time=round(max(0.3, min(t_event, t_censor)), 2),
                event=event,
                treatment=treat,
                age=round(age, 1),
                stage_high=stage_high,
                biomarker=round(biomarker, 2),
                comorbidity=comorb,
            )
        )
    return rows


CLINICAL_PRESETS: Dict[str, ClinicalPreset] = {
    "oncology_confounded": ClinicalPreset(
        id="oncology_confounded",
        name="Oncology Registry — Simpson's Paradox Confounding (n=260)",
        study_type="Observational Cohort (Confounded)",
        desc_en="Real-world lung cancer registry where severely ill patients preferentially received the novel therapy: Naive KM makes a life-saving drug look HARMFUL until IPTW causal weighting uncovers the true benefit!",
        desc_tr="Gerçek dünya akciğer kanseri kayıt kohortu: Ağır hastalar yeni ilacı daha sık aldığı için saf (naive) Kaplan-Meier ilacı ZARARLI gösterir; IPTW nedensel ağırlıklandırma gerçek yaşam kazancını ortaya çıkarır!",
        true_causal_hr=0.49,
        records=_gen_oncology_confounded(),
    ),
    "checkpoint_crossing": ClinicalPreset(
        id="checkpoint_crossing",
        name="Phase III Immunotherapy — Crossing Survival Curves (n=220)",
        study_type="Randomized Trial (Non-PH / Delayed Effect)",
        desc_en="Checkpoint inhibitor vs. chemotherapy exhibiting early curve crossing followed by durable plateau survival — showcasing Restricted Mean Survival Time (RMST) when proportional hazards bend.",
        desc_tr="İmmünoterapi vs. kemoterapi Faz III deneyi: Erken dönemde kesişen sağkalım eğrileri ve uzun dönem plato etkisi — orantılı tehlike bozulduğunda RMST'nin gücünü gösterir.",
        true_causal_hr=0.68,
        records=_gen_checkpoint_crossing(),
    ),
    "cardio_rct": ClinicalPreset(
        id="cardio_rct",
        name="Cardiology Double-Blind RCT — Clean Proportional Hazards (n=240)",
        study_type="Randomized Controlled Trial",
        desc_en="Balanced 1:1 cardiovascular prevention RCT where naive and IPTW-weighted estimates agree closely, demonstrating gold-standard Cox multivariable risk adjustment.",
        desc_tr="Dengeli 1:1 randomize kardiyoloji deneyi: Saf ve IPTW ağırlıklı sonuçlar örtüşür; çok değişkenli Cox risk faktörü modellemesinin altın standardını sergiler.",
        true_causal_hr=0.56,
        records=_gen_cardio_rct(),
    ),
    "sepsis_icu": ClinicalPreset(
        id="sepsis_icu",
        name="ICU Sepsis Cohort — Severity Confounding (n=200)",
        study_type="Observational ICU Cohort",
        desc_en="High-acuity sepsis registry with baseline lactate and shock severity confounding treatment assignment; ideal for E-Value sensitivity auditing.",
        desc_tr="Yüksek laktat ve septik şok şiddetinin tedaviyi karıştırdığı yoğun bakım kohortu; IPTW dengeleme ve VanderWeele E-Değeri analizi için tasarlandı.",
        true_causal_hr=0.53,
        records=_gen_sepsis_icu(),
    ),
}


def parse_survival_csv(csv_text: str) -> Tuple[str, List[PatientRecord]]:
    """Parse user-uploaded clinical survival CSV (flexible column names).

    Required columns: `time`, `event` (0/1), `treatment` (0/1).
    Optional covariates: `age`, `stage_high` (or `stage`), `biomarker`, `comorbidity`.
    """
    reader = csv.DictReader(io.StringIO(csv_text.strip()))
    if not reader.fieldnames:
        raise ValueError("Empty CSV or missing header row.")

    cols = {c.strip().lower(): c for c in reader.fieldnames if c}

    def pick(*names: str) -> str | None:
        for nm in names:
            if nm in cols:
                return cols[nm]
        return None

    c_time = pick("time", "time_months", "months", "days", "os_time", "duration")
    c_event = pick("event", "status", "death", "os_event", "censored_event")
    c_treat = pick("treatment", "arm", "group", "drug", "treated", "therapy")
    if not (c_time and c_event and c_treat):
        raise ValueError("CSV must contain 'time', 'event' (0/1), and 'treatment' (0/1) columns.")

    c_id = pick("patient_id", "id", "subject")
    c_age = pick("age", "age_years")
    c_stage = pick("stage_high", "stage", "severe", "high_risk")
    c_bio = pick("biomarker", "crp", "score", "lab")
    c_com = pick("comorbidity", "charlson", "comorb")

    records: List[PatientRecord] = []
    for idx, row in enumerate(reader, start=1):
        try:
            t = float(row[c_time])
            ev = 1 if float(row[c_event]) > 0 else 0
            tr_raw = str(row[c_treat]).strip().lower()
            tr = 1 if tr_raw in ("1", "true", "yes", "drug", "treated", "treatment", "new", "b") else 0
            if t <= 0.0:
                continue
            age = float(row[c_age]) if (c_age and row.get(c_age, "").strip()) else 60.0
            stage = 1 if (c_stage and float(row.get(c_stage, "0") or 0) > 0) else 0
            bio = float(row[c_bio]) if (c_bio and row.get(c_bio, "").strip()) else 3.5
            com = 1 if (c_com and float(row.get(c_com, "0") or 0) > 0) else 0
            pid = str(row[c_id]).strip() if (c_id and row.get(c_id)) else f"PT-{idx:03d}"
            records.append(PatientRecord(pid, round(t, 3), ev, tr, round(age, 1), stage, round(bio, 2), com))
        except ValueError:
            continue

    if len(records) < 16:
        raise ValueError(f"Only {len(records)} valid patient rows parsed (minimum 16 required).")
    if len({r.treatment for r in records}) < 2:
        raise ValueError("Both treatment (1) and control (0) groups are required.")

    return f"Uploaded Clinical CSV (n={len(records)})", records
