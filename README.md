# CausalSurv

[![Live Demo](https://img.shields.io/badge/▶_Live_Demo-emiresti.github.io/causalsurv-f59e0b?style=for-the-badge&labelColor=0b1022)](https://emiresti.github.io/causalsurv/) [![CI](https://github.com/emiresti/causalsurv/actions/workflows/ci.yml/badge.svg)](https://github.com/emiresti/causalsurv/actions/workflows/ci.yml) [![Tests](https://img.shields.io/badge/unit%20tests-14%2F14%20passing-10b981.svg)](tests/test_causalsurv.py)

**Causal Survival Biostatistics Studio: Exact Kaplan-Meier / Cox PH / RMST, Propensity-Score IPTW Confounding Auditor (Love Plot & E-Value), Bayesian Adaptive Clinical Trials & Simonsohn P-Curve Forensics**

> Unites the 4 pillars of modern clinical biostatistics in one zero-dependency Python package & interactive WebAssembly (Pyodide) laboratory—no R, no `lifelines`, no `scipy` install required.

<p align="center">
  <a href="https://emiresti.github.io/causalsurv/">
    <img src="docs/preview.png" alt="CausalSurv Live Biostatistics Studio — Simpson's Paradox IPTW Reversal, Kaplan-Meier 95% CI & Cox Forest Plot" width="100%" />
  </a>
</p>

---

## Key Capabilities

### 1. Exact Survival Biostatistics Engine (`survival.py`)
- **Kaplan-Meier Curves** with exact **Greenwood log-log 95% Confidence Bands**, median survival, censoring ticks, and number-at-risk tracking.
- **Mantel-Cox Log-Rank Test** ($\chi^2$, exact $p$) + **Restricted Mean Survival Time (RMST)** with Greenwood SEs for crossing-hazard immunotherapy trials where single Hazard Ratios break down.
- **Multivariable Cox Proportional Hazards Regression** solved from scratch via exact **Newton-Raphson Partial Likelihood maximization** (Breslow ties) with Hessian standard errors, **Forest Plot** (`HR`, `95% CI`, `p`), **Harrell's C-index**, and **Schoenfeld PH assumption check**.

### 2. Counterfactual Causal Inference & Simpson's Paradox Auditor (`causal.py`)
- Fits **Logistic Regression Propensity Scores** $e(X) = P(T=1 \mid X)$ via Newton-Raphson IRLS and computes **Stabilized IPTW weights** with Kish Effective Sample Size.
- Renders a **Covariate Balance Love Plot** (Standardized Mean Differences *before vs. after* IPTW against the `SMD < 0.10` balance line) and a **Propensity Overlap Histogram**.
- Automatically flags **Confounding by Indication / Simpson's Paradox** (where naive Kaplan-Meier makes a life-saving drug appear harmful while IPTW uncovers the true causal survival benefit) and computes exact **VanderWeele & Ding (2017) E-Values** for unmeasured confounding sensitivity.

### 3. Bayesian Adaptive Clinical Trial & Group-Sequential Arena (`adaptive.py`)
- Simulates **Bayesian Beta-Binomial Thompson-Sampling Response-Adaptive Randomization (RAR)** with **O'Brien-Fleming Group-Sequential Stopping Boundaries** (`early efficacy` & `futility`).
- Evaluates live Monte Carlo operating characteristics: **Statistical Power ($H_1$)**, **Type-I Error ($\alpha$ under $H_0$)**, **Expected Sample Size Saved (%)**, **Patients Spared Inferior Arm**, and exact posterior Beta densities.

### 4. Multiplicity, P-Curve P-Hacking Forensics & Schoenfeld Power (`forensics.py`)
- Adjusts biomarker $p$-value panels side-by-side via **Bonferroni**, **Holm-Bonferroni**, and **Benjamini-Hochberg FDR ($q$-values)**.
- Runs **Simonsohn, Nelson & Simmons (2014) P-Curve Stouffer $Z$ Forensics** to distinguish genuine biological effects from borderline `0.04–0.05` P-hacking / selective reporting.
- Demonstrates **Optional-Stopping False-Positive Inflation** and computes exact **Schoenfeld (1983) Survival Trial Sample Size & Power Curves**.

---

## Quick Start

```bash
git clone https://github.com/emiresti/causalsurv.git
cd causalsurv
pip install -e .

# Launch the interactive Biostatistics Web Studio
causalsurv serve --open
```

### CLI Examples

```bash
# Exact Kaplan-Meier, Log-Rank, RMST & Multivariable Cox PH on confounded lung cancer registry
causalsurv survival --preset oncology_confounded

# Reveal Simpson's Paradox with IPTW Propensity Causal Weighting & VanderWeele E-Value
causalsurv causal --preset oncology_confounded

# Simulate Bayesian Thompson-Sampling Adaptive Phase II/III Trial
causalsurv adaptive --p-control 0.32 --p-treat 0.52 --max-n 240 --looks 5

# Audit a suspected P-hacked biomarker literature panel with BH-FDR & P-Curve
causalsurv forensics --panel phacked_lab
```

## Scientific References
- **Kaplan-Meier & Cox PH:** Kaplan & Meier (1958), *JASA*; Cox (1972), *JRSS-B*.
- **RMST:** Royston & Parmar (2013), *BMC Med. Res. Methodol.*
- **IPTW & E-Values:** Cole & Hernán (2008), *Am. J. Epidemiol.*; VanderWeele & Ding (2017), *Ann. Intern. Med.*
- **Group-Sequential & Adaptive Trials:** O'Brien & Fleming (1979), *Biometrics*; Berry (2006), *Nat. Rev. Drug Discov.*
- **FDR & P-Curve Forensics:** Benjamini & Hochberg (1995), *JRSS-B*; Simonsohn, Nelson & Simmons (2014), *JEP:G*; Schoenfeld (1983), *Biometrics*.

## License
MIT License — Copyright (c) 2026 Muhammed Emir Esti
