/* CausalSurv — Interactive Survival, IPTW Causal Inference, Bayesian Adaptive & Forensics Studio */

const I18N = {
  tr: {
    subtitle: "Tam Kaplan-Meier / Cox PH, IPTW Nedensel Karıştırıcı Denetçisi, Bayesyen Uyarlanabilir Deneyler & P-Curve",
    dlSampleCsv: "⬇ Örnek CSV",
    exportReport: "📄 Biyoistatistik Raporu",
    presetLabel: "Klinik Kohort Veri Seti",
    tauLabel: "RMST Ufku τ (Ay)",
    uploadLabel: "Kendi Klinik Sağkalım CSV Dosyanı Yükle",
    uploadCsv: "📁 Hasta CSV Yükle",
    kpiCohort: "Hasta & Olay Sayısı",
    kpiNaive: "Düzeltilmemiş (Saf) HR",
    kpiCausal: "Nedensel IPTW HR",
    kpiEvalue: "VanderWeele E-Değeri",
    kpiCox: "Çok Değişkenli Cox C-İndeksi",
    tabSurvival: "1. Sağkalım Eğrileri & Cox Orman Grafiği",
    tabCausal: "2. Nedensel IPTW & Love Plot",
    tabAdaptive: "3. Bayesyen Uyarlanabilir Deney",
    tabForensics: "4. FDR, P-Curve & Güç Denetimi",
    kmTitle: "Kaplan-Meier Sağkalım Eğrileri (%95 Greenwood GA)",
    kmSub: "Saf KM ile IPTW Nedensel KM arasında geçiş yaparak karıştırıcı yanlılığının anında nasıl düzeldiğini izle.",
    forestTitle: "Çok Değişkenli Cox Orantılı Tehlikeler Orman Grafiği",
    forestSub: "Yaş, evre, biyobelirteç ve komorbidite için düzeltilmiş tam Newton-Raphson Cox HR tahminleri (HR < 1 = koruyucu).",
    loveTitle: "Değişken Dengeleme Love Grafiği (IPTW Öncesi vs. Sonrası SMD)",
    loveSub: "Kırmızı daireler = ham dengesizlik; Yeşil elmaslar = stabilize IPTW sonrası. Kesikli çizgi = SMD 0.10 altın standardı.",
    overlapTitle: "Eğilim Skoru (Propensity Score) Örtüşme Grafiği",
    overlapSub: "Tedavi (turkuaz) ve Kontrol (sarı) grupları arasında nedensel Pozitiflik varsayımını denetler.",
    balTableTitle: "IPTW Öncesi ve Sonrası Değişken Dengeleme Tablosu",
    adpTitle: "Bayesyen Thompson-Sampling Uyarlanabilir Deney & O'Brien-Fleming Arenası",
    adpSub: "Uyarlanabilir rastgeleleştirme + erken durdurma sınırlarını klasik 1:1 deneylerle canlı Monte Carlo simülasyonuyla kıyaslar.",
    runAdpBtn: "⚡ 250 Deney Simüle Et",
    obfTitle: "O'Brien-Fleming Z-Sınırı & Ara Bakış Yörüngesi",
    postTitle: "Nihai Kesin Beta Sonsal (Posterior) Yoğunlukları",
    forTitle: "Çoklu Test (BH-FDR / Holm), Simonsohn P-Curve & Gözetleme Denetçisi",
    forSub: "Gerçek biyobelirteç keşiflerini P-hacking'den ayırır ve Schoenfeld formülüyle sağkalım deneyi örneklem büyüklüğünü hesaplar.",
    runForBtn: "🔍 Paneli Denetle",
    pcurveTitle: "Simonsohn P-Curve Dağılımı (p < 0.05)",
    peekTitle: "Veri Gözetleme (Optional Stopping) Yanlış-Pozitif Şişmesi (H₀)",
    fdrTableTitle: "Benjamini-Hochberg FDR vs. Holm vs. Bonferroni",
    powerTableTitle: "Schoenfeld Sağkalım Deneyi Örneklem Tablosu (%80 Güç, α=0.05)",
  },
  en: {
    subtitle: "Exact Kaplan-Meier / Cox PH, IPTW Causal Confounding Auditor, Bayesian Adaptive Trials & P-Curve Forensics",
    dlSampleCsv: "⬇ Sample CSV",
    exportReport: "📄 Biostat Report",
    presetLabel: "Clinical Study Cohort",
    tauLabel: "RMST Horizon τ (Months)",
    uploadLabel: "Upload Clinical Survival CSV",
    uploadCsv: "📁 Upload Patient CSV",
    kpiCohort: "Patients & Events",
    kpiNaive: "Unadjusted (Naive) HR",
    kpiCausal: "Causal IPTW HR",
    kpiEvalue: "VanderWeele E-Value",
    kpiCox: "Multivariable Cox C-Index",
    tabSurvival: "1. Survival Curves & Cox Forest Plot",
    tabCausal: "2. Causal IPTW Auditor & Love Plot",
    tabAdaptive: "3. Bayesian Adaptive Clinical Trial",
    tabForensics: "4. FDR, P-Curve & Power Forensics",
    kmTitle: "Kaplan-Meier Survival Curves (95% Greenwood CI)",
    kmSub: "Switch between Naive vs. IPTW Causal-Weighted curves to watch confounding bias vanish in real time.",
    forestTitle: "Multivariable Cox Proportional Hazards Forest Plot",
    forestSub: "Exact Newton-Raphson partial likelihood estimates adjusted for age, stage, biomarker & comorbidity (HR < 1 = protective).",
    loveTitle: "Covariate Balance Love Plot (SMD Before vs. After IPTW)",
    loveSub: "Red circles = Unadjusted imbalance; Emerald diamonds = After stabilized IPTW weighting. Dashed line = SMD 0.10 gold standard.",
    overlapTitle: "Propensity Score Overlap e(X) = P(Treatment | X)",
    overlapSub: "Checks the causal Positivity assumption across Treated (cyan) vs. Control (amber) patient distributions.",
    balTableTitle: "Pre- vs. Post-IPTW Covariate Balance Table",
    adpTitle: "Bayesian Thompson-Sampling Adaptive Trial & O'Brien-Fleming Arena",
    adpSub: "Compares adaptive allocation & interim stopping vs. rigid 1:1 RCTs via live Monte Carlo operating characteristics (Power, Type-I α, Patients Spared).",
    runAdpBtn: "⚡ Run 250-Trial MC",
    obfTitle: "O'Brien-Fleming Z-Boundary & Interim Trajectory",
    postTitle: "Final Exact Beta Posterior Densities",
    forTitle: "Multiplicity (BH-FDR / Holm), Simonsohn P-Curve & Optional-Stopping Auditor",
    forSub: "Distinguish genuine clinical biomarker discoveries from P-hacking / selective reporting and size your next survival trial with Schoenfeld's exact formula.",
    runForBtn: "🔍 Audit Panel",
    pcurveTitle: "Simonsohn P-Curve Distribution (p < 0.05)",
    peekTitle: "Optional-Stopping False-Positive Inflation (Under H₀)",
    fdrTableTitle: "Benjamini-Hochberg FDR vs. Holm vs. Bonferroni",
    powerTableTitle: "Schoenfeld Survival Trial Sample-Size Table (80% Power, α=0.05)",
  },
};

const $ = (id) => document.getElementById(id);

const state = {
  lang: "tr",
  meta: null,
  customCsv: null,
  survival: null,
  causal: null,
  adaptive: null,
  forensics: null,
  kmMode: "naive",
};

async function apiPost(path, payload) {
  const res = await fetch(path, {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify(payload),
  });
  const data = await res.json();
  if (!res.ok) throw new Error(data.error || "API error");
  return data;
}

function applyLanguage() {
  const dict = I18N[state.lang];
  document.querySelectorAll("[data-i18n]").forEach((el) => {
    const k = el.getAttribute("data-i18n");
    if (dict[k]) el.textContent = dict[k];
  });
  $("lang-tr").classList.toggle("active", state.lang === "tr");
  $("lang-en").classList.toggle("active", state.lang === "en");
  updatePresetDesc();
  if (state.forensics) renderForensicsVerdict();
}

function updatePresetDesc() {
  if (!state.meta) return;
  const p = state.meta.presets.find((x) => x.id === $("preset-select").value);
  if (p && !state.customCsv) {
    $("cohort-desc").textContent = state.lang === "tr" ? p.desc_tr : p.desc_en;
  }
}

async function init() {
  const res = await fetch("/api/meta");
  state.meta = await res.json();

  const pSel = $("preset-select");
  state.meta.presets.forEach((p) => {
    const opt = document.createElement("option");
    opt.value = p.id;
    opt.textContent = p.name;
    pSel.appendChild(opt);
  });
  pSel.value = "oncology_confounded";

  const fSel = $("panel-select");
  state.meta.forensic_panels.forEach((p) => {
    const opt = document.createElement("option");
    opt.value = p.id;
    opt.textContent = p.name;
    fSel.appendChild(opt);
  });
  fSel.value = "phacked_lab";

  bindEvents();
  applyLanguage();
  await loadCohort();
}

function bindEvents() {
  $("lang-tr").addEventListener("click", () => { state.lang = "tr"; applyLanguage(); });
  $("lang-en").addEventListener("click", () => { state.lang = "en"; applyLanguage(); });

  $("preset-select").addEventListener("change", () => {
    state.customCsv = null;
    updatePresetDesc();
    loadCohort();
  });

  $("tau-slider").addEventListener("input", () => {
    $("tau-val").textContent = `${$("tau-slider").value} mo`;
  });
  $("tau-slider").addEventListener("change", () => loadCohort(parseFloat($("tau-slider").value)));

  $("upload-csv-btn").addEventListener("click", () => $("csv-file-input").click());
  $("csv-file-input").addEventListener("change", async (e) => {
    const f = e.target.files[0];
    if (!f) return;
    state.customCsv = await f.text();
    $("cohort-desc").textContent = `Uploaded clinical survival CSV: ${f.name}`;
    await loadCohort();
  });

  $("download-sample-csv-btn").addEventListener("click", downloadSampleCsv);
  $("export-report-btn").addEventListener("click", exportBiostatReport);

  $("km-mode-naive").addEventListener("click", () => {
    state.kmMode = "naive";
    $("km-mode-naive").classList.add("active");
    $("km-mode-iptw").classList.remove("active");
    drawKmCanvas();
  });
  $("km-mode-iptw").addEventListener("click", () => {
    state.kmMode = "iptw";
    $("km-mode-iptw").classList.add("active");
    $("km-mode-naive").classList.remove("active");
    drawKmCanvas();
  });

  $("run-adp-btn").addEventListener("click", runAdaptiveArena);
  $("run-for-btn").addEventListener("click", runForensics);
  $("panel-select").addEventListener("change", runForensics);

  document.querySelectorAll(".tab-btn").forEach((btn) => {
    btn.addEventListener("click", () => {
      const t = btn.dataset.tab;
      document.querySelectorAll(".tab-btn").forEach((b) => b.classList.toggle("active", b === btn));
      document.querySelectorAll(".tab-panel").forEach((p) => p.classList.toggle("active", p.id === `tab-${t}`));
      if (t === "survival") { drawKmCanvas(); drawForestPlot(); }
      if (t === "causal") { drawLovePlot(); drawOverlapPlot(); }
      if (t === "adaptive" && !state.adaptive) runAdaptiveArena();
      if (t === "forensics" && !state.forensics) runForensics();
    });
  });

  document.querySelectorAll(".png-btn").forEach((btn) => {
    btn.addEventListener("click", () => {
      const c = $(btn.dataset.canvas);
      if (!c) return;
      const a = document.createElement("a");
      a.download = `${btn.dataset.name}.png`;
      a.href = c.toDataURL("image/png");
      a.click();
    });
  });
}

/* ---------------- COHORT SURVIVAL & CAUSAL IPTW ---------------- */

async function loadCohort(tau = null) {
  $("cohort-status").textContent = "Estimating Cox & IPTW...";
  try {
    const payload = state.customCsv
      ? { csv_text: state.customCsv, tau }
      : { preset: $("preset-select").value, tau };
    const data = await apiPost("/api/cohort", payload);
    state.survival = data.survival;
    state.causal = data.causal;
    $("tau-val").textContent = `${data.survival.rmst.tau_horizon} mo`;
    $("tau-slider").value = Math.round(data.survival.rmst.tau_horizon);

    updateCohortKPIs();
    renderParadoxBanner();
    drawKmCanvas();
    drawForestPlot();
    renderCoxTable();
    renderCausalPanel();
    drawLovePlot();
    drawOverlapPlot();
    $("cohort-status").textContent = `✓ n=${data.survival.n_total} solved`;
  } catch (err) {
    $("cohort-status").textContent = `Error: ${err.message}`;
  }
}

function updateCohortKPIs() {
  const s = state.survival, c = state.causal;
  $("kpi-n").textContent = `n = ${s.n_total}`;
  $("kpi-events").textContent = `${s.total_events} events • Treat ${s.n_treat} / Ctrl ${s.n_control}`;

  $("kpi-naive-hr").textContent = `HR ${c.naive_hr.toFixed(2)}`;
  $("kpi-naive-hr").className = "kpi-val " + (c.naive_hr > 1.0 ? "bad" : "good");
  $("kpi-naive-p").textContent = `95% CI ${c.naive_ci[0]}–${c.naive_ci[1]} (p=${c.naive_p})`;

  $("kpi-iptw-hr").textContent = `HR ${c.iptw_hr.toFixed(2)}`;
  $("kpi-iptw-hr").className = "kpi-val " + (c.iptw_hr < 1.0 ? "good" : "warn");
  $("kpi-iptw-p").textContent = `95% CI ${c.iptw_ci[0]}–${c.iptw_ci[1]} (p=${c.iptw_p})`;

  $("kpi-evalue").textContent = `E = ${c.e_value_point}`;
  $("kpi-smd").textContent = `Max SMD: ${c.max_smd_before.toFixed(2)} → ${c.max_smd_after.toFixed(2)}`;

  $("kpi-cindex").textContent = `${s.cox_multivariable.concordance_index.toFixed(3)}`;
  $("kpi-rmst").textContent = `RMST Δ ${s.rmst.diff_months >= 0 ? "+" : ""}${s.rmst.diff_months} mo • PH ${s.cox_multivariable.ph_assumption_ok ? "OK" : "Non-PH"}`;
}

function renderParadoxBanner() {
  const c = state.causal;
  const el = $("paradox-alert");
  if (!c.simpson_paradox_detected) {
    el.classList.add("hidden");
    return;
  }
  el.classList.remove("hidden");
  el.innerHTML = state.lang === "tr"
    ? `<strong>⚠️ SİMPSON PARADOKSU / ENDİKASYON KARIŞTIRMASI TESPİT EDİLDİ!</strong> Düzeltilmemiş (Saf) analiz ilacı <strong>ZARARLI (HR ${c.naive_hr})</strong> gösteriyor; ancak IPTW nedensel ağırlıklandırma ile gerçek <strong>KORUYUCU ETKİ (HR ${c.iptw_hr}, p=${c.iptw_p})</strong> ortaya çıkıyor! Sağdaki <code>IPTW Causal KM</code> butonuna tıkla.`
    : `<strong>⚠️ SIMPSON'S PARADOX / CONFOUNDING BY INDICATION DETECTED!</strong> Naive survival falsely flags this therapy as <strong>HARMFUL (HR ${c.naive_hr})</strong>, whereas Stabilized IPTW uncovers the true <strong>PROTECTIVE CAUSAL EFFECT (HR ${c.iptw_hr}, p=${c.iptw_p})</strong>! Toggle <code>IPTW Causal KM</code> below to see the flip.`;
}

function drawKmCanvas() {
  if (!state.survival || !state.causal) return;
  const isIptw = state.kmMode === "iptw";
  const kmT = isIptw ? state.causal.km_treat_iptw : state.survival.km_treat;
  const kmC = isIptw ? state.causal.km_control_iptw : state.survival.km_control;
  const lr = isIptw ? state.causal.log_rank_iptw : state.survival.log_rank;
  const tau = state.survival.rmst.tau_horizon;

  const canvas = $("km-canvas");
  const ctx = canvas.getContext("2d");
  const W = canvas.width, H = canvas.height;
  ctx.clearRect(0, 0, W, H);
  const pad = { l: 48, r: 22, t: 28, b: 38 };
  const pw = W - pad.l - pad.r, ph = H - pad.t - pad.b;

  const maxT = Math.max(10, ...kmT.points.map((p) => p.time), ...kmC.points.map((p) => p.time));
  const xOf = (t) => pad.l + (t / maxT) * pw;
  const yOf = (s) => pad.t + (1 - s) * ph;

  // Grid
  ctx.strokeStyle = "#192642";
  [0, 0.25, 0.5, 0.75, 1.0].forEach((s) => {
    const y = yOf(s);
    ctx.beginPath(); ctx.moveTo(pad.l, y); ctx.lineTo(W - pad.r, y); ctx.stroke();
    ctx.fillStyle = "#7a90b5"; ctx.font = "10px monospace";
    ctx.fillText(`${Math.round(s * 100)}%`, 8, y + 3);
  });

  // RMST horizon vertical dashed line
  ctx.strokeStyle = "rgba(245, 158, 11, 0.45)";
  ctx.setLineDash([4, 3]);
  ctx.beginPath(); ctx.moveTo(xOf(tau), pad.t); ctx.lineTo(xOf(tau), H - pad.b); ctx.stroke();
  ctx.setLineDash([]);

  const drawCurve = (km, stroke, fillRgba) => {
    const pts = km.points;
    if (pts.length < 2) return;
    // Shaded 95% Greenwood CI polygon
    ctx.fillStyle = fillRgba;
    ctx.beginPath();
    ctx.moveTo(xOf(pts[0].time), yOf(pts[0].ci_upper));
    for (let i = 1; i < pts.length; i++) {
      ctx.lineTo(xOf(pts[i].time), yOf(pts[i - 1].ci_upper));
      ctx.lineTo(xOf(pts[i].time), yOf(pts[i].ci_upper));
    }
    for (let i = pts.length - 1; i >= 1; i--) {
      ctx.lineTo(xOf(pts[i].time), yOf(pts[i].ci_lower));
      ctx.lineTo(xOf(pts[i].time), yOf(pts[i - 1].ci_lower));
    }
    ctx.closePath();
    ctx.fill();

    // Step survival line
    ctx.strokeStyle = stroke;
    ctx.lineWidth = 2.4;
    ctx.beginPath();
    ctx.moveTo(xOf(pts[0].time), yOf(pts[0].survival));
    for (let i = 1; i < pts.length; i++) {
      ctx.lineTo(xOf(pts[i].time), yOf(pts[i - 1].survival));
      ctx.lineTo(xOf(pts[i].time), yOf(pts[i].survival));
    }
    ctx.stroke();

    // Censoring '+' ticks
    ctx.strokeStyle = stroke;
    ctx.lineWidth = 1.2;
    pts.forEach((p) => {
      if (p.censored > 0) {
        const cx = xOf(p.time), cy = yOf(p.survival);
        ctx.beginPath(); ctx.moveTo(cx, cy - 3.5); ctx.lineTo(cx, cy + 3.5); ctx.stroke();
      }
    });
  };

  drawCurve(kmC, "#f43f5e", "rgba(244, 63, 94, 0.14)");
  drawCurve(kmT, "#10b981", "rgba(16, 185, 129, 0.16)");

  ctx.fillStyle = "#34d399"; ctx.font = "bold 11px monospace";
  ctx.fillText(`— ${kmT.label} (Med: ${kmT.median_survival ?? "NR"}m)`, pad.l, 16);
  ctx.fillStyle = "#fb7185";
  ctx.fillText(`— ${kmC.label} (Med: ${kmC.median_survival ?? "NR"}m)`, pad.l + 275, 16);
  ctx.fillStyle = "#93a7ca";
  ctx.fillText("0 mo", pad.l, H - 10);
  ctx.fillText(`τ=${tau} mo`, xOf(tau) - 18, H - 10);
  ctx.fillText(`${Math.round(maxT)} mo`, W - pad.r - 36, H - 10);

  $("km-metrics-bar").innerHTML = `
    <span class="metric-chip">Mode: <strong>${isIptw ? "IPTW Causal" : "Unadjusted Naive"}</strong></span>
    <span class="metric-chip">Log-Rank χ² = <strong>${lr.chi2_stat}</strong> (p = ${lr.p_value})</span>
    <span class="metric-chip">RMST Treat: <strong>${kmT.rmst} mo</strong> vs Ctrl: <strong>${kmC.rmst} mo</strong></span>
  `;
}

function drawForestPlot() {
  if (!state.survival) return;
  const covs = state.survival.cox_multivariable.covariates;
  const canvas = $("forest-canvas");
  const ctx = canvas.getContext("2d");
  const W = canvas.width, H = canvas.height;
  ctx.clearRect(0, 0, W, H);
  const pad = { l: 186, r: 132, t: 26, b: 34 };
  const pw = W - pad.l - pad.r;
  const minLog = Math.log(0.20), maxLog = Math.log(6.0);
  const xOf = (hr) => pad.l + ((Math.log(Math.max(0.20, Math.min(6.0, hr))) - minLog) / (maxLog - minLog)) * pw;

  // Null HR = 1.0 dashed vertical line
  const x1 = xOf(1.0);
  ctx.strokeStyle = "#f59e0b"; ctx.setLineDash([4, 3]);
  ctx.beginPath(); ctx.moveTo(x1, pad.t); ctx.lineTo(x1, H - pad.b); ctx.stroke();
  ctx.setLineDash([]);

  const rowH = (H - pad.t - pad.b) / Math.max(1, covs.length);
  covs.forEach((c, idx) => {
    const cy = pad.t + idx * rowH + rowH / 2;
    const isProt = c.hazard_ratio < 1.0;
    const col = isProt ? "#10b981" : "#f43f5e";

    ctx.fillStyle = "#cbd5e1"; ctx.font = "11px sans-serif";
    ctx.fillText(c.name, 10, cy + 4);

    // 95% CI horizontal whisker
    ctx.strokeStyle = col; ctx.lineWidth = 2.2;
    ctx.beginPath(); ctx.moveTo(xOf(c.ci_lower), cy); ctx.lineTo(xOf(c.ci_upper), cy); ctx.stroke();

    // Point diamond
    const xm = xOf(c.hazard_ratio);
    ctx.fillStyle = col;
    ctx.beginPath();
    ctx.moveTo(xm, cy - 5.5); ctx.lineTo(xm + 5.5, cy); ctx.lineTo(xm, cy + 5.5); ctx.lineTo(xm - 5.5, cy);
    ctx.closePath(); ctx.fill();

    ctx.fillStyle = "#e2e8f0"; ctx.font = "10.5px monospace";
    ctx.fillText(`${c.hazard_ratio.toFixed(2)} (${c.ci_lower.toFixed(2)}–${c.ci_upper.toFixed(2)})`, W - pad.r + 8, cy + 4);
  });

  ctx.fillStyle = "#93a7ca"; ctx.font = "10px monospace";
  [0.25, 0.5, 1.0, 2.0, 4.0].forEach((v) => ctx.fillText(String(v), xOf(v) - 8, H - 10));
  ctx.fillText("← Protective  |  Harmful →", x1 - 76, 15);
}

function renderCoxTable() {
  const tbody = $("cox-tbody");
  tbody.innerHTML = state.survival.cox_multivariable.covariates.map((c) => `
    <tr>
      <td><strong>${c.name}</strong></td>
      <td class="mono ${c.hazard_ratio < 1 ? "good" : "bad"}">${c.hazard_ratio.toFixed(3)}</td>
      <td class="mono">${c.ci_lower.toFixed(2)} – ${c.ci_upper.toFixed(2)}</td>
      <td class="mono">${c.z_stat}</td>
      <td class="mono">${c.p_value}</td>
    </tr>
  `).join("");
}

/* ---------------- CAUSAL IPTW AUDITOR ---------------- */

function renderCausalPanel() {
  const c = state.causal;
  $("causal-summary-box").innerHTML = `
    <strong>Causal Audit Verdict:</strong>
    Naive HR = <code>${c.naive_hr}</code> (${c.naive_ci[0]}–${c.naive_ci[1]}) →
    <strong>IPTW Causal HR = <code class="${c.iptw_hr < 1 ? "good" : "warn"}">${c.iptw_hr}</code></strong> (${c.iptw_ci[0]}–${c.iptw_ci[1]}, p=${c.iptw_p}) |
    Confounding Shift: <code>${c.confounding_bias_pct >= 0 ? "+" : ""}${c.confounding_bias_pct}%</code><br/>
    <strong>VanderWeele E-Value:</strong> <code>${c.e_value_point}</code> (CI bound: <code>${c.e_value_ci}</code>) — An unmeasured confounder would need a risk ratio ≥ <strong>${c.e_value_point}×</strong> with both treatment and mortality to explain away this causal effect.
    <span class="muted"> | Kish ESS: Treated ${c.effective_sample_size_treat}, Control ${c.effective_sample_size_ctrl}</span>
  `;

  $("balance-tbody").innerHTML = c.covariate_balance.map((b) => `
    <tr>
      <td><strong>${b.covariate}</strong></td>
      <td class="mono">${b.mean_treat_raw}</td>
      <td class="mono">${b.mean_ctrl_raw}</td>
      <td class="mono ${b.smd_unweighted >= 0.1 ? "bad" : "good"}">${b.smd_unweighted.toFixed(3)}</td>
      <td class="mono">${b.mean_treat_iptw}</td>
      <td class="mono">${b.mean_ctrl_iptw}</td>
      <td class="mono ${b.smd_weighted < 0.1 ? "good" : "warn"}"><strong>${b.smd_weighted.toFixed(3)}</strong></td>
    </tr>
  `).join("");
}

function drawLovePlot() {
  if (!state.causal) return;
  const rows = state.causal.covariate_balance;
  const canvas = $("love-canvas");
  const ctx = canvas.getContext("2d");
  const W = canvas.width, H = canvas.height;
  ctx.clearRect(0, 0, W, H);
  const pad = { l: 175, r: 26, t: 28, b: 36 };
  const pw = W - pad.l - pad.r, ph = H - pad.t - pad.b;
  const maxSmd = Math.max(0.35, ...rows.map((r) => r.smd_unweighted)) * 1.12;
  const xOf = (s) => pad.l + (s / maxSmd) * pw;

  // SMD = 0.10 gold-standard threshold
  const x01 = xOf(0.10);
  ctx.strokeStyle = "#f59e0b"; ctx.setLineDash([4, 3]);
  ctx.beginPath(); ctx.moveTo(x01, pad.t); ctx.lineTo(x01, H - pad.b); ctx.stroke();
  ctx.setLineDash([]);

  const rowH = ph / rows.length;
  rows.forEach((r, idx) => {
    const cy = pad.t + idx * rowH + rowH / 2;
    ctx.strokeStyle = "#192642";
    ctx.beginPath(); ctx.moveTo(pad.l, cy); ctx.lineTo(W - pad.r, cy); ctx.stroke();
    ctx.fillStyle = "#cbd5e1"; ctx.font = "11.5px sans-serif";
    ctx.fillText(r.covariate, 10, cy + 4);

    // Connector line
    ctx.strokeStyle = "#475569"; ctx.lineWidth = 1.6;
    ctx.beginPath(); ctx.moveTo(xOf(r.smd_unweighted), cy); ctx.lineTo(xOf(r.smd_weighted), cy); ctx.stroke();

    // Unweighted circle (rose)
    ctx.fillStyle = "#f43f5e";
    ctx.beginPath(); ctx.arc(xOf(r.smd_unweighted), cy, 6, 0, Math.PI * 2); ctx.fill();

    // IPTW weighted diamond (emerald)
    const xw = xOf(r.smd_weighted);
    ctx.fillStyle = "#10b981";
    ctx.beginPath();
    ctx.moveTo(xw, cy - 6.5); ctx.lineTo(xw + 6.5, cy); ctx.lineTo(xw, cy + 6.5); ctx.lineTo(xw - 6.5, cy);
    ctx.closePath(); ctx.fill();
  });

  ctx.fillStyle = "#fb7185"; ctx.font = "bold 11px monospace";
  ctx.fillText("● Unweighted SMD", pad.l, 16);
  ctx.fillStyle = "#34d399";
  ctx.fillText("◆ After IPTW", pad.l + 150, 16);
  ctx.fillStyle = "#f59e0b";
  ctx.fillText("0.10 Cutoff", x01 - 24, H - 10);
}

function drawOverlapPlot() {
  if (!state.causal) return;
  const bins = state.causal.propensity_overlap;
  const canvas = $("overlap-canvas");
  const ctx = canvas.getContext("2d");
  const W = canvas.width, H = canvas.height;
  ctx.clearRect(0, 0, W, H);
  const pad = { l: 42, r: 20, t: 24, b: 34 };
  const pw = W - pad.l - pad.r, ph = H - pad.t - pad.b;
  const midY = pad.t + ph / 2;
  const maxD = Math.max(0.25, ...bins.map((b) => Math.max(b.treat_density, b.control_density))) * 1.1;
  const bw = pw / bins.length;

  ctx.strokeStyle = "#475569";
  ctx.beginPath(); ctx.moveTo(pad.l, midY); ctx.lineTo(W - pad.r, midY); ctx.stroke();

  bins.forEach((b, i) => {
    const x = pad.l + i * bw + 4;
    const ht = (b.treat_density / maxD) * (ph / 2 - 4);
    const hc = (b.control_density / maxD) * (ph / 2 - 4);
    ctx.fillStyle = "rgba(6, 182, 212, 0.78)";
    ctx.fillRect(x, midY - ht, bw - 8, ht);
    ctx.fillStyle = "rgba(245, 158, 11, 0.75)";
    ctx.fillRect(x, midY, bw - 8, hc);
  });

  ctx.fillStyle = "#22d3ee"; ctx.font = "bold 11px monospace";
  ctx.fillText("▲ Treated Propensity Density", pad.l, 15);
  ctx.fillStyle = "#fbbf24";
  ctx.fillText("▼ Control Propensity Density", pad.l + 240, 15);
  ctx.fillStyle = "#93a7ca";
  ctx.fillText("e(X) = 0.0", pad.l, H - 10);
  ctx.fillText("0.5", pad.l + pw / 2 - 10, H - 10);
  ctx.fillText("1.0", W - pad.r - 20, H - 10);
}

/* ---------------- BAYESIAN ADAPTIVE TRIAL ---------------- */

async function runAdaptiveArena() {
  const btn = $("run-adp-btn");
  btn.disabled = true;
  try {
    const data = await apiPost("/api/adaptive", {
      p_control: parseFloat($("adp-p0").value),
      p_treat: parseFloat($("adp-p1").value),
      max_n: parseInt($("adp-nmax").value, 10),
      n_looks: parseInt($("adp-looks").value, 10),
      mode: $("adp-mode").value,
      n_simulations: 250,
    });
    const a = data.adaptive;
    state.adaptive = a;

    $("adp-kpis").innerHTML = `
      <div class="mini-kpi"><span>Power (H₁)</span><strong class="good">${a.empirical_power_h1}%</strong></div>
      <div class="mini-kpi"><span>Type-I Error (H₀)</span><strong class="${a.empirical_alpha_h0 <= 7.0 ? "good" : "warn"}">${a.empirical_alpha_h0}%</strong></div>
      <div class="mini-kpi"><span>Sample Size Saved</span><strong style="color:#22d3ee;">${a.sample_size_saved_pct}% (N̄=${a.mean_n_h1})</strong></div>
      <div class="mini-kpi"><span>Patients Spared Inferior Arm</span><strong class="warn">+${a.patients_spared_inferior} (${a.patients_on_superior_arm_pct}% on better arm)</strong></div>
    `;
    drawObfCanvas();
    drawPosteriorCanvas();
  } finally {
    btn.disabled = false;
  }
}

function drawObfCanvas() {
  const a = state.adaptive;
  if (!a) return;
  const canvas = $("obf-canvas");
  const ctx = canvas.getContext("2d");
  const W = canvas.width, H = canvas.height;
  ctx.clearRect(0, 0, W, H);
  const pad = { l: 44, r: 22, t: 24, b: 34 };
  const pw = W - pad.l - pad.r, ph = H - pad.t - pad.b;

  const traj = a.sample_trajectory;
  const maxZ = 5.5, minZ = -1.5;
  const xOf = (f) => pad.l + f * pw;
  const yOf = (z) => pad.t + ((maxZ - Math.max(minZ, Math.min(maxZ, z))) / (maxZ - minZ)) * ph;

  ctx.strokeStyle = "#192642";
  [0, 2, 4].forEach((zv) => {
    ctx.beginPath(); ctx.moveTo(pad.l, yOf(zv)); ctx.lineTo(W - pad.r, yOf(zv)); ctx.stroke();
    ctx.fillStyle = "#7a90b5"; ctx.font = "10px monospace";
    ctx.fillText(`Z=${zv}`, 8, yOf(zv) + 3);
  });

  // O'Brien-Fleming curved boundary
  ctx.strokeStyle = "#f59e0b"; ctx.lineWidth = 2.2; ctx.setLineDash([5, 3]);
  ctx.beginPath();
  for (let k = 15; k <= 100; k += 2) {
    const f = k / 100;
    const zB = 2.02 / Math.sqrt(f);
    if (k === 15) ctx.moveTo(xOf(f), yOf(zB)); else ctx.lineTo(xOf(f), yOf(zB));
  }
  ctx.stroke(); ctx.setLineDash([]);

  // Sample trial trajectory
  ctx.strokeStyle = "#06b6d4"; ctx.lineWidth = 2.5;
  ctx.beginPath();
  traj.forEach((lk, i) => {
    if (i === 0) ctx.moveTo(xOf(lk.info_fraction), yOf(lk.z_stat));
    else ctx.lineTo(xOf(lk.info_fraction), yOf(lk.z_stat));
  });
  ctx.stroke();

  traj.forEach((lk) => {
    const x = xOf(lk.info_fraction), y = yOf(lk.z_stat);
    ctx.fillStyle = lk.z_stat >= lk.obf_boundary ? "#10b981" : "#22d3ee";
    ctx.beginPath(); ctx.arc(x, y, 5, 0, Math.PI * 2); ctx.fill();
    ctx.fillStyle = "#e2e8f0"; ctx.font = "10px monospace";
    ctx.fillText(`P=${(lk.posterior_prob_superior * 100).toFixed(0)}%`, x - 16, y - 9);
  });

  ctx.fillStyle = "#f59e0b"; ctx.font = "bold 11px monospace";
  ctx.fillText("--- O'Brien-Fleming Efficacy Boundary", pad.l, 15);
  ctx.fillStyle = "#22d3ee";
  ctx.fillText("— Observed Trial Z-Path", pad.l + 280, 15);
  ctx.fillStyle = "#93a7ca";
  ctx.fillText("Information Fraction (n / Nmax)", pad.l + pw / 2 - 90, H - 10);
}

function drawPosteriorCanvas() {
  const a = state.adaptive;
  if (!a) return;
  const canvas = $("post-canvas");
  const ctx = canvas.getContext("2d");
  const W = canvas.width, H = canvas.height;
  ctx.clearRect(0, 0, W, H);
  const pad = { l: 42, r: 20, t: 24, b: 34 };
  const pw = W - pad.l - pad.r, ph = H - pad.t - pad.b;

  const maxY = Math.max(2.0, ...a.posterior_treat_pdf, ...a.posterior_ctrl_pdf) * 1.1;
  const xOf = (x) => pad.l + x * pw;
  const yOf = (y) => pad.t + (1 - y / maxY) * ph;

  const drawBell = (ys, stroke, fill) => {
    ctx.fillStyle = fill;
    ctx.beginPath();
    ctx.moveTo(xOf(a.posterior_grid_x[0]), H - pad.b);
    a.posterior_grid_x.forEach((xv, i) => ctx.lineTo(xOf(xv), yOf(ys[i])));
    ctx.lineTo(xOf(a.posterior_grid_x[a.posterior_grid_x.length - 1]), H - pad.b);
    ctx.closePath(); ctx.fill();

    ctx.strokeStyle = stroke; ctx.lineWidth = 2.3;
    ctx.beginPath();
    a.posterior_grid_x.forEach((xv, i) => {
      if (i === 0) ctx.moveTo(xOf(xv), yOf(ys[i])); else ctx.lineTo(xOf(xv), yOf(ys[i]));
    });
    ctx.stroke();
  };

  drawBell(a.posterior_ctrl_pdf, "#f43f5e", "rgba(244, 63, 94, 0.22)");
  drawBell(a.posterior_treat_pdf, "#10b981", "rgba(16, 185, 129, 0.25)");

  ctx.fillStyle = "#34d399"; ctx.font = "bold 11px monospace";
  ctx.fillText(`Treatment Posterior (p̂=${a.final_treat_rate})`, pad.l, 15);
  ctx.fillStyle = "#fb7185";
  ctx.fillText(`Control Posterior (p̂=${a.final_ctrl_rate})`, pad.l + 250, 15);
  ctx.fillStyle = "#93a7ca";
  [0, 0.25, 0.5, 0.75, 1.0].forEach((v) => ctx.fillText(v.toFixed(2), xOf(v) - 10, H - 10));
}

/* ---------------- FORENSICS: FDR, P-CURVE & SCHOENFELD ---------------- */

async function runForensics() {
  const data = await apiPost("/api/forensics", { panel: $("panel-select").value, alpha: 0.05 });
  state.forensics = data.forensics;
  renderForensicsVerdict();
  drawPCurveCanvas();
  drawPeekCanvas();
  renderFdrAndPowerTables();
}

function renderForensicsVerdict() {
  const f = state.forensics;
  const pc = f.p_curve;
  const box = $("pcurve-verdict");
  box.className = `verdict-banner verdict-${pc.risk_flag}`;
  box.textContent = `${state.lang === "tr" ? pc.verdict_tr : pc.verdict_en}  (Raw sig: ${f.n_sig_raw}/${f.n_tests} → BH-FDR: ${f.n_sig_fdr} → Bonf: ${f.n_sig_bonf})`;
}

function drawPCurveCanvas() {
  const pc = state.forensics.p_curve;
  const canvas = $("pcurve-canvas");
  const ctx = canvas.getContext("2d");
  const W = canvas.width, H = canvas.height;
  ctx.clearRect(0, 0, W, H);
  const pad = { l: 46, r: 20, t: 24, b: 36 };
  const pw = W - pad.l - pad.r, ph = H - pad.t - pad.b;

  const maxP = Math.max(45, ...pc.bin_percents) * 1.15;
  const yOf = (v) => pad.t + (1 - v / maxP) * ph;
  const bw = pw / 5;

  // Flat 20% null expectation dashed line
  ctx.strokeStyle = "#94a3b8"; ctx.setLineDash([4, 3]);
  ctx.beginPath(); ctx.moveTo(pad.l, yOf(20)); ctx.lineTo(W - pad.r, yOf(20)); ctx.stroke();
  ctx.setLineDash([]);

  pc.bin_percents.forEach((pct, i) => {
    const x = pad.l + i * bw + 14;
    const barH = (pct / maxP) * ph;
    ctx.fillStyle = (i === 4 && pc.risk_flag === "suspicious") ? "#f43f5e" : (i === 0 ? "#10b981" : "#06b6d4");
    ctx.fillRect(x, H - pad.b - barH, bw - 28, barH);
    ctx.fillStyle = "#e2e8f0"; ctx.font = "bold 11px monospace";
    ctx.fillText(`${pct}%`, x + 6, H - pad.b - barH - 6);
    ctx.fillStyle = "#93a7ca"; ctx.font = "10.5px monospace";
    ctx.fillText(pc.bin_labels[i], x - 2, H - 12);
  });

  ctx.fillStyle = "#94a3b8"; ctx.font = "10px monospace";
  ctx.fillText("--- Uniform Null (20%)", pad.l, 15);
}

function drawPeekCanvas() {
  const pts = state.forensics.optional_stopping;
  const canvas = $("peek-canvas");
  const ctx = canvas.getContext("2d");
  const W = canvas.width, H = canvas.height;
  ctx.clearRect(0, 0, W, H);
  const pad = { l: 46, r: 24, t: 24, b: 36 };
  const pw = W - pad.l - pad.r, ph = H - pad.t - pad.b;

  const maxF = Math.max(30, ...pts.map((p) => p.empirical_fpr_pct)) * 1.12;
  const xOf = (i) => pad.l + (i / (pts.length - 1)) * pw;
  const yOf = (v) => pad.t + (1 - v / maxF) * ph;

  // Nominal 5% alpha line
  ctx.strokeStyle = "#10b981"; ctx.setLineDash([4, 3]);
  ctx.beginPath(); ctx.moveTo(pad.l, yOf(5.0)); ctx.lineTo(W - pad.r, yOf(5.0)); ctx.stroke();
  ctx.setLineDash([]);

  ctx.strokeStyle = "#f43f5e"; ctx.lineWidth = 2.6;
  ctx.beginPath();
  pts.forEach((p, i) => {
    if (i === 0) ctx.moveTo(xOf(i), yOf(p.empirical_fpr_pct));
    else ctx.lineTo(xOf(i), yOf(p.empirical_fpr_pct));
  });
  ctx.stroke();

  pts.forEach((p, i) => {
    const x = xOf(i), y = yOf(p.empirical_fpr_pct);
    ctx.fillStyle = "#f43f5e";
    ctx.beginPath(); ctx.arc(x, y, 5, 0, Math.PI * 2); ctx.fill();
    ctx.fillStyle = "#fda4af"; ctx.font = "bold 10.5px monospace";
    ctx.fillText(`${p.empirical_fpr_pct}%`, x - 12, y - 9);
    ctx.fillStyle = "#93a7ca"; ctx.font = "10.5px monospace";
    ctx.fillText(`${p.n_peeks}x`, x - 8, H - 12);
  });

  ctx.fillStyle = "#34d399"; ctx.font = "10px monospace";
  ctx.fillText("--- Nominal α = 5%", pad.l, 15);
  ctx.fillStyle = "#fb7185";
  ctx.fillText("— Inflated False-Positive Rate (No Alpha Spending)", pad.l + 145, 15);
}

function renderFdrAndPowerTables() {
  const f = state.forensics;
  $("fdr-tbody").innerHTML = f.rows.map((r) => `
    <tr>
      <td class="mono"><strong>${r.feature}</strong></td>
      <td class="mono">${r.raw_p}</td>
      <td class="mono ${r.sig_fdr ? "good" : ""}">${r.bh_fdr_q}</td>
      <td class="mono">${r.holm_p}</td>
      <td class="mono">${r.bonferroni_p}</td>
      <td>${r.sig_fdr ? `<span class="good">PASS</span>` : `<span class="muted">NS</span>`}</td>
    </tr>
  `).join("");

  $("power-tbody").innerHTML = f.power_curve.map((p) => `
    <tr>
      <td class="mono"><strong>HR = ${p.hazard_ratio.toFixed(2)}</strong></td>
      <td class="mono" style="color:#fcd34d;">${p.events_required} events</td>
      <td class="mono" style="color:#22d3ee;">${p.total_patients_required} patients</td>
    </tr>
  `).join("");
}

/* ---------------- EXPORTS ---------------- */

function downloadSampleCsv() {
  const sample = [
    "patient_id,time,event,treatment,age,stage_high,biomarker,comorbidity",
    "PT-01,18.4,1,1,68,1,5.4,1", "PT-02,31.2,0,1,59,0,2.8,0", "PT-03,9.5,1,0,72,1,6.1,1",
    "PT-04,24.8,0,0,54,0,2.1,0", "PT-05,27.1,0,1,63,1,4.7,0", "PT-06,12.0,1,0,66,1,5.2,1",
    "PT-07,33.5,0,1,57,0,3.1,0", "PT-08,14.2,1,0,61,1,4.9,1", "PT-09,22.9,1,1,71,1,5.8,1",
    "PT-10,29.0,0,1,55,0,2.5,0", "PT-11,8.7,1,0,74,1,6.5,1", "PT-12,19.6,1,0,58,0,3.4,0",
    "PT-13,34.1,0,1,60,1,4.2,0", "PT-14,15.8,1,0,65,1,5.0,1", "PT-15,28.4,0,1,64,0,3.0,0",
    "PT-16,11.3,1,0,69,1,5.9,1", "PT-17,26.0,0,1,62,1,4.5,0", "PT-18,17.2,1,0,60,0,3.6,0",
    "PT-19,30.5,0,1,56,0,2.9,0", "PT-20,13.4,1,0,67,1,5.3,1",
  ].join("\n");
  const blob = new Blob([sample], { type: "text/csv;charset=utf-8" });
  const a = document.createElement("a");
  a.href = URL.createObjectURL(blob);
  a.download = "causalsurv_sample_cohort.csv";
  a.click();
  URL.revokeObjectURL(a.href);
}

function exportBiostatReport() {
  if (!state.survival || !state.causal) return;
  const s = state.survival, c = state.causal;
  const win = window.open("", "_blank");
  if (!win) return;
  win.document.write(`<!DOCTYPE html><html><head><title>CausalSurv Biostatistics Report</title>
  <style>
    body { font-family: Segoe UI, system-ui, sans-serif; color: #0f172a; max-width: 860px; margin: 24px auto; padding: 0 20px; }
    h1 { border-bottom: 2px solid #d97706; padding-bottom: 8px; }
    table { width: 100%; border-collapse: collapse; margin: 12px 0; font-size: 13px; }
    th, td { border: 1px solid #cbd5e1; padding: 6px 8px; text-align: left; }
    th { background: #f1f5f9; }
  </style></head><body>
  <h1>CausalSurv — Survival &amp; Causal IPTW Biostatistics Report</h1>
  <p><strong>Cohort:</strong> ${s.dataset_name} (n=${s.n_total}, Events=${s.total_events})</p>
  <p><strong>Naive Unadjusted HR:</strong> ${c.naive_hr} (95% CI ${c.naive_ci[0]}–${c.naive_ci[1]}, p=${c.naive_p}) |
     <strong>Causal IPTW HR:</strong> ${c.iptw_hr} (95% CI ${c.iptw_ci[0]}–${c.iptw_ci[1]}, p=${c.iptw_p}) |
     <strong>Simpson's Paradox:</strong> ${c.simpson_paradox_detected ? "YES" : "No"} |
     <strong>VanderWeele E-Value:</strong> ${c.e_value_point} (CI: ${c.e_value_ci})</p>
  <p><strong>RMST (τ=${s.rmst.tau_horizon} mo):</strong> Treat ${s.rmst.rmst_treat} mo vs Ctrl ${s.rmst.rmst_control} mo (Δ ${s.rmst.diff_months} mo, p=${s.rmst.p_value})</p>
  <h3>Multivariable Cox Proportional Hazards Model (C-Index: ${s.cox_multivariable.concordance_index})</h3>
  <table><tr><th>Covariate</th><th>HR</th><th>95% CI</th><th>z</th><th>p-value</th></tr>
  ${s.cox_multivariable.covariates.map((x) => `<tr><td>${x.name}</td><td>${x.hazard_ratio}</td><td>${x.ci_lower}–${x.ci_upper}</td><td>${x.z_stat}</td><td>${x.p_value}</td></tr>`).join("")}
  </table>
  <p style="font-size:12px;color:#64748b;">Generated by CausalSurv (https://emiresti.github.io/causalsurv/)</p>
  <script>window.print();</script></body></html>`);
  win.document.close();
}

init();
