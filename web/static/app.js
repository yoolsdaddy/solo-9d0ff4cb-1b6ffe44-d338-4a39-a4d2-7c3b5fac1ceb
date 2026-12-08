/* 双光栅脉冲积热试算页前端：
 *  - 沿用原光学参数控件（r1/r2/k/N），新增横移格 j、开光时长 t_on、温升上限 L；
 *  - 调用 Flask /api/thermal（同一 C++ 进程内完成光路 FFT + 热学谱解 + 201 档扫描）；
 *  - 绘制三张 Canvas：M(b) 关光扫描、开光末 θ(u)/q(u) 分布、64 点透光曲线（点击选格）；
 *  - ok=false（含 POWER_DRIFT）或 NO_QUALIFYING_OFF 时明确撤下/不给出旧建议。 */
(function () {
  "use strict";

  const SHIFT_N = 64;
  const OFF_BINS = 201;
  const DRIFT_LIMIT = 1e-9;

  const $ = (id) => document.getElementById(id);
  const els = {
    r1Range: $("r1_range"), r1Num: $("r1_num"),
    r2Range: $("r2_range"), r2Num: $("r2_num"),
    gearRange: $("gear_range"), gearNum: $("gear_num"),
    ztFrac: $("zt_frac"), samples: $("samples"),
    sjRange: $("shiftj_range"), sjNum: $("shiftj_num"), sjFrac: $("sj_frac"),
    tonRange: $("ton_range"), tonNum: $("ton_num"),
    limitNum: $("limit_num"),
    btn: $("solve_btn"),
    errorBanner: $("error_banner"), errorMsg: $("error_msg"), errorNote: $("error_note"),
    nowrapBanner: $("nowrap_banner"), nowrapMsg: $("nowrap_msg"),
    answerText: $("answer_text"), recChips: $("rec_chips"),
    boff: $("stat_boff"), boffSub: $("boff_sub"),
    peak: $("stat_peak"), peakSub: $("peak_sub"),
    hot: $("stat_hot"), hotSub: $("hot_sub"),
    drift: $("stat_drift"), driftSub: $("drift_sub"),
    scanCanvas: $("scan_canvas"), scanEmpty: $("scan_empty"),
    fieldCanvas: $("field_canvas"), fieldEmpty: $("field_empty"),
    curveCanvas: $("curve_canvas"), chartEmpty: $("chart_empty"),
    detailBody: $("detail_body"), diag: $("diag_json"),
  };

  let lastData = null;
  const hover = { scan: -1, field: -1, curve: -1 };
  const tips = {};

  /* ---------------- 控件同步 ---------------- */
  function bindPair(rangeEl, numEl, onInput) {
    rangeEl.addEventListener("input", () => { numEl.value = rangeEl.value; onInput && onInput(); });
    numEl.addEventListener("input", () => {
      const v = parseFloat(numEl.value);
      if (Number.isFinite(v)) {
        const lo = parseFloat(numEl.min), hi = parseFloat(numEl.max);
        rangeEl.value = Math.min(hi, Math.max(lo, v));
      }
      onInput && onInput();
    });
  }
  bindPair(els.r1Range, els.r1Num);
  bindPair(els.r2Range, els.r2Num);
  bindPair(els.gearRange, els.gearNum, updateZt);
  els.gearNum.addEventListener("input", updateZt);
  bindPair(els.sjRange, els.sjNum, updateSj);
  els.sjNum.addEventListener("input", updateSj);
  bindPair(els.tonRange, els.tonNum);

  function updateZt() {
    const k = clampInt(parseInt(els.gearNum.value, 10), 0, 128);
    els.gearRange.value = k;
    els.ztFrac.textContent = `${k} / 128 = ${(k / 128).toFixed(3)}`;
  }
  function updateSj() {
    const j = clampInt(parseInt(els.sjNum.value, 10), 0, 63);
    els.sjRange.value = j;
    els.sjFrac.textContent = (j / SHIFT_N).toFixed(4);
    if (lastData) drawOptical(lastData);
  }
  function clampInt(v, lo, hi) {
    if (!Number.isFinite(v)) v = lo;
    return Math.min(hi, Math.max(lo, v | 0));
  }

  document.querySelectorAll(".btn-mini[data-limit]").forEach((b) => {
    b.addEventListener("click", () => {
      els.limitNum.value = b.dataset.limit;
      document.querySelectorAll(".btn-mini").forEach((x) => x.classList.remove("active"));
      b.classList.add("active");
      solve();
    });
  });

  const PRESETS = {
    T24A: { r1: 0.24, r2: 0.31, gear: 0, samples: 2048, shiftJ: 32, tOn: 0.1, limit: 0.105 },
    T24B: { r1: 0.24, r2: 0.31, gear: 0, samples: 2048, shiftJ: 32, tOn: 0.1, limit: 0.10 },
    T65K: { r1: 0.24, r2: 0.31, gear: 0, samples: 65536, shiftJ: 32, tOn: 0.1, limit: 0.105 },
    ZERO: { r1: 0.24, r2: 0.31, gear: 0, samples: 2048, shiftJ: 0, tOn: 0.1, limit: 0.105 },
  };
  document.querySelectorAll(".btn-preset[data-preset]").forEach((btn) => {
    btn.addEventListener("click", () => {
      const p = PRESETS[btn.dataset.preset];
      if (!p) return;
      els.r1Num.value = p.r1; els.r1Range.value = p.r1;
      els.r2Num.value = p.r2; els.r2Range.value = p.r2;
      els.gearNum.value = p.gear; els.gearRange.value = p.gear;
      els.samples.value = String(p.samples);
      els.sjNum.value = p.shiftJ; els.sjRange.value = p.shiftJ;
      els.tonNum.value = p.tOn; els.tonRange.value = p.tOn;
      els.limitNum.value = p.limit;
      updateZt(); updateSj();
      document.querySelectorAll(".btn-preset").forEach((b) => b.classList.remove("active"));
      btn.classList.add("active");
      solve();
    });
  });

  /* ---------------- 校验与请求 ---------------- */
  function readParams() {
    const r1 = parseFloat(els.r1Num.value);
    const r2 = parseFloat(els.r2Num.value);
    const gear = parseInt(els.gearNum.value, 10);
    const samples = parseInt(els.samples.value, 10);
    const shiftJ = parseInt(els.sjNum.value, 10);
    const tOn = parseFloat(els.tonNum.value);
    const limit = parseFloat(els.limitNum.value);
    if (!Number.isFinite(r1) || r1 < 0.1 || r1 > 0.9) throw new Error("前片开口比 r1 必须在 0.1～0.9 之间");
    if (!Number.isFinite(r2) || r2 < 0.1 || r2 > 0.9) throw new Error("后片开口比 r2 必须在 0.1～0.9 之间");
    if (!Number.isInteger(gear) || gear < 0 || gear > 128) throw new Error("间距档 k 必须是 0～128 的整数");
    if (!Number.isInteger(samples) || samples < 64 || samples > 65536 || (samples & (samples - 1)) !== 0)
      throw new Error("采样数 N 必须是 64～65536 之间的 2 的幂");
    if (!Number.isInteger(shiftJ) || shiftJ < 0 || shiftJ > 63) throw new Error("横移格 j 必须是 0～63 的整数");
    if (!Number.isFinite(tOn) || tOn < 0.01 || tOn > 1) throw new Error("开光时长 t_on 必须在 0.01～1 之间");
    if (!Number.isFinite(limit) || limit <= 0 || limit > 1000) throw new Error("温升上限 L 必须是正数（≤1000）");
    return { task: "thermal", r1, r2, gear, samples, shift_j: shiftJ, t_on: tOn, temp_limit: limit };
  }

  function setLoading(on) {
    els.btn.disabled = on;
    els.btn.classList.toggle("loading", on);
    els.btn.querySelector(".btn-label").textContent = on ? "热算中…" : "开始热算";
  }

  function clearAllCharts(message) {
    lastData = null;
    [els.scanCanvas, els.fieldCanvas, els.curveCanvas].forEach(clearCanvas);
    els.scanEmpty.classList.remove("hidden");
    els.fieldEmpty.classList.remove("hidden");
    els.chartEmpty.classList.remove("hidden");
    if (message) {
      els.scanEmpty.textContent = message;
      els.fieldEmpty.textContent = message;
      els.chartEmpty.textContent = message;
    }
    Object.values(tips).forEach((t) => t && (t.style.display = "none"));
  }

  function showError(message, note) {
    els.errorMsg.textContent = message;
    els.errorBanner.hidden = false;
    if (note) els.errorNote.textContent = note;
    els.nowrapBanner.hidden = true;
    els.answerText.innerHTML = "本次求解未返回可用热学结论，<b>旧的关光建议已撤下</b>。请按提示调整参数或检查求解器。";
    els.recChips.innerHTML = "";
    els.detailBody.innerHTML = '<tr><td colspan="3" class="muted">结果已撤下</td></tr>';
    els.diag.textContent = "（无成功结果）";
    els.boff.textContent = "—"; els.peak.textContent = "—"; els.hot.textContent = "—";
    els.drift.textContent = "—"; els.drift.className = "stat-value drift-ok";
    els.driftSub.textContent = "阈值 1×10⁻⁹";
    els.boffSub.textContent = "0～2.00 · 步长 0.01（201 档）";
    els.peakSub.textContent = "上限 —"; els.hotSub.textContent = "u = x/d（周期坐标）";
    clearAllCharts("结果已撤下：求解未通过（功率漂移超限或求解错误）");
  }

  async function solve() {
    let params;
    try { params = readParams(); } catch (e) { showError(e.message, "请修正输入后重新求解。"); return; }
    setLoading(true);
    try {
      const resp = await fetch("/api/thermal", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify(params),
      });
      let data = null;
      try { data = await resp.json(); } catch (_) { /* ignore */ }
      if (!resp.ok || !data || data.ok !== true) {
        const msg = (data && data.error && data.error.message) || `服务返回错误（HTTP ${resp.status}）`;
        showError(msg + (data && data.error && data.error.code ? ` [${data.error.code}]` : ""));
        return;
      }
      renderResult(data);
    } catch (err) {
      showError("无法连接 Flask 服务：" + err.message);
    } finally {
      setLoading(false);
    }
  }

  els.btn.addEventListener("click", solve);
  document.querySelectorAll("input[type=number]").forEach((inp) => {
    inp.addEventListener("keydown", (e) => { if (e.key === "Enter") solve(); });
  });

  /* ---------------- 格式化与画布基础 ---------------- */
  const fmt = (x, n = 6) => Number(x).toFixed(n);
  const fmtSci = (x) => Number(x).toExponential(2);
  const arrMax = (a) => { let m = -Infinity; for (let i = 0; i < a.length; i++) if (a[i] > m) m = a[i]; return m; };

  function canvasFrame(canvas, cssH) {
    const dpr = window.devicePixelRatio || 1;
    const W = canvas.clientWidth || 800;
    const H = cssH || canvas.clientHeight || 380;
    if (canvas.width !== Math.round(W * dpr) || canvas.height !== Math.round(H * dpr)) {
      canvas.width = Math.round(W * dpr);
      canvas.height = Math.round(H * dpr);
    }
    const ctx = canvas.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    return { ctx, W, H };
  }
  function clearCanvas(canvas) {
    const { ctx, W, H } = canvasFrame(canvas, canvas.dataset.h ? Number(canvas.dataset.h) : undefined);
    ctx.clearRect(0, 0, W, H);
  }

  function niceTicks(maxV, count) {
    if (!(maxV > 0)) return { max: 1, step: 0.2, ticks: [0, 0.2, 0.4, 0.6, 0.8, 1] };
    const raw = maxV / count;
    const mag = Math.pow(10, Math.floor(Math.log10(raw)));
    const norm = raw / mag;
    let step;
    if (norm <= 1) step = 1 * mag;
    else if (norm <= 2) step = 2 * mag;
    else if (norm <= 5) step = 5 * mag;
    else step = 10 * mag;
    const max = Math.ceil(maxV / step) * step;
    const ticks = [];
    for (let v = 0; v <= max + step * 0.5; v += step) ticks.push(Number(v.toFixed(12)));
    return { max, step, ticks };
  }

  function roundRect(ctx, x, y, w, h, r) {
    ctx.beginPath();
    ctx.moveTo(x + r, y);
    ctx.arcTo(x + w, y, x + w, y + h, r);
    ctx.arcTo(x + w, y + h, x, y + h, r);
    ctx.arcTo(x, y + h, x, y, r);
    ctx.arcTo(x, y, x + w, y, r);
    ctx.closePath();
  }

  function getTip(canvas) {
    const key = canvas.id;
    if (tips[key]) return tips[key];
    const t = document.createElement("div");
    t.style.cssText = "position:absolute;pointer-events:none;background:#0f1730;color:#e8efff;" +
      "padding:7px 10px;border-radius:8px;font-size:12px;font-family:var(--mono);" +
      "display:none;z-index:5;box-shadow:0 6px 18px rgba(0,0,0,.25);white-space:nowrap;";
    canvas.parentElement.appendChild(t);
    tips[key] = t;
    return t;
  }

  /* ---------------- 结果渲染 ---------------- */
  function renderResult(d) {
    lastData = d;
    els.errorBanner.hidden = true;

    const rec = d.recommendation || {};
    const ok = rec.status === "OK";
    const p = d.params;
    const drift = d.power.relative_drift;
    const wall = d.timing.wall_ms;
    const vmhwm = d.process && d.process.vm_hwm_kb;

    // 无合格档琥珀条
    els.nowrapBanner.hidden = ok;
    els.nowrapMsg.textContent = d.reason || "在规定区间内没有合格关光档。";

    // 答案卡
    if (ok) {
      els.answerText.innerHTML =
        `长期周期稳态下，按开光末全片峰值温升判定，<b>不超过上限 L=${fmt(p.temp_limit, 3)}</b> 的最短关光间歇为 ` +
        `<span class="rec-big">b*=${fmt(rec.off, 2)}</span>（第 <span class="peak-word">${rec.off_index}</span> / 200 档，步长 0.01）。` +
        `此时峰值温升 <span class="big">${fmt(rec.peak, 6)}</span>（余量 ${fmt(rec.margin, 6)}），` +
        `热点在周期坐标 <b>u=${fmt(rec.hotspot_u, 6)}</b>（网格 i=${rec.hotspot_index}，即横移格 j=${p.shift_j} 光路）。`;
      els.recChips.innerHTML =
        `<span class="peak-chip hot-chip"><span class="j" style="background:var(--ok)">b*</span>${fmt(rec.off, 2)}</span>` +
        `<span class="peak-chip">M*=${fmt(rec.peak, 6)}</span>` +
        `<span class="peak-chip">L=${fmt(p.temp_limit, 3)}</span>` +
        `<span class="peak-chip hot-chip">热点 u=${fmt(rec.hotspot_u, 4)} (i=${rec.hotspot_index})</span>`;
      els.boff.textContent = fmt(rec.off, 2);
      els.boff.className = "stat-value good";
      els.boffSub.textContent = `第 ${rec.off_index} 档 · 首个合格档`;
      els.peak.textContent = fmt(rec.peak, 5);
      els.peak.className = "stat-value";
      els.peakSub.textContent = `上限 L=${fmt(p.temp_limit, 3)} · 余量 ${fmt(rec.margin, 5)}`;
      els.hot.textContent = `u=${fmt(rec.hotspot_u, 4)}`;
      els.hotSub.textContent = `网格 i=${rec.hotspot_index} / N=${p.samples}`;
    } else {
      const m2 = rec.max_off_peak;
      els.answerText.innerHTML =
        `<span class="rec-big none">无合格关光档</span><br>` +
        `在 0～2.00（步长 0.01）的 201 档中，即使最长关光 b=2.00，开光末峰值仍为 ` +
        `<span class="big">${fmt(m2, 6)}</span> &gt; 上限 L=${fmt(p.temp_limit, 3)}。` +
        `旧的关光建议已撤下；原因与调整建议见上方提示与扫描曲线。`;
      els.recChips.innerHTML =
        `<span class="peak-chip" style="background:#fdf3e0;border-color:#ecd2a3;color:#7a5210">NO_QUALIFYING_OFF</span>` +
        `<span class="peak-chip">M(b=2)=${fmt(m2, 6)}</span>` +
        `<span class="peak-chip">L=${fmt(p.temp_limit, 3)}</span>`;
      els.boff.textContent = "无";
      els.boff.className = "stat-value bad";
      els.boffSub.textContent = "201 档均超限（区间 0～2.00）";
      const last = d.scan[d.scan.length - 1];
      els.peak.textContent = fmt(last.peak, 5);
      els.peak.className = "stat-value";
      els.peakSub.textContent = `b=2.00 时 M=${fmt(last.peak, 5)}（仍超 L）`;
      els.hot.textContent = `u=${fmt(last.hotspot_u, 4)}`;
      els.hotSub.textContent = `b=2.00 热点 i=${last.hotspot_index} / N=${p.samples}`;
    }

    els.drift.textContent = fmtSci(drift) + (drift < DRIFT_LIMIT ? " ✓" : " ✗");
    els.drift.className = "stat-value " + (drift < DRIFT_LIMIT ? "drift-ok" : "drift-bad");
    els.driftSub.textContent =
      `C++ ${fmt(d.timing.solve_ms, 1)} ms · 墙钟 ${wall !== undefined ? fmt(wall, 1) : "—"} ms` +
      (vmhwm > 0 ? ` · VmHWM ${(vmhwm / 1024).toFixed(1)} MiB` : "");

    renderDetail(d, ok);
    els.diag.textContent = JSON.stringify(d, null, 2);

    els.scanEmpty.classList.add("hidden");
    els.fieldEmpty.classList.add("hidden");
    els.chartEmpty.classList.add("hidden");
    hover.scan = hover.field = hover.curve = -1;
    drawScan(d);
    drawField(d);
    drawOptical(d);
  }

  function renderDetail(d, ok) {
    const p = d.params, pw = d.power, rec = d.recommendation;
    const row = (k, v, note) => `<tr><td>${k}</td><td>${v}</td><td class="muted">${note || ""}</td></tr>`;
    const rows = [];
    rows.push(row("光路参数", `r₁=${p.r1} · r₂=${p.r2} · k=${p.gear} (z/z_T=${(p.gear / 128).toFixed(3)}) · N=${p.samples}`, "与原透光试算同一 C++/FFT 光路"));
    rows.push(row("横移格", `j=${p.shift_j} · s=${fmt(p.shift_fraction, 6)} d`, p.shift_j === 32 ? "横移半周期" : "后片开口弧起点 u=s"));
    rows.push(row("脉冲参数", `t_on=${fmt(p.t_on, 2)} · L=${fmt(p.temp_limit, 3)}`, "关光扫描 b=0.00…2.00 步长 0.01"));
    rows.push(row("功率平衡", `P₁=${fmt(pw.after_grating1, 6)} · P_arr=${fmt(pw.arrival_grating2, 6)} · δP=${fmtSci(pw.relative_drift)}`, "阈值 1e-9；超限即 POWER_DRIFT 撤建议"));
    rows.push(row("第二片能量分配", `吸收 ${fmt(pw.absorbed_by_coating, 6)} · 开口透射 ${fmt(pw.transmitted_openings, 12)}`, "遮光带吸收全部落在其上的光"));
    if (ok) {
      rows.push(row("推荐结论", `b*=${fmt(rec.off, 2)}（k=${rec.off_index}）`, `M*=${fmt(rec.peak, 8)} ≤ L=${fmt(p.temp_limit, 3)}，余量 ${fmt(rec.margin, 8)}`));
      rows.push(row("热点", `u=${fmt(rec.hotspot_u, 8)} · i=${rec.hotspot_index}`, `推荐工况场数组长度 N=${p.samples}`));
    } else {
      rows.push(row("推荐结论", "NO_QUALIFYING_OFF", `M(b=2)=${fmt(rec.max_off_peak, 8)} > L=${fmt(p.temp_limit, 3)}`));
      rows.push(row("最长档热点", `u=${fmt(d.scan[200].hotspot_u, 8)} · i=${d.scan[200].hotspot_index}`, "温度场按 b=2.00 绘制"));
    }
    const pr = d.process || {};
    rows.push(row("性能 / 内存", `solve ${fmt(d.timing.solve_ms, 2)} ms · VmHWM ${pr.vm_hwm_kb ? (pr.vm_hwm_kb / 1024).toFixed(2) + " MiB" : "—"}`, "32 MiB RSS 限额；单线程确定性"));
    els.detailBody.innerHTML = rows.join("");
  }

  /* ---------------- 图 1：M(b) 扫描 ---------------- */
  function drawScan(d) {
    const canvas = els.scanCanvas;
    canvas.dataset.h = "380";
    const { ctx, W, H } = canvasFrame(canvas, 380);
    const M = { l: 72, r: 26, t: 26, b: 54 };
    const pw = W - M.l - M.r, ph = H - M.t - M.b;
    const scan = d.scan;
    const limit = d.params.temp_limit;
    const yMax = niceTicks(Math.max(scan[0].peak, limit) * 1.04, 5).max;
    const X = (b) => M.l + (b / 2) * pw;
    const Y = (v) => M.t + ph - (v / yMax) * ph;

    ctx.clearRect(0, 0, W, H);
    ctx.font = "12px " + getComputedStyle(document.body).fontFamily;
    ctx.textAlign = "right"; ctx.textBaseline = "middle";
    const yt = niceTicks(yMax, 5);
    yt.ticks.forEach((v) => {
      const y = Y(v);
      ctx.strokeStyle = v === 0 ? "#c6cfdf" : "#edf1f8"; ctx.lineWidth = 1;
      ctx.beginPath(); ctx.moveTo(M.l, y); ctx.lineTo(W - M.r, y); ctx.stroke();
      ctx.fillStyle = "#7a8499";
      ctx.fillText(v >= 0.01 ? v.toFixed(3).replace(/0+$/, "").replace(/\.$/, "") : v.toExponential(0), M.l - 8, y);
    });
    ctx.textAlign = "center"; ctx.textBaseline = "top";
    for (let b = 0; b <= 2.0001; b += 0.25) {
      const x = X(b);
      ctx.strokeStyle = "#edf1f8";
      ctx.beginPath(); ctx.moveTo(x, M.t); ctx.lineTo(x, M.t + ph); ctx.stroke();
      ctx.fillStyle = "#7a8499";
      ctx.fillText(b % 0.5 === 0 ? b.toFixed(0) : b.toFixed(2).replace(/0+$/, "").replace(/\.$/, ""), x, M.t + ph + 9);
    }
    // 轴
    ctx.strokeStyle = "#9aa5ba"; ctx.lineWidth = 1.4;
    ctx.beginPath(); ctx.moveTo(M.l, M.t); ctx.lineTo(M.l, M.t + ph); ctx.lineTo(W - M.r, M.t + ph); ctx.stroke();
    // 轴标题
    ctx.fillStyle = "#4a5568"; ctx.font = "13px sans-serif";
    ctx.textAlign = "center"; ctx.textBaseline = "bottom";
    ctx.fillText("关光间歇 b（无量纲时间，0～2）", M.l + pw / 2, H - 8);
    ctx.save(); ctx.translate(16, M.t + ph / 2); ctx.rotate(-Math.PI / 2);
    ctx.textBaseline = "middle"; ctx.fillText("开光末峰值温升 M(b)", 0, 0); ctx.restore();

    // 合格区域淡绿底（b 从 b* 到 2）
    const rec = d.recommendation;
    if (rec.status === "OK") {
      const x0 = X(rec.off);
      ctx.fillStyle = "rgba(18,145,90,0.07)";
      ctx.fillRect(x0, M.t, W - M.r - x0, ph);
    }

    // 上限虚线
    const yL = Y(limit);
    ctx.setLineDash([7, 5]); ctx.strokeStyle = "#b7791f"; ctx.lineWidth = 2;
    ctx.beginPath(); ctx.moveTo(M.l, yL); ctx.lineTo(W - M.r, yL); ctx.stroke();
    ctx.setLineDash([]);
    ctx.fillStyle = "#b7791f"; ctx.font = "bold 12px sans-serif"; ctx.textAlign = "left"; ctx.textBaseline = "bottom";
    ctx.fillText(`上限 L=${limit}`, M.l + 8, yL - 4);

    // 曲线下面积 + 线
    const grad = ctx.createLinearGradient(0, M.t, 0, M.t + ph);
    grad.addColorStop(0, "rgba(47,95,224,0.20)"); grad.addColorStop(1, "rgba(47,95,224,0.01)");
    ctx.beginPath();
    ctx.moveTo(X(0), Y(0));
    scan.forEach((sp) => ctx.lineTo(X(sp.off), Y(sp.peak)));
    ctx.lineTo(X(2), Y(0)); ctx.closePath();
    ctx.fillStyle = grad; ctx.fill();
    ctx.beginPath();
    scan.forEach((sp, k) => { const x = X(sp.off), y = Y(sp.peak); k ? ctx.lineTo(x, y) : ctx.moveTo(x, y); });
    ctx.strokeStyle = "#2f5fe0"; ctx.lineWidth = 2.2; ctx.lineJoin = "round"; ctx.stroke();

    // 推荐 / 无合格标记
    if (rec.status === "OK") {
      const sp = scan[rec.off_index];
      const x = X(sp.off), y = Y(sp.peak);
      ctx.beginPath(); ctx.arc(x, y, 7, 0, Math.PI * 2);
      ctx.fillStyle = "#12915a"; ctx.fill(); ctx.lineWidth = 2.5; ctx.strokeStyle = "#fff"; ctx.stroke();
      ctx.font = "bold 12px sans-serif"; ctx.textAlign = "center"; ctx.textBaseline = "bottom";
      const txt = `b*=${sp.off.toFixed(2)}`;
      const tw = ctx.measureText(txt).width;
      ctx.fillStyle = "rgba(18,145,90,0.95)"; roundRect(ctx, x - tw / 2 - 7, y - 30, tw + 14, 19, 6); ctx.fill();
      ctx.fillStyle = "#fff"; ctx.fillText(txt, x, y - 13);
    } else {
      const sp = scan[200];
      const x = X(sp.off), y = Y(sp.peak);
      ctx.beginPath(); ctx.arc(x, y, 7, 0, Math.PI * 2);
      ctx.fillStyle = "#c0392b"; ctx.fill(); ctx.lineWidth = 2.5; ctx.strokeStyle = "#fff"; ctx.stroke();
      ctx.font = "bold 12px sans-serif"; ctx.textAlign = "right"; ctx.textBaseline = "bottom";
      ctx.fillStyle = "rgba(192,57,43,0.95)";
      const txt = "b=2 仍超限"; const tw = ctx.measureText(txt).width;
      roundRect(ctx, x - tw - 14, y - 30, tw + 14, 19, 6); ctx.fill();
      ctx.fillStyle = "#fff"; ctx.fillText(txt, x - 7, y - 13);
    }

    // 悬停
    if (hover.scan >= 0) {
      const sp = scan[hover.scan];
      const x = X(sp.off), y = Y(sp.peak);
      ctx.setLineDash([4, 4]); ctx.strokeStyle = "rgba(23,32,51,0.35)"; ctx.lineWidth = 1;
      ctx.beginPath(); ctx.moveTo(x, M.t); ctx.lineTo(x, M.t + ph); ctx.stroke();
      ctx.setLineDash([]);
      ctx.beginPath(); ctx.arc(x, y, 5, 0, Math.PI * 2);
      ctx.fillStyle = "#172033"; ctx.fill(); ctx.strokeStyle = "#fff"; ctx.lineWidth = 2; ctx.stroke();
    }
    canvas._geom = { X, Y, M, pw, ph, yMax, kind: "scan" };
  }

  /* ---------------- 图 2：θ(u) 与 q(u) ---------------- */
  function drawField(d) {
    const canvas = els.fieldCanvas;
    canvas.dataset.h = "340";
    const { ctx, W, H } = canvasFrame(canvas, 340);
    const M = { l: 72, r: 64, t: 24, b: 50 };
    const pw = W - M.l - M.r, ph = H - M.t - M.b;
    const th = d.field_theta, q = d.source_q, N = th.length;
    const thMax = arrMax(th);
    const qMaxRaw = arrMax(q);
    const qMax = qMaxRaw > 0 ? qMaxRaw : 1;
    const thInfo = niceTicks((thMax > 0 ? thMax : 1) * 1.12, 4);
    const qInfo = niceTicks(qMax * 1.05 || 1, 4);
    const X = (u) => M.l + u * pw;
    const Yt = (v) => M.t + ph - (v / thInfo.max) * ph;
    const Yq = (v) => M.t + ph - (v / qInfo.max) * ph;

    ctx.clearRect(0, 0, W, H);
    ctx.font = "11.5px " + getComputedStyle(document.body).fontFamily;
    // 左轴 θ
    ctx.textAlign = "right"; ctx.textBaseline = "middle";
    thInfo.ticks.forEach((v) => {
      const y = Yt(v);
      ctx.strokeStyle = "#edf1f8"; ctx.lineWidth = 1;
      ctx.beginPath(); ctx.moveTo(M.l, y); ctx.lineTo(W - M.r, y); ctx.stroke();
      ctx.fillStyle = "#c0392b";
      ctx.fillText(v >= 0.01 ? v.toFixed(3).replace(/0+$/, "").replace(/\.$/, "") : v.toExponential(0), M.l - 8, y);
    });
    // 右轴 q
    ctx.textAlign = "left";
    qInfo.ticks.forEach((v) => {
      const y = Yq(v);
      ctx.fillStyle = "#2f5fe0";
      ctx.fillText(v >= 0.01 ? v.toFixed(2).replace(/0+$/, "").replace(/\.$/, "") : v.toExponential(0), W - M.r + 8, y);
    });
    // x 刻度
    ctx.textAlign = "center"; ctx.textBaseline = "top"; ctx.fillStyle = "#7a8499";
    for (let k = 0; k <= 8; k++) {
      const u = k / 8, x = X(u);
      ctx.strokeStyle = "#edf1f8";
      ctx.beginPath(); ctx.moveTo(x, M.t); ctx.lineTo(x, M.t + ph); ctx.stroke();
      ctx.fillText(k === 0 ? "0" : (k === 8 ? "1" : u.toFixed(3).replace(/0+$/, "").replace(/\.$/, "")), x, M.t + ph + 8);
    }
    ctx.strokeStyle = "#9aa5ba"; ctx.lineWidth = 1.4;
    ctx.beginPath(); ctx.moveTo(M.l, M.t); ctx.lineTo(M.l, M.t + ph); ctx.lineTo(W - M.r, M.t + ph);
    ctx.lineTo(W - M.r, M.t); ctx.stroke();

    ctx.fillStyle = "#4a5568"; ctx.font = "13px sans-serif"; ctx.textAlign = "center"; ctx.textBaseline = "bottom";
    ctx.fillText("周期坐标 u = x/d", M.l + pw / 2, H - 6);
    ctx.save(); ctx.translate(15, M.t + ph / 2); ctx.rotate(-Math.PI / 2);
    ctx.textBaseline = "middle"; ctx.fillStyle = "#c0392b"; ctx.fillText("温升 θ(u)", 0, 0); ctx.restore();
    ctx.save(); ctx.translate(W - 14, M.t + ph / 2); ctx.rotate(Math.PI / 2);
    ctx.textBaseline = "middle"; ctx.fillStyle = "#2f5fe0"; ctx.fillText("吸收热源 q(u)", 0, 0); ctx.restore();

    // q 填充（右轴）
    ctx.beginPath();
    ctx.moveTo(X(0), Yq(0));
    for (let i = 0; i < N; i++) ctx.lineTo(X(i / N), Yq(q[i]));
    ctx.lineTo(X(1), Yq(0)); ctx.closePath();
    ctx.fillStyle = "rgba(47,95,224,0.16)"; ctx.fill();
    ctx.beginPath();
    for (let i = 0; i < N; i++) { const x = X(i / N), y = Yq(q[i]); i ? ctx.lineTo(x, y) : ctx.moveTo(x, y); }
    ctx.strokeStyle = "rgba(47,95,224,0.55)"; ctx.lineWidth = 1; ctx.stroke();

    // θ 曲线（左轴）
    ctx.beginPath();
    for (let i = 0; i < N; i++) { const x = X(i / N), y = Yt(th[i]); i ? ctx.lineTo(x, y) : ctx.moveTo(x, y); }
    ctx.strokeStyle = "#e23d57"; ctx.lineWidth = 2.2; ctx.lineJoin = "round"; ctx.stroke();

    // 热点
    const rec = d.recommendation;
    const hi = rec.status === "OK" ? rec.hotspot_index : d.scan[200].hotspot_index;
    const hu = hi / N;
    const hy = Yt(th[hi]);
    ctx.beginPath(); ctx.arc(X(hu), hy, 6, 0, Math.PI * 2);
    ctx.fillStyle = "#e23d57"; ctx.fill(); ctx.lineWidth = 2.5; ctx.strokeStyle = "#fff"; ctx.stroke();
    ctx.font = "bold 12px sans-serif"; ctx.textAlign = "center"; ctx.textBaseline = "bottom";
    const txt = `热点 u=${hu.toFixed(4)}`;
    const tw = ctx.measureText(txt).width;
    ctx.fillStyle = "rgba(226,61,87,0.92)"; roundRect(ctx, X(hu) - tw / 2 - 7, hy - 28, tw + 14, 18, 6); ctx.fill();
    ctx.fillStyle = "#fff"; ctx.fillText(txt, X(hu), hy - 12);

    if (hover.field >= 0 && hover.field < N) {
      const i = hover.field, x = X(i / N), y = Yt(th[i]);
      ctx.setLineDash([4, 4]); ctx.strokeStyle = "rgba(23,32,51,0.35)"; ctx.lineWidth = 1;
      ctx.beginPath(); ctx.moveTo(x, M.t); ctx.lineTo(x, M.t + ph); ctx.stroke();
      ctx.setLineDash([]);
      ctx.beginPath(); ctx.arc(x, y, 5, 0, Math.PI * 2);
      ctx.fillStyle = "#172033"; ctx.fill(); ctx.strokeStyle = "#fff"; ctx.lineWidth = 2; ctx.stroke();
    }
    canvas._geom = { X, Yt, Yq, M, pw, ph, N, kind: "field" };
  }

  /* ---------------- 图 3：64 点透光曲线（点击选格） ---------------- */
  function drawOptical(d) {
    const canvas = els.curveCanvas;
    const { ctx, W, H } = canvasFrame(canvas, 420);
    const M = { l: 66, r: 22, t: 26, b: 52 };
    const pw = W - M.l - M.r, ph = H - M.t - M.b;
    const curve = d.optical_curve;
    const peaks = d.optical_peaks || [];
    const jSel = d.params.shift_j;
    const yInfo = niceTicks((d.optical_max_transmission || 0.01) * 1.08, 5);
    const X = (s) => M.l + s * pw;
    const Y = (v) => M.t + ph - (v / yInfo.max) * ph;

    ctx.clearRect(0, 0, W, H);
    ctx.font = "12px " + getComputedStyle(document.body).fontFamily;
    ctx.textAlign = "right"; ctx.textBaseline = "middle";
    yInfo.ticks.forEach((v) => {
      const y = Y(v);
      ctx.strokeStyle = v === 0 ? "#c6cfdf" : "#edf1f8"; ctx.lineWidth = 1;
      ctx.beginPath(); ctx.moveTo(M.l, y); ctx.lineTo(W - M.r, y); ctx.stroke();
      ctx.fillStyle = "#7a8499";
      ctx.fillText(v >= 0.01 ? v.toFixed(3).replace(/0+$/, "").replace(/\.$/, "") : v.toExponential(0), M.l - 8, y);
    });
    ctx.textAlign = "center"; ctx.textBaseline = "top";
    for (let k = 0; k <= 8; k++) {
      const s = k / 8, x = X(s);
      ctx.strokeStyle = "#edf1f8";
      ctx.beginPath(); ctx.moveTo(x, M.t); ctx.lineTo(x, M.t + ph); ctx.stroke();
      ctx.fillStyle = "#7a8499";
      ctx.fillText(k === 0 ? "0" : (k === 8 ? "1" : s.toFixed(3).replace(/0+$/, "").replace(/\.$/, "")), x, M.t + ph + 9);
    }
    ctx.strokeStyle = "#9aa5ba"; ctx.lineWidth = 1.4;
    ctx.beginPath(); ctx.moveTo(M.l, M.t); ctx.lineTo(M.l, M.t + ph); ctx.lineTo(W - M.r, M.t + ph); ctx.stroke();
    ctx.fillStyle = "#4a5568"; ctx.font = "13px sans-serif"; ctx.textAlign = "center"; ctx.textBaseline = "bottom";
    ctx.fillText("横移分数 s = δ/d（j/64，点击曲线选格）", M.l + pw / 2, H - 8);
    ctx.save(); ctx.translate(16, M.t + ph / 2); ctx.rotate(-Math.PI / 2);
    ctx.textBaseline = "middle"; ctx.fillText("透光率 T(s) / P_in,1", 0, 0); ctx.restore();

    // 面积 + 线
    const grad = ctx.createLinearGradient(0, M.t, 0, M.t + ph);
    grad.addColorStop(0, "rgba(47,95,224,0.22)"); grad.addColorStop(1, "rgba(47,95,224,0.01)");
    ctx.beginPath();
    ctx.moveTo(X(0), Y(0));
    curve.forEach((v, j) => ctx.lineTo(X(j / SHIFT_N), Y(v)));
    ctx.lineTo(X((SHIFT_N - 1) / SHIFT_N), Y(0)); ctx.closePath();
    ctx.fillStyle = grad; ctx.fill();
    ctx.beginPath();
    curve.forEach((v, j) => { const x = X(j / SHIFT_N), y = Y(v); j ? ctx.lineTo(x, y) : ctx.moveTo(x, y); });
    ctx.strokeStyle = "#2f5fe0"; ctx.lineWidth = 2.4; ctx.lineJoin = "round"; ctx.stroke();
    curve.forEach((v, j) => {
      const x = X(j / SHIFT_N), y = Y(v);
      ctx.beginPath(); ctx.arc(x, y, 2.4, 0, Math.PI * 2);
      ctx.fillStyle = "#fff"; ctx.fill();
      ctx.strokeStyle = "#2f5fe0"; ctx.lineWidth = 1.4; ctx.stroke();
    });

    // 光学峰（红）
    peaks.forEach((p) => {
      const x = X(p.shift_fraction), y = Y(p.transmission);
      ctx.beginPath(); ctx.arc(x, y, 6, 0, Math.PI * 2);
      ctx.fillStyle = "#e23d57"; ctx.fill(); ctx.lineWidth = 2.5; ctx.strokeStyle = "#fff"; ctx.stroke();
    });

    // 当前横移格（绿）
    const sx = X(jSel / SHIFT_N), sy = Y(curve[jSel]);
    ctx.setLineDash([6, 4]); ctx.strokeStyle = "rgba(18,145,90,0.8)"; ctx.lineWidth = 1.8;
    ctx.beginPath(); ctx.moveTo(sx, M.t); ctx.lineTo(sx, M.t + ph); ctx.stroke();
    ctx.setLineDash([]);
    ctx.beginPath(); ctx.arc(sx, sy, 7, 0, Math.PI * 2);
    ctx.fillStyle = "#12915a"; ctx.fill(); ctx.lineWidth = 2.5; ctx.strokeStyle = "#fff"; ctx.stroke();
    ctx.font = "bold 12px sans-serif"; ctx.textAlign = "center"; ctx.textBaseline = "bottom";
    const txt = `当前 j=${jSel}`;
    const tw = ctx.measureText(txt).width;
    ctx.fillStyle = "rgba(18,145,90,0.95)"; roundRect(ctx, sx - tw / 2 - 7, sy - 30, tw + 14, 19, 6); ctx.fill();
    ctx.fillStyle = "#fff"; ctx.fillText(txt, sx, sy - 13);

    if (hover.curve >= 0 && hover.curve < SHIFT_N) {
      const j = hover.curve, x = X(j / SHIFT_N), y = Y(curve[j]);
      ctx.setLineDash([4, 4]); ctx.strokeStyle = "rgba(23,32,51,0.35)"; ctx.lineWidth = 1;
      ctx.beginPath(); ctx.moveTo(x, M.t); ctx.lineTo(x, M.t + ph); ctx.stroke();
      ctx.setLineDash([]);
      ctx.beginPath(); ctx.arc(x, y, 5, 0, Math.PI * 2);
      ctx.fillStyle = "#172033"; ctx.fill(); ctx.strokeStyle = "#fff"; ctx.lineWidth = 2; ctx.stroke();
    }
    canvas._geom = { X, Y, M, pw, ph, yInfo, kind: "curve" };
  }

  /* ---------------- 悬停 / 点击交互 ---------------- */
  function bindHover(canvas, key, onMove) {
    canvas.addEventListener("mousemove", (e) => {
      if (!lastData || !canvas._geom) return;
      const rect = canvas.getBoundingClientRect();
      const mx = e.clientX - rect.left;
      const g = canvas._geom;
      const tip = getTip(canvas);
      const res = onMove(mx, g, lastData);
      if (res === null) { hover[key] = -1; tip.style.display = "none"; redraw(key); return; }
      hover[key] = res.idx;
      redraw(key);
      tip.innerHTML = res.html;
      tip.style.display = "block";
      const x = res.x;
      let left = x + 14;
      if (left + 210 > rect.width) left = x - 216;
      tip.style.left = Math.max(4, left) + "px";
      tip.style.top = Math.max(8, res.y - 48) + "px";
    });
    canvas.addEventListener("mouseleave", () => {
      hover[key] = -1;
      const t = tips[canvas.id];
      if (t) t.style.display = "none";
      redraw(key);
    });
  }
  function redraw(key) {
    if (!lastData) return;
    if (key === "scan") drawScan(lastData);
    else if (key === "field") drawField(lastData);
    else drawOptical(lastData);
  }

  bindHover(els.scanCanvas, "scan", (mx, g, d) => {
    if (mx < g.M.l - 6 || mx > g.M.l + g.pw + 6) return null;
    // X(k)=M.l + k*pw/200（k=0..200 含 b=2.00）
    const kk = Math.max(0, Math.min(OFF_BINS - 1,
      Math.round(((mx - g.M.l) / g.pw) * 200)));
    const sp = d.scan[kk];
    const isRec = d.recommendation.status === "OK" && d.recommendation.off_index === kk;
    return {
      idx: kk, x: g.X(sp.off), y: g.Y(sp.peak),
      html: `档 k=${sp.k}　b=${sp.off.toFixed(2)}<br>M=${sp.peak.toFixed(9)}${isRec ? "　<span style='color:#7ee2b0'>★ 最短合格</span>" : ""}<br>热点 i=${sp.hotspotIndex} u=${sp.hotspot_u.toFixed(6)}`,
    };
  });

  bindHover(els.fieldCanvas, "field", (mx, g, d) => {
    const N = d.field_theta.length;
    if (mx < g.M.l - 6 || mx > g.M.l + g.pw + 6) return null;
    // 轴域 u∈[0,1]，网格点 u=i/N（i=0..N-1；u=1 与 u=0 周期重合）
    const ii = Math.max(0, Math.min(N - 1,
      Math.round(((mx - g.M.l) / g.pw) * N)));
    return {
      idx: ii, x: g.X(ii / N), y: g.Yt(d.field_theta[ii]),
      html: `u=${(ii / N).toFixed(6)}（i=${ii}）<br>θ=${d.field_theta[ii].toFixed(9)}<br>q=${d.source_q[ii].toFixed(6)}`,
    };
  });

  bindHover(els.curveCanvas, "curve", (mx, g, d) => {
    if (mx < g.M.l - 6 || mx > g.M.l + g.pw + 6) return null;
    // 曲线点 s=j/64（j=0..63），轴域 s∈[0,1]
    const jj = Math.max(0, Math.min(SHIFT_N - 1,
      Math.round(((mx - g.M.l) / g.pw) * SHIFT_N)));
    const isPeak = (d.optical_peaks || []).some((p) => p.index === jj);
    return {
      idx: jj, x: g.X(jj / SHIFT_N), y: g.Y(d.optical_curve[jj]),
      html: `j=${jj}　s=${(jj / SHIFT_N).toFixed(6)}<br>T=${d.optical_curve[jj].toFixed(12)}${isPeak ? "　<span style='color:#ff8fa0'>★ 光学峰</span>" : ""}<br><span style='color:#9ad0ff'>点击设为横移格</span>`,
    };
  });

  // 点击透光曲线 -> 选择横移格并重新热算
  els.curveCanvas.addEventListener("click", (e) => {
    if (!lastData || !els.curveCanvas._geom) return;
    const rect = els.curveCanvas.getBoundingClientRect();
    const mx = e.clientX - rect.left;
    const g = els.curveCanvas._geom;
    if (mx < g.M.l || mx > g.M.l + g.pw) return;
    const j = clampInt(Math.round(((mx - g.M.l) / g.pw) * SHIFT_N), 0, 63);
    if (j === parseInt(els.sjNum.value, 10)) { drawOptical(lastData); return; }
    els.sjNum.value = j; els.sjRange.value = j; updateSj();
    document.querySelectorAll(".btn-preset").forEach((b) => b.classList.remove("active"));
    solve();
  });

  let resizeTimer = null;
  window.addEventListener("resize", () => {
    clearTimeout(resizeTimer);
    resizeTimer = setTimeout(() => { if (lastData) { drawScan(lastData); drawField(lastData); drawOptical(lastData); } }, 120);
  });

  /* ---------------- 启动：默认 T24A（L=0.105）自动求解 ---------------- */
  updateZt();
  updateSj();
  solve();
})();
