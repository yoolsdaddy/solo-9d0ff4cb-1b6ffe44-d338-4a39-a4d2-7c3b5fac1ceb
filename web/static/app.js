/* 双光栅试算页前端：参数同步、调用 Flask/C++ 求解、Canvas 绘制 64 点曲线、
   列出全部最高点；任何 ok=false（含 POWER_DRIFT）都清空曲线与峰表。 */
(function () {
  "use strict";

  const SHIFT_N = 64;
  const DRIFT_LIMIT = 1e-9;

  const $ = (id) => document.getElementById(id);
  const els = {
    r1Range: $("r1_range"), r1Num: $("r1_num"),
    r2Range: $("r2_range"), r2Num: $("r2_num"),
    gearRange: $("gear_range"), gearNum: $("gear_num"),
    ztFrac: $("zt_frac"), samples: $("samples"),
    btn: $("solve_btn"),
    errorBanner: $("error_banner"), errorMsg: $("error_msg"),
    answerText: $("answer_text"), peakChips: $("peak_chips"),
    tmax: $("stat_tmax"), npeaks: $("stat_npeaks"), ms: $("stat_ms"),
    wall: $("stat_wall"), drift: $("stat_drift"),
    canvas: $("curve_canvas"), chartEmpty: $("chart_empty"),
    peaksBody: $("peaks_body"), diag: $("diag_json"),
  };

  let lastData = null;
  let hoverIdx = -1;
  let tip = null;

  /* ---------------- 参数控件同步 ---------------- */
  function bindPair(rangeEl, numEl, onInput) {
    rangeEl.addEventListener("input", () => { numEl.value = rangeEl.value; onInput && onInput(); });
    numEl.addEventListener("input", () => {
      let v = parseFloat(numEl.value);
      if (Number.isFinite(v)) {
        v = Math.min(parseFloat(numEl.max), Math.max(parseFloat(numEl.min), v));
        rangeEl.value = v;
      }
      onInput && onInput();
    });
  }
  bindPair(els.r1Range, els.r1Num);
  bindPair(els.r2Range, els.r2Num);
  bindPair(els.gearRange, els.gearNum, updateZt);
  els.gearNum.addEventListener("input", updateZt);
  function updateZt() {
    const k = clampInt(parseInt(els.gearNum.value, 10), 0, 128);
    els.gearRange.value = k;
    els.ztFrac.textContent = `${k} / 128 = ${(k / 128).toFixed(3)}`;
  }
  function clampInt(v, lo, hi) {
    if (!Number.isFinite(v)) v = lo;
    return Math.min(hi, Math.max(lo, v | 0));
  }

  const PRESETS = {
    A: { r1: 0.24, r2: 0.22, gear: 0, samples: 128 },
    B: { r1: 0.24, r2: 0.22, gear: 64, samples: 128 },
    C: { r1: 0.25, r2: 0.25, gear: 32, samples: 65536 },
  };
  document.querySelectorAll(".btn-preset").forEach((btn) => {
    btn.addEventListener("click", () => {
      const p = PRESETS[btn.dataset.preset];
      els.r1Num.value = p.r1; els.r1Range.value = p.r1;
      els.r2Num.value = p.r2; els.r2Range.value = p.r2;
      els.gearNum.value = p.gear; els.gearRange.value = p.gear;
      els.samples.value = String(p.samples);
      updateZt();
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
    if (!Number.isFinite(r1) || r1 < 0.1 || r1 > 0.9) throw new Error("前片开口比 r1 必须在 0.1～0.9 之间");
    if (!Number.isFinite(r2) || r2 < 0.1 || r2 > 0.9) throw new Error("后片开口比 r2 必须在 0.1～0.9 之间");
    if (!Number.isInteger(gear) || gear < 0 || gear > 128) throw new Error("间距档 k 必须是 0～128 的整数");
    if (!Number.isInteger(samples) || samples < 64 || samples > 65536 || (samples & (samples - 1)) !== 0)
      throw new Error("采样数 N 必须是 64～65536 之间的 2 的幂");
    return { r1, r2, gear, samples };
  }

  function setLoading(on) {
    els.btn.disabled = on;
    els.btn.classList.toggle("loading", on);
    els.btn.querySelector(".btn-label").textContent = on ? "求解中…" : "开始求解";
  }

  function showError(message) {
    els.errorMsg.textContent = message;
    els.errorBanner.hidden = false;
    els.chartEmpty.textContent = "曲线已撤下：求解未通过（功率漂移超限或求解错误）";
    els.chartEmpty.classList.remove("hidden");
    els.answerText.textContent = "本次求解未返回可用曲线，请按提示调整参数或检查求解器。";
    els.peakChips.innerHTML = "";
    els.peaksBody.innerHTML = '<tr><td colspan="4" class="muted">曲线已撤下</td></tr>';
    els.tmax.textContent = "—"; els.npeaks.textContent = "—";
    els.ms.textContent = "—"; els.wall.textContent = "进程墙钟 —";
    els.drift.textContent = "—"; els.drift.className = "stat-value";
    els.diag.textContent = "（无成功结果）";
    lastData = null;
    clearCanvas();
  }

  function clearCanvas() {
    const canvas = els.canvas;
    const ctx = canvas.getContext("2d");
    const dpr = window.devicePixelRatio || 1;
    const W = canvas.clientWidth || 800, H = canvas.clientHeight || 420;
    canvas.width = Math.round(W * dpr); canvas.height = Math.round(H * dpr);
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, W, H);
    if (tip) tip.style.display = "none";
  }

  async function solve() {
    let params;
    try { params = readParams(); } catch (e) { showError(e.message); return; }
    setLoading(true);
    try {
      const resp = await fetch("/api/solve", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify(params),
      });
      let data = null;
      try { data = await resp.json(); } catch (_) { /* ignore */ }
      if (!resp.ok || !data || data.ok !== true) {
        const msg = (data && data.error && data.error.message) ||
          `服务返回错误（HTTP ${resp.status}）`;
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
  // 回车提交（数字框内）
  document.querySelectorAll("input[type=number]").forEach((inp) => {
    inp.addEventListener("keydown", (e) => { if (e.key === "Enter") solve(); });
  });

  /* ---------------- 结果渲染 ---------------- */
  function fmt(x, n = 6) { return Number(x).toFixed(n); }
  function fmtSci(x) { return Number(x).toExponential(2); }

  function renderResult(d) {
    lastData = d;
    els.errorBanner.hidden = true;
    els.chartEmpty.classList.add("hidden");

    const peaks = d.peaks || [];
    const maxT = d.max_transmission;
    els.tmax.textContent = fmt(maxT, 6);
    els.npeaks.textContent = String(d.n_peaks || peaks.length);
    els.ms.textContent = fmt(d.timing.solve_ms, 2) + " ms";
    const wall = d.timing.wall_ms;
    const vmhwm = d.process && d.process.vm_hwm_kb;
    els.wall.textContent = `进程墙钟 ${wall !== undefined ? fmt(wall, 1) : "—"} ms` +
      (vmhwm > 0 ? ` · 求解器 VmHWM ${(vmhwm / 1024).toFixed(1)} MiB` : "");

    const drift = d.power.relative_drift;
    els.drift.textContent = fmtSci(drift) + (drift < DRIFT_LIMIT ? " ✓" : " ✗");
    els.drift.className = "stat-value " + (drift < DRIFT_LIMIT ? "drift-ok" : "drift-bad");

    // 文字答案
    const peakDesc = peaks.map((p) => `s=${fmt(p.shift_fraction, 6)}（j=${p.index}）`).join("、");
    els.answerText.innerHTML =
      `在一周期 64 个等距横移位置中，共找到 <span class="peak-word">${peaks.length}</span> 个全局最高点：` +
      `最大透光率 <span class="big">${fmt(maxT, 6)}</span>（以前片入射功率为单位）。` +
      (peaks.length ? ` 对应横移 <b>${peakDesc}</b>；即后片相对前片横移 <span class="big">${fmt(peaks[0].shift_fraction, 4)} d</span>` +
        (peaks.length > 1 ? ` 等 ${peaks.length} 个等价/并列位置` : "") + `。` : "");

    els.peakChips.innerHTML = peaks.map((p) =>
      `<span class="peak-chip"><span class="j">j=${p.index}</span>s=${fmt(p.shift_fraction, 6)}` +
      `<span class="muted">δ=${fmt(p.shift_fraction, 4)}d</span></span>`).join("");

    els.peaksBody.innerHTML = peaks.map((p) => `
      <tr class="peak-row">
        <td>${p.index}</td>
        <td>${p.index}/${SHIFT_N} = ${fmt(p.shift_fraction, 6)}</td>
        <td>${fmt(p.shift_fraction, 6)} d</td>
        <td>${fmt(p.transmission, 12)}</td>
      </tr>`).join("");

    els.diag.textContent = JSON.stringify(d, null, 2);
    drawChart();
  }

  /* ---------------- Canvas 曲线 ---------------- */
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

  function chartGeom() {
    const canvas = els.canvas;
    const dpr = window.devicePixelRatio || 1;
    const W = canvas.clientWidth || 800;
    const H = canvas.clientHeight || 420;
    if (canvas.width !== Math.round(W * dpr) || canvas.height !== Math.round(H * dpr)) {
      canvas.width = Math.round(W * dpr);
      canvas.height = Math.round(H * dpr);
    }
    const ctx = canvas.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    const M = { l: 66, r: 22, t: 26, b: 52 };
    return { ctx, W, H, M, pw: W - M.l - M.r, ph: H - M.t - M.b };
  }

  function drawChart() {
    if (!lastData) { clearCanvas(); return; }
    const { ctx, W, H, M, pw, ph } = chartGeom();
    ctx.clearRect(0, 0, W, H);
    const curve = lastData.curve;
    const peaks = lastData.peaks || [];
    const yInfo = niceTicks(lastData.max_transmission * 1.08 || 0.01, 5);

    const X = (s) => M.l + s * pw;
    const Y = (v) => M.t + ph - (v / yInfo.max) * ph;

    // 网格 + y 刻度
    ctx.font = "12px " + getComputedStyle(document.body).fontFamily;
    ctx.textAlign = "right"; ctx.textBaseline = "middle";
    yInfo.ticks.forEach((v) => {
      const y = Y(v);
      ctx.strokeStyle = v === 0 ? "#c6cfdf" : "#edf1f8";
      ctx.lineWidth = 1;
      ctx.beginPath(); ctx.moveTo(M.l, y); ctx.lineTo(W - M.r, y); ctx.stroke();
      ctx.fillStyle = "#7a8499";
      ctx.fillText(v >= 0.01 ? v.toFixed(3).replace(/0+$/, "").replace(/\.$/, "") : v.toExponential(0),
        M.l - 8, y);
    });

    // x 刻度（每 1/8）
    ctx.textAlign = "center"; ctx.textBaseline = "top";
    for (let k = 0; k <= 8; k++) {
      const s = k / 8;
      const x = X(s);
      ctx.strokeStyle = "#edf1f8";
      ctx.beginPath(); ctx.moveTo(x, M.t); ctx.lineTo(x, M.t + ph); ctx.stroke();
      ctx.fillStyle = "#7a8499";
      ctx.fillText(k === 0 ? "0" : (k === 8 ? "1" : s.toFixed(3).replace(/0+$/, "").replace(/\.$/, "")),
        x, M.t + ph + 9);
    }

    // 坐标轴
    ctx.strokeStyle = "#9aa5ba"; ctx.lineWidth = 1.4;
    ctx.beginPath(); ctx.moveTo(M.l, M.t); ctx.lineTo(M.l, M.t + ph); ctx.lineTo(W - M.r, M.t + ph); ctx.stroke();

    // 轴标题
    ctx.fillStyle = "#4a5568"; ctx.font = "13px sans-serif";
    ctx.textAlign = "center"; ctx.textBaseline = "bottom";
    ctx.fillText("横移分数 s = δ/d（一个周期内）", M.l + pw / 2, H - 8);
    ctx.save();
    ctx.translate(16, M.t + ph / 2); ctx.rotate(-Math.PI / 2);
    ctx.textBaseline = "middle";
    ctx.fillText("透光率 T(s) / P_in,1", 0, 0);
    ctx.restore();

    // 曲线下面积
    const grad = ctx.createLinearGradient(0, M.t, 0, M.t + ph);
    grad.addColorStop(0, "rgba(47,95,224,0.22)");
    grad.addColorStop(1, "rgba(47,95,224,0.01)");
    ctx.beginPath();
    ctx.moveTo(X(0), Y(0));
    curve.forEach((v, j) => ctx.lineTo(X(j / SHIFT_N), Y(v)));
    ctx.lineTo(X((SHIFT_N - 1) / SHIFT_N), Y(0));
    ctx.closePath();
    ctx.fillStyle = grad; ctx.fill();

    // 曲线
    ctx.beginPath();
    curve.forEach((v, j) => {
      const x = X(j / SHIFT_N), y = Y(v);
      if (j === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
    });
    ctx.strokeStyle = "#2f5fe0"; ctx.lineWidth = 2.4; ctx.lineJoin = "round"; ctx.stroke();

    // 普通采样点
    curve.forEach((v, j) => {
      const x = X(j / SHIFT_N), y = Y(v);
      ctx.beginPath(); ctx.arc(x, y, 2.4, 0, Math.PI * 2);
      ctx.fillStyle = "#fff"; ctx.fill();
      ctx.strokeStyle = "#2f5fe0"; ctx.lineWidth = 1.4; ctx.stroke();
    });

    // 悬停十字线 + 点
    if (hoverIdx >= 0 && hoverIdx < curve.length) {
      const x = X(hoverIdx / SHIFT_N), y = Y(curve[hoverIdx]);
      ctx.setLineDash([4, 4]); ctx.strokeStyle = "rgba(23,32,51,0.35)"; ctx.lineWidth = 1;
      ctx.beginPath(); ctx.moveTo(x, M.t); ctx.lineTo(x, M.t + ph); ctx.stroke();
      ctx.setLineDash([]);
      ctx.beginPath(); ctx.arc(x, y, 5, 0, Math.PI * 2);
      ctx.fillStyle = "#172033"; ctx.fill();
      ctx.strokeStyle = "#fff"; ctx.lineWidth = 2; ctx.stroke();
    }

    // 最高点：红色大圆点 + 两级防重叠标签
    const peakSet = new Set(peaks.map((p) => p.index));
    const labeled = [];
    peaks.forEach((p) => {
      const x = X(p.shift_fraction), y = Y(p.transmission);
      ctx.beginPath(); ctx.arc(x, y, 6, 0, Math.PI * 2);
      ctx.fillStyle = "#e23d57"; ctx.fill();
      ctx.lineWidth = 2.5; ctx.strokeStyle = "#fff"; ctx.stroke();
      // 标签避让
      let level = 0;
      while (labeled.some((q) => q.level === level && Math.abs(q.x - x) < 40)) level++;
      labeled.push({ x, level });
      const ly = y - 12 - level * 17;
      ctx.font = "bold 11.5px " + getComputedStyle(document.body).fontFamily;
      ctx.textAlign = "center"; ctx.textBaseline = "bottom";
      const text = `峰 j=${p.index}`;
      const tw = ctx.measureText(text).width;
      ctx.fillStyle = "rgba(226,61,87,0.92)";
      roundRect(ctx, x - tw / 2 - 6, ly - 15, tw + 12, 18, 6); ctx.fill();
      ctx.fillStyle = "#fff";
      ctx.fillText(text, x, ly - 1);
    });

    // 缓存几何供悬停
    els.canvas._geom = { X, Y, M, pw, ph, yInfo };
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

  /* ---------------- 悬停提示 ---------------- */
  function ensureTip() {
    if (tip) return tip;
    tip = document.createElement("div");
    tip.style.cssText = "position:absolute;pointer-events:none;background:#0f1730;color:#e8efff;" +
      "padding:7px 10px;border-radius:8px;font-size:12px;font-family:var(--mono);" +
      "display:none;z-index:5;box-shadow:0 6px 18px rgba(0,0,0,.25);white-space:nowrap;";
    els.canvas.parentElement.appendChild(tip);
    return tip;
  }
  els.canvas.addEventListener("mousemove", (e) => {
    if (!lastData || !els.canvas._geom) return;
    const rect = els.canvas.getBoundingClientRect();
    const mx = e.clientX - rect.left;
    const g = els.canvas._geom;
    const j = Math.round(((mx - g.M.l) / g.pw) * (SHIFT_N - 1));
    if (j < 0 || j >= SHIFT_N) { hoverIdx = -1; tip.style.display = "none"; drawChart(); return; }
    if (j !== hoverIdx) { hoverIdx = j; drawChart(); }
    const p = lastData;
    const isPeak = (p.peaks || []).some((pk) => pk.index === j);
    const t = ensureTip();
    t.innerHTML = `j=${j}　s=${(j / SHIFT_N).toFixed(6)}<br>T=${p.curve[j].toFixed(12)}${isPeak ? "　<span style='color:#ff8fa0'>★ 最高点</span>" : ""}`;
    t.style.display = "block";
    const x = g.X(j / SHIFT_N);
    let left = x + 14;
    if (left + 190 > rect.width) left = x - 196;
    t.style.left = left + "px";
    t.style.top = Math.max(8, g.Y(p.curve[j]) - 46) + "px";
  });
  els.canvas.addEventListener("mouseleave", () => {
    hoverIdx = -1;
    if (tip) tip.style.display = "none";
    drawChart();
  });

  let resizeTimer = null;
  window.addEventListener("resize", () => {
    clearTimeout(resizeTimer);
    resizeTimer = setTimeout(() => { if (lastData) drawChart(); else clearCanvas(); }, 120);
  });

  /* ---------------- 启动：自动求解默认样例 ---------------- */
  updateZt();
  solve();
})();
