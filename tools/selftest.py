#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
双光栅脉冲积热试算 —— 端到端样例自测（仅使用 Python 标准库）。

覆盖任务书全部自测条款（光学基线条款保留回归）：
  光学：
  1. 解析曲线 RMSE：(r1,r2)=(0.24,0.22) 的零距(k=0)与半距(k=64)样例，
     N=64 vs 128，要求细档更小或两档均 <1e-8；
  2. RSS：(0.25,0.25) k=32 N=65536 光学进程 <= 32 MiB；
  3. 可复现：A/B/C 交替各 10 轮（30 进程）曲线/峰位逐位一致；
  4. 功率漂移 < 1e-9；输入校验与错误契约。
  热学（本轮任务）：
  5. 解析例 (r1,r2)=(0.24,0.31)、k=0、j=32 半周期、t_on=t_off=0.1：
     独立傅里叶解析峰温对照，N=128 误差须 < N=64（或两档均 <1e-8），
     并与独立 Python DFT 网格谱实现逐值对照；
  6. 同一光路 N=65536、t_on=0.1，温升上限 0.105 与 0.10 交替各 5 次：
     0.105 -> b*=1.58(k=158)；0.10 -> NO_QUALIFYING_OFF（b=2 仍≈0.10065>0.10）；
     同限值 5 次指纹/数组完全一致；热学进程 VmHWM <= 32 MiB；
  7. 热学输入校验契约（t_on/shift_j/limit/N/r/gear 非法均结构化拒绝）。

用法：
  python3 tools/selftest.py [--solver build/solver] [--rounds 10]
                            [--thermal-rounds 5] [--skip-rss] [--no-builtin]
                            [--report build/selftest-report.json]
退出码 0 表示全部通过。
"""

import argparse
import hashlib
import json
import math
import os
import resource
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SHIFT_N = 64
DRIFT_LIMIT = 1e-9
RSS_LIMIT_KIB = 32 * 1024  # 32 MiB

# 三组光学样例（与原任务书一一对应）
GROUP_A = {"name": "A_0.24_0.22_k0", "r1": 0.24, "r2": 0.22, "gear": 0, "samples": 128}
GROUP_B = {"name": "B_0.24_0.22_k64", "r1": 0.24, "r2": 0.22, "gear": 64, "samples": 128}
GROUP_C = {"name": "C_0.25_0.25_k32_N65536", "r1": 0.25, "r2": 0.25, "gear": 32, "samples": 65536}
GROUPS = [GROUP_A, GROUP_B, GROUP_C]

# 热学题面解析例：开口比 (r1,r2)=(0.24,0.31)，零距 k=0，横移半周期 j=32，
# 开光 a=0.1、关光 b=0.1。该光路下热源恰为连续矩形 q(u)=1_[0,0.24)(u)。
THERMAL_CASE = {"r1": 0.24, "r2": 0.31, "gear": 0, "shift_j": 32, "t_on": 0.1}
THERMAL_ALPHA = 0.01
THERMAL_GAMMA = 1.0
THERMAL_OFF_BINS = 201

SANITIZER_MARKERS = (
    "AddressSanitizer", "UndefinedBehaviorSanitizer", "LeakSanitizer",
    "runtime error:", "ERROR: ",
)


# ---------------------------------------------------------------------------
# 解析参考曲线：零距 / 半距下退化为周期圆弧（矩形开口）重叠长度
# ---------------------------------------------------------------------------
def arc_pieces(start, length):
    """把周期 [0,1) 上的圆弧 (start, start+length) 切成 [0,1] 内的线段。"""
    st = start % 1.0
    if st < 0:
        st += 1.0
    end = st + length
    if end <= 1.0 + 1e-15:
        return [(st, end)]
    return [(st, 1.0), (0.0, end - 1.0)]


def arc_overlap(a0, la, b0, lb):
    total = 0.0
    for alo, ahi in arc_pieces(a0, la):
        for blo, bhi in arc_pieces(b0, lb):
            total += max(0.0, min(ahi, bhi) - max(alo, blo))
    return total


def analytic_curve(r1, r2, gear, n_shift=SHIFT_N):
    """k=0：前片开口弧起点 0；k=64(zT/2)：传播使前片像平移半周期，弧起点 0.5。
    后片横移 s_j=j/n_shift，其开口弧起点即 s_j。"""
    if gear == 0:
        a0 = 0.0
    elif gear == 64:
        a0 = 0.5
    else:
        raise ValueError("解析参考曲线仅覆盖 k=0 与 k=64")
    return [arc_overlap(a0, r1, j / n_shift, r2) for j in range(n_shift)]


def rmse(x, y):
    return math.sqrt(sum((a - b) ** 2 for a, b in zip(x, y)) / len(x))


# ---------------------------------------------------------------------------
# 求解器进程封装
# ---------------------------------------------------------------------------
class SolverRunner:
    def __init__(self, bin_path: Path):
        self.bin = str(bin_path)
        self.is_asan = "asan" in bin_path.name.lower()

    def raw(self, payload, timeout=60):
        proc = subprocess.run(
            [self.bin], input=json.dumps(payload),
            text=True, capture_output=True, timeout=timeout,
        )
        sanitizer_hits = [m for m in SANITIZER_MARKERS if m in proc.stderr]
        data = None
        json_err = None
        try:
            data = json.loads(proc.stdout)
        except json.JSONDecodeError as exc:
            json_err = str(exc)
        return {
            "rc": proc.returncode,
            "stdout": proc.stdout,
            "stderr": proc.stderr,
            "data": data,
            "json_err": json_err,
            "sanitizer_hits": sanitizer_hits,
        }

    def solve(self, payload, timeout=60):
        r = self.raw(payload, timeout)
        if r["sanitizer_hits"]:
            raise AssertionError(
                f"求解器出现消毒报告 {r['sanitizer_hits']}\nstderr:\n{r['stderr'][:2000]}")
        if r["json_err"] is not None:
            raise AssertionError(f"求解器输出不是 JSON: {r['json_err']}\nstdout={r['stdout'][:500]}")
        if r["rc"] != 0:
            raise AssertionError(f"求解器退出码 {r['rc']}\nstderr={r['stderr'][:1000]}")
        if not r["data"].get("ok"):
            raise AssertionError(f"求解器返回 ok=false: {r['data'].get('error')}")
        return r["data"]


def peak_indices(data):
    return [p["index"] for p in data["peaks"]]


def curve_fingerprint(curve):
    h = hashlib.sha256()
    for v in curve:
        h.update(repr(float(v)).encode("ascii"))
        h.update(b"\n")
    return h.hexdigest()[:16]


def timing_stats(values):
    s = sorted(values)
    n = len(s)
    med = s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2])
    return {"min_ms": round(min(values), 4), "median_ms": round(med, 4),
            "max_ms": round(max(values), 4)}


# ---------------------------------------------------------------------------
# 各测试阶段
# ---------------------------------------------------------------------------
def phase_builtin(runner, report):
    print("\n[0] C++ 内置自检 (solver --selftest)")
    proc = subprocess.run([runner.bin, "--selftest"], capture_output=True, text=True, timeout=180)
    print(proc.stdout.strip())
    if proc.stderr.strip():
        print("    stderr:", proc.stderr.strip()[:800])
    hits = [m for m in SANITIZER_MARKERS if m in (proc.stdout + proc.stderr)]
    if proc.returncode != 0 or hits:
        raise AssertionError(f"内置自检失败 rc={proc.returncode} sanitizer={hits}")
    report["builtin_selftest"] = "PASS"


def phase_rmse(runner, report):
    print("\n[1] 解析曲线 RMSE：(0.24,0.22) 零距 k=0 / 半距 k=64，N=64 vs 128")
    rows = []
    all_pass = True
    for gear, label in ((0, "zero-k0"), (64, "half-k64")):
        analytic = analytic_curve(0.24, 0.22, gear)
        an_peaks = [j for j, v in enumerate(analytic) if v >= max(analytic) - 1e-12]
        row = {"case": label, "gear": gear, "analytic_max": max(analytic),
               "analytic_peak_indices": an_peaks, "grids": {}}
        for n in (64, 128):
            d = runner.solve({"r1": 0.24, "r2": 0.22, "gear": gear, "samples": n})
            assert len(d["curve"]) == SHIFT_N, "曲线必须恰为 64 个横移点"
            e = rmse(d["curve"], analytic)
            pk = peak_indices(d)
            drift = d["power"]["relative_drift"]
            assert drift < DRIFT_LIMIT, f"漂移 {drift} 超限"
            assert pk == an_peaks, f"{label} N={n} 峰位 {pk} != 解析 {an_peaks}"
            row["grids"][str(n)] = {
                "rmse": e, "peak_indices": pk,
                "max_transmission": d["max_transmission"],
                "relative_drift": drift,
                "solve_ms": d["timing"]["solve_ms"],
            }
            print(f"    {label:9s} N={n:4d}  RMSE={e:.6e}  peaks={pk}  "
                  f"Tmax={d['max_transmission']:.12f}  drift={drift:.2e}  "
                  f"solve={d['timing']['solve_ms']:.3f} ms")
        e64 = row["grids"]["64"]["rmse"]
        e128 = row["grids"]["128"]["rmse"]
        finer_smaller = e128 < e64
        both_below = e64 < 1e-8 and e128 < 1e-8
        ok = finer_smaller or both_below
        all_pass &= ok
        row["criterion"] = {
            "rmse64": e64, "rmse128": e128,
            "finer_smaller": finer_smaller, "both_below_1e-8": both_below,
            "passed": ok,
        }
        print(f"    -> 判据: 细档更小={finer_smaller} (比值 {e128/e64:.4f}), "
              f"两档均<1e-8={both_below} => {'PASS' if ok else 'FAIL'}")
        rows.append(row)
    report["rmse_analytic"] = rows
    if not all_pass:
        raise AssertionError("RMSE 收敛判据未满足")


def phase_rss(runner, report, skip_rss):
    print("\n[2] RSS 限额：(0.25,0.25) k=32 N=65536")
    d = runner.solve({"r1": 0.25, "r2": 0.25, "gear": 32, "samples": 65536})
    rss_kb = d["process"]["peak_rss_kb"]          # getrusage ru_maxrss
    vmhwm_kb = d["process"].get("vm_hwm_kb", -1)  # /proc/self/status VmHWM（求解器自身）
    ru = resource.getrusage(resource.RUSAGE_CHILDREN)
    child_max_kb = ru.ru_maxrss
    print(f"    求解器 VmHWM 峰值 RSS = {vmhwm_kb} KiB = {vmhwm_kb/1024:.2f} MiB"
          f"（求解器镜像自身，主判据）")
    print(f"    getrusage ru_maxrss   = {rss_kb} KiB = {rss_kb/1024:.2f} MiB"
          f"（含 Python fork 启动窗口，保守口径）")
    print(f"    RUSAGE_CHILDREN.ru_maxrss = {child_max_kb} KiB（父进程交叉核对）")
    print(f"    限额 32 MiB = {RSS_LIMIT_KIB} KiB")
    print(f"    peaks={peak_indices(d)} Tmax={d['max_transmission']:.12f} "
          f"solve={d['timing']['solve_ms']:.2f} ms drift={d['power']['relative_drift']:.2e}")
    info = {"vmhwm_kib": vmhwm_kb,
            "self_reported_peak_rss_kib": rss_kb,
            "children_rusage_maxrss_kib": child_max_kb,
            "limit_kib": RSS_LIMIT_KIB, "skip": skip_rss,
            "peaks": peak_indices(d), "max_transmission": d["max_transmission"],
            "solve_ms": d["timing"]["solve_ms"],
            "relative_drift": d["power"]["relative_drift"]}
    report["rss_sample_c"] = info
    if not skip_rss:
        # 主判据：求解器进程自身 VmHWM 必须 <= 32 MiB
        if vmhwm_kb is None or vmhwm_kb <= 0:
            raise AssertionError("求解器未上报 VmHWM")
        if vmhwm_kb > RSS_LIMIT_KIB:
            raise AssertionError(f"求解器 VmHWM {vmhwm_kb} KiB 超过 32 MiB 限额")
        # 保守口径：即便计入启动器 fork 窗口的 ru_maxrss 也不得超限
        if rss_kb > RSS_LIMIT_KIB:
            raise AssertionError(f"ru_maxrss {rss_kb} KiB 超过 32 MiB 限额")
        if child_max_kb > RSS_LIMIT_KIB:
            raise AssertionError(f"RUSAGE_CHILDREN RSS {child_max_kb} KiB 超过限额")
        print("    -> RSS 判据 PASS（VmHWM 与保守 ru_maxrss 均 < 32 MiB）")
    else:
        print("    -> --skip-rss：跳过限额断言（ASan 构建内存开销大，属预期）")
    # 物理正确性快检
    if peak_indices(d) != [0, 32]:
        raise AssertionError(f"C 样例峰位应为 [0,32]， got {peak_indices(d)}")
    if abs(d["max_transmission"] - 0.125) > 1e-8:
        raise AssertionError(f"C 样例 Tmax 应≈0.125， got {d['max_transmission']}")
    if d["power"]["relative_drift"] >= DRIFT_LIMIT:
        raise AssertionError("C 样例漂移超限")


def phase_repro(runner, report, rounds):
    print(f"\n[3] 可复现：三组样例 A/B/C 交替各跑 {rounds} 轮（共 {3*rounds} 个进程）")
    history = {g["name"]: {"curves": [], "peaks": [], "fingerprints": [],
                           "solve_ms": [], "drift": [], "rss_kb": []}
               for g in GROUPS}
    wall_start = time.perf_counter()
    for rnd in range(rounds):
        for g in GROUPS:  # 每轮严格 A -> B -> C，整体交替
            d = runner.solve({"r1": g["r1"], "r2": g["r2"],
                              "gear": g["gear"], "samples": g["samples"]})
            h = history[g["name"]]
            h["curves"].append(d["curve"])
            h["peaks"].append(peak_indices(d))
            h["fingerprints"].append(curve_fingerprint(d["curve"]))
            h["solve_ms"].append(d["timing"]["solve_ms"])
            h["drift"].append(d["power"]["relative_drift"])
            h["rss_kb"].append(d["process"]["peak_rss_kb"])
            if d["power"]["relative_drift"] >= DRIFT_LIMIT:
                raise AssertionError(f"{g['name']} 第 {rnd+1} 轮漂移超限")
    wall = time.perf_counter() - wall_start

    summary = {}
    for g in GROUPS:
        h = history[g["name"]]
        curves_same = all(c == h["curves"][0] for c in h["curves"])
        peaks_same = all(p == h["peaks"][0] for p in h["peaks"])
        fps_same = len(set(h["fingerprints"])) == 1
        expected_peaks = {
            "A_0.24_0.22_k0": [0, 1],
            "B_0.24_0.22_k64": [32, 33],
            "C_0.25_0.25_k32_N65536": [0, 32],
        }[g["name"]]
        peaks_ok = h["peaks"][0] == expected_peaks
        ok = curves_same and peaks_same and fps_same and peaks_ok
        summary[g["name"]] = {
            "rounds": rounds,
            "curve_bitwise_identical": curves_same,
            "peak_lists_identical": peaks_same,
            "curve_fingerprint": h["fingerprints"][0],
            "peak_indices": h["peaks"][0],
            "expected_peak_indices": expected_peaks,
            "peaks_match_analytic_structure": peaks_ok,
            "max_relative_drift": max(h["drift"]),
            "rss_kb_max": max(h["rss_kb"]),
            "timing": timing_stats(h["solve_ms"]),
            "passed": ok,
        }
        print(f"    {g['name']:26s} fp={h['fingerprints'][0]} peaks={h['peaks'][0]} "
              f"曲线逐位一致={curves_same} 峰位一致={peaks_same} "
              f"耗时中位数={summary[g['name']]['timing']['median_ms']:.3f}ms "
              f"最大漂移={max(h['drift']):.2e} => {'PASS' if ok else 'FAIL'}")
    print(f"    30 次交替求解总墙钟 {wall:.2f} s（含进程启动与 JSON 序列化）")
    report["reproducibility"] = {"rounds_per_group": rounds, "total_runs": 3 * rounds,
                                 "wall_seconds": round(wall, 3), "groups": summary}
    if not all(v["passed"] for v in summary.values()):
        raise AssertionError("可复现性检查失败")


def phase_contract(runner, report):
    print("\n[4] 错误契约与输入校验")
    cases = [
        ("r1 越界", {"r1": 1.2, "r2": 0.22, "gear": 0, "samples": 64}, "INVALID"),
        ("r2 越界", {"r1": 0.24, "r2": 0.05, "gear": 0, "samples": 64}, "INVALID"),
        ("gear 越界", {"r1": 0.24, "r2": 0.22, "gear": 129, "samples": 64}, "INVALID"),
        ("N 非 2 的幂", {"r1": 0.24, "r2": 0.22, "gear": 0, "samples": 100}, "INVALID"),
        ("N 超上限", {"r1": 0.24, "r2": 0.22, "gear": 0, "samples": 131072}, "INVALID"),
    ]
    for label, payload, expect in cases:
        r = runner.raw(payload)
        ok_json = r["data"] is not None and r["data"].get("ok") is False
        code = (r["data"] or {}).get("error", {}).get("code", "")
        good = ok_json and expect in code and not r["sanitizer_hits"]
        print(f"    [{'PASS' if good else 'FAIL'}] {label}: code={code} msg="
              f"{(r['data'] or {}).get('error', {}).get('message', r['stdout'][:80])}")
        if not good:
            raise AssertionError(f"错误契约用例失败: {label}")
    # 畸形 JSON
    proc = subprocess.run([runner.bin], input="{not json", text=True,
                         capture_output=True, timeout=30)
    try:
        d = json.loads(proc.stdout)
        good = d.get("ok") is False and "INVALID" in d.get("error", {}).get("code", "")
    except json.JSONDecodeError:
        good = False
    print(f"    [{'PASS' if good else 'FAIL'}] 畸形 JSON 返回结构化错误")
    if not good:
        raise AssertionError("畸形 JSON 未返回结构化错误")
    report["error_contract"] = "PASS"


# ---------------------------------------------------------------------------
# 热学解析参考（独立于 C++ 的 Python 实现）
# ---------------------------------------------------------------------------
def thermal_modal_factor(m, a, b, alpha=THERMAL_ALPHA, gamma=THERMAL_GAMMA):
    """周期稳态开光末模态乘子 f_m = (1/lambda_m)(1-e^{-lambda a})/(1-e^{-lambda(a+b)})。"""
    lam = gamma + alpha * (2.0 * math.pi * m) ** 2
    ea = math.exp(-lam * a)
    eab = math.exp(-lam * (a + b))
    return (1.0 / lam) * (1.0 - ea) / (1.0 - eab)


def thermal_rect_peak_ref(w, a, b, modes=40000):
    """连续矩形热源 q(u)=1_[0,w) 的解析峰温。

    对称正核下峰在弧心 u=w/2；配对傅里叶求和后为实数：
        M = w f_0 + 2 Σ_{m≥1} sin(π m w)/(π m) f_m。
    """
    total = w * thermal_modal_factor(0, a, b)
    for m in range(1, modes + 1):
        total += (2.0 * math.sin(math.pi * m * w) / (math.pi * m)
                  * thermal_modal_factor(m, a, b))
    return total


def thermal_grid_peak_ref(w, n, a, b):
    """与 C++ 相同的 N 点 DFT 谱方法的独立朴素实现（仅用于 N≤128 逐值对照）。

    q_i = [i/N < w]；正指数 DFT；桶 m 用有符号阶 q=m 或 m-N 取 lambda；
    模态乘子后逆 DFT；返回 (peak, argmax_index, theta_list)。
    """
    import cmath
    q = [1.0 if i / n < w else 0.0 for i in range(n)]
    qhat = []
    for m in range(n):
        acc = 0j
        for i in range(n):
            acc += q[i] * cmath.exp(+2j * math.pi * m * i / n)
        qhat.append(acc)
    theta = []
    for i in range(n):
        acc = 0.0 + 0j
        for m in range(n):
            qq = m if m <= n // 2 else m - n
            f = thermal_modal_factor(qq, a, b)
            acc += (qhat[m] / n) * f * cmath.exp(-2j * math.pi * m * i / n)
        theta.append(acc.real)
    idx = max(range(n), key=lambda i: theta[i])
    return theta[idx], idx, theta


def thermal_payload(n, limit, **over):
    p = {"task": "thermal", "r1": THERMAL_CASE["r1"], "r2": THERMAL_CASE["r2"],
         "gear": THERMAL_CASE["gear"], "samples": n,
         "shift_j": THERMAL_CASE["shift_j"], "t_on": THERMAL_CASE["t_on"],
         "temp_limit": limit}
    p.update(over)
    return p


def phase_thermal_analytic(runner, report):
    print("\n[5] 热学解析例收敛：r1=0.24,r2=0.31,k=0,j=32(半周期),t_on=t_off=0.1")
    rows = []
    all_pass = True
    ref_peak = thermal_rect_peak_ref(0.24, 0.1, 0.1, modes=40000)
    row = {"case": "T_pair_0.24_0.31_k0_j32_a0.1_b0.1",
           "source_rect_width": 0.24, "analytic_peak_b0.1": ref_peak, "grids": {}}
    errs = {}
    for n in (64, 128):
        d = runner.solve(thermal_payload(n, 0.105))
        assert len(d["scan"]) == THERMAL_OFF_BINS, "热学扫描必须恰为 201 档"
        assert d["params"]["shift_j"] == 32
        sp = d["scan"][10]  # k=10 -> b=0.10
        assert abs(sp["off"] - 0.1) < 1e-12, f"scan[10] off={sp['off']}"
        cpp_peak = sp["peak"]
        err = abs(cpp_peak - ref_peak)
        errs[n] = err
        # 与独立 Python 网格谱实现逐值对照（验证 C++ 热学数值路径）
        grid_peak, grid_idx, _ = thermal_grid_peak_ref(0.24, n, 0.1, 0.1)
        grid_diff = abs(cpp_peak - grid_peak)
        fidelity_ok = grid_diff < 1e-9
        drift = d["power"]["relative_drift"]
        assert drift < DRIFT_LIMIT, f"热学漂移 {drift} 超限"
        row["grids"][str(n)] = {
            "cpp_peak_b0.1": cpp_peak, "analytic_peak": ref_peak, "peak_error": err,
            "hotspot_index": sp["hotspot_index"], "hotspot_u": sp["hotspot_u"],
            "python_grid_ref_peak": grid_peak, "cpp_vs_grid_ref_diff": grid_diff,
            "grid_fidelity_ok": fidelity_ok, "relative_drift": drift,
            "solve_ms": d["timing"]["solve_ms"],
        }
        print(f"    N={n:4d}  C++峰={cpp_peak:.10f}  解析峰={ref_peak:.10f}  误差={err:.3e}  "
              f"热点i={sp['hotspot_index']}(u={sp['hotspot_u']:.5f})  与独立网格实现差={grid_diff:.2e}")
        if not fidelity_ok:
            raise AssertionError(f"热学 N={n} C++ 与独立网格谱参考不一致 diff={grid_diff}")
    e64, e128 = errs[64], errs[128]
    finer_smaller = e128 < e64
    both_below = e64 < 1e-8 and e128 < 1e-8
    ok = finer_smaller or both_below
    all_pass &= ok
    row["criterion"] = {"error64": e64, "error128": e128,
                        "finer_smaller": finer_smaller, "both_below_1e-8": both_below,
                        "passed": ok}
    print(f"    -> 判据: 128误差<64误差={finer_smaller}（比值 {e128/e64:.4f}）, "
          f"两档均<1e-8={both_below} => {'PASS' if ok else 'FAIL'}")
    rows.append(row)

    # 附加信息：开口比 0.31 作为等比矩形宽度的独立网格一致性（题面 (0.24,0.31)
    # 配对例的热源宽度是 r1=0.24；这里额外覆盖 w=0.31 矩形）。粗网格峰位量化
    # 会使 64->128 误差非单调，故只断言 C++ 与独立网格实现一致并记录收敛趋势。
    extra = {"case": "T_rect_width_0.31_equal_ratio", "grids": {}}
    ref31 = thermal_rect_peak_ref(0.31, 0.1, 0.1, modes=40000)
    for n in (64, 128):
        d = runner.solve(thermal_payload(n, 0.5, r1=0.31, r2=0.31))
        sp = d["scan"][10]
        grid_peak, _, _ = thermal_grid_peak_ref(0.31, n, 0.1, 0.1)
        diff = abs(sp["peak"] - grid_peak)
        extra["grids"][str(n)] = {"cpp_peak": sp["peak"], "analytic_peak": ref31,
                                  "peak_error": abs(sp["peak"] - ref31),
                                  "cpp_vs_grid_ref_diff": diff}
        print(f"    [附加] w=0.31 N={n}: C++={sp['peak']:.10f} 解析={ref31:.10f} "
              f"err={abs(sp['peak']-ref31):.3e} 网格对照差={diff:.2e}")
        if diff >= 1e-9:
            raise AssertionError(f"w=0.31 N={n} 与独立网格参考不一致 diff={diff}")
    report["thermal_analytic"] = {"cases": rows, "extra_rect_0.31": extra, "passed": all_pass}
    if not all_pass:
        raise AssertionError("热学解析收敛判据未满足")


def _thermal_fingerprint(d):
    """对确定性数值内容取指纹（排除 timing/process 等运行时字段）。"""
    canon = {
        "params": d["params"],
        "scan": [[sp["k"], sp["off"], sp["peak"], sp["hotspot_index"], sp["hotspot_u"]]
                 for sp in d["scan"]],
        "recommendation": d["recommendation"],
        "power": d["power"],
        "source_q": d["source_q"],
        "field_theta": d["field_theta"],
        "optical_curve": d["optical_curve"],
        "optical_peaks": d["optical_peaks"],
    }
    blob = json.dumps(canon, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(blob.encode("utf-8")).hexdigest()[:16]


def phase_thermal_repro(runner, report, rounds):
    print(f"\n[6] 热学 65536 点复现：L=0.105 与 L=0.10 交替各 {rounds} 次（共 {2*rounds} 个进程）")
    groups = {0.105: {"runs": [], "fps": set(), "peaks": [], "rec_k": [], "rss": []},
              0.10: {"runs": [], "fps": set(), "peaks": [], "rec_k": [], "rss": []}}
    wall_start = time.perf_counter()
    seq = []
    for rnd in range(rounds):
        for limit in (0.105, 0.10):  # 每轮严格 0.105 -> 0.10 交替
            seq.append(limit)
            d = runner.solve(thermal_payload(65536, limit))
            assert len(d["scan"]) == THERMAL_OFF_BINS
            # 扫描单调性
            peaks = [sp["peak"] for sp in d["scan"]]
            for k in range(1, THERMAL_OFF_BINS):
                assert peaks[k] <= peaks[k - 1] + 1e-12, f"扫描非单调 k={k}"
            fp = _thermal_fingerprint(d)
            g = groups[limit]
            g["runs"].append(d)
            g["fps"].add(fp)
            rec = d["recommendation"]
            g["rec_k"].append(rec["off_index"])
            g["peaks"].append(rec["peak"] if rec["status"] == "OK" else rec["max_off_peak"])
            g["rss"].append(d["process"].get("vm_hwm_kb", -1))
            if d["power"]["relative_drift"] >= DRIFT_LIMIT:
                raise AssertionError(f"热学复现漂移超限 L={limit} run={rnd}")
    wall = time.perf_counter() - wall_start

    # 独立解析参考核对关键值
    ref_158 = thermal_rect_peak_ref(0.24, 0.1, 1.58, modes=30000)
    ref_2 = thermal_rect_peak_ref(0.24, 0.1, 2.0, modes=30000)

    summary = {"sequence": seq, "rounds_per_limit": rounds, "wall_seconds": round(wall, 2), "limits": {}}
    expected = {
        0.105: {"status": "OK", "rec_k": 158, "ref_peak_at_rec": ref_158,
                "tol": 2e-6, "peak_field": "rec_peak"},
        0.10: {"status": "NO_QUALIFYING_OFF", "rec_k": -1, "ref_peak_at_rec": ref_2,
               "tol": 2e-6, "peak_field": "max_off_peak"},
    }
    all_ok = True
    for limit, exp in expected.items():
        g = groups[limit]
        d0 = g["runs"][0]
        rec = d0["recommendation"]
        status_ok = rec["status"] == exp["status"]
        k_ok = g["rec_k"] == [exp["rec_k"]] * rounds
        fp_ok = len(g["fps"]) == 1
        peak0 = g["peaks"][0]
        ref_ok = abs(peak0 - exp["ref_peak_at_rec"]) < exp["tol"]
        rss_max = max(g["rss"])
        rss_ok = 0 < rss_max <= RSS_LIMIT_KIB
        # 逐次数值完全一致（指纹覆盖全部数组）
        bit_ok = all(_thermal_fingerprint(d) == next(iter(g["fps"])) for d in g["runs"])
        ok = status_ok and k_ok and fp_ok and bit_ok and ref_ok and rss_ok
        all_ok &= ok
        info = {
            "status": rec["status"], "rec_off_index": rec["off_index"],
            "rec_off": rec.get("off"), "first_peak": peak0,
            "python_ref_peak": exp["ref_peak_at_rec"], "ref_diff": abs(peak0 - exp["ref_peak_at_rec"]),
            "fingerprint": next(iter(g["fps"])), "fingerprints_all": sorted(g["fps"]),
            "identical_across_runs": fp_ok and bit_ok,
            "rec_indices": g["rec_k"], "vmhwm_max_kib": rss_max,
            "vmhwm_max_mib": round(rss_max / 1024, 2),
            "rss_limit_kib": RSS_LIMIT_KIB, "rss_pass": rss_ok,
            "solve_ms_median": timing_stats([d["timing"]["solve_ms"] for d in g["runs"]])["median_ms"],
            "passed": ok,
        }
        summary["limits"][str(limit)] = info
        print(f"    L={limit:<5} status={rec['status']:<20s} k={rec['off_index']:<4} "
              f"M={peak0:.10f} (解析 {exp['ref_peak_at_rec']:.10f}, 差 {abs(peak0-exp['ref_peak_at_rec']):.1e})")
        print(f"           5 次指纹一致={fp_ok and bit_ok} fp={next(iter(g['fps']))} "
              f"VmHWM 最大={rss_max} KiB ({rss_max/1024:.2f} MiB) => {'PASS' if ok else 'FAIL'}")
    # 两个限值的结论必须不同（一个给建议、一个撤建议）
    if summary["limits"][str(0.105)]["rec_off_index"] == \
       summary["limits"][str(0.10)]["rec_off_index"]:
        all_ok = False
        print("    [FAIL] 两个限值的推荐档不应相同")
    report["thermal_repro"] = summary
    if not all_ok:
        raise AssertionError("热学 65536 交替复现/RSS 条款失败")


def phase_thermal_contract(runner, report):
    print("\n[7] 热学输入校验契约")
    cases = [
        ("t_on 过小", thermal_payload(128, 0.1, t_on=0.005), "INVALID"),
        ("t_on 过大", thermal_payload(128, 0.1, t_on=1.5), "INVALID"),
        ("shift_j=64", thermal_payload(128, 0.1, shift_j=64), "INVALID"),
        ("shift_j=-1", thermal_payload(128, 0.1, shift_j=-1), "INVALID"),
        ("shift_j 小数", thermal_payload(128, 0.1, shift_j=1.5), "INVALID"),
        ("limit=0", thermal_payload(128, 0.0), "INVALID"),
        ("limit 负", thermal_payload(128, -0.2), "INVALID"),
        ("N 非幂", thermal_payload(100, 0.1), "INVALID"),
        ("r1 越界", thermal_payload(128, 0.1, r1=1.2), "INVALID"),
        ("gear 越界", thermal_payload(128, 0.1, gear=129), "INVALID"),
    ]
    for label, payload, expect in cases:
        r = runner.raw(payload)
        good_json = r["data"] is not None and r["data"].get("ok") is False
        code = (r["data"] or {}).get("error", {}).get("code", "")
        good = good_json and expect in code and not r["sanitizer_hits"]
        print(f"    [{'PASS' if good else 'FAIL'}] {label}: code={code}")
        if not good:
            raise AssertionError(f"热学契约用例失败: {label} stdout={r['stdout'][:300]} stderr={r['stderr'][:300]}")
    report["thermal_contract"] = "PASS"


def main():
    ap = argparse.ArgumentParser(description="双光栅求解器端到端自测")
    ap.add_argument("--solver", default=str(ROOT / "build" / "solver"))
    ap.add_argument("--rounds", type=int, default=10)
    ap.add_argument("--skip-rss", action="store_true",
                    help="跳过 32MiB RSS 断言（用于 ASan 二进制）")
    ap.add_argument("--no-builtin", action="store_true", help="跳过 C++ --selftest")
    ap.add_argument("--thermal-rounds", type=int, default=5,
                    help="热学 65536 点两个限值交替各跑的次数（题面为 5）")
    ap.add_argument("--report", default=str(ROOT / "build" / "selftest-report.json"))
    args = ap.parse_args()

    solver_path = Path(args.solver).resolve()
    if not solver_path.exists():
        print(f"求解器不存在: {solver_path}；请先 make build", file=sys.stderr)
        return 2
    print(f"求解器: {solver_path}")
    print(f"Python: {sys.version.split()[0]}  平台: {os.uname().sysname} {os.uname().machine}")

    runner = SolverRunner(solver_path)
    report = {"solver": str(solver_path), "rounds": args.rounds,
              "thermal_rounds": args.thermal_rounds,
              "skip_rss": args.skip_rss, "phases": {}}
    t_start = time.perf_counter()
    try:
        if not args.no_builtin:
            phase_builtin(runner, report["phases"])
        phase_rmse(runner, report["phases"])
        phase_rss(runner, report["phases"], args.skip_rss)
        phase_repro(runner, report["phases"], args.rounds)
        phase_contract(runner, report["phases"])
        phase_thermal_analytic(runner, report["phases"])
        phase_thermal_repro(runner, report["phases"], args.thermal_rounds)
        phase_thermal_contract(runner, report["phases"])
    except AssertionError as exc:
        report["result"] = "FAIL"
        report["failure"] = str(exc)
        report["elapsed_seconds"] = round(time.perf_counter() - t_start, 2)
        Path(args.report).parent.mkdir(parents=True, exist_ok=True)
        Path(args.report).write_text(json.dumps(report, ensure_ascii=False, indent=2),
                                     encoding="utf-8")
        print(f"\nSELFTEST FAIL: {exc}", file=sys.stderr)
        return 1

    report["result"] = "PASS"
    report["elapsed_seconds"] = round(time.perf_counter() - t_start, 2)
    Path(args.report).parent.mkdir(parents=True, exist_ok=True)
    Path(args.report).write_text(json.dumps(report, ensure_ascii=False, indent=2),
                                 encoding="utf-8")
    print(f"\n================ SELFTEST PASS ================")
    print(f"全部条款通过，总耗时 {report['elapsed_seconds']} s；报告: {args.report}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
