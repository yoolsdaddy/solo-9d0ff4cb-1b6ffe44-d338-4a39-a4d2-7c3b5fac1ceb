#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
双光栅试算 —— 端到端样例自测（仅使用 Python 标准库）。

覆盖任务书的全部自测条款：
  1. 解析曲线 RMSE：(r1,r2)=(0.24,0.22) 的零距(k=0)与半距(k=64)样例，
     分别用采样数 N=64 与 N=128 驱动 C++ 求解器，与解析矩形重叠曲线
     （64 个横移节点 s_j=j/64）比较 RMSE；要求细档(128)更小，或两档均 <1e-8。
  2. RSS 限额：(0.25,0.25)、k=32（四分之一自成像）、N=65536 的常规求解进程
     峰值 RSS <= 32 MiB（读取求解器自报 getrusage(RUSAGE_SELF).ru_maxrss，
     并用 RUSAGE_CHILDREN 交叉核对）。
  3. 可复现：三组样例 A/B/C 按 A,B,C 交替各跑 10 轮（共 30 个独立进程），
     逐位比较 64 点曲线与全部峰位。
  4. 功率漂移：所有正常运行的 relative_drift 必须 < 1e-9。
  5. 输入校验与错误契约；若驱动的是 ASan 二进制，巡检 stderr 中的消毒报告。

用法：
  python3 tools/selftest.py [--solver build/solver] [--rounds 10]
                            [--skip-rss] [--no-builtin]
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

# 三组样例（与任务书一一对应）
GROUP_A = {"name": "A_0.24_0.22_k0", "r1": 0.24, "r2": 0.22, "gear": 0, "samples": 128}
GROUP_B = {"name": "B_0.24_0.22_k64", "r1": 0.24, "r2": 0.22, "gear": 64, "samples": 128}
GROUP_C = {"name": "C_0.25_0.25_k32_N65536", "r1": 0.25, "r2": 0.25, "gear": 32, "samples": 65536}
GROUPS = [GROUP_A, GROUP_B, GROUP_C]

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


def main():
    ap = argparse.ArgumentParser(description="双光栅求解器端到端自测")
    ap.add_argument("--solver", default=str(ROOT / "build" / "solver"))
    ap.add_argument("--rounds", type=int, default=10)
    ap.add_argument("--skip-rss", action="store_true",
                    help="跳过 32MiB RSS 断言（用于 ASan 二进制）")
    ap.add_argument("--no-builtin", action="store_true", help="跳过 C++ --selftest")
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
              "skip_rss": args.skip_rss, "phases": {}}
    t_start = time.perf_counter()
    try:
        if not args.no_builtin:
            phase_builtin(runner, report["phases"])
        phase_rmse(runner, report["phases"])
        phase_rss(runner, report["phases"], args.skip_rss)
        phase_repro(runner, report["phases"], args.rounds)
        phase_contract(runner, report["phases"])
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
