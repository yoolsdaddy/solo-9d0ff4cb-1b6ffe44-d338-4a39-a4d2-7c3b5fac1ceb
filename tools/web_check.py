#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Flask 试算页冒烟测试（需要 Flask 环境）：
  * GET / 页面与 /healthz；
  * POST /api/solve 三个样例经真实 C++ 子进程返回正确曲线/峰位/漂移；
  * 非法参数返回 400；
  * 模拟求解器返回 POWER_DRIFT 时接口返回 422 且响应不含 curve
    （前端据此报错并撤下曲线）。
用法: python tools/web_check.py [--solver build/solver]
"""

import argparse
import json
import os
import sys
from pathlib import Path
from unittest import mock

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--solver", default=str(ROOT / "build" / "solver"))
    args = ap.parse_args()
    os.environ["SOLVER_BIN"] = str(Path(args.solver).resolve())

    from web.app import app  # noqa: E402

    client = app.test_client()
    checks = 0

    def check(cond, name):
        nonlocal checks
        checks += 1
        print(f"  [{'PASS' if cond else 'FAIL'}] {name}")
        if not cond:
            raise AssertionError(name)

    print("[web] GET /")
    r = client.get("/")
    check(r.status_code == 200, f"首页 200（got {r.status_code}）")
    check("双光栅".encode("utf-8") in r.data, "首页包含中文标题")
    check(b"curve_canvas" in r.data, "首页包含光学曲线画布")
    check(b"scan_canvas" in r.data, "首页包含关光扫描画布")
    check(b"field_canvas" in r.data, "首页包含温度分布画布")
    check(b"shiftj_num" in r.data and b"ton_num" in r.data and b"limit_num" in r.data,
          "首页包含横移格/开光时长/温升上限输入")
    check(b"app.js" in r.data, "首页引用 app.js")
    rj = client.get("/static/app.js")
    check(rj.status_code == 200 and b"/api/thermal" in rj.data, "app.js 调用 /api/thermal")
    rc = client.get("/static/style.css")
    check(rc.status_code == 200 and b"scan_canvas" in rc.data, "style.css 包含新画布样式")

    print("[web] GET /healthz")
    r = client.get("/healthz")
    j = r.get_json()
    check(r.status_code == 200 and j.get("ok") is True and j.get("solver_exists") is True,
          f"healthz 报告求解器存在：{j}")

    print("[web] POST /api/solve 样例 A/B/C（真实 C++ 进程）")
    expected = {
        "A": ({"r1": 0.24, "r2": 0.22, "gear": 0, "samples": 128}, [0, 1]),
        "B": ({"r1": 0.24, "r2": 0.22, "gear": 64, "samples": 128}, [32, 33]),
        "C": ({"r1": 0.25, "r2": 0.25, "gear": 32, "samples": 65536}, [0, 32]),
    }
    for name, (payload, peaks) in expected.items():
        r = client.post("/api/solve", json=payload)
        j = r.get_json()
        check(r.status_code == 200 and j.get("ok") is True, f"{name} HTTP 200 ok（{r.status_code} {j.get('error')}）")
        check(len(j.get("curve", [])) == 64, f"{name} 曲线恰为 64 点")
        got = [p["index"] for p in j.get("peaks", [])]
        check(got == peaks, f"{name} 峰位 {got} == {peaks}")
        check(j["power"]["relative_drift"] < 1e-9, f"{name} 漂移 < 1e-9")
        check(j["timing"]["solve_ms"] >= 0, f"{name} 返回求解耗时")
        check("wall_ms" in j["timing"], f"{name} 返回进程墙钟")

    print("[web] 非法参数 -> 400")
    bad_cases = [
        {"r1": 1.2, "r2": 0.22, "gear": 0, "samples": 64},
        {"r1": 0.24, "r2": 0.22, "gear": 129, "samples": 64},
        {"r1": 0.24, "r2": 0.22, "gear": 0, "samples": 100},
        {"r1": 0.24, "r2": 0.22, "gear": 0, "samples": 32},
        "not-a-json-object",
    ]
    for i, payload in enumerate(bad_cases):
        if isinstance(payload, str):
            r = client.post("/api/solve", data=payload, content_type="application/json")
        else:
            r = client.post("/api/solve", json=payload)
        j = r.get_json()
        check(r.status_code == 400 and j.get("ok") is False, f"非法用例 {i} -> 400（got {r.status_code}）")

    print("[web] 热学 POST /api/thermal（真实 C++ 进程）")
    thermal_ok = {
        "r1": 0.24, "r2": 0.31, "gear": 0, "samples": 2048,
        "shift_j": 32, "t_on": 0.1, "temp_limit": 0.105,
    }
    r = client.post("/api/thermal", json=thermal_ok)
    j = r.get_json()
    check(r.status_code == 200 and j.get("ok") is True and j.get("task") == "thermal",
          f"T24 L=0.105 HTTP 200 thermal ok（{r.status_code} {j.get('error')}）")
    check(len(j.get("scan", [])) == 201, "热学扫描恰为 201 档")
    rec = j.get("recommendation", {})
    check(rec.get("status") == "OK" and rec.get("off_index") == 158 and abs(rec.get("off", 0) - 1.58) < 1e-12,
          f"L=0.105 推荐 b*=1.58/k=158（got {rec.get('status')} k={rec.get('off_index')}）")
    check(rec.get("peak", 0) <= 0.105 + 1e-12, f"推荐峰值 {rec.get('peak')} 不超限")
    check(0.10 < rec.get("hotspot_u", 0) < 0.14, f"热点 u≈0.12（got {rec.get('hotspot_u')}）")
    check(len(j.get("field_theta", [])) == 2048 and len(j.get("source_q", [])) == 2048,
          "返回 N 点温度场与热源数组")
    check(len(j.get("optical_curve", [])) == 64, "热学响应附带同一光路 64 点透光曲线")
    check(j["power"]["relative_drift"] < 1e-9 and j["power"]["absorbed_by_coating"] > 0.23,
          "热学功率漂移合格且遮光带吸收≈0.24")
    check("wall_ms" in j["timing"] and j["process"].get("vm_hwm_kb", 0) > 0, "热学返回墙钟与 RSS")

    r = client.post("/api/thermal", json={**thermal_ok, "temp_limit": 0.10})
    j = r.get_json()
    rec = j.get("recommendation", {})
    check(r.status_code == 200 and j.get("ok") is True, "L=0.10 仍为正常计算响应（200）")
    check(rec.get("status") == "NO_QUALIFYING_OFF" and rec.get("off_index") == -1,
          f"L=0.10 无合格档（got {rec.get('status')}）")
    check(rec.get("max_off_peak", 0) > 0.10 and bool(j.get("reason")),
          "无合格档给出 M(b=2)>L 的中文原因")
    check("scan" in j and len(j["scan"]) == 201, "无合格档仍返回完整扫描供绘图")

    # /api/solve 对热学载荷自动分派（与 /api/thermal 等价）
    r = client.post("/api/solve", json={**thermal_ok, "samples": 2048})
    j = r.get_json()
    check(r.status_code == 200 and j.get("task") == "thermal" and
          j.get("recommendation", {}).get("off_index") == 158,
          "/api/solve 收到热学字段时分派热学契约")

    print("[web] 热学非法参数 -> 400")
    thermal_bad = [
        {**thermal_ok, "t_on": 0.005},
        {**thermal_ok, "t_on": 1.5},
        {**thermal_ok, "shift_j": 64},
        {**thermal_ok, "shift_j": -1},
        {**thermal_ok, "temp_limit": 0.0},
        {**thermal_ok, "samples": 100},
        {k: v for k, v in thermal_ok.items() if k != "shift_j"},
    ]
    for i, payload in enumerate(thermal_bad):
        r = client.post("/api/thermal", json=payload)
        j = r.get_json()
        check(r.status_code == 400 and j.get("ok") is False, f"热学非法用例 {i} -> 400（got {r.status_code}）")

    print("[web] POWER_DRIFT 契约 -> 422 且无曲线/推荐")
    drift_body = {
        "ok": False,
        "error": {"code": "POWER_DRIFT", "message": "两片之间功率相对漂移 2.5e-09 超过阈值 1e-09"},
        "power": {"relative_drift": 2.5e-9, "drift_limit": 1e-9},
    }
    fake_completed = type("CP", (), {"returncode": 0, "stdout": json.dumps(drift_body), "stderr": ""})()
    with mock.patch("web.app.subprocess.run", return_value=fake_completed):
        r = client.post("/api/solve", json={"r1": 0.24, "r2": 0.22, "gear": 0, "samples": 64})
        j = r.get_json()
        check(r.status_code == 422, f"光学漂移超限返回 422（got {r.status_code}）")
        check(j.get("ok") is False and j["error"]["code"] == "POWER_DRIFT", "错误码 POWER_DRIFT")
        check("curve" not in j, "漂移响应不携带 curve（前端撤曲线）")
        r = client.post("/api/thermal", json=thermal_ok)
        j = r.get_json()
        check(r.status_code == 422 and j["error"]["code"] == "POWER_DRIFT", "热学漂移超限同样 422")
        check("scan" not in j and "recommendation" not in j,
              "热学漂移响应不携带 scan/recommendation（前端撤旧建议）")

    print(f"\nWEBCHECK PASS（{checks} 项断言）")
    return 0


if __name__ == "__main__":
    sys.exit(main())
