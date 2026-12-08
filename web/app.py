# -*- coding: utf-8 -*-
"""
双光栅装调试算页 —— Flask 后端。

职责：
  * 提供中文试算页面（GET /）与健康检查（GET /healthz）；
  * POST /api/solve 校验表单参数，以子进程方式调用 C++ 求解器
    （solver/solver.cpp 编译出的单一可执行文件，stdin/stdout JSON 契约），
    透传 64 点透光曲线、全部最高点、求解耗时与功率漂移；
  * 求解器报告 POWER_DRIFT（两片间功率相对漂移 > 1e-9）时返回 422 且不带曲线，
    前端据此报错并撤下曲线。

求解器路径由环境变量 SOLVER_BIN 指定；缺省取仓库根的 build/solver
（Docker 镜像内由 Dockerfile/compose 设为 /app/solver/solver）。
"""

import json
import math
import os
import subprocess
import time
from pathlib import Path

from flask import Flask, jsonify, render_template, request

ROOT = Path(__file__).resolve().parent.parent
SOLVER_BIN = Path(os.environ.get("SOLVER_BIN", str(ROOT / "build" / "solver")))
SOLVER_TIMEOUT = float(os.environ.get("SOLVER_TIMEOUT", "30"))

app = Flask(__name__)
# 让 API 直接输出 UTF-8 中文（默认会转成 \uXXXX，前端 JSON 解析不受影响）
app.json.ensure_ascii = False


def _fail(code: str, message: str, http_status: int):
    return jsonify({"ok": False, "error": {"code": code, "message": message}}), http_status


def _validate_payload(data):
    """返回 (request_dict, error_response)。校验规则与 C++ 求解器一致。"""
    if not isinstance(data, dict):
        return None, _fail("BAD_REQUEST", "请求体必须是 JSON 对象", 400)

    def number(key, lo, hi, label, integer=False):
        if key not in data:
            raise ValueError(f"缺少字段 {key}")
        value = data[key]
        # bool 是 int 的子类，显式拒绝
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            raise ValueError(f"{label}必须是数字")
        value = float(value)
        if not math.isfinite(value):
            raise ValueError(f"{label}必须是有限数字")
        if integer:
            if abs(value - round(value)) > 1e-9:
                raise ValueError(f"{label}必须是整数")
            value = int(round(value))
        if not (lo <= value <= hi):
            if integer:
                raise ValueError(f"{label}必须在 {lo:g}～{hi:g} 之间")
            raise ValueError(f"{label}必须在 {lo:g}～{hi:g} 之间")
        return value

    try:
        r1 = number("r1", 0.1, 0.9, "前片开口比 r1")
        r2 = number("r2", 0.1, 0.9, "后片开口比 r2")
        gear = number("gear", 0, 128, "间距档 k", integer=True)
        samples = number("samples", 64, 65536, "采样数 N", integer=True)
    except ValueError as exc:
        return None, _fail("INVALID_PARAMETER", str(exc), 400)

    if samples & (samples - 1) != 0:
        return None, _fail("INVALID_PARAMETER", "采样数 N 必须是 2 的幂（64～65536）", 400)

    return {"r1": r1, "r2": r2, "gear": gear, "samples": samples}, None


@app.get("/")
def index():
    return render_template("index.html", solver_bin=str(SOLVER_BIN),
                           solver_exists=SOLVER_BIN.exists())


@app.get("/healthz")
def healthz():
    return jsonify({"ok": True, "service": "double-grating-trial",
                    "solver_bin": str(SOLVER_BIN), "solver_exists": SOLVER_BIN.exists()})


@app.post("/api/solve")
def api_solve():
    payload, error = _validate_payload(request.get_json(silent=True))
    if error is not None:
        return error

    if not SOLVER_BIN.exists():
        return _fail("SOLVER_MISSING",
                     f"C++ 求解器不存在：{SOLVER_BIN}（请先 make build 或检查镜像）", 500)

    t0 = time.perf_counter()
    try:
        proc = subprocess.run(
            [str(SOLVER_BIN)],
            input=json.dumps(payload, ensure_ascii=False),
            text=True,
            capture_output=True,
            timeout=SOLVER_TIMEOUT,
        )
    except subprocess.TimeoutExpired:
        return _fail("SOLVER_TIMEOUT", f"求解器超过 {SOLVER_TIMEOUT:.0f}s 未返回", 504)
    except OSError as exc:
        return _fail("SOLVER_SPAWN_FAILED", f"无法启动求解器：{exc}", 500)
    wall_ms = (time.perf_counter() - t0) * 1000.0

    try:
        result = json.loads(proc.stdout)
    except json.JSONDecodeError:
        app.logger.error("solver bad json rc=%s stderr=%s stdout=%s",
                         proc.returncode, proc.stderr[:500], proc.stdout[:500])
        return _fail("SOLVER_BAD_OUTPUT",
                     "C++ 求解器返回了无法解析的结果（详见服务日志）", 502)

    if not isinstance(result, dict) or "ok" not in result:
        return _fail("SOLVER_BAD_OUTPUT", "C++ 求解器结果结构异常", 502)

    timing = result.setdefault("timing", {})
    if isinstance(timing, dict):
        timing["wall_ms"] = round(wall_ms, 3)

    if not result.get("ok"):
        code = result.get("error", {}).get("code", "SOLVER_ERROR")
        message = result.get("error", {}).get("message", "求解失败")
        if code == "POWER_DRIFT":
            # 任务书：功率漂移超限 -> 报错并撤下曲线（响应中不含 curve）
            return jsonify(result), 422
        if code in ("INVALID_REQUEST",):
            return jsonify(result), 400
        return jsonify(result), 502

    return jsonify(result)


if __name__ == "__main__":
    # 本地直接运行：python -m web.app （需在仓库根、且已 make build）
    app.run(host="0.0.0.0", port=int(os.environ.get("PORT", "8000")), debug=False)
