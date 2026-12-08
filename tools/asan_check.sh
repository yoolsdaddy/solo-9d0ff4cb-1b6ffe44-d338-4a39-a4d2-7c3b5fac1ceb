#!/usr/bin/env bash
# =============================================================================
# ASan/UBSan 求解器检查（轻量、确定性、可在 Docker 构建阶段运行）
#
# 用法: tools/asan_check.sh [solver_asan_path]
#
# 内容：
#   1) 运行求解器内置 --selftest（FFT 往返/Parseval、解析重叠、漂移守卫、
#      参数校验、光学 A/B/C 端到端含 N=65536、热学解析收敛/65536 两限值/
#      确定性/RSS/热学校验/错误渲染契约，共 64 项），在 AddressSanitizer +
#      UndefinedBehaviorSanitizer + LeakSanitizer 下必须全部通过且无消毒报告；
#   2) 光学 A/B/C 三样本经消毒 CLI 各跑一次（峰位/漂移/stderr 洁净）；
#   3) 热学解析例（r1=0.24,r2=0.31,k=0,j=32,t_on=0.1）在 N=128/2048 下
#      经消毒 CLI 验证 201 档扫描、L=0.105 推荐档与 L=0.10 无合格档契约。
#
# 环境注记：个别沙箱/包裹层环境会与 ASan 信号处理冲突，表现为 stderr 反复
# 刷 "AddressSanitizer:DEADLYSIGNAL"（无任何真实越界/UB 报告）并超时；
# 本脚本对这种“信号风暴”特征做有限重试（真实消毒诊断立即失败，不重试）。
# 标准 Linux / Docker 环境不会出现该风暴。
#
# 退出码非 0 表示 ASan/UBSan/泄漏/样例校验失败（或重试后仍遇环境风暴）。
# =============================================================================
set -u -o pipefail

BIN="${1:-build/solver_asan}"
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

if [[ ! -x "$BIN" ]]; then
  echo "asan_check: 找不到可执行文件 $BIN（请先 make build/solver_asan）" >&2
  exit 2
fi

export ASAN_OPTIONS="${ASAN_OPTIONS:-detect_leaks=1:abort_on_error=1:print_stats=0}"
export UBSAN_OPTIONS="${UBSAN_OPTIONS:-print_stacktrace=1:halt_on_error=1}"

WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT

# 单个 ASan 进程的硬超时（秒）；干净的内置自检约 12 s，CLI 案例均 <5 s。
CASE_TIMEOUT="${CASE_TIMEOUT:-120}"
MAX_STORM_RETRY="${MAX_STORM_RETRY:-3}"
ERR_MAX_BYTES=200000

# 判断捕获的输出是否为“环境信号风暴”（只有重复 DEADLYSIGNAL、没有真实诊断）。
is_storm() {
  local out="$1" err="$2" rc="$3"
  if [[ "$rc" == "124" ]]; then
    # 超时且 stderr 里只有 DEADLYSIGNAL 噪声
    if grep -q 'DEADLYSIGNAL' "$err" 2>/dev/null \
       && ! grep -Eq 'ERROR: (Address|Leak)Sanitizer|runtime error:|SUMMARY: (Address|Undefined)' "$err" "$out" 2>/dev/null; then
      return 0
    fi
  fi
  if grep -q 'DEADLYSIGNAL' "$err" 2>/dev/null \
     && ! grep -Eq 'ERROR: (Address|Leak)Sanitizer|runtime error:|SUMMARY: (Address|Undefined)' "$err" "$out" 2>/dev/null; then
    # 风暴行占绝对多数且无真实报告
    local nstorm nreal
    nstorm="$(grep -c 'DEADLYSIGNAL' "$err" 2>/dev/null || echo 0)"
    nreal="$(grep -cE 'ERROR: (Address|Leak)Sanitizer|runtime error:' "$err" 2>/dev/null || echo 0)"
    if [[ "$nstorm" -gt 20 && "$nreal" -eq 0 ]]; then return 0; fi
  fi
  return 1
}

# 运行一个消毒进程，遇环境风暴按 MAX_STORM_RETRY 重试；真实消毒问题保留现场。
# 用法: run_asan_retry <out> <err> -- <command...>
run_asan_retry() {
  local out="$1" err="$2"; shift 2
  [[ "${1:-}" == "--" ]] && shift
  local attempt=1 rc=0
  while true; do
    timeout --kill-after=5 "$CASE_TIMEOUT" "$@" >"$out" 2>"$err"
    rc=$?
    if [[ $rc -eq 0 ]]; then return 0; fi
    if is_storm "$out" "$err" "$rc" && [[ "$attempt" -lt "$MAX_STORM_RETRY" ]]; then
      echo "    [env] ASan 信号风暴（沙箱包裹层已知环境问题，非代码缺陷），第 ${attempt} 次重试…" >&2
      attempt=$((attempt + 1))
      continue
    fi
    return "$rc"
  done
}

echo "== ASan/UBSan check: $BIN =="
echo "-- [1/3] built-in selftest under sanitizers (timeout ${CASE_TIMEOUT}s, storm-retry ${MAX_STORM_RETRY}) --"
if ! run_asan_retry "$WORK/builtin.out" "$WORK/builtin.err" "$BIN" --selftest; then
  rc=$?
  echo "ASan builtin selftest failed rc=$rc (124=timeout)" >&2
  head -c 4000 "$WORK/builtin.err" >&2
  exit 1
fi
tail -4 "$WORK/builtin.out"
if grep -Eq 'AddressSanitizer|UndefinedBehaviorSanitizer|LeakSanitizer|DEADLYSIGNAL|runtime error:' \
     "$WORK/builtin.out" "$WORK/builtin.err"; then
  echo "sanitizer report detected in builtin selftest" >&2
  head -c 4000 "$WORK/builtin.err" >&2
  exit 1
fi
python3 - "$WORK/builtin.out" <<'PY'
import re, sys
text = open(sys.argv[1], encoding="utf-8", errors="replace").read()
m = re.findall(r"selftest: (\d+)/(\d+) checks passed", text)
assert m, "summary line missing"
passed, total = map(int, m[-1])
assert passed == total, f"selftest {passed}/{total}"
print(f"    builtin selftest {passed}/{total} all passed")
PY

echo "-- [2/3] three optical task samples through ASan CLI --"
run_optical_case() {
  local name="$1" payload="$2" expect_peaks="$3"
  printf '%s' "$payload" >"$WORK/$name.req.json"
  if ! run_asan_retry "$WORK/$name.out.json" "$WORK/$name.err" "$BIN" <"$WORK/$name.req.json"; then
    echo "[$name] solver failed (124=timeout/storm)" >&2
    head -c 4000 "$WORK/$name.err" >&2; return 1
  fi
  local err_size
  err_size="$(stat -c%s "$WORK/$name.err" 2>/dev/null || echo 0)"
  if [[ "$err_size" -gt "$ERR_MAX_BYTES" ]]; then
    echo "[$name] stderr 异常膨胀 ${err_size} 字节（疑似消毒信号风暴/环境异常）" >&2
    head -c 1200 "$WORK/$name.err" >&2; return 1
  fi
  if [[ -s "$WORK/$name.err" ]] && grep -Eq 'AddressSanitizer|UndefinedBehaviorSanitizer|LeakSanitizer|DEADLYSIGNAL|runtime error:' \
       "$WORK/$name.err" "$WORK/$name.out.json"; then
    echo "[$name] sanitizer report:" >&2; head -c 4000 "$WORK/$name.err" >&2; return 1
  fi
  python3 - "$WORK/$name.out.json" "$expect_peaks" <<'PY'
import json, sys
path, expect = sys.argv[1], sys.argv[2]
d = json.load(open(path, encoding="utf-8"))
assert d.get("ok") is True, d.get("error")
peaks = [p["index"] for p in d["peaks"]]
assert peaks == [int(x) for x in expect.split(",")], (peaks, expect)
assert len(d["curve"]) == 64
drift = d["power"]["relative_drift"]
assert drift < 1e-9, drift
print(f"    case {path.split('/')[-1]:12s} peaks={peaks} Tmax={d['max_transmission']:.12f} "
      f"drift={drift:.2e} vmhwm_kb={d['process'].get('vm_hwm_kb')} OK")
PY
}

run_optical_case A '{"r1":0.24,"r2":0.22,"gear":0,"samples":64}'      '0,1'  || exit 1
run_optical_case B '{"r1":0.24,"r2":0.22,"gear":64,"samples":64}'     '32,33' || exit 1
run_optical_case C '{"r1":0.25,"r2":0.25,"gear":32,"samples":65536}' '0,32' || exit 1

echo "-- [3/3] thermal analytic cases through ASan CLI --"
run_thermal_case() {
  local name="$1" payload="$2" expect="$3"
  printf '%s' "$payload" >"$WORK/$name.req.json"
  if ! run_asan_retry "$WORK/$name.out.json" "$WORK/$name.err" "$BIN" <"$WORK/$name.req.json"; then
    echo "[$name] thermal solver failed (124=timeout/storm)" >&2
    head -c 4000 "$WORK/$name.err" >&2; return 1
  fi
  local err_size
  err_size="$(stat -c%s "$WORK/$name.err" 2>/dev/null || echo 0)"
  if [[ "$err_size" -gt "$ERR_MAX_BYTES" ]]; then
    echo "[$name] stderr 异常膨胀 ${err_size} 字节" >&2
    head -c 1200 "$WORK/$name.err" >&2; return 1
  fi
  if [[ -s "$WORK/$name.err" ]] && grep -Eq 'AddressSanitizer|UndefinedBehaviorSanitizer|LeakSanitizer|DEADLYSIGNAL|runtime error:' \
       "$WORK/$name.err" "$WORK/$name.out.json"; then
    echo "[$name] sanitizer report:" >&2; head -c 4000 "$WORK/$name.err" >&2; return 1
  fi
  python3 - "$WORK/$name.out.json" "$expect" <<'PY'
import json, sys
path, expect = sys.argv[1], sys.argv[2]
d = json.load(open(path, encoding="utf-8"))
assert d.get("ok") is True, d.get("error")
assert d.get("task") == "thermal"
scan = d["scan"]
assert len(scan) == 201, len(scan)
assert abs(scan[10]["off"] - 0.1) < 1e-12
assert d["power"]["relative_drift"] < 1e-9
rec = d["recommendation"]
if expect == "ok158":
    assert rec["status"] == "OK" and rec["off_index"] == 158, rec
    assert rec["peak"] <= 0.105 + 1e-12, rec["peak"]
    print(f"    thermal {path.split('/')[-1]:14s} OK k=158 b=1.58 M={rec['peak']:.10f} "
          f"hot_u={rec['hotspot_u']:.5f} vmhwm_kb={d['process'].get('vm_hwm_kb')}")
elif expect == "ok-coarse":
    assert rec["status"] == "OK" and 156 <= rec["off_index"] <= 161, rec
    print(f"    thermal {path.split('/')[-1]:14s} OK coarse k={rec['off_index']} "
          f"M={rec['peak']:.10f} vmhwm_kb={d['process'].get('vm_hwm_kb')}")
elif expect == "noqual":
    assert rec["status"] == "NO_QUALIFYING_OFF" and rec["off_index"] == -1, rec
    assert scan[200]["peak"] > 0.10, scan[200]["peak"]
    print(f"    thermal {path.split('/')[-1]:14s} NO_QUALIFYING M(b=2)={scan[200]['peak']:.10f} "
          f"vmhwm_kb={d['process'].get('vm_hwm_kb')}")
else:
    raise AssertionError(f"unknown expect {expect}")
PY
}

run_thermal_case T24_N128_L105 '{"task":"thermal","r1":0.24,"r2":0.31,"gear":0,"samples":128,"shift_j":32,"t_on":0.1,"temp_limit":0.105}' ok-coarse || exit 1
run_thermal_case T24_N2048_L105 '{"task":"thermal","r1":0.24,"r2":0.31,"gear":0,"samples":2048,"shift_j":32,"t_on":0.1,"temp_limit":0.105}' ok158 || exit 1
run_thermal_case T24_N128_L10  '{"task":"thermal","r1":0.24,"r2":0.31,"gear":0,"samples":128,"shift_j":32,"t_on":0.1,"temp_limit":0.10}' noqual || exit 1

echo "== ASan/UBSan check PASS（无内存错误、无未定义行为、无泄漏；光学三样本 + 热学三案例正确） =="
