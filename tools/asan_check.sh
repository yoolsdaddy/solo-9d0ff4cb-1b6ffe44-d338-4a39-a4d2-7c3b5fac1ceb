#!/usr/bin/env bash
# =============================================================================
# ASan/UBSan 求解器检查（轻量、确定性、可在 Docker 构建阶段运行）
#
# 用法: tools/asan_check.sh [solver_asan_path]
#
# 内容：
#   1) 运行求解器内置 --selftest（FFT 往返/Parseval、解析重叠、漂移守卫、
#      参数校验、A/B/C 三个样例端到端，含 N=65536 的 C 样例），
#      在 AddressSanitizer + UndefinedBehaviorSanitizer + LeakSanitizer 下
#      必须 35/35 通过且无任何消毒报告；
#   2) 用三个任务样例的 JSON 请求各跑一次 ASan 求解进程（bash 直接拉起，
#      避免长驻驱动进程），校验 JSON ok、关键峰位、漂移阈值与 stderr 洁净。
#
# 退出码非 0 表示 ASan/UBSan/泄漏/样例校验失败。
# =============================================================================
set -u -o pipefail

BIN="${1:-build/solver_asan}"
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

if [[ ! -x "$BIN" ]]; then
  echo "asan_check: 找不到可执行文件 $BIN（请先 make build-asan）" >&2
  exit 2
fi

export ASAN_OPTIONS="${ASAN_OPTIONS:-detect_leaks=1:abort_on_error=1:print_stats=0}"
export UBSAN_OPTIONS="${UBSAN_OPTIONS:-print_stacktrace=1:halt_on_error=1}"

WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT

# 单个 ASan 进程的硬超时（秒），避免资源异常时消毒信号风暴无限占用
CASE_TIMEOUT="${CASE_TIMEOUT:-120}"
ERR_MAX_BYTES=200000

echo "== ASan/UBSan check: $BIN =="
echo "-- [1/2] built-in selftest under sanitizers (timeout ${CASE_TIMEOUT}s) --"
timeout --kill-after=5 "$CASE_TIMEOUT" "$BIN" --selftest >"$WORK/builtin.out" 2>"$WORK/builtin.err"
rc=$?
tail -3 "$WORK/builtin.out"
if [[ $rc -ne 0 ]]; then
  echo "ASan builtin selftest failed rc=$rc (124=timeout)" >&2
  head -c 4000 "$WORK/builtin.err" >&2
  exit 1
fi
if grep -Eq 'AddressSanitizer|UndefinedBehaviorSanitizer|LeakSanitizer|DEADLYSIGNAL|runtime error:' \
     "$WORK/builtin.out" "$WORK/builtin.err"; then
  echo "sanitizer report detected in builtin selftest" >&2
  head -c 4000 "$WORK/builtin.err" >&2
  exit 1
fi
grep -q '35/35 checks passed' "$WORK/builtin.out" || {
  echo "expected 35/35 checks passed" >&2; exit 1; }

echo "-- [2/2] three task samples through ASan CLI (timeout ${CASE_TIMEOUT}s each) --"
run_case() {
  local name="$1" payload="$2" expect_peaks="$3"
  printf '%s' "$payload" >"$WORK/$name.req.json"
  timeout --kill-after=5 "$CASE_TIMEOUT" "$BIN" <"$WORK/$name.req.json" \
      >"$WORK/$name.out.json" 2>"$WORK/$name.err"
  local rc=$?
  local err_size
  err_size="$(stat -c%s "$WORK/$name.err" 2>/dev/null || echo 0)"
  if [[ $rc -ne 0 ]]; then
    echo "[$name] solver exited $rc (124=timeout)" >&2
    head -c 4000 "$WORK/$name.err" >&2; return 1
  fi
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

run_case A '{"r1":0.24,"r2":0.22,"gear":0,"samples":64}'      '0,1'  || exit 1
run_case B '{"r1":0.24,"r2":0.22,"gear":64,"samples":64}'     '32,33' || exit 1
run_case C '{"r1":0.25,"r2":0.25,"gear":32,"samples":65536}' '0,32' || exit 1

echo "== ASan/UBSan check PASS（无内存错误、无未定义行为、无泄漏；三样本峰位正确） =="
