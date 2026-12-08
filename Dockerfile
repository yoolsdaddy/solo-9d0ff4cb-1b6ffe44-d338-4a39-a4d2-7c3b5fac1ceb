# syntax=docker/dockerfile:1
#
# 双光栅装调试算页镜像：
#   target runtime      —— 可启动的 Flask + gunicorn + C++ 求解器（默认构建目标）
#   target asan-check   —— ASan/UBSan/LSan 求解器检查（docker build --target asan-check）
#
# 构建：docker compose build        （或 docker build -t double-grating .）
# 启动：docker compose up --build   （http://localhost:8000）

# ---------- 阶段 1：编译常规求解器并做构建期自检 ----------
FROM debian:bookworm-slim AS builder
RUN apt-get update \
    && apt-get install -y --no-install-recommends g++ make ca-certificates \
    && rm -rf /var/lib/apt/lists/*
WORKDIR /src
COPY solver/ ./solver/
RUN g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic solver/solver.cpp -o /out/solver \
    && /out/solver --selftest >/tmp/builtin.log 2>&1 \
    && tail -1 /tmp/builtin.log \
    && grep -Eq "selftest: [0-9]+/[0-9]+ checks passed" /tmp/builtin.log

# ---------- 阶段 2（可选）：ASan/UBSan 检查 ----------
FROM python:3.12-slim AS asan-check
RUN apt-get update \
    && apt-get install -y --no-install-recommends g++ bash ca-certificates \
    && rm -rf /var/lib/apt/lists/*
WORKDIR /src
COPY solver/ ./solver/
COPY tools/asan_check.sh ./tools/asan_check.sh
RUN g++ -std=c++17 -O1 -g -fno-omit-frame-pointer \
      -fsanitize=address,undefined -fno-sanitize-recover=all \
      -Wall -Wextra -Wpedantic solver/solver.cpp -o /out/solver_asan \
    && bash tools/asan_check.sh /out/solver_asan

# ---------- 阶段 3：运行时 ----------
FROM python:3.12-slim AS runtime
ENV PYTHONUNBUFFERED=1 \
    PYTHONDONTWRITEBYTECODE=1 \
    SOLVER_BIN=/app/solver/solver \
    SOLVER_TIMEOUT=30
WORKDIR /app

RUN apt-get update \
    && apt-get install -y --no-install-recommends ca-certificates \
    && rm -rf /var/lib/apt/lists/*

COPY requirements.txt ./
RUN pip install --no-cache-dir -r requirements.txt

COPY --from=builder /out/solver /app/solver/solver
COPY web/ ./web/
COPY tools/selftest.py ./tools/selftest.py
COPY tools/web_check.py ./tools/web_check.py
COPY README.md ./README.md

RUN useradd --create-home --uid 10001 appuser \
    && chown -R appuser:appuser /app
USER appuser

EXPOSE 8000
HEALTHCHECK --interval=10s --timeout=3s --start-period=5s --retries=5 \
    CMD python -c "import urllib.request,sys; sys.exit(0 if urllib.request.urlopen('http://127.0.0.1:8000/healthz', timeout=2).status==200 else 1)"

CMD ["gunicorn", "-w", "2", "-b", "0.0.0.0:8000", "--timeout", "30", "web.app:app"]
