# 双光栅装调 · 横移寻优 Flask 试算页

同周期双片光栅装调时，**第二片横移多少才能透过最多的光**？本项目用 Flask 提供中文试算页，
用 C++17（内置 radix-2 FFT）求解单周期一维近轴衍射，在一个周期内固定取 **64 个等距横移位置**，
输出透光曲线、**全部全局最高点**与求解耗时；功率一律以前片入射功率（单周期归一化为 1）为单位。

## 物理模型与约定

- 均匀平面波垂直入射；两片同周期 `d`，周期坐标归一化 `u = x/d ∈ [0,1)`。
- 开口比 `r1, r2 ∈ [0.1, 0.9]`（开口宽度占周期比例）；**零偏时两片开口左缘均在 `u=0`**。
- 间距档 `k ∈ [0,128]` 为整数，物理间距 `z = (k/128)·z_T`，完整自成像（Talbot）距离
  `z_T = 2d²/λ`。近轴下第 `m` 阶谐波传播相位：
  `p_m = exp(-i π λ z m²/d²) = exp(-i 2π k m²/128)`。
  - `k=0`：零距接触，`p_m=1`；
  - `k=64`：半自成像，`p_m=(-1)^m`，前片像平移半周期；
  - `k=32`：四分之一自成像，偶阶 `p=1`、奇阶 `p=-i`；
  - `k=128`：完整自成像，`p_m=1`。
- 每周期用 `N`（采样数，2 的幂，64～65536）个等距网格点做 FFT 传播；横移点 `s_j = j/64`
  （`j=0…63`）。因 `64 | N`，每个横移恰好对应整数个网格循环移位
  `off_j = j·N/64`。
- 第 `j` 个横移的双片透射功率：
  `T_j = (1/N) Σ_i |E_z[i]|² · g2[(i − off_j) mod N]`。
- **功率漂移守卫**：无损传播满足 Parseval 守恒。比较前片出射功率 `P1 = Σ|g1|²/N`
  与到达后片平面的功率 `P_arr = Σ|E_z|²/N`，相对漂移 `δP = |P_arr−P1|/P1`；
  `δP > 1e-9` 时求解器返回 `ok:false / POWER_DRIFT`（不带曲线），Flask 返回 422，
  前端报错并**撤下曲线**。

## 目录结构

```
solver/solver.cpp        C++17 求解器（FFT、JSON 协议、漂移守卫、--selftest 35 项）
web/app.py               Flask 后端（参数校验、子进程调用求解器、错误契约）
web/templates/index.html 中文试算页
web/static/app.js        Canvas 曲线、全部峰位、悬停读数、错误撤曲线
web/static/style.css     样式（无外部 CDN，离线可用）
tools/selftest.py        端到端自测：解析 RMSE / RSS 限额 / 三组交替十次复现 / 错误契约
tools/web_check.py       Flask 路由与 POWER_DRIFT→422 契约冒烟（31 项断言）
tools/asan_check.sh      ASan+UBSan+LSan 检查（内置自检 + 三样本 CLI，带超时/膨胀守卫）
Makefile                 build / selftest / asan / webcheck / clean
Dockerfile               多阶段：builder（编译+构建期自检）/ asan-check / runtime
docker-compose.yml       web 服务（8000）+ 可选 selftest 一次性服务（profile: test）
requirements.txt         Flask 3.1.3 + gunicorn 23.0.0
docs/REPORT.md           实现、实测数据与余项说明
docs/evidence/           自测报告与 ASan 日志原件
```

## 快速开始（Docker Compose，推荐）

```bash
docker compose up --build        # 启动后打开 http://localhost:8000
```

页面加载后会自动求解默认样例（r₁=0.24, r₂=0.22, k=0, N=2048）；
也可点击「样例 A/B/C」一键填入任务规定的三组样例。

在容器内运行完整端到端自测（解析 RMSE、32 MiB RSS 限额、三组交替各 10 次复现）：

```bash
docker compose run --rm selftest
```

仅做 ASan/UBSan 求解器检查（构建专用目标）：

```bash
docker build --target asan-check -t dgrating-asan .
docker run --rm dgrating-asan      # 构建阶段已执行 asan_check.sh，CMD 亦会再跑
```

## 本地开发运行

需要 g++（C++17）与 Python 3.10+：

```bash
make build                       # 生成 build/solver
python3 -m pip install -r requirements.txt
SOLVER_BIN=$PWD/build/solver python3 -m web.app     # http://localhost:8000
# 或用容器同款 gunicorn：
gunicorn -w 2 -b 0.0.0.0:8000 --timeout 30 web.app:app
```

## 自测

```bash
make selftest                    # 纯标准库 Python 驱动 C++ 求解器，约 0.4 s
make asan                        # 编译 ASan/UBSan 版并运行 tools/asan_check.sh
PYTHON=python3 make webcheck     # 需已安装 Flask
python3 tools/selftest.py --solver build/solver --rounds 10
```

求解器 CLI 契约：stdin 读 JSON `{"r1":0.24,"r2":0.22,"gear":0,"samples":2048}`，
stdout 输出一个 JSON（`ok / curve[64] / shift_fractions[64] / peaks[] /
max_transmission / power.relative_drift / timing.solve_ms / process`）。
`build/solver --selftest` 运行 35 项内置检查。

## 自测结论（摘要，详见 docs/REPORT.md）

| 条款 | 结果 |
|---|---|
| A/B 解析 RMSE（r=0.24/0.22，k=0 与 k=64） | N=64：8.575e-3；N=128：3.437e-3，细档更小（比值 0.40），两种距离一致 |
| A/B 64 点解析峰位 | A：j={0,1}（s=0, 1/64）；B：j={32,33}（s=1/2, 33/64），求解器一致 |
| C 样例（0.25/0.25, k=32, N=65536） | 峰 j={0,32}，Tmax=0.125=1/8；VmHWM ≈ 5.1 MiB（限额 32 MiB） |
| 三组交替各 10 次（30 个独立进程） | 64 点曲线逐位一致（MD5 指纹不变），峰位一致 |
| 功率漂移 | 全部运行 < 1.3e-12（阈值 1e-9） |
| ASan+UBSan+LSan | 内置 35/35 + 三样本 CLI 全部干净，无报告、无泄漏 |
| Flask 契约 | web_check 31 项断言全过；gunicorn 容器同款命令实测通过 |

## 模型边界

本实现是**近轴标量衍射 + 周期单周期模型**：不含有限孔径、倾斜入射、偏振、
矢量衍射、光栅实际刻槽形状与材料吸收；`d` 与 `λ` 未作为输入，故所有输出以周期分数
（横移 `s=δ/d`）和 Talbot 档（间距）表达。实际装调需结合真实 `d、λ` 与光路复核。
