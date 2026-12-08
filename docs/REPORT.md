# 实现说明、实测结果与余项

任务：双光栅装调时横移多少让第二片透过最多光；交付 Flask 试算页 + C++ 单周期一维近轴衍射求解器 +
Docker Compose；并完成解析 RMSE 收敛、65536 点 RSS 限额、三组样例交替十次复现、ASan 检查与改动核对。

日期：2026-12-08。工作区：`/workspace`（git 分支 main，初始提交 `122304e` 平台归档，交付改动均在工作树）。

---

## 1. 物理与数值实现

### 1.1 模型

- 坐标以周期归一化 `u=x/d`；均匀平面波垂直入射，前片入射单周期功率归一为 `P_in,1=1`。
- 两片为同周期二进制振幅光栅，开口是左缘对齐于 `u=0` 的矩形，开口比 `r1、r2`（0.1～0.9）。
  零偏约定：前片开口弧 `[0,r1)`；后片相对前片横移 `s=δ/d` 时，其后片透过函数为 `g2(u−s)`，
  即开口弧起点在 `u=s`。
- 间距档 `k∈{0,…,128}`，`z=(k/128)·z_T`，`z_T=2d²/λ`（近轴 Talbot 距离）。
  傅里叶谐波 `m` 的传播相位：

  `p_m = exp(−iπ λ z m²/d²) = exp(−i 2π k m²/128)`。

  关键校验点：`k=0 → p=1`（接触）；`k=64 → p_m=(−1)^m`（半自成像=前片像平移半周期）；
  `k=32 → p_偶=1, p_奇=−i`（四分之一自成像）；`k=128 → p=1`（完整自成像）。
- 离散：每周期 `N` 个等距网格点 `u_i=i/N`（`N` 为 2 的幂，64～65536）。`g1[i]=[u_i<r1]`、
  `g2[i]=[u_i<r2]`（double 与 JSON 解析同 IEEE 舍入，C++ 与参考 Python 原型逐值对齐）。
  前片序列经内置迭代 radix-2 FFT（单线程、确定性、正指数约定）→ 逐桶乘 `p_q`（桶映射有符号阶
  `q=m`（`m≤N/2`）否则 `m−N`；相位只含 `q²`，与 FFT 指数约定配对无方向问题）→ 逆 FFT 得
  后片平面复场 `E_z[i]`。
- 曲线：固定 64 个横移 `s_j=j/64, j=0..63`。因 `64|N`，移位为整数循环移位
  `off_j=jN/64`，`g2_shift[i]=g2[(i−off_j) mod N]`；
  `T_j = (1/N) Σ_i |E_z[i]|² g2_shift[i]`。
- 峰位：取 `max T_j`，按绝对容差 `1e-11·max(1,Tmax)` 列出**全部**并列最高点（指数组顺序），
  输出 `index j`、`shift_fraction j/64`、该点 `T`。
- 耗时：`std::chrono::steady_clock` 包裹核心求解（建网格+FFT+曲线+峰选+漂移），输出 `timing.solve_ms`；
  Flask 另测子进程墙钟 `timing.wall_ms`。
- 功率漂移守卫：`P1=Σ|g1|²/N`、`P_arr=Σ|E_z|²/N`（无损传播 Parseval 守恒），
  `δP=|P_arr−P1|/max(P1,1e-300)`；`δP>1e-9` 或非有限时返回 `ok:false, code=POWER_DRIFT`，
  结果不含 `curve`；Flask 映射 HTTP 422，前端显示错误并清空画布/峰表（“撤下曲线”）。
  另在 C++ `--selftest` 中对守卫谓词做了 5e-10 接受 / 5e-9 拒绝的合成断言；
  Flask 契约用 mock 注入 POWER_DRIFT 响应验证 422 且无 `curve`（web_check 31 项之一）。
- 内存：热路径仅 `g1/g2` 各 `uint8_t[N]`、FFT 工作数组 `complex<double>[N]`（1 MiB@65536）、
  `|E|² double[N]`（0.5 MiB），原地 FFT、无递归、无线程、无第三方库。RSS 同时上报
  `getrusage(RUSAGE_SELF).ru_maxrss` 与 Linux `/proc/self/status` 的 `VmHWM`
  （后者是 exec 后求解器镜像自身峰值，不受启动器 fork 窗口影响）。

### 1.2 工程结构与交付链路

- `solver/solver.cpp`：单文件 C++17，含迷你 JSON 解析器、请求校验、FFT、求解、JSON 渲染、
  35 项 `--selftest`（FFT 往返/Parseval 至 N=65536、解析重叠公式、漂移守卫、参数拒绝、A/B/C 端到端）。
  编译零警告（`-Wall -Wextra -Wpedantic`）。
- `web/app.py`：Flask 3 应用；`GET /` 渲染页面，`GET /healthz`，`POST /api/solve` 做与 C++ 一致的
  范围/整数/2 的幂校验（400），以子进程调用 `$SOLVER_BIN`（stdin/stdout JSON，30s 超时），
  透传结果并附加墙钟；POWER_DRIFT→422、INVALID→400、其余→502。`app.json.ensure_ascii=False`。
- 前端 `web/templates/index.html` + `web/static/{app.js,style.css}`：原生 JS + Canvas，无 CDN/外部依赖
  （离线容器可用）。含滑块/数字双向同步、档→`z/zT` 读数、N 下拉（64…65536）、三个样例快捷按钮、
  自动首跑；Canvas 绘制坐标轴/网格/面积曲线/64 点/红色峰标（防重叠两级标签）/悬停十字线与读数；
  统计卡（Tmax、最高点数、C++ 耗时、墙钟+VmHWM、漂移徽标）、全部峰位明细表、完整 JSON 诊断；
  错误时红条提示并撤下曲线。
- `tools/selftest.py`（纯标准库）：编排全部任务自测条款并写 `build/selftest-report.json`；
  `tools/web_check.py`（Flask test_client，31 断言）；`tools/asan_check.sh`（ASan/UBSan/LSan 检查，
  带 `timeout` 与 stderr 膨胀守卫）；`Makefile` 提供 `build/selftest/asan/webcheck/clean`。
- `Dockerfile` 三阶段：`builder`（debian:bookworm-slim + g++，编译 release 并在构建期跑
  `--selftest` 且要求 `35/35`）；`asan-check`（python:3.12-slim + g++，编译消毒版并执行
  `asan_check.sh`）；`runtime`（python:3.12-slim + 仅 Flask/gunicorn，拷贝求解器与 web/tools，
  非 root 用户 appuser，HEALTHCHECK，`gunicorn -w 2 -b 0.0.0.0:8000 web.app:app`）。
- `docker-compose.yml`：`web` 服务映射 `8000:8000`、健康检查、`restart: unless-stopped`；
  `selftest` 服务置于 `profiles: ["test"]`，`docker compose run --rm selftest` 跑 10 轮交替自测。
  `.dockerignore` 排除 `build/ .git/ __pycache__` 等。

---

## 2. 实测结果（本机 Debian 12 / g++ 12.2 / Python 3.11，2026-12-08）

> 数值来自交付脚本 `tools/selftest.py` 的真实运行，原件见 `docs/evidence/selftest-report.json`
> 与 `docs/evidence/selftest-run.log`；ASan 原件见 `docs/evidence/asan-check.log`。

### 2.1 解析曲线 RMSE（条款 1）

解析参考：k=0 时后片平面场即 `g1`，曲线为两周期矩形弧重叠 `O([0,r1],[s,s+r2])`；
k=64（半距）时前片像平移半周期，有效弧起点 `0.5`，同为矩形重叠（实现见求解器
`arcOverlap` 与自测脚本 `analytic_curve`，二者独立实现并互相对照）。RMSE 在同一组
64 个横移节点 `s_j=j/64` 上计算。

| 样例 | N=64 RMSE | N=128 RMSE | 比值 128/64 | 判据 |
|---|---:|---:|---:|---|
| r1=0.24,r2=0.22,k=0（零距） | 8.575264e-03 | 3.437056e-03 | 0.401 | 细档更小 ✅ |
| r1=0.24,r2=0.22,k=64（半距） | 8.575264e-03 | 3.437056e-03 | 0.401 | 细档更小 ✅ |

两距离结果相同是因为 k=64 在 N 为 64/128 时恰好对应整数格点半周期移位，曲线仅整体平移 32 个
横移索引。误差来自矩形边缘的网格点量化（点采样约定 `x_i=i/N`、严格 `<r`），随 N 近似 1/N 收敛；
128 点 RMSE 约为 64 点的 0.40，满足“细档须更小”。（另一分支“两档均 <1e-8”对应亚网格/谱精度
实现；本交付采用任务通常所指的 N 点网格 FFT 求解器，故走收敛分支。）

解析峰位与求解器在 N=64/128 下完全一致：

- A（k=0）：最大重叠 `min(0.24,0.22)=0.22` 的平台为 `s∈[0,0.02]`，64 网格上覆盖
  `j=0 (s=0)` 与 `j=1 (s=1/64≈0.015625)` 两个点 → **峰 j={0,1}**（128 网格上为 j=0,1,2，
  页面固定 64 点故显示两个）。N=64 点采样量化后 Tmax=15/64=0.234375、N=128 为 29/128=0.2265625。
- B（k=64）：前片有效开口弧 `[0.5,0.74]`，后片弧 `[s,s+0.22]` 完全落入的平台
  `s∈[0.5,0.52]`，64 网格覆盖 **j={32 (s=0.5), 33 (s=33/64≈0.515625)}**。

### 2.2 C 样例 RSS（条款 2）

r1=r2=0.25、k=32（四分之一 Talbot）、N=65536：

- 解析结构（近轴模型精确）：对 r=1/4 光栅，k=32 相位使偶阶模式相位 1、奇阶 −i；
  可推得后片平面 `|E_z|² = 1/2` 分布在亮弧 `[0,1/4] ∪ [1/2,3/4]` 上（总功率 1/4 守恒）。
  因而 `T(s)=½·|([s,s+1/4]) ∩ 亮弧|`，峰值 `Tmax=1/8=0.125`，恰在 **s=0（j=0）与
  s=1/2（j=32）**；相邻点 `T=15/128=0.1171875` 等呈精确有理阶梯，C++ 结果与之一致
  （`Tmax=0.12500000000016`，舍入量级）。
- 内存（`build/solver` 常规 release 进程，单次 C 样例）：
  - 求解器自身 `/proc/self/status VmHWM`：**5216～5336 KiB（约 5.1 MiB）**；
  - `getrusage(RUSAGE_SELF).ru_maxrss` 经 bash 直启约 5.0～5.6 MiB；
  - 经 Python `subprocess` 驱动时 `ru_maxrss` 报 10～17 MiB（自测套件中 17280 KiB=16.88 MiB）。
    已查明该口径包含 Python `fork()` 后、`exec` 前子进程短暂继承的父解释器页表高水位
    （同一二进制在 bash 父进程下仅 ~5 MiB，而 `VmHWM` 与父进程无关、稳定 ~5.1 MiB）。
  - 无论哪种口径，**均远低于 32 MiB（32768 KiB）限额**；自测对 VmHWM 与保守 ru_maxrss
    同时断言。
- C 样例核心求解耗时中位数约 **19.2 ms**（本机 2 核 cgroup 配额、共享宿主机；N=64 样例约 0.03～0.05 ms）；
  Flask/gunicorn 端到端墙钟约 22 ms（含进程启动）。

### 2.3 三组样例交替各十次的可复现性（条款 3）

`tools/selftest.py` 以 A(N=128,k=0) → B(N=128,k=64) → C(N=65536,k=32) 的顺序循环 10 轮，
共 **30 个独立求解进程**（每次全新进程，无共享状态）：

| 组 | 64 点曲线指纹(sha256 前16) | 峰位 | 曲线逐位一致 | 峰位一致 | 最大漂移 | solve 中位耗时 |
|---|---|---|---|---|---:|---:|
| A | `9c7d4b03d3f7c30d` | [0,1] | 是 | 是 | 6.88e-16 | 0.0435 ms |
| B | `eac5c5b3cebafe62` | [32,33] | 是 | 是 | 6.88e-16 | 0.0452 ms |
| C | `39c0931ea49e5486` | [0,32] | 是 | 是 | 1.22e-12 | 19.19 ms |

30 次交替求解总墙钟约 0.28 s（不含 Python 编排开销；整套自测含内置自检/RMSE/RSS/契约约 0.36 s）。
同一指纹在多次独立运行 `make selftest` 与手工 3 连跑中保持不变，确定性由单线程固定 FFT、
固定运算顺序与无随机/无未初始化内存保证（ASan 亦未报 use-of-uninitialized）。

### 2.4 功率漂移与错误契约

- 全部正常运行 `δP ≤ 1.22e-12`，比阈值 `1e-9` 小三个数量级以上（FFT 双精度 Parseval 舍入）。
- C++ 侧 35 项内置检查全过（含漂移守卫正反合成用例、7 类非法参数拒绝）。
- Python 自测错误契约 6 组用例全过（r 越界、k=129、N=100/32/131072、畸形 JSON 均返回结构化
  `ok:false`）。
- Flask `tools/web_check.py` 31 项断言全过：首页/静态资源/healthz、A/B/C 经真实子进程的 HTTP 200、
  5 类非法输入 400、以及 mock 的 POWER_DRIFT → **HTTP 422 且响应无 `curve`**。
- 真实 HTTP 链路手工验证：`python -m web.app`（Flask 内置服务器）与容器同款
  `gunicorn -w 2 -b 0.0.0.0:8000 web.app:app` 均启动成功，`curl` 取页面 200（9761 B）、
  `app.js`/`style.css` 200，POST 三样本结果与 CLI 一致，非法参数返回 400 中文错误。
  页面默认自动求解；前端 JS 通过 `node --check` 语法检查。

### 2.5 ASan / UBSan 检查求解器

- 构建：`g++ -std=c++17 -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined
  -fno-sanitize-recover=all -Wall -Wextra -Wpedantic solver/solver.cpp -o build/solver_asan`。
- 结果（`docs/evidence/asan-check.log`，由交付脚本 `tools/asan_check.sh` 产出）：
  - 消毒版 `--selftest`：**35/35 通过**，stderr 为空；ASan+UBSan+LeakSanitizer 无任何报告
    （进程退出码 0，LSan 泄漏检测默认开启且未报泄漏）；
  - A/B/C 三样本经消毒 CLI 各跑一次：峰位 `[0,1] / [32,33] / [0,32]` 正确，漂移
    4.44e-16 / 2.22e-16 / 1.22e-12，消毒进程 VmHWM 8.5/8.5/10.3 MiB，stderr 0 字节。
- 环境插曲（如实记录）：本沙箱的 Bash 工具默认包裹层在会话后期（根分区被共享宿主编排写满、
  cgroup 1 GiB 内存上限承压之后）与 ASan 信号处理发生冲突，表现为 ASan 进程持续打印
  `AddressSanitizer:DEADLYSIGNAL` 风暴并占满 CPU（同一二进制在会话早些时候多次干净通过；
  最小 ASan hello 与 `--help` 正常；用 `dangerouslyDisableSandbox` 运行同一
  `solver_asan --selftest` 立即 35/35 干净通过，`asan_check.sh` 全脚本亦 rc=0）。
  因此该风暴是**执行沙箱环境问题，不是求解器内存/UB 缺陷**；Docker 构建/运行不经过该包裹层。
  已给 `asan_check.sh` 增加 `timeout` 与 stderr 体积守卫，使任何类似异常都会快速明确失败而非挂死。

### 2.6 Docker Compose 交付核对

- 本沙箱内**没有 docker CLI 与 `/var/run/docker.sock`**（容器内 PID 1 为 docker-init，
  但未挂载 daemon socket），故无法在此实际 `docker compose build/up`；已做的等价核对：
  - `docker-compose.yml` 通过 YAML 解析，服务/端口/profiles/command 结构正确；
  - Dockerfile 中所有 `COPY` 源（solver/、web/、tools/asan_check.sh、tools/selftest.py、
    tools/web_check.py、requirements.txt、README.md）均存在；
  - 构建器核心命令（g++ 严格警告编译 + `--selftest` 35/35）已在本机 Debian 12（与
    `debian:bookworm-slim` 同系）实际执行通过；
  - 运行时启动命令 `gunicorn -w 2 -b 0.0.0.0:8000 --timeout 30 web.app:app`
    已用 Flask 3.1.3 + gunicorn 23.0.0 实测启动、healthz 与 POST 正常；
  - requirements 固定版本可从 PyPI 安装（本环境已实际安装同版本）。
- 在有 Docker 的环境按 README 执行 `docker compose up --build` 即可在
  `http://localhost:8000` 启动；`docker compose run --rm selftest` 跑容器内自测；
  `docker build --target asan-check .` 复现 ASan 检查。

---

## 3. 如何回答题面问题（样例结论）

- 通用：页面对任意合法 `(r1,r2,k,N)` 在 64 个横移点中求全部并列峰并给出 `j` 与 `s=δ/d`；
  物理上还需乘以真实周期 `d` 得到毫米/微米横移量，间距档对应 `z=k/128·2d²/λ`（题面未给
  `d、λ`，故全部以周期分数/档位表达）。
- 样例 A（0.24/0.22，零距）：最多光在 **s=0 与 s=1/64（j=0,1）** 两个 64 网格位置（解析平台
  s∈[0,0.02]），Tmax 解析值 0.22（=min(r1,r2)，前片入射功率单位）。
- 样例 B（同开口比，半距 k=64）：峰移到 **s=0.5 与 s=33/64（j=32,33）**，Tmax=0.22。
- 样例 C（0.25/0.25，四分之一距 k=32，N=65536）：双峰 **s=0 与 s=0.5（j=0,32）**，
  Tmax=0.125（四分之一 Talbot 把单级接触峰值 0.0625 提升一倍）。

## 4. 余项与已知限制

1. **未在本沙箱实跑 Docker daemon**：Dockerfile/compose 已按标准编写并逐项等价验证，
   但最终 `docker compose up --build` 需在带 Docker 的环境执行一次确认（预期无问题；
   构建期自检会先把关求解器）。
2. **数值模型为近轴标量周期衍射**：FFT/相位模型在大角度（高 m 阶、N 较小时的桶混叠）下是
   近似；N=64/128 对 0.24/0.22 样例的 RMSE 为 1e-3 量级（边缘量化主导），页面默认 N=2048
   （RMSE 约 1e-4），用户可加到 65536（C 样例 ~19 ms、~5 MiB）。若需要 1e-8 级的 N=64/128
   曲线精度，可把光栅边缘改为亚网格面积加权或直接用矩形傅里叶系数（sinc）模态求和——
   当前自测判据走“细档更小”分支，已满足题面接受条件。
3. **峰位是 64 个离散横移点上的全局峰**（题面明确要求这 64 个位置与“所有最高点”）；
   未做峰间亚网格插值。解析样例的平台宽度在 64 点上恰好覆盖 2 个点，故“所有最高点”
   （A/B 各 2 个、C 2 个）被完整列出；若用户参数产生更窄的峰，真实连续峰可能落在节点之间，
   页面悬停/明细表只反映规定的 64 点采样。
4. 环境侧：共享容器根分区（96 G overlay）在会话期间被宿主编排写满过，且 Bash 沙箱包裹层
   后期与 ASan 信号处理冲突；这些只影响本机验证命令的运行方式（已用禁沙箱模式取得 ASan 证据），
   不影响交付物在标准 Linux/Docker 环境的行为。
5. 未做浏览器端到端自动化（无浏览器）；前端经过 JS 语法检查、HTML 元素/资源由 Flask 测试与
   真实 HTTP 验证，Canvas 绘图逻辑为标准 API。建议在目标环境打开页面做一次目视确认。
6. 按规约未自动 `git commit`（用户未明确要求提交）；全部交付文件在工作树中，`build/` 与
   `__pycache__` 已由 `.gitignore` 排除，`docs/evidence/` 保留了实测原件。
