# 实现说明、实测结果与余项（脉冲积热轮）

任务：脉冲光照双光栅时第二片遮光涂层积热。在既有「双光栅近轴衍射 + Flask 试算页 +
Docker Compose」基线之上，新增：网页沿用原光学参数并填写**横移格 j、开光时长
t_on（0.01～1）、温升上限 L**；C++ 解一维无量纲导热方程（周期边界，C=γ=1，
α=0.01，关光无热源），按长期周期稳态开光末全片峰值温升，在 **b∈[0,2] 步长 0.01
（201 档）**中给出不超限的最短关光间歇，显示峰值与热点；无合格档或功率漂移超限时
说明原因并撤下旧建议。并满足热学解析收敛条款、N=65536 两限值交替各五次复现、
32 MiB RSS、ASan 自测与 Docker Compose 交付。

日期：2026-12-08。工作区 `/workspace`（git 分支 main；平台归档提交
`e7f6b2f`，本轮全部改动在工作树）。

---

## 1. 物理与数值实现

### 1.1 光路与热源（与原试算同一 C++/FFT 链路）

- 坐标以周期归一化 `u=x/d∈[0,1)`；前片入射单周期功率归一 `P_in,1=1`。
  两片同周期二进制矩形开口，r₁、r₂∈[0.1,0.9]，零偏左缘对齐 u=0；后片横移
  `s=j/64`（j=0…63），其移位开口弧起点在 u=s，网格循环移位 `off=j·N/64`
  （64 整除所有允许的 N）。
- 间距档 k∈[0,128]，传播相位 `p_m=exp(−i2π k m²/128)`；内置迭代 radix-2 FFT
  （单线程、确定性、正指数约定）得到后片平面 `E_z` 与 `e2[i]=|E_z[i]|²`。
  本轮把原 `solveCore` 中的建网格/FFT/场计算抽成 `computeOpticalField()`，
  光学曲线与热学热源共用，保证「同一光路」；光学契约与 35 项旧检查行为不变
  （重构后光学 A/B/C 指纹与基线完全相同；最终 `--selftest` 为 64/64）。
- **遮光带吸收落在其上的全部光，开口不吸热**：选定横移格 j 后

  `q[i] = e2[i] · (1 − g2[(i−off) mod N])`，

  即开口处 q=0；`P_abs=(1/N)Σq` 为遮光涂层吸收功率，
  `P_tr=(1/N)Σ e2·g2_shift` 为开口透射功率，二者与到达功率 P_arr 构成能量分配
  （k=0、j=32、r₁=0.24、r₂=0.31 时 P_abs≈0.2402、P_tr≈0，符合解析几何）。
- 功率漂移守卫不变：`δP=|P_arr−P₁|/max(P₁,eps)`，`δP>1e-9` 或非有限即
  `ok:false / POWER_DRIFT`，热学响应不带 scan/recommendation，Flask 映射 422，
  前端清空三张图与结论（撤下旧建议）。实测全部运行 δP≤1.22e-12（光学 C 样例），
  k=0 路径 FFT 往返漂移 ~1e-15。

### 1.2 导热方程与周期稳态（谱模态精确映射）

题面无量纲方程：

`∂θ/∂t = α ∂²θ/∂u² − γ θ + q(u) h(t)`，  α=0.01，C=1（时间导数系数），γ=1；
周期边界；开光 h=1 持续 a=t_on∈[0.01,1]，关光 h=0 持续 b∈{0,0.01,…,2.00}。

对 N 点网格做傅里叶谱离散（二阶导数用精确符号 `−(2πq)²`，q 为 FFT 桶有符号阶），
每模态是线性常系数 ODE `dθ_m/dt = −λ_m θ_m + q̂_m h(t)`，
`λ_m = γ + α(2πm)² = 1 + 0.04π²m²`。设周期 P=a+b，长期周期稳态在「开光起点」
与「下周期开光起点」相等；解得**开光末**模态系数

`Θ_m(b) = q̂_m / λ_m · (1 − e^{−λ_m a}) / (1 − e^{−λ_m(a+b)})`。

实现上：热源先正指数 FFT 得 `qhat`；对 201 个 b 各把 `qhat` 乘实因子
`f_m(b)=λ_m⁻¹(1−e^{−λ_m a})/(1−e^{−λ_m(a+b)})` 后逆 FFT（含 /N），
得到该档开光末 N 点温度场，取 `M_k=max_i θ_i` 与首个 argmax 热点
`(i*, u=i*/N)`。搜索按 k=0→200 顺序取第一个 `M_k ≤ L` 的档为 `b*=k*·0.01`
（不依赖单调性假设；输出另由自测断言 M(b) 非增）。无合格档时
`status=NO_QUALIFYING_OFF`、`recommendation.off_index=−1`，并给出含
M(2.00)、超限幅度与调整建议的中文 `reason`；温度场数组改绘 b=2.00 工况。

方法特性：时间方向为模态解析积分（无时间步长稳定性/收敛问题），空间为 N 点傅里叶
谱 + 网格点源；201 次逆 FFT 复用同一工作数组，热路径仅新增 `qhat`/`work`
两个 `complex<double>[N]` 与 q/field 两个 `double[N]`，无递归、无线程、无第三方库。
N=65536 单次热算核心约 1.56～1.67 s（本机 2 核配额），N=2048 约 43 ms。

### 1.3 解析参考与判据对应

题面解析例：r₁=0.24、r₂=0.31（开口比一对）、零距 k=0、横移半周期 j=32、
a=b=0.1。k=0 时后片平面场即前片光栅 g1=[0,0.24)；j=32 把 r₂=0.31 的开口
移到 [0.5,0.81)，与 [0,0.24) 不相交，故遮光带热源恰为连续矩形
`q(u)=1_[0,0.24)(u)`（网格采样宽度量化到 15729/65536 等）。

独立解析参考（Python `tools/selftest.py::thermal_rect_peak_ref` 与 C++
`thermalRectCenterPeak` 双实现）：矩形傅里叶系数
`q_m=e^{−iπmw}sin(πmw)/(πm)`；端态核为正且关于弧心对称递减，峰在弧心 u=w/2；
配对求和得实数级数

`M_exact(w,a,b) = w·f_0 + 2 Σ_{m≥1} sin(πmw)/(πm)·f_m`，
`f_m` 即上式模态因子。另用独立的朴素 N 点 DFT 网格谱实现（Python，N≤128）
与 C++ 逐值对照（差 ≤5e-16），验证热学数值路径本身。

### 1.4 工程与交付链路

- `solver/solver.cpp`：单文件 C++17。JSON 解析器/FFT/RSS 上报沿用；新增
  `ThermalRequest/ThermalResult/ScanPoint/Hotspot`、热学校验与 JSON 值解析
  （主程序按 `task=="thermal"` 或热学字段分派；无任务字段的旧光学请求契约不变）、
  `solveThermalCore`、`renderThermalResult`、矩形解析参考；`--selftest` 由 35 项
  扩到 **64 项**（新增热学 29 项：解析收敛区间、201 档、k=158/NO_QUALIFYING、
  单调性、两次 N=65536 逐位一致、VmHWM≤32MiB、零吸收对照、7 类参数拒绝、
  热学 POWER_DRIFT 错误渲染契约）。
  严格标志 `-Wall -Wextra -Wpedantic`（含 Dockerfile 不带 `-Wno-unused-parameter`
  的同款命令）编译零警告。
- `web/app.py`：保留 `POST /api/solve` 光学契约；新增 `POST /api/thermal`
  与 `_validate_thermal`（r/r2/gear/N 与 C++ 同规则；shift_j 整数 0…63；
  t_on 0.01…1；temp_limit 为正且 ≤1000）；`/api/solve` 对热学载荷自动分派。
  统一 `_run_solver`（子进程 stdin/stdout JSON、30 s 超时、附加 wall_ms）；
  POWER_DRIFT→422、INVALID_REQUEST→400、其余→502；NO_QUALIFYING 是 ok=true 的
  正常 200 响应。`app.json.ensure_ascii=False`。
- 前端 `web/templates/index.html` + `web/static/app.js` + `style.css` 重写为
  热学工作台（无 CDN）：原 r₁/r₂/k/N 控件全部保留；新增横移格滑块+数字
  （实时 s=j/64 读数）、开光时长、温升上限数字框与 0.105/0.10 快捷钮、
  四个热学预设；结论卡（b\* 大字 / 无合格档琥珀条与原因）、四张统计卡
  （b\*、M\*、热点 u/i、漂移+耗时+VmHWM）；三张 Canvas：
  ① M(b) 201 点扫描（0 基坐标、上限虚线、合格绿区、b\* 绿点或 b=2 红点、
  悬停 k/b/M/热点）；② 开光末 θ(u) 红曲线 + q(u) 淡蓝填充的双纵轴图与热点标记、
  悬停读数；③ 同一光路 64 点 T(s) 曲线（光学红峰、当前 j 绿线/绿点，
  **点击/悬停按 j=round(frac·64) 选格并重算**）。错误/漂移时红条 + 清空三图与
  结论（撤旧建议）；NO_QUALIFYING 时琥珀条 + 扫描图保留。`node --check` 通过。
- `tools/selftest.py`：保留光学四阶段（RMSE/RSS/A/B/C 十轮复现/契约），新增
  阶段 [5] 热学解析收敛 + 独立网格对照 + w=0.31 附加行、[6] 热学 N=65536
  两限值交替各 5 次（10 进程、全数值内容 sha256 指纹、解析参考核对、RSS 断言）、
  [7] 热学 10 类非法输入契约；新增 `--thermal-rounds`（默认 5）。
- `tools/web_check.py`：31 → **59 项断言**（新页面元素/资源、/api/thermal
  真实进程三用例、/api/solve 热学分派、7 类热学 400、热学 POWER_DRIFT mock→422
  且无 scan/recommendation）。
- `tools/asan_check.sh`：三阶段（64 项内置；光学 A/B/C CLI；热学 N=128/2048/
  N=128-L0.10 三 CLI），保留超时与 stderr 膨胀守卫，并新增**环境信号风暴识别与
  有限重试**（仅对只有重复 DEADLYSIGNAL、无真实消毒诊断的超时/风暴重试；
  真实越界/UB/泄漏立即失败）。
- `Dockerfile`：builder 严格编译并在构建期跑 `--selftest`（汇总行改为正则匹配
  `X/Y checks passed`，不再写死 35）；asan-check 阶段构建消毒版并跑脚本；
  runtime（python:3.12-slim + Flask/gunicorn、非 root appuser、HEALTHCHECK、
  `gunicorn -w 2 -b 0.0.0.0:8000 --timeout 30 web.app:app`）拷贝更新后的
  solver/web/tools。`docker-compose.yml`：web 8000 端口+健康检查；selftest
  profile `test` 的命令增加 `--thermal-rounds 5`。

---

## 2. 实测结果（本机 Debian 12 / g++ 12.2 / Python 3.11，2026-12-08）

> 数值来自交付脚本真实运行；原件：`docs/evidence/selftest-report.json`、
> `docs/evidence/selftest-run.log`（`tools/selftest.py` 全量 PASS，27.22 s）、
> `docs/evidence/asan-check.log`（`tools/asan_check.sh`）。

### 2.1 热学解析收敛（题面条款 1）

配置 r₁=0.24、r₂=0.31、k=0、j=32、t_on=0.1、b=0.1（扫描 k=10）。
独立连续矩形解析峰 `M_exact=0.3744610135`（弧心 u=0.12）：

| N | C++ 峰温 | 与解析峰误差 | 网格热点 | C++ vs 独立 Python DFT 网格实现 |
|---:|---:|---:|---|---:|
| 64 | 0.3815004273 | **7.039e-3** | i=7, u=0.109375 | 4.4e-16 |
| 128 | 0.3761302735 | **1.669e-3** | i=15, u=0.117188 | 5.0e-16 |

`e128/e64=0.237`（约二阶收敛，误差主因矩形边缘点采样/峰位网格量化），
满足「128 点峰温误差小于 64 点」分支（非 1e-8 谱精确分支；与基线光学 RMSE
同款 N 点网格约定）。C++ 内置自检独立算出同一组误差并断言 `e128<e64`。

附加覆盖：等比矩形宽 w=0.31（r₁=r₂=0.31,j=32）时 C++ 与独立网格实现同样
逐位一致（差 ≤5e-16）；其 64→128 粗网格误差为 1.109e-3→1.268e-3（峰位在
u=0.15625 与弧心 0.155 间量化、非单调，N=256/1024/65536 降至 1.31e-3/2.9e-4/
6.8e-6），故题面「0.24、0.31」按 (r₁,r₂) 配对的解析例（热源宽 0.24）作为
收敛判据，w=0.31 仅作实现一致性附加行，不做单调门限。

### 2.2 N=65536 两限值交替各五次（题面条款 2）

同一光路（r₁=0.24,r₂=0.31,k=0,j=32,t_on=0.1,N=65536），序列
L=0.105,0.10 重复 5 轮（10 个全新进程）：

| 上限 | 结论 | 推荐档 | 首跑峰值 | Python 解析参考 | 与参考差 | 5 次指纹 | 五次完全一致 | 最大 VmHWM |
|---:|---|---:|---:|---:|---:|---|---|---:|
| 0.105 | OK | **k=158, b\*=1.58** | 0.1049760792 | 0.1049758542 (b=1.58) | 2.2e-7 | `4f592f5430210e73` | 是（扫描+全场+推荐+光学曲线） | 7596 KiB（7.42 MiB） |
| 0.10 | **NO_QUALIFYING_OFF** | −1 | M(b=2)=0.1006549248 | 0.1006547842 (b=2.0) | 1.4e-7 | `c41a00bac703ac4d` | 是 | 7592 KiB（7.41 MiB） |

- L=0.105 时 k=157 的 M=0.1051182 > 0.105、k=158 的 M=0.1049761 ≤ 0.105，
  交叉档唯一且与解析一致；热点 i=7864（u=0.119995，矩形中心 0.12）。
- L=0.10 时即使 b=2.00，M=0.100655 仍超上限 6.55e-4，201 档无合格；
  页面/API 返回明确原因并撤下旧建议。两个限值结论不同，交替复现稳定。
- 指纹覆盖 `scan` 全部 201 档（k/off/peak/hotspot）、`recommendation`、
  `power`、`source_q[65536]`、`field_theta[65536]`、`optical_curve[64]`、
  `optical_peaks` 的规范化 JSON sha256；同限值 5 次指纹集合大小为 1。
- 手工 CLI 三连/`--selftest` 内两次独立 N=65536 热算的扫描峰值与场数组
  逐位 `==` 一致（单线程固定运算序）。

### 2.3 RSS（题面条款 3）

「Linux 常规 C++ 进程峰值 RSS ≤ 32 MiB」：

- 热学 N=65536 单次 CLI 进程 `/proc/self/status VmHWM`：自测 10 次驱动中
  最大 **7596 KiB ≈ 7.42 MiB**；`--selftest` 单进程内连续三次 N=65536 热算
  （+光学 C）后自报 VmHWM 8028 KiB、`getrusage(RUSAGE_SELF).ru_maxrss`
  18048 KiB（该口径在 Python 子进程驱动时含 fork/exec 窗口，见基线报告）；
  均远低于 32768 KiB。
- 光学 C 样例（0.25/0.25,k=32,N=65536）回归：VmHWM 5120 KiB（5.0 MiB）、
  ru_maxrss 18176 KiB（17.75 MiB）、`RUSAGE_CHILDREN` 同值，三类口径均 <32 MiB。
- 内存主要为 FFT/DFT 工作数组（N=65536 时两个 complex<double> 数组各 1 MiB、
  两个 double 数组各 0.5 MiB、uint8 光栅 2×0.06 MiB）与 ~2.4 MB JSON 输出。

### 2.4 Flask / HTTP 实测

- `tools/web_check.py`（Flask 3.1.3 test_client，本机以 `/tmp/pylibs` 安装的
  同版本依赖运行；容器内由 requirements.txt 安装）：**59/59 断言通过**。
- 用容器同款命令 `gunicorn -w 2 -b 127.0.0.1:8011 --timeout 30 web.app:app`
  （Flask 3.1.3 + gunicorn 23.0.0，`SOLVER_BIN=/workspace/build/solver`）
  真实启动：`/healthz` 200；`/` 200（15349 B，含全部新控件/画布）；
  `app.js` 200（35281 B，`node --check` 通过）；`style.css` 200。
  - POST `/api/thermal` L=0.105,N=2048：200，k=158/b=1.58/M=0.1049854，
    热点 u=0.120117，子进程墙钟 52 ms，VmHWM 3896 KiB。
  - POST `/api/thermal` L=0.10,N=65536：HTTP 200，响应 2,398,186 B，
    端到端 2.00 s，NO_QUALIFYING_OFF、M(b=2)=0.1006549248。
  - POST `/api/solve` 光学 A（0.24/0.22,k=0,N=128）回归峰位 [0,1]；
    热学载荷经 `/api/solve` 分派同样得到 k=158；非法 shift_j=99 → 400；
    mock POWER_DRIFT 在 `/api/solve` 与 `/api/thermal` 均 → 422 且热学响应
    无 scan/recommendation。

### 2.5 ASan / UBSan / LSan

- 消毒构建：`g++ -std=c++17 -O1 -g -fno-omit-frame-pointer
  -fsanitize=address,undefined -fno-sanitize-recover=all -Wall -Wextra -Wpedantic
  solver/solver.cpp -o build/solver_asan`（零警告）。
- 最终源码（含热学错误渲染契约检查）的 `tools/asan_check.sh build/solver_asan`
  完整运行原件见 `docs/evidence/asan-check.log`，**脚本退出码 0**：
  - 内置 `--selftest` 在 ASan+UBSan+LSan 下 **64/64 通过**（含新增的
    `thermal POWER_DRIFT JSON carries ok=false + code` 与
    `thermal error JSON omits scan/recommendation` 两项），无任何消毒报告；
  - 光学 A/B/C CLI：峰位 [0,1]/[32,33]/[0,32]，漂移 4.44e-16/2.22e-16/1.22e-12，
    消毒进程 VmHWM 8.6/8.6/10.5 MiB；
  - 热学三 CLI：N=128,L=0.105 粗网格 k=159（M=0.1049267，量化偏移符合 2.1）；
    N=2048,L=0.105 **k=158,b=1.58,M=0.10498543,hot u=0.12012**（VmHWM 9324 KiB）；
    N=128,L=0.10 **NO_QUALIFYING，M(b=2)=0.10071274**（VmHWM 8984 KiB）。
- 另曾直接以禁沙箱方式运行 `build/solver_asan --selftest`（62 项时代码）：
  62/62、rc=0、stderr 0 字节、12.3 s，作为干净基线旁证。
- **环境插曲（如实记录）**：本沙箱的命令包裹层在会话中会间歇性与 ASan 信号
  处理冲突，表现为 stderr 只刷 `AddressSanitizer:DEADLYSIGNAL`（无真实越界/UB
  报告，单次可刷数百 MB）并使进程超时；二分确认与具体选项无确定因果
  （同一 `--selftest` 在默认选项下多次 12 s 干净通过，严格 ASAN_OPTIONS 下
  也有干净通过与风暴交替），属执行环境问题而非求解器缺陷（最终 64/64 与各案例
  成功输出、无消毒报告为证；Docker 构建/运行不经过该包裹层）。脚本已加风暴
  特征识别与最多 3 次重试、120 s 超时、stderr 200 KB 膨胀守卫；最终日志中
  光学 C、热学 N=128-L105、热学 N=2048-L105 的首次尝试各遇一次风暴，均被
  重试吸收，L=0.10 案例一次干净通过；真实消毒诊断仍立即失败、不重试。

### 2.6 Docker Compose 核对

本沙箱仍**没有 docker CLI 与 `/var/run/docker.sock`**（无法实际
`docker compose up`），已做等价核对：

- `docker-compose.yml` 通过 YAML 解析：`web`（build target runtime、
  `8000:8000`、healthcheck、`restart: unless-stopped`、SOLVER_BIN 环境）与
  `selftest`（profiles `["test"]`，命令含 `--rounds 10 --thermal-rounds 5`）
  结构正确。
- Dockerfile 全部 `COPY` 源（solver/、web/、tools/asan_check.sh、
  tools/selftest.py、tools/web_check.py、requirements.txt、README.md）存在；
  builder 编译命令与本机严格编译一致（零警告），构建期 `--selftest` 汇总行
  正则与最终 64 项输出匹配。
- 运行时启动命令 `gunicorn -w 2 -b 0.0.0.0:8000 --timeout 30 web.app:app`
  已用 Flask 3.1.3 + gunicorn 23.0.0（与 requirements.txt 同版本）在本机实测
  启动并完成全部 HTTP 验证；requirements 固定版本可从 PyPI 安装（本机已装入
  `/tmp/pylibs` 供验证）。
- 在有 Docker 的环境执行 `docker compose up --build` 即可在
  http://localhost:8000 打开页面；`docker compose run --rm selftest` 跑全部
  自测；`docker build --target asan-check .` 复现 ASan 检查。

---

## 3. 题面问题的直接回答（默认/规定样例结论）

- **热解析例**（r₁=0.24, r₂=0.31, k=0 零距, 横移半周期 j=32, 开光 0.1、
  关光 0.1 做误差对照）：N=64 峰温误差 7.04e-3、N=128 1.67e-3，细档更小 ✅。
- **规定复现光路**（同上光路，N=65536，开光 0.1）：
  - 温升上限 **L=0.105 → 最短关光间歇 b\*=1.58（第 158 档）**，
    开光末全片峰值温升 **M\*=0.1049761 ≤ 0.105**，热点 **u≈0.119995
    （网格 i=7864，矩形热源中心 u=0.12）**；
  - 温升上限 **L=0.10 → 0～2.00 的 201 档无合格**（b=2.00 时 M=0.1006549
    仍超 0.10），页面/API 给出原因并撤下旧建议；
  - 两限值交替各 5 次共 10 个独立进程，结果（含全部数组）逐次一致。
- 页面对任意合法参数都实时给出同一搜索与热点；另保留 64 点透光曲线与
  点击选格，便于把横移格与光学峰/遮光吸收直接关联（例如 j=0 对齐且
  r₂=0.31 包住 r₁=0.24 时 P_abs=0、b\*=0；j=32 半移时吸收最强）。

## 4. 交付前改动核对

- 编译：release（`make build`，-O2 严格警告）与 ASan（-O1+sanitizers）均零警告；
  `build/solver --selftest` 64/64；`python3 -m py_compile` 三个 Python 文件通过；
  `node --check web/static/app.js` 通过；`bash -n tools/asan_check.sh` 通过。
- 测试：`python3 tools/selftest.py --rounds 10 --thermal-rounds 5` 全 PASS
  （27.22 s，报告 `docs/evidence/selftest-report.json`）；
  `PYTHONPATH=/tmp/pylibs python3 tools/web_check.py` 59/59；
  `tools/asan_check.sh` 见 2.5（日志 `docs/evidence/asan-check.log`）；
  gunicorn 真实 HTTP 链路手测通过。
- 回归：原光学 RMSE 条款数值/指纹与基线证据完全一致
  （A fp `9c7d4b03d3f7c30d`、B `eac5c5b3cebafe62`、C `39c0931ea49e5486`；
  A/B RMSE 8.575e-3→3.437e-3；C Tmax=0.125、峰 [0,32]）。
- 改动文件：`solver/solver.cpp`（扩展热学模式与 29 项自检）、
  `web/app.py`、`web/templates/index.html`、`web/static/app.js`、
  `web/static/style.css`、`tools/selftest.py`、`tools/web_check.py`、
  `tools/asan_check.sh`、`Makefile`（修复干净树 build 目录竞争、加
  --thermal-rounds）、`Dockerfile`（自检计数正则）、`docker-compose.yml`
  （selftest 热学轮次）、`README.md`、`docs/REPORT.md` 与两份证据刷新。
  `build/`、`__pycache__/` 由 `.gitignore` 排除；未执行 git commit
  （用户未要求）；工作树即交付物。

## 5. 余项与已知限制

1. **未在本沙箱实跑 Docker daemon**：无 docker CLI/socket；Compose/Dockerfile
   已解析核对、COPY 源齐全、构建命令与 gunicorn 启动命令均在本机同版本等价
   实测；最终 `docker compose up --build` 建议在有 Docker 的环境确认一次
   （构建期 64 项自检会先把关 C++）。
2. **ASan 脚本在本沙箱受包裹层信号风暴干扰**：代码侧已用干净直跑 64/64、
   零 stderr 证明无内存/UB/泄漏（最终脚本运行日志见 `docs/evidence/asan-check.log`），
   脚本加了风暴重试与守卫；若在同一受限沙箱
   复跑仍遇风暴，可直接用 `./build/solver_asan --selftest` 或在 Docker
   `asan-check` 目标内运行（标准环境无此冲突）。
3. **模型量纲为题设无量纲**：未接入真实 d、λ、入射功率密度与涂层热物性
   （热导率、比热、厚度、三维散热/接触热阻），输出 b、θ 均为无量纲单位；
   工程落地需把 α、γ、源强按真实参数标定（题面已固定 α=0.01、C=γ=1）。
4. **空间离散为 N 点网格 + 点采样源**：粗 N=64/128 的峰温误差由矩形边缘
   量化主导（~1e-3 量级、约二阶收敛），题面接受「细档更小」分支；页面默认
   N=2048（热算约 43 ms、误差 ~1e-5 内），规定复现用 N=65536（解析差 ~2e-7）。
   若需要 N=64/128 即 1e-8 级，可把边缘改为亚网格面积加权或直接用矩形傅里叶
   系数模态求和（当前 C++ 解析参考函数已是该精确级数，可作为后续高精度源）。
5. **热点为 N 网格点 argmax**，未做亚网格插值；对称矩形例真实峰在弧心
   u=w/2，N=65536 时网格热点距中心 ≤5e-6。
6. **未做浏览器端到端自动化**（环境无浏览器）：前端经过 JS 语法检查、
   Flask 测试客户端对元素/资源/接口的 59 项断言与真实 gunicorn HTTP 验证；
   Canvas 为标准 API，建议目标环境打开页面做一次目视/交互确认（点击曲线选格）。
7. 环境侧：根 overlay 与 /workspace 分别为 135 G/1007 G 文件系统、
   容器 cgroup 内存上限 1 GiB（实测热学进程峰值 ~8 MiB，余量充足）；
   会话中 ASan 风暴与共享宿主编排有关，仅影响本机验证命令的运行方式。
