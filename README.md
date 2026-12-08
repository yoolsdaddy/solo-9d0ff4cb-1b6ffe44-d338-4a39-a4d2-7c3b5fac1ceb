# 双光栅脉冲积热 · 最短关光间歇试算页（Flask + C++17）

脉冲光照射双光栅时，**第二片光栅的遮光涂层会吸收落在其上的全部光并积热**。
本项目在原“双光栅横移透光”试算光路（C++17 内置 radix-2 FFT + Flask 中文页面 +
Docker Compose）之上，新增一维无量纲导热方程的周期稳态谱解：网页沿用原光学参数
（开口比 r₁/r₂、间距档 k、采样数 N），再填写**横移格 j（0～63）**、
**开光时长 t_on（0.01～1）**与**温升上限 L**，给出长期周期稳态开光末全片峰值
温升不超限的**最短关光间歇 b\*（0～2，步长 0.01）**，并显示峰值温升与热点；
无合格档或功率漂移超限时说明原因并撤下旧建议。

## 物理与数值模型

### 光路（沿用原试算）

- 周期归一化 `u=x/d∈[0,1)`；均匀平面波垂直入射，前片单周期入射功率归一为 1。
- 两片同周期二进制振幅光栅，开口为左缘对齐矩形，开口比 r₁、r₂∈[0.1,0.9]；
  后片相对前片横移 `s=j/64`（横移格 j=0…63，j=32 即横移半周期），
  其后片透过函数开口弧起点在 `u=s`。
- 间距档 k∈{0,…,128}，`z=(k/128)z_T`，`z_T=2d²/λ`；傅里叶谐波传播相位
  `p_m=exp(−i2π k m²/128)`（k=0 零距、k=64 半自成像、k=32 四分之一距）。
- N 点等距网格（2 的幂，64～65536）+ 内置 FFT 得后片平面复场 `E_z` 与
  `|E_z|²`；64 个横移位置对应整数循环移位。
- 功率漂移守卫：`δP=|Σ|E_z|²/N − r₁|/r₁ > 1e-9` 即 `POWER_DRIFT`，
  不给出热学建议（Flask 422，前端撤下结果）。

### 积热方程（本轮新增）

- 第二片遮光带吸收落在其上的全部光，开口不吸热，故归一化热源
  `q(u)=|E_z(u)|²·(1−g₂,shift(u))`（网格点取值）。
- 一维无量纲导热方程，周期边界：

  `∂θ/∂t = α·∂²θ/∂u² − γ·θ + q(u)·h(t)`，

  其中 **扩散率 α=0.01、热容 C=1、线性散热率 γ=1**；开光期 `h=1`（时长
  a=t_on∈[0.01,1]），关光期 `h=0`（时长 b）。
- 谱离散 + 模态精确指数映射求**长期周期稳态**。第 m 模态 `λ_m=1+0.01(2πm)²`，
  周期稳态开光末模态系数：

  `Θ_m(b) = q̂_m/λ_m · (1−e^{−λ_m a}) / (1−e^{−λ_m(a+b)})`。

  对 b=0.00,0.01,…,2.00 共 **201 档**各做一次逆 FFT 取全片峰值
  `M(b)=max_i θ_i` 与热点 `i*=argmax θ_i`；按档序取首个 `M(b_k)≤L` 为
  最短合格档 `b*=k*·0.01`。201 档均不合格返回 `NO_QUALIFYING_OFF` 与中文原因。
- 单线程、确定性、无第三方库；热学与光学在同一 C++ 进程内共用同一 FFT 光路。

## 页面与接口

- `GET /`：中文工作台（参数面板 + 结论卡 + 4 张统计卡 + 三张 Canvas 图：
  M(b) 扫描（上限线/合格区/推荐标记/悬停读数）、开光末 θ(u) 与 q(u) 双轴分布
  （热点标记）、同一光路 64 点透光曲线（**点击曲线即选横移格并重新热算**）；
  无外部 CDN，离线可用）。
- `POST /api/thermal`：热学契约；`POST /api/solve` 同时保留原光学契约，
  并在请求含 `task:"thermal"`/`shift_j`/`t_on`/`temp_limit` 时自动分派热学。
- CLI：`build/solver` 从 stdin 读 JSON：
  - 光学：`{"r1":0.24,"r2":0.22,"gear":0,"samples":2048}`
  - 热学：`{"task":"thermal","r1":0.24,"r2":0.31,"gear":0,"samples":2048,
    "shift_j":32,"t_on":0.1,"temp_limit":0.105}`

  热学输出含 `scan[201]`（k/off/peak/hotspot）、`recommendation`
  （status/off_index/off/peak/hotspot_u/hotspots）、`reason`、
  `source_q[N]`、`field_theta[N]`、`optical_curve[64]`、`power`、
  `timing`、`process`（ru_maxrss 与 /proc VmHWM）。
- `build/solver --selftest`：**64 项**内置检查（光学 35 项回归 + 热学 29 项，
  含热学错误渲染契约）。

## 目录结构

```
solver/solver.cpp        C++17：FFT 光路 + 谱方法导热 + 201 档扫描 + JSON 协议 + 64 项 --selftest
web/app.py               Flask：/、/healthz、/api/solve（光学/热学分派）、/api/thermal、校验与错误契约
web/templates/index.html 热学工作台页面
web/static/app.js        三张 Canvas、控件同步、点击选格、错误/撤建议
web/static/style.css     样式（无外部依赖）
tools/selftest.py        端到端自测：光学 RMSE/RSS/十次复现/契约 + 热学解析收敛/65536 两限值交替五次/RSS/契约
tools/web_check.py       Flask test_client 59 项断言（含热学 HTTP 与 POWER_DRIFT→422）
tools/asan_check.sh      ASan+UBSan+LSan：64 项内置 + 光学三样本 + 热学三案例（含风暴重试）
Makefile / Dockerfile / docker-compose.yml   构建、自测、多阶段镜像与 Compose 启动
docs/REPORT.md           实现说明、实测数据与余项
docs/evidence/           selftest 报告/日志与 ASan 日志原件
```

## 快速开始（Docker Compose，推荐）

```bash
docker compose up --build        # 启动后打开 http://localhost:8000
```

页面加载后自动求解题面热解析例（r₁=0.24, r₂=0.31, k=0, N=2048, j=32,
t_on=0.1, L=0.105）：预期 **b\*=1.58（第 158 档），M\*≈0.104985，热点 u≈0.120**。
「同光路 · L=0.10」按钮演示**无合格档**（b=2.00 时 M≈0.10066 仍 > 0.10）与撤建议。

容器内完整自测（光学 + 热学全部条款）：

```bash
docker compose run --rm selftest
```

ASan/UBSan 检查（构建专用目标，构建阶段亦会执行）：

```bash
docker build --target asan-check -t dgrating-asan .
docker run --rm dgrating-asan
```

## 本地开发运行

需要 g++（C++17）与 Python 3.10+（Flask 仅网页/ web_check 需要；selftest 纯标准库）：

```bash
make build                       # 生成 build/solver（零警告）
python3 -m pip install -r requirements.txt
SOLVER_BIN=$PWD/build/solver python3 -m web.app     # http://localhost:8000
# 或容器同款：gunicorn -w 2 -b 0.0.0.0:8000 --timeout 30 web.app:app
make selftest                    # 约 27 s（含热学 10 个 N=65536 进程）
make webcheck                    # 需 Flask
make asan                        # 编译消毒版并运行 tools/asan_check.sh
```

## 自测结论摘要（2026-12-08 本机实测，详见 docs/REPORT.md 与 docs/evidence/）

| 条款 | 结果 |
|---|---|
| 热学解析例收敛 (0.24/0.31, k=0, j=32, a=b=0.1) | 解析峰 M=0.374461；N=64 误差 7.039e-3，N=128 误差 1.669e-3（比值 0.237），**128<64 ✅**；C++ 与独立 Python DFT 网格实现差 ≤5e-16 |
| 65536 点 L=0.105（t_on=0.1） | **b\*=1.58（k=158）**，M=0.10497608（解析 0.10497585，差 2.2e-7），热点 u=0.119995（i=7864） |
| 65536 点 L=0.10 | **NO_QUALIFYING_OFF**：M(b=2)=0.10065492 > 0.10（差 6.55e-4） |
| 两限值交替各 5 次（10 个独立进程） | 同限值 5 次扫描/全场/推荐指纹完全一致（fp `4f592f5430210e73` / `c41a00bac703ac4d`），两限值结论不同 |
| RSS（常规 C++ 热学 N=65536 进程） | 求解器自身 VmHWM ≈ **7.4 MiB**（≤32 MiB）；光学 C 样例 VmHWM 5.0 MiB、保守 ru_maxrss 17.8 MiB |
| ASan+UBSan+LSan | 内置 **64/64** 通过、stderr 无消毒报告；光学 A/B/C + 热学 N=128/2048 三案例 CLI 全过（沙箱信号风暴经脚本重试机制处理，见 REPORT 环境说明） |
| Flask 契约 | web_check **59 项断言**全过；gunicorn 容器同款命令实测 /、静态资源、/api/thermal、/api/solve 分派、400、POWER_DRIFT→422 |
| 光学基线回归 | A/B RMSE 8.575e-3→3.437e-3、峰位 {0,1}/{32,33}；C 样例峰 {0,32} Tmax=1/8；A/B/C 交替 10 轮 30 进程逐位一致（指纹不变） |

## 模型边界

- 热学为**一维周期无量纲模型**：温度为无量纲温升，时间/扩散/散热系数按题面取
  α=0.01、C=γ=1；未引入真实周期 d、波长 λ、真实光功率密度（W/m²）、涂层热导率/
  比热/厚度与三维侧向散热，故输出以题设无量纲单位表达；工程换算需补充这些参数。
- 光学仍是近轴标量周期衍射（大角度/小 N 桶混叠为近似）；热学空间离散为 N 点
  傅里叶谱 + 网格点源，粗 N（64/128）峰温误差由矩形边缘量化主导、约二阶收敛，
  页面默认 N=2048、复现条款用 N=65536（误差 ~1e-6）。
- 峰位/热点是 N 网格点上的全局最大；未做峰间亚网格插值。
