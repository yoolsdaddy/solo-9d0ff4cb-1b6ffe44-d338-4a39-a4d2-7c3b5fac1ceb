# 双光栅试算 + 脉冲积热 —— 构建与自测入口
CXX ?= g++
CXXFLAGS ?= -std=c++17 -O2 -Wall -Wextra -Wpedantic -Wno-unused-parameter
BUILD := build
SOLVER := $(BUILD)/solver
ASAN := $(BUILD)/solver_asan
PYTHON ?= python3

.PHONY: all build asan selftest webcheck clean

all: build

build: $(SOLVER)

$(SOLVER): solver/solver.cpp
	@mkdir -p $(BUILD)
	$(CXX) $(CXXFLAGS) $< -o $@
	@echo "built $@"

# 地址/未定义行为消毒构建并检查：C++ 内置自检（含热学）+ 热学/光学 CLI 冒烟
asan: $(ASAN)
	bash tools/asan_check.sh $(ASAN)

$(ASAN): solver/solver.cpp
	@mkdir -p $(BUILD)
	$(CXX) -std=c++17 -O1 -g -fno-omit-frame-pointer \
	  -fsanitize=address,undefined -fno-sanitize-recover=all \
	  -Wall -Wextra -Wpedantic $< -o $@
	@echo "built $@"

# 端到端样例自测（纯标准库 Python，驱动 C++ 求解进程）：
#   光学 RMSE/RSS/三组交替十次/错误契约 + 热学解析收敛/65536 两限值交替五次
selftest: $(SOLVER)
	$(PYTHON) tools/selftest.py --solver $(SOLVER) --rounds 10 --thermal-rounds 5

# Flask 路由/校验冒烟（需要安装 Flask 的 Python 环境）
webcheck: $(SOLVER)
	$(PYTHON) tools/web_check.py --solver $(SOLVER)

clean:
	rm -rf $(BUILD)
