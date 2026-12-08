// =============================================================================
// double_grating_solver.cpp
//
// 双光栅装调：单周期一维近轴（Fresnel / 傅里叶角谱）衍射求解器
//
// 物理模型（无量纲，周期 d 归一化为 1，u = x/d）：
//   * 均匀平面波垂直入射，前片入射功率按单周期归一化为 P_in = 1。
//   * 两片同周期，开口比 r1,r2 ∈ [0.1,0.9]；零偏时两片开口左缘都在 u=0。
//   * 间距档 k ∈ [0,128]，物理间距 z = (k/128) * z_T，
//     其中完整自成像（Talbot）距离 z_T = 2 d^2 / λ。
//     近轴下第 m 个傅里叶谐波的传播相位为
//         p_m = exp(-i π λ z m^2 / d^2) = exp(-i 2π k m^2 / 128)。
//     k=0   -> p_m = 1                 （零距接触）
//     k=64  -> p_m = (-1)^m            （半自成像，像平移半周期）
//     k=32  -> p_even=1, p_odd=-i      （四分之一自成像）
//   * 每个周期用 N（采样数，2 的幂，64..65536）个等距网格点做 FFT 传播；
//     横移曲线在一周期内固定取 64 个等距位置 s_j = j/64, j=0..63，
//     因 64 | N，每个横移恰好对应整数个网格循环移位。
//   * 第 j 个横移的双片透射功率（以前片入射功率为单位）：
//         T_j = (1/N) Σ_i |E_z[i]|^2 * g2[(i - off_j) mod N]
//     其中 E_z 是前片透过场传播到后片平面的复场，g2 是后片二进制开口。
//
// 功率漂移守卫：无损近轴传播必须满足 Parseval 功率守恒。
//   P1   = (1/N) Σ |g1[i]|^2        （前片出射功率）
//   P_arr= (1/N) Σ |E_z[i]|^2       （到达后片平面的功率）
//   drift = |P_arr - P1| / max(P1, eps)
//   drift > 1e-9 即判定求解不可信：返回 ok=false / POWER_DRIFT，不带曲线，
//   由 Flask 接口报错、前端撤下曲线。
//
// 接口：
//   solver            从 stdin 读一个 JSON 请求，stdout 输出一个 JSON 结果
//                     光学请求：{r1,r2,gear,samples} -> 64 点透光曲线/峰位/漂移
//                     热学请求：{"task":"thermal", ..., shift_j, t_on, temp_limit}
//                       在同一光路上取第二片遮光带吸收源 q(u)=|E|²(1-g2_shift)，
//                       谱方法解周期一维导热方程（alpha=0.01, C=gamma=1）的长期
//                       周期稳态，扫描关光间歇 b∈[0,2] 步长 0.01，给出不超限的
//                       最短档、开光末峰值温升与热点；无合格档返回
//                       status=NO_QUALIFYING_OFF 并说明原因。
//   solver --selftest 运行内置解析/FFT/守卫/样例/热学收敛与复现自检（ASan 友好）
//
// 仅依赖 C++17 标准库；FFT 为内置迭代 radix-2，单线程、确定性。
// =============================================================================

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <chrono>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <sys/resource.h>
#include <utility>
#include <vector>

namespace dg {

constexpr double PI = 3.141592653589793238462643383279502884;
constexpr int kShiftCount = 64;          // 页面固定的横移位置数（横移格 j=0..63）
constexpr double kDriftLimit = 1e-9;     // 两片之间功率相对漂移阈值
constexpr double kPeakTol = 1e-11;       // 最高点评分并列容差（绝对透射率）

// ---- 脉冲积热模型常量（题面规定的一维无量纲导热方程）----
//   dtheta/dt = alpha * d2theta/du2 - gamma * theta + q(u) * h(t)
// 周期边界 u∈[0,1)；热容 C=1（故时间导数系数为 1）；线性散热率 gamma=1；
// 扩散率 alpha=0.01；关光时 h(t)=0（无热源）。
constexpr double kThermalAlpha = 0.01;
constexpr double kThermalGamma = 1.0;
constexpr double kOffMax = 2.0;          // 关光间歇搜索上界（无量纲时间）
constexpr double kOffStep = 0.01;        // 关光间歇步长
constexpr int kOffBins = 201;            // k=0..200 -> b=0.00,0.01,...,2.00
constexpr double kTOnMin = 0.01;
constexpr double kTOnMax = 1.0;

using Complex = std::complex<double>;

// ---------------------------------------------------------------------------
// 极小 JSON 解析器（只覆盖本求解器需要的子集）
// ---------------------------------------------------------------------------
struct JsonValue {
    enum Type { NUL, BOOL, NUM, STR, ARR, OBJ } type = NUL;
    bool boolean = false;
    double number = 0.0;
    std::string str;
    std::vector<JsonValue> arr;
    std::map<std::string, JsonValue> obj;
};

class JsonParser {
public:
    explicit JsonParser(const std::string& text) : s_(text) {}

    bool parse(JsonValue& out) {
        skipWs();
        if (!parseValue(out)) return false;
        skipWs();
        return pos_ >= s_.size();
    }

    const std::string& error() const { return err_; }

private:
    const std::string& s_;
    size_t pos_ = 0;
    std::string err_;

    void fail(const std::string& m) { if (err_.empty()) err_ = m; }

    void skipWs() {
        while (pos_ < s_.size()) {
            char c = s_[pos_];
            if (c == ' ' || c == '\t' || c == '\n' || c == '\r') ++pos_;
            else break;
        }
    }

    char peek() const { return pos_ < s_.size() ? s_[pos_] : '\0'; }

    bool consume(char c) {
        skipWs();
        if (peek() != c) { fail(std::string("expected '") + c + "'"); return false; }
        ++pos_;
        return true;
    }

    bool parseValue(JsonValue& v) {
        skipWs();
        if (pos_ >= s_.size()) { fail("unexpected end"); return false; }
        char c = s_[pos_];
        if (c == '{') return parseObject(v);
        if (c == '[') return parseArray(v);
        if (c == '"') { v.type = JsonValue::STR; return parseString(v.str); }
        if (c == 't' || c == 'f') return parseBool(v);
        if (c == 'n') return parseNull(v);
        return parseNumber(v);
    }

    bool parseObject(JsonValue& v) {
        v.type = JsonValue::OBJ;
        ++pos_;  // {
        skipWs();
        if (peek() == '}') { ++pos_; return true; }
        while (true) {
            skipWs();
            if (peek() != '"') { fail("object key must be string"); return false; }
            std::string key;
            if (!parseString(key)) return false;
            if (!consume(':')) return false;
            JsonValue val;
            if (!parseValue(val)) return false;
            v.obj.emplace(std::move(key), std::move(val));
            skipWs();
            char c = peek();
            if (c == ',') { ++pos_; continue; }
            if (c == '}') { ++pos_; return true; }
            fail("expected ',' or '}'"); return false;
        }
    }

    bool parseArray(JsonValue& v) {
        v.type = JsonValue::ARR;
        ++pos_;  // [
        skipWs();
        if (peek() == ']') { ++pos_; return true; }
        while (true) {
            JsonValue val;
            if (!parseValue(val)) return false;
            v.arr.push_back(std::move(val));
            skipWs();
            char c = peek();
            if (c == ',') { ++pos_; continue; }
            if (c == ']') { ++pos_; return true; }
            fail("expected ',' or ']'"); return false;
        }
    }

    bool parseString(std::string& out) {
        ++pos_;  // opening quote
        while (pos_ < s_.size()) {
            char c = s_[pos_++];
            if (c == '"') return true;
            if (c == '\\') {
                if (pos_ >= s_.size()) { fail("bad escape"); return false; }
                char e = s_[pos_++];
                switch (e) {
                    case '"': out.push_back('"'); break;
                    case '\\': out.push_back('\\'); break;
                    case '/': out.push_back('/'); break;
                    case 'b': out.push_back('\b'); break;
                    case 'f': out.push_back('\f'); break;
                    case 'n': out.push_back('\n'); break;
                    case 'r': out.push_back('\r'); break;
                    case 't': out.push_back('\t'); break;
                    case 'u': {
                        if (pos_ + 4 > s_.size()) { fail("bad \\u"); return false; }
                        unsigned code = 0;
                        for (int i = 0; i < 4; ++i) {
                            char h = s_[pos_++];
                            code <<= 4;
                            if (h >= '0' && h <= '9') code |= unsigned(h - '0');
                            else if (h >= 'a' && h <= 'f') code |= unsigned(h - 'a' + 10);
                            else if (h >= 'A' && h <= 'F') code |= unsigned(h - 'A' + 10);
                            else { fail("bad hex in \\u"); return false; }
                        }
                        if (code < 0x80) out.push_back(char(code));
                        else {  // 仅需基本 BMP 的简单 UTF-8 编码
                            if (code < 0x800) {
                                out.push_back(char(0xC0 | (code >> 6)));
                                out.push_back(char(0x80 | (code & 0x3F)));
                            } else {
                                out.push_back(char(0xE0 | (code >> 12)));
                                out.push_back(char(0x80 | ((code >> 6) & 0x3F)));
                                out.push_back(char(0x80 | (code & 0x3F)));
                            }
                        }
                        break;
                    }
                    default: fail("bad escape char"); return false;
                }
            } else {
                out.push_back(c);
            }
        }
        fail("unterminated string");
        return false;
    }

    bool parseBool(JsonValue& v) {
        if (s_.compare(pos_, 4, "true") == 0) { v.type = JsonValue::BOOL; v.boolean = true; pos_ += 4; return true; }
        if (s_.compare(pos_, 5, "false") == 0) { v.type = JsonValue::BOOL; v.boolean = false; pos_ += 5; return true; }
        fail("bad literal"); return false;
    }

    bool parseNull(JsonValue& v) {
        if (s_.compare(pos_, 4, "null") == 0) { v.type = JsonValue::NUL; pos_ += 4; return true; }
        fail("bad literal"); return false;
    }

    bool parseNumber(JsonValue& v) {
        size_t start = pos_;
        if (peek() == '-' || peek() == '+') ++pos_;
        bool anyDigit = false;
        while (pos_ < s_.size()) {
            char c = s_[pos_];
            if ((c >= '0' && c <= '9') || c == '.' || c == 'e' || c == 'E' || c == '+' || c == '-') {
                if (c >= '0' && c <= '9') anyDigit = true;
                ++pos_;
            } else break;
        }
        if (!anyDigit) { fail("bad number"); return false; }
        v.type = JsonValue::NUM;
        try {
            v.number = std::stod(s_.substr(start, pos_ - start));
        } catch (...) {
            fail("number out of range");
            return false;
        }
        return std::isfinite(v.number);
    }
};

std::string jsonEscape(const std::string& in) {
    std::string out;
    out.reserve(in.size() + 8);
    for (unsigned char c : in) {
        switch (c) {
            case '"': out += "\\\""; break;
            case '\\': out += "\\\\"; break;
            case '\b': out += "\\b"; break;
            case '\f': out += "\\f"; break;
            case '\n': out += "\\n"; break;
            case '\r': out += "\\r"; break;
            case '\t': out += "\\t"; break;
            default:
                if (c < 0x20) {
                    char buf[8];
                    std::snprintf(buf, sizeof(buf), "\\u%04x", c);
                    out += buf;
                } else out.push_back(char(c));
        }
    }
    return out;
}

// ---------------------------------------------------------------------------
// 请求 / 结果
// ---------------------------------------------------------------------------
struct Request {
    double r1 = 0.24;
    double r2 = 0.22;
    int gear = 0;
    int samples = 2048;
};

struct Peak {
    int index = 0;          // 0..63
    double shift = 0.0;     // j/64，以周期为单位的横移分数 s = δ/d
    double transmission = 0.0;
};

struct Result {
    bool ok = true;
    std::string errorCode;
    std::string errorMessage;

    Request req;
    std::vector<double> shifts;
    std::vector<double> curve;
    std::vector<Peak> peaks;
    double maxTransmission = 0.0;

    double solveMs = 0.0;
    long long peakRssKb = 0;        // getrusage RUSAGE_SELF ru_maxrss（可能含启动 fork 窗口）
    long long vmHwmKb = 0;          // /proc/self/status VmHWM（求解器镜像自身峰值 RSS）

    double powerAfterGrating1 = 0.0;  // P1，归一化
    double powerAtGrating2 = 0.0;     // P_arr
    double powerDrift = 0.0;          // 相对漂移
};

// ---------------------------------------------------------------------------
// 脉冲积热任务请求 / 结果
// ---------------------------------------------------------------------------
struct ThermalRequest {
    // 沿用原光学试算参数
    double r1 = 0.24;
    double r2 = 0.31;
    int gear = 0;
    int samples = 2048;
    // 新增填写项
    int shiftJ = 32;          // 横移格 j∈[0,63]，s=j/64（32 = 横移半周期）
    double tOn = 0.1;         // 开光时长 a∈[0.01,1]
    double tempLimit = 0.105; // 温升上限 L（>0）
};

struct ScanPoint {
    int k = 0;                // 关光档序号 0..200
    double off = 0.0;         // 关光间歇 b = k*0.01
    double peak = 0.0;        // 长期周期稳态开光末全片峰值温升 M(b)
    int hotspotIndex = 0;     // 峰值所在网格点 i（u=i/N）
    double hotspotU = 0.0;
};

struct Hotspot {
    int index = 0;
    double u = 0.0;
    double theta = 0.0;
};

struct ThermalResult {
    bool ok = true;
    std::string errorCode;
    std::string errorMessage;

    ThermalRequest req;

    // 光学功率守卫
    double powerAfterGrating1 = 0.0;
    double powerAtGrating2 = 0.0;
    double powerDrift = 0.0;
    double absorbedPower = 0.0;   // (1/N)Σ q_i：第二片遮光带吸收的总功率
    double transmittedPower = 0.0;// (1/N)Σ |E|² g2_shift：开口透射功率
    double sourcePeak = 0.0;       // max q_i

    std::vector<ScanPoint> scan;   // 201 个关光档的 M(b) 与热点
    std::vector<double> opticalCurve;  // 同一光路 64 横移点透射曲线（沿用原页面）
    std::vector<Peak> opticalPeaks;
    double opticalMaxT = 0.0;

    // 推荐结论
    std::string status;            // "OK" 或 "NO_QUALIFYING_OFF"
    int recIndex = -1;             // 最短合格档 k*（无合格档为 -1）
    double recOff = 0.0;           // b*
    double recPeak = 0.0;          // M(b*)
    double fieldOff = 0.0;         // field 数组对应的关光时长（b* 或 2.0）
    std::vector<Hotspot> hotspots; // 推荐工况下全部并列热点（容差内）
    std::string reason;            // 无合格档/漂移时的中文原因说明

    // 绘图数组（N 点）：q(u) 热源分布 与 开光末 θ(u) 温度分布
    std::vector<double> sourceQ;
    std::vector<double> field;

    double solveMs = 0.0;
    long long peakRssKb = 0;
    long long vmHwmKb = 0;
};

bool isPowerOfTwoInt(int x) { return x > 0 && (x & (x - 1)) == 0; }

bool validateRequest(const Request& r, std::string& err) {
    if (!std::isfinite(r.r1) || r.r1 < 0.1 || r.r1 > 0.9) {
        err = "前片开口比 r1 必须在 0.1～0.9 之间"; return false;
    }
    if (!std::isfinite(r.r2) || r.r2 < 0.1 || r.r2 > 0.9) {
        err = "后片开口比 r2 必须在 0.1～0.9 之间"; return false;
    }
    if (r.gear < 0 || r.gear > 128) {
        err = "间距档 k 必须是 0～128 的整数（每档为完整自成像距离的 1/128）"; return false;
    }
    if (r.samples < 64 || r.samples > 65536 || !isPowerOfTwoInt(r.samples)) {
        err = "采样数 N 必须是 64～65536 之间的 2 的幂"; return false;
    }
    return true;
}

bool requestFromValue(const JsonValue& root, Request& req, std::string& err) {
    if (root.type != JsonValue::OBJ) {
        err = "请求体不是合法 JSON 对象";
        return false;
    }
    auto getNum = [&](const char* key, double& out, bool required) -> bool {
        auto it = root.obj.find(key);
        if (it == root.obj.end()) {
            if (required) { err = std::string("缺少字段 ") + key; return false; }
            return true;
        }
        if (it->second.type != JsonValue::NUM) { err = std::string("字段 ") + key + " 必须是数字"; return false; }
        out = it->second.number;
        return true;
    };
    if (!getNum("r1", req.r1, true)) return false;
    if (!getNum("r2", req.r2, true)) return false;
    double gearD = 0, nD = 0;
    if (!getNum("gear", gearD, true)) return false;
    if (!getNum("samples", nD, true)) return false;
    if (std::floor(gearD) != gearD) { err = "间距档 gear 必须是整数"; return false; }
    if (std::floor(nD) != nD) { err = "采样数 samples 必须是整数"; return false; }
    req.gear = static_cast<int>(gearD);
    req.samples = static_cast<int>(nD);
    return validateRequest(req, err);
}

bool requestFromJson(const std::string& text, Request& req, std::string& err) {
    JsonValue root;
    JsonParser parser(text);
    if (!parser.parse(root) || root.type != JsonValue::OBJ) {
        err = "请求体不是合法 JSON 对象：" + parser.error();
        return false;
    }
    return requestFromValue(root, req, err);
}

bool validateThermalRequest(const ThermalRequest& t, std::string& err) {
    Request opt{t.r1, t.r2, t.gear, t.samples};
    if (!validateRequest(opt, err)) return false;
    if (t.shiftJ < 0 || t.shiftJ >= kShiftCount) {
        err = "横移格 shift_j 必须是 0～63 的整数（横移分数 s=j/64）"; return false;
    }
    if (!std::isfinite(t.tOn) || t.tOn < kTOnMin || t.tOn > kTOnMax) {
        err = "开光时长 t_on 必须在 0.01～1 之间"; return false;
    }
    if (!std::isfinite(t.tempLimit) || t.tempLimit <= 0.0 || t.tempLimit > 1000.0) {
        err = "温升上限 temp_limit 必须是 0～1000 之间的有限正数"; return false;
    }
    return true;
}

bool thermalRequestFromValue(const JsonValue& root, ThermalRequest& t, std::string& err) {
    if (root.type != JsonValue::OBJ) { err = "请求体不是合法 JSON 对象"; return false; }
    Request opt;
    if (!requestFromValue(root, opt, err)) return false;  // 复用 r1/r2/gear/samples 校验
    t.r1 = opt.r1; t.r2 = opt.r2; t.gear = opt.gear; t.samples = opt.samples;

    auto getNum = [&](const char* key, double& out, double dflt) -> bool {
        auto it = root.obj.find(key);
        if (it == root.obj.end()) { out = dflt; return true; }
        if (it->second.type != JsonValue::NUM) { err = std::string("字段 ") + key + " 必须是数字"; return false; }
        out = it->second.number;
        return true;
    };
    double jD = static_cast<double>(t.shiftJ);
    auto itJ = root.obj.find("shift_j");
    if (itJ == root.obj.end()) itJ = root.obj.find("shift");  // 兼容别名
    if (itJ != root.obj.end()) {
        if (itJ->second.type != JsonValue::NUM) { err = "横移格 shift_j 必须是数字"; return false; }
        jD = itJ->second.number;
    }
    if (std::floor(jD) != jD) { err = "横移格 shift_j 必须是整数"; return false; }
    t.shiftJ = static_cast<int>(jD);
    if (!getNum("t_on", t.tOn, 0.1)) return false;
    if (!getNum("temp_limit", t.tempLimit, 0.105)) return false;
    return validateThermalRequest(t, err);
}

bool payloadLooksThermal(const JsonValue& root) {
    if (root.type != JsonValue::OBJ) return false;
    auto it = root.obj.find("task");
    if (it != root.obj.end() && it->second.type == JsonValue::STR && it->second.str == "thermal")
        return true;
    return root.obj.count("shift_j") != 0 || root.obj.count("t_on") != 0 ||
           root.obj.count("temp_limit") != 0;
}

// ---------------------------------------------------------------------------
// 迭代 radix-2 FFT（原地；invert=false 为正指数约定，true 为逆变换并除以 N）
// ---------------------------------------------------------------------------
void fftRadix2(std::vector<Complex>& a, bool invert) {
    const int n = static_cast<int>(a.size());
    for (int i = 1, j = 0; i < n; ++i) {
        int bit = n >> 1;
        while (j & bit) { j ^= bit; bit >>= 1; }
        j ^= bit;
        if (i < j) std::swap(a[i], a[j]);
    }
    for (int len = 2; len <= n; len <<= 1) {
        const double ang = 2.0 * PI / static_cast<double>(len) * (invert ? -1.0 : 1.0);
        const Complex wlen(std::cos(ang), std::sin(ang));
        for (int i = 0; i < n; i += len) {
            Complex w(1.0, 0.0);
            for (int j = 0; j < len / 2; ++j) {
                Complex u = a[i + j];
                Complex v = a[i + j + len / 2] * w;
                a[i + j] = u + v;
                a[i + j + len / 2] = u - v;
                w *= wlen;
            }
        }
    }
    if (invert) {
        const double invN = 1.0 / static_cast<double>(n);
        for (Complex& x : a) x *= invN;
    }
}

long long peakRssKb() {
    struct rusage ru;
    if (getrusage(RUSAGE_SELF, &ru) == 0) return static_cast<long long>(ru.ru_maxrss);
    return -1;
}

// 读取 /proc/self/status 的 VmHWM（exec 之后本求解器地址空间的峰值 RSS，
// 不受启动器 fork 瞬间继承父进程页表的高水位影响；Linux 专属）。
long long vmHwmKb() {
    FILE* f = std::fopen("/proc/self/status", "r");
    if (!f) return -1;
    char line[256];
    long long value = -1;
    while (std::fgets(line, static_cast<int>(sizeof(line)), f)) {
        if (std::strncmp(line, "VmHWM:", 6) == 0) {
            if (std::sscanf(line + 6, "%lld", &value) == 1) break;
        }
    }
    std::fclose(f);
    return value;
}

double relativePowerDrift(double p1, double parr) {
    double denom = std::max(std::abs(p1), 1e-300);
    return std::abs(parr - p1) / denom;
}

// ---------------------------------------------------------------------------
// 核心求解
// ---------------------------------------------------------------------------
struct OpticalField {
    std::vector<unsigned char> g1;
    std::vector<unsigned char> g2;
    std::vector<double> e2;       // |E_z|^2，后片平面逐网格点光强
    double p1 = 0.0;              // 前片出射功率（单周期平均）
    double parr = 0.0;            // 到达后片平面的功率（Parseval）
    double drift = 0.0;           // 相对功率漂移
};

// 建两片二进制光栅 -> 前片 FFT -> Talbot 相位 -> IFFT -> 后片平面 |E|²。
// 光学曲线与热学热源共用这一条光路，保证“同一光路”。
OpticalField computeOpticalField(const Request& req) {
    OpticalField f;
    const int N = req.samples;
    f.g1.assign(N, 0);
    f.g2.assign(N, 0);
    std::vector<Complex> buf(N);

    double p1 = 0.0;
    for (int i = 0; i < N; ++i) {
        const double x = static_cast<double>(i) / static_cast<double>(N);
        f.g1[i] = (x < req.r1) ? 1 : 0;
        f.g2[i] = (x < req.r2) ? 1 : 0;
        buf[i] = Complex(static_cast<double>(f.g1[i]), 0.0);
        p1 += f.g1[i];
    }
    f.p1 = p1 / static_cast<double>(N);

    fftRadix2(buf, false);

    for (int m = 0; m < N; ++m) {
        // FFT 桶 m 对应的有符号谐波阶数（与正指数 FFT 约定配对；相位只含 m^2，
        // 符号方向不影响结果）
        int q = (m <= N / 2) ? m : (m - N);
        const double phaseArg = -2.0 * PI * static_cast<double>(req.gear)
                                * static_cast<double>(q * q) / 128.0;
        buf[m] *= Complex(std::cos(phaseArg), std::sin(phaseArg));
    }
    fftRadix2(buf, true);

    f.e2.resize(N);
    double parr = 0.0;
    for (int i = 0; i < N; ++i) {
        f.e2[i] = std::norm(buf[i]);
        parr += f.e2[i];
    }
    f.parr = parr / static_cast<double>(N);
    f.drift = relativePowerDrift(f.p1, f.parr);
    return f;
}

Result solveCore(const Request& req) {
    Result res;
    res.req = req;
    res.shifts.resize(kShiftCount);
    res.curve.assign(kShiftCount, 0.0);
    for (int j = 0; j < kShiftCount; ++j)
        res.shifts[j] = static_cast<double>(j) / static_cast<double>(kShiftCount);

    auto t0 = std::chrono::steady_clock::now();

    const int N = req.samples;
    const int S = kShiftCount;

    OpticalField of = computeOpticalField(req);
    const std::vector<double>& e2 = of.e2;
    const std::vector<unsigned char>& g2 = of.g2;

    const double drift = of.drift;
    res.powerAfterGrating1 = of.p1;
    res.powerAtGrating2 = of.parr;
    res.powerDrift = drift;

    if (!std::isfinite(drift) || drift > kDriftLimit) {
        res.ok = false;
        res.errorCode = "POWER_DRIFT";
        std::ostringstream os;
        os << "两片之间功率相对漂移 " << std::scientific << drift
           << " 超过阈值 " << kDriftLimit << "，求解结果不可信，已撤下曲线";
        res.errorMessage = os.str();
        auto t1 = std::chrono::steady_clock::now();
        res.solveMs = std::chrono::duration<double, std::milli>(t1 - t0).count();
        res.peakRssKb = peakRssKb();
        res.vmHwmKb = vmHwmKb();
        return res;
    }

    // 64 个横移位置：s_j = j/64 -> 整数循环移位 off_j = j*N/64
    double maxT = -1.0;
    for (int j = 0; j < S; ++j) {
        const int off = static_cast<int>(static_cast<long long>(j) * N / S);
        double power = 0.0;
        for (int i = 0; i < N; ++i) {
            int idx = i - off;
            if (idx < 0) idx += N;
            power += e2[i] * static_cast<double>(g2[idx]);
        }
        power /= static_cast<double>(N);
        res.curve[j] = power;
        if (power > maxT) maxT = power;
    }
    res.maxTransmission = maxT;

    // 所有全局最高点（数值并列容差内全部列出，按横移顺序）
    const double tol = kPeakTol * std::max(1.0, maxT);
    for (int j = 0; j < S; ++j) {
        if (res.curve[j] >= maxT - tol) {
            Peak pk;
            pk.index = j;
            pk.shift = res.shifts[j];
            pk.transmission = res.curve[j];
            res.peaks.push_back(pk);
        }
    }

    auto t1 = std::chrono::steady_clock::now();
    res.solveMs = std::chrono::duration<double, std::milli>(t1 - t0).count();
    res.peakRssKb = peakRssKb();
    res.vmHwmKb = vmHwmKb();
    return res;
}

// ---------------------------------------------------------------------------
// JSON 输出
// ---------------------------------------------------------------------------
std::string renderResult(const Result& r) {
    std::ostringstream os;
    os << std::setprecision(17);
    os << "{\n";
    os << "  \"ok\": " << (r.ok ? "true" : "false") << ",\n";
    os << "  \"params\": {\"r1\": " << r.req.r1 << ", \"r2\": " << r.req.r2
       << ", \"gear\": " << r.req.gear << ", \"samples\": " << r.req.samples
       << ", \"shifts\": " << kShiftCount << "},\n";
    os << "  \"model\": {\"z_over_zT\": " << (static_cast<double>(r.req.gear) / 128.0)
       << ", \"talbot_distance\": \"zT=2*d^2/lambda\", \"convention\": \"s=delta/d, grating2 left edge at u=s\"},\n";

    if (!r.ok) {
        os << "  \"error\": {\"code\": \"" << jsonEscape(r.errorCode)
           << "\", \"message\": \"" << jsonEscape(r.errorMessage) << "\"},\n";
        os << "  \"power\": {\"incident_front\": 1.0, \"after_grating1\": "
           << r.powerAfterGrating1 << ", \"arrival_grating2\": " << r.powerAtGrating2
           << ", \"relative_drift\": " << r.powerDrift << ", \"drift_limit\": "
           << kDriftLimit << "},\n";
        os << "  \"timing\": {\"solve_ms\": " << r.solveMs << "},\n";
        os << "  \"process\": {\"peak_rss_kb\": " << r.peakRssKb
       << ", \"vm_hwm_kb\": " << r.vmHwmKb << "}\n";
        os << "}\n";
        return os.str();
    }

    os << "  \"shift_fractions\": [";
    for (int j = 0; j < kShiftCount; ++j) {
        if (j) os << ", ";
        os << r.shifts[j];
    }
    os << "],\n  \"curve\": [";
    for (int j = 0; j < kShiftCount; ++j) {
        if (j) os << ", ";
        os << r.curve[j];
    }
    os << "],\n";
    os << "  \"peaks\": [";
    for (size_t p = 0; p < r.peaks.size(); ++p) {
        if (p) os << ", ";
        const Peak& pk = r.peaks[p];
        os << "{\"index\": " << pk.index << ", \"shift_fraction\": " << pk.shift
           << ", \"transmission\": " << pk.transmission << "}";
    }
    os << "],\n";
    os << "  \"max_transmission\": " << r.maxTransmission << ",\n";
    os << "  \"n_peaks\": " << r.peaks.size() << ",\n";
    os << "  \"power\": {\"incident_front\": 1.0, \"after_grating1\": "
       << r.powerAfterGrating1 << ", \"arrival_grating2\": " << r.powerAtGrating2
       << ", \"relative_drift\": " << r.powerDrift << ", \"drift_limit\": "
       << kDriftLimit << "},\n";
    os << "  \"timing\": {\"solve_ms\": " << r.solveMs << "},\n";
    os << "  \"process\": {\"peak_rss_kb\": " << r.peakRssKb
       << ", \"vm_hwm_kb\": " << r.vmHwmKb << "}\n";
    os << "}\n";
    return os.str();
}

std::string renderErrorJson(const std::string& code, const std::string& message) {
    std::ostringstream os;
    os << "{\n  \"ok\": false,\n  \"error\": {\"code\": \"" << jsonEscape(code)
       << "\", \"message\": \"" << jsonEscape(message) << "\"}\n}\n";
    return os.str();
}

// ---------------------------------------------------------------------------
// 热学：解析参考（仅矩形热源的周期稳态开光末峰温，供 --selftest 独立对照）
//
// 对连续矩形热源 q(u)=1_{[0,w)}(u)，其傅里叶系数（基 e^{+i2π m u}）为
//   q_0=w；q_m = e^{-iπ m w} sin(π m w)/(π m)（m≠0）。
// 周期稳态开光末模态系数（见 solveThermalCore 的同一推导）为
//   Θ_m = q_m / λ_m · (1-e^{-λ_m a}) / (1-e^{-λ_m(a+b)}),
//   λ_m = gamma + alpha (2π m)^2。
// 由于所有模态乘子为正实数且端态核为正、关于弧心对称递减，矩形源的全片
// 峰温恰在弧心 u=w/2；在该点配对求和后全部为实数：
//   M_exact = w f_0 + 2 Σ_{m≥1} sin(π m w)/(π m) · f_m,
//   f_m = (1/λ_m)(1-e^{-λ_m a})/(1-e^{-λ_m(a+b)})。
// ---------------------------------------------------------------------------
double thermalRectCenterPeak(double w, double a, double b, int modes) {
    auto factor = [&](int m) {
        const double lm = kThermalGamma +
                          kThermalAlpha * (2.0 * PI * static_cast<double>(m)) *
                          (2.0 * PI * static_cast<double>(m));
        const double ea = std::exp(-lm * a);
        const double eab = std::exp(-lm * (a + b));
        return (1.0 / lm) * (1.0 - ea) / (1.0 - eab);
    };
    double total = w * factor(0);
    for (int m = 1; m <= modes; ++m) {
        total += 2.0 * std::sin(PI * static_cast<double>(m) * w) /
                 (PI * static_cast<double>(m)) * factor(m);
    }
    return total;
}

// 对给定关光时长 b，由热源 DFT 系数 qhat 做精确模态 PSS 映射 + 逆 FFT，
// 返回开光末 N 点温度场 θ_i（谱离散：二阶导数用傅里叶符号 -(2πq)^2）。
std::vector<double> thermalFieldAt(const std::vector<Complex>& qhat, int N,
                                   double a, double b) {
    std::vector<Complex> w = qhat;
    for (int m = 0; m < N; ++m) {
        const int q = (m <= N / 2) ? m : (m - N);
        const double lm = kThermalGamma +
                          kThermalAlpha * (2.0 * PI * static_cast<double>(q)) *
                          (2.0 * PI * static_cast<double>(q));
        const double ea = std::exp(-lm * a);
        const double eab = std::exp(-lm * (a + b));
        const double f = (1.0 / lm) * (1.0 - ea) / (1.0 - eab);
        w[m] *= Complex(f, 0.0);
    }
    fftRadix2(w, true);
    std::vector<double> theta(N);
    for (int i = 0; i < N; ++i) theta[i] = w[i].real();
    return theta;
}

ThermalResult solveThermalCore(const ThermalRequest& tr) {
    ThermalResult res;
    res.req = tr;
    res.scan.reserve(kOffBins);

    auto t0 = std::chrono::steady_clock::now();

    const int N = tr.samples;
    const Request opt{tr.r1, tr.r2, tr.gear, tr.samples};
    OpticalField of = computeOpticalField(opt);

    res.powerAfterGrating1 = of.p1;
    res.powerAtGrating2 = of.parr;
    res.powerDrift = of.drift;

    if (!std::isfinite(of.drift) || of.drift > kDriftLimit) {
        res.ok = false;
        res.errorCode = "POWER_DRIFT";
        std::ostringstream os;
        os << "光路功率相对漂移 " << std::scientific << of.drift
           << " 超过阈值 " << kDriftLimit << "，光学场不可信，热学建议不予给出（已撤下旧建议）";
        res.errorMessage = os.str();
        auto t1 = std::chrono::steady_clock::now();
        res.solveMs = std::chrono::duration<double, std::milli>(t1 - t0).count();
        res.peakRssKb = peakRssKb();
        res.vmHwmKb = vmHwmKb();
        return res;
    }

    // 选定横移格 j：后片开口弧起点 s=j/64，整数循环移位 off=j*N/64（与透光曲线同约定）。
    const int off = static_cast<int>(static_cast<long long>(tr.shiftJ) * N / kShiftCount);

    // 遮光带吸收落在其上的全部光，开口不吸热：q_i = |E_z[i]|^2 * (1 - g2_shift[i])。
    res.sourceQ.assign(N, 0.0);
    double pAbs = 0.0, pTrans = 0.0, qMax = 0.0;
    for (int i = 0; i < N; ++i) {
        int idx = i - off;
        if (idx < 0) idx += N;
        const double g2s = static_cast<double>(of.g2[idx]);
        const double q = of.e2[i] * (1.0 - g2s);
        res.sourceQ[i] = q;
        pAbs += q;
        pTrans += of.e2[i] * g2s;
        qMax = std::max(qMax, q);
    }
    res.absorbedPower = pAbs / static_cast<double>(N);
    res.transmittedPower = pTrans / static_cast<double>(N);
    res.sourcePeak = qMax;

    // 同一光路的 64 横移透光曲线与全部峰（供页面沿用原曲线、点击选格）。
    res.opticalCurve.assign(kShiftCount, 0.0);
    res.opticalMaxT = -1.0;
    for (int j = 0; j < kShiftCount; ++j) {
        const int oj = static_cast<int>(static_cast<long long>(j) * N / kShiftCount);
        double power = 0.0;
        for (int i = 0; i < N; ++i) {
            int idx = i - oj;
            if (idx < 0) idx += N;
            power += of.e2[i] * static_cast<double>(of.g2[idx]);
        }
        power /= static_cast<double>(N);
        res.opticalCurve[j] = power;
        res.opticalMaxT = std::max(res.opticalMaxT, power);
    }
    const double optTol = kPeakTol * std::max(1.0, res.opticalMaxT);
    for (int j = 0; j < kShiftCount; ++j) {
        if (res.opticalCurve[j] >= res.opticalMaxT - optTol) {
            Peak pk;
            pk.index = j;
            pk.shift = static_cast<double>(j) / kShiftCount;
            pk.transmission = res.opticalCurve[j];
            res.opticalPeaks.push_back(pk);
        }
    }

    // 热源 DFT（正指数约定，未归一化），随后每个关光档只做模态乘子 + 逆 FFT。
    std::vector<Complex> qhat(N);
    for (int i = 0; i < N; ++i) qhat[i] = Complex(res.sourceQ[i], 0.0);
    fftRadix2(qhat, false);

    std::vector<Complex> work(N);
    for (int k = 0; k < kOffBins; ++k) {
        const double b = static_cast<double>(k) * kOffStep;  // 0.00..2.00
        std::copy(qhat.begin(), qhat.end(), work.begin());
        for (int m = 0; m < N; ++m) {
            const int q = (m <= N / 2) ? m : (m - N);
            const double lm = kThermalGamma +
                              kThermalAlpha * (2.0 * PI * static_cast<double>(q)) *
                              (2.0 * PI * static_cast<double>(q));
            const double ea = std::exp(-lm * tr.tOn);
            const double eab = std::exp(-lm * (tr.tOn + b));
            const double f = (1.0 / lm) * (1.0 - ea) / (1.0 - eab);
            work[m] *= Complex(f, 0.0);
        }
        fftRadix2(work, true);  // 逆变换并除以 N -> θ_i（开光末 PSS）

        double best = -std::numeric_limits<double>::infinity();
        int bi = 0;
        for (int i = 0; i < N; ++i) {
            const double v = work[i].real();
            if (v > best) { best = v; bi = i; }
        }
        ScanPoint sp;
        sp.k = k;
        sp.off = b;
        sp.peak = best;
        sp.hotspotIndex = bi;
        sp.hotspotU = static_cast<double>(bi) / static_cast<double>(N);
        res.scan.push_back(sp);

        // 按档序找第一个满足峰值 ≤ 上限的最短关光间歇；同时留存该档温度场。
        if (res.recIndex < 0 && best <= tr.tempLimit) {
            res.recIndex = k;
            res.recOff = b;
            res.recPeak = best;
            res.fieldOff = b;
            res.field.assign(N, 0.0);
            for (int i = 0; i < N; ++i) res.field[i] = work[i].real();
        }
    }

    if (res.recIndex >= 0) {
        res.status = "OK";
        // 推荐工况下全部并列热点（相对容差，按网格顺序）。
        const double tol = 1e-10 * std::max(1.0, res.recPeak);
        for (int i = 0; i < N; ++i) {
            if (res.field[i] >= res.recPeak - tol) {
                Hotspot h;
                h.index = i;
                h.u = static_cast<double>(i) / static_cast<double>(N);
                h.theta = res.field[i];
                res.hotspots.push_back(h);
            }
        }
        std::ostringstream rs;
        rs << "长期周期稳态、开光末全片峰值温升 M=" << res.recPeak
           << " ≤ 上限 L=" << tr.tempLimit << "（余量 " << (tr.tempLimit - res.recPeak)
           << "）；按 0～2.00、步长 0.01 扫描，最短合格关光间歇为 b*=" << res.recOff
           << "（第 " << res.recIndex << " 档），热点 u≈" << res.scan[res.recIndex].hotspotU
           << "（网格 i=" << res.scan[res.recIndex].hotspotIndex << "）。";
        res.reason = rs.str();
    } else {
        res.status = "NO_QUALIFYING_OFF";
        // 无合格档时展示最长关光 b=2.00 对应的温度场（循环结束时 work 即该档）。
        res.fieldOff = kOffMax;
        res.field.assign(N, 0.0);
        for (int i = 0; i < N; ++i) res.field[i] = work[i].real();
        std::ostringstream rs;
        rs << "规定区间 0～2.00（步长 0.01，共 " << kOffBins
           << " 档）内没有不超限的关光间歇：即使取最长关光 b=2.00，开光末全片峰值温升仍为 "
           << res.scan.back().peak << "，高于温升上限 " << tr.tempLimit
           << "（超出 " << (res.scan.back().peak - tr.tempLimit)
           << "）。原因是遮光带吸收功率偏大/开光时间偏长，而散热（速率 1）与扩散（α=0.01）"
              "在最长间歇内不足以把周期稳态峰压到上限以下。请提高温升上限、缩短开光时长、"
              "调整横移格或开口比以减少落在遮光带上的光；旧的关光建议已撤下。";
        res.reason = rs.str();
    }

    auto t1 = std::chrono::steady_clock::now();
    res.solveMs = std::chrono::duration<double, std::milli>(t1 - t0).count();
    res.peakRssKb = peakRssKb();
    res.vmHwmKb = vmHwmKb();
    return res;
}

std::string renderThermalResult(const ThermalResult& r) {
    std::ostringstream os;
    os << std::setprecision(17);
    os << "{\n";
    os << "  \"ok\": " << (r.ok ? "true" : "false") << ",\n  \"task\": \"thermal\",\n";
    os << "  \"params\": {\"r1\": " << r.req.r1 << ", \"r2\": " << r.req.r2
       << ", \"gear\": " << r.req.gear << ", \"samples\": " << r.req.samples
       << ", \"shift_j\": " << r.req.shiftJ
       << ", \"shift_fraction\": " << (static_cast<double>(r.req.shiftJ) / kShiftCount)
       << ", \"t_on\": " << r.req.tOn << ", \"temp_limit\": " << r.req.tempLimit << "},\n";
    os << "  \"thermal_model\": {\"equation\": \"dtheta/dt = 0.01*d2theta/du2 - theta + q(u)*h(t)\", "
          "\"alpha\": " << kThermalAlpha << ", \"heat_capacity\": 1.0, \"loss_rate\": "
       << kThermalGamma << ", \"boundary\": \"periodic\", \"off_range\": [0.0, 2.0], "
          "\"off_step\": " << kOffStep << ", \"off_bins\": " << kOffBins
       << ", \"steady_state\": \"long-time periodic\", \"metric\": \"max_u theta(u, end-of-on)\"},\n";

    if (!r.ok) {
        os << "  \"error\": {\"code\": \"" << jsonEscape(r.errorCode)
           << "\", \"message\": \"" << jsonEscape(r.errorMessage) << "\"},\n";
        os << "  \"power\": {\"incident_front\": 1.0, \"after_grating1\": "
           << r.powerAfterGrating1 << ", \"arrival_grating2\": " << r.powerAtGrating2
           << ", \"relative_drift\": " << r.powerDrift << ", \"drift_limit\": "
           << kDriftLimit << "},\n";
        os << "  \"timing\": {\"solve_ms\": " << r.solveMs << "},\n";
        os << "  \"process\": {\"peak_rss_kb\": " << r.peakRssKb
           << ", \"vm_hwm_kb\": " << r.vmHwmKb << "}\n";
        os << "}\n";
        return os.str();
    }

    os << "  \"power\": {\"incident_front\": 1.0, \"after_grating1\": "
       << r.powerAfterGrating1 << ", \"arrival_grating2\": " << r.powerAtGrating2
       << ", \"relative_drift\": " << r.powerDrift << ", \"drift_limit\": "
       << kDriftLimit << ", \"absorbed_by_coating\": " << r.absorbedPower
       << ", \"transmitted_openings\": " << r.transmittedPower << "},\n";
    os << "  \"source\": {\"kind\": \"q_i = |E_z_i|^2 * (1 - g2_shift_i)\", \"peak\": "
       << r.sourcePeak << "},\n";

    os << "  \"optical_curve\": [";
    for (int j = 0; j < kShiftCount; ++j) {
        if (j) os << ", ";
        os << r.opticalCurve[j];
    }
    os << "],\n  \"optical_peaks\": [";
    for (size_t p = 0; p < r.opticalPeaks.size(); ++p) {
        if (p) os << ", ";
        const Peak& pk = r.opticalPeaks[p];
        os << "{\"index\": " << pk.index << ", \"shift_fraction\": " << pk.shift
           << ", \"transmission\": " << pk.transmission << "}";
    }
    os << "],\n  \"optical_max_transmission\": " << r.opticalMaxT << ",\n";

    os << "  \"scan\": [\n";
    for (size_t k = 0; k < r.scan.size(); ++k) {
        const ScanPoint& sp = r.scan[k];
        os << "    {\"k\": " << sp.k << ", \"off\": " << sp.off
           << ", \"peak\": " << sp.peak << ", \"hotspot_index\": " << sp.hotspotIndex
           << ", \"hotspot_u\": " << sp.hotspotU << "}" << (k + 1 == r.scan.size() ? "\n" : ",\n");
    }
    os << "  ],\n";

    os << "  \"recommendation\": {\"status\": \"" << r.status << "\"";
    if (r.recIndex >= 0) {
        os << ", \"off_index\": " << r.recIndex << ", \"off\": " << r.recOff
           << ", \"peak\": " << r.recPeak << ", \"limit\": " << r.req.tempLimit
           << ", \"margin\": " << (r.req.tempLimit - r.recPeak)
           << ", \"field_off\": " << r.fieldOff
           << ", \"hotspot_index\": " << r.scan[r.recIndex].hotspotIndex
           << ", \"hotspot_u\": " << r.scan[r.recIndex].hotspotU
           << ", \"hotspots\": [";
        for (size_t h = 0; h < r.hotspots.size(); ++h) {
            if (h) os << ", ";
            os << "{\"index\": " << r.hotspots[h].index << ", \"u\": " << r.hotspots[h].u
               << ", \"theta\": " << r.hotspots[h].theta << "}";
        }
        os << "]";
    } else {
        os << ", \"off_index\": -1, \"off\": null, \"peak\": null, \"limit\": "
           << r.req.tempLimit << ", \"field_off\": " << r.fieldOff
           << ", \"max_off_peak\": " << r.scan.back().peak;
    }
    os << "},\n";
    os << "  \"reason\": \"" << jsonEscape(r.reason) << "\",\n";

    os << "  \"source_q\": [";
    for (size_t i = 0; i < r.sourceQ.size(); ++i) {
        if (i) os << ", ";
        os << r.sourceQ[i];
    }
    os << "],\n  \"field_theta\": [";
    for (size_t i = 0; i < r.field.size(); ++i) {
        if (i) os << ", ";
        os << r.field[i];
    }
    os << "],\n";
    os << "  \"timing\": {\"solve_ms\": " << r.solveMs << "},\n";
    os << "  \"process\": {\"peak_rss_kb\": " << r.peakRssKb
       << ", \"vm_hwm_kb\": " << r.vmHwmKb << "}\n";
    os << "}\n";
    return os.str();
}

// ---------------------------------------------------------------------------
// 解析曲线参考（仅用于内置自检的零距 / 半距样例）：周期圆弧重叠长度
// ---------------------------------------------------------------------------
double arcOverlap(double startA, double lenA, double startB, double lenB) {
    auto pieces = [](double st, double ln) {
        st = std::fmod(st, 1.0);
        if (st < 0) st += 1.0;
        double end = st + ln;
        std::vector<std::pair<double, double>> out;
        if (end <= 1.0 + 1e-15) {
            out.emplace_back(st, end);
        } else {
            out.emplace_back(st, 1.0);
            out.emplace_back(0.0, end - 1.0);
        }
        return out;
    };
    double total = 0.0;
    for (auto [alo, ahi] : pieces(startA, lenA))
        for (auto [blo, bhi] : pieces(startB, lenB))
            total += std::max(0.0, std::min(ahi, bhi) - std::max(alo, blo));
    return total;
}

double analyticZeroOrHalf(double r1, double r2, int gear, double s) {
    double a0 = (gear == 64) ? 0.5 : 0.0;
    return arcOverlap(a0, r1, s, r2);
}

// ---------------------------------------------------------------------------
// 内置自检（--selftest）
// ---------------------------------------------------------------------------
int runSelfTest() {
    int checks = 0;
    int failures = 0;
    auto check = [&](bool cond, const std::string& name) {
        ++checks;
        if (cond) {
            std::cout << "  [PASS] " << name << "\n";
        } else {
            ++failures;
            std::cerr << "  [FAIL] " << name << "\n";
        }
    };

    std::cout << "== C++ solver built-in selftest ==\n";

    // 1) FFT 往返与 Parseval
    for (int N : {64, 128, 1024, 65536}) {
        std::vector<Complex> x(N), y(N);
        uint64_t seed = 0x123456789abcdef0ULL ^ static_cast<uint64_t>(N);
        auto lcg = [&]() {
            seed = seed * 6364136223846793005ULL + 1442695040888963407ULL;
            return static_cast<double>((seed >> 33) & 0xffffff) / 16777215.0;
        };
        double sumSq = 0;
        for (int i = 0; i < N; ++i) {
            double v = lcg();
            x[i] = Complex(v, 0.37 * lcg());
            y[i] = x[i];
            sumSq += std::norm(x[i]);
        }
        fftRadix2(y, false);
        double fftEnergy = 0;
        for (const Complex& c : y) fftEnergy += std::norm(c);
        fftRadix2(y, true);
        double maxErr = 0;
        for (int i = 0; i < N; ++i) maxErr = std::max(maxErr, std::abs(y[i] - x[i]));
        check(maxErr < 1e-9, "FFT roundtrip N=" + std::to_string(N) +
                               " maxErr=" + std::to_string(maxErr));
        check(std::abs(fftEnergy / N - sumSq) / std::max(1.0, sumSq) < 1e-10,
              "Parseval N=" + std::to_string(N));
    }

    // 2) 解析重叠公式的已知值
    check(std::abs(analyticZeroOrHalf(0.24, 0.22, 0, 0.0) - 0.22) < 1e-12,
          "analytic A T(0)=min(r1,r2)=0.22");
    check(std::abs(analyticZeroOrHalf(0.24, 0.22, 0, 1.0 / 64.0) - 0.22) < 1e-12,
          "analytic A T(1/64) plateau=0.22");
    check(std::abs(analyticZeroOrHalf(0.24, 0.22, 0, 2.0 / 64.0) - 0.20875) < 1e-12,
          "analytic A T(2/64)=0.20875");
    check(std::abs(analyticZeroOrHalf(0.24, 0.22, 64, 0.5) - 0.22) < 1e-12,
          "analytic B T(0.5)=0.22");
    check(std::abs(analyticZeroOrHalf(0.24, 0.22, 64, 33.0 / 64.0) - 0.22) < 1e-12,
          "analytic B T(33/64) plateau=0.22");
    check(std::abs(analyticZeroOrHalf(0.24, 0.22, 64, 34.0 / 64.0) - 0.20875) < 1e-12,
          "analytic B T(34/64)=0.20875");

    // 3) 漂移守卫逻辑（入参为功率绝对值，漂移按 |P_arr-P1|/P1 计算）
    check(relativePowerDrift(0.25, 0.25 * (1.0 + 5e-10)) < kDriftLimit,
          "drift guard accepts relative 5e-10");
    check(relativePowerDrift(0.25, 0.25 * (1.0 + 5e-9)) > kDriftLimit,
          "drift guard rejects relative 5e-9");

    // 4) 参数校验
    Request bad;
    std::string err;
    bad = Request{0.24, 0.22, 0, 64};
    check(validateRequest(bad, err), "valid baseline request");
    bad.r1 = 1.5; check(!validateRequest(bad, err), "reject r1>0.9");
    bad = Request{0.24, 0.22, 0, 64}; bad.r2 = 0.05;
    check(!validateRequest(bad, err), "reject r2<0.1");
    bad = Request{0.24, 0.22, 129, 64};
    check(!validateRequest(bad, err), "reject gear=129");
    bad = Request{0.24, 0.22, 0, 100};
    check(!validateRequest(bad, err), "reject N=100 (not power of two)");
    bad = Request{0.24, 0.22, 0, 32};
    check(!validateRequest(bad, err), "reject N=32 (<64)");
    bad = Request{0.24, 0.22, 0, 131072};
    check(!validateRequest(bad, err), "reject N=131072 (>65536)");

    // 5) 端到端样例 A：N=64，零距，峰位 j={0,1}，最大 15/64（点采样量化）
    {
        Request req{0.24, 0.22, 0, 64};
        Result r = solveCore(req);
        check(r.ok, "sample A solve ok (drift=" + std::to_string(r.powerDrift) + ")");
        check(r.powerDrift < kDriftLimit, "sample A drift < 1e-9");
        std::string pk;
        for (const auto& p : r.peaks) { pk += std::to_string(p.index) + ","; }
        check(r.peaks.size() == 2 && r.peaks[0].index == 0 && r.peaks[1].index == 1,
              "sample A peaks == {0,1} (got " + pk + ")");
        check(std::abs(r.maxTransmission - 15.0 / 64.0) < 1e-9,
              "sample A max == 15/64 quantized (got " + std::to_string(r.maxTransmission) + ")");
    }

    // 6) 端到端样例 B：N=64，半距，峰位 j={32,33}
    {
        Request req{0.24, 0.22, 64, 64};
        Result r = solveCore(req);
        check(r.ok, "sample B solve ok (drift=" + std::to_string(r.powerDrift) + ")");
        check(r.powerDrift < kDriftLimit, "sample B drift < 1e-9");
        std::string pk;
        for (const auto& p : r.peaks) { pk += std::to_string(p.index) + ","; }
        check(r.peaks.size() == 2 && r.peaks[0].index == 32 && r.peaks[1].index == 33,
              "sample B peaks == {32,33} (got " + pk + ")");
        check(std::abs(r.maxTransmission - 15.0 / 64.0) < 1e-9,
              "sample B max == 15/64 quantized (got " + std::to_string(r.maxTransmission) + ")");
    }

    // 7) 端到端样例 C：0.25/0.25，四分之一距，N=65536，峰位 j={0,32}，Tmax≈1/8
    {
        Request req{0.25, 0.25, 32, 65536};
        Result r = solveCore(req);
        check(r.ok, "sample C solve ok (drift=" + std::to_string(r.powerDrift) + ")");
        check(r.powerDrift < kDriftLimit, "sample C drift < 1e-9");
        std::string pk;
        for (const auto& p : r.peaks) { pk += std::to_string(p.index) + ","; }
        check(r.peaks.size() == 2 && r.peaks[0].index == 0 && r.peaks[1].index == 32,
              "sample C peaks == {0,32} (got " + pk + ")");
        check(std::abs(r.maxTransmission - 0.125) < 1e-8,
              "sample C max == 1/8 (got " + std::to_string(r.maxTransmission) + ")");
        std::cout << "  [INFO] sample C solve_ms=" << r.solveMs
                  << " rusage_maxrss_kb=" << r.peakRssKb
                  << " vmhwm_kb=" << r.vmHwmKb << "\n";
    }

    // 8) 热学解析收敛：题面解析例 r1=0.24, r2=0.31，零距 k=0，横移半周期 j=32，
    //    开光/关光各 0.1。此时 q(u)=矩形 [0,0.24)（前片光全部落在后片遮光带上）。
    //    判据：N=128 峰温误差 < N=64 峰温误差（实测约 1.7e-3 vs 7.0e-3）。
    {
        const double ref = thermalRectCenterPeak(0.24, 0.1, 0.1, 40000);
        ThermalRequest t64;
        t64.r1 = 0.24; t64.r2 = 0.31; t64.gear = 0; t64.samples = 64;
        t64.shiftJ = 32; t64.tOn = 0.1; t64.tempLimit = 0.105;
        ThermalResult r64 = solveThermalCore(t64);
        check(r64.ok, "thermal T24 N=64 solve ok (drift=" + std::to_string(r64.powerDrift) + ")");
        check(r64.scan.size() == static_cast<size_t>(kOffBins), "thermal scan has 201 bins");
        check(r64.powerDrift < kDriftLimit, "thermal T24 drift < 1e-9");
        const double p64 = r64.scan[10].peak;  // k=10 -> b=0.10
        const double e64 = std::abs(p64 - ref);

        ThermalRequest t128 = t64; t128.samples = 128;
        ThermalResult r128 = solveThermalCore(t128);
        check(r128.ok, "thermal T24 N=128 solve ok");
        const double p128 = r128.scan[10].peak;
        const double e128 = std::abs(p128 - ref);
        std::cout << "  [INFO] thermal analytic ref M(b=0.1)=" << ref
                  << "  N64 peak=" << p64 << " err=" << e64
                  << "  N128 peak=" << p128 << " err=" << e128 << "\n";
        check(e128 < e64, "thermal peak error N128 < N64 (e128=" +
                               std::to_string(e128) + " e64=" + std::to_string(e64) + ")");
        check(e128 < 0.004 && e64 > 0.004, "thermal errors in expected convergence range");
        check(r128.scan[10].hotspotU > 0.10 && r128.scan[10].hotspotU < 0.14,
              "thermal N128 hotspot near rectangle center u=0.12 (got u=" +
                  std::to_string(r128.scan[10].hotspotU) + ")");
        // 热源功率：矩形宽 0.24（网格量化），吸收功率应≈0.24，透射≈0
        check(std::abs(r128.absorbedPower - 0.24) < 0.006,
              "thermal absorbed power ~= r1=0.24 (got " + std::to_string(r128.absorbedPower) + ")");
        check(r128.transmittedPower < 1e-12, "thermal half-shift path transmits ~0");
    }

    // 9) 题面复现条款：同一光路 N=65536、开光 0.1，上限 0.105 / 0.10。
    //    0.105 -> 最短档 k=158 (b=1.58)；0.10 -> 2.00 仍约 0.10065 > 0.10，无合格档。
    {
        ThermalRequest tr;
        tr.r1 = 0.24; tr.r2 = 0.31; tr.gear = 0; tr.samples = 65536;
        tr.shiftJ = 32; tr.tOn = 0.1; tr.tempLimit = 0.105;
        ThermalResult r = solveThermalCore(tr);
        check(r.ok, "thermal N65536 L=0.105 solve ok");
        check(r.status == "OK" && r.recIndex == 158,
              "thermal L=0.105 -> shortest off k=158 b=1.58 (got status=" + r.status +
                  " k=" + std::to_string(r.recIndex) + ")");
        check(r.recPeak <= 0.105 && std::abs(r.recPeak - 0.10497585) < 2e-5,
              "thermal b=1.58 peak ~= 0.104976 and <= limit (got " +
                  std::to_string(r.recPeak) + ")");
        check(r.scan[200].peak > 0.1005 && r.scan[200].peak < 0.1008,
              "thermal M(b=2.00) ~= 0.10065 (got " + std::to_string(r.scan[200].peak) + ")");
        bool mono = true;
        for (int k = 1; k < kOffBins; ++k)
            if (r.scan[k].peak > r.scan[k - 1].peak + 1e-12) mono = false;
        check(mono, "thermal scan M(b) non-increasing in off-time");
        std::cout << "  [INFO] thermal N65536 L=0.105: b*=" << r.recOff
                  << " M*=" << r.recPeak << " hotspot u=" << r.scan[r.recIndex].hotspotU
                  << " solve_ms=" << r.solveMs << " vmhwm_kb=" << r.vmHwmKb
                  << " rusage_kb=" << r.peakRssKb << "\n";

        // 同一扫描结果下 L=0.10 的选档逻辑：201 档无一合格（核心用独立请求再走一遍）
        ThermalRequest tr2 = tr;
        tr2.tempLimit = 0.10;
        ThermalResult r2 = solveThermalCore(tr2);
        check(r2.ok && r2.status == "NO_QUALIFYING_OFF" && r2.recIndex < 0,
              "thermal L=0.10 -> NO_QUALIFYING_OFF (got " + r2.status + ")");
        check(r2.scan.back().peak > 0.10, "thermal L=0.10 reason: M(2)>0.10");

        // 确定性：同参数两次独立求解，扫描峰值与温度场逐位一致
        ThermalResult r3 = solveThermalCore(tr);
        bool bitSame = (r3.scan.size() == r.scan.size() && r3.field.size() == r.field.size());
        if (bitSame) {
            for (size_t k = 0; k < r.scan.size(); ++k)
                if (r3.scan[k].peak != r.scan[k].peak) bitSame = false;
            for (size_t i = 0; i < r.field.size(); ++i)
                if (r3.field[i] != r.field[i]) bitSame = false;
        }
        check(bitSame, "thermal N65536 repeated solve bitwise identical");
        check(r.vmHwmKb > 0 && r.vmHwmKb <= 32 * 1024,
              "thermal N65536 VmHWM <= 32 MiB (got " + std::to_string(r.vmHwmKb) + " KiB)");
    }

    // 10) 零吸收边界：r1=0.24 弧完全落在对齐的 r2=0.31 开口内且 j=0 -> q≡0，b=0 即合格
    {
        ThermalRequest z;
        z.r1 = 0.24; z.r2 = 0.31; z.gear = 0; z.samples = 128;
        z.shiftJ = 0; z.tOn = 0.1; z.tempLimit = 0.01;
        ThermalResult rz = solveThermalCore(z);
        check(rz.ok && rz.absorbedPower < 1e-12,
              "thermal aligned nested openings absorb ~0 (got Pabs=" +
                  std::to_string(rz.absorbedPower) + ")");
        check(rz.status == "OK" && rz.recIndex == 0 && rz.recPeak < 1e-12,
              "thermal zero source -> shortest off b=0 with zero peak");
    }

    // 11) 热学参数校验
    {
        std::string err;
        ThermalRequest bad;
        check(validateThermalRequest(bad, err), "valid thermal defaults");
        bad = ThermalRequest{0.24, 0.31, 0, 128, 32, 0.005, 0.1};
        check(!validateThermalRequest(bad, err), "reject t_on=0.005 (<0.01)");
        bad = ThermalRequest{0.24, 0.31, 0, 128, 32, 1.5, 0.1};
        check(!validateThermalRequest(bad, err), "reject t_on=1.5 (>1)");
        bad = ThermalRequest{0.24, 0.31, 0, 128, 64, 0.1, 0.1};
        check(!validateThermalRequest(bad, err), "reject shift_j=64");
        bad = ThermalRequest{0.24, 0.31, 0, 128, -1, 0.1, 0.1};
        check(!validateThermalRequest(bad, err), "reject shift_j=-1");
        bad = ThermalRequest{0.24, 0.31, 0, 128, 32, 0.1, 0.0};
        check(!validateThermalRequest(bad, err), "reject temp_limit=0");
        bad = ThermalRequest{0.24, 0.31, 0, 100, 32, 0.1, 0.1};
        check(!validateThermalRequest(bad, err), "reject thermal N=100");
    }

    // 12) 热学错误响应契约：POWER_DRIFT 渲染必须 ok=false 且不含 scan/recommendation
    {
        ThermalResult bad;
        bad.ok = false;
        bad.errorCode = "POWER_DRIFT";
        bad.errorMessage = "合成漂移超限";
        const std::string j = renderThermalResult(bad);
        check(j.find("\"ok\": false") != std::string::npos &&
              j.find("\"code\": \"POWER_DRIFT\"") != std::string::npos,
              "thermal POWER_DRIFT JSON carries ok=false + code");
        check(j.find("\"scan\"") == std::string::npos &&
              j.find("recommendation") == std::string::npos,
              "thermal error JSON omits scan/recommendation (advice withdrawn)");
    }

    std::cout << "== selftest: " << checks - failures << "/" << checks
              << " checks passed ==\n";
    return failures == 0 ? 0 : 1;
}

}  // namespace dg

int main(int argc, char** argv) {
    using namespace dg;
    if (argc >= 2 && (std::strcmp(argv[1], "--selftest") == 0)) {
        return runSelfTest();
    }
    if (argc >= 2 && (std::strcmp(argv[1], "--help") == 0 || std::strcmp(argv[1], "-h") == 0)) {
        std::cout << "double-grating solver (optical + pulsed-heating)\n"
                     "  (no args)          read one JSON request from stdin, write JSON result\n"
                     "    optical request: {r1,r2,gear,samples}\n"
                     "    thermal request: {\"task\":\"thermal\",r1,r2,gear,samples,\n"
                     "                      shift_j(0..63),t_on(0.01..1),temp_limit}\n"
                     "  --selftest         run built-in optical + thermal numerical checks\n"
                     "  --help             this message\n";
        return 0;
    }

    std::string input((std::istreambuf_iterator<char>(std::cin)),
                      std::istreambuf_iterator<char>());

    JsonValue root;
    JsonParser parser(input);
    std::string err;
    if (!parser.parse(root) || root.type != JsonValue::OBJ) {
        std::cout << renderErrorJson("INVALID_REQUEST",
                                     "请求体不是合法 JSON 对象：" + parser.error());
        return 0;
    }

    if (payloadLooksThermal(root)) {
        ThermalRequest treq;
        if (!thermalRequestFromValue(root, treq, err)) {
            std::cout << renderErrorJson("INVALID_REQUEST", err);
            return 0;
        }
        ThermalResult tres = solveThermalCore(treq);
        std::cout << renderThermalResult(tres);
        return 0;  // 结构化错误也以 0 退出，由 JSON 的 ok 字段表达
    }

    Request req;
    if (!requestFromValue(root, req, err)) {
        std::cout << renderErrorJson("INVALID_REQUEST", err);
        return 0;
    }

    Result res = solveCore(req);
    std::cout << renderResult(res);
    return res.ok ? 0 : 0;  // 结构化错误也以 0 退出，由 JSON 的 ok 字段表达
}
