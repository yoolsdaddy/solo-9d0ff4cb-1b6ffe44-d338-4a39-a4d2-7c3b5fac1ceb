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
//   solver --selftest 运行内置解析/FFT/守卫/样例自检（ASan 友好）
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
constexpr int kShiftCount = 64;          // 页面固定的横移位置数
constexpr double kDriftLimit = 1e-9;     // 两片之间功率相对漂移阈值
constexpr double kPeakTol = 1e-11;       // 最高点评分并列容差（绝对透射率）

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

bool requestFromJson(const std::string& text, Request& req, std::string& err) {
    JsonValue root;
    JsonParser parser(text);
    if (!parser.parse(root) || root.type != JsonValue::OBJ) {
        err = "请求体不是合法 JSON 对象：" + parser.error();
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

    // 两片的周期二进制开口（网格点 x_i = i/N；零偏左缘在 x=0）
    std::vector<unsigned char> g1(N), g2(N);
    for (int i = 0; i < N; ++i) {
        const double x = static_cast<double>(i) / static_cast<double>(N);
        g1[i] = (x < req.r1) ? 1 : 0;
        g2[i] = (x < req.r2) ? 1 : 0;
    }

    // 前片透过场 -> FFT -> 近轴 Talbot 相位 -> IFFT，得到后片平面复场 E_z
    std::vector<Complex> buf(N);
    double p1 = 0.0;
    for (int i = 0; i < N; ++i) {
        buf[i] = Complex(static_cast<double>(g1[i]), 0.0);
        p1 += g1[i];
    }
    p1 /= static_cast<double>(N);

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

    // |E_z|^2 与到达后片平面的总功率
    std::vector<double> e2(N);
    double parr = 0.0;
    for (int i = 0; i < N; ++i) {
        e2[i] = std::norm(buf[i]);
        parr += e2[i];
    }
    parr /= static_cast<double>(N);

    const double drift = relativePowerDrift(p1, parr);
    res.powerAfterGrating1 = p1;
    res.powerAtGrating2 = parr;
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
        std::cout << "double-grating solver\n"
                     "  (no args)          read JSON request from stdin, write JSON result\n"
                     "  --selftest         run built-in numerical checks\n"
                     "  --help             this message\n";
        return 0;
    }

    std::string input((std::istreambuf_iterator<char>(std::cin)),
                      std::istreambuf_iterator<char>());

    Request req;
    std::string err;
    if (!requestFromJson(input, req, err)) {
        std::cout << renderErrorJson("INVALID_REQUEST", err);
        return 0;
    }

    Result res = solveCore(req);
    std::cout << renderResult(res);
    return res.ok ? 0 : 0;  // 结构化错误也以 0 退出，由 JSON 的 ok 字段表达
}
