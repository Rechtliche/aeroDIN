// Проверки для тестов physics: работают и в Release (assert там выключен).
// Каждая проверка печатает строку «что / наше / эталон / отклонение / допуск» — из них собирается
// таблица сверки для PR. Тест возвращает 1, если хоть одна проверка не прошла.
#pragma once
#include <cmath>
#include <cstdio>
#include <string>

namespace vtol::test {

inline int& failures() { static int f = 0; return f; }
inline int& checks() { static int c = 0; return c; }

inline void report(bool ok, const std::string& what, double ours, double ref, const std::string& dev,
                   const std::string& tol) {
    ++checks();
    if (!ok) ++failures();
    std::printf("%s | %-58s | %12.6g | %12.6g | %10s | %s\n", ok ? "OK  " : "FAIL", what.c_str(), ours, ref, dev.c_str(),
                tol.c_str());
}

// |ours − ref| ≤ tol
inline bool near(const std::string& what, double ours, double ref, double tol) {
    const bool ok = std::isfinite(ours) && std::abs(ours - ref) <= tol;
    char d[32], t[48];
    std::snprintf(d, sizeof d, "%+.4g", ours - ref);
    std::snprintf(t, sizeof t, "±%.4g", tol);
    report(ok, what, ours, ref, d, t);
    return ok;
}
// |ours − ref| ≤ rel·|ref|
inline bool rel(const std::string& what, double ours, double ref, double relTol) {
    const bool ok = std::isfinite(ours) && std::abs(ours - ref) <= relTol * std::abs(ref);
    char d[32], t[48];
    std::snprintf(d, sizeof d, "%+.2f%%", 100 * (ours - ref) / ref);
    std::snprintf(t, sizeof t, "±%.3g%%", 100 * relTol);
    report(ok, what, ours, ref, d, t);
    return ok;
}
// lo ≤ ours ≤ hi
inline bool within(const std::string& what, double ours, double lo, double hi) {
    const bool ok = std::isfinite(ours) && ours >= lo && ours <= hi;
    char t[64];
    std::snprintf(t, sizeof t, "[%.4g, %.4g]", lo, hi);
    report(ok, what, ours, 0.5 * (lo + hi), "", t);
    return ok;
}
inline bool truth(const std::string& what, bool cond) {
    report(cond, what, cond ? 1 : 0, 1, "", "true");
    return cond;
}
inline int finish(const char* name) {
    std::printf("%s: %d проверок, %d не прошли\n", name, checks(), failures());
    return failures() == 0 ? 0 : 1;
}

}  // namespace vtol::test

#define VT_SECTION(name) std::printf("\n## %s\n", name)
