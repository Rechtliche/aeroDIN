#include "vtol/geom/cpu_state.hpp"

#if defined(__x86_64__) || defined(_M_X64) || defined(__i386__) || defined(_M_IX86)
#define VTOL_GEOM_X86 1
#if defined(_MSC_VER)
#include <immintrin.h>
#include <intrin.h>
#else
#include <cpuid.h>
#endif
#endif

namespace vtol::geom {

#ifdef VTOL_GEOM_X86
namespace {

void cpuid(unsigned leaf, unsigned sub, unsigned r[4]) {
#if defined(_MSC_VER)
    int x[4];
    __cpuidex(x, int(leaf), int(sub));
    for (int i = 0; i < 4; ++i) r[i] = unsigned(x[i]);
#else
    __cpuid_count(leaf, sub, r[0], r[1], r[2], r[3]);
#endif
}

unsigned long long xgetbv(unsigned ecx) {
#if defined(_MSC_VER)
    return _xgetbv(ecx);
#else
    unsigned lo = 0, hi = 0;
    __asm__ volatile("xgetbv" : "=a"(lo), "=d"(hi) : "c"(ecx));
    return (static_cast<unsigned long long>(hi) << 32) | lo;
#endif
}

bool osSupportsAvx() {
    unsigned r[4];
    cpuid(1, 0, r);
    const bool osxsave = (r[2] & (1u << 27)) != 0, avx = (r[2] & (1u << 28)) != 0;
    if (!osxsave || !avx) return false;
    return (xgetbv(0) & 6) == 6;  // ОС сохраняет XMM и YMM
}

bool xinuseSupported() {
    if (!osSupportsAvx()) return false;
    unsigned r[4];
    cpuid(0, 0, r);
    if (r[0] < 0xD) return false;
    cpuid(0xD, 1, r);
    return (r[0] & (1u << 2)) != 0;  // XGETBV с ECX = 1
}

bool hasAvx() {
    static const bool avx = osSupportsAvx();
    return avx;
}

}  // namespace

void clearUpperVectorState() {
    if (!hasAvx()) return;
#if defined(_MSC_VER)
    _mm256_zeroupper();
#else
    __asm__ volatile("vzeroupper" ::: "memory");
#endif
}

bool canInspectVectorState() {
    static const bool ok = xinuseSupported();
    return ok;
}

bool upperVectorStateDirty() {
    if (!canInspectVectorState()) return false;
    return (xgetbv(1) & 4) != 0;  // XINUSE[2]: состояние AVX (старшие половины YMM) не начальное
}

bool dirtyUpperVectorStateForTest() {
    if (!hasAvx()) return false;
#if defined(_MSC_VER)
    // MSVC сам ставит vzeroupper при выходе из функции с 256-битными операциями, поэтому испачкать
    // состояние для вызывающего здесь нельзя (нужен отдельный .asm). Тест тогда пропускается.
    return false;
#else
    __asm__ volatile("vcmpps $15, %%ymm15, %%ymm15, %%ymm15" ::: "xmm15", "memory");  // TRUE_UQ: все единицы, AVX1
    return upperVectorStateDirty() || !canInspectVectorState();
#endif
}

#else
void clearUpperVectorState() {}
bool canInspectVectorState() { return false; }
bool upperVectorStateDirty() { return false; }
bool dirtyUpperVectorStateForTest() { return false; }
#endif

}  // namespace vtol::geom
