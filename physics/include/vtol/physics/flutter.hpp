// vtol/physics/flutter.hpp — флаттер и дивергенция половины несущей поверхности (решатель "flutter").
//
// Аэродинамика — нестационарная теория Теодорсена в полосах (strip theory), полосы — те же, что у VLM/loads.
// В полосе: b = c/2, упругая ось на a полухорд за серединой хорды (a = 2·xea − 1), h = −w (вниз), α = φ;
//   L = πρb²(ḧ + Uα̇ − baα̈) + 2πρUb·f·C(k)·[ḣ + Uα + b(½ − a)α̇],
//   M = πρb²[baḧ − Ub(½ − a)α̇ − b²(⅛ + a²)α̈] + 2πρUb²(a + ½)·f·C(k)·[ḣ + Uα + b(½ − a)α̇]
// (Bisplinghoff–Ashley–Halfman; Hodges & Pierce, гл. 5), C(k) = H₁⁽²⁾(k)/(H₁⁽²⁾(k) + iH₀⁽²⁾(k)), k = ωb/U.
// f — поправка наклона подъёмной силы полосы: 1 (2π, классика Goland) или cl_α полосы из VLM/2π (3D, концевые
// потери, влияние других поверхностей). Обобщённые силы: δW = L·δw + M·δφ (функции формы балки в середине полосы).
//
// p-k (Hassig 1971): в модальных координатах (N форм балки, Φᵀ·M·Φ = I, Φᵀ·K·Φ = Λ)
//   q̈ = −(Λ − Q_R)·q + (Q_I − g·Λ)/ω·q̇,   Q = Φᵀ·A(ω, U)·Φ = Q_R + i·Q_I,
// для каждой ветви ω итерируется до совпадения с |Im p|; g — конструкционное демпфирование (0 — в запас).
// Флаттер — первая скорость, где Re p ветви с ω > 0 переходит через 0 (уточнение бисекцией).
// Дивергенция — квазистатика (C = 1, ω = 0): K·u = q·A₀·u, q_div = 1/λ_max (λ — собственные числа K⁻¹·A₀).
// Не учитывается: сжимаемость (M < 0,3), рули и их балансировка, вихревой флаттер винтов (whirl), упругость
// фюзеляжа и хвостовой балки (корень заделан), стреловидность (полосы по нормали к оси).
#pragma once
#include <complex>
#include <string>
#include <vector>

#include "vtol/physics/beam.hpp"
#include "vtol/physics/eigen.hpp"

namespace vtol::physics {

// Функция Теодорсена C(k) = F + iG, k > 0 (k → 0: 1, k → ∞: ½).
cplx theodorsenC(double k);
// Функции Бесселя первого и второго рода порядков 0 и 1 (ряды при x ≤ 12, асимптотика Ганкеля дальше).
void besselJY01(double x, double& J0, double& J1, double& Y0, double& Y1);

struct AeroStrip {
    double s = 0, width = 0, chord = 0;
    double a = 0;               // упругая ось, полухорд за серединой хорды
    double f = 1;               // поправка наклона cl_α/2π
    std::size_t elem = 0;
    double T[3][6] = {};        // интерполяция (w, θ, φ) в середине полосы
};
// Полосы балки (из BeamHalf::strips); clAlphaFactor — по одной на полосу (пусто — все 1).
std::vector<AeroStrip> aeroStrips(const BeamHalf& b, const std::vector<double>& clAlphaFactor = {});

struct FlutterOptions {
    int nModes = 6;
    double rho = 1.225;             // кг/м³
    double vMin = 0, vMax = 0;      // TAS, м/с; vMin 0 — 2 % от vMax
    double vStep = 0;               // 0 — (vMax − vMin)/300
    double structuralDamping = 0;   // g
};

struct FlutterBranch {
    int mode = 0;                   // номер формы балки, с которой ветвь начиналась (с 0)
    std::vector<double> U, omega, zeta;   // ζ = −Re p/|p|: > 0 — устойчиво
};

struct FlutterResult {
    std::vector<BeamMode> modes;
    std::vector<FlutterBranch> branches;
    bool flutter = false;
    double Vf = 0, omegaF = 0, kF = 0;   // TAS, рад/с, k по средней полухорде
    int modeF = -1;
    bool divergence = false;
    double Vdiv = 0;                     // TAS
    double qDiv = 0;
    bool converged = true;               // все итерации p-k сошлись
    std::string note;
};

// p-k по формам балки + дивергенция. Модальные формы считаются здесь (beamModes).
FlutterResult flutterAnalysis(const BeamHalf& b, const std::vector<AeroStrip>& strips, const FlutterOptions& opt);

// Скорость дивергенции (TAS) при плотности rho; NaN — нет (λ_max ≤ 0).
double divergenceSpeed(const BeamHalf& b, const std::vector<AeroStrip>& strips, double rho, double* qDiv = nullptr);

void registerStructure(SolverRegistry& reg);   // решатели "structure" и "flutter" (structure.cpp)

}  // namespace vtol::physics
