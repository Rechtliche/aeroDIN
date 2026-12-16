// vtol/physics/noise.hpp — шум винтов: тональный (нагрузка + толщина) и широкополосный.
//
// Тональный шум — уравнение Фокса Уильямса – Хоукингса в формулировке 1 Фарассата для компактных
// по хорде элементов лопасти (точечная сила и точечный объём на радиусе r_i), неподвижная среда,
// неподвижный наблюдатель. Гармоники частоты вращения считаются в частотной области точным интегралом
// по времени источника τ (замена t = τ + r(τ)/c0 снимает множитель 1/|1 − M_r|):
//
//   P_n = (1/4π) [ (inΩ/c0)·Ĝ1 + Ĝ2 − (nΩ)²·Ĝ3 ],   Ĝk = (1/T)∫ G_k(τ) e^{−inΩ(τ + r(τ)/c0)} dτ,
//   G1 = F·r̂ / r,  G2 = F·r̂ / r²  (сила на воздух),  G3 = ρ0·V / r  (объём элемента).
//
// Ближнее поле (член G2) и запаздывание учитываются точно; приближения: компактность по хорде (верно,
// пока хорда ≪ длины волны: первые гармоники), осесимметричная нагрузка (висение; при V > 5 м/с —
// предупреждение), невозмущённая среда. B одинаковых лопастей → гармоники n = mB с амплитудой B·P_n.
// Проверка — формулы Гутина (нагрузка) и компактного монополя (толщина) в дальнем поле.
//
// Широкополосный шум — эмпирическая модель Пегга (NASA TM-80200, 1979) по 1/3-октавам.
#pragma once
#include <complex>
#include <string>
#include <vector>

#include "vtol/geometry.hpp"
#include "vtol/results.hpp"
#include "vtol/solver.hpp"

namespace vtol::physics {

struct AcousticMedium {
    double rho = 1.225;   // кг/м³
    double c0 = 340.3;    // м/с
};

// Ротор как набор компактных элементов одной лопасти (лопасти одинаковы, сдвинуты на 2π/B).
struct RotorAcousticSource {
    std::string id;
    Vec3 hub;                  // центр диска, м (оси геометрии)
    Vec3 axis{0, 0, 1};        // направление тяги (единичный)
    int blades = 2;
    int spin = +1;             // как Rotor::spin: +1 — вращение вокруг −axis
    double omega = 0;          // рад/с
    double phase0 = 0;         // азимут первой лопасти при τ = 0, рад
    std::vector<double> r;     // радиусы элементов, м
    std::vector<double> thrust;   // тяга элемента на ВЕСЬ ротор, Н (сумма = T)
    std::vector<double> torque;   // момент элемента на весь ротор, Н·м (сумма = Q)
    std::vector<double> volume;   // объём элемента ОДНОЙ лопасти, м³
    double chordMean = 0;      // средняя хорда, м (для оценки компактности)
    double bladeArea = 0;      // площадь всех лопастей B·∫c dr, м²
    double radius = 0;         // R, м
};

// Гармоники m·B·Ω одного ротора в точке наблюдения: комплексные амплитуды p(t) = Σ 2·Re(P e^{i mBΩ t}).
struct ToneSpectrum {
    double f1 = 0;                                 // частота следования лопастей (BPF), Гц
    std::vector<std::complex<double>> p, pLoad, pThick;   // m = 1..H, Па
};

// Тональный шум ротора: nHarm гармоник BPF. nTau — точек по времени источника (0 — выбрать по nHarm).
ToneSpectrum rotorTones(const RotorAcousticSource& s, const Vec3& observer, int nHarm, const AcousticMedium& med,
                        int nTau = 0);

// Среднеквадратичное давление гармоники: √2·|P|.
double harmonicRms(std::complex<double> p);
// Уровень звукового давления, дБ отн. 20 мкПа.
double splFromRms(double prms);
// Энергетическая сумма уровней.
double sumDb(const std::vector<double>& levels);

// Эталон: Гутин (дальнее поле, вся нагрузка на эффективном радиусе Re). θ — от направления тяги.
// Возвращает p_rms гармоники m·B.
double gutinHarmonicRms(double T, double Q, double omega, int B, int m, double Re, double r, double theta,
                        const AcousticMedium& med);
// Эталон: компактный монополь толщины, весь объём лопастей Vtot на радиусе Re.
double compactThicknessHarmonicRms(double Vtot, double omega, int B, int m, double Re, double r, double theta,
                                   const AcousticMedium& med);

// А-коррекция по IEC 61672-1, дБ (0 на 1 кГц).
double aWeightingDb(double f);

// Широкополосный шум по Пеггу: уровни 1/3-октавных полос (центры 20 Гц … 20 кГц, только где модель
// определена: f/f_p от 1/32 до 64). θ1 — угол от направления, противоположного тяге (0 — ось винта).
struct BandSpectrum {
    std::vector<double> f, spl;   // Гц, дБ
    double fPeak = 0;             // Гц
    double CL = 0;                // средний коэффициент подъёмной силы лопасти 6CT/σ
};
BandSpectrum peggBroadband(double thrust, double tipSpeed, double bladeArea, double diskRadius, double r,
                           double theta1, const AcousticMedium& med, bool stallBranch = false);
// Поправка Пегга по среднему CL (дБ). CL > 0,48 вне проверенной области: stallBranch = false — продолжение
// 10 lg(CL/0,4), true — 0,8 + 80 lg(CL/0,48) (см. noise.cpp).
double peggClCorrectionDb(double CL, bool stallBranch = false);
// Частота максимума Пегга, Гц (метрическая форма).
double peggPeakFrequency(double thrust, double tipSpeed);

// Источник из геометрии ротора и результата BEMT (RotorResult: dT/dr, dQ/dr на весь ротор).
// Нагрузки нормируются на T и Q результата. Объём сечения 0,685·(t/c)·c²·dr (NACA 4 цифры).
RotorAcousticSource acousticSource(const Rotor& rotor, const RotorResult& rr, const Vec3& hub, const Vec3& axis,
                                   double omega);

// Решатель "noise" (шум винтов). Вход — рабочая точка, как у "bemt" (обороты или тяги роторов; если не
// заданы — балансировка). Выход — уровни в scalars, линии noise_directivity / noise_spectrum*,
// сетка noise_ground (OASPL_dB, dBA).
void registerNoise(SolverRegistry& reg);

}  // namespace vtol::physics
