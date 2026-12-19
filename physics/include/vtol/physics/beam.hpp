// vtol/physics/beam.hpp — балочная модель половины несущей поверхности (решатели "structure" и "flutter").
//
// Балка вдоль упругой оси половины (координата s от корня, как в loads), корень (s = 0) заделан.
// В узле три степени свободы: прогиб w по нормали поверхности eNormal, наклон θ = dw/ds (поворот вокруг
// eB = eSpan × eNormal) и закрутка φ «на кабрирование» (поворот вокруг eT = eNormal × eChord, знак как у
// кручения в loads). Изгиб — эрмитов кубический элемент Эйлера–Бернулли (EI), кручение — линейный (GJ);
// изгиб в плоскости хорд и растяжение в динамике не учитываются (для напряжений берутся из loads).
// Элемент — участок между краями полос VLM и границами силовых элементов (свойства на участке постоянны).
//
// Массы: каждая масса половины (LoadsHalf::masses — та же привязка, что у разгрузки в loads) — твёрдое тело в
// своей точке P: скорость v = ẇ·eN + (θ̇·eB + φ̇·eT) × r, угловая скорость Ω = θ̇·eB + φ̇·eT, r = P − ось(s);
// M += m·vᵢ·vⱼ + Ωᵢ·I·Ωⱼ, перенесённое в узлы функциями формы элемента в точке s массы (точно, без «ближайшего
// узла»). При SurfaceStructure::massFromMembers — ещё погонная масса элементов (квадратура Гаусса, 4 точки).
//
// Сечение (параллельная работа элементов): EI = Σ Eᵢ·Iᵢ (каждый вокруг своей оси), GJ = Σ GJᵢ;
//   Tube:     A = π(D² − d²)/4, I = π(D⁴ − d⁴)/64, J = 2I; τ = G·(D/2)·φ';
//   RectTube: I = (w·h³ − wᵢ·hᵢ³)/12, J по Бредту 4Aₘ²·t/sₘ (Aₘ, sₘ — по средней линии стенки);
//   Skin:     замкнутый контур профиля между xcFront и xcRear (стенки той же толщины на этих долях хорды,
//             если они внутри 0…1), J по Бредту, I = t·∮(z − z̄)²ds; τ = 2A·G·φ'/s;
//   Explicit: EI, EIchord, GJ, масса — как заданы, напряжения не считаются.
// Напряжения — по деформациям: κ = M/ΣEI, σᵢ = Eᵢ·κ·zᵢ; φ' = T/ΣGJ, τᵢ = (τ/φ')ᵢ·φ' (+ 2Vᵢ/Aᵢ от
// перерезывающей силы, Vᵢ = V·EIᵢ/ΣEI — грубо, в запас).
#pragma once
#include <map>
#include <string>
#include <vector>

#include "vtol/geometry.hpp"
#include "vtol/physics/loads.hpp"
#include "vtol/physics/util.hpp"
#include "vtol/results.hpp"

namespace vtol::physics {

// Свойства одного силового элемента в сечении с хордой chord.
struct MemberSection {
    std::string name;
    StructuralMember::Kind kind = StructuralMember::Kind::Tube;
    bool bending = true, torsion = true;
    double EI = 0, EIc = 0, GJ = 0;  // Н·м² (EI — изгиб из плоскости хорд, EIc — в плоскости)
    double mass = 0, Icg = 0;        // кг/м, кг·м (кручение вокруг своего центра)
    double xc = 0;                   // центр (ЦТ массы) по хорде, доля
    double E = 0, G = 0;
    double zMax = 0, xMax = 0;       // крайнее волокно от своей оси: по нормали и по хорде, м (0 — не считать σ)
    double area = 0;                 // площадь материала, м² (сдвиг от V)
    double tauPerTwistRate = 0;      // τ/φ', Па·м (0 — не считать τ)
    double allowBending = 0, allowShear = 0;
};
// Бросает std::runtime_error с понятным текстом при неверных данных (нет материала, размеры ≤ 0 …).
MemberSection memberSection(const StructuralMember& m, const std::vector<StructuralMaterial>& materials, double chord,
                            const Airfoil& airfoil);

// Сумма по элементам, действующим в сечении s (sStart ≤ s < sEnd; на конце половины — sStart < s ≤ sEnd).
struct SectionTotals {
    double EI = 0, EIc = 0, GJ = 0, mass = 0, Icg = 0, xcCg = 0;
    std::vector<MemberSection> members;
};

struct BeamOptions {
    double maxElementLength = 0;   // м; 0 — элементы = полосы VLM (+ границы силовых элементов)
};

struct BeamElement {
    double s0 = 0, s1 = 0, chord = 0;
    Vec3 eN, eC, eT, eB;          // оси участка
    SectionTotals sec;
};

struct BeamHalf {
    std::string key, surfaceId;
    int side = 1;
    double xea = 0.25;                // упругая ось, доля хорды
    std::vector<double> node;         // s узлов, node[0] = 0 (заделка)
    std::vector<BeamElement> el;
    std::vector<LoadStrip> strips;    // геометрия оси (из loads)
    Vec3 rootPoint;
    Matrix K, M;                      // по свободным DOF: узел i ≥ 1 → 3(i−1) + {0: w, 1: θ, 2: φ}
    Matrix Kfull;                     // с корнем (узел 0 → DOF 0..2) — для реакций
    std::size_t ndof() const { return 3 * (node.size() - 1); }
    double length() const { return node.empty() ? 0 : node.back(); }
    Vec3 axisAt(double s) const;      // точка упругой оси
    std::size_t elementAt(double s) const;
    double chordAt(double s) const;
    double massTotal = 0;             // кг, все массы половины в модели
};

// Упругая ось surface (доля хорды): SurfaceStructure::elasticAxisXc или центр изгибной жёсткости элементов у корня.
double elasticAxisFor(const LiftingSurface& surf, const std::vector<StructuralMaterial>& materials);

// Свойства сечения в точке s (chord — местная хорда).
SectionTotals sectionAt(const LiftingSurface& surf, const std::vector<StructuralMaterial>& materials, double s, double chord,
                        bool outboardSide = true);

// Балка половины по результату loads (полосы и массы). Полосы LoadsHalf должны быть посчитаны с той же
// упругой осью (опция loads elasticAxis = elasticAxisFor(...)).
BeamHalf buildBeam(const LoadsHalf& half, const LiftingSurface& surf, const std::vector<StructuralMaterial>& materials,
                   const BeamOptions& opt = {});

// Матрица 3×6 интерполяции (w, θ, φ) в точке s по DOF элемента (w₀, θ₀, φ₀, w₁, θ₁, φ₁).
void beamInterpolation(const BeamHalf& b, std::size_t e, double s, double T[3][6]);
// Глобальный индекс DOF элемента e (0…5) в свободных DOF; −1 — заделка.
int beamDof(std::size_t e, int local);

// Статика: K·u = Q по силам полос и сосредоточенным нагрузкам половины (как в loads). u — свободные DOF.
struct BeamStatic {
    std::vector<double> u;
    std::vector<double> w, theta, phi;   // по узлам (узел 0 = 0)
    double tipW = 0, tipPhiDeg = 0, maxAbsW = 0, maxAbsPhiDeg = 0;
    double rootBending = 0, rootTorsion = 0, rootShear = 0;   // реакции заделки (знаки как в loads)
};
BeamStatic beamStatic(const BeamHalf& b, const LoadsHalf& half);

struct BeamMode {
    double omega = 0, freqHz = 0;
    std::vector<double> q;               // свободные DOF, qᵀ·M·q = 1
    double torsionEnergyFraction = 0;    // доля энергии деформации кручения
    double tipW = 0, tipPhi = 0;         // в нормировке q
};
std::vector<BeamMode> beamModes(const BeamHalf& b, int nModes);

}  // namespace vtol::physics
