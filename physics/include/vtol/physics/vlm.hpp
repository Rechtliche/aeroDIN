// vtol/physics/vlm.hpp — вихревая решётка (VLM) для крыла, V-оперения и тел + вязкая поправка по полосам.
//
// Метод (как в AVL, с добавлениями):
//   подковообразные вихри, присоединённый вихрь на 1/4 панели, контрольная точка на 3/4, следы вдоль +x;
//   кривизна профиля, установка, отклонение рулей и «виртуальная крутка» — поворотом нормали в правой части
//   (матрица влияния раскладывается один раз на геометрию, AVL делает так же);
//   силы — Жуковский на присоединённых вихрях с местной скоростью; индуктивное сопротивление — плоскость Треффца;
//   тела (фюзеляж, гондолы) — теория тонкого тела по местной поперечной скорости (вкл. скос от крыла), как BODY в AVL;
//   вязкая поправка (опция viscous): для каждой полосы местный α_эфф по Cl из VLM, Cl/Cd/Cm из вязких поляр
//   (polardb), разность Cl доводится итерациями виртуальной крутки (метод «α-коррекции») — даёт срыв, CLmax,
//   профильное сопротивление и момент;
//   неоднородный набегающий поток (струи винтов, вращение аппарата) — через функцию OnsetField.
#pragma once
#include <functional>
#include <optional>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "vtol/geometry.hpp"
#include "vtol/physics/airfoil2d.hpp"
#include "vtol/physics/util.hpp"
#include "vtol/results.hpp"

namespace vtol::physics {

struct VlmOptions {
    int nSpanWing = 30;      // панелей по размаху на половину крыла (как в AVL: 30)
    int nSpanOther = 16;     // на половину прочих поверхностей
    int nChord = 8;          // панелей по хорде (1 = метод Вайсингера / несущая линия)
    bool hingeBreak = true;  // узлы точно на оси каждого руля (по хорде) и на его краях (по размаху)
    bool bodies = true;      // тела по теории тонкого тела
    double coreFraction = 0.05; // радиус ядра вихрей в долях хорды (только влияние на другие, не состыкованные поверхности и тела)
    // углы поворотных узлов тел: controlName → град, "rotor:<id>" → наклон ротора (для tiltWithRotor)
    std::map<std::string, double> jointDeg;
    std::optional<double> groundZ;  // плоскость земли z (оси геометрии) — метод зеркальных вихрей
    // Нормаль панели (граничное условие):
    //  Surface   — нормаль к трёхмерной средней поверхности M(s, ξ) = le(s) + c(s)·(ξ·e1 + z_c(ξ)·e3),
    //              ∂M/∂s × ∂M/∂ξ в контрольной точке (кривизна, установка, сужение, стреловидность);
    //  SweptAxis — поворот на угол кривизны/установки вокруг скошенной присоединённой ноги (как EC×EB в amake.f AVL);
    //  SpanYZ    — поворот вокруг проекции размаха на плоскость y–z.
    enum class NormalModel { Surface, SweptAxis, SpanYZ };
    NormalModel normalModel = NormalModel::Surface;
};

// Узлы панелей по хорде (доли хорды 0…1), nChord панелей. Без осей рулей (или hingeBreak = false, nChord < 2) —
// косинусное разбиение 0.5(1 − cos πj/n). С осями h₁ < h₂ < … узел ставится точно на каждую ось:
// панели делятся между участками пропорционально их длине по косинусному параметру θ = arccos(1 − 2x)
// (не меньше одной на участок), внутри участка — косинусное сгущение к обоим концам (как geom::buildLattice).
// Осей больше, чем панелей, — разбиение без узлов на осях.
std::vector<double> vlmChordNodes(const std::vector<ControlSurface>& controls, int nChord, bool hingeBreak);

// Параметр разбиения по размаху t ∈ [0, 1] для nSpan полос половины поверхности: s = L sin(πt/2) при корне на
// плоскости симметрии, иначе s = L(1 − cos πt)/2. Без рулей t = k/n; при hingeBreak — разрезы точно на краях
// рулей etaStart/etaEnd (η = s/L), полосы делятся между участками пропорционально Δt, внутри — равномерно по t.
std::vector<double> vlmSpanParams(const std::vector<ControlSurface>& controls, int nSpan, bool rootOnPlane, bool hingeBreak);

// Струя винта для набегающего потока.
struct Slipstream {
    Vec3 hub, axis;              // ось тяги (струя идёт в −axis)
    Vec3 wakeDir;                // направление сноса струи (единичный)
    double R = 0;
    double throughFlow = 0;      // скорость через диск V_a + v_i, м/с
    std::vector<double> rR, vi, vt;  // профиль индуктивных скоростей в диске
    int spin = 1;                // по контракту: +1 — вращение вокруг −axis
    Vec3 velocityAt(const Vec3& p) const;
};

// Местная скорость воздуха относительно аппарата: V∞ − Ω × (r − ref) + струи.
struct OnsetField {
    Vec3 vInf;                   // скорость воздуха относительно аппарата, оси геометрии
    Vec3 omegaGeom;              // угловая скорость в осях геометрии (−p, q, −r)
    Vec3 ref;
    std::vector<Slipstream> slips;
    Vec3 at(const Vec3& p) const;
};

struct VlmStrip {
    int surface = 0;
    std::string surfaceId;
    int side = 1;                // +1 правая половина, −1 левая (зеркало)
    std::vector<int> panels;     // от носка к задней кромке
    Vec3 qc;                     // точка 1/4 хорды в середине полосы
    Vec3 sHat;                   // направление присоединённого вихря (A→B)
    Vec3 n0;                     // нормаль без поворотов
    Vec3 sAxis;                  // ось доворота нормали (рули, виртуальная крутка); = sHat для SweptAxis
    double chord = 0, width = 0; // хорда, ширина полосы (|B−A|)
    double eta = 0;              // доля длины половины поверхности (0 — корень)
    double spanCoord = 0;        // координата вдоль половины поверхности, м
    double incidence = 0;        // рад
    Airfoil airfoil;
    double alpha0Thin = 0, cmThin = 0;
};

struct VlmPanel {
    Vec3 A, B, C, mid;           // концы присоединённого вихря, контрольная точка, середина вихря
    Vec3 corners[4];             // для визуализации: носок-внутр., носок-внешн., ЗК-внешн., ЗК-внутр.
    Vec3 nBase;                  // нормаль в матрице влияния (с кривизной и установкой)
    double baseAngle = 0;        // поворот n0 → nBase вокруг sHat (рад)
    double xc = 0;               // доля хорды центра панели
    double area = 0;
    double chordLocal = 0;
    int strip = 0;
};

struct BodyLine {
    std::string id;
    std::vector<Vec3> axis;      // точки оси
    std::vector<double> area;    // площадь сечения
    std::vector<double> wetPerimeter;
    double length = 0, maxDiameter = 0;
};

struct VlmControls {
    // отклонения по рулям: имя руля → (δ правой половины, δ левой половины), рад
    std::map<std::string, std::pair<double, double>> delta;
};

// Решение одной точки.
struct VlmSolution {
    std::vector<double> gamma;
    std::vector<Vec3> panelForce;          // сила на панели, Н
    std::vector<double> stripCl, stripCd, stripCm, stripRe, stripAlphaEff, stripClInv, stripQ;
    std::vector<double> virtualTwist;      // рад
    Wrench total;                          // все поверхности + тела (+ профильное сопротивление)
    std::map<std::string, Wrench> byComponent;
    double DiOverQ_trefftz = 0;            // индуктивное сопротивление в плоскости Треффца, D/q, м²
    double Di = 0;
    bool converged = true;
    int iterations = 0;
    double maxResidualCl = 0;              // невязка Cl полос до срыва (|α_эфф| ≤ 25°), в долях наибольшего q
    // полосы за срывом (струя на крыле в висении и переходе): решение там неединственно, поляра неточна (±0.2),
    // поэтому для них свой, мягкий критерий (0.2)
    int stalledStrips = 0;
    double maxResidualClStalled = 0;
    // полосы, не сошедшиеся к целевой невязке (до срыва 2e−3, за срывом 2e−2, в долях наибольшего q):
    // их нагрузка зависит от числа итераций, и силы поверхностей меняются скачком при малом изменении входа
    int unconvergedStrips = 0;
};

class VlmModel {
public:
    VlmModel(const Aircraft& ac, const VlmOptions& opt);
    // Решение. viscous = вязкая поправка полос; qRef — для обезразмеривания не нужен (размерные силы).
    VlmSolution solve(const OnsetField& on, const VlmControls& ctl, double rho, double mu, double soundSpeed,
                      bool viscous, int maxIter = 80) const;
    const std::vector<VlmPanel>& panels() const { return panels_; }
    const std::vector<VlmStrip>& strips() const { return strips_; }
    const std::vector<BodyLine>& bodies() const { return bodies_; }
    const std::vector<std::string>& surfaceIds() const { return surfIds_; }
    // Отклонения рулей из controlsDeg по соглашению контракта (sym/anti, + = ЗК вниз).
    VlmControls controlsFrom(const std::map<std::string, double>& controlsDeg) const;
    // Сетка поверхности с полями для GUI/VTK.
    FieldMesh surfaceField(const VlmSolution& s, const OnsetField& on, double rho) const;
    std::vector<Polyline> wakeLines(double length) const;
    // Профильное сопротивление тел (обтекание, Raymer), D/q, м².
    double bodyDragArea(double V, double rho, double mu) const;

private:
    Vec3 hsVelocity(const VlmPanel& p, const Vec3& x, bool sameSurface) const;
    std::vector<VlmPanel> panels_;
    std::vector<VlmStrip> strips_;
    std::vector<BodyLine> bodies_;
    std::vector<std::string> surfIds_;
    std::vector<char> joined_;  // [a·n + b] = 1: поверхности a и b состыкованы (общие начала свободных ног)
    std::vector<std::vector<ControlSurface>> controls_;
    LU lu_;
    std::vector<Vec3> wMid_;     // N×N: скорость в середине вихря i от подковы j (единичная Γ)
    std::vector<std::vector<Vec3>> wBody_;  // по станциям тел: скорость от подковы j
    double farLength_ = 100;
    double coreFrac_ = 0;
    bool hasGround_ = false;
    double groundZ_ = 0;
    std::size_t n_ = 0;
};

// Кэш моделей по геометрии (потокобезопасный).
std::shared_ptr<const VlmModel> vlmModelFor(const Aircraft& ac, const VlmOptions& opt);

// Направление набегающего потока по α, β (оси геометрии, x назад, z вверх).
Vec3 freestreamDir(double alphaRad, double betaRad);
Vec3 omegaToGeom(const Vec3& pqrBody);  // (p, q, r) → (−p, q, −r)

// Коэффициенты по размерным силам (как в AVL; Cl, Cn — в связанных осях AVL).
Coefficients coefficientsFrom(const Wrench& w, double alpha, double beta, double q, double S, double c, double b);

}  // namespace vtol::physics
