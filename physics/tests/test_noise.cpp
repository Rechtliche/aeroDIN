// test_noise.cpp — шум винтов (решатель "noise") против независимых эталонов.
//  1) Гутин (1936): тональный шум нагрузки в дальнем поле, вся нагрузка на радиусе Re.
//  2) Компактный монополь толщины (дальнее поле) — та же функция Бесселя, амплитуда ∝ (mBΩ)²·ρ·V.
//  3) Ближнее поле r = 2R: независимый расчёт во временной области (запаздывающее время по Ньютону,
//     производные по времени наблюдателя разностями, все B лопастей явно, разложение Фурье численно).
//  4) Законы: −6,02 дБ на удвоение расстояния, +3,01 дБ (энергетическая сумма двух одинаковых роторов),
//     +6,02 дБ (когерентная, синфазные), BPF = B·n/60, нули тонов на оси.
//  5) A-коррекция IEC 61672-1 (табличные значения стандарта).
//  6) Пегг: частота максимума и уровень полосы по формулам отчёта, посчитанные вручную.
//  7) tilt-tri ред. 7.4, висение по листу 17: распределённая нагрузка против Гутина с Re = 0,8R
//     (инженерная оценка, допуск 2 дБ), уровни печатаются для отчёта.
#include <cmath>
#include <complex>
#include <map>

#include "support/check.hpp"
#include "support/project_json.hpp"
#include "vtol/physics/noise.hpp"
#include "vtol/solver.hpp"
#include "vtol/types.hpp"

using namespace vtol;
using namespace vtol::physics;
namespace T = vtol::test;
using cd = std::complex<double>;

namespace {

class TestRegistry final : public SolverRegistry {
public:
    void add(const SolverInfo& info, SolverFactory f) override { items_[info.id] = {info, std::move(f)}; }
    void setAirfoilAnalyzer(std::shared_ptr<IAirfoilAnalyzer> a) override { af_ = std::move(a); }
    std::shared_ptr<IAirfoilAnalyzer> airfoilAnalyzer() const override { return af_; }
    std::vector<SolverInfo> list() const override {
        std::vector<SolverInfo> v;
        for (const auto& [k, it] : items_) v.push_back(it.first);
        return v;
    }
    std::unique_ptr<ISolver> create(const std::string& id) const override {
        auto it = items_.find(id);
        return it == items_.end() ? nullptr : it->second.second();
    }

private:
    std::map<std::string, std::pair<SolverInfo, SolverFactory>> items_;
    std::shared_ptr<IAirfoilAnalyzer> af_;
};

TestRegistry& registry() {
    static TestRegistry r;
    static bool init = false;
    if (!init) {
        physics::registerSolvers(r);
        physics::registerNoise(r);
        init = true;
    }
    return r;
}

PointResult run(const Aircraft& ac, const FlightCondition& fc, const std::map<std::string, std::string>& o) {
    auto s = registry().create("noise");
    if (!s) throw std::runtime_error("нет решателя noise");
    ProgressSink sink;
    return s->solvePoint(ac, fc, o, sink);
}

double scalar(const PointResult& p, const std::string& k) {
    auto it = p.scalars.find(k);
    return it == p.scalars.end() ? std::nan("") : it->second;
}

const AcousticMedium kMed{1.225, 340.3};
const double kR = 0.28, kRe = 0.8 * 0.28, kOmega = 600, kT = 55, kQ = 2.0, kV = 2e-6;

RotorAcousticSource pointSource(double T_, double Q_, double Vblade) {
    RotorAcousticSource s;
    s.id = "p";
    s.hub = {0, 0, 0};
    s.axis = {0, 0, 1};
    s.blades = 2;
    s.spin = 1;
    s.omega = kOmega;
    s.r = {kRe};
    s.thrust = {T_};
    s.torque = {Q_};
    s.volume = {Vblade};
    s.radius = kR;
    return s;
}

// Наблюдатель на расстоянии r под углом θ к оси тяги (в плоскости x–z).
Vec3 obs(double r, double thetaDeg) {
    const double t = deg2rad(thetaDeg);
    return {r * std::sin(t), 0, r * std::cos(t)};
}

double db(double prms) { return splFromRms(prms); }

// Независимый эталон во временной области для компактных элементов (все лопасти явно).
// p(t) = (1/4π){ (1/c0) d/dt[F_r/(r(1−M_r))] + F_r/(r²(1−M_r)) + d²/dt²[ρV/(r(1−M_r))] }_ret.
struct TdResult { cd load, thick; };
TdResult timeDomainHarmonic(const RotorAcousticSource& s, const Vec3& x, int n, int nObs) {
    const Vec3 a = s.axis;
    const Vec3 e1{1, 0, 0}, e2 = a.cross(e1);
    const int B = s.blades;
    const double Om = s.omega, c0 = kMed.c0;
    // вклад одного элемента одной лопасти в момент наблюдения t: возвращает (F_r/(r(1−Mr)), F_r/(r²(1−Mr)), ρV/(r(1−Mr)))
    auto bracket = [&](double t, int blade, std::size_t i, double out[3]) {
        const double r = s.r[i];
        const double psiB = s.phase0 + 2 * kPi * blade / B;
        // запаздывающее время: τ + |x − y(τ)|/c0 = t (Ньютон)
        double tau = t - x.norm() / c0;
        Vec3 y, v, d;
        for (int it = 0; it < 50; ++it) {
            const double psi = psiB - s.spin * Om * tau;
            y = s.hub + (e1 * std::cos(psi) + e2 * std::sin(psi)) * r;
            v = (e1 * (-std::sin(psi)) + e2 * std::cos(psi)) * (-s.spin * Om * r);
            d = x - y;
            const double R = d.norm();
            const double g = tau + R / c0 - t;
            const double dg = 1 - v.dot(d) / (R * c0);
            const double step = g / dg;
            tau -= step;
            if (std::abs(step) < 1e-15) break;
        }
        const double psi = psiB - s.spin * Om * tau;
        y = s.hub + (e1 * std::cos(psi) + e2 * std::sin(psi)) * r;
        const Vec3 vhat = (e1 * (-std::sin(psi)) + e2 * std::cos(psi)) * static_cast<double>(-s.spin);
        v = vhat * (Om * r);
        d = x - y;
        const double R = d.norm();
        const Vec3 rh = d / R;
        const double Mr = v.dot(rh) / c0;
        const Vec3 F = a * (-s.thrust[i] / B) + vhat * (s.torque[i] / (B * r));
        const double Fr = F.dot(rh);
        out[0] = Fr / (R * (1 - Mr));
        out[1] = Fr / (R * R * (1 - Mr));
        out[2] = kMed.rho * s.volume[i] / (R * (1 - Mr));
    };
    const double Tp = 2 * kPi / Om, h = Tp / 4000;
    auto total = [&](double t, double out[3]) {
        out[0] = out[1] = out[2] = 0;
        for (int bl = 0; bl < B; ++bl)
            for (std::size_t i = 0; i < s.r.size(); ++i) {
                double o[3];
                bracket(t, bl, i, o);
                for (int k = 0; k < 3; ++k) out[k] += o[k];
            }
    };
    cd PL{}, PT{};
    for (int j = 0; j < nObs; ++j) {
        const double t = Tp * j / nObs;
        double m2[3], m1[3], c[3], p1[3], p2[3];
        total(t - 2 * h, m2);
        total(t - h, m1);
        total(t, c);
        total(t + h, p1);
        total(t + 2 * h, p2);
        // производные 4-го порядка точности
        const double d1 = (-p2[0] + 8 * p1[0] - 8 * m1[0] + m2[0]) / (12 * h);
        const double d2 = (-p2[2] + 16 * p1[2] - 30 * c[2] + 16 * m1[2] - m2[2]) / (12 * h * h);
        const double pl = (d1 / c0 + c[1]) / (4 * kPi);
        const double pt = d2 / (4 * kPi);
        const cd e = std::polar(1.0, -n * Om * t);
        PL += pl * e;
        PT += pt * e;
    }
    return {PL / static_cast<double>(nObs), PT / static_cast<double>(nObs)};
}

Rotor prop22(const std::string& id, Vec3 hub, int spin) {
    Rotor r;
    r.id = id;
    r.diameter = 0.5613;
    r.blades = 2;
    r.pitchInch = 7.4;
    r.hub = hub;
    r.tiltPivot = hub;
    r.thrustAxisCruise = {0, 0, 1};
    r.tiltMinDeg = r.tiltMaxDeg = 0;
    r.spin = spin;
    return r;
}

void testGutin() {
    VT_SECTION("Гутин: нагрузка на Re, дальнее поле r = 1000R");
    const RotorAcousticSource s = pointSource(kT, kQ, 0);
    const double r = 1000 * kR;
    for (double th : {30.0, 60.0, 90.0, 120.0, 150.0}) {
        const ToneSpectrum ts = rotorTones(s, obs(r, th), 3, kMed);
        for (int m = 1; m <= 3; ++m) {
            const double ref = gutinHarmonicRms(kT, kQ, kOmega, 2, m, kRe, r, deg2rad(th), kMed);
            char w[96];
            std::snprintf(w, sizeof w, "θ = %3.0f°, гармоника %d: p_rms / Гутин", th, m);
            T::rel(w, harmonicRms(ts.pLoad[static_cast<std::size_t>(m - 1)]), ref, 0.005);
        }
    }
    const ToneSpectrum ax = rotorTones(s, obs(r, 0), 3, kMed);
    const ToneSpectrum a30 = rotorTones(s, obs(r, 30), 3, kMed);
    T::within("на оси тяги: p_rms(m=1) / p_rms(θ=30°) (J_n(0) = 0)", harmonicRms(ax.p[0]) / harmonicRms(a30.p[0]), 0, 1e-9);
    const double p60 = harmonicRms(rotorTones(s, obs(r, 60), 1, kMed).p[0]);
    const double p120 = harmonicRms(rotorTones(s, obs(r, 120), 1, kMed).p[0]);
    T::truth("максимум за плоскостью диска: p(120°) > p(60°) (тяга и момент складываются)", p120 > p60);
    // сходимость по числу точек времени источника
    const ToneSpectrum fine = rotorTones(s, obs(r, 110), 3, kMed, 4096);
    const ToneSpectrum def = rotorTones(s, obs(r, 110), 3, kMed);
    T::rel("сходимость: m=3 при 4096 точках τ против выбора по умолчанию", harmonicRms(def.p[2]), harmonicRms(fine.p[2]), 1e-8);
}

void testThickness() {
    VT_SECTION("Толщина: компактный монополь, дальнее поле r = 1000R");
    const RotorAcousticSource s = pointSource(0, 0, kV);
    const double r = 1000 * kR;
    for (double th : {45.0, 90.0, 135.0})
        for (int m = 1; m <= 3; ++m) {
            const ToneSpectrum ts = rotorTones(s, obs(r, th), 3, kMed);
            const double ref = compactThicknessHarmonicRms(2 * kV, kOmega, 2, m, kRe, r, deg2rad(th), kMed);
            char w[96];
            std::snprintf(w, sizeof w, "θ = %3.0f°, гармоника %d: p_rms / монополь", th, m);
            T::rel(w, harmonicRms(ts.pThick[static_cast<std::size_t>(m - 1)]), ref, 0.005);
        }
}

void testNearField() {
    VT_SECTION("Ближнее поле r = 2R: частотная область против временной (все лопасти явно)");
    RotorAcousticSource s = pointSource(kT, kQ, kV);
    s.omega = 1000;   // M конца 0,82, Доплер существенный
    s.r = {0.5 * kR, 0.95 * kR};
    s.thrust = {0.3 * kT, 0.7 * kT};
    s.torque = {0.3 * kQ, 0.7 * kQ};
    s.volume = {2 * kV, kV};
    s.phase0 = 0.3;
    for (double th : {70.0, 100.0}) {
        const Vec3 x = obs(2 * kR, th) + Vec3{0, 0.05, 0};
        const ToneSpectrum fd = rotorTones(s, x, 2, kMed);
        for (int m = 1; m <= 2; ++m) {
            const TdResult td = timeDomainHarmonic(s, x, m * s.blades, 2048);
            char w[96];
            std::snprintf(w, sizeof w, "θ = %3.0f°, m = %d: нагрузка, |P| / временная область", th, m);
            T::rel(w, std::abs(fd.pLoad[static_cast<std::size_t>(m - 1)]), std::abs(td.load), 1e-4);
            std::snprintf(w, sizeof w, "θ = %3.0f°, m = %d: толщина, |P| / временная область", th, m);
            T::rel(w, std::abs(fd.pThick[static_cast<std::size_t>(m - 1)]), std::abs(td.thick), 1e-4);
            std::snprintf(w, sizeof w, "θ = %3.0f°, m = %d: фаза суммы, рад", th, m);
            T::near(w, std::arg(fd.p[static_cast<std::size_t>(m - 1)] / (td.load + td.thick)), 0, 1e-4);
        }
    }
}

void testLaws() {
    VT_SECTION("Законы: расстояние, суммы, BPF");
    const RotorAcousticSource s = pointSource(kT, kQ, kV);
    const double L1 = db(harmonicRms(rotorTones(s, obs(100 * kR, 110), 1, kMed).p[0]));
    const double L2 = db(harmonicRms(rotorTones(s, obs(200 * kR, 110), 1, kMed).p[0]));
    T::near("тон: удвоение расстояния (дальнее поле), дБ", L1 - L2, 20 * std::log10(2.0), 0.02);
    const BandSpectrum b1 = peggBroadband(55, 150, 0.03, kR, 10, 0.3, kMed);
    const BandSpectrum b2 = peggBroadband(55, 150, 0.03, kR, 20, 0.3, kMed);
    T::near("широкополосный: удвоение расстояния, дБ", b1.spl.at(3) - b2.spl.at(3), 20 * std::log10(2.0), 1e-9);
    T::near("энергетическая сумма двух равных уровней, дБ", sumDb({60, 60}) - 60, 10 * std::log10(2.0), 1e-9);

    // два одинаковых ротора симметрично (y = ±1 м), наблюдатель в плоскости дисков впереди на 1000 м
    Aircraft one;
    one.name = "один винт";
    one.rotors.push_back(prop22("a", {0, 1, 0}, 1));
    Aircraft two = one;
    two.name = "два винта";
    two.rotors.push_back(prop22("b", {0, -1, 0}, 1));
    FlightCondition fc;
    fc.rotors["a"].rpm = 4000;
    fc.rotors["b"].rpm = 4000;
    std::map<std::string, std::string> opt{{"distance", "1000"}, {"broadband", "0"}, {"ground", "0"}, {"dirStep", "90"}};
    FlightCondition fc1 = fc;
    fc1.rotors.erase("b");
    const PointResult p1 = run(one, fc1, opt);
    const PointResult pe = run(two, fc, opt);
    opt["sum"] = "coherent";
    const PointResult pc = run(two, fc, opt);
    T::truth("решатель: статус Ok", p1.status == Status::Ok && pe.status == Status::Ok && pc.status == Status::Ok);
    const double l1 = scalar(p1, "noise_OASPL_dB_phi90");
    T::near("два некогерентных ротора: +3,01 дБ", scalar(pe, "noise_OASPL_dB_phi90") - l1, 10 * std::log10(2.0), 0.01);
    T::near("два синфазных ротора (когерентно): +6,02 дБ", scalar(pc, "noise_OASPL_dB_phi90") - l1, 20 * std::log10(2.0), 0.01);
    T::near("BPF = B·n/60, Гц", scalar(p1, "BPF_a_Hz"), 2 * 4000 / 60.0, 1e-9);
    const Polyline* sp = nullptr;
    for (const auto& L : p1.lines)
        if (L.name == "noise_spectrum") sp = &L;
    T::truth("линия noise_spectrum есть", sp != nullptr && !sp->points.empty());
    if (sp) T::near("первая линия спектра на BPF, Гц", sp->points.front().x, 2 * 4000 / 60.0, 1e-9);
}

void testAWeighting() {
    VT_SECTION("A-коррекция IEC 61672-1");
    T::near("A(1 кГц), дБ", aWeightingDb(1000), 0.0, 0.01);
    T::near("A(31,5 Гц), дБ (таблица −39,4)", aWeightingDb(31.62), -39.4, 0.1);
    T::near("A(100 Гц), дБ (таблица −19,1)", aWeightingDb(100), -19.1, 0.1);
    T::near("A(10 кГц), дБ (таблица −2,5)", aWeightingDb(10000), -2.5, 0.1);
}

void testPegg() {
    VT_SECTION("Пегг: вручную");
    // f_p = −240 lg T + 2,448 V_T + 942: T = 55 Н, V_T = 150 м/с → 891,51 Гц
    T::near("f_p (T = 55 Н, V_T = 150 м/с), Гц", peggPeakFrequency(55, 150), 891.51, 0.01);
    // V_T = 194,32 м/с даёт f_p ≈ 1000 Гц; полоса 1 кГц — максимум S = −7,5.
    // CL = 6T/(ρ A_b V_T²) = 0,2378; f(CL) = −2,258; 60 lg(V_T/c0) = −14,600; 10 lg(A_b/r²·1,1) = −34,815
    // SPL = −14,600 − 34,815 − 7,5 − 2,258 + 130 = 70,827 дБ
    const BandSpectrum b = peggBroadband(55, 194.32, 0.03, kR, 10, 0, kMed);
    T::near("f_p, Гц", b.fPeak, 1000.0, 0.05);
    T::near("CL = 6CT/σ", b.CL, 0.2378, 0.0005);
    double L1k = -1e9;
    for (std::size_t i = 0; i < b.f.size(); ++i)
        if (std::abs(b.f[i] - 1000) < 1) L1k = b.spl[i];
    T::near("уровень полосы 1 кГц, дБ (вручную 70,83)", L1k, 70.827, 0.02);
    T::near("ветвь срыва f(CL) непрерывна в 0,48, дБ", peggClCorrectionDb(0.48 + 1e-9, true) - peggClCorrectionDb(0.48, true), 0, 0.01);
    T::near("по умолчанию при CL = 0,7: 10 lg(0,7/0,4), дБ", peggClCorrectionDb(0.7), 2.430, 0.001);
}

void testTiltTri() {
    VT_SECTION("tilt-tri ред. 7.4: висение по листу 17");
    Aircraft ac = T::aircraftFromJson(T::loadJson(T::dataDir() + "/vtol_tilt_tri_rev7.4.vtol.json"));
    FlightCondition fc;
    fc.label = "висение";
    const double kgf = 9.80665;
    for (const auto& r : ac.rotors) {
        fc.rotors[r.id].tiltDeg = 90;
        fc.rotors[r.id].thrustN = (r.id == "rear" ? 5.47 : 5.58) * kgf;
    }
    const PointResult p = run(ac, fc, {{"distance", "10"}, {"groundN", "11"}});
    T::truth("статус Ok", p.status == Status::Ok);
    for (const auto& m : p.messages) std::printf("   [сообщение] %s\n", m.text.c_str());
    T::near("роторов в результате", static_cast<double>(p.rotors.size()), 3, 0);
    // распределённая нагрузка BEMT против Гутина с Re = 0,8R (инженерное правило), одиночный ротор, 10 м
    for (const auto& rr : p.rotors) {
        const Rotor* rot = nullptr;
        for (const auto& r : ac.rotors)
            if (r.id == rr.rotorId) rot = &r;
        if (!rot) continue;
        const double omega = rr.rpm * kPi / 30;
        const RotorAcousticSource s = acousticSource(*rot, rr, {0, 0, 0}, {0, 0, 1}, omega);
        double sumT = 0;
        for (double t : s.thrust) sumT += t;
        T::rel(rr.rotorId + ": ΣdT источника = T ротора", sumT, rr.thrust, 1e-9);
        for (double th : {90.0, 120.0}) {
            const double ours = db(harmonicRms(rotorTones(s, obs(10, th), 1, kMed).pLoad[0]));
            const double ref = db(gutinHarmonicRms(rr.thrust, rr.torque, omega, s.blades, 1, 0.8 * s.radius, 10, deg2rad(th), kMed));
            char w[96];
            std::snprintf(w, sizeof w, "%s: тон нагрузки m=1, θ=%3.0f°, 10 м против Гутина Re=0,8R, дБ", rr.rotorId.c_str(), th);
            T::near(w, ours, ref, 2.0);
        }
    }
    std::printf("   OASPL под аппаратом 10 м: %.1f дБ, дБА %.1f, тональный %.1f, широкополосный %.1f; максимум %.1f дБ при φ = %.0f°\n",
                scalar(p, "noise_OASPL_dB"), scalar(p, "noise_dBA"), scalar(p, "noise_tonal_dB"), scalar(p, "noise_broadband_dB"),
                scalar(p, "noise_OASPL_max_dB"), scalar(p, "noise_OASPL_max_phi_deg"));
    for (const auto& rr : p.rotors)
        std::printf("   %s: %.0f об/мин, BPF %.1f Гц, h1 %.1f дБ, h2 %.1f дБ, h3 %.1f дБ (под аппаратом)\n", rr.rotorId.c_str(), rr.rpm,
                    scalar(p, "BPF_" + rr.rotorId + "_Hz"), scalar(p, "noise_h1_" + rr.rotorId + "_dB"),
                    scalar(p, "noise_h2_" + rr.rotorId + "_dB"), scalar(p, "noise_h3_" + rr.rotorId + "_dB"));
    // порядок величины: класс 15 кг / 6×21″ (Flytrex M600P, замер FAA/CAA) — 64,9 дБА на 21,55 м ≈ 71,6 дБА на 10 м
    T::within("дБА под аппаратом 10 м — порядок величины (класс 15 кг: ≈ 72 дБА)", scalar(p, "noise_dBA"), 62, 82);
    T::truth("предупреждение: CL лопасти вне области Пегга", [&] {
        for (const auto& m : p.messages)
            if (m.text.find("CL лопасти") != std::string::npos) return true;
        return false;
    }());
    const PointResult ph = run(ac, fc, {{"distance", "10"}, {"ground", "0"}, {"peggHighCL", "1"}});
    std::printf("   с ветвью срыва Пегга (peggHighCL = 1): дБА %.1f — оценка сверху\n", scalar(ph, "noise_dBA"));
    T::truth("ветвь срыва даёт оценку сверху", scalar(ph, "noise_dBA") >= scalar(p, "noise_dBA"));
    const FieldMesh* g = nullptr;
    for (const auto& f : p.fields)
        if (f.name == "noise_ground") g = &f;
    T::truth("сетка noise_ground есть", g != nullptr);
    if (g) {
        T::near("узлов карты 11×11", static_cast<double>(g->points.size()), 121, 0);
        T::near("ячеек карты 10×10", static_cast<double>(g->cells.size()), 100, 0);
        const auto& oa = g->pointScalars.at("OASPL_dB");
        double mx = -1e9, mn = 1e9;
        for (double v : oa) { mx = std::max(mx, v); mn = std::min(mn, v); }
        T::truth("dBA на карте есть", g->pointScalars.count("dBA") == 1);
        T::within("карта: угол (30 м по осям) тише центра, дБ разницы", mx - oa.front(), 3, 40);
        std::printf("   карта на земле (10 м): от %.1f до %.1f дБ\n", mn, mx);
    }
}

// Замер: Flytrex FTX-M600P (база DJI Matrice 600: 6 винтов 21×7″), 15,1 кг, висение, 64,9 дБА, приведено
// к 70,7 фут = 21,55 м (CAA UK CAP, сводка замеров FAA). Геометрия лопасти у нас генерированная — допуск ±5 дБ.
void testMeasuredHexa() {
    VT_SECTION("Замер класса: гексакоптер 15,1 кг, 6×21″, висение, 64,9 дБА на 21,55 м");
    Aircraft ac;
    ac.name = "hexa 21in";
    const double arm = 0.5665;   // колёсная база 1133 мм
    FlightCondition fc;
    for (int i = 0; i < 6; ++i) {
        const double a = deg2rad(30 + 60 * i);
        Rotor r = prop22("m" + std::to_string(i), {arm * std::cos(a), arm * std::sin(a), 0}, i % 2 ? -1 : 1);
        r.diameter = 21 * 0.0254;
        r.pitchInch = 7.0;
        ac.rotors.push_back(r);
        fc.rotors[r.id].thrustN = 15.1 * 9.80665 / 6;
    }
    const PointResult p = run(ac, fc, {{"distance", "21.55"}, {"ground", "0"}});
    T::truth("статус Ok", p.status == Status::Ok);
    std::printf("   OASPL %.1f дБ, дБА %.1f, тональный %.1f, широкополосный %.1f; CL лопасти %.2f\n", scalar(p, "noise_OASPL_dB"),
                scalar(p, "noise_dBA"), scalar(p, "noise_tonal_dB"), scalar(p, "noise_broadband_dB"), scalar(p, "noise_CL_m0"));
    T::near("дБА под аппаратом 21,55 м против замера 64,9 (продолжение f(CL))", scalar(p, "noise_dBA"), 64.9, 5.0);
    const PointResult ph = run(ac, fc, {{"distance", "21.55"}, {"ground", "0"}, {"peggHighCL", "1"}});
    std::printf("   ветвь Пегга при CL > 0,48 (peggHighCL = 1): дБА %.1f, отклонение от замера %+.1f дБ\n", scalar(ph, "noise_dBA"),
                scalar(ph, "noise_dBA") - 64.9);
    T::truth("предупреждение: тоны нестационарной нагрузки не моделируются", [&] {
        for (const auto& m : p.messages)
            if (m.text.find("нестационарной нагрузки") != std::string::npos && m.level == Message::Level::Warning) return true;
        return false;
    }());
}

void testInvalid() {
    VT_SECTION("Ошибки входа");
    Aircraft ac;
    ac.rotors.push_back(prop22("a", {0, 0, 0}, 1));
    const PointResult p = run(ac, FlightCondition{}, {});
    T::truth("нет оборотов и масс → InvalidInput", p.status == Status::InvalidInput);
    Aircraft empty;
    T::truth("нет роторов → InvalidInput", run(empty, FlightCondition{}, {}).status == Status::InvalidInput);
}

}  // namespace

int main() {
    try {
        testGutin();
        testThickness();
        testNearField();
        testLaws();
        testAWeighting();
        testPegg();
        testTiltTri();
        testMeasuredHexa();
        testInvalid();
    } catch (const std::exception& e) {
        std::printf("FAIL | исключение: %s\n", e.what());
        return 1;
    }
    return T::finish("test_noise");
}
