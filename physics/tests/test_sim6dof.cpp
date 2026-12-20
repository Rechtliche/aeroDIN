// Движение по времени (6DOF) против независимых решений.
//  1) Свободное падение при произвольном вращении: r(t) = r0 + v0·t + ½gt² в NED (точно).
//  2) Вращение без моментов: осесимметричное тело — прецессия ω_x = ω0 cos λt, λ = (Iz − Ix)/Ix·ωz (Эйлер);
//     несимметричное — сохранение энергии и вектора момента импульса в NED.
//  3) Обычный самолёт: балансировка держится; фугоида и короткопериодика по времени и по линеаризации
//     против линейной модели computeModes (Этkin) и формулы Ланчестера; моды против AVL без присоединённой
//     массы (сетка 8×24, ref/avl_modes): короткопериодика, частота фугоиды, крен ±3 %.
//  4) Tilt-tri ред. 7.4: крейсер по балансировке держится.
//  5) Решатель "sim6dof" (ISolver): разбор программы входов, тот же результат, что simulate6dof напрямую;
//     крейсер tilt-tri из start=trim держится.
#include <cmath>
#include <vector>

#include "support/check.hpp"
#include "support/project_json.hpp"
#include <atomic>
#include <map>
#include <memory>
#include <stdexcept>

#include "vtol/physics/aero_eval.hpp"
#include "vtol/physics/sim6dof.hpp"
#include "vtol/physics/stability.hpp"

using namespace vtol;
using namespace vtol::physics;
namespace T = vtol::test;

namespace {
constexpr double g0 = 9.80665;

class Reg final : public SolverRegistry {
public:
    void add(const SolverInfo& info, SolverFactory f) override { items_[info.id] = {info, std::move(f)}; }
    void setAirfoilAnalyzer(std::shared_ptr<IAirfoilAnalyzer>) override {}
    std::shared_ptr<IAirfoilAnalyzer> airfoilAnalyzer() const override { return nullptr; }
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
};

Mat3 diag(double a, double b, double c) { return Mat3{{{a, 0, 0}, {0, b, 0}, {0, 0, c}}}; }

Aircraft emptyAircraft() {
    Aircraft ac;
    ac.refArea = 1;
    ac.refChord = 1;
    ac.refSpan = 1;
    return ac;
}

WingSection section(double x, double y, double z, double chord, const std::string& airfoil) {
    WingSection s;
    s.leadingEdge = {x, y, z};
    s.chord = chord;
    s.airfoil.name = airfoil;
    return s;
}

MassItem pm(const std::string& n, double m, const Vec3& p) {
    MassItem mi;
    mi.name = n;
    mi.mass = m;
    mi.position = p;
    mi.group = "structure";
    return mi;
}

// Обычный самолёт (как в test_solvers): крыло λ 8 (b 2 м, c 0.25), ГО на плече 0.725 м, киль; без винта —
// тяга задаётся постоянной силой вдоль связанной оси X. Массы распределены (2.6 кг): есть моменты инерции.
Aircraft conventional() {
    Aircraft ac;
    ac.name = "обычный самолёт (тест 6DOF)";
    ac.refArea = 0.5;
    ac.refChord = 0.25;
    ac.refSpan = 2.0;
    LiftingSurface w;
    w.id = "wing";
    w.role = SurfaceRole::Wing;
    w.sections = {section(0.5, 0, 0, 0.25, "NACA 2412"), section(0.5, 1.0, 0, 0.25, "NACA 2412")};
    ac.surfaces.push_back(w);
    LiftingSurface h;
    h.id = "htail";
    h.role = SurfaceRole::HorizontalTail;
    h.sections = {section(1.25, 0, 0.05, 0.15, "NACA 0012"), section(1.25, 0.3, 0.05, 0.15, "NACA 0012")};
    ControlSurface e;
    e.name = "elevator";
    e.hingeChordFrac = 0.7;
    e.etaStart = 0;
    e.etaEnd = 1;
    e.minDeg = -25;
    e.maxDeg = 25;
    e.gainSym = 1;
    h.controls.push_back(e);
    ac.surfaces.push_back(h);
    LiftingSurface v;
    v.id = "fin";
    v.role = SurfaceRole::VerticalTail;
    v.mirrorY = false;
    v.sections = {section(1.25, 0, 0.05, 0.15, "NACA 0012"), section(1.28, 0, 0.25, 0.12, "NACA 0012")};
    ac.surfaces.push_back(v);
    // ЦТ x 0.53 (запас ~0.2 САХ): нос 0.9 кг, крыло 2×0.35 кг на ±0.5 м, хвост 0.25 кг, центр 0.75 кг
    ac.masses = {pm("нос", 0.9, {0.15, 0, 0}),      pm("крыло пр.", 0.35, {0.57, 0.5, 0.0}),
                 pm("крыло лев.", 0.35, {0.57, -0.5, 0.0}), pm("хвост", 0.25, {1.3, 0, 0.08}),
                 pm("центр", 0.75, {0.64, 0, -0.03})};
    double m = 0, x = 0;
    for (const auto& mi : ac.masses) { m += mi.mass; x += mi.mass * mi.position.x; }
    ac.refPoint = {x / m, 0, 0};
    return ac;
}

// Невязка горизонтального полёта [u̇, ẇ, q̇] по (α, δ_руля, тяга X).
struct Trim3 { double alphaDeg = 0, elevDeg = 0, thrust = 0; bool ok = false; };
Trim3 trimLevel(const Aircraft& ac, const FlightCondition& base, const SimOptions& so) {
    Trim3 t{2, 0, 1};
    auto res = [&](const Trim3& x) {
        SimState s = stateFromTrim(base, x.alphaDeg);
        SimInputs in;
        in.controlsDeg["elevator"] = x.elevDeg;
        in.extraForceBody = {x.thrust, 0, 0};
        const auto d = stateDerivative(ac, s, in, base, so);
        return std::array<double, 3>{d[0], d[2], d[4]};
    };
    for (int it = 0; it < 30; ++it) {
        const auto r0 = res(t);
        if (std::abs(r0[0]) + std::abs(r0[1]) + std::abs(r0[2]) < 1e-10) { t.ok = true; break; }
        double J[3][3];
        const double h[3] = {1e-4, 1e-4, 1e-4};
        for (int j = 0; j < 3; ++j) {
            Trim3 tp = t;
            (j == 0 ? tp.alphaDeg : (j == 1 ? tp.elevDeg : tp.thrust)) += h[j];
            const auto rp = res(tp);
            for (int i = 0; i < 3; ++i) J[i][j] = (rp[i] - r0[i]) / h[j];
        }
        // Гаусс 3×3
        double A[3][4];
        for (int i = 0; i < 3; ++i) { for (int j = 0; j < 3; ++j) A[i][j] = J[i][j]; A[i][3] = -r0[i]; }
        for (int k = 0; k < 3; ++k) {
            int p = k;
            for (int i = k + 1; i < 3; ++i) if (std::abs(A[i][k]) > std::abs(A[p][k])) p = i;
            for (int j = 0; j < 4; ++j) std::swap(A[k][j], A[p][j]);
            for (int i = k + 1; i < 3; ++i) { const double f = A[i][k] / A[k][k]; for (int j = k; j < 4; ++j) A[i][j] -= f * A[k][j]; }
        }
        double dx[3];
        for (int k = 2; k >= 0; --k) { double s = A[k][3]; for (int j = k + 1; j < 3; ++j) s -= A[k][j] * dx[j]; dx[k] = s / A[k][k]; }
        t.alphaDeg += dx[0];
        t.elevDeg += dx[1];
        t.thrust += dx[2];
    }
    const auto r = res(t);
    t.ok = std::abs(r[0]) + std::abs(r[1]) + std::abs(r[2]) < 1e-8;
    return t;
}

// Линеаризация 6DOF численно: состояния [u w q θ] и [v p r φ] у горизонтального полёта (ψ = 0).
std::vector<std::vector<double>> linearize(const Aircraft& ac, const FlightCondition& base, const SimOptions& so, const SimInputs& in,
                                           double alphaDeg, bool lon) {
    const double V = base.airspeed, a = deg2rad(alphaDeg);
    auto f = [&](const std::array<double, 4>& x) {
        // x — отклонения
        SimState s;
        double u = V * std::cos(a), v = 0, w = V * std::sin(a), p = 0, q = 0, r = 0, th = a, ph = 0;
        if (lon) { u += x[0]; w += x[1]; q += x[2]; th += x[3]; }
        else { v += x[0]; p += x[1]; r += x[2]; ph += x[3]; }
        s.vBody = {u, v, w};
        s.omegaBody = {p, q, r};
        s.quat = quatFromEuler(ph, th, 0);
        const auto d = stateDerivative(ac, s, in, base, so);
        const double phd = p + (q * std::sin(ph) + r * std::cos(ph)) * std::tan(th), thd = q * std::cos(ph) - r * std::sin(ph);
        return lon ? std::array<double, 4>{d[0], d[2], d[4], thd} : std::array<double, 4>{d[1], d[3], d[5], phd};
    };
    std::vector<std::vector<double>> A(4, std::vector<double>(4));
    const double h[4] = {1e-3, 1e-3, 1e-4, 1e-4};
    for (int j = 0; j < 4; ++j) {
        std::array<double, 4> xp{}, xm{};
        xp[j] = h[j];
        xm[j] = -h[j];
        const auto fp = f(xp), fm = f(xm);
        for (int i = 0; i < 4; ++i) A[i][j] = (fp[i] - fm[i]) / (2 * h[j]);
    }
    return A;
}

// Колебательная пара с наименьшей / наибольшей частотой
std::complex<double> pickPair(const std::vector<std::complex<double>>& ev, bool slowest) {
    std::complex<double> best(0, 0);
    double wb = slowest ? 1e300 : -1;
    for (const auto& l : ev)
        if (l.imag() > 1e-6) {
            const double w = std::abs(l);
            if (slowest ? w < wb : w > wb) { wb = w; best = l; }
        }
    return best;
}
}  // namespace

int main() {
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    try {
        VT_SECTION("Свободное падение при вращении (без аэродинамики)");
        {
            const Aircraft ac = emptyAircraft();
            SimOptions so;
            so.dt = 0.01;
            so.tEnd = 3;
            so.massOverride = 2;
            so.inertiaOverride = diag(0.1, 0.2, 0.25);
            so.stopAtGround = false;
            SimState s0;
            s0.quat = quatFromEuler(0.3, -0.4, 1.0);
            s0.omegaBody = {0.5, -0.3, 0.8};
            s0.vBody = {10, 2, -3};
            const Vec3 v0n = [&] {
                // скорость в NED: v_NED = R·v_тело (возьмём из производной положения)
                const auto d = stateDerivative(ac, s0, SimInputs{}, FlightCondition{}, so);
                return Vec3{d[6], d[7], d[8]};
            }();
            const SimResult r = simulate6dof(ac, FlightCondition{}, s0, SimInputs{}, nullptr, nullptr, so);
            T::truth("расчёт дошёл до конца", r.ok);
            const SimSample& e = r.samples.back();
            const double t = e.t;
            const Vec3 ref = v0n * t + Vec3{0, 0, 0.5 * g0 * t * t};
            T::near("t = 3 с: |r − (v0·t + ½gt²)|, м", (e.s.posNED - ref).norm(), 0, 1e-6);
        }

        VT_SECTION("Вращение без моментов: Эйлер");
        {
            const Aircraft ac = emptyAircraft();
            SimOptions so;
            so.dt = 0.005;
            so.tEnd = 10;
            so.massOverride = 1;
            so.stopAtGround = false;
            // осесимметричное: Ix = Iy = 1, Iz = 2 (связанные = геометрия по диагонали), ω0 = (0.3, 0, 1)
            so.inertiaOverride = diag(1, 1, 2);
            SimState s0;
            s0.omegaBody = {0.3, 0, 1.0};
            const SimResult r = simulate6dof(ac, FlightCondition{}, s0, SimInputs{}, nullptr, nullptr, so);
            double err = 0;
            const double lam = (2.0 - 1.0) / 1.0 * 1.0;
            for (const auto& smp : r.samples) {
                const Vec3 w = smp.s.omegaBody;
                err = std::max(err, std::hypot(w.x - 0.3 * std::cos(lam * smp.t), w.y - 0.3 * std::sin(lam * smp.t)));
            }
            T::near("осесимметричное: max |ω_xy − 0.3(cos λt, sin λt)|, рад/с, 10 с", err, 0, 1e-8);
            // несимметричное: I = (1, 2, 3), вращение близ большой оси
            so.inertiaOverride = diag(1, 2, 3);
            s0.omegaBody = {0.2, 0.5, 1.5};
            const SimResult r2 = simulate6dof(ac, FlightCondition{}, s0, SimInputs{}, nullptr, nullptr, so);
            auto energy = [](const Vec3& w) { return 0.5 * (w.x * w.x + 2 * w.y * w.y + 3 * w.z * w.z); };
            auto hNed = [](const SimState& s) {
                const Vec3 hb{s.omegaBody.x, 2 * s.omegaBody.y, 3 * s.omegaBody.z};
                // R·hb через кватернион: v' = q v q*
                const auto& q = s.quat;
                const double w = q[0], x = q[1], y = q[2], z = q[3];
                return Vec3{(1 - 2 * (y * y + z * z)) * hb.x + 2 * (x * y - w * z) * hb.y + 2 * (x * z + w * y) * hb.z,
                            2 * (x * y + w * z) * hb.x + (1 - 2 * (x * x + z * z)) * hb.y + 2 * (y * z - w * x) * hb.z,
                            2 * (x * z - w * y) * hb.x + 2 * (y * z + w * x) * hb.y + (1 - 2 * (x * x + y * y)) * hb.z};
            };
            const double E0 = energy(s0.omegaBody);
            const Vec3 H0 = hNed(r2.samples.front().s);
            double dE = 0, dH = 0;
            for (const auto& smp : r2.samples) {
                dE = std::max(dE, std::abs(energy(smp.s.omegaBody) - E0) / E0);
                dH = std::max(dH, (hNed(smp.s) - H0).norm() / H0.norm());
            }
            T::near("несимметричное: max |ΔE|/E, 10 с", dE, 0, 1e-8);
            T::near("несимметричное: max |ΔH_NED|/|H| (кинематика кватерниона), 10 с", dH, 0, 1e-7);
        }

        VT_SECTION("Гироскопика ротора (Rotor::inertiaKgM2)");
        {
            // тело без аэродинамики с одним ротором (силы ротора не считаются: eval.rotors = false)
            Aircraft ac = emptyAircraft();
            Rotor r;
            r.id = "r";
            r.hub = {0, 0, 0};
            r.tiltPivot = {0, 0, 0};
            r.thrustAxisCruise = {-1, 0, 0};
            r.tiltMinDeg = 0;
            r.tiltMaxDeg = 90;
            r.diameter = 0.5;
            r.spin = 1;
            r.inertiaKgM2 = 0.002;
            ac.rotors.push_back(r);
            SimOptions so;
            so.dt = 0.002;
            so.tEnd = 4;
            so.massOverride = 1;
            so.stopAtGround = false;
            so.eval.rotors = false;
            so.eval.surfaces = false;
            const double Om = 500, I = 0.2;
            SimInputs in;
            in.rotors["r"].rpm = Om * 60 / (2 * kPi);
            // осесимметричное тело Iy = Iz = I, ось ротора по X: нутация q = a·cos(h_x t/I), r = a·sin(h_x t/I)
            so.inertiaOverride = diag(0.5, I, I);
            SimState s0;
            s0.omegaBody = {0, 0.1, 0};
            const SimResult res = simulate6dof(ac, FlightCondition{}, s0, in, nullptr, nullptr, so);
            const double hx = res.samples.front().rotorMomentumBody.x;
            T::near("|h| = I_r·Ω, Н·м·с", std::abs(hx), 0.002 * Om, 1e-12);
            // spin +1 — вращение вокруг −n; n = (−1,0,0) геом. = (+1,0,0) связ. → ω_ротора по −X
            T::near("направление h: spin +1 → вокруг −n (связ. X: −1)", hx / std::abs(hx), -1, 0);
            double err = 0;
            for (const auto& smp : res.samples) {
                const double lt = hx * smp.t / I;
                err = std::max(err, std::hypot(smp.s.omegaBody.y - 0.1 * std::cos(lt), smp.s.omegaBody.z - 0.1 * std::sin(lt)));
            }
            T::near("нутация: max |(q, r) − 0.1(cos, sin)(h_x t/I)|, 4 с", err, 0, 1e-8);
            // несимметричное тело, произвольное вращение: L_NED = R·(I·ω + h) сохраняется
            so.inertiaOverride = diag(0.3, 0.5, 0.7);
            s0.omegaBody = {0.4, -0.3, 0.6};
            s0.quat = quatFromEuler(0.2, 0.3, -0.5);
            const SimResult r2 = simulate6dof(ac, FlightCondition{}, s0, in, nullptr, nullptr, so);
            auto Lned = [](const SimSample& smp) {
                const Vec3 w = smp.s.omegaBody;
                const Vec3 lb = Vec3{0.3 * w.x, 0.5 * w.y, 0.7 * w.z} + smp.rotorMomentumBody;
                const auto& q = smp.s.quat;
                const double qw = q[0], x = q[1], y = q[2], z = q[3];
                return Vec3{(1 - 2 * (y * y + z * z)) * lb.x + 2 * (x * y - qw * z) * lb.y + 2 * (x * z + qw * y) * lb.z,
                            2 * (x * y + qw * z) * lb.x + (1 - 2 * (x * x + z * z)) * lb.y + 2 * (y * z - qw * x) * lb.z,
                            2 * (x * z - qw * y) * lb.x + 2 * (y * z + qw * x) * lb.y + (1 - 2 * (x * x + y * y)) * lb.z};
            };
            const Vec3 L0 = Lned(r2.samples.front());
            double dL = 0;
            for (const auto& smp : r2.samples) dL = std::max(dL, (Lned(smp) - L0).norm() / L0.norm());
            T::near("несимметричное тело + ротор: max |ΔL_NED|/|L|, 4 с", dL, 0, 1e-8);
            // ḣ от наклона гондолы и от разгона: I·ω̇ = −ḣ при ω = 0
            {
                SimInputs it = in;
                it.rotors["r"].tiltDeg = 45;
                it.tiltRateDegS["r"] = 30;
                SimState sz;
                const auto d = stateDerivative(ac, sz, it, FlightCondition{}, so);
                const Vec3 Iwd{0.3 * d[3], 0.5 * d[4], 0.7 * d[5]};
                T::near("наклон 30°/с: |I·ω̇| = I_r·Ω·dθ/dt, Н·м", Iwd.norm(), 0.002 * Om * deg2rad(30), 1e-6);
                SimSample smp;
                stateDerivative(ac, sz, it, FlightCondition{}, so, &smp);
                T::near("наклон: момент ⊥ h", Iwd.dot(smp.rotorMomentumBody) / (Iwd.norm() * smp.rotorMomentumBody.norm()), 0, 1e-6);
                SimInputs iu = in;
                iu.rpmRate["r"] = 600;  // об/мин/с
                const auto d2 = stateDerivative(ac, sz, iu, FlightCondition{}, so);
                // разгон: ḣ = I_r·Ω̇·(−X) → реакция на корпус I_x·ṗ = +I_r·Ω̇
                T::near("разгон 600 об/мин/с: I_x·ṗ = I_r·Ω̇, Н·м", 0.3 * d2[3], 0.002 * 600 * 2 * kPi / 60, 1e-9);
            }
            // на упоре (90°) скорость наклона не даёт момента: гондола стоит
            {
                SimInputs it = in;
                it.rotors["r"].tiltDeg = 95;
                it.tiltRateDegS["r"] = 30;
                SimState sz;
                const auto d = stateDerivative(ac, sz, it, FlightCondition{}, so);
                T::near("упор 90°, команда 95° и 30°/с: момент от наклона, Н·м", std::hypot(d[3], std::hypot(d[4], d[5])), 0, 0);
                it.rotors["r"].tiltDeg = 90;
                const auto d2 = stateDerivative(ac, sz, it, FlightCondition{}, so);
                T::near("на упоре 90° и +30°/с (дальше упора): момент, Н·м", std::hypot(d2[3], std::hypot(d2[4], d2[5])), 0, 0);
                it.tiltRateDegS["r"] = -30;
                const auto d3 = stateDerivative(ac, sz, it, FlightCondition{}, so);
                T::truth("на упоре 90° и −30°/с (от упора): момент есть", std::hypot(d3[3], std::hypot(d3[4], d3[5])) > 1e-6);
            }
            // программа входов заполняет скорость наклона
            InputSchedule sch;
            sch.channels["tilt:r"] = {{0, 0}, {3, 90}};
            T::near("InputSchedule: скорость наклона на отрезке, град/с", sch.at(1.0, in).tiltRateDegS["r"], 30, 1e-12);
        }

        VT_SECTION("Обычный самолёт: балансировка, фугоида, короткопериодика");
        {
            const Aircraft ac = conventional();
            FlightCondition base;
            base.airspeed = 15;
            SimOptions so;
            so.eval.viscous = false;  // как линейная модель computeModes
            so.eval.rotors = false;
            so.eval.vlm.nChord = 4;
            so.eval.vlm.nSpanWing = 12;
            so.eval.vlm.nSpanOther = 6;
            so.stopAtGround = false;
            so.altitude0 = 100;
            const Trim3 tr = trimLevel(ac, base, so);
            T::truth("балансировка (α, руль, тяга) сошлась", tr.ok);
            std::printf("     балансировка: α %.3f°, руль %.3f°, тяга %.3f Н\n", tr.alphaDeg, tr.elevDeg, tr.thrust);
            SimInputs in;
            in.controlsDeg["elevator"] = tr.elevDeg;
            in.extraForceBody = {tr.thrust, 0, 0};
            const SimState s0 = stateFromTrim(base, tr.alphaDeg);
            {
                so.dt = 0.01;
                so.tEnd = 10;
                const SimResult r = simulate6dof(ac, base, s0, in, nullptr, nullptr, so);
                const SimSample& e = r.samples.back();
                T::near("без возмущения 10 с: ΔV, м/с", e.airspeed - 15, 0, 1e-4);
                T::near("без возмущения 10 с: Δθ, град", e.thetaDeg - tr.alphaDeg, 0, 1e-3);
                T::near("без возмущения 10 с: Δh, м", e.height - 100, 0, 1e-3);
            }
            // линеаризация самой модели 6DOF
            const auto Alon = linearize(ac, base, so, in, tr.alphaDeg, true);
            const auto Alat = linearize(ac, base, so, in, tr.alphaDeg, false);
            const auto evLon = eigenvalues(Alon), evLat = eigenvalues(Alat);
            const auto ph = pickPair(evLon, true), sp = pickPair(evLon, false), dr = pickPair(evLat, false);
            std::printf("     линеаризация 6DOF: фугоида %.4f%+.4fi, короткопериодика %.3f%+.3fi, голл. шаг %.3f%+.3fi\n",
                        ph.real(), ph.imag(), sp.real(), sp.imag(), dr.real(), dr.imag());
            // фугоида по времени: ΔV = +0.5 м/с
            {
                so.dt = 0.02;
                so.tEnd = 40;
                SimState s = s0;
                s.vBody = s.vBody * ((15 + 0.5) / 15);
                const SimResult r = simulate6dof(ac, base, s, in, nullptr, nullptr, so);
                // максимумы V(t) после затухания короткопериодики (t > 1 с)
                std::vector<std::pair<double, double>> peaks;
                for (std::size_t i = 1; i + 1 < r.samples.size(); ++i) {
                    const double a = r.samples[i - 1].airspeed, b = r.samples[i].airspeed, c = r.samples[i + 1].airspeed;
                    if (r.samples[i].t > 1 && b > a && b >= c) {
                        // парабола по трём точкам
                        const double den = a - 2 * b + c, dtp = so.dt * 0.5 * (a - c) / den;
                        peaks.push_back({r.samples[i].t + dtp, b - (a - c) * (a - c) / (8 * den) - 15});
                    }
                }
                T::truth("фугоида: не меньше двух максимумов скорости за 40 с", peaks.size() >= 2);
                if (peaks.size() >= 2) {
                    const double Tsim = peaks[1].first - peaks[0].first;
                    const double Tlin = 2 * kPi / ph.imag();
                    T::rel("фугоида: период по времени / по линеаризации 6DOF", Tsim, Tlin, 0.02);
                    const double ratio = peaks[1].second / peaks[0].second;  // e^{σT}
                    T::rel("фугоида: затухание за период e^{σT} / линеаризация", ratio, std::exp(ph.real() * Tlin), 0.03);
                    // Ланчестер: T = π√2·V/g — грубая оценка (без сопротивления, Zw и статической устойчивости),
                    // проверка порядка: ±20 %
                    T::rel("фугоида: период / Ланчестер π√2·V/g (порядок)", Tsim, kPi * std::sqrt(2.0) * 15 / g0, 0.20);
                }
            }
            // против линейной модели computeModes (производные отдельно, конечными разностями по коэффициентам)
            {
                Aircraft a2 = ac;
                const MassProperties mp = computeMassProperties(ac, base);
                FlightCondition fc = base;
                fc.alphaDeg = tr.alphaDeg;
                fc.controlsDeg["elevator"] = tr.elevDeg;
                EvalOptions eo = so.eval;
                eo.refMode = "ref";
                a2.refPoint = mp.cg;
                const StabilityDerivatives d = computeDerivatives(a2, fc, eo, mp.cg, true);
                const Coefficients c = evaluateAircraft(a2, fc, eo).pr.coeffs;
                const ModesResult m = computeModes(d, c, mp, 15, fc.atm.rho, ac.refArea, ac.refChord, ac.refSpan, deg2rad(tr.alphaDeg));
                T::truth("computeModes: моды найдены", m.ok);
                for (const auto& md : m.longitudinal) {
                    if (md.name == "phugoid") {
                        T::rel("фугоида: ω_n 6DOF / computeModes", std::abs(ph), md.wn, 0.05);
                    }
                    if (md.name == "short_period") {
                        T::rel("короткопериодика: ω_n 6DOF / computeModes", std::abs(sp), md.wn, 0.05);
                        T::near("короткопериодика: ζ 6DOF − computeModes", -sp.real() / std::abs(sp), md.zeta, 0.05);
                    }
                }
                for (const auto& md : m.lateral)
                    if (md.name == "dutch_roll") {
                        T::rel("голландский шаг: ω_n 6DOF / computeModes", std::abs(dr), md.wn, 0.05);
                        T::near("голландский шаг: ζ 6DOF − computeModes", -dr.real() / std::abs(dr), md.zeta, 0.05);
                    }
            }
        }

        VT_SECTION("Программа входов строкой (опция inputs решателя sim6dof)");
        {
            const InputSchedule sc = parseInputSchedule(" ctl:elevator_sym = 0:0, 0.5:-3 ,1:0 ; rpm:rear=0:4000;fx=0:1.5;on:front_r=0:1,2:0;");
            T::truth("4 канала", sc.channels.size() == 4);
            T::truth("ctl:elevator_sym — 3 точки", sc.channels.count("ctl:elevator_sym") && sc.channels.at("ctl:elevator_sym").size() == 3);
            T::near("ctl:elevator_sym в t 0.25 с, град", sc.at(0.25, SimInputs{}).controlsDeg["elevator_sym"], -1.5, 1e-12);
            T::near("fx, Н", sc.at(3, SimInputs{}).extraForceBody.x, 1.5, 1e-12);
            T::truth("пустая строка — нет каналов", parseInputSchedule("").channels.empty());
            int bad = 0;
            for (const char* t : {"ctl:e", "ctl:e=0:1,0:2", "ctl:e=1:0,0.5:1", "foo:x=0:1", "rpm=0:1", "fx:a=0:1", "ctl:e=0:1x",
                                  "ctl:e=0", "ctl:e=0:1;ctl:e=1:2", "ctl:e=-1:0", "ctl:e="}) {
                try {
                    parseInputSchedule(t);
                } catch (const std::invalid_argument&) {
                    ++bad;
                }
            }
            T::near("11 неверных строк — 11 ошибок формата", bad, 11, 0);
        }

        VT_SECTION("Решатель sim6dof: обычный самолёт — то же, что simulate6dof напрямую");
        {
            const Aircraft ac = conventional();
            std::map<std::string, std::string> o{{"viscous", "0"}, {"nChord", "4"}, {"nSpanWing", "12"}, {"nSpanOther", "6"},
                                                 {"fields", "0"}};
            SimOptions so;
            so.eval = evalOptionsFrom(o, "trim");
            so.stopAtGround = false;
            so.altitude0 = 100;
            FlightCondition base;
            base.airspeed = 15;
            const Trim3 tr = trimLevel(ac, base, so);
            T::truth("балансировка (α, руль, тяга) сошлась", tr.ok);
            FlightCondition fc = base;
            fc.alphaDeg = tr.alphaDeg;
            fc.controlsDeg["elevator"] = tr.elevDeg;
            const std::string thrust = std::to_string(tr.thrust);
            o["start"] = "state";
            o["height"] = "100";
            o["stopAtGround"] = "0";
            o["dt"] = "0.01";
            o["tEnd"] = "3";
            // ступенька руля −1° на 0.5 с (приращение к балансировочному) и тяга как в балансировке
            o["inputs"] = "ctl:elevator=0:0,0.2:0,0.2001:-1,0.7:-1,0.7001:0;fx=0:" + thrust;
            Reg reg;
            registerSolvers(reg);
            auto solver = reg.create("sim6dof");
            T::truth("решатель sim6dof зарегистрирован", solver != nullptr);
            if (solver) {
                std::atomic<bool> cancel{false};
                ProgressSink sink;
                sink.cancelled = &cancel;
                int reports = 0;
                sink.progress = [&](double, const std::string&) { ++reports; };
                const PointResult pr = solver->solvePoint(ac, fc, o, sink);
                T::truth("статус Ok", pr.status == Status::Ok);
                // прямой расчёт той же программой (абсолютные значения)
                InputSchedule sch;
                sch.channels["ctl:elevator"] = {{0, tr.elevDeg}, {0.2, tr.elevDeg}, {0.2001, tr.elevDeg - 1},
                                                {0.7, tr.elevDeg - 1}, {0.7001, tr.elevDeg}};
                sch.channels["fx"] = {{0, std::stod(thrust)}};
                SimInputs in;
                in.controlsDeg["elevator"] = tr.elevDeg;
                so.dt = 0.01;
                so.tEnd = 3;
                const SimResult r = simulate6dof(ac, fc, stateFromTrim(fc, tr.alphaDeg), in, &sch, nullptr, so);
                const Polyline* th = nullptr;
                const Polyline* tj = nullptr;
                int nts = 0;
                for (const auto& l : pr.lines) {
                    if (l.name.rfind("ts:", 0) == 0) ++nts;
                    if (l.name == "ts:theta_deg") th = &l;
                    if (l.name == "sim_trajectory") tj = &l;
                }
                T::truth("линии ts: не меньше 11", nts >= 11);
                T::truth("есть ts:theta_deg и sim_trajectory", th && tj);
                if (th && tj && !r.samples.empty()) {
                    T::near("точек ts:theta_deg = выборок simulate6dof", static_cast<double>(th->points.size()),
                            static_cast<double>(r.samples.size()), 0);
                    double dmax = 0, dmaxN = 0;
                    for (std::size_t i = 0; i < r.samples.size() && i < th->points.size(); ++i) {
                        dmax = std::max(dmax, std::abs(th->points[i].y - r.samples[i].thetaDeg));
                        dmaxN = std::max(dmaxN, std::abs(-tj->points[i].x - r.samples[i].s.posNED.x));
                    }
                    T::near("θ(t): решатель − simulate6dof, макс., град", dmax, 0, 1e-12);
                    T::near("траектория: −x = север, макс., м", dmaxN, 0, 1e-12);
                    T::truth("траектория в осях геометрии: полёт вперёд — x < 0", tj->points.back().x < -40);
                    T::near("траектория: scalar = t в конце, с", tj->scalar.back(), 3, 1e-9);
                    // знак руля: плюс — задняя кромка вниз (CONTRACT), −1° — кабрирующий момент: q > 0 и θ растёт
                    const Polyline* ql = nullptr;
                    for (const auto& l : pr.lines) if (l.name == "ts:q_dps") ql = &l;
                    double qMax = -1e9, thMax = -1e9, tThMax = 0;
                    for (std::size_t i = 0; i < th->points.size(); ++i) {
                        if (th->points[i].y > thMax) { thMax = th->points[i].y; tThMax = th->points[i].x; }
                        if (ql && ql->points[i].x <= 0.7) qMax = std::max(qMax, ql->points[i].y);
                    }
                    std::printf("     ступенька руля −1° на 0.2…0.7 с: q макс. %.2f °/с, θ макс. %.3f° при %.2f с (начало %.3f°), в конце %.3f°\n",
                                qMax, thMax, tThMax, tr.alphaDeg, th->points.back().y);
                    T::truth("руль −1° (задняя кромка вверх): q > 1 °/с за время ступеньки", qMax > 1);
                    T::truth("руль −1°: θ выше начального на 0.1° и больше", thMax > tr.alphaDeg + 0.1);
                }
                T::truth("прогресс сообщался", reports > 10);
                // отмена
                cancel = true;
                const PointResult pc = solver->solvePoint(ac, fc, o, sink);
                T::truth("отмена: статус Cancelled", pc.status == Status::Cancelled);
                // ошибка формата — сообщение, не исключение
                cancel = false;
                auto ob = o;
                ob["inputs"] = "ctl:elevator=1:0,0:1";
                const PointResult pb = solver->solvePoint(ac, fc, ob, sink);
                T::truth("неверная программа: статус Error и сообщение", pb.status == Status::Error && !pb.messages.empty());
            }
        }

        VT_SECTION("Обычный самолёт против AVL без присоединённой массы (сетка 8×24, ref/avl_modes)");
        {
            // AVL по умолчанию добавляет присоединённую массу воздуха (+20 % инерции); эталон — без неё.
            // Голландский шаг и спираль зависят от ядра вихря на стыке ГО и киля у самого AVL — только печать.
            const Aircraft ac = conventional();
            FlightCondition base;
            base.airspeed = 15;
            SimOptions so;
            so.eval.viscous = false;
            so.eval.rotors = false;
            so.eval.vlm.nChord = 8;
            so.eval.vlm.nSpanWing = 24;
            so.eval.vlm.nSpanOther = 12;
            const Trim3 tr = trimLevel(ac, base, so);
            T::truth("8×24: балансировка сошлась", tr.ok);
            SimInputs in;
            in.controlsDeg["elevator"] = tr.elevDeg;
            in.extraForceBody = {tr.thrust, 0, 0};
            const auto evLon = eigenvalues(linearize(ac, base, so, in, tr.alphaDeg, true));
            const auto evLat = eigenvalues(linearize(ac, base, so, in, tr.alphaDeg, false));
            const auto ph = pickPair(evLon, true), sp = pickPair(evLon, false), dr = pickPair(evLat, false);
            double roll = 0, spiral = -1e9;
            for (const auto& l : evLat)
                if (std::abs(l.imag()) < 1e-9) {
                    if (l.real() < roll) roll = l.real();
                    if (std::abs(l.real()) < 5) spiral = l.real();
                }
            T::rel("короткопериодика σ / AVL −8.147", sp.real(), -8.147, 0.03);
            T::rel("короткопериодика ω / AVL 10.502", sp.imag(), 10.502, 0.03);
            T::rel("фугоида ω / AVL 0.7997", ph.imag(), 0.7997, 0.03);
            T::rel("крен / AVL −26.77", roll, -26.77, 0.03);
            std::printf("     без допуска (стык ГО–киль): голл. шаг %.3f%+.3fi (AVL −0.619+3.673i), спираль %+.3f (AVL +0.093); "
                        "фугоида σ %+.4f (AVL −0.0075, другая модель тяги); руль %.2f° (AVL 32×32 −6.84°)\n",
                        dr.real(), dr.imag(), spiral, ph.real(), tr.elevDeg);
        }

        VT_SECTION("Округление углов поворотных гондол в VLM (jointQuantDeg)");
        {
            const Aircraft ac = T::aircraftFromJson(T::loadJson(T::dataDir() + "/vtol_tilt_tri_rev7.4.vtol.json"));
            auto fz = [&](double tilt, double quant) {
                FlightCondition fc;
                fc.airspeed = 20;
                fc.alphaDeg = 4;
                for (const auto& r : ac.rotors) fc.rotors[r.id].tiltDeg = tilt;
                EvalOptions eo;
                eo.rotors = false;
                eo.jointQuantDeg = quant;
                return evaluateAircraft(ac, fc, eo).aero.force.z;
            };
            const double f0 = fz(0, 0), f3 = fz(3, 0), f3q = fz(3, 5), f4q = fz(4, 5), f5 = fz(5, 0);
            T::truth("без округления: гондола 3° меняет силу (тело поворачивается)", std::abs(f3 - f0) > 1e-6);
            T::near("шаг 5°: гондола 3° = 5° (округление), Н", f3q, f5, 1e-9);
            T::near("шаг 5°: гондола 4° = 5°, Н", f4q, f5, 1e-9);
        }

        VT_SECTION("Tilt-tri ред. 7.4: крейсер 20 м/с по балансировке (с винтами и обдувом)");
        {
            const Aircraft ac = T::aircraftFromJson(T::loadJson(T::dataDir() + "/vtol_tilt_tri_rev7.4.vtol.json"));
            FlightCondition fc;
            fc.airspeed = 20;
            EvalOptions eo;
            eo.rotors = true;
            eo.slipstream = true;
            // полная балансировка (6 уравнений): реактивный момент заднего винта в крейсере — момент крена,
            // продольная балансировка его не парирует (по времени крен уходит на −1.3° за 2 с)
            TrimOptions to;
            to.full6 = true;
            to.tolForce = 1e-3;
            to.tolMoment = 1e-4;
            const TrimResult tr = trimAircraft(ac, fc, eo, to);
            T::truth("балансировка сошлась", tr.converged);
            SimOptions so;
            so.eval = eo;
            so.dt = 0.02;  // ~45 мс на вычисление сил (BEMT трёх винтов в косом потоке)
            so.tEnd = 2;
            so.altitude0 = 100;
            so.stopAtGround = false;
            const SimInputs in = inputsFromTrim(fc, tr);
            const SimResult r = simulate6dof(ac, fc, stateFromTrim(fc, tr.alphaDeg), in, nullptr, nullptr, so);
            const SimSample& e = r.samples.back();
            std::printf("     2 с: V %.4f м/с, θ %.4f° (α_trim %.4f°), h %.4f м, φ %.4f°, P %.0f Вт\n", e.airspeed, e.thetaDeg,
                        tr.alphaDeg, e.height, e.phiDeg, e.electricPower);
            // отклонение от равновесия растёт из остаточной невязки балансировки (допуск trim)
            T::near("2 с: ΔV, м/с", e.airspeed - 20, 0, 0.005);
            T::near("2 с: Δθ, град", e.thetaDeg - tr.alphaDeg, 0, 0.01);
            T::near("2 с: Δh, м", e.height - 100, 0, 0.01);
            T::near("2 с: φ, град", e.phiDeg, 0, 0.01);
        }

        VT_SECTION("Решатель sim6dof: tilt-tri ред. 7.4, крейсер 20 м/с из start=trim держится");
        {
            const Aircraft ac = T::aircraftFromJson(T::loadJson(T::dataDir() + "/vtol_tilt_tri_rev7.4.vtol.json"));
            FlightCondition fc;
            fc.airspeed = 20;
            Reg reg;
            registerSolvers(reg);
            auto solver = reg.create("sim6dof");
            const std::map<std::string, std::string> o{{"dt", "0.02"}, {"tEnd", "1"}, {"height", "100"}, {"stopAtGround", "0"}};
            const PointResult pr = solver->solvePoint(ac, fc, o, ProgressSink{});
            auto sc = [&](const std::string& k) { auto it = pr.scalars.find(k); return it == pr.scalars.end() ? std::nan("") : it->second; };
            T::truth("статус Ok", pr.status == Status::Ok);
            T::truth("балансировка сошлась (допуск 0.01 Н / 0.001 Н·м)", sc("trim_converged") == 1);
            std::printf("     1 с: V %.4f м/с, θ %.4f° (α_trim %.4f°), h %.4f м, φ %.4f°, P %.0f Вт, расчётов сил %g\n",
                        sc("sim_airspeed_end_mps"), sc("sim_theta_end_deg"), sc("trim_alpha_deg"), sc("sim_height_end_m"),
                        sc("sim_phi_end_deg"), sc("sim_power_end_W"), sc("sim_evaluations"));
            T::near("1 с: ΔV, м/с", sc("sim_airspeed_end_mps") - 20, 0, 0.005);
            T::near("1 с: Δθ, град", sc("sim_theta_end_deg") - sc("trim_alpha_deg"), 0, 0.01);
            T::near("1 с: Δh, м", sc("sim_height_end_m") - 100, 0, 0.01);
            T::near("1 с: φ, град", sc("sim_phi_end_deg"), 0, 0.01);
            bool rpmLine = false;
            for (const auto& l : pr.lines) rpmLine = rpmLine || l.name.rfind("ts:rpm_", 0) == 0;
            T::truth("есть линии оборотов ts:rpm_<ротор>", rpmLine);
        }
    } catch (const std::exception& ex) {
        std::printf("FAIL | исключение: %s\n", ex.what());
        return 1;
    }
    return T::finish("test_sim6dof");
}
