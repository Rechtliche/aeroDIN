// benchmarks_test — решатели через публичный контракт (реестр, ISolver, опции-строки) на
// независимых эталонах tests/benchmarks/*.json. Модульные тесты physics проверяют методы через
// внутренний API; этот тест ловит ошибки в связке «опции → решатель → результат», которыми
// пользуются ядро, CLI и GUI.
//
//   isa.json            — Atmosphere::isa (ядро) против ISO 2533, ρ ±0,05 %
//   thin_airfoil.json   — panel2d, viscous=0: αL0 ±0,3°, Cm_c/4 ±0,01 (теория тонкого профиля)
//   lifting_surface.json— vlm (nChord 8) и llt (Вайсингер) на сетке по умолчанию 30 полос, ±3 %,
//                         и убывание ошибки при удвоении полос
//   llt.json            — тренд VLM к Прандтлю: 0 < (LLT − VLM)/LLT < 0,025 при λ ≥ 20
//   momentum.json       — bemt в висении: P ≥ P_идеал·(1 − 0,02), FM в 0,5–0,8
#include <cmath>
#include <cstdio>
#include <exception>
#include <map>
#include <string>
#include <vector>

#include "vtol/core/engine_impl.hpp"
#include "vtol/core/json.hpp"
#include "vtol/solver.hpp"

using namespace vtol;
using vtol::core::Json;

namespace {

constexpr double kPi = 3.14159265358979323846;
int nChecks = 0, nFail = 0;

void check(bool ok, const std::string& name, double ours = NAN, double ref = NAN, const char* tol = "") {
    ++nChecks;
    if (!ok) ++nFail;
    if (std::isnan(ours))
        std::printf("%-4s | %s\n", ok ? "OK" : "FAIL", name.c_str());
    else if (std::isnan(ref))
        std::printf("%-4s | %-70s | %12.6g | %s\n", ok ? "OK" : "FAIL", name.c_str(), ours, tol);
    else
        std::printf("%-4s | %-70s | %12.6g | %12.6g | %+8.3f%% | %s\n", ok ? "OK" : "FAIL", name.c_str(), ours, ref,
                    ref != 0 ? 100 * (ours / ref - 1) : 0.0, tol);
}
void rel(const std::string& name, double ours, double ref, double tol) {
    char t[32];
    std::snprintf(t, sizeof t, "±%g%%", tol * 100);
    check(std::isfinite(ours) && std::abs(ours / ref - 1) <= tol, name, ours, ref, t);
}
void absd(const std::string& name, double ours, double ref, double tol) {
    char t[32];
    std::snprintf(t, sizeof t, "±%g", tol);
    check(std::isfinite(ours) && std::abs(ours - ref) <= tol, name, ours, ref, t);
}

Json bench(const std::string& name) { return Json::loadFile(std::string(VTOL_BENCH_DIR) + "/" + name); }

PointResult run(const core::Registry& reg, const std::string& id, const Aircraft& ac, const FlightCondition& fc,
                const std::map<std::string, std::string>& o) {
    auto s = reg.create(id);
    if (!s) {
        PointResult pr;
        pr.status = Status::Error;
        return pr;
    }
    ProgressSink sink;
    return s->solvePoint(ac, fc, o, sink);
}

WingSection section(double x, double y, double chord) {
    WingSection s;
    s.leadingEdge = {x, y, 0};
    s.chord = chord;
    s.airfoil.name = "NACA 0012";
    return s;
}

// Трапециевидное крыло без стреловидности по линии 1/4 хорд, размах b = 2, площадь S = b²/λ.
Aircraft trapezoidWing(double AR, double taper) {
    const double b = 2.0, S = b * b / AR, cr = 2 * S / (b * (1 + taper)), ct = cr * taper;
    Aircraft ac;
    ac.name = "крыло эталона";
    ac.configuration = "conventional";
    ac.refArea = S;
    ac.refSpan = b;
    ac.refChord = S / b;
    ac.refPoint = {0.25 * cr, 0, 0};
    LiftingSurface w;
    w.id = "wing";
    w.role = SurfaceRole::Wing;
    w.mirrorY = true;
    w.sections = {section(0, 0, cr), section(0.25 * (cr - ct), b / 2, ct)};
    ac.surfaces.push_back(w);
    return ac;
}

void testIsa() {
    std::printf("\n## isa.json — Atmosphere::isa (ядро) против ISO 2533\n");
    const Json j = bench("isa.json");
    const double tol = j.at("tolerance").value("rho_rel", 0.0005);
    for (const auto& c : j.at("cases").asArray()) {
        const double h = c.at("h_m").asNumber();
        rel("ρ при h = " + std::to_string(static_cast<int>(h)) + " м", Atmosphere::isa(h).rho, c.at("rho").asNumber(), tol);
    }
}

void testThinAirfoil(const core::Registry& reg) {
    std::printf("\n## thin_airfoil.json — panel2d, viscous=0\n");
    const Json j = bench("thin_airfoil.json");
    const double tA = j.at("tolerance").value("alphaL0Deg_abs", 0.3), tM = j.at("tolerance").value("Cm_c4_abs", 0.01);
    Aircraft none;
    for (const auto& c : j.at("cases").asArray()) {
        const std::string af = c.at("airfoil").asString();
        const std::map<std::string, std::string> o{{"airfoil", af}, {"viscous", "0"}, {"panels", "400"}};
        FlightCondition f0, f4;
        f0.airspeed = f4.airspeed = 20;
        f0.alphaDeg = 0;
        f4.alphaDeg = 4;
        const PointResult r0 = run(reg, "panel2d", none, f0, o), r4 = run(reg, "panel2d", none, f4, o);
        check(r0.status == Status::Ok && r4.status == Status::Ok, af + ": panel2d статус Ok");
        const double slope = (r4.coeffs.CL - r0.coeffs.CL) / 4.0;  // на градус
        const double aL0 = -r0.coeffs.CL / slope;
        absd(af + ": αL0, °", aL0, c.at("alphaL0Deg").asNumber(), tA);
        absd(af + ": Cm_c/4 при α = 0", r0.coeffs.Cm, c.at("Cm_c4").asNumber(), tM);
        // невязкий CLα толстого профиля выше 2π примерно на 0,8·t/c (thin_airfoil.json, use)
        const double tc = std::stoi(af.substr(af.size() - 2)) / 100.0;
        const double a2pi = slope * 180 / kPi / c.at("CLalpha_perRad").asNumber();
        char nm[160];
        std::snprintf(nm, sizeof nm, "%s: CLα/2π = %.4f в 1 … 1 + 1,2·t/c (t/c %.2f)", af.c_str(), a2pi, tc);
        check(a2pi >= 1.0 && a2pi <= 1 + 1.2 * tc, nm);
    }
}

void testLiftingSurface(const core::Registry& reg) {
    std::printf("\n## lifting_surface.json — vlm и llt через реестр, viscous=0, bodies=0\n");
    const Json j = bench("lifting_surface.json");
    const double tol = j.at("tolerance").value("CLalpha_rel_default_grid", 0.03);
    const Json l = bench("llt.json");
    for (const auto& c : j.at("cases").asArray()) {
        const std::string pf = c.at("planform").asString();
        if (pf == "elliptic") continue;  // эллиптический план — в physics/tests/test_vlm.cpp
        const double AR = c.at("AR").asNumber();
        if (AR != 4 && AR != 8 && AR != 20) continue;  // выборка по λ: время теста
        const double taper = c.value("taper", 1.0);
        const Aircraft ac = trapezoidWing(AR, taper);
        FlightCondition fc;
        fc.airspeed = 20;
        fc.alphaDeg = 4;
        for (const char* id : {"vlm", "llt"}) {
            const bool isLlt = std::string(id) == "llt";
            const double ref = c.at(isLlt ? "CLalpha_Weissinger_perRad" : "CLalpha_perRad").asNumber();
            auto slope = [&](int ns) {
                std::map<std::string, std::string> o{{"viscous", "0"}, {"bodies", "0"}, {"fields", "0"},
                                                     {"nSpanWing", std::to_string(ns)}};
                if (!isLlt) o["nChord"] = "8";
                const PointResult r = run(reg, id, ac, fc, o);
                return r.status == Status::Ok ? r.coeffs.CL / (4 * kPi / 180) : NAN;
            };
            const double a30 = slope(30), a60 = slope(60);
            char nm[160];
            std::snprintf(nm, sizeof nm, "%s %s λ%g: CLα, рад⁻¹, 30 полос (по умолчанию)", id, pf.c_str(), AR);
            rel(nm, a30, ref, tol);
            const double e30 = std::abs(a30 / ref - 1), e60 = std::abs(a60 / ref - 1);
            const double floor = c.value("uncertainty_perRad", 0.015) / ref;
            std::snprintf(nm, sizeof nm, "%s %s λ%g: ошибка 30→60 полос %.4f→%.4f убывает или ≤ %.4f", id, pf.c_str(), AR,
                          e30, e60, floor);
            check(e60 <= e30 || e60 <= floor, nm);
            // тренд к Прандтлю при большом λ (llt.json): 0 < (LLT − VLM)/LLT < 0,025
            if (!isLlt && AR >= 20)
                for (const auto& p : l.at("cases").asArray())
                    if (p.at("planform").asString() == pf && p.at("AR").asNumber() == AR) {
                        const double pr = p.at("CLalpha_perRad").asNumber(), d = (pr - a60) / pr;
                        std::snprintf(nm, sizeof nm, "vlm %s λ%g: (Прандтль − VLM)/Прандтль = %.4f в (0; 0,025)", pf.c_str(),
                                      AR, d);
                        check(d > 0 && d < 0.025, nm);
                    }
        }
    }
}

void testMomentum(const core::Registry& reg) {
    std::printf("\n## momentum.json — bemt в висении против теории идеального диска\n");
    const Json j = bench("momentum.json");
    const double lim = j.at("tolerance").value("P_ideal_limit_rel", 0.02);
    const auto& fmr = j.at("tolerance").at("FM_range");
    const double fmLo = fmr[0].asNumber(), fmHi = fmr[1].asNumber();
    for (const auto& c : j.at("cases").asArray()) {
        const double D = c.at("diameter_m").asNumber(), T = c.at("thrust_N").asNumber();
        Aircraft ac;
        ac.name = "винт эталона";
        ac.refArea = 1;
        ac.refSpan = 1;
        ac.refChord = 1;
        Rotor r;
        r.id = "r";
        r.role = RotorRole::Lift;
        r.hub = {0, 0, 0};
        r.thrustAxisCruise = {0, 0, 1};
        r.tiltPivot = r.hub;
        r.tiltMinDeg = r.tiltMaxDeg = 0;
        r.diameter = D;
        r.pitchInch = D / 0.0254 / 3;  // шаг/диаметр ≈ 0,33, как у винтов 22×7,4
        r.spin = 1;
        ac.rotors.push_back(r);
        FlightCondition fc;
        fc.airspeed = 0;
        fc.atm.rho = c.at("rho").asNumber();
        fc.rotors["r"].thrustN = T;
        const PointResult pr = run(reg, "bemt", ac, fc, {});
        char nm[160];
        std::snprintf(nm, sizeof nm, "D %.4f м, T %g Н: bemt статус Ok и есть результат ротора", D, T);
        const bool ok = pr.status == Status::Ok && !pr.rotors.empty();
        check(ok, nm);
        if (!ok) continue;
        const RotorResult& rr = pr.rotors.front();
        const double Pid = c.at("Pideal_hover_W").asNumber();
        std::snprintf(nm, sizeof nm, "D %.4f м: тяга = заданной", D);
        rel(nm, rr.thrust, T, 0.01);
        std::snprintf(nm, sizeof nm, "D %.4f м: P_вала ≥ P_идеал·(1 − %g)", D, lim);
        check(rr.power >= Pid * (1 - lim), nm, rr.power, Pid, "нижняя граница");
        const double fm = Pid / rr.power;
        std::snprintf(nm, sizeof nm, "D %.4f м: FM = P_идеал/P = %.3f в %g–%g", D, fm, fmLo, fmHi);
        check(fm >= fmLo && fm <= fmHi, nm);
    }
}

}  // namespace

int main() {
    try {
        core::Registry reg;
        physics::registerSolvers(reg);
        for (const char* id : {"panel2d", "vlm", "llt", "bemt"}) check(reg.has(id), std::string("решатель ") + id + " зарегистрирован");
        testIsa();
        testThinAirfoil(reg);
        testLiftingSurface(reg);
        testMomentum(reg);
    } catch (const std::exception& e) {
        std::printf("FAIL | исключение: %s\n", e.what());
        ++nFail;
    }
    std::printf("\nbenchmarks_test: %d проверок, %d не прошли\n", nChecks, nFail);
    return nFail == 0 ? 0 : 1;
}
