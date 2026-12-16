// Сверка с AVL 3.52 пользователя: одинаковые входные данные (файлы .avl читает core::readAvl).
// Это проверка совпадения, а не правильности метода (правильность — test_vlm, test_airfoil).
// Две таблицы: «вход как в AVL» (тела AVL: круг радиуса полутолщины) и «реальный проект» (data/*.vtol.json).
#include <fstream>
#include <map>
#include <regex>

#include "support/check.hpp"
#include "support/project_json.hpp"
#include "vtol/core/avl_io.hpp"
#include "vtol/geom/pose.hpp"
#include "vtol/geom/rotor.hpp"
#include "vtol/physics/bemt.hpp"
#include "vtol/physics/aero_eval.hpp"
#include "vtol/physics/stability.hpp"

using namespace vtol;
using namespace vtol::physics;
namespace T = vtol::test;

namespace {
std::map<std::string, double> readSt(const std::string& path) {
    std::map<std::string, double> v;
    const std::string t = T::readFile(path);
    std::regex re(R"(([A-Za-z][A-Za-z0-9']*)\s*=\s*(-?[0-9]+\.?[0-9]*(?:[eE][-+]?[0-9]+)?))");
    for (auto it = std::sregex_iterator(t.begin(), t.end(), re); it != std::sregex_iterator(); ++it) {
        const std::string k = (*it)[1];
        if (!v.count(k)) v[k] = std::stod((*it)[2]);
    }
    return v;
}

struct Row { std::string name; double ours, avl, tolRel; };

void compare(const std::string& title, const std::string& tag, const Aircraft& ac, const std::map<std::string, double>& st, bool bodies,
             const std::vector<std::pair<std::string, double>>& tol) {
    FlightCondition fc;
    fc.airspeed = 20;
    fc.alphaDeg = st.at("Alpha");
    for (const char* c : {"aileron", "elevator", "rudder"})
        if (st.count(c)) fc.controlsDeg[c] = st.at(c);
    for (const auto& r : ac.rotors) fc.rotors[r.id].tiltDeg = 0;
    EvalOptions eo;
    eo.viscous = false;
    eo.rotors = false;
    eo.vlm.bodies = bodies;
    eo.vlm.nChord = 12;
    eo.vlm.nSpanWing = 30;
    eo.vlm.nSpanOther = 16;
    AircraftEval ev = evaluateAircraft(ac, fc, eo);
    StabilityDerivatives d = computeDerivatives(ac, fc, eo, ac.refPoint, true);
    std::map<std::string, double> ours{{"CLtot", ev.pr.coeffs.CL}, {"CLa", d.CLa}, {"CYb", d.CYb}, {"Clb", d.Clb},
                                       {"Cma", d.Cma}, {"Cnb", d.Cnb}, {"CLq", d.CLq}, {"Cmq", d.Cmq}, {"Clp", d.Clp},
                                       {"Cnr", d.Cnr}, {"Clr", d.Clr}, {"Cnp", d.Cnp}, {"Xnp", d.neutralPointX}};
    VT_SECTION(title.c_str());
    for (const auto& [k, t] : tol) {
        if (!st.count(k)) { T::truth(k + ": нет в файле AVL", false); continue; }
        if (k == "Xnp") T::near(tag + ": Xnp, м", ours[k], st.at(k), t);
        else T::rel(tag + ": " + k, ours[k], st.at(k), t);
    }
}
}  // namespace

int main() {
    try {
        VT_SECTION("Одно правило наклона ротора с ядром (geom::rotorTiltDeg)");
        {
            Rotor r;
            r.id = "x";
            for (auto [lo, hi] : {std::pair{0.0, 90.0}, std::pair{-10.0, 100.0}, std::pair{15.0, 90.0}, std::pair{90.0, 0.0}}) {
                r.tiltMinDeg = lo;
                r.tiltMaxDeg = hi;
                FlightCondition none;
                char nm[160];
                std::snprintf(nm, sizeof nm, "ход [%g, %g], ротор не задан в условии", lo, hi);
                T::near(nm, physics::rotorTilt(r, none), geom::rotorTiltDeg(r, none), 0);
                for (double t : {-30.0, 0.0, 45.0, 95.0, 130.0}) {
                    FlightCondition fc;
                    fc.rotors["x"].tiltDeg = t;
                    std::snprintf(nm, sizeof nm, "ход [%g, %g], наклон %g°", lo, hi, t);
                    T::near(nm, physics::rotorTilt(r, fc), geom::rotorTiltDeg(r, fc), 0);
                }
            }
        }
        VT_SECTION("Одна лопасть с ядром: physics::defaultBladeStations = geom::bladeStations");
        {
            for (auto [d, p] : {std::pair{0.5613, 7.4}, std::pair{0.254, 4.7}, std::pair{1.2, 20.0}}) {
                Rotor r;
                r.diameter = d;
                r.pitchInch = p;
                r.blades = 2;
                for (int n : {5, 25, 40}) {
                    auto a = physics::defaultBladeStations(r, n);
                    auto b = geom::bladeStations(r, n);
                    char nm[160];
                    std::snprintf(nm, sizeof nm, "D %g м, шаг %g″, %d станций: число", d, p, n);
                    T::near(nm, double(a.size()), double(b.size()), 0);
                    double dr = 0, dc = 0, dt = 0;
                    bool sameAf = a.size() == b.size();
                    for (std::size_t i = 0; i < std::min(a.size(), b.size()); ++i) {
                        dr = std::max(dr, std::abs(a[i].rR - b[i].rR));
                        dc = std::max(dc, std::abs(a[i].chordR - b[i].chordR));
                        dt = std::max(dt, std::abs(a[i].twistDeg - b[i].twistDeg));
                        sameAf = sameAf && a[i].airfoil == b[i].airfoil;
                    }
                    std::snprintf(nm, sizeof nm, "D %g м, шаг %g″, %d станций: max |Δr/R|, |Δc/R|, |Δβ|", d, p, n);
                    T::near(nm, dr + dc + dt, 0, 1e-12);
                    std::snprintf(nm, sizeof nm, "D %g м, шаг %g″, %d станций: профиль тот же", d, p, n);
                    T::truth(nm, sameAf);
                }
            }
        }
        const std::string avl = T::dataDir() + "/avl/";
        // допуски — согласие двух реализаций VLM на одном входе; расхождения разобраны в README physics
        // Clb: до исправления нормали в граничном условии было +11 % (разбор — README physics, раздел Clβ)
        const std::vector<std::pair<std::string, double>> tolWings{
            {"CLtot", 0.03}, {"CLa", 0.02}, {"Cma", 0.03}, {"Xnp", 0.003}, {"CYb", 0.03}, {"Clb", 0.05}, {"Cnb", 0.03},
            {"CLq", 0.02}, {"Cmq", 0.02}, {"Clp", 0.02}, {"Clr", 0.03}, {"Cnr", 0.05}};
        {
            core::AvlImport im = core::readAvl(avl + "vtol.avl");
            compare("AVL vtol.avl (крыло + V, без тел), st_cl064_20ms", "без тел", im.aircraft, readSt(avl + "results/st_cl064_20ms.txt"),
                    false, tolWings);
        }
        {
            core::AvlImport im = core::readAvl(avl + "vtol_full.avl");
            // тела: в AVL — источники/диполи с подъёмной силой; у нас — теория тонкого тела (подъёмной силы
            // на цилиндрической части нет). Поэтому CLα и Xnp расходятся сильнее.
            const std::vector<std::pair<std::string, double>> tolBody{
                {"CLtot", 0.05}, {"CLa", 0.08}, {"Cma", 0.08}, {"Xnp", 0.006}, {"CYb", 0.05}, {"Clb", 0.08}, {"Cnb", 0.08}};
            compare("AVL vtol_full.avl (с телами), st_full_20", "тела AVL", im.aircraft, readSt(avl + "results/st_full_20.txt"), true,
                    tolBody);
        }
        {
            Aircraft ac = T::aircraftFromJson(T::loadJson(T::dataDir() + "/vtol_tilt_tri_rev7.4.vtol.json"));
            ac.refPoint = {0.79414, 0, 0.12238};  // как в st_full_20
            const std::vector<std::pair<std::string, double>> tolProj{
                {"CLa", 0.08}, {"Cma", 0.10}, {"Xnp", 0.008}, {"Clb", 0.08}, {"Cnb", 0.08}};
            compare("Проект ред. 7.4 (реальные тела) против st_full_20", "проект 7.4", ac, readSt(avl + "results/st_full_20.txt"), true,
                    tolProj);
        }
        {
            // Clβ крыла отдельно, 4 варианта (ref/avl_clb/README.md). Это вклад кривизны и установки — то, что
            // создаётся наклоном нормалей. В режиме SweptAxis нормаль строится как в AVL (EC×EB, amake.f) —
            // обязаны повторить AVL. Режим Surface (по умолчанию) — нормаль настоящей средней поверхности
            // (сечения повёрнуты вокруг носка, как в geom::buildLattice) — отличается от AVL физически, печатаем.
            VT_SECTION("Clβ крыла отдельно: 4 варианта против AVL (optvl 2.6)");
            const std::string dir = std::string(VTOL_PHYSICS_REF_DIR) + "/avl_clb/";
            const std::vector<std::pair<std::string, double>> var{
                {"wing_flat", -0.00003}, {"wing_flat_angle", 0.00126}, {"wing_camb_noangle", 0.00622}, {"wing", 0.00753}};
            for (const auto& [f, ref] : var) {
                const Aircraft ac = core::readAvl(dir + f + ".avl").aircraft;
                for (auto nm : {VlmOptions::NormalModel::SweptAxis, VlmOptions::NormalModel::Surface}) {
                    EvalOptions eo;
                    eo.viscous = false;
                    eo.rotors = false;
                    eo.vlm.bodies = false;
                    eo.vlm.nChord = 12;
                    eo.vlm.nSpanWing = 30;
                    eo.vlm.normalModel = nm;
                    double cl[2];
                    for (int k = 0; k < 2; ++k) {
                        FlightCondition fc;
                        fc.airspeed = 20;
                        fc.alphaDeg = 1.99;
                        fc.betaDeg = k ? 1.0 : -1.0;
                        // эталон AVL — в осях устойчивости: Cl' = Cl·cos α + Cn·sin α
                        const Coefficients c = evaluateAircraft(ac, fc, eo).pr.coeffs;
                        cl[k] = c.Cl * std::cos(deg2rad(fc.alphaDeg)) + c.Cn * std::sin(deg2rad(fc.alphaDeg));
                    }
                    const double clb = (cl[1] - cl[0]) / deg2rad(2.0);
                    if (nm == VlmOptions::NormalModel::SweptAxis)
                        T::near(f + ": Cl'β, нормаль как в AVL (SweptAxis)", clb, ref, std::max(0.03 * std::abs(ref), 3e-5));
                    else
                        T::report(true, f + ": Cl'β, нормаль поверхности (Surface), справочно", clb, ref, "", "—");
                }
            }
        }
    } catch (const std::exception& e) {
        std::printf("FAIL | исключение: %s\n", e.what());
        return 1;
    }
    return T::finish("test_avl");
}
