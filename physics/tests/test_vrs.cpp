// Вихревое кольцо (решатель "vrs") против независимых решений.
//  1) Индуктивная скорость: теория импульсов в замкнутом виде (висение, подъём, снижение — рабочее состояние
//     и ветряк, горизонтальный полёт); базовая модель Johnson (TP-2005-213477) на краях эллипса совпадает
//     с теорией импульсов.
//  2) Граница Newman et al.: при V_x = 0 начало VRS V_z = 0,74 − 1/0,74 (точно); при V_x > 0 — замкнутая
//     формула V_z = s − 1/√(V_x² + s²), s = √(0,74² − k²V_x²); выход из зоны — корень кубического
//     уравнения Johnson V_z(0,373V_z² − 0,991) = −0,74; зоны нет при V_x > 0,74/k.
//  3) Кинематика: проекции скорости на ось наклонённого ротора.
//  4) Квадрокоптер X (вторая схема): v_h = √(W/4/(2ρA)), начало VRS 0,611·v_h, замечания по спускам.
//  5) Tilt-tri ред. 7.4: начало VRS и запас к спускам из параметров ArduPilot пользователя.
#include <cmath>
#include <cstdio>

#include "support/check.hpp"
#include "support/project_json.hpp"
#include "support/solver_registry.hpp"
#include "vtol/physics/vrs.hpp"

using namespace vtol;
using namespace vtol::physics;
namespace T = vtol::test;

int main() {
    try {
        VT_SECTION("Индуктивная скорость: теория импульсов (доли v_h)");
        {
            T::near("висение V_z = 0: v = 1", vrsInducedVelocity(0, 0), 1.0, 1e-9);
            T::near("подъём V_z = 1: v = −1/2 + √(5/4)", vrsInducedVelocity(1, 0), -0.5 + std::sqrt(1.25), 1e-9);
            T::near("снижение V_z = −0,5: v = 1/4 + √(1/16 + 1)", vrsInducedVelocity(-0.5, 0), 0.25 + std::sqrt(1.0625), 1e-9);
            T::near("ветряк V_z = −3: v = 3/2 − √(9/4 − 1)", vrsInducedVelocity(-3, 0), 1.5 - std::sqrt(1.25), 1e-9);
            // горизонтальный полёт: v·√(V_x² + v²) = 1 → v² = (−V_x² + √(V_x⁴ + 4))/2
            T::near("V_x = 2: v² = (−4 + √20)/2", vrsInducedVelocity(0, 2), std::sqrt((-4 + std::sqrt(20.0)) / 2), 1e-9);
            bool e1 = false, e2 = true;
            const double vin = vrsInducedVelocity(-1.5, 0, &e1);
            vrsInducedVelocity(-0.5, 0, &e2);
            T::truth("V_z = −1,5 — внутри эллипса Johnson, V_z = −0,5 — снаружи", e1 && !e2);
            T::near("Johnson V_z = −1,5: v = −1,5·(0,373·2,25 − 0,991) + 1,5", vin, -1.5 * (0.373 * 2.25 - 0.991) + 1.5, 1e-12);
            // края эллипса при V_x = 0: эмпирика = теория импульсов (рабочее состояние и ветряк)
            T::near("край V_z = −1 (рабочее): Johnson − импульсы", vrsInducedVelocity(-1 + 1e-9, 0), 0.5 + std::sqrt(1.25), 2e-3);
            T::near("край V_z = −2 (ветряк): Johnson − импульсы", vrsInducedVelocity(-2 + 1e-9, 0), 1.0, 3e-3);
        }

        VT_SECTION("Граница VRS (Newman et al., скорость уноса следа 0,74·v_h)");
        {
            VrsCriterion c1;
            c1.k = 1;
            const VrsBand b0 = vrsBand(0, c1);
            T::truth("V_x = 0: зона есть", b0.found);
            T::near("начало V_z = 0,74 − 1/0,74", b0.onset, 0.74 - 1 / 0.74, 1e-6);
            // выход: V_z(0,373V_z² − 0,991) = −0,74 — корень кубического уравнения (Кардано, не перебор)
            {
                // 0,373z³ − 0,991z + 0,74 = 0 → z³ + pz + q = 0, тригонометрическая формула для трёх вещественных корней
                // нет: дискриминант < 0 → один вещественный корень, формула Кардано
                const double p = -0.991 / 0.373, q = 0.74 / 0.373;
                const double D = q * q / 4 + p * p * p / 27;
                const double z = std::cbrt(-q / 2 + std::sqrt(D)) + std::cbrt(-q / 2 - std::sqrt(D));
                T::near("выход V_z: корень Кардано", b0.exit, z, 1e-6);
            }
            VrsCriterion c;  // k = 0,65
            for (double x : {0.3, 0.6, 0.9, 1.1}) {
                const double s = std::sqrt(0.74 * 0.74 - c.k * c.k * x * x);
                const double ref = s - 1 / std::sqrt(x * x + s * s);
                const VrsBand b = vrsBand(x, c);
                char w[96];
                std::snprintf(w, sizeof w, "k 0,65, V_x = %.1f: начало V_z (замкнутая формула)", x);
                T::truth(std::string(w) + " — зона есть", b.found);
                T::near(w, b.onset, ref, 1e-6);
            }
            T::truth("k 0,65: при V_x = 0,74/0,65 + 0,01 зоны нет", !vrsBand(0.74 / 0.65 + 0.01, c).found);
            T::truth("k 1: при V_x = 0,75 зоны нет", !vrsBand(0.75, c1).found);
            T::truth("подъём не VRS", !vrsInside(0.3, 0, c));
        }

        VT_SECTION("Кинематика: ось ротора и потока");
        {
            const RotorVrs r = rotorVrsCheck("t", 10, 1.225, 0.3, {0, 0, 1}, vrsAirVelocity(3, 2, 0));
            T::near("ось вверх, 3 м/с вперёд, 2 м/с вниз: V_z = −2", r.Vz, -2, 1e-12);
            T::near("V_x = 3", r.Vx, 3, 1e-12);
            const RotorVrs p = rotorVrsCheck("t", 10, 1.225, 0.3, {0, 0, 1}, vrsAirVelocity(0, 2, 30));
            T::near("тангаж 30°, снижение 2 м/с: V_z = −2 cos 30°", p.Vz, -2 * std::cos(deg2rad(30)), 1e-12);
            T::near("V_x = 2 sin 30°", p.Vx, 1, 1e-12);
            T::near("v_h = √(T/(2ρA))", r.vh, std::sqrt(10 / (2 * 1.225 * kPi * 0.0225)), 1e-12);
        }

        VT_SECTION("Квадрокоптер X 1,5 кг (вторая схема)");
        {
            const Aircraft ac = T::quadX();
            FlightCondition fc;
            fc.label = "снижение";
            const PointResult pr = T::run("vrs", ac, fc, {});
            T::truth("статус Ok", pr.status == Status::Ok);
            const double W = 1.5 * 9.80665, A = kPi * 0.127 * 0.127, rho = fc.atm.rho;
            const double vh = std::sqrt(W / 4 / (2 * rho * A));
            T::rel("v_h ротора fr = √(W/4/(2ρA))", T::scalar(pr, "vrs_vh_fr_mps"), vh, 0.01);
            T::rel("начало VRS вертикально = 0,6114·v_h", T::scalar(pr, "vrs_onset_vertical_mps"), (1 / 0.74 - 0.74) * vh, 0.01);
            T::rel("выход вертикально = 1,9209·v_h", T::scalar(pr, "vrs_exit_vertical_mps"), 1.92085 * vh, 0.01);
            T::rel("зоны нет при горизонтальной скорости > 0,74/0,65·v_h", T::scalar(pr, "vrs_free_above_horizontal_mps"),
                   0.74 / 0.65 * vh, 0.01);
            std::printf("     v_h %.2f м/с, начало VRS %.2f м/с; спуск ArduPilot по умолчанию 2,5 м/с\n", vh,
                        T::scalar(pr, "vrs_onset_vertical_mps"));
            T::rel("раннее начало (Yeates) = 0,23·v_h", T::scalar(pr, "vrs_onset_vertical_early_mps"), 0.23 * vh, 0.01);
            DesignFinding::Severity sev{};
            // 2,5 м/с: больше раннего начала 1,25 м/с, меньше Newman 3,33 м/с — предупреждение, не критично
            T::truth("спуск 2,5 м/с при начале 3,3 м/с: Warning vortex_ring_risk",
                     T::hasFinding(pr, "vortex_ring_risk", &sev) && sev == DesignFinding::Severity::Warning);
            const PointResult slow = T::run("vrs", ac, fc, {{"pilotSpdDn", "1"}, {"wpSpdDn", "1"}});
            T::truth("спуски 1 м/с (< 0,23·v_h): замечания нет", !T::hasFinding(slow, "vortex_ring_risk"));
            const PointResult early = T::run("vrs", ac, fc, {{"descentRate", "2"}});
            T::truth("снижение 2 м/с: в ранней зоне, не в зоне Newman",
                     T::scalar(early, "vrs_inside_early") == 1 && T::scalar(early, "vrs_inside") == 0);
            FlightCondition f4 = fc;
            f4.airspeed = 0.7 * vh;
            const PointResult e4 = T::run("vrs", ac, f4, {{"descentRate", "2"}});
            T::truth("2 м/с вниз при 0,7·v_h вперёд (> 0,67·v_h): вне ранней зоны", T::scalar(e4, "vrs_inside_early") == 0);
            const PointResult in = T::run("vrs", ac, fc, {{"descentRate", "4"}});
            T::truth("снижение 4 м/с вертикально: в VRS", T::scalar(in, "vrs_inside") == 1);
            T::truth("снижение 4 м/с: Critical vortex_ring_risk",
                     T::hasFinding(in, "vortex_ring_risk", &sev) && sev == DesignFinding::Severity::Critical);
            FlightCondition fwd = fc;
            fwd.airspeed = 7;
            const PointResult out = T::run("vrs", ac, fwd, {{"descentRate", "4"}});
            T::truth("4 м/с вниз при 7 м/с вперёд (> 1,14·v_h): не VRS", T::scalar(out, "vrs_inside") == 0);
            const auto& onset = pr.lines.front();
            T::truth("линия границы vrs_boundary_onset не пустая", onset.name == "vrs_boundary_onset" && onset.points.size() > 5);
        }

        VT_SECTION("Tilt-tri ред. 7.4: висение, спуски из VTOL_rev7_ArduPilot.param");
        {
            const Aircraft ac = T::aircraftFromJson(T::loadJson(T::dataDir() + "/vtol_tilt_tri_rev7.4.vtol.json"));
            FlightCondition fc;
            fc.label = "висение";
            for (const auto& r : ac.rotors) fc.rotors[r.id].tiltDeg = 90;
            // в param: Q_LAND_FINAL_SPD 0,4; Q_WP_SPD_DN и Q_PILOT_SPD_DN не заданы — по умолчанию 1,5 и 2,5
            const PointResult pr = T::run("vrs", ac, fc, {{"landFinalSpd", "0.4"}});
            T::truth("статус Ok", pr.status == Status::Ok);
            double sumT = 0;
            for (const auto& r : ac.rotors) sumT += T::scalar(pr, "vrs_thrust_hover_" + r.id + "_N");
            T::rel("ΣT висения ≈ W (вертикальная сила планера мала)", sumT, T::scalar(pr, "mass_kg") * 9.80665, 0.03);
            double vhMin = 1e9;
            for (const auto& r : ac.rotors) {
                const double T0 = T::scalar(pr, "vrs_thrust_hover_" + r.id + "_N");
                const double vh = std::sqrt(T0 / (2 * 1.225 * kPi * 0.25 * r.diameter * r.diameter));
                T::rel("v_h " + r.id + " = √(T/(2ρA))", T::scalar(pr, "vrs_vh_" + r.id + "_mps"), vh, 1e-9);
                vhMin = std::min(vhMin, vh);
            }
            const double onset = T::scalar(pr, "vrs_onset_vertical_mps");
            T::rel("начало VRS = 0,6114·min v_h (первым входит самый слабый винт)", onset, (1 / 0.74 - 0.74) * vhMin, 0.01);
            T::rel("раннее начало = 0,23·min v_h", T::scalar(pr, "vrs_onset_vertical_early_mps"), 0.23 * vhMin, 0.01);
            std::printf("     начало VRS: раннее %.2f м/с, Newman %.2f м/с; запас к 2,5 м/с ×%.2f…×%.2f\n",
                        T::scalar(pr, "vrs_onset_vertical_early_mps"), onset, T::scalar(pr, "vrs_margin_vertical_early"),
                        T::scalar(pr, "vrs_margin_vertical"));
            DesignFinding::Severity sev{};
            T::truth("спуск 2,5 м/с ≥ раннего начала 2,19 м/с: Warning vortex_ring_risk",
                     T::hasFinding(pr, "vortex_ring_risk", &sev) && sev == DesignFinding::Severity::Warning);
            const PointResult slow = T::run("vrs", ac, fc, {{"landFinalSpd", "0.4"}, {"pilotSpdDn", "1.5"}});
            T::truth("Q_PILOT_SPD_DN 1,5 м/с: замечания нет", !T::hasFinding(slow, "vortex_ring_risk"));
        }
    } catch (const std::exception& ex) {
        std::printf("FAIL | исключение: %s\n", ex.what());
        return 1;
    }
    return T::finish("test_vrs");
}
