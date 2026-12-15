// Массы, ЦТ, моменты инерции: аналитика, развесовка AVL и чертежи (лист 18).
#include <fstream>
#include <sstream>

#include "support/check.hpp"
#include "support/project_json.hpp"
#include "vtol/mass.hpp"

using namespace vtol;
using namespace vtol::physics;
namespace T = vtol::test;

namespace {
// поворот точки p вокруг оси (pivot, axis) на угол a — независимая от mass.cpp реализация (Родригес)
Vec3 rot(const Vec3& p, const Vec3& pivot, Vec3 ax, double a) {
    ax = ax.normalized();
    const Vec3 v = p - pivot;
    return pivot + v * std::cos(a) + ax.cross(v) * std::sin(a) + ax * (ax.dot(v) * (1 - std::cos(a)));
}
}  // namespace

int main() {
    try {
        VT_SECTION("Аналитика");
        {
            Aircraft ac;
            MassItem a; a.name = "a"; a.mass = 2; a.position = {0, 0, 0};
            MassItem b; b.name = "b"; b.mass = 1; b.position = {3, 0, 0}; b.count = 2;
            ac.masses = {a, b};
            MassProperties mp = computeMassProperties(ac, {});
            T::near("2 кг в 0 + 2×1 кг в x=3: масса", mp.mass, 4, 1e-12);
            T::near("ЦТ x", mp.cg.x, 1.5, 1e-12);
            // Iyy = Σ m (x − xc)² = 2·1.5² + 2·1.5² = 9; Ixx = 0
            T::near("Iyy относительно ЦТ", mp.inertia[1][1], 9, 1e-12);
            T::near("Izz относительно ЦТ", mp.inertia[2][2], 9, 1e-12);
            T::near("Ixx", mp.inertia[0][0], 0, 1e-12);
            // count = 0 — штуки нет (правило core, контракт): ни масса, ни ЦТ, ни своя инерция не меняются
            {
                Aircraft z = ac;
                MassItem none; none.name = "нет"; none.mass = 5; none.position = {10, 0, 0}; none.count = 0;
                none.inertiaOwn = Mat3{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
                z.masses.push_back(none);
                MassProperties mz = computeMassProperties(z, {});
                T::near("count = 0: масса не меняется", mz.mass, 4, 1e-12);
                T::near("count = 0: ЦТ x не меняется", mz.cg.x, 1.5, 1e-12);
                T::near("count = 0: Iyy не меняется", mz.inertia[1][1], 9, 1e-12);
            }
            // произведение инерции: Ixz = −Σ m x z (знак тензора)
            Aircraft c;
            MassItem p; p.mass = 1; p.position = {1, 0, 1};
            MassItem q; q.mass = 1; q.position = {-1, 0, -1};
            c.masses = {p, q};
            MassProperties mc = computeMassProperties(c, {});
            T::near("тензор: I_xz = −Σ m x z", mc.inertia[0][2], -2, 1e-12);
            T::near("тензор симметричен", mc.inertia[2][0], mc.inertia[0][2], 1e-15);
        }
        {
            // собственный тензор стержня вдоль x, привязан к ротору с осью наклона y: при 90° стержень вдоль z
            Aircraft ac;
            Rotor r; r.id = "r"; r.hub = {0, 0, 0}; r.tiltPivot = {0, 0, 0}; r.tiltAxis = {0, 1, 0}; r.tiltMinDeg = 0; r.tiltMaxDeg = 90;
            ac.rotors = {r};
            MassItem m; m.mass = 1; m.position = {-0.5, 0, 0}; m.attachedTo = "rotor:r";
            Mat3 I{}; I[1][1] = 0.1; I[2][2] = 0.1;  // стержень вдоль x
            m.inertiaOwn = I;
            ac.masses = {m};
            FlightCondition fc;
            fc.rotors["r"].tiltDeg = 90;
            MassProperties mp = computeMassProperties(ac, fc);
            const Vec3 e = rot({-0.5, 0, 0}, {0, 0, 0}, {0, 1, 0}, deg2rad(90));
            T::near("поворот с ротором 90°: x", mp.cg.x, e.x, 1e-12);
            T::near("поворот с ротором 90°: z", mp.cg.z, e.z, 1e-12);
            T::near("собственный тензор повёрнут: Ixx (стержень вдоль z)", mp.inertia[0][0], 0.1, 1e-12);
            T::near("собственный тензор повёрнут: Izz", mp.inertia[2][2], 0.0, 1e-12);
        }

        VT_SECTION("Развесовка AVL vtol.mass (ред. 7.2)");
        {
            std::ifstream f(T::dataDir() + "/avl/vtol.mass");
            std::string line;
            Aircraft ac;
            while (std::getline(f, line)) {
                if (line.empty() || line[0] == '#') continue;
                std::istringstream is(line);
                double m, x, y, z;
                if (is >> m >> x >> y >> z) {
                    MassItem it; it.mass = m; it.position = {x, y, z};
                    ac.masses.push_back(it);
                }
            }
            MassProperties mp = computeMassProperties(ac, {});
            T::near("число строк", static_cast<double>(ac.masses.size()), 234, 0);
            // AVL (README_AVL, run-case): масса 16.625 кг, X_cg 0.7941, Z_cg = Zref 0.1224
            T::near("масса, кг (AVL 16.625)", mp.mass, 16.625, 0.0005);
            T::near("x ЦТ, м (AVL 0.7941)", mp.cg.x, 0.7941, 0.0005);
            T::near("z ЦТ, м (AVL Zref 0.1224)", mp.cg.z, 0.1224, 0.0005);
            T::near("y ЦТ (строка 164: 1 г в y −0.026)", mp.cg.y, 0, 1e-5);
        }

        VT_SECTION("Проект ред. 7.4 (data/*.vtol.json) против листа 18");
        {
            Aircraft ac = T::aircraftFromJson(T::loadJson(T::dataDir() + "/vtol_tilt_tri_rev7.4.vtol.json"));
            FlightCondition cruise;
            for (const auto& r : ac.rotors) cruise.rotors[r.id].tiltDeg = 0;
            MassProperties mp = computeMassProperties(ac, cruise);
            T::near("масса, кг (лист 18: 16.68)", mp.mass, 16.68, 0.005);
            T::near("x ЦТ, м (лист 18: 0.7945)", mp.cg.x, 0.7945, 0.001);
            T::near("ЦТ, % САХ (лист 18: 24.5)", mp.cgPercentMac, 24.5, 0.3);
            T::within("z ЦТ, м (AVL 0.1224; в reference проекта 0.132 — расхождение 10 мм, уточнить)", mp.cg.z, 0.115, 0.135);
            T::near("y ЦТ (строка 164: 1 г в y −0.026)", mp.cg.y, 0, 1e-5);
            T::near("группа battery, кг", mp.massByGroup["battery"], 3.51, 1e-9);
            T::near("группа payload, кг", mp.massByGroup["payload"], 3.0, 1e-9);
            T::within("группа gear, кг (лист 18: шасси 0.96)", mp.massByGroup["gear"], 0.75, 1.0);
            // моменты инерции: физичность (положительны, неравенство треугольника)
            const double Ixx = mp.inertia[0][0], Iyy = mp.inertia[1][1], Izz = mp.inertia[2][2];
            T::truth("Ixx, Iyy, Izz > 0", Ixx > 0 && Iyy > 0 && Izz > 0);
            T::truth("неравенство треугольника Ixx + Iyy ≥ Izz и т. д.", Ixx + Iyy >= Izz && Iyy + Izz >= Ixx && Ixx + Izz >= Iyy);
            T::near("Ixy ≈ 0 (почти симметрично)", mp.inertia[0][1], 0, 1e-4);

            // выпуск шасси 135°: ЦТ вперёд и вниз (лист 18: −4 мм по x)
            FlightCondition g = cruise;
            g.controlsDeg["gear"] = 135;
            MassProperties mg = computeMassProperties(ac, g);
            T::within("выпуск шасси: Δx ЦТ, мм (лист 18: −4)", (mg.cg.x - mp.cg.x) * 1000, -5, -1);
            T::truth("выпуск шасси: ЦТ ниже", mg.cg.z < mp.cg.z);
            T::near("выпуск шасси: масса не меняется", mg.mass, mp.mass, 1e-12);

            // висение: передние винты 90°, задний 90° — ожидаемый сдвиг по независимому повороту
            FlightCondition h;
            for (const auto& r : ac.rotors) h.rotors[r.id].tiltDeg = 90;
            MassProperties mh = computeMassProperties(ac, h);
            double dx = 0, dz = 0;
            for (const auto& it : ac.masses) {
                if (it.attachedTo.rfind("rotor:", 0) != 0) continue;
                const std::string id = it.attachedTo.substr(6);
                for (const auto& r : ac.rotors)
                    if (r.id == id) {
                        const Vec3 p2 = rot(it.position, r.tiltPivot, r.tiltAxis, deg2rad(90));
                        dx += it.mass * it.count * (p2.x - it.position.x);
                        dz += it.mass * it.count * (p2.z - it.position.z);
                    }
            }
            T::near("висение: Δx ЦТ = Σ m Δx / M", mh.cg.x - mp.cg.x, dx / mp.mass, 1e-9);
            T::near("висение: Δz ЦТ = Σ m Δz / M", mh.cg.z - mp.cg.z, dz / mp.mass, 1e-9);
            T::within("висение: Δx ЦТ, мм (моторы уходят к оси)", (mh.cg.x - mp.cg.x) * 1000, 0.5, 6);
        }
    } catch (const std::exception& e) {
        std::printf("FAIL | исключение: %s\n", e.what());
        return 1;
    }
    return T::finish("test_mass");
}
