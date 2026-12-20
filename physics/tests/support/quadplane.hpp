// Квадроплан — вторая схема для тестов перехода (test_transition) и отказа по времени (test_oei_time).
#pragma once
#include <map>
#include <string>

#include "support/check.hpp"
#include "support/solver_registry.hpp"
#include "vtol/physics/aero_eval.hpp"

namespace vtol::test::qp {

inline WingSection section(double x, double y, double z, double chord, const std::string& airfoil) {
    WingSection s;
    s.leadingEdge = {x, y, z};
    s.chord = chord;
    s.airfoil.name = airfoil;
    return s;
}
inline ControlSurface control(const std::string& name, double hinge, double gs, double ga, double lim) {
    ControlSurface c;
    c.name = name;
    c.hingeChordFrac = hinge;
    c.etaStart = 0;
    c.etaEnd = 1;
    c.minDeg = -lim;
    c.maxDeg = lim;
    c.gainSym = gs;
    c.gainAnti = ga;
    return c;
}
inline Rotor rotor(const std::string& id, const Vec3& hub, const Vec3& axis, int spin, double D, double pitch, const std::string& motor) {
    Rotor r;
    r.id = id;
    r.hub = hub;
    r.thrustAxisCruise = axis;
    r.tiltPivot = hub;
    r.tiltMinDeg = r.tiltMaxDeg = 0;
    r.diameter = D;
    r.pitchInch = pitch;
    r.spin = spin;
    r.motorId = motor;
    return r;
}

// Квадроплан (вторая схема): крыло λ 8 (b 2 м, c 0,25 м) с элеронами, ГО с рулём высоты, киль с рулём
// направления; 4 подъёмных винта 12×4,5 на балках (x 0,2 и 0,86, y ±0,45), толкающий 10×7 за хвостом.
// 3,2 кг распределены (моменты инерции), ЦТ x ≈ 0,53.
inline Aircraft quadplane() {
    Aircraft ac;
    ac.name = "квадроплан (тест перехода)";
    ac.refArea = 0.5;
    ac.refChord = 0.25;
    ac.refSpan = 2.0;
    LiftingSurface w;
    w.id = "wing";
    w.role = SurfaceRole::Wing;
    w.sections = {section(0.45, 0, 0, 0.25, "NACA 2412"), section(0.45, 1.0, 0, 0.25, "NACA 2412")};
    ControlSurface ail = control("aileron", 0.75, 0, 1, 20);
    ail.etaStart = 0.6;
    w.controls.push_back(ail);
    ac.surfaces.push_back(w);
    LiftingSurface h;
    h.id = "htail";
    h.role = SurfaceRole::HorizontalTail;
    h.sections = {section(1.25, 0, 0.05, 0.16, "NACA 0012"), section(1.25, 0.35, 0.05, 0.16, "NACA 0012")};
    h.controls.push_back(control("elevator", 0.65, 1, 0, 25));
    ac.surfaces.push_back(h);
    LiftingSurface v;
    v.id = "fin";
    v.role = SurfaceRole::VerticalTail;
    v.mirrorY = false;
    v.sections = {section(1.2, 0, 0.05, 0.2, "NACA 0012"), section(1.25, 0, 0.35, 0.14, "NACA 0012")};
    v.controls.push_back(control("rudder", 0.65, 1, 0, 25));
    ac.surfaces.push_back(v);
    const Vec3 up{0, 0, 1};
    ac.rotors.push_back(rotor("lift_fr", {0.20, 0.45, 0.06}, up, 1, 0.305, 4.5, "lift"));
    ac.rotors.push_back(rotor("lift_fl", {0.20, -0.45, 0.06}, up, -1, 0.305, 4.5, "lift"));
    ac.rotors.push_back(rotor("lift_rl", {0.86, -0.45, 0.06}, up, 1, 0.305, 4.5, "lift"));
    ac.rotors.push_back(rotor("lift_rr", {0.86, 0.45, 0.06}, up, -1, 0.305, 4.5, "lift"));
    ac.rotors.push_back(rotor("pusher", {1.40, 0, 0.02}, {-1, 0, 0}, 1, 0.254, 7, "push"));
    Motor ml;
    ml.id = "lift";
    ml.kv = 700;
    Motor mp;
    mp.id = "push";
    mp.kv = 900;
    ac.motors = {ml, mp};
    Battery b;
    b.id = "4s";
    b.nominalVoltage = 14.8;
    b.maxVoltage = 16.8;
    b.minVoltage = 13.2;
    ac.batteries.push_back(b);
    ac.masses = {pointMass("нос", 0.85, {0.10, 0, 0}),          pointMass("крыло пр.", 0.35, {0.55, 0.55, 0}),
                 pointMass("крыло лев.", 0.35, {0.55, -0.55, 0}), pointMass("моторы перед.", 0.30, {0.20, 0, 0.06}),
                 pointMass("моторы задн.", 0.30, {0.86, 0, 0.06}), pointMass("хвост", 0.30, {1.30, 0, 0.08}),
                 pointMass("центр", 0.75, {0.60, 0, -0.03})};
    double m = 0, x = 0;
    for (const auto& mi : ac.masses) { m += mi.mass; x += mi.mass * mi.position.x; }
    ac.refPoint = {x / m, 0, 0};
    return ac;
}

inline physics::EvalOptions coarse() {
    std::map<std::string, std::string> o{{"nSpanWing", "8"}, {"nSpanOther", "4"}, {"nChord", "2"}, {"nPsi", "6"}, {"fields", "0"}};
    return physics::evalOptionsFrom(o, "trim");
}

}  // namespace vtol::test::qp
