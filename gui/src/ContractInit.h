// ContractInit.h — сборка структур контракта по именам полей.
// Позиционная инициализация ({a, b, c}) ломается, когда интеграция добавляет поле в середину
// структуры (например, Airfoil.polars в v0.5), поэтому в GUI структуры контракта заполняются только так.
#pragma once
#include <string>
#include <utility>

#include "vtol/condition.hpp"
#include "vtol/geometry.hpp"
#include "vtol/types.hpp"

namespace vtol::gui {

inline BodyStation station(double x, double halfWidth, double zTop, double zBottom, double chamfer) {
    BodyStation s;
    s.x = x; s.halfWidth = halfWidth; s.zTop = zTop; s.zBottom = zBottom; s.chamfer = chamfer;
    return s;
}

inline RotorState rotorState(double tiltDeg, double rpm, double thrustN, double collectiveDeg, bool enabled) {
    RotorState r;
    r.tiltDeg = tiltDeg; r.rpm = rpm; r.thrustN = thrustN; r.collectiveDeg = collectiveDeg; r.enabled = enabled;
    return r;
}

inline Sweep sweep(Sweep::Param param, std::string target, double from, double to, double step) {
    Sweep s;
    s.param = param; s.target = std::move(target); s.from = from; s.to = to; s.step = step;
    return s;
}

inline ControlSurface control(std::string name, double hingeChordFrac, double etaStart, double etaEnd, double minDeg,
                              double maxDeg, double gainSym, double gainAnti) {
    ControlSurface c;
    c.name = std::move(name); c.hingeChordFrac = hingeChordFrac; c.etaStart = etaStart; c.etaEnd = etaEnd;
    c.minDeg = minDeg; c.maxDeg = maxDeg; c.gainSym = gainSym; c.gainAnti = gainAnti;
    return c;
}

inline TiltJoint tiltJoint(Vec3 pivot, Vec3 axis, double minDeg, double maxDeg, std::string controlName) {
    TiltJoint t;
    t.pivot = pivot; t.axis = axis; t.minDeg = minDeg; t.maxDeg = maxDeg; t.controlName = std::move(controlName);
    return t;
}

inline WingSection section(Vec3 leadingEdge, double chord, double incidenceDeg, std::string airfoilName) {
    WingSection w;
    w.leadingEdge = leadingEdge; w.chord = chord; w.incidenceDeg = incidenceDeg; w.airfoil.name = std::move(airfoilName);
    return w;
}

inline Message message(Message::Level level, std::string text) {
    Message m;
    m.level = level; m.text = std::move(text);
    return m;
}

inline Wrench wrench(Vec3 force, Vec3 moment, Vec3 ref) {
    Wrench w;
    w.force = force; w.moment = moment; w.ref = ref;
    return w;
}

}  // namespace vtol::gui
