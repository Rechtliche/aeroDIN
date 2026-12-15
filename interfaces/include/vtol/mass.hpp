// vtol/mass.hpp — массы, центровка, моменты инерции. Контракт v0.1. Реализует physics.
#pragma once
#include <map>
#include <string>

#include "vtol/condition.hpp"
#include "vtol/geometry.hpp"

namespace vtol {

struct MassProperties {
    double mass = 0;              // кг
    Vec3 cg;                      // м, система геометрии
    Mat3 inertia{};               // кг·м², относительно cg, оси геометрии
    double cgPercentMac = 0;      // % САХ (от носка САХ)
    std::map<std::string, double> massByGroup;  // "propulsion" -> кг
};

namespace physics {
// Учитывает поворот масс, привязанных к роторам (attachedTo), по tiltDeg из fc.rotors,
// а также выпуск шасси (группа "gear", если fc.controlsDeg["gear"] задан).
MassProperties computeMassProperties(const Aircraft& ac, const FlightCondition& fc);
}  // namespace physics

}  // namespace vtol
