// Положение подвижных частей аппарата в рабочей точке (контракт v0.3):
//  * поверхность с TiltJoint (tilt-wing, поворотный стабилизатор) — угол из controlsDeg[controlName];
//  * тело с TiltJoint — то же; тело с tiltWithRotor — угол наклона этого ротора (RotorState::tiltDeg);
//  * ротор — rotorPose (rotor.hpp).
// Угол ограничивается minDeg..maxDeg. Нет записи в controlsDeg — угол 0 (положение из файла).
#pragma once
#include <string>

#include "vtol/condition.hpp"
#include "vtol/geom/mesh.hpp"
#include "vtol/geometry.hpp"

namespace vtol::geom {

double jointAngleDeg(const TiltJoint& j, const FlightCondition& fc);
Transform jointTransform(const TiltJoint& j, double angleDeg);

// Угол наклона ротора в точке: RotorState::tiltDeg, ограниченный tiltMinDeg..tiltMaxDeg; нет записи — 0
// (тоже с ограничением). Одно правило для геометрии (bodyPose) и масс (rotor:<id>).
double rotorTiltDeg(const Rotor& r, const FlightCondition& fc);
Transform rotorTransform(const Rotor& r, const FlightCondition& fc);

Transform surfacePose(const LiftingSurface& s, const FlightCondition& fc);
Transform bodyPose(const Body& b, const Aircraft& ac, const FlightCondition& fc);

// Применить преобразование к решётке (углы, вихри, контрольные точки, нормали, полосы).
void transformLattice(VortexLattice& lat, const Transform& T, int surfaceIndex = -1);

}  // namespace vtol::geom
