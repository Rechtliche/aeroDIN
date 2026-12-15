// Геометрия винтов: положение при угле наклона, генерация лопасти по диаметру и шагу,
// сетки диска и лопастей для визуализации.
//
// Наклон: поворот hub и thrustAxisCruise вокруг оси (tiltPivot, tiltAxis) на +tiltDeg по
// правилу правой руки. При оси +y и тяге −x: 0° — тяга вперёд, 90° — вверх (+z).
// Для заднего винта ред. 7.4 (hub x 1.774, ось x 1.700) это даёт в висении z = 0.086, как на листе 16.
#pragma once
#include <vector>

#include "vtol/geom/mesh.hpp"
#include "vtol/geometry.hpp"

namespace vtol::geom {

struct RotorPose {
    Vec3 hub;          // центр диска
    Vec3 thrustAxis;   // единичный, направление силы тяги
    Vec3 inPlaneRef;   // единичный, в плоскости диска: азимут 0 (проекция −x тела; в висении — назад)
    Vec3 inPlane90;    // азимут 90° по направлению вращения
    double tiltDeg = 0;
    // Положение точки лопасти: радиус r, азимут psi (рад, по вращению от inPlaneRef).
    Vec3 diskPoint(double r, double psi) const;
};

RotorPose rotorPose(const Rotor& r, double tiltDeg);

// Распределение по лопасти. Если r.blade задан — возвращается он; иначе генерируется:
//   twist = atan(P / (2π r)) (геометрический шаг постоянный),
//   chord/R — типичная форма лопасти малого БПЛА (ДОПУЩЕНИЕ, см. rotor.cpp), профиль "NACA 4412".
// nStations — число станций от r/R = 0.15 до 1.0.
std::vector<BladeStation> bladeStations(const Rotor& r, int nStations = 25);

// Сплошность σ = B·∫c dr / (π R²) по станциям.
double solidity(const Rotor& r, const std::vector<BladeStation>& st);

// Диск (кольцо от 0.15R до R) для визуализации поля индуцированной скорости.
SurfaceMesh buildRotorDisk(const Rotor& r, double tiltDeg, int nRadial = 12, int nAzimuth = 36);
// Лопасти как поверхности профилей (для 3D-картинки). azimuthDeg — положение первой лопасти.
SurfaceMesh buildBladeSkin(const Rotor& r, double tiltDeg, double azimuthDeg = 0, int nChordPts = 16);

}  // namespace vtol::geom
