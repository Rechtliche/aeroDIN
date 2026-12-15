// MeshBuilder.h — сетки для 3D-просмотра: геометрия из модели Aircraft и импорт STL.
// Это сетки ПРЕДПРОСМОТРА (для GUI), не расчётные: расчётные сетки строит ядро.
#pragma once
#include <QString>
#include <array>
#include <map>
#include <string>
#include <vector>

#include "vtol/condition.hpp"
#include "vtol/geometry.hpp"
#include "vtol/results.hpp"

namespace vtol::gui {

// Точки профиля в долях хорды, обход Selig. Поддержка «NACA xxxx» (4 цифры); иначе — NACA 0012.
std::vector<std::array<double, 2>> nacaCoords(const std::string& name, int nPerSide = 40);
std::vector<std::array<double, 2>> airfoilCoords(const Airfoil& af, int nPerSide = 40);

// Поворот вектора v вокруг единичной оси k на угол a (рад), формула Родрига.
Vec3 rotate(const Vec3& v, const Vec3& k, double a);

// Положение втулки и ось тяги винта при заданном наклоне (градусы).
void rotorPose(const Rotor& r, double tiltDeg, Vec3& hub, Vec3& axis);

// Поворот точек сетки вокруг оси узла (TiltJoint, ротор) на угол, градусы.
void rotateMesh(FieldMesh& m, const Vec3& pivot, const Vec3& axis, double deg);

// Поверхность: обе половины (если mirrorY). pointScalars: "x/c", "upper" (1/0), "eta" (доля полуразмаха).
// tiltDeg — угол поворотного узла поверхности (если есть s.tilt).
FieldMesh surfaceMesh(const LiftingSurface& s, double tiltDeg = 0);
// Тело любой формы сечения (SectionShape); без поворота.
FieldMesh bodyMesh(const Body& b);
// Диск винта (и кольцо, если ducted); pointScalars: "r/R".
FieldMesh rotorDisc(const Rotor& r, double tiltDeg);

// Имя слоя 3D для элемента из DesignFinding::where ("surface:wing" → "wing", "rotor:x" → "rotor:x").
std::string meshNameFor(const std::string& where);

// Все узлы аппарата в положении рабочей точки fc (наклоны роторов, поворотные поверхности и тела).
// fc == nullptr — все узлы в положении min (крейсер).
std::vector<FieldMesh> aircraftMeshes(const Aircraft& ac, const FlightCondition* fc = nullptr);

// Триангулированный «суп» из STL: 9 float на треугольник.
struct StlMesh {
    std::vector<float> xyz;
    QString error;
    float bboxMin[3]{}, bboxMax[3]{};
    size_t triangles() const { return xyz.size() / 9; }
};
// scale: множитель координат (Inventor пишет в мм → 0.001). scale <= 0 — определить автоматически.
StlMesh loadStl(const QString& path, double scale = -1);

}  // namespace vtol::gui
