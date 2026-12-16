// vtol/types.hpp — базовые типы. Контракт v0.1 (интегратор).
// Единицы: СИ везде (м, кг, с, Н, Па, рад). Углы в API — радианы; в JSON и GUI — градусы.
// Система координат геометрии (как в чертежах и AVL): x — назад от носка, y — вправо, z — вверх.
#pragma once
#include <array>
#include <cmath>
#include <cstdint>
#include <string>
#include <vector>

namespace vtol {

inline constexpr int kContractVersionMajor = 0;
inline constexpr int kContractVersionMinor = 7;

struct Vec3 {
    double x = 0, y = 0, z = 0;
    constexpr Vec3() = default;
    constexpr Vec3(double x_, double y_, double z_) : x(x_), y(y_), z(z_) {}
    constexpr Vec3 operator+(const Vec3& o) const { return {x + o.x, y + o.y, z + o.z}; }
    constexpr Vec3 operator-(const Vec3& o) const { return {x - o.x, y - o.y, z - o.z}; }
    constexpr Vec3 operator*(double s) const { return {x * s, y * s, z * s}; }
    constexpr Vec3& operator+=(const Vec3& o) { x += o.x; y += o.y; z += o.z; return *this; }
    constexpr double dot(const Vec3& o) const { return x * o.x + y * o.y + z * o.z; }
    constexpr Vec3 cross(const Vec3& o) const {
        return {y * o.z - z * o.y, z * o.x - x * o.z, x * o.y - y * o.x};
    }
    constexpr Vec3 operator-() const { return {-x, -y, -z}; }
    constexpr Vec3 operator/(double s) const { return {x / s, y / s, z / s}; }
    constexpr Vec3& operator-=(const Vec3& o) { x -= o.x; y -= o.y; z -= o.z; return *this; }
    constexpr Vec3& operator*=(double s) { x *= s; y *= s; z *= s; return *this; }
    constexpr Vec3& operator/=(double s) { x /= s; y /= s; z /= s; return *this; }
    constexpr bool operator==(const Vec3&) const = default;
    double norm() const { return std::sqrt(dot(*this)); }
    Vec3 normalized() const { const double n = norm(); return n > 0 ? *this / n : Vec3{}; }
};
constexpr Vec3 operator*(double s, const Vec3& v) { return v * s; }
#define VTOL_VEC3_FULL_OPS 1  // v0.2: полный набор операторов здесь; локальные копии отключаются

using Mat3 = std::array<std::array<double, 3>, 3>;  // строка-major

inline constexpr double kPi = 3.14159265358979323846;
inline constexpr double deg2rad(double d) { return d * kPi / 180.0; }
inline constexpr double rad2deg(double r) { return r * 180.0 / kPi; }

// Сила и момент. Момент — относительно точки ref (обычно ЦТ).
struct Wrench {
    Vec3 force;
    Vec3 moment;
    Vec3 ref;
    Wrench& operator+=(const Wrench& o) {  // o.ref должен совпадать с ref (переносит вызывающий)
        force += o.force; moment += o.moment; return *this;
    }
};

// Перенос момента в новую точку: M' = M + (r_old - r_new) × F
inline Wrench moveTo(const Wrench& w, const Vec3& newRef) {
    return {w.force, w.moment + (w.ref - newRef).cross(w.force), newRef};
}

enum class Status : std::uint8_t { Ok, NotConverged, InvalidInput, Unsupported, Cancelled, Error };

struct Message {
    enum class Level : std::uint8_t { Info, Warning, Error } level = Level::Info;
    std::string text;
};

}  // namespace vtol
