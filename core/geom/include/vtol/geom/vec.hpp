// vtol::geom — дополнения к vtol::Vec3 / vtol::Mat3 из контракта (vtol/types.hpp).
// Типы НЕ дублируются: здесь только свободные функции и недостающие операторы.
#pragma once
#include <cmath>

#include "vtol/types.hpp"

// Операторы Vec3 (унарный минус, /, -=, *=, ==, double*Vec3) — в контракте с v0.2.

namespace vtol::geom {

using vtol::Mat3;
using vtol::Vec3;
using vtol::kPi;
using vtol::deg2rad;
using vtol::rad2deg;

constexpr double dot(const Vec3& a, const Vec3& b) { return a.dot(b); }
constexpr Vec3 cross(const Vec3& a, const Vec3& b) { return a.cross(b); }
inline double norm(const Vec3& v) { return v.norm(); }
inline Vec3 normalized(const Vec3& v) { return v.normalized(); }
inline double component(const Vec3& v, int i) { return i == 0 ? v.x : (i == 1 ? v.y : v.z); }

struct Vec2 {
    double x = 0, y = 0;
    constexpr Vec2 operator+(const Vec2& o) const { return {x + o.x, y + o.y}; }
    constexpr Vec2 operator-(const Vec2& o) const { return {x - o.x, y - o.y}; }
    constexpr Vec2 operator*(double s) const { return {x * s, y * s}; }
    constexpr bool operator==(const Vec2&) const = default;
};
inline double norm(const Vec2& v) { return std::hypot(v.x, v.y); }

constexpr Mat3 identity3() { return Mat3{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}}; }
constexpr Vec3 mul(const Mat3& m, const Vec3& v) {
    return {m[0][0] * v.x + m[0][1] * v.y + m[0][2] * v.z, m[1][0] * v.x + m[1][1] * v.y + m[1][2] * v.z,
            m[2][0] * v.x + m[2][1] * v.y + m[2][2] * v.z};
}
constexpr Mat3 mul(const Mat3& a, const Mat3& b) {
    Mat3 r{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            for (int k = 0; k < 3; ++k) r[i][j] += a[i][k] * b[k][j];
    return r;
}
constexpr Mat3 transpose(const Mat3& a) {
    Mat3 r{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) r[i][j] = a[j][i];
    return r;
}

// Поворот на angle (рад) вокруг оси axis по правилу правой руки (формула Родрига).
inline Mat3 rotation(const Vec3& axis, double angle) {
    Vec3 a = normalized(axis);
    double c = std::cos(angle), s = std::sin(angle), t = 1 - c;
    return Mat3{{{t * a.x * a.x + c, t * a.x * a.y - s * a.z, t * a.x * a.z + s * a.y},
                 {t * a.x * a.y + s * a.z, t * a.y * a.y + c, t * a.y * a.z - s * a.x},
                 {t * a.x * a.z - s * a.y, t * a.y * a.z + s * a.x, t * a.z * a.z + c}}};
}

// Жёсткое преобразование p' = R p + t.
struct Transform {
    Mat3 R = identity3();
    Vec3 t;
    Vec3 apply(const Vec3& p) const { return mul(R, p) + t; }
    Vec3 applyDir(const Vec3& d) const { return mul(R, d); }
    Transform operator*(const Transform& o) const { return {mul(R, o.R), mul(R, o.t) + t}; }
    // Поворот вокруг оси, проходящей через точку pivot.
    static Transform aboutPivot(const Vec3& pivot, const Vec3& axis, double angle) {
        Mat3 R = rotation(axis, angle);
        return {R, pivot - mul(R, pivot)};
    }
};

}  // namespace vtol::geom
