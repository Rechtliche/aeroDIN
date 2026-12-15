// vtol/physics/util.hpp — внутренние вспомогательные функции физики:
// плотная матрица и LU-разложение, интерполяция, поворот вектора.
// Внешних зависимостей нет (Eigen не нужен: размеры матриц ≤ ~2000).
#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

#include "vtol/types.hpp"

namespace vtol::physics {

// Плотная матрица, хранение по строкам.
class Matrix {
public:
    Matrix() = default;
    Matrix(std::size_t r, std::size_t c, double v = 0.0) : r_(r), c_(c), a_(r * c, v) {}
    double& operator()(std::size_t i, std::size_t j) { return a_[i * c_ + j]; }
    double operator()(std::size_t i, std::size_t j) const { return a_[i * c_ + j]; }
    std::size_t rows() const { return r_; }
    std::size_t cols() const { return c_; }

private:
    std::size_t r_ = 0, c_ = 0;
    std::vector<double> a_;
};

// LU-разложение с частичным выбором ведущего элемента. Разложить один раз — решать много правых частей.
class LU {
public:
    LU() = default;
    explicit LU(Matrix m) { factor(std::move(m)); }
    void factor(Matrix m) {
        if (m.rows() != m.cols()) throw std::invalid_argument("LU: матрица не квадратная");
        n_ = m.rows();
        lu_ = std::move(m);
        piv_.resize(n_);
        singular_ = false;
        for (std::size_t i = 0; i < n_; ++i) piv_[i] = i;
        for (std::size_t k = 0; k < n_; ++k) {
            std::size_t p = k;
            double best = std::abs(lu_(k, k));
            for (std::size_t i = k + 1; i < n_; ++i)
                if (std::abs(lu_(i, k)) > best) { best = std::abs(lu_(i, k)); p = i; }
            if (best < 1e-300) { singular_ = true; continue; }
            if (p != k) {
                for (std::size_t j = 0; j < n_; ++j) std::swap(lu_(k, j), lu_(p, j));
                std::swap(piv_[k], piv_[p]);
            }
            const double inv = 1.0 / lu_(k, k);
            for (std::size_t i = k + 1; i < n_; ++i) {
                double f = lu_(i, k) *= inv;
                if (f == 0.0) continue;
                for (std::size_t j = k + 1; j < n_; ++j) lu_(i, j) -= f * lu_(k, j);
            }
        }
    }
    bool singular() const { return singular_; }
    std::size_t size() const { return n_; }
    std::vector<double> solve(const std::vector<double>& b) const {
        std::vector<double> x(n_);
        for (std::size_t i = 0; i < n_; ++i) x[i] = b[piv_[i]];
        for (std::size_t i = 0; i < n_; ++i)
            for (std::size_t j = 0; j < i; ++j) x[i] -= lu_(i, j) * x[j];
        for (std::size_t ii = n_; ii-- > 0;) {
            for (std::size_t j = ii + 1; j < n_; ++j) x[ii] -= lu_(ii, j) * x[j];
            x[ii] /= lu_(ii, ii);
        }
        return x;
    }

private:
    std::size_t n_ = 0;
    Matrix lu_;
    std::vector<std::size_t> piv_;
    bool singular_ = false;
};

// Решение малой системы (Ньютон, балансировка). Возвращает false при вырожденности.
inline bool solveSmall(std::vector<std::vector<double>> A, std::vector<double>& b) {
    const std::size_t n = b.size();
    for (std::size_t k = 0; k < n; ++k) {
        std::size_t p = k;
        for (std::size_t i = k + 1; i < n; ++i)
            if (std::abs(A[i][k]) > std::abs(A[p][k])) p = i;
        if (std::abs(A[p][k]) < 1e-14) return false;
        std::swap(A[k], A[p]);
        std::swap(b[k], b[p]);
        for (std::size_t i = k + 1; i < n; ++i) {
            double f = A[i][k] / A[k][k];
            for (std::size_t j = k; j < n; ++j) A[i][j] -= f * A[k][j];
            b[i] -= f * b[k];
        }
    }
    for (std::size_t ii = n; ii-- > 0;) {
        for (std::size_t j = ii + 1; j < n; ++j) b[ii] -= A[ii][j] * b[j];
        b[ii] /= A[ii][ii];
    }
    return true;
}

// Линейная интерполяция по возрастающей сетке xs (с ограничением на краях).
inline double interp1(const std::vector<double>& xs, const std::vector<double>& ys, double x) {
    if (xs.empty()) return 0.0;
    if (x <= xs.front()) return ys.front();
    if (x >= xs.back()) return ys.back();
    auto it = std::upper_bound(xs.begin(), xs.end(), x);
    std::size_t i = static_cast<std::size_t>(it - xs.begin());
    double t = (x - xs[i - 1]) / (xs[i] - xs[i - 1]);
    return ys[i - 1] + t * (ys[i] - ys[i - 1]);
}

// Поворот вектора v вокруг единичной оси k на угол a (формула Родрига).
inline Vec3 rotate(const Vec3& v, const Vec3& k, double a) {
    const double c = std::cos(a), s = std::sin(a);
    return v * c + k.cross(v) * s + k * (k.dot(v) * (1.0 - c));
}

// Матрица поворота (та же формула), строка-major.
inline Mat3 rotationMatrix(const Vec3& k, double a) {
    Mat3 R{};
    const Vec3 ex{1, 0, 0}, ey{0, 1, 0}, ez{0, 0, 1};
    const Vec3 c0 = rotate(ex, k, a), c1 = rotate(ey, k, a), c2 = rotate(ez, k, a);
    R[0] = {c0.x, c1.x, c2.x};
    R[1] = {c0.y, c1.y, c2.y};
    R[2] = {c0.z, c1.z, c2.z};
    return R;
}

inline double clampd(double v, double lo, double hi) { return std::max(lo, std::min(hi, v)); }

// Разбор опций решателя.
template <class Map>
double optNum(const Map& m, const std::string& key, double def) {
    auto it = m.find(key);
    if (it == m.end() || it->second.empty()) return def;
    try { return std::stod(it->second); } catch (...) { return def; }
}
template <class Map>
std::string optStr(const Map& m, const std::string& key, const std::string& def) {
    auto it = m.find(key);
    return it == m.end() ? def : it->second;
}

}  // namespace vtol::physics
