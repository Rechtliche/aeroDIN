// Интерполяция: естественный кубический сплайн и кусочно-линейная таблица.
// Используется для профилей, распределений хорды и крутки лопастей, таблиц поляр.
#pragma once
#include <algorithm>
#include <stdexcept>
#include <vector>

namespace vtol::geom {

class CubicSpline {
public:
    CubicSpline() = default;
    CubicSpline(std::vector<double> x, std::vector<double> y) : x_(std::move(x)), y_(std::move(y)) {
        const size_t n = x_.size();
        if (n < 2 || y_.size() != n) throw std::invalid_argument("CubicSpline: нужно >= 2 точек");
        for (size_t i = 1; i < n; ++i)
            if (!(x_[i] > x_[i - 1])) throw std::invalid_argument("CubicSpline: x должен строго возрастать");
        m_.assign(n, 0.0);
        if (n == 2) return;
        // прогонка для вторых производных, естественные граничные условия
        std::vector<double> c(n, 0.0), d(n, 0.0);
        for (size_t i = 1; i + 1 < n; ++i) {
            double h0 = x_[i] - x_[i - 1], h1 = x_[i + 1] - x_[i];
            double a = h0, b = 2 * (h0 + h1), cc = h1;
            double r = 6 * ((y_[i + 1] - y_[i]) / h1 - (y_[i] - y_[i - 1]) / h0);
            double den = b - a * c[i - 1];
            c[i] = cc / den;
            d[i] = (r - a * d[i - 1]) / den;
        }
        for (size_t i = n - 2; i >= 1; --i) {
            m_[i] = d[i] - c[i] * m_[i + 1];
            if (i == 1) break;
        }
    }
    double operator()(double x) const {
        size_t i = segment(x);
        double h = x_[i + 1] - x_[i];
        double a = (x_[i + 1] - x) / h, b = (x - x_[i]) / h;
        return a * y_[i] + b * y_[i + 1] + ((a * a * a - a) * m_[i] + (b * b * b - b) * m_[i + 1]) * h * h / 6;
    }
    double derivative(double x) const {
        size_t i = segment(x);
        double h = x_[i + 1] - x_[i];
        double a = (x_[i + 1] - x) / h, b = (x - x_[i]) / h;
        return (y_[i + 1] - y_[i]) / h + ((1 - 3 * a * a) * m_[i] + (3 * b * b - 1) * m_[i + 1]) * h / 6;
    }
    bool empty() const { return x_.empty(); }

private:
    size_t segment(double x) const {
        auto it = std::upper_bound(x_.begin(), x_.end(), x);
        size_t i = it == x_.begin() ? 0 : size_t(it - x_.begin()) - 1;
        return std::min(i, x_.size() - 2);  // экстраполяция крайним сегментом
    }
    std::vector<double> x_, y_, m_;
};

// Кусочно-линейная таблица с зажимом на краях (без экстраполяции).
inline double interpLinear(const std::vector<double>& x, const std::vector<double>& y, double v) {
    if (x.empty()) return 0;
    if (v <= x.front()) return y.front();
    if (v >= x.back()) return y.back();
    auto it = std::upper_bound(x.begin(), x.end(), v);
    size_t i = size_t(it - x.begin()) - 1;
    double t = (v - x[i]) / (x[i + 1] - x[i]);
    return y[i] + t * (y[i + 1] - y[i]);
}

}  // namespace vtol::geom
