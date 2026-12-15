// vtol::Atmosphere::isa — стандартная атмосфера ISA (ГОСТ 4401-81 совпадает с ISO 2533 до 11 км).
// Тропосфера до 11 км, изотермический слой 11–20 км. Вязкость — формула Сазерленда.
#include <algorithm>
#include <cmath>

#include "vtol/condition.hpp"

namespace vtol {

Atmosphere Atmosphere::isa(double h) {
    constexpr double T0 = 288.15, p0 = 101325.0, L = 0.0065, R = 287.05287, g0 = 9.80665, gamma = 1.4;
    h = std::clamp(h, -500.0, 20000.0);
    double T, p;
    if (h <= 11000.0) {
        T = T0 - L * h;
        p = p0 * std::pow(T / T0, g0 / (L * R));
    } else {
        double T11 = T0 - L * 11000.0;
        double p11 = p0 * std::pow(T11 / T0, g0 / (L * R));
        T = T11;
        p = p11 * std::exp(-g0 * (h - 11000.0) / (R * T11));
    }
    Atmosphere a;
    a.rho = p / (R * T);
    a.mu = 1.458e-6 * std::pow(T, 1.5) / (T + 110.4);
    a.a = std::sqrt(gamma * R * T);
    return a;
}

}  // namespace vtol
