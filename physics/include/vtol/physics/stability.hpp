// vtol/physics/stability.hpp — производные устойчивости (как в AVL: оси устойчивости, 1/рад),
// нейтральная точка, линейные модели продольного и бокового движения, собственные значения,
// замечания к конструкции (запас, спираль, демпфирование, Cnβ).
#pragma once
#include <complex>
#include <string>
#include <vector>

#include "vtol/mass.hpp"
#include "vtol/physics/aero_eval.hpp"
#include "vtol/results.hpp"

namespace vtol::physics {

// Конечные разности по α, β, p̂, q̂, r̂ (оси устойчивости, как в AVL) и по каждому входу рулей.
// Линейная модель (без вязкой поправки, без роторов), если linear = true.
StabilityDerivatives computeDerivatives(const Aircraft& ac, const FlightCondition& fc, const EvalOptions& opt,
                                        const Vec3& cg, bool linear = true);

struct Mode {
    std::string name;            // "spiral", "roll", "dutch_roll", "short_period", "phugoid"
    std::complex<double> lambda; // 1/с
    double wn = 0, zeta = 0, timeToDoubleOrHalf = 0;
};

struct ModesResult {
    std::vector<Mode> longitudinal, lateral;
    bool ok = false;
    std::string note;
};

// Собственные значения линейных моделей (Этkin, малые возмущения горизонтального полёта).
ModesResult computeModes(const StabilityDerivatives& d, const Coefficients& trim, const MassProperties& mp,
                         double V, double rho, double S, double c, double b, double alpha);

// Корни многочлена (коэффициенты от старшего), Дюран–Кернер.
std::vector<std::complex<double>> polyRoots(const std::vector<double>& coeffsHighFirst);
// Собственные значения матрицы n×n (через характеристический многочлен, n ≤ 8).
std::vector<std::complex<double>> eigenvalues(const std::vector<std::vector<double>>& A);

// Замечания по устойчивости.
void stabilityFindings(const StabilityDerivatives& d, const ModesResult* modes, double cgX, double mac,
                       const std::map<std::string, double>& thresholds, std::vector<DesignFinding>& out);

}  // namespace vtol::physics
