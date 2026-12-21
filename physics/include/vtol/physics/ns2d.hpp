#pragma once
// Шаг 8 CFD: двумерные уравнения Навье–Стокса для несжимаемой жидкости (ламинарное течение).
// Разнесённая сетка MAC (Harlow–Welch): u — на вертикальных гранях, v — на горизонтальных, p — в центрах ячеек.
// Метод проекции (Chorin): конвекция Адамса–Башфорта 2-го порядка в консервативной центральной форме, явная
// вязкость, уравнение Пуассона для давления решается точно (косинус-преобразование по x + прогонка по y).
// Безразмерный вид: скорость отнесена к U, длина к L, Re = U·L/ν.
// Первый эталон — каверна с подвижной крышкой (Ghia, Ghia, Shin 1982, J. Comput. Phys. 48, 387–411).
#include <vector>

namespace vtol::physics {

struct Cavity2DOptions {
    int n = 64;              // ячеек по стороне (чётное: осевые линии x = 0,5 и y = 0,5 — грани сетки)
    double re = 100;         // число Рейнольдса по крышке и стороне каверны
    double cfl = 0.5;        // запас по шагу: dt = cfl · min(h/U, h²·Re/4)
    double tol = 1e-6;       // установление: max|Δu|/dt < tol
    int maxSteps = 400000;
};

struct Cavity2DResult {
    int n = 0;
    int steps = 0;
    bool converged = false;
    double residual = 0;     // max|Δu|/dt на последнем шаге
    double divMax = 0;       // max|div u|·h после проекции (контроль несжимаемости)
    // u(y) на вертикальной осевой x = 0,5 и v(x) на горизонтальной y = 0,5, со стенками (u = 1 на крышке)
    std::vector<double> y, uCenter, x, vCenter;
    // функция тока ψ (в узлах сетки, ψ = 0 на стенках) и центр главного вихря (минимум ψ)
    double psiMin = 0, vortexX = 0, vortexY = 0;
};

Cavity2DResult solveLidDrivenCavity(const Cavity2DOptions& o);

// линейная интерполяция таблицы (xs по возрастанию)
double interp1(const std::vector<double>& xs, const std::vector<double>& ys, double x);

}  // namespace vtol::physics
