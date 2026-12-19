// vtol/physics/eigen.hpp — собственные значения плотных матриц (внутренний модуль physics, без Eigen):
//   * симметричная матрица — циклический метод Якоби (значения и векторы);
//   * обобщённая симметричная задача K·x = λ·M·x при K > 0 и M ≥ 0 (M может быть вырожденной — DOF без массы);
//   * произвольная вещественная матрица — уравновешивание, приведение к форме Хессенберга и QR со сдвигами
//     Фрэнсиса (EISPACK balanc/elmhes/hqr), только значения; вектор для известного λ — обратной итерацией.
// Размеры — до нескольких сотен.
#pragma once
#include <complex>
#include <vector>

#include "vtol/physics/util.hpp"

namespace vtol::physics {

using cplx = std::complex<double>;

// Якоби: A = V·diag(λ)·Vᵀ, столбцы V — векторы. λ по возрастанию. A должна быть симметричной.
std::vector<double> symmetricEigen(Matrix A, Matrix& V);

// Холецкий: A = L·Lᵀ, L — нижняя треугольная (на месте). false — матрица не положительно определённа.
bool cholesky(Matrix& A);

// K·x = ω²·M·x. Возвращает ω² по возрастанию (только конечные: собственные значения M без массы отброшены)
// и векторы в столбцах X с нормировкой xᵀ·M·x = 1. false — K не положительно определённа.
bool generalizedSymmetricEigen(const Matrix& K, const Matrix& M, std::vector<double>& omega2, Matrix& X,
                               double massTolerance = 1e-12);

// Все собственные значения вещественной матрицы (комплексные — парами). Порядок произвольный.
// false — QR не сошёлся (30 итераций на значение).
bool realEigenvalues(Matrix A, std::vector<cplx>& lambda);

// Вектор для собственного значения λ (обратная итерация в комплексной арифметике), нормирован ‖x‖ = 1.
std::vector<cplx> eigenvectorFor(const Matrix& A, cplx lambda);

}  // namespace vtol::physics
