// Собственные значения плотных матриц: Якоби, Холецкий, обобщённая симметричная задача, QR Фрэнсиса.
// Алгоритмы — EISPACK balanc/elmhes/hqr в изложении Numerical Recipes (2-е изд., §11.5–11.6), индексы с 1
// через аксессор, чтобы текст совпадал с первоисточником и его можно было сверить построчно.
#include "vtol/physics/eigen.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace vtol::physics {

std::vector<double> symmetricEigen(Matrix A, Matrix& V) {
    const std::size_t n = A.rows();
    V = Matrix(n, n);
    for (std::size_t i = 0; i < n; ++i) V(i, i) = 1;
    double norm2 = 0;
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) norm2 += A(i, j) * A(i, j);
    for (int sweep = 0; sweep < 100; ++sweep) {
        double off = 0;
        for (std::size_t p = 0; p < n; ++p)
            for (std::size_t q = p + 1; q < n; ++q) off += A(p, q) * A(p, q);
        if (off <= 1e-30 * norm2 || off == 0) break;
        for (std::size_t p = 0; p < n; ++p)
            for (std::size_t q = p + 1; q < n; ++q) {
                const double apq = A(p, q);
                if (std::fabs(apq) < 1e-300) continue;
                const double theta = (A(q, q) - A(p, p)) / (2 * apq);
                const double t = (theta >= 0 ? 1.0 : -1.0) / (std::fabs(theta) + std::sqrt(theta * theta + 1));
                const double c = 1 / std::sqrt(t * t + 1), s = t * c;
                for (std::size_t r = 0; r < n; ++r) {
                    if (r == p || r == q) continue;
                    const double arp = A(r, p), arq = A(r, q);
                    A(r, p) = A(p, r) = c * arp - s * arq;
                    A(r, q) = A(q, r) = s * arp + c * arq;
                }
                A(p, p) -= t * apq;
                A(q, q) += t * apq;
                A(p, q) = A(q, p) = 0;
                for (std::size_t r = 0; r < n; ++r) {
                    const double vrp = V(r, p), vrq = V(r, q);
                    V(r, p) = c * vrp - s * vrq;
                    V(r, q) = s * vrp + c * vrq;
                }
            }
    }
    std::vector<std::size_t> idx(n);
    std::iota(idx.begin(), idx.end(), 0);
    std::sort(idx.begin(), idx.end(), [&](std::size_t a, std::size_t b) { return A(a, a) < A(b, b); });
    std::vector<double> lam(n);
    Matrix Vs(n, n);
    for (std::size_t k = 0; k < n; ++k) {
        lam[k] = A(idx[k], idx[k]);
        for (std::size_t r = 0; r < n; ++r) Vs(r, k) = V(r, idx[k]);
    }
    V = std::move(Vs);
    return lam;
}

bool cholesky(Matrix& A) {
    const std::size_t n = A.rows();
    for (std::size_t j = 0; j < n; ++j) {
        double d = A(j, j);
        for (std::size_t k = 0; k < j; ++k) d -= A(j, k) * A(j, k);
        if (!(d > 0)) return false;
        const double ljj = std::sqrt(d);
        A(j, j) = ljj;
        for (std::size_t i = j + 1; i < n; ++i) {
            double v = A(i, j);
            for (std::size_t k = 0; k < j; ++k) v -= A(i, k) * A(j, k);
            A(i, j) = v / ljj;
        }
        for (std::size_t k = j + 1; k < n; ++k) A(j, k) = 0;
    }
    return true;
}

bool generalizedSymmetricEigen(const Matrix& K, const Matrix& M, std::vector<double>& omega2, Matrix& X,
                               double massTolerance) {
    const std::size_t n = K.rows();
    Matrix L = K;
    if (!cholesky(L)) return false;
    // W = L⁻¹·M (по столбцам), C = L⁻¹·Wᵀ = L⁻¹·M·L⁻ᵀ
    auto forward = [&](std::vector<double>& b) {
        for (std::size_t i = 0; i < n; ++i) {
            double v = b[i];
            for (std::size_t k = 0; k < i; ++k) v -= L(i, k) * b[k];
            b[i] = v / L(i, i);
        }
    };
    Matrix W(n, n);
    std::vector<double> col(n);
    for (std::size_t j = 0; j < n; ++j) {
        for (std::size_t i = 0; i < n; ++i) col[i] = M(i, j);
        forward(col);
        for (std::size_t i = 0; i < n; ++i) W(i, j) = col[i];
    }
    Matrix C(n, n);
    for (std::size_t j = 0; j < n; ++j) {
        for (std::size_t i = 0; i < n; ++i) col[i] = W(j, i);  // строка j матрицы W = столбец j матрицы Wᵀ
        forward(col);
        for (std::size_t i = 0; i < n; ++i) C(i, j) = col[i];
    }
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = i + 1; j < n; ++j) C(i, j) = C(j, i) = 0.5 * (C(i, j) + C(j, i));
    Matrix Y;
    std::vector<double> mu = symmetricEigen(C, Y);
    const double muMax = mu.empty() ? 0 : std::max(mu.back(), 0.0);
    omega2.clear();
    std::vector<std::vector<double>> xs;
    for (std::size_t k = n; k-- > 0;) {  // μ по убыванию → ω² по возрастанию
        if (!(mu[k] > massTolerance * muMax) || muMax <= 0) continue;
        std::vector<double> x(n);
        for (std::size_t i = 0; i < n; ++i) x[i] = Y(i, k);
        for (std::size_t ii = n; ii-- > 0;) {  // Lᵀ·x = y
            double v = x[ii];
            for (std::size_t j = ii + 1; j < n; ++j) v -= L(j, ii) * x[j];
            x[ii] = v / L(ii, ii);
        }
        const double s = 1 / std::sqrt(mu[k]);
        for (double& v : x) v *= s;
        omega2.push_back(1 / mu[k]);
        xs.push_back(std::move(x));
    }
    X = Matrix(n, xs.size());
    for (std::size_t k = 0; k < xs.size(); ++k)
        for (std::size_t i = 0; i < n; ++i) X(i, k) = xs[k][i];
    return true;
}

namespace {
double sign(double a, double b) { return b >= 0 ? std::fabs(a) : -std::fabs(a); }
}  // namespace

bool realEigenvalues(Matrix Am, std::vector<cplx>& lambda) {
    const int n = static_cast<int>(Am.rows());
    lambda.clear();
    if (n == 0) return true;
    auto a = [&](int i, int j) -> double& { return Am(static_cast<std::size_t>(i - 1), static_cast<std::size_t>(j - 1)); };
    // balanc
    {
        const double RADIX = 2, sqrdx = RADIX * RADIX;
        int last = 0;
        while (last == 0) {
            last = 1;
            for (int i = 1; i <= n; ++i) {
                double r = 0, c = 0;
                for (int j = 1; j <= n; ++j)
                    if (j != i) {
                        c += std::fabs(a(j, i));
                        r += std::fabs(a(i, j));
                    }
                if (c != 0 && r != 0) {
                    double g = r / RADIX, f = 1, s = c + r;
                    while (c < g) { f *= RADIX; c *= sqrdx; }
                    g = r * RADIX;
                    while (c > g) { f /= RADIX; c /= sqrdx; }
                    if ((c + r) / f < 0.95 * s) {
                        last = 0;
                        g = 1 / f;
                        for (int j = 1; j <= n; ++j) a(i, j) *= g;
                        for (int j = 1; j <= n; ++j) a(j, i) *= f;
                    }
                }
            }
        }
    }
    // elmhes
    for (int m = 2; m < n; ++m) {
        double x = 0;
        int i = m;
        for (int j = m; j <= n; ++j)
            if (std::fabs(a(j, m - 1)) > std::fabs(x)) { x = a(j, m - 1); i = j; }
        if (i != m) {
            for (int j = m - 1; j <= n; ++j) std::swap(a(i, j), a(m, j));
            for (int j = 1; j <= n; ++j) std::swap(a(j, i), a(j, m));
        }
        if (x != 0) {
            for (i = m + 1; i <= n; ++i) {
                double y = a(i, m - 1);
                if (y != 0) {
                    y /= x;
                    a(i, m - 1) = y;
                    for (int j = m; j <= n; ++j) a(i, j) -= y * a(m, j);
                    for (int j = 1; j <= n; ++j) a(j, m) += y * a(j, i);
                }
            }
        }
    }
    for (int i = 1; i <= n; ++i)
        for (int j = 1; j < i - 1; ++j) a(i, j) = 0;  // множители elmhes ниже поддиагонали
    // hqr
    std::vector<double> wr(static_cast<std::size_t>(n) + 1), wi(static_cast<std::size_t>(n) + 1);
    double anorm = 0;
    for (int i = 1; i <= n; ++i)
        for (int j = std::max(i - 1, 1); j <= n; ++j) anorm += std::fabs(a(i, j));
    int nn = n, m = 0, l = 0;
    double t = 0, p = 0, q = 0, r = 0, s = 0, w = 0, x = 0, y = 0, z = 0;
    while (nn >= 1) {
        int its = 0;
        do {
            for (l = nn; l >= 2; --l) {
                s = std::fabs(a(l - 1, l - 1)) + std::fabs(a(l, l));
                if (s == 0) s = anorm;
                if (std::fabs(a(l, l - 1)) + s == s) {
                    a(l, l - 1) = 0;
                    break;
                }
            }
            x = a(nn, nn);
            if (l == nn) {
                wr[static_cast<std::size_t>(nn)] = x + t;
                wi[static_cast<std::size_t>(nn--)] = 0;
            } else {
                y = a(nn - 1, nn - 1);
                w = a(nn, nn - 1) * a(nn - 1, nn);
                if (l == nn - 1) {
                    p = 0.5 * (y - x);
                    q = p * p + w;
                    z = std::sqrt(std::fabs(q));
                    x += t;
                    const auto i1 = static_cast<std::size_t>(nn - 1), i2 = static_cast<std::size_t>(nn);
                    if (q >= 0) {
                        z = p + sign(z, p);
                        wr[i1] = wr[i2] = x + z;
                        if (z != 0) wr[i2] = x - w / z;
                        wi[i1] = wi[i2] = 0;
                    } else {
                        wr[i1] = wr[i2] = x + p;
                        wi[i1] = -(wi[i2] = z);
                    }
                    nn -= 2;
                } else {
                    if (its == 30) return false;
                    if (its == 10 || its == 20) {  // исключительный сдвиг
                        t += x;
                        for (int i = 1; i <= nn; ++i) a(i, i) -= x;
                        s = std::fabs(a(nn, nn - 1)) + std::fabs(a(nn - 1, nn - 2));
                        y = x = 0.75 * s;
                        w = -0.4375 * s * s;
                    }
                    ++its;
                    for (m = nn - 2; m >= l; --m) {
                        z = a(m, m);
                        r = x - z;
                        s = y - z;
                        p = (r * s - w) / a(m + 1, m) + a(m, m + 1);
                        q = a(m + 1, m + 1) - z - r - s;
                        r = a(m + 2, m + 1);
                        s = std::fabs(p) + std::fabs(q) + std::fabs(r);
                        p /= s;
                        q /= s;
                        r /= s;
                        if (m == l) break;
                        const double u = std::fabs(a(m, m - 1)) * (std::fabs(q) + std::fabs(r));
                        const double v = std::fabs(p) * (std::fabs(a(m - 1, m - 1)) + std::fabs(z) + std::fabs(a(m + 1, m + 1)));
                        if (u + v == v) break;
                    }
                    for (int i = m + 2; i <= nn; ++i) {
                        a(i, i - 2) = 0;
                        if (i != m + 2) a(i, i - 3) = 0;
                    }
                    for (int k = m; k <= nn - 1; ++k) {
                        if (k != m) {
                            p = a(k, k - 1);
                            q = a(k + 1, k - 1);
                            r = 0;
                            if (k != nn - 1) r = a(k + 2, k - 1);
                            if ((x = std::fabs(p) + std::fabs(q) + std::fabs(r)) != 0) {
                                p /= x;
                                q /= x;
                                r /= x;
                            }
                        }
                        if ((s = sign(std::sqrt(p * p + q * q + r * r), p)) != 0) {
                            if (k == m) {
                                if (l != m) a(k, k - 1) = -a(k, k - 1);
                            } else {
                                a(k, k - 1) = -s * x;
                            }
                            p += s;
                            x = p / s;
                            y = q / s;
                            z = r / s;
                            q /= p;
                            r /= p;
                            for (int j = k; j <= nn; ++j) {
                                p = a(k, j) + q * a(k + 1, j);
                                if (k != nn - 1) {
                                    p += r * a(k + 2, j);
                                    a(k + 2, j) -= p * z;
                                }
                                a(k + 1, j) -= p * y;
                                a(k, j) -= p * x;
                            }
                            const int mmin = nn < k + 3 ? nn : k + 3;
                            for (int i = l; i <= mmin; ++i) {
                                p = x * a(i, k) + y * a(i, k + 1);
                                if (k != nn - 1) {
                                    p += z * a(i, k + 2);
                                    a(i, k + 2) -= p * r;
                                }
                                a(i, k + 1) -= p * q;
                                a(i, k) -= p;
                            }
                        }
                    }
                }
            }
        } while (l < nn - 1);
    }
    for (int i = 1; i <= n; ++i) lambda.emplace_back(wr[static_cast<std::size_t>(i)], wi[static_cast<std::size_t>(i)]);
    return true;
}

std::vector<cplx> eigenvectorFor(const Matrix& A, cplx lambda) {
    const std::size_t n = A.rows();
    double scale = 0;
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) scale = std::max(scale, std::fabs(A(i, j)));
    const cplx shift = lambda + cplx(1e-10 * std::max(scale, 1e-300), 1e-10 * std::max(scale, 1e-300));
    // LU (A − σI) с выбором ведущего элемента, комплексная арифметика
    std::vector<cplx> lu(n * n);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) lu[i * n + j] = A(i, j) - (i == j ? shift : cplx(0));
    std::vector<std::size_t> piv(n);
    std::iota(piv.begin(), piv.end(), 0);
    for (std::size_t k = 0; k < n; ++k) {
        std::size_t p = k;
        for (std::size_t i = k + 1; i < n; ++i)
            if (std::abs(lu[i * n + k]) > std::abs(lu[p * n + k])) p = i;
        if (p != k) {
            for (std::size_t j = 0; j < n; ++j) std::swap(lu[k * n + j], lu[p * n + j]);
            std::swap(piv[k], piv[p]);
        }
        if (std::abs(lu[k * n + k]) < 1e-300) lu[k * n + k] = 1e-300 * std::max(scale, 1.0);
        for (std::size_t i = k + 1; i < n; ++i) {
            const cplx f = lu[i * n + k] /= lu[k * n + k];
            for (std::size_t j = k + 1; j < n; ++j) lu[i * n + j] -= f * lu[k * n + j];
        }
    }
    std::vector<cplx> x(n, cplx(1.0 / std::sqrt(static_cast<double>(std::max<std::size_t>(n, 1)))));
    for (int it = 0; it < 4; ++it) {
        std::vector<cplx> y(n);
        for (std::size_t i = 0; i < n; ++i) y[i] = x[piv[i]];
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < i; ++j) y[i] -= lu[i * n + j] * y[j];
        for (std::size_t ii = n; ii-- > 0;) {
            for (std::size_t j = ii + 1; j < n; ++j) y[ii] -= lu[ii * n + j] * y[j];
            y[ii] /= lu[ii * n + ii];
        }
        double nrm = 0;
        std::size_t big = 0;
        for (std::size_t i = 0; i < n; ++i) {
            nrm += std::norm(y[i]);
            if (std::abs(y[i]) > std::abs(y[big])) big = i;
        }
        nrm = std::sqrt(nrm);
        const cplx ph = n ? y[big] / std::abs(y[big]) : cplx(1);  // фаза: наибольшая компонента вещественна
        for (std::size_t i = 0; i < n; ++i) x[i] = y[i] / (nrm * ph);
    }
    return x;
}

}  // namespace vtol::physics
