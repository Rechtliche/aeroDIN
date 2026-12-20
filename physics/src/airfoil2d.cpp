// Анализ профиля: панели Kuethe–Chow + интегральный пограничный слой. См. airfoil2d.hpp.
#include "vtol/physics/airfoil2d.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <map>
#include <mutex>
#include <sstream>

#include "contract_init.hpp"

namespace vtol::physics {

namespace {
// Рост θ в оторванном слое до ЗК: θ ∝ Ue^(−kSepGrowth). Калибровка по XFOIL 6.99 (NACA 4412, 0012,
// Re 4e5…3e6): 1.5 даёт среднюю ошибку Cd 11–14 % при α ≤ 12° (0 — 17–23 %, H+2 — +40 %). См. README.
constexpr double kSepGrowth = 1.5;

constexpr double PI = kPi;

double nacaThickness(double x, double t) {
    // замкнутая задняя кромка (a4 = -0.1036)
    return 5.0 * t * (0.2969 * std::sqrt(std::max(x, 0.0)) - 0.1260 * x - 0.3516 * x * x +
                      0.2843 * x * x * x - 0.1036 * x * x * x * x);
}

struct CamberFn {
    int kind = 0;  // 0 — нет, 4 — 4 цифры, 5 — 5 цифр
    double m = 0, p = 0, r = 0, k1 = 0, scale = 1;
    void eval(double x, double& yc, double& dyc) const {
        yc = 0; dyc = 0;
        if (kind == 4 && m > 0 && p > 0) {
            if (x < p) {
                yc = m / (p * p) * (2 * p * x - x * x);
                dyc = 2 * m / (p * p) * (p - x);
            } else {
                yc = m / ((1 - p) * (1 - p)) * ((1 - 2 * p) + 2 * p * x - x * x);
                dyc = 2 * m / ((1 - p) * (1 - p)) * (p - x);
            }
        } else if (kind == 5) {
            if (x < r) {
                yc = k1 / 6.0 * (x * x * x - 3 * r * x * x + r * r * (3 - r) * x);
                dyc = k1 / 6.0 * (3 * x * x - 6 * r * x + r * r * (3 - r));
            } else {
                yc = k1 * r * r * r / 6.0 * (1 - x);
                dyc = -k1 * r * r * r / 6.0;
            }
            yc *= scale; dyc *= scale;
        }
    }
};

}  // namespace

std::vector<Pt2> nacaCoordinates(const std::string& nameIn, int nPanels) {
    std::string digits;
    for (char ch : nameIn)
        if (std::isdigit(static_cast<unsigned char>(ch))) digits.push_back(ch);
    CamberFn cf;
    double t = 0.12;
    if (digits.size() == 4) {
        cf.kind = 4;
        cf.m = (digits[0] - '0') / 100.0;
        cf.p = (digits[1] - '0') / 10.0;
        t = std::stoi(digits.substr(2)) / 100.0;
    } else if (digits.size() == 5) {
        cf.kind = 5;
        const int L = digits[0] - '0', P = digits[1] - '0';
        t = std::stoi(digits.substr(3)) / 100.0;
        // стандартные средние линии 2P0 (Abbott & von Doenhoff), масштаб по расчётному Cl = 0.15·L
        static const double rr[] = {0.0580, 0.1260, 0.2025, 0.2900, 0.3910};
        static const double kk[] = {361.4, 51.64, 15.957, 6.643, 3.230};
        int idx = std::clamp(P, 1, 5) - 1;
        cf.r = rr[idx]; cf.k1 = kk[idx]; cf.scale = L / 2.0;
    } else {
        throw std::invalid_argument("Профиль \"" + nameIn + "\": поддерживаются NACA 4 и 5 цифр или координаты xy");
    }
    const int half = std::max(20, nPanels / 2);
    std::vector<Pt2> up(half + 1), lo(half + 1);
    for (int i = 0; i <= half; ++i) {
        double b = PI * i / half;
        double x = 0.5 * (1 - std::cos(b));
        double yt = nacaThickness(x, t), yc, dyc;
        cf.eval(x, yc, dyc);
        double th = std::atan(dyc);
        up[i] = {x - yt * std::sin(th), yc + yt * std::cos(th)};
        lo[i] = {x + yt * std::sin(th), yc - yt * std::cos(th)};
    }
    std::vector<Pt2> pts;
    for (int i = half; i >= 0; --i) pts.push_back(up[i]);
    for (int i = 1; i <= half; ++i) pts.push_back(lo[i]);
    pts.front() = {1.0, 0.0};
    pts.back() = {1.0, 0.0};
    return pts;
}

// Перераспределение точек по длине дуги: косинусное сгущение к носку и к задней кромке.
namespace {
// Естественный кубический сплайн y(t) по узлам t (строго возрастающим).
struct Spline1 {
    std::vector<double> t, y, m;  // m — вторые производные
    Spline1(const std::vector<double>& tt, const std::vector<double>& yy) : t(tt), y(yy), m(tt.size(), 0.0) {
        const std::size_t n = t.size();
        if (n < 3) return;
        std::vector<double> a(n, 0.0), b(n, 1.0), c(n, 0.0), d(n, 0.0);
        for (std::size_t i = 1; i + 1 < n; ++i) {
            const double h0 = t[i] - t[i - 1], h1 = t[i + 1] - t[i];
            a[i] = h0 / 6; b[i] = (h0 + h1) / 3; c[i] = h1 / 6;
            d[i] = (y[i + 1] - y[i]) / h1 - (y[i] - y[i - 1]) / h0;
        }
        for (std::size_t i = 1; i < n; ++i) {  // прогонка
            const double w = a[i] / b[i - 1];
            b[i] -= w * c[i - 1];
            d[i] -= w * d[i - 1];
        }
        m[n - 1] = d[n - 1] / b[n - 1];
        for (std::size_t i = n - 1; i-- > 0;) m[i] = (d[i] - c[i] * m[i + 1]) / b[i];
    }
    double operator()(double x) const {
        const std::size_t n = t.size();
        if (n < 3) return interp1(t, y, x);
        std::size_t k = static_cast<std::size_t>(std::upper_bound(t.begin(), t.end(), x) - t.begin());
        k = std::min(std::max<std::size_t>(k, 1), n - 1);
        const double h = t[k] - t[k - 1], A = (t[k] - x) / h, B = 1 - A;
        return A * y[k - 1] + B * y[k] + ((A * A * A - A) * m[k - 1] + (B * B * B - B) * m[k]) * h * h / 6;
    }
};
}  // namespace

std::vector<Pt2> repanelAirfoil(const std::vector<Pt2>& raw, int nPanels) {
    // 1) убрать совпадающие точки; 2) привести x к [0, 1] сдвигом и масштабом. Не поворачиваем:
    //    угол атаки, как в XFOIL и AVL, отсчитывается от оси x координат профиля.
    std::vector<Pt2> in;
    for (const auto& p : raw)
        if (in.empty() || std::hypot(p.x - in.back().x, p.y - in.back().y) > 1e-9) in.push_back(p);
    if (in.size() < 10) throw std::invalid_argument("Профиль: мало точек");
    std::size_t ile = 0;
    double xmax = in[0].x;
    for (std::size_t i = 0; i < in.size(); ++i) {
        if (in[i].x < in[ile].x) ile = i;
        xmax = std::max(xmax, in[i].x);
    }
    const double x0 = in[ile].x, y0 = in[ile].y, c = xmax - x0;
    if (!(c > 0)) throw std::invalid_argument("Профиль: нулевая хорда");
    if (std::abs(x0) > 1e-3 || std::abs(xmax - 1) > 1e-3)
        for (auto& p : in) p = {(p.x - x0) / c, (p.y - y0) / c};
    // обход Selig: верх первым
    if (in[ile / 2].y < in[(ile + in.size()) / 2].y) {
        std::reverse(in.begin(), in.end());
        ile = in.size() - 1 - ile;
    }
    // 3) сплайн по длине дуги, точное положение носка (минимум x сплайна), сгущение к кромкам
    const std::size_t m = in.size();
    std::vector<double> s(m, 0.0), xs(m), ys(m);
    for (std::size_t i = 1; i < m; ++i) s[i] = s[i - 1] + std::hypot(in[i].x - in[i - 1].x, in[i].y - in[i - 1].y);
    for (std::size_t i = 0; i < m; ++i) { xs[i] = in[i].x; ys[i] = in[i].y; }
    Spline1 X(s, xs), Y(s, ys);
    double sLE = s[ile];
    {
        double lo = s[ile > 0 ? ile - 1 : 0], hi = s[std::min(m - 1, ile + 1)];
        for (int it = 0; it < 60; ++it) {  // золотое сечение по min x
            const double a1 = lo + 0.382 * (hi - lo), a2 = lo + 0.618 * (hi - lo);
            if (X(a1) < X(a2)) hi = a2; else lo = a1;
        }
        sLE = 0.5 * (lo + hi);
    }
    const double sEnd = s.back();
    const int half = std::max(20, nPanels / 2);
    // u: 0 — носок, 1 — ЗК. Сгущение к носку (g ~ u²) и умеренное к ЗК (смесь с полным косинусом, w).
    // Полный косинус у острой (клиновидной) ЗК даёт панели ~1e-4 c, верх и низ почти совпадают —
    // теряется точность (проверено на профиле Жуковского).
    auto g = [](double u) {
        constexpr double w = 0.6;  // Жуковский: CL −0.9…−1.3 % (w = 1: +31 %), NACA 4412: −0.3 %
        return (1 - w) * (1 - std::cos(PI * u / 2)) + w * 0.5 * (1 - std::cos(PI * u));
    };
    std::vector<Pt2> out;
    for (int i = half; i >= 0; --i) {  // верх: от ЗК к носку
        const double ss = sLE * (1 - g(static_cast<double>(i) / half));
        out.push_back({X(ss), Y(ss)});
    }
    for (int i = 1; i <= half; ++i) {  // низ: от носка к ЗК
        const double ss = sLE + g(static_cast<double>(i) / half) * (sEnd - sLE);
        out.push_back({X(ss), Y(ss)});
    }
    return out;
}

double airfoilThickness(const Airfoil& af) {
    std::string key = af.name + "#" + std::to_string(af.xy.size());
    for (const auto& p : af.xy) key += "," + std::to_string(p[0]) + ":" + std::to_string(p[1]);
    static std::mutex m;
    static std::map<std::string, double> cache;
    {
        std::lock_guard<std::mutex> lk(m);
        auto it = cache.find(key);
        if (it != cache.end()) return it->second;
    }
    double t = 0;
    try {
        const std::vector<Pt2> pts = airfoilCoordinates(af, 120);
        std::size_t ile = 0;
        for (std::size_t i = 1; i < pts.size(); ++i)
            if (pts[i].x < pts[ile].x) ile = i;
        std::vector<double> xu, yu, xl, yl;
        for (std::size_t i = ile + 1; i-- > 0;) { xu.push_back(pts[i].x); yu.push_back(pts[i].y); }
        for (std::size_t i = ile; i < pts.size(); ++i) { xl.push_back(pts[i].x); yl.push_back(pts[i].y); }
        auto mono = [](std::vector<double>& x, std::vector<double>& y) {
            std::vector<double> X, Y;
            for (std::size_t i = 0; i < x.size(); ++i)
                if (X.empty() || x[i] > X.back() + 1e-9) { X.push_back(x[i]); Y.push_back(y[i]); }
            x = X; y = Y;
        };
        mono(xu, yu);
        mono(xl, yl);
        const double x0 = std::max(xu.front(), xl.front()), x1 = std::min(xu.back(), xl.back());
        const double c = std::max(x1 - x0, 1e-9);
        for (int k = 0; k <= 200; ++k) {
            const double x = x0 + c * k / 200.0;
            t = std::max(t, (interp1(xu, yu, x) - interp1(xl, yl, x)) / c);
        }
    } catch (...) {
        t = 0;
    }
    std::lock_guard<std::mutex> lk(m);
    cache[key] = t;
    return t;
}

std::vector<Pt2> airfoilCoordinates(const Airfoil& af, int nPanels) {
    if (af.xy.size() >= 10) {
        std::vector<Pt2> pts;
        for (auto& p : af.xy) pts.push_back({p[0], p[1]});
        return repanelAirfoil(pts, nPanels);
    }
    return nacaCoordinates(af.name, nPanels);
}

CamberLine camberLine(const std::vector<Pt2>& pts) {
    // делим на верх (до носка) и низ, средняя линия на общей сетке x
    std::size_t ile = 0;
    for (std::size_t i = 0; i < pts.size(); ++i)
        if (pts[i].x < pts[ile].x) ile = i;
    std::vector<double> xu, yu, xl, yl;
    for (std::size_t i = ile + 1; i-- > 0;) { xu.push_back(pts[i].x); yu.push_back(pts[i].y); }
    for (std::size_t i = ile; i < pts.size(); ++i) { xl.push_back(pts[i].x); yl.push_back(pts[i].y); }
    auto monotone = [](std::vector<double>& x, std::vector<double>& y) {
        std::vector<double> X, Y;
        for (std::size_t i = 0; i < x.size(); ++i)
            if (X.empty() || x[i] > X.back() + 1e-9) { X.push_back(x[i]); Y.push_back(y[i]); }
        x = X; y = Y;
    };
    monotone(xu, yu);
    monotone(xl, yl);
    CamberLine c;
    const int N = 101;
    const double x0 = std::max(xu.front(), xl.front()), x1 = std::min(xu.back(), xl.back());
    for (int i = 0; i < N; ++i) {
        double x = x0 + (x1 - x0) * 0.5 * (1 - std::cos(PI * i / (N - 1)));
        c.x.push_back(x);
        c.z.push_back(0.5 * (interp1(xu, yu, x) + interp1(xl, yl, x)));
    }
    c.slope.resize(N);
    for (int i = 0; i < N; ++i) {
        int a = std::max(0, i - 1), b = std::min(N - 1, i + 1);
        c.slope[i] = (c.z[b] - c.z[a]) / (c.x[b] - c.x[a]);
    }
    // тонкий профиль: α0 = -(1/π)∫ dz/dx (cosθ - 1) dθ, Cm_c/4 = (π/4)(A2 - A1)
    double a0int = 0, A1 = 0, A2 = 0;
    const int M = 400;
    for (int k = 0; k < M; ++k) {
        double th = PI * (k + 0.5) / M, x = 0.5 * (1 - std::cos(th));
        double dz = c.slopeAt(x);
        a0int += dz * (std::cos(th) - 1) * PI / M;
        A1 += dz * std::cos(th) * PI / M;
        A2 += dz * std::cos(2 * th) * PI / M;
    }
    c.zeroLiftAlphaThin = -a0int / PI;
    A1 *= 2 / PI; A2 *= 2 / PI;
    c.cmThin = PI / 4 * (A2 - A1);
    return c;
}

// --------------------------------------------------------------------------------------------
// Панельный метод

PanelAirfoil::PanelAirfoil(const std::vector<Pt2>& selig) {
    if (selig.size() < 11) throw std::invalid_argument("Профиль: мало точек");
    // Kuethe–Chow: обход по часовой — низ от ЗК к носку, верх от носка к ЗК
    for (std::size_t i = selig.size(); i-- > 0;) { X_.push_back(selig[i].x); Y_.push_back(selig[i].y); }
    n_ = X_.size() - 1;
    const std::size_t n = n_;
    xc_.resize(n); yc_.resize(n); S_.resize(n); th_.resize(n);
    for (std::size_t j = 0; j < n; ++j) {
        xc_[j] = 0.5 * (X_[j] + X_[j + 1]);
        yc_[j] = 0.5 * (Y_[j] + Y_[j + 1]);
        S_[j] = std::hypot(X_[j + 1] - X_[j], Y_[j + 1] - Y_[j]);
        th_[j] = std::atan2(Y_[j + 1] - Y_[j], X_[j + 1] - X_[j]);
    }
    Matrix CN1(n, n), CN2(n, n), CT1(n, n), CT2(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            if (i == j) {
                CN1(i, j) = -1; CN2(i, j) = 1; CT1(i, j) = PI / 2; CT2(i, j) = PI / 2;
                continue;
            }
            const double dx = xc_[i] - X_[j], dy = yc_[i] - Y_[j];
            const double A = -dx * std::cos(th_[j]) - dy * std::sin(th_[j]);
            const double B = dx * dx + dy * dy;
            const double C = std::sin(th_[i] - th_[j]);
            const double D = std::cos(th_[i] - th_[j]);
            const double E = dx * std::sin(th_[j]) - dy * std::cos(th_[j]);
            const double F = std::log(1 + S_[j] * (S_[j] + 2 * A) / B);
            const double G = std::atan2(E * S_[j], B + A * S_[j]);
            const double P = dx * std::sin(th_[i] - 2 * th_[j]) + dy * std::cos(th_[i] - 2 * th_[j]);
            const double Q = dx * std::cos(th_[i] - 2 * th_[j]) - dy * std::sin(th_[i] - 2 * th_[j]);
            CN2(i, j) = D + 0.5 * Q * F / S_[j] - (A * C + D * E) * G / S_[j];
            CN1(i, j) = 0.5 * D * F + C * G - CN2(i, j);
            CT2(i, j) = C + 0.5 * P * F / S_[j] + (A * D - C * E) * G / S_[j];
            CT1(i, j) = 0.5 * C * F - D * G - CT2(i, j);
        }
    }
    Matrix AN(n + 1, n + 1);
    AT_ = Matrix(n, n + 1);
    for (std::size_t i = 0; i < n; ++i) {
        AN(i, 0) = CN1(i, 0);
        AN(i, n) = CN2(i, n - 1);
        AT_(i, 0) = CT1(i, 0);
        AT_(i, n) = CT2(i, n - 1);
        for (std::size_t j = 1; j < n; ++j) {
            AN(i, j) = CN1(i, j) + CN2(i, j - 1);
            AT_(i, j) = CT1(i, j) + CT2(i, j - 1);
        }
    }
    AN(n, 0) = 1;
    AN(n, n) = 1;  // условие Кутты
    lu_.factor(std::move(AN));
}

std::vector<double> PanelAirfoil::solveGamma(double alpha, const std::vector<double>& vn) const {
    std::vector<double> rhs(n_ + 1, 0.0);
    for (std::size_t i = 0; i < n_; ++i) rhs[i] = std::sin(th_[i] - alpha) - (vn.empty() ? 0.0 : vn[i]);
    return lu_.solve(rhs);
}

void PanelAirfoil::loads(const std::vector<double>& g, double alpha, std::vector<double>& vt, double& cl,
                         double& cm, std::vector<double>& cp) const {
    vt.assign(n_, 0.0);
    cp.assign(n_, 0.0);
    double cx = 0, cy = 0;
    cm = 0;
    for (std::size_t i = 0; i < n_; ++i) {
        double v = std::cos(th_[i] - alpha);
        for (std::size_t j = 0; j <= n_; ++j) v += AT_(i, j) * g[j];
        vt[i] = v;
        cp[i] = 1 - v * v;
        const double nx = -std::sin(th_[i]), ny = std::cos(th_[i]);
        const double fx = -cp[i] * S_[i] * nx, fy = -cp[i] * S_[i] * ny;
        cx += fx; cy += fy;
        cm -= (xc_[i] - 0.25) * fy - yc_[i] * fx;
    }
    cl = cy * std::cos(alpha) - cx * std::sin(alpha);
}

Airfoil2DPoint PanelAirfoil::solveInviscid(double alpha) const {
    ViscousOptions o;
    o.viscous = false;
    return solve(alpha, o);
}

// --------------------------------------------------------------------------------------------
// Пограничный слой

namespace {

struct BLResult {
    std::vector<double> dstar;   // δ* в точках поверхности
    double thetaTE = 0, HTE = 1.4, ueTE = 1;
    double xtr = 1, xsep = 1;    // доли хорды
    bool separated = false;
};

// Корреляции Thwaites (Cebeci–Bradshaw)
void thwaites(double lam, double& H, double& l) {
    lam = clampd(lam, -0.0899, 0.25);
    if (lam >= 0) {
        l = 0.22 + 1.57 * lam - 1.8 * lam * lam;
        H = 2.61 - 3.75 * lam + 5.24 * lam * lam;
    } else {
        l = 0.22 + 1.402 * lam + 0.018 * lam / (lam + 0.107);
        H = 2.088 + 0.0731 / (lam + 0.14);
    }
}

double headH1(double H) {
    return H <= 1.6 ? 3.3 + 0.8234 * std::pow(H - 1.1, -1.287) : 3.3 + 1.5501 * std::pow(H - 0.6778, -3.064);
}
double headH(double H1) {
    if (H1 <= 3.32) return 3.5;
    return H1 >= 5.3 ? 1.1 + 0.86 * std::pow(H1 - 3.3, -0.777) : 0.6778 + 1.1536 * std::pow(H1 - 3.3, -0.326);
}

// Огибающая e^N (Drela–Giles 1987)
double dNdx(double H, double theta, double Retheta) {
    H = clampd(H, 1.05, 20.0);
    const double hm1 = H - 1;
    const double lg = (1.415 / hm1 - 0.489) * std::tanh(20.0 / hm1 - 12.9) + 3.295 / hm1 + 0.44;
    if (std::log10(std::max(Retheta, 1.0)) < lg) return 0.0;
    const double dndr = 0.01 * std::sqrt(std::pow(2.4 * H - 3.7 + 2.5 * std::tanh(1.5 * H - 4.65), 2) + 0.25);
    const double l = (6.54 * H - 14.07) / (H * H);
    const double m = (0.058 * (H - 4) * (H - 4) / hm1 - 0.068) / l;
    return dndr * (m + 1) / 2 * l / theta;
}

// s — дуга от точки торможения, ue — скорость на краю, x — x/c точки.
BLResult boundaryLayer(const std::vector<double>& s, const std::vector<double>& ueIn, const std::vector<double>& x,
                       double Re, double nCrit, double xForced, double Hsep) {
    const std::size_t m = s.size();
    BLResult r;
    r.dstar.assign(m, 0.0);
    if (m < 3) return r;
    std::vector<double> ue(m);
    for (std::size_t i = 0; i < m; ++i) ue[i] = std::max(ueIn[i], 1e-4);
    std::vector<double> due(m);
    for (std::size_t i = 0; i < m; ++i) {
        std::size_t a = i == 0 ? 0 : i - 1, b = std::min(m - 1, i + 1);
        due[i] = (ue[b] - ue[a]) / std::max(s[b] - s[a], 1e-9);
    }
    due[0] = ue[0] / std::max(s[0], 1e-6);  // окрестность точки торможения
    // ---- ламинарный участок
    double I = 0, N = 0, theta = 0, H = 2.6;
    std::size_t itr = m;
    for (std::size_t i = 0; i < m; ++i) {
        double ds = i == 0 ? s[0] : s[i] - s[i - 1];
        double u5a = i == 0 ? 0.0 : std::pow(ue[i - 1], 5);
        I += 0.5 * (u5a + std::pow(ue[i], 5)) * ds;
        double th2 = 0.45 / Re * I / std::pow(ue[i], 6);
        if (i == 0) th2 = 0.075 / (Re * std::max(due[0], 1e-3));
        theta = std::sqrt(th2);
        double lam = th2 * Re * due[i], l;
        thwaites(lam, H, l);
        r.dstar[i] = H * theta;
        const double Rt = Re * ue[i] * theta;
        if (i > 0) N += dNdx(H, theta, Rt) * (s[i] - s[i - 1]);
        if (N >= nCrit || lam <= -0.0899 || x[i] >= xForced) {
            itr = i;
            break;
        }
    }
    if (itr >= m) {  // ламинарный до задней кромки
        r.thetaTE = theta; r.HTE = H; r.ueTE = ue[m - 1];
        r.xtr = 1;
        return r;
    }
    r.xtr = x[itr];
    // ---- турбулентный участок (Хед), RK2 с подшагами
    H = 1.4;
    double Y = ue[itr] * theta * headH1(H);
    auto ueAt = [&](double ss) { return std::max(interp1(s, ue, ss), 1e-4); };
    auto dueAt = [&](double ss) { return interp1(s, due, ss); };
    auto rhs = [&](double ss, double th, double Yv, double& dth, double& dY) {
        double u = ueAt(ss), du = dueAt(ss);
        double H1 = std::max(Yv / (u * th), 3.3001);
        double h = headH(H1);
        double Rt = std::max(Re * u * th, 10.0);
        double cf = 0.246 * std::pow(10.0, -0.678 * h) * std::pow(Rt, -0.268);
        dth = cf / 2 - (h + 2) * th / u * du;
        dY = u * 0.0306 * std::pow(std::max(H1 - 3.0, 1e-3), -0.6169);
    };
    for (std::size_t i = itr + 1; i < m; ++i) {
        const int sub = 4;
        double ds = (s[i] - s[i - 1]) / sub, ss = s[i - 1];
        for (int k = 0; k < sub; ++k) {
            double d1, y1, d2, y2;
            rhs(ss, theta, Y, d1, y1);
            double tp = std::max(theta + ds * d1, 1e-7), Yp = Y + ds * y1;
            rhs(ss + ds, tp, Yp, d2, y2);
            theta = std::max(theta + 0.5 * ds * (d1 + d2), 1e-7);
            Y += 0.5 * ds * (y1 + y2);
            ss += ds;
        }
        double H1 = std::max(Y / (ue[i] * theta), 3.3001);
        H = headH(H1);
        r.dstar[i] = H * theta;
        if (H >= Hsep) {
            r.separated = true;
            r.xsep = x[i];
            for (std::size_t k = i + 1; k < m; ++k) r.dstar[k] = r.dstar[i];  // δ* для вдува заморожена за отрывом
            // для сопротивления θ растёт до задней кромки в оторванном слое (cf ≈ 0), см. kSepGrowth
            for (std::size_t k = i + 1; k < m; ++k) {
                const double u0 = std::max(ue[k - 1], 1e-3), u1 = std::max(ue[k], 1e-3);
                if (u1 < u0) theta *= std::pow(u0 / u1, kSepGrowth);
            }
            r.thetaTE = theta; r.HTE = Hsep; r.ueTE = ue[m - 1];
            return r;
        }
    }
    r.thetaTE = theta; r.HTE = H; r.ueTE = ue[m - 1];
    return r;
}

double squireYoung(double theta, double H, double ue) {
    return 2 * theta * std::pow(std::max(ue, 0.05), (H + 5) / 2);
}

}  // namespace

Airfoil2DPoint PanelAirfoil::solve(double alpha, const ViscousOptions& o) const {
    Airfoil2DPoint out;
    out.alphaDeg = rad2deg(alpha);
    std::vector<double> vn, vt, cp;
    std::vector<double> g = solveGamma(alpha, vn);
    double cl = 0, cm = 0;
    loads(g, alpha, vt, cl, cm, cp);
    out.clInviscid = cl;
    double clAtt = cl, cmAtt = cm;
    double fTop = 1, fBot = 1, cdf = 0;
    if (o.viscous) {
        // длина дуги по контрольным точкам
        std::vector<double> sc(n_, 0.0);
        for (std::size_t i = 1; i < n_; ++i) sc[i] = sc[i - 1] + 0.5 * (S_[i - 1] + S_[i]);
        std::vector<double> vnOld(n_, 0.0);
        for (int it = 0; it < std::max(1, o.couplingIterations); ++it) {
            // точка торможения: vt меняет знак с - на +
            std::size_t k = 0;
            bool found = false;
            for (std::size_t i = 0; i + 1 < n_; ++i)
                if (vt[i] < 0 && vt[i + 1] >= 0) {
                    // ближайший к носку переход знака
                    if (!found || std::abs(xc_[i]) < std::abs(xc_[k])) k = i;
                    found = true;
                }
            if (!found) { out.converged = false; break; }
            double t = vt[k] / (vt[k] - vt[k + 1]);
            double sStag = sc[k] + t * (sc[k + 1] - sc[k]);
            // верх: k+1..n-1, низ: k..0
            std::vector<double> sU, uU, xU, sL, uL, xL;
            for (std::size_t i = k + 1; i < n_; ++i) { sU.push_back(sc[i] - sStag); uU.push_back(vt[i]); xU.push_back(xc_[i]); }
            for (std::size_t i = k + 1; i-- > 0;) { sL.push_back(sStag - sc[i]); uL.push_back(-vt[i]); xL.push_back(xc_[i]); }
            // станции у самой задней кромки (x > 0.985) не считаем: там невязкое торможение без следа
            auto trimTE = [](std::vector<double>& ss, std::vector<double>& uu, std::vector<double>& xx) {
                while (ss.size() > 5 && xx.back() > 0.985) { ss.pop_back(); uu.pop_back(); xx.pop_back(); }
            };
            const std::size_t nU = sU.size(), nL = sL.size();
            trimTE(sU, uU, xU);
            trimTE(sL, uL, xL);
            for (auto& v : sU) v = std::max(v, 1e-6);
            for (auto& v : sL) v = std::max(v, 1e-6);
            BLResult bu = boundaryLayer(sU, uU, xU, o.Re, o.nCrit, o.xtrForcedTop, o.Hsep);
            BLResult bl = boundaryLayer(sL, uL, xL, o.Re, o.nCrit, o.xtrForcedBot, o.Hsep);
            bu.dstar.resize(nU, bu.dstar.empty() ? 0.0 : bu.dstar.back());
            bl.dstar.resize(nL, bl.dstar.empty() ? 0.0 : bl.dstar.back());
            for (std::size_t q = sU.size(); q < nU; ++q) { sU.push_back(sc[k + 1 + q] - sStag); uU.push_back(vt[k + 1 + q]); xU.push_back(xc_[k + 1 + q]); }
            for (std::size_t q = sL.size(); q < nL; ++q) { sL.push_back(sStag - sc[k - q]); uL.push_back(-vt[k - q]); xL.push_back(xc_[k - q]); }
            out.xtrTop = bu.xtr; out.xtrBot = bl.xtr;
            fTop = bu.separated ? bu.xsep : 1.0;
            fBot = bl.separated ? bl.xsep : 1.0;
            out.xsepTop = fTop; out.xsepBot = fBot;
            cdf = squireYoung(bu.thetaTE, bu.HTE, bu.ueTE) + squireYoung(bl.thetaTE, bl.HTE, bl.ueTE);
            // скорость вдува d(Ue δ*)/ds
            std::vector<double> vnNew(n_, 0.0);
            auto blow = [&](const std::vector<double>& s, const std::vector<double>& u, const std::vector<double>& ds,
                            const std::vector<double>& xs, bool upper) {
                const std::size_t mm = s.size();
                std::vector<double> mq(mm);
                for (std::size_t q = 0; q < mm; ++q) mq[q] = std::max(u[q], 0.0) * ds[q];
                for (int pass = 0; pass < 3; ++pass) {  // сглаживание (скачок δ* на переходе)
                    std::vector<double> t2 = mq;
                    for (std::size_t q = 1; q + 1 < mm; ++q) t2[q] = 0.25 * mq[q - 1] + 0.5 * mq[q] + 0.25 * mq[q + 1];
                    mq = t2;
                }
                for (std::size_t q = 0; q < mm; ++q) {
                    std::size_t a = q == 0 ? 0 : q - 1, b = std::min(mm - 1, q + 1);
                    double val = (mq[b] - mq[a]) / std::max(s[b] - s[a], 1e-9);
                    // у задней кромки (без следа) вдув плавно убираем: 0.90 → 0.985
                    if (xs[q] > 0.90) val *= 0.5 * (1 + std::cos(kPi * std::min(1.0, (xs[q] - 0.90) / 0.085)));
                    std::size_t idx = upper ? k + 1 + q : k - q;
                    vnNew[idx] = clampd(val, -0.05, 0.05);
                }
            };
            blow(sU, uU, bu.dstar, xU, true);
            blow(sL, uL, bl.dstar, xL, false);
            for (std::size_t i = 0; i < n_; ++i) vnOld[i] = it == 0 ? o.couplingGain * vnNew[i] : 0.5 * (vnOld[i] + o.couplingGain * vnNew[i]);
            g = solveGamma(alpha, vnOld);
            loads(g, alpha, vt, clAtt, cmAtt, cp);
        }
    }
    // отрыв: модель Кирхгофа по точке отрыва стороны, несущей разрежение
    const double f = std::pow(clampd(clAtt >= 0 ? fTop : fBot, 0.0, 1.0), o.kirchhoffExp);
    const double sf = std::sqrt(clampd(f, 0.0, 1.0));
    const double cnAtt = clAtt * std::cos(alpha);
    const double ccAtt = cnAtt * std::tan(alpha);
    const double cn = cnAtt * std::pow((1 + sf) / 2, 2);
    const double cc = ccAtt * sf;
    double clv = cn * std::cos(alpha) + cc * std::sin(alpha);
    double cdp = std::max(0.0, cn * std::sin(alpha) - cc * std::cos(alpha));
    double cmv = cmAtt + cn * (-0.135 * (1 - f) + 0.04 * std::sin(PI * f * f));
    if (!o.viscous) { clv = clAtt; cdp = 0; cmv = cmAtt; }
    const double beta = std::sqrt(1 - std::pow(clampd(o.Mach, 0.0, 0.7), 2));
    out.cl = clv / beta;
    out.cm = cmv / beta;
    out.cdFriction = cdf;
    out.cdPressure = cdp;
    out.cd = cdf + cdp;
    // Cp в обходе Selig
    for (std::size_t i = n_; i-- > 0;) {
        out.x.push_back(xc_[i]);
        out.y.push_back(yc_[i]);
        out.cp.push_back(cp[i] / beta);
    }
    return out;
}

Polar AirfoilAnalyzer::polar(const Airfoil& af, double Re, double Mach, double a0, double a1, double step,
                             double nCrit, const ProgressSink& sink) {
    Polar p;
    p.airfoil = af.name;
    p.Re = Re; p.Mach = Mach; p.nCrit = nCrit;
    try {
        PanelAirfoil pa(airfoilCoordinates(af, 160));
        ViscousOptions o;
        o.Re = Re; o.Mach = Mach; o.nCrit = nCrit;
        if (step == 0) step = 1;
        int n = static_cast<int>(std::floor((a1 - a0) / step + 1e-9)) + 1;
        for (int i = 0; i < n; ++i) {
            if (sink.isCancelled()) break;
            double a = a0 + i * step;
            Airfoil2DPoint r = pa.solve(deg2rad(a), o);
            p.points.push_back(makePolarPoint(a, r.cl, r.cd, r.cm, r.xtrTop, r.xtrBot));
            if (std::abs(a) < 1e-9 || (i == n / 2 && p.cp.empty())) { p.cpX = r.x; p.cp = r.cp; }
            sink.report(double(i + 1) / n, "поляра " + af.name);
        }
    } catch (const std::exception& e) {
        if (sink.log) sink.log(makeMessage(Message::Level::Error, e.what()));
    }
    return p;
}

}  // namespace vtol::physics
