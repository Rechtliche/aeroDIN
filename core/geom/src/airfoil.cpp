#include "vtol/geom/airfoil.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>

#include "vtol/geom/spline.hpp"

namespace vtol::geom {

AirfoilShape::AirfoilShape(std::string name, std::vector<Vec2> pts) : name_(std::move(name)), pts_(std::move(pts)) {
    if (pts_.size() < 5) throw std::invalid_argument("Профиль \"" + name_ + "\": меньше 5 точек");
}

// Толщина NACA 00xx.
static double nacaThickness(double x, double t, bool closedTE) {
    double a4 = closedTE ? -0.1036 : -0.1015;
    return 5.0 * t * (0.2969 * std::sqrt(x) - 0.1260 * x - 0.3516 * x * x + 0.2843 * x * x * x + a4 * x * x * x * x);
}

template <class CamberFn>
static std::vector<Vec2> buildNaca(int nPanels, double t, bool closedTE, CamberFn camber) {
    int half = std::max(8, nPanels / 2);
    std::vector<Vec2> upper, lower;
    for (int i = 0; i <= half; ++i) {
        double beta = kPi * i / half;
        double x = 0.5 * (1 - std::cos(beta));
        double yt = nacaThickness(x, t, closedTE);
        auto [yc, dyc] = camber(x);
        double th = std::atan(dyc);
        upper.push_back({x - yt * std::sin(th), yc + yt * std::cos(th)});
        lower.push_back({x + yt * std::sin(th), yc - yt * std::cos(th)});
    }
    std::vector<Vec2> pts;
    for (int i = half; i >= 0; --i) pts.push_back(upper[i]);
    for (int i = 1; i <= half; ++i) pts.push_back(lower[i]);
    return pts;
}

AirfoilShape AirfoilShape::naca4(const std::string& d, int nPanels, bool closedTE) {
    if (d.size() != 4 || !std::all_of(d.begin(), d.end(), ::isdigit))
        throw std::invalid_argument("NACA 4: нужно 4 цифры, получено \"" + d + "\"");
    double m = (d[0] - '0') / 100.0, p = (d[1] - '0') / 10.0, t = std::stoi(d.substr(2)) / 100.0;
    auto camber = [&](double x) -> std::pair<double, double> {
        if (m == 0 || p == 0) return {0.0, 0.0};
        if (x < p) return {m / (p * p) * (2 * p * x - x * x), 2 * m / (p * p) * (p - x)};
        return {m / ((1 - p) * (1 - p)) * (1 - 2 * p + 2 * p * x - x * x), 2 * m / ((1 - p) * (1 - p)) * (p - x)};
    };
    return AirfoilShape("NACA " + d, buildNaca(nPanels, t, closedTE, camber));
}

AirfoilShape AirfoilShape::naca5(const std::string& d, int nPanels, bool closedTE) {
    if (d.size() != 5 || !std::all_of(d.begin(), d.end(), ::isdigit))
        throw std::invalid_argument("NACA 5: нужно 5 цифр, получено \"" + d + "\"");
    int L = d[0] - '0', P = d[1] - '0', Q = d[2] - '0';
    double t = std::stoi(d.substr(3)) / 100.0;
    if (Q != 0 || P < 1 || P > 5)
        throw std::invalid_argument("NACA 5: поддержаны только нерефлексные 210..250 (Q=0)");
    static const double mTab[] = {0.0580, 0.1260, 0.2025, 0.2900, 0.3910};
    static const double kTab[] = {361.4, 51.64, 15.957, 6.643, 3.230};
    double m = mTab[P - 1];
    double k1 = kTab[P - 1] * (L * 0.15 / 0.3);  // таблица для Cl расч. 0.3, масштаб по L
    auto camber = [&](double x) -> std::pair<double, double> {
        if (x < m)
            return {k1 / 6 * (x * x * x - 3 * m * x * x + m * m * (3 - m) * x),
                    k1 / 6 * (3 * x * x - 6 * m * x + m * m * (3 - m))};
        return {k1 * m * m * m / 6 * (1 - x), -k1 * m * m * m / 6};
    };
    return AirfoilShape("NACA " + d, buildNaca(nPanels, t, closedTE, camber));
}

AirfoilShape AirfoilShape::fromNacaDesignation(const std::string& s, int nPanels) {
    std::string digits;
    for (char c : s)
        if (std::isdigit((unsigned char)c)) digits += c;
    if (digits.size() == 4) return naca4(digits, nPanels);
    if (digits.size() == 5) return naca5(digits, nPanels);
    throw std::invalid_argument("Не NACA 4/5: \"" + s + "\"");
}

static bool parsePair(const std::string& line, double& a, double& b) {
    std::string l = line;
    std::replace(l.begin(), l.end(), ',', ' ');
    std::istringstream ss(l);
    if (!(ss >> a >> b)) return false;
    std::string rest;
    return !(ss >> rest);  // только два числа в строке
}

AirfoilShape AirfoilShape::parseDat(const std::string& text, const std::string& fallbackName) {
    std::istringstream in(text);
    std::string line, name;
    std::vector<Vec2> raw;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        double a, b;
        if (parsePair(line, a, b)) raw.push_back({a, b});
        else if (raw.empty() && name.empty()) {
            auto f = line.find_first_not_of(" \t");
            if (f != std::string::npos) name = line.substr(f);
        }
    }
    if (name.empty()) name = fallbackName;
    if (raw.size() < 5) throw std::runtime_error("Профиль: мало точек в .dat");
    std::vector<Vec2> pts;
    if (raw[0].x > 1.5 && raw[0].y > 1.5) {  // Lednicer: первая строка — числа точек
        size_t nu = size_t(raw[0].x), nl = size_t(raw[0].y);
        if (raw.size() < 1 + nu + nl) throw std::runtime_error("Профиль Lednicer: не хватает точек");
        for (size_t i = nu; i >= 1; --i) pts.push_back(raw[i]);  // верх: TE -> LE
        size_t s = 1 + nu;
        size_t from = (raw[s] == raw[1]) ? 1 : 0;  // общий носок не дублируем
        for (size_t i = from; i < nl; ++i) pts.push_back(raw[s + i]);
    } else {
        pts = raw;
    }
    // Если записан от носка (некоторые файлы) — оставляем, normalized() это не исправит,
    // поэтому проверим направление: первая точка должна быть у задней кромки.
    if (pts.front().x < 0.5 && pts.back().x < 0.5)
        throw std::runtime_error("Профиль: порядок точек не Selig/Lednicer (начинается у носка?)");
    // Ориентация Selig: верх первым (y первой половины больше).
    AirfoilShape af(name, pts);
    size_t ile = af.leadingEdgeIndex();
    double yFirst = pts[ile / 2].y, ySecond = pts[(ile + pts.size()) / 2].y;
    if (yFirst < ySecond) std::reverse(af.pts_.begin(), af.pts_.end());
    return af;
}

AirfoilShape AirfoilShape::loadDat(const std::string& path) {
    std::ifstream f(path);
    if (!f) throw std::runtime_error("Не удалось открыть " + path);
    std::stringstream ss;
    ss << f.rdbuf();
    std::string stem = path.substr(path.find_last_of("/\\") + 1);
    return parseDat(ss.str(), stem);
}

void AirfoilShape::saveDat(const std::string& path) const {
    std::ofstream f(path);
    if (!f) throw std::runtime_error("Не удалось записать " + path);
    f << name_ << '\n';
    f.setf(std::ios::fixed);
    f.precision(6);
    for (const auto& p : pts_) f << "  " << p.x << "  " << p.y << '\n';
}

AirfoilShape AirfoilShape::fromContract(const vtol::Airfoil& af, int nPanels) {
    if (af.xy.empty()) return fromNacaDesignation(af.name, nPanels);
    std::vector<Vec2> pts;
    pts.reserve(af.xy.size());
    for (const auto& p : af.xy) pts.push_back({p[0], p[1]});
    return AirfoilShape(af.name, std::move(pts));
}

vtol::Airfoil AirfoilShape::toContract() const {
    vtol::Airfoil a;
    a.name = name_;
    for (const auto& p : pts_) a.xy.push_back({p.x, p.y});
    return a;
}

size_t AirfoilShape::leadingEdgeIndex() const {
    size_t ile = 0;
    for (size_t i = 1; i < pts_.size(); ++i)
        if (pts_[i].x < pts_[ile].x) ile = i;
    return ile;
}

AirfoilShape AirfoilShape::normalized() const {
    size_t ile = leadingEdgeIndex();
    Vec2 le = pts_[ile];
    Vec2 te = (pts_.front() + pts_.back()) * 0.5;
    Vec2 c = te - le;
    double chord = norm(c);
    double ang = std::atan2(c.y, c.x);
    double cs = std::cos(-ang), sn = std::sin(-ang);
    std::vector<Vec2> out;
    for (const auto& p : pts_) {
        Vec2 q = p - le;
        out.push_back({(q.x * cs - q.y * sn) / chord, (q.x * sn + q.y * cs) / chord});
    }
    return AirfoilShape(name_, out);
}

AirfoilShape AirfoilShape::repanel(int nPanels, double k) const {
    // Сплайн по длине дуги, носок — точка минимума x сплайна (уточняем на сплайне).
    std::vector<double> s(pts_.size()), xs(pts_.size()), ys(pts_.size());
    s[0] = 0;
    for (size_t i = 0; i < pts_.size(); ++i) {
        xs[i] = pts_[i].x;
        ys[i] = pts_[i].y;
        if (i) s[i] = s[i - 1] + norm(pts_[i] - pts_[i - 1]);
    }
    CubicSpline sx(s, xs), sy(s, ys);
    size_t ile = leadingEdgeIndex();
    // уточнить sLE: минимум x(s) около ile (золотое сечение)
    double a = s[ile > 0 ? ile - 1 : 0], b = s[std::min(ile + 1, pts_.size() - 1)];
    for (int it = 0; it < 60; ++it) {
        double m1 = a + (b - a) * 0.382, m2 = a + (b - a) * 0.618;
        if (sx(m1) < sx(m2)) b = m2; else a = m1;
    }
    double sLE = 0.5 * (a + b), sEnd = s.back();
    int nu = std::max(4, nPanels / 2), nl = std::max(4, nPanels - nu);
    auto dist = [k](double t) { return (1 - k) * t + k * 0.5 * (1 - std::cos(kPi * t)); };
    std::vector<Vec2> out;
    for (int i = 0; i <= nu; ++i) {
        double ss = sLE * dist(double(i) / nu);
        out.push_back({sx(ss), sy(ss)});
    }
    for (int i = 1; i <= nl; ++i) {
        double ss = sLE + (sEnd - sLE) * dist(double(i) / nl);
        out.push_back({sx(ss), sy(ss)});
    }
    return AirfoilShape(name_, out);
}

static double interpSide(const std::vector<Vec2>& side, double x) {
    // side упорядочен по возрастанию x
    if (x <= side.front().x) return side.front().y;
    if (x >= side.back().x) return side.back().y;
    auto it = std::lower_bound(side.begin(), side.end(), x, [](const Vec2& p, double v) { return p.x < v; });
    const Vec2& b = *it;
    const Vec2& a = *(it - 1);
    double t = (b.x - a.x) > 0 ? (x - a.x) / (b.x - a.x) : 0;
    return a.y + t * (b.y - a.y);
}

double AirfoilShape::yUpper(double x) const {
    size_t ile = leadingEdgeIndex();
    std::vector<Vec2> up(pts_.begin(), pts_.begin() + ile + 1);
    std::reverse(up.begin(), up.end());
    return interpSide(up, x);
}
double AirfoilShape::yLower(double x) const {
    size_t ile = leadingEdgeIndex();
    std::vector<Vec2> lo(pts_.begin() + ile, pts_.end());
    return interpSide(lo, x);
}

AirfoilProperties AirfoilShape::properties() const {
    AirfoilProperties pr;
    size_t ile = leadingEdgeIndex();
    double x0 = pts_[ile].x;
    double x1 = std::max(pts_.front().x, pts_.back().x);
    for (int i = 0; i <= 400; ++i) {
        double x = x0 + (x1 - x0) * i / 400.0;
        double t = thicknessAt(x), c = camberAt(x);
        if (t > pr.maxThickness) { pr.maxThickness = t; pr.xMaxThickness = x; }
        if (std::fabs(c) > std::fabs(pr.maxCamber)) { pr.maxCamber = c; pr.xMaxCamber = x; }
    }
    pr.teThickness = norm(pts_.front() - pts_.back());
    double A = 0;
    for (size_t i = 0; i + 1 < pts_.size(); ++i) A += pts_[i].x * pts_[i + 1].y - pts_[i + 1].x * pts_[i].y;
    A += pts_.back().x * pts_.front().y - pts_.front().x * pts_.back().y;
    pr.area = std::fabs(A) * 0.5;
    if (ile > 0 && ile + 1 < pts_.size()) {  // окружность через 3 точки
        Vec2 a = pts_[ile - 1], b = pts_[ile], c = pts_[ile + 1];
        double la = norm(b - c), lb = norm(a - c), lc = norm(a - b);
        double cr = std::fabs((b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x));
        if (cr > 0) pr.leRadius = la * lb * lc / (2 * cr);
    }
    return pr;
}

AirfoilShape AirfoilShape::withFlap(double xHinge, double deflDeg) const {
    double yh = camberAt(xHinge);
    double a = -deg2rad(deflDeg);  // вниз = поворот по часовой
    double cs = std::cos(a), sn = std::sin(a);
    std::vector<Vec2> out;
    for (const auto& p : pts_) {
        if (p.x <= xHinge) { out.push_back(p); continue; }
        double dx = p.x - xHinge, dy = p.y - yh;
        out.push_back({xHinge + dx * cs - dy * sn, yh + dx * sn + dy * cs});
    }
    // ДОПУЩЕНИЕ: без скругления у шарнира; на верхней поверхности возможен излом/нахлёст
    // при больших углах. Для панельного метода до ~15° это приемлемо.
    return AirfoilShape(name_ + " flap " + std::to_string(int(std::lround(deflDeg))), out);
}

}  // namespace vtol::geom
