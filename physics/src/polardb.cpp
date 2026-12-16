#include "vtol/physics/polardb.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <sstream>
#include <stdexcept>

namespace vtol::physics {

std::string airfoilKey(const Airfoil& af) {
    std::ostringstream os;
    os << af.name;
    if (!af.xy.empty()) {
        std::size_t h = af.xy.size();
        for (auto& p : af.xy) {
            h ^= std::hash<double>{}(p[0]) + 0x9e3779b9 + (h << 6) + (h >> 2);
            h ^= std::hash<double>{}(p[1]) + 0x9e3779b9 + (h << 6) + (h >> 2);
        }
        os << "#" << h;
    }
    if (!af.polars.empty()) {
        std::size_t h = af.polars.size();
        auto mix = [&h](double v) { h ^= std::hash<double>{}(v) + 0x9e3779b9 + (h << 6) + (h >> 2); };
        for (auto& m : af.polars) {
            mix(m.Re);
            mix(m.Mach);
            mix(static_cast<double>(m.rows.size()));
            for (auto& r : m.rows) for (double v : r) mix(v);
        }
        os << "|P" << h;
    }
    return os.str();
}

PolarDB& PolarDB::instance() {
    static PolarDB db;
    return db;
}

const std::vector<double>& PolarDB::reGrid() {
    static const std::vector<double> g{2.5e4, 5e4, 1e5, 2e5, 4e5, 8e5, 1.6e6, 3.2e6, 6.4e6};
    return g;
}

void PolarDB::setOptions(const PolarDBOptions& o) {
    std::lock_guard<std::mutex> lk(m_);
    opt_ = o;
    cache_.clear();
}
PolarDBOptions PolarDB::options() const {
    std::lock_guard<std::mutex> lk(m_);
    return opt_;
}
void PolarDB::clear() {
    std::lock_guard<std::mutex> lk(m_);
    cache_.clear();
}
MeasuredPolar parseXfoilPolar(const std::string& text) {
    MeasuredPolar p;
    p.format = "xfoil";
    p.source = "XFOIL";
    std::istringstream in(text);
    std::string line;
    bool table = false;
    while (std::getline(in, line)) {
        if (!table) {
            if (line.find("XFOIL") != std::string::npos && line.find("Version") != std::string::npos) {
                std::istringstream ls(line.substr(line.find("Version") + 7));
                std::string v;
                ls >> v;
                p.source = "XFOIL " + v;
            }
            auto r = line.find("Re =");
            if (r != std::string::npos) {
                // "Mach =   0.000     Re =     1.000 e 6     Ncrit =   9.000" — мантисса и порядок через пробел
                std::istringstream ls(line.substr(r + 4));
                double mant = 0; std::string e; int ex = 0;
                ls >> mant >> e >> ex;
                p.Re = mant * std::pow(10.0, e == "e" ? ex : 0);
                auto m = line.find("Mach =");
                if (m != std::string::npos) p.Mach = std::atof(line.c_str() + m + 6);
                auto n = line.find("Ncrit =");
                if (n != std::string::npos) p.nCrit = std::atof(line.c_str() + n + 7);
            }
            if (line.find("------") != std::string::npos) table = true;
            continue;
        }
        std::istringstream ls(line);
        double a, cl, cd, cdp, cm;
        if (ls >> a >> cl >> cd >> cdp >> cm) p.rows.push_back({a, cl, cd, cm});
    }
    if (!(p.Re > 0) || p.rows.size() < 2) throw std::runtime_error("parseXfoilPolar: не найдено Re или точек поляры");
    std::sort(p.rows.begin(), p.rows.end(), [](const auto& x, const auto& y) { return x[0] < y[0]; });
    return p;
}

namespace {
// внешние поляры профиля с данными, по возрастанию Re
std::vector<const MeasuredPolar*> usablePolars(const Airfoil& af) {
    std::vector<const MeasuredPolar*> v;
    for (const auto& p : af.polars)
        if (p.Re > 0 && p.rows.size() >= 8) v.push_back(&p);
    std::sort(v.begin(), v.end(), [](const MeasuredPolar* a, const MeasuredPolar* b) { return a->Re < b->Re; });
    return v;
}
}  // namespace

std::string polarSourceNote(const Airfoil& af, double Re) {
    auto v = usablePolars(af);
    if (v.empty()) return "";
    std::ostringstream os;
    os.precision(2);
    os << af.name << ": внешние поляры";
    for (auto* p : v) os << " [" << (p->source.empty() ? p->file : p->source) << ", Re " << std::scientific << p->Re << "]";
    os << std::defaultfloat << " при Re " << std::scientific << Re;
    if (Re < v.front()->Re / 1.5 || Re > v.back()->Re * 1.5) os << " — вне диапазона данных, взята ближайшая";
    return os.str();
}

void Polar360::eval(double a, double& c_l, double& c_d, double& c_m) const {
    double d = rad2deg(a);
    while (d > 180) d -= 360;
    while (d < -180) d += 360;
    c_l = interp1(alphaDeg, cl, d);
    c_d = interp1(alphaDeg, cd, d);
    c_m = interp1(alphaDeg, cm, d);
}

std::shared_ptr<const Polar360> PolarDB::build(const Airfoil& af, double Re) const {
    auto t = std::make_shared<Polar360>();
    t->airfoil = af.name;
    t->Re = Re;
    std::vector<double> A, L, D, M;
    PolarDBOptions opt;
    {
        std::lock_guard<std::mutex> lk(m_);
        opt = opt_;
    }
    const auto meas = usablePolars(af);
    double dataMach = 0;  // Mach, при котором сняты данные таблицы (airfoil2d — несжимаемый, 0)
    if (!meas.empty()) {
        // внешние поляры: две соседние по Re, общий диапазон углов, шаг 1°
        std::size_t j = 0;
        while (j + 1 < meas.size() && meas[j + 1]->Re < Re) ++j;
        const MeasuredPolar& p0 = *meas[j];
        const MeasuredPolar& p1 = *meas[std::min(j + 1, meas.size() - 1)];
        double t = 0;
        if (p1.Re > p0.Re) t = clampd((std::log(Re) - std::log(p0.Re)) / (std::log(p1.Re) - std::log(p0.Re)), 0.0, 1.0);
        auto col = [](const MeasuredPolar& p, int c) {
            std::vector<double> v;
            for (const auto& r : p.rows) v.push_back(r[static_cast<std::size_t>(c)]);
            return v;
        };
        const auto a0 = col(p0, 0), a1 = col(p1, 0);
        const double lo = std::max(a0.front(), a1.front()), hi = std::min(a0.back(), a1.back());
        dataMach = (1 - t) * p0.Mach + t * p1.Mach;
        for (double a = std::ceil(lo); a <= hi + 1e-9; a += 1) {
            A.push_back(a);
            L.push_back((1 - t) * interp1(a0, col(p0, 1), a) + t * interp1(a1, col(p1, 1), a));
            D.push_back((1 - t) * interp1(a0, col(p0, 2), a) + t * interp1(a1, col(p1, 2), a));
            M.push_back((1 - t) * interp1(a0, col(p0, 3), a) + t * interp1(a1, col(p1, 3), a));
        }
    }
    if (A.size() < 8) {  // нет внешних данных (или их мало) — расчёт airfoil2d
        A.clear(); L.clear(); D.clear(); M.clear();
        dataMach = 0;
        PanelAirfoil pa(airfoilCoordinates(af, 160));
        ViscousOptions vo;
        vo.Re = Re;
        vo.nCrit = opt.nCrit;
        for (double a = opt.alphaFromDeg; a <= opt.alphaToDeg + 1e-9; a += opt.stepDeg) {
            Airfoil2DPoint r = pa.solve(deg2rad(a), vo);
            A.push_back(a); L.push_back(r.cl); D.push_back(r.cd); M.push_back(r.cm);
        }
    }
    t->machData = dataMach;
    const std::size_t n = A.size();
    const double stepDeg = A.size() > 1 ? A[1] - A[0] : 1.0;
    // линейный участок: МНК по углам -4…+6°
    double sx = 0, sy = 0, sxx = 0, sxy = 0; int k = 0;
    for (std::size_t i = 0; i < n; ++i)
        if (A[i] >= -4 && A[i] <= 6) { double x = deg2rad(A[i]); sx += x; sy += L[i]; sxx += x * x; sxy += x * L[i]; ++k; }
    double slope = (k * sxy - sx * sy) / std::max(1e-12, k * sxx - sx * sx);
    double icpt = (sy - slope * sx) / std::max(1, k);
    t->clAlpha = slope;
    t->alpha0Deg = rad2deg(-icpt / slope);
    // срыв: максимум и минимум Cl
    std::size_t iMax = 0, iMin = 0;
    for (std::size_t i = 0; i < n; ++i) {
        if (A[i] >= 0 && L[i] > L[iMax]) iMax = i;
        if (A[i] <= 0 && L[i] < L[iMin]) iMin = i;
    }
    t->clMax = L[iMax]; t->alphaClMaxDeg = A[iMax];
    t->clMin = L[iMin]; t->alphaClMinDeg = A[iMin];
    t->cdMin = *std::min_element(D.begin(), D.end());
    // границы, до которых доверяем расчёту ПС: срыв + 6° (не дальше расчётного диапазона)
    std::size_t iHi = std::min(n - 1, iMax + static_cast<std::size_t>(6 / stepDeg));
    std::size_t iLo = iMin > static_cast<std::size_t>(4 / stepDeg) ? iMin - static_cast<std::size_t>(4 / stepDeg) : 0;
    const double cdMax = opt.cdMax90;
    // Виттерн–Корриган от точки (as, cls, cds)
    auto viterna = [cdMax](double as, double cls, double cds, double a, double& c_l, double& c_d) {
        const double B1 = cdMax;
        const double B2 = (cds - cdMax * std::sin(as) * std::sin(as)) / std::cos(as);
        const double A1 = B1 / 2;
        const double A2 = (cls - cdMax * std::sin(as) * std::cos(as)) * std::sin(as) / (std::cos(as) * std::cos(as));
        c_d = B1 * std::sin(a) * std::sin(a) + B2 * std::cos(a);
        c_l = A1 * std::sin(2 * a) + A2 * std::cos(a) * std::cos(a) / std::sin(a);
    };
    const double asH = deg2rad(A[iHi]), asL = deg2rad(A[iLo]);
    const double clH = L[iHi], cdH = D[iHi], clL = L[iLo], cdL = D[iLo];
    // момент вне расчётного диапазона: Cm = -Cn·(x_cp - 0.25), x_cp → 0.5c при 90°, сшивка по значению
    auto cmPost = [](double a, double c_l, double c_d) {
        double cn = c_l * std::cos(a) + c_d * std::sin(a);
        double xcp = 0.25 + 0.25 * std::min(1.0, 2 * std::abs(a) / kPi);
        return -cn * (xcp - 0.25);
    };
    const double cmOffH = M[iHi] - cmPost(asH, clH, cdH);
    const double cmOffL = M[iLo] - cmPost(asL, clL, cdL);
    // прямое обтекание, β ∈ [-90°, 90°]
    auto forward = [&](double bd, double& c_l, double& c_d, double& c_m) {
        const double b = deg2rad(bd);
        if (bd > A[iHi]) {
            viterna(asH, clH, cdH, b, c_l, c_d);
            c_m = cmPost(b, c_l, c_d) + cmOffH * (1 - std::min(1.0, (bd - A[iHi]) / 60.0));
        } else if (bd < A[iLo]) {
            viterna(asL, clL, cdL, b, c_l, c_d);
            c_m = cmPost(b, c_l, c_d) + cmOffL * (1 - std::min(1.0, (A[iLo] - bd) / 60.0));
        } else {
            c_l = interp1(A, L, bd); c_d = interp1(A, D, bd); c_m = interp1(A, M, bd);
        }
    };
    auto push = [&](double ad) {
        double c_l, c_d, c_m;
        if (ad > 90 || ad < -90) {  // обратное обтекание (от задней кромки): -0,7·Cl зеркального угла
            const double bd = ad > 0 ? 180 - ad : -180 - ad;
            forward(bd, c_l, c_d, c_m);
            c_l *= -0.7;
            c_m = cmPost(deg2rad(ad), c_l, c_d);
        } else {
            forward(ad, c_l, c_d, c_m);
        }
        t->alphaDeg.push_back(ad); t->cl.push_back(c_l); t->cd.push_back(c_d); t->cm.push_back(c_m);
    };
    for (double ad = -180; ad < A[iLo] - 1e-9; ad += (ad < -40 ? 2 : 1)) push(ad);
    for (std::size_t i = iLo; i <= iHi; ++i) push(A[i]);
    for (double ad = std::ceil(A[iHi] + 1); ad <= 180 + 1e-9; ad += (ad < 40 ? 1 : 2)) push(ad);
    // гарантия: cd > 0
    for (auto& v : t->cd) v = std::max(v, t->cdMin);
    return t;
}

std::shared_ptr<const Polar360> PolarDB::table(const Airfoil& af, double Re) { return table(airfoilKey(af), af, Re); }

std::shared_ptr<const Polar360> PolarDB::table(const std::string& afKey, const Airfoil& af, double Re) {
    const std::string key = afKey + "@" + std::to_string(static_cast<long long>(Re));
    std::promise<std::shared_ptr<const Polar360>> mine;
    std::shared_future<std::shared_ptr<const Polar360>> f;
    bool owner = false;
    {
        std::lock_guard<std::mutex> lk(m_);
        auto it = cache_.find(key);
        if (it != cache_.end()) {
            f = it->second;
        } else {
            f = mine.get_future().share();
            cache_.emplace(key, f);
            owner = true;
        }
    }
    if (!owner) return f.get();  // строит другой поток (параллельная развёртка): ждём его, а не строим заново
    try {
        mine.set_value(build(af, Re));  // вне блокировки
    } catch (...) {
        {
            std::lock_guard<std::mutex> lk(m_);
            cache_.erase(key);  // следующий вызов попробует снова
        }
        mine.set_exception(std::current_exception());
    }
    return f.get();
}

double PolarDB::clMaxAt(const Airfoil& af, double Re) {
    const auto& g = reGrid();
    Re = clampd(Re, g.front(), g.back());
    std::size_t i = 1;
    while (i + 1 < g.size() && g[i] < Re) ++i;
    const double t = (std::log(Re) - std::log(g[i - 1])) / (std::log(g[i]) - std::log(g[i - 1]));
    return (1 - t) * table(af, g[i - 1])->clMax + t * table(af, g[i])->clMax;
}

void PolarDB::eval(const Airfoil& af, double Re, double Mach, double a, double& cl, double& cd, double& cm) {
    Lookup lk(af);
    eval(lk, Re, Mach, a, cl, cd, cm);
}

PolarDB::Lookup::Lookup(const Airfoil& a) : af(&a), key(airfoilKey(a)), t(reGrid().size()) {}

void PolarDB::eval(Lookup& lk, double Re, double Mach, double a, double& cl, double& cd, double& cm) {
    const auto& g = reGrid();
    Re = clampd(Re, g.front(), g.back());
    std::size_t i = 1;
    while (i + 1 < g.size() && g[i] < Re) ++i;
    const double t = (std::log(Re) - std::log(g[i - 1])) / (std::log(g[i]) - std::log(g[i - 1]));
    double l0, d0, m0, l1, d1, m1;
    if (!lk.t[i - 1]) lk.t[i - 1] = table(lk.key, *lk.af, g[i - 1]);
    if (!lk.t[i]) lk.t[i] = table(lk.key, *lk.af, g[i]);
    const auto& t0 = lk.t[i - 1];
    const auto& t1 = lk.t[i];
    t0->eval(a, l0, d0, m0);
    t1->eval(a, l1, d1, m1);
    cl = l0 + t * (l1 - l0);
    cd = d0 + t * (d1 - d0);
    cm = m0 + t * (m1 - m0);
    // Прандтль–Глауэрт от Mach, при котором сняты данные таблицы, до Mach расчёта:
    // airfoil2d несжимаемый (M_data = 0); внешняя поляра уже содержит сжимаемость своего Mach
    auto beta = [](double m) { return std::sqrt(1 - std::pow(clampd(m, 0.0, 0.7), 2)); };
    const double mData = (1 - t) * t0->machData + t * t1->machData;
    const double k = beta(mData) / beta(Mach);
    cl *= k;
    cm *= k;
}

}  // namespace vtol::physics
