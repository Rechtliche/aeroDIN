#include "vtol/physics/stability.hpp"

#include <algorithm>
#include <cmath>

#include "vtol/physics/wing_geometry.hpp"

#include "contract_init.hpp"

namespace vtol::physics {

namespace {

struct StabCoef { double CL, CD, CY, Cl, Cm, Cn; };

StabCoef stabAxes(const Coefficients& k, double a) {
    return {k.CL, k.CD, k.CY, k.Cl * std::cos(a) + k.Cn * std::sin(a), k.Cm, k.Cn * std::cos(a) - k.Cl * std::sin(a)};
}

}  // namespace

StabilityDerivatives computeDerivatives(const Aircraft& ac, const FlightCondition& fc0, const EvalOptions& opt0,
                                        const Vec3& cg, bool linear) {
    StabilityDerivatives d;
    EvalOptions opt = opt0;
    opt.fields = false;
    if (linear) { opt.viscous = false; opt.rotors = false; opt.slipstream = false; }
    Aircraft acRef = ac;
    acRef.refPoint = cg;
    opt.refMode = "ref";
    const MacInfo mac = meanAerodynamicChord(ac);
    const double c = ac.refChord > 0 ? ac.refChord : mac.mac;
    const double b = ac.refSpan > 0 ? ac.refSpan : mac.span;
    const double V = std::max(airVelocity(fc0).norm(), 1e-3);
    const double a0 = deg2rad(fc0.alphaDeg);
    auto run = [&](const FlightCondition& f) {
        AircraftEval e = evaluateAircraft(acRef, f, opt);
        return stabAxes(e.pr.coeffs, deg2rad(f.alphaDeg));
    };
    const double h = 0.5;  // град
    FlightCondition fp = fc0, fm = fc0;
    fp.alphaDeg += h; fm.alphaDeg -= h;
    StabCoef ap = run(fp), am = run(fm);
    const double ha = deg2rad(2 * h);
    d.CLa = (ap.CL - am.CL) / ha;
    d.Cma = (ap.Cm - am.Cm) / ha;
    fp = fc0; fm = fc0;
    fp.betaDeg += h; fm.betaDeg -= h;
    StabCoef bp = run(fp), bm = run(fm);
    d.CYb = (bp.CY - bm.CY) / ha;
    d.Clb = (bp.Cl - bm.Cl) / ha;
    d.Cnb = (bp.Cn - bm.Cn) / ha;
    // угловые скорости в осях устойчивости: p̂ = p'b/2V, q̂ = qc/2V, r̂ = r'b/2V
    auto rate = [&](double ph, double qh, double rh) {
        FlightCondition f = fc0;
        const double ps = ph * 2 * V / b, q = qh * 2 * V / c, rs = rh * 2 * V / b;
        f.omega = {ps * std::cos(a0) - rs * std::sin(a0), q, ps * std::sin(a0) + rs * std::cos(a0)};
        return run(f);
    };
    const double hr = 0.01;
    StabCoef pp = rate(hr, 0, 0), pm = rate(-hr, 0, 0);
    d.Clp = (pp.Cl - pm.Cl) / (2 * hr);
    d.Cnp = (pp.Cn - pm.Cn) / (2 * hr);
    StabCoef qp = rate(0, hr, 0), qm = rate(0, -hr, 0);
    d.CLq = (qp.CL - qm.CL) / (2 * hr);
    d.Cmq = (qp.Cm - qm.Cm) / (2 * hr);
    StabCoef rp = rate(0, 0, hr), rm = rate(0, 0, -hr);
    d.Cnr = (rp.Cn - rm.Cn) / (2 * hr);
    d.Clr = (rp.Cl - rm.Cl) / (2 * hr);
    // рули: каждый вход sym / anti отдельно
    for (const auto& s : ac.surfaces)
        for (const auto& cs : s.controls) {
            for (int kind = 0; kind < 2; ++kind) {
                if ((kind == 0 && cs.gainSym == 0) || (kind == 1 && cs.gainAnti == 0)) continue;
                const std::string key = cs.name + (kind == 0 ? "_sym" : "_anti");
                if (d.dControl.count(key)) continue;
                FlightCondition f1 = fc0, f2 = fc0;
                const double base = fc0.controlsDeg.count(key) ? fc0.controlsDeg.at(key) : 0.0;
                f1.controlsDeg.erase(cs.name); f2.controlsDeg.erase(cs.name);
                f1.controlsDeg[key] = base + 1; f2.controlsDeg[key] = base - 1;
                StabCoef c1 = run(f1), c2 = run(f2);
                Coefficients dc;
                const double hd = deg2rad(2.0);
                dc.CL = (c1.CL - c2.CL) / hd; dc.CD = (c1.CD - c2.CD) / hd; dc.CY = (c1.CY - c2.CY) / hd;
                dc.Cl = (c1.Cl - c2.Cl) / hd; dc.Cm = (c1.Cm - c2.Cm) / hd; dc.Cn = (c1.Cn - c2.Cn) / hd;
                d.dControl[key] = dc;
            }
        }
    d.neutralPointX = std::abs(d.CLa) > 1e-9 ? cg.x - d.Cma / d.CLa * c : 0;
    d.staticMarginMac = c > 0 ? (d.neutralPointX - cg.x) / c : 0;
    return d;
}

std::vector<std::complex<double>> polyRoots(const std::vector<double>& a) {
    using C = std::complex<double>;
    std::size_t n = a.size() - 1;
    std::vector<C> r;
    if (n == 0 || a[0] == 0) return r;
    std::vector<double> p(a.size());
    for (std::size_t i = 0; i < a.size(); ++i) p[i] = a[i] / a[0];
    double scale = 1;
    for (std::size_t i = 1; i <= n; ++i) scale = std::max(scale, std::pow(std::abs(p[i]), 1.0 / i));
    r.resize(n);
    for (std::size_t i = 0; i < n; ++i) r[i] = scale * std::polar(1.0, 2 * kPi * i / n + 0.4);
    auto eval = [&](C z) { C v = 1; for (std::size_t i = 1; i <= n; ++i) v = v * z + p[i]; return v; };
    for (int it = 0; it < 500; ++it) {
        double maxd = 0;
        for (std::size_t i = 0; i < n; ++i) {
            C den = 1;
            for (std::size_t j = 0; j < n; ++j) if (j != i) den *= (r[i] - r[j]);
            if (std::abs(den) < 1e-300) den = 1e-300;
            C dz = eval(r[i]) / den;
            r[i] -= dz;
            maxd = std::max(maxd, std::abs(dz));
        }
        if (maxd < 1e-13 * scale) break;
    }
    for (auto& z : r) if (std::abs(z.imag()) < 1e-9 * std::max(1.0, std::abs(z))) z = {z.real(), 0};
    return r;
}

std::vector<std::complex<double>> eigenvalues(const std::vector<std::vector<double>>& A) {
    // Фаддеев–Леверье: p(λ) = λⁿ + c1 λⁿ⁻¹ + … + cn
    const std::size_t n = A.size();
    std::vector<std::vector<double>> M(n, std::vector<double>(n, 0.0)), AM(n, std::vector<double>(n));
    std::vector<double> c(n + 1, 0.0);
    c[0] = 1;
    for (std::size_t k = 1; k <= n; ++k) {
        // M_k = A M_{k-1} + c_{k-1} I
        std::vector<std::vector<double>> Mn(n, std::vector<double>(n, 0.0));
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j) {
                double s = 0;
                for (std::size_t l = 0; l < n; ++l) s += A[i][l] * M[l][j];
                Mn[i][j] = s + (i == j ? c[k - 1] : 0.0);
            }
        M = Mn;
        double tr = 0;
        for (std::size_t i = 0; i < n; ++i) {
            double s = 0;
            for (std::size_t l = 0; l < n; ++l) s += A[i][l] * M[l][i];
            tr += s;
        }
        c[k] = -tr / static_cast<double>(k);
    }
    return polyRoots(c);
}

ModesResult computeModes(const StabilityDerivatives& d, const Coefficients& tr, const MassProperties& mp, double V,
                         double rho, double S, double c, double b, double alpha) {
    ModesResult res;
    if (mp.mass <= 0 || V <= 0.5) { res.note = "нет масс или скорости"; return res; }
    const double g = 9.80665, m = mp.mass, q = 0.5 * rho * V * V;
    // тензор в связанных осях (X вперёд, Z вниз): Ixz = Σ m X Z = Σ m x z (геом.) = −J_xz
    const Mat3& J = mp.inertia;
    double Ix = J[0][0], Iy = J[1][1], Iz = J[2][2], Ixz = -J[0][2];
    // в оси устойчивости (поворот на α вокруг Y)
    {
        const double ca = std::cos(alpha), sa = std::sin(alpha);
        const double T[3][3] = {{Ix, 0, -Ixz}, {0, Iy, 0}, {-Ixz, 0, Iz}};
        const double R[3][3] = {{ca, 0, sa}, {0, 1, 0}, {-sa, 0, ca}};
        double Ts[3][3] = {};
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                for (int k = 0; k < 3; ++k)
                    for (int l = 0; l < 3; ++l) Ts[i][j] += R[i][k] * T[k][l] * R[j][l];
        Ix = Ts[0][0]; Iz = Ts[2][2]; Ixz = -Ts[0][2];
    }
    if (Ix <= 0 || Iy <= 0 || Iz <= 0) { res.note = "моменты инерции не заданы"; return res; }
    // ---- боковое движение [β, p, r, φ]
    const double Yb = q * S * d.CYb / m;
    const double Lb = q * S * b * d.Clb / Ix, Lp = q * S * b * b * d.Clp / (2 * Ix * V), Lr = q * S * b * b * d.Clr / (2 * Ix * V);
    const double Nb = q * S * b * d.Cnb / Iz, Np = q * S * b * b * d.Cnp / (2 * Iz * V), Nr = q * S * b * b * d.Cnr / (2 * Iz * V);
    const double den = 1 - Ixz * Ixz / (Ix * Iz);
    auto Lpr = [&](double L, double N) { return (L + Ixz / Ix * N) / den; };
    auto Npr = [&](double L, double N) { return (N + Ixz / Iz * L) / den; };
    std::vector<std::vector<double>> Alat = {
        {Yb / V, 0, -1, g / V},
        {Lpr(Lb, Nb), Lpr(Lp, Np), Lpr(Lr, Nr), 0},
        {Npr(Lb, Nb), Npr(Lp, Np), Npr(Lr, Nr), 0},
        {0, 1, 0, 0}};
    auto lat = eigenvalues(Alat);
    // ---- продольное движение [u, w, q, θ]
    const double CD = std::max(tr.CD, 0.0), CL = tr.CL;
    const double Xu = -2 * q * S * CD / (m * V);
    const double CDa = 2 * CL * d.CLa / (kPi * (b * b / S) * 0.85);  // индуктивная часть CDα (e ≈ 0,85)
    const double Xw = q * S * (CL - CDa) / (m * V);
    const double Zu = -2 * q * S * CL / (m * V);
    const double Zw = -q * S * (d.CLa + CD) / (m * V);
    const double Zq = -q * S * c * d.CLq / (2 * m * V);
    const double Mw = q * S * c * d.Cma / (Iy * V);
    const double Mq = q * S * c * c * d.Cmq / (2 * Iy * V);
    std::vector<std::vector<double>> Alon = {
        {Xu, Xw, 0, -g},
        {Zu, Zw, V + Zq, 0},
        {0, Mw, Mq, 0},
        {0, 0, 1, 0}};
    auto lon = eigenvalues(Alon);
    auto mk = [](const std::string& n, std::complex<double> l) {
        Mode md;
        md.name = n;
        md.lambda = l;
        md.wn = std::abs(l);
        md.zeta = md.wn > 0 ? -l.real() / md.wn : 0;
        md.timeToDoubleOrHalf = std::abs(l.real()) > 1e-9 ? std::log(2.0) / std::abs(l.real()) : 1e9;
        return md;
    };
    // классификация бокового: комплексная пара — голландский шаг, вещественные: малый |λ| — спираль, большой — крен
    std::vector<std::complex<double>> re, cx;
    for (auto& z : lat) (std::abs(z.imag()) > 1e-6 ? cx : re).push_back(z);
    std::sort(re.begin(), re.end(), [](auto a, auto b2) { return std::abs(a) < std::abs(b2); });
    if (re.size() >= 2) {
        res.lateral.push_back(mk("spiral", re[0]));
        res.lateral.push_back(mk("roll", re.back()));
    }
    for (auto& z : cx) if (z.imag() > 0) res.lateral.push_back(mk("dutch_roll", z));
    if (re.size() == 4) res.note += "боковое: нет колебательной моды; ";
    std::vector<std::complex<double>> lc;
    for (auto& z : lon) if (z.imag() >= 0) lc.push_back(z);
    std::sort(lc.begin(), lc.end(), [](auto a, auto b2) { return std::abs(a) > std::abs(b2); });
    if (!lc.empty()) res.longitudinal.push_back(mk("short_period", lc.front()));
    if (lc.size() >= 2) res.longitudinal.push_back(mk("phugoid", lc.back()));
    res.ok = true;
    return res;
}

void stabilityFindings(const StabilityDerivatives& d, const ModesResult* modes, double cgX, double mac,
                       const std::map<std::string, double>& th, std::vector<DesignFinding>& out) {
    auto T = [&](const std::string& k, double def) { auto it = th.find(k); return it == th.end() ? def : it->second; };
    const double sm = mac > 0 ? (d.neutralPointX - cgX) / mac : 0;
    if (sm < 0) {
        out.push_back(makeFinding(DesignFinding::Severity::Critical, "static_margin_negative", "stability",
                       "Отрицательный запас продольной устойчивости: ЦТ позади нейтральной точки", "aircraft", sm, 0,
                       "доля САХ", "сдвинуть ЦТ вперёд или увеличить оперение / плечо оперения"));
    } else if (sm < T("static_margin_low", 0.05)) {
        out.push_back(makeFinding(DesignFinding::Severity::Warning, "static_margin_low", "stability",
                       "Малый запас продольной устойчивости", "aircraft", sm, T("static_margin_low", 0.05), "доля САХ",
                       "сдвинуть ЦТ вперёд или увеличить площадь горизонтальной проекции оперения"));
    }
    if (d.Cnb < 0)
        out.push_back(makeFinding(DesignFinding::Severity::Critical, "cnb_negative", "stability",
                       "Путевая неустойчивость: Cnβ < 0", "aircraft", d.Cnb, 0, "1/рад",
                       "увеличить вертикальную проекцию оперения или плечо"));
    if (!modes || !modes->ok) return;
    for (const auto& m : modes->lateral) {
        if (m.name == "spiral" && m.lambda.real() > 0) {
            const double t2 = m.timeToDoubleOrHalf;
            const auto sev = t2 < T("spiral_t2_critical", 8) ? DesignFinding::Severity::Critical : DesignFinding::Severity::Warning;
            if (t2 < T("spiral_t2_warning", 20))
                out.push_back(makeFinding(sev, "spiral_unstable", "stability",
                               "Спиральная мода неустойчива: крен удваивается за " + std::to_string(t2).substr(0, 4) + " с",
                               "aircraft", t2, T("spiral_t2_warning", 20), "с",
                               "увеличить поперечное V крыла или уменьшить путевую устойчивость; полёт — с автопилотом (FBWA)"));
        }
        if (m.name == "dutch_roll" && m.zeta < T("dutch_roll_damping_low", 0.08))
            out.push_back(makeFinding(DesignFinding::Severity::Warning, "dutch_roll_damping_low", "stability",
                           "Слабое демпфирование голландского шага", "aircraft", m.zeta, T("dutch_roll_damping_low", 0.08), "",
                           "увеличить вертикальную проекцию оперения, демпфер рыскания"));
    }
    for (const auto& m : modes->longitudinal)
        if (m.name == "short_period" && m.zeta < T("short_period_damping_low", 0.35))
            out.push_back(makeFinding(DesignFinding::Severity::Warning, "short_period_damping_low", "stability",
                           "Слабое демпфирование короткопериодических колебаний", "aircraft", m.zeta,
                           T("short_period_damping_low", 0.35), "", "увеличить плечо или площадь горизонтального оперения"));
}

}  // namespace vtol::physics
