// Решатель "ns2d": двумерные уравнения Навье–Стокса (несжимаемые, ламинарные) — каверна с крышкой и
// установившееся обтекание кругового цилиндра. Поле течения и линии тока — в плоскости x–z (3D-поля),
// в метрах: размер задаёт опция size (диаметр цилиндра или сторона каверны).
#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <string>

#include "contract_init.hpp"
#include "vtol/physics/ns2d.hpp"
#include "vtol/physics/util.hpp"

namespace vtol::physics {

namespace {

constexpr double kPiS = 3.14159265358979323846;

// поле цилиндра в верхней полуплоскости на сетке (ξ_i, θ_j): u_r, u_θ (доли U), с нечётным продолжением
struct CylinderField {
    const Cylinder2DResult& r;
    int nj, ni;
    double h, k;
    std::vector<double> ur, ut;
    explicit CylinderField(const Cylinder2DResult& res)
        : r(res), nj(res.nTheta), ni(res.nXi), h(res.xi.size() > 1 ? res.xi[1] - res.xi[0] : 1), k(kPiS / res.nTheta) {
        const int W = nj + 1;
        ur.assign(r.psi.size(), 0.0);
        ut.assign(r.psi.size(), 0.0);
        auto ps = [&](int i, int j) {
            if (j < 0) return -r.psi[std::size_t(i * W - j)];
            if (j > nj) return -r.psi[std::size_t(i * W + 2 * nj - j)];
            return r.psi[std::size_t(i * W + j)];
        };
        for (int i = 1; i <= ni; ++i) {
            const double er = std::exp(-r.xi[std::size_t(i)]);
            for (int j = 0; j <= nj; ++j) {
                ur[std::size_t(i * W + j)] = er * (ps(i, j + 1) - ps(i, j - 1)) / (2 * k);
                const double dxi = i < ni ? (ps(i + 1, j) - ps(i - 1, j)) / (2 * h) : (ps(i, j) - ps(i - 1, j)) / h;
                ut[std::size_t(i * W + j)] = -er * dxi;
            }
        }
    }
    // скорость (ux, uz) в точке (x, z) в радиусах; false — вне сетки
    bool velocity(double x, double z, double& ux, double& uz) const {
        const double rr = std::hypot(x, z);
        if (rr < 1 || rr > std::exp(ni * h)) return false;
        double th = std::atan2(z, x);
        const double sgn = th < 0 ? -1 : 1;
        th = std::abs(th);
        const double fi = std::log(rr) / h, fj = th / k;
        const int i0 = std::min(ni - 1, static_cast<int>(fi)), j0 = std::min(nj - 1, static_cast<int>(fj));
        const double a = fi - i0, b = fj - j0;
        const int W = nj + 1;
        auto bil = [&](const std::vector<double>& f) {
            return (1 - a) * (1 - b) * f[std::size_t(i0 * W + j0)] + a * (1 - b) * f[std::size_t((i0 + 1) * W + j0)] +
                   (1 - a) * b * f[std::size_t(i0 * W + j0 + 1)] + a * b * f[std::size_t((i0 + 1) * W + j0 + 1)];
        };
        const double vr = bil(ur), vt = sgn * bil(ut);
        const double c = std::cos(sgn * th), s = std::sin(sgn * th);
        ux = vr * c - vt * s;
        uz = vr * s + vt * c;
        return true;
    }
};

// линия тока: шаги ds по направлению скорости (метод средней точки); closed — остановка при возврате к началу
template <class Vel>
std::vector<std::pair<double, double>> trace(const Vel& vel, double x, double z, double ds, int maxSteps, bool closed) {
    std::vector<std::pair<double, double>> p{{x, z}};
    const double x0 = x, z0 = z;
    for (int s = 0; s < maxSteps; ++s) {
        double ux, uz;
        if (!vel(x, z, ux, uz)) break;
        double v = std::hypot(ux, uz);
        if (v < 1e-9) break;
        const double xm = x + 0.5 * ds * ux / v, zm = z + 0.5 * ds * uz / v;
        if (!vel(xm, zm, ux, uz)) break;
        v = std::hypot(ux, uz);
        if (v < 1e-9) break;
        x += ds * ux / v;
        z += ds * uz / v;
        p.push_back({x, z});
        if (closed && s > 20 && std::hypot(x - x0, z - z0) < ds) {
            p.push_back({x0, z0});
            break;
        }
    }
    return p;
}

class Ns2dSolver final : public ISolver {
public:
    const SolverInfo& info() const override {
        static const SolverInfo i = makeInfo(
            "ns2d", "Навье–Стокс 2D (ламинарный)",
            "Несжимаемые уравнения Навье–Стокса, ламинарно. Цилиндр: ψ–ω на логарифмически-полярной сетке, 2-й порядок "
            "(отложенная поправка), установившееся симметричное течение. Каверна: сетка MAC, проекция Chorin",
            CapViscous | CapFieldOutput, "0.1.0",
            std::vector<SolverInfo::Option>{
                makeOption("case", "Задача", "cylinder", "cylinder — обтекание кругового цилиндра; cavity — каверна с подвижной крышкой"),
                makeOption("Re", "Re", "40", "по диаметру цилиндра (стороне каверны) и скорости; пусто — по скорости режима, size и атмосфере"),
                makeOption("size", "Размер, м", "0.1", "диаметр цилиндра или сторона каверны: масштаб поля в 3D и Re, если Re пусто"),
                makeOption("n", "Сетка", "", "цилиндр: ячеек по полуокружности (по умолчанию 128); каверна: ячеек по стороне (64)"),
                makeOption("rOut", "Внешняя граница", "100", "цилиндр: радиус расчётной области, в радиусах цилиндра"),
                makeOption("fieldRadius", "Размер поля", "5", "цилиндр: радиус показываемого поля, в диаметрах")});
        return i;
    }

    PointResult solvePoint(const Aircraft&, const FlightCondition& fc, const std::map<std::string, std::string>& o,
                           const ProgressSink&) override {
        PointResult pr;
        pr.condition = fc;
        try {
            const std::string kase = optStr(o, "case", "cylinder");
            const double size = optNum(o, "size", 0.1);
            if (!(size > 0)) throw std::invalid_argument("size должен быть > 0");
            double re = optNum(o, "Re", 40);
            if (optStr(o, "Re", "40").empty()) {
                if (fc.airspeed <= 0) throw std::invalid_argument("Re пусто, а скорость режима 0: задайте Re или скорость");
                re = fc.atm.rho * fc.airspeed * size / fc.atm.mu;
            }
            if (!(re > 0)) throw std::invalid_argument("Re должно быть > 0");
            pr.scalars["Re"] = re;
            if (kase == "cylinder") cylinder(pr, o, re, size);
            else if (kase == "cavity") cavity(pr, o, re, size);
            else throw std::invalid_argument("case: cylinder или cavity, а не «" + kase + "»");
        } catch (const std::exception& e) {
            pr.status = Status::Error;
            pr.coeffs = Coefficients{};
            pr.messages.push_back(makeMessage(Message::Level::Error, std::string("ns2d: ") + e.what()));
        }
        return pr;
    }

private:
    static void cylinder(PointResult& pr, const std::map<std::string, std::string>& o, double re, double D) {
        if (re > 200)
            throw std::invalid_argument("цилиндр: Re " + std::to_string(re) +
                                        " > 200 — течение нестационарное и затем трёхмерное, установившийся решатель неприменим");
        Cylinder2DOptions co;
        co.re = re;
        co.nTheta = static_cast<int>(optNum(o, "n", 128));
        co.rOut = optNum(o, "rOut", 100);
        const Cylinder2DResult r = solveCylinderFlow(co);
        pr.scalars["ns2d_iterations"] = r.iterations;
        pr.scalars["ns2d_residual"] = r.residual;
        if (!r.converged) {
            pr.status = Status::NotConverged;
            pr.messages.push_back(makeMessage(Message::Level::Error, "ns2d: итерации не сошлись (невязка " + std::to_string(r.residual) +
                                                                         "); числа не выдаются"));
            return;
        }
        if (re > 47)
            pr.messages.push_back(makeMessage(
                Message::Level::Warning,
                "ns2d: при Re > 47 обтекание цилиндра в природе нестационарное (дорожка Кармана); здесь — симметричное "
                "установившееся решение, Cd и длина следа не совпадут с опытом"));
        pr.coeffs.CD = r.cd;
        pr.coeffs.set(Coefficients::kCD);
        pr.scalars["ns2d_cd"] = r.cd;
        pr.scalars["ns2d_cd_pressure"] = r.cdPressure;
        pr.scalars["ns2d_cd_friction"] = r.cdFriction;
        pr.scalars["ns2d_wake_length_D"] = r.wakeLength;
        pr.scalars["ns2d_separation_deg"] = r.separationDeg;
        pr.scalars["ns2d_vortex_a_D"] = r.vortexA;
        pr.scalars["ns2d_vortex_b_D"] = r.vortexB;
        pr.scalars["ns2d_cp_front"] = r.cpFront;
        pr.scalars["ns2d_cp_base"] = r.cpBase;

        // поле до fieldRadius диаметров: узлы (ξ_i, θ_j) по всей окружности; Cp из H = p + |u|²/2,
        // ∂H/∂ξ = r·u_θ·ω − ν·∂ω/∂θ от стенки (ν = 2/Re в единицах a, U)
        const CylinderField cf(r);
        const int nj = r.nTheta, W = nj + 1;
        const double a = 0.5 * D, nu = 2.0 / re, h = cf.h, k = cf.k;
        const double rF = 2 * std::max(1.0, optNum(o, "fieldRadius", 5));
        int iF = 0;
        while (iF < r.nXi && std::exp(r.xi[std::size_t(iF + 1)]) <= rF) ++iF;
        auto om = [&](int i, int j) {
            if (j < 0) return -r.omega[std::size_t(i * W - j)];
            if (j > nj) return -r.omega[std::size_t(i * W + 2 * nj - j)];
            return r.omega[std::size_t(i * W + j)];
        };
        std::vector<double> H(std::size_t((iF + 1) * W));
        for (int j = 0; j <= nj; ++j) {
            H[std::size_t(j)] = 0.5 * r.cpWall[std::size_t(j)];
            for (int i = 1; i <= iF; ++i) {
                auto dH = [&](int q) {
                    const double rr = std::exp(r.xi[std::size_t(q)]);
                    return rr * cf.ut[std::size_t(q * W + j)] * om(q, j) - nu * (om(q, j + 1) - om(q, j - 1)) / (2 * k);
                };
                H[std::size_t(i * W + j)] = H[std::size_t((i - 1) * W + j)] + 0.5 * h * (dH(i - 1) + dH(i));
            }
        }
        FieldMesh fm;
        fm.name = "ns2d_flow";
        std::vector<double> cp, vm, w, ps;
        std::vector<Vec3> vv;
        const int na = 2 * nj;
        for (int i = 0; i <= iF; ++i) {
            const double rr = std::exp(r.xi[std::size_t(i)]);
            for (int jj = 0; jj < na; ++jj) {
                const int j = jj <= nj ? jj : na - jj;
                const double sg = jj <= nj ? 1 : -1;
                const double th = jj * k;
                const std::size_t q = std::size_t(i * W + j);
                const double vr = cf.ur[q], vt = sg * cf.ut[q];
                const double ux = vr * std::cos(th) - vt * std::sin(th), uz = vr * std::sin(th) + vt * std::cos(th);
                fm.points.push_back({a * rr * std::cos(th), 0, a * rr * std::sin(th)});
                vv.push_back({ux, 0, uz});
                vm.push_back(std::hypot(ux, uz));
                cp.push_back(2 * H[q] - (ux * ux + uz * uz));
                w.push_back(sg * r.omega[q] * 2);   // ω·D/U (ω в единицах U/a); > 0 — против часовой на виде x вправо, z вверх
                ps.push_back(sg * r.psi[q]);
            }
        }
        for (int i = 0; i < iF; ++i)
            for (int jj = 0; jj < na; ++jj) {
                const int j1 = (jj + 1) % na;
                fm.cells.push_back({i * na + jj, i * na + j1, (i + 1) * na + j1, (i + 1) * na + jj});
            }
        fm.pointScalars["Cp"] = std::move(cp);
        fm.pointScalars["V/V∞"] = std::move(vm);
        fm.pointScalars["ω·D/V∞"] = std::move(w);
        fm.pointScalars["ψ/(V∞·a)"] = std::move(ps);
        fm.pointVectors["V/V∞"] = std::move(vv);
        pr.fields.push_back(std::move(fm));

        // Cp по поверхности (от передней критической точки по верхней стороне, затем по нижней)
        FieldMesh wall;
        wall.name = "cylinder_cp";
        std::vector<double> cpw;
        for (int jj = 0; jj <= na; ++jj) {
            const int j = jj <= nj ? jj : na - jj;
            const double th = jj * k;
            wall.points.push_back({a * std::cos(th), 0, a * std::sin(th)});
            cpw.push_back(r.cpWall[std::size_t(j)]);
        }
        for (int q = 0; q < na; ++q) wall.cells.push_back({q, q + 1});
        wall.pointScalars["Cp"] = std::move(cpw);
        pr.fields.push_back(std::move(wall));

        // линии тока: из набегающего потока и внутри зоны возвратного течения
        auto vel = [&cf](double x, double z, double& ux, double& uz) { return cf.velocity(x, z, ux, uz); };
        auto push = [&](const std::vector<std::pair<double, double>>& p) {
            if (p.size() < 3) return;
            Polyline pl;
            pl.name = "streamline";
            for (const auto& [x, z] : p) pl.points.push_back({a * x, 0, a * z});
            pr.lines.push_back(std::move(pl));
        };
        for (double z : {0.03, 0.15, 0.35, 0.6, 0.9, 1.3, 1.8, 2.5, 3.5})
            for (double s : {1.0, -1.0}) push(trace(vel, -0.95 * rF, s * z, 0.02, 20000, false));
        if (r.wakeLength > 0)
            for (double f : {0.35, 0.7})
                for (double s : {1.0, -1.0}) {
                    // от кормы к центру вихря
                    const double xc = 1 + 2 * r.vortexA, zc = r.vortexB;
                    push(trace(vel, 1 + f * (xc - 1), s * f * zc, 0.01, 20000, true));
                }
        pr.messages.push_back(makeMessage(
            Message::Level::Info,
            "ns2d: ламинарное установившееся симметричное обтекание; сверка с Dennis & Chang (1970), Fornberg (1980) и др. — в README"));
    }

    static void cavity(PointResult& pr, const std::map<std::string, std::string>& o, double re, double L) {
        if (re > 3200) throw std::invalid_argument("каверна: Re " + std::to_string(re) + " > 3200 не поддерживается (нужна сетка гуще 128 и иная схема)");
        Cavity2DOptions co;
        co.re = re;
        co.n = static_cast<int>(optNum(o, "n", 64));
        co.n += co.n % 2;
        co.tol = 1e-5;
        const Cavity2DResult r = solveLidDrivenCavity(co);
        pr.scalars["ns2d_steps"] = r.steps;
        pr.scalars["ns2d_residual"] = r.residual;
        pr.scalars["ns2d_div_max"] = r.divMax;
        pr.scalars["ns2d_psi_min"] = r.psiMin;
        pr.scalars["ns2d_vortex_x"] = r.vortexX;
        pr.scalars["ns2d_vortex_y"] = r.vortexY;
        if (!r.converged) {
            pr.status = Status::NotConverged;
            pr.messages.push_back(makeMessage(Message::Level::Warning, "ns2d: каверна не установилась за отведённое число шагов"));
        }
        const int M = r.n + 1;
        const double hh = 1.0 / r.n;
        FieldMesh fm;
        fm.name = "ns2d_flow";
        std::vector<double> vm;
        std::vector<Vec3> vv;
        for (int j = 0; j < M; ++j)
            for (int i = 0; i < M; ++i) {
                const std::size_t q = std::size_t(i + M * j);
                fm.points.push_back({L * i * hh, 0, L * j * hh});
                vv.push_back({r.nodeU[q], 0, r.nodeV[q]});
                vm.push_back(std::hypot(r.nodeU[q], r.nodeV[q]));
            }
        for (int j = 0; j + 1 < M; ++j)
            for (int i = 0; i + 1 < M; ++i) fm.cells.push_back({i + M * j, i + 1 + M * j, i + 1 + M * (j + 1), i + M * (j + 1)});
        fm.pointScalars["V/V∞"] = std::move(vm);
        fm.pointScalars["ψ/(V∞·L)"] = r.nodePsi;
        fm.pointVectors["V/V∞"] = std::move(vv);
        pr.fields.push_back(std::move(fm));
        auto vel = [&r, M, hh](double x, double z, double& ux, double& uz) {
            if (x < 0 || x > 1 || z < 0 || z > 1) return false;
            const double fi = x / hh, fj = z / hh;
            const int i0 = std::min(M - 2, static_cast<int>(fi)), j0 = std::min(M - 2, static_cast<int>(fj));
            const double a = fi - i0, b = fj - j0;
            auto bil = [&](const std::vector<double>& f) {
                return (1 - a) * (1 - b) * f[std::size_t(i0 + M * j0)] + a * (1 - b) * f[std::size_t(i0 + 1 + M * j0)] +
                       (1 - a) * b * f[std::size_t(i0 + M * (j0 + 1))] + a * b * f[std::size_t(i0 + 1 + M * (j0 + 1))];
            };
            ux = bil(r.nodeU);
            uz = bil(r.nodeV);
            return true;
        };
        for (double z : {0.62, 0.7, 0.8, 0.9, 0.96}) {
            const auto p = trace(vel, r.vortexX, z, 0.005, 4000, true);
            if (p.size() < 3) continue;
            Polyline pl;
            pl.name = "streamline";
            for (const auto& [x, zz] : p) pl.points.push_back({L * x, 0, L * zz});
            pr.lines.push_back(std::move(pl));
        }
    }
};

}  // namespace

void registerNs2d(SolverRegistry& reg) {
    reg.add(Ns2dSolver().info(), [] { return std::make_unique<Ns2dSolver>(); });
}

}  // namespace vtol::physics
