// Чувствительность и неопределённость: перенос разброса входов и погрешностей методов на величины проекта.
#include "vtol/physics/uncertainty.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <memory>
#include <mutex>
#include <random>
#include <sstream>
#include <stdexcept>
#include <thread>

#include "vtol/mass.hpp"
#include "vtol/physics/aero_eval.hpp"
#include "vtol/physics/airfoil2d.hpp"
#include "vtol/physics/bemt.hpp"
#include "vtol/physics/polardb.hpp"
#include "vtol/physics/util.hpp"

#include "contract_init.hpp"

namespace vtol::physics {

namespace {
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kInf = std::numeric_limits<double>::infinity();

std::string fmt(double v) {
    std::ostringstream os;
    os.precision(4);
    os << v;
    return os.str();
}
constexpr double kZ95 = 1.6448536269514722;  // квантиль 0.95 нормального распределения
}  // namespace

// ---------------------------------------------------------------------------------------------
// Распределения и перенос
double UncertainInput::distSd() const { return dist == Dist::Normal ? sd : (hi - lo) / std::sqrt(12.0); }

double UncertainInput::halfStep() const {
    if (step > 0) return step;
    const double s = distSd();
    if (s > 0) return 0.5 * s;
    return std::abs(nominal) > 0 ? 1e-3 * std::abs(nominal) : 1e-6;
}

namespace {

// равномерное (0, 1) из 32 бит mt19937: одинаково на всех платформах
double uniform01(std::mt19937& g) { return (static_cast<double>(g()) + 0.5) / 4294967296.0; }
double normal01(std::mt19937& g) {  // Бокс — Мюллер, вторая величина пары не используется
    const double u1 = uniform01(g), u2 = uniform01(g);
    return std::sqrt(-2 * std::log(u1)) * std::cos(2 * kPi * u2);
}

double percentile(const std::vector<double>& sorted, double p) {
    if (sorted.empty()) return kNaN;
    const double pos = p * static_cast<double>(sorted.size() - 1);
    const std::size_t i = static_cast<std::size_t>(std::floor(pos));
    const std::size_t j = std::min(i + 1, sorted.size() - 1);
    return sorted[i] + (pos - static_cast<double>(i)) * (sorted[j] - sorted[i]);
}

// Параллельный расчёт набора точек. Результат по индексу — порядок не зависит от числа потоков.
std::vector<UncertaintyOutputs> evaluateAll(const UncertaintyModel& model, const std::vector<std::vector<double>>& xs,
                                            const PropagationOptions& opt, int& failed, double progress0, double progress1,
                                            std::string& firstError) {
    std::vector<UncertaintyOutputs> out(xs.size());
    std::vector<char> bad(xs.size(), 0);
    int nt = opt.threads > 0 ? opt.threads : static_cast<int>(std::min(8u, std::max(1u, std::thread::hardware_concurrency())));
    nt = std::max(1, std::min<int>(nt, static_cast<int>(xs.size())));
    std::atomic<std::size_t> next{0}, done{0};
    std::mutex pm;
    auto work = [&] {
        for (;;) {
            const std::size_t i = next.fetch_add(1);
            if (i >= xs.size()) return;
            if (opt.cancelled && opt.cancelled()) { bad[i] = 1; continue; }
            try {
                out[i] = model(xs[i]);
            } catch (const std::exception& e) {
                bad[i] = 1;
                std::lock_guard<std::mutex> lk(pm);
                if (firstError.empty()) firstError = e.what();
            } catch (...) {
                bad[i] = 1;
            }
            const std::size_t d = done.fetch_add(1) + 1;
            if (opt.progress) {
                std::lock_guard<std::mutex> lk(pm);
                opt.progress(progress0 + (progress1 - progress0) * static_cast<double>(d) / static_cast<double>(xs.size()));
            }
        }
    };
    std::vector<std::thread> th;
    for (int t = 1; t < nt; ++t) th.emplace_back(work);
    work();
    for (auto& t : th) t.join();
    for (char b : bad) failed += b;
    return out;
}

double valueOf(const UncertaintyOutputs& y, const std::string& k) {
    auto it = y.find(k);
    return it == y.end() ? kNaN : it->second;
}

}  // namespace

PropagationResult propagate(const UncertaintyModel& model, const std::vector<UncertainInput>& inputs,
                            const PropagationOptions& opt) {
    PropagationResult res;
    const std::size_t n = inputs.size();
    const bool mc = opt.method == "mc";
    if (!mc && opt.method != "linear") throw std::runtime_error("uncertainty: method \"" + opt.method + "\" (нужно linear или mc)");
    std::vector<double> x0(n);
    for (std::size_t i = 0; i < n; ++i) x0[i] = inputs[i].nominal;

    // номинал и центральные разности
    const bool wantD = opt.derivatives || !mc;
    std::vector<std::vector<double>> xs{x0};
    if (wantD)
        for (std::size_t i = 0; i < n; ++i) {
            auto xp = x0, xm = x0;
            xp[i] += inputs[i].halfStep();
            xm[i] -= inputs[i].halfStep();
            xs.push_back(xp);
            xs.push_back(xm);
        }
    // сдвиг среднего: у входа, у которого среднее распределения ≠ номиналу (погрешности методов), — расчёт
    // в точке среднего, а не экстраполяция производной из номинала (величина может быть нелинейной)
    std::vector<std::size_t> atMean(n, 0);
    if (!mc)
        for (std::size_t i = 0; i < n; ++i)
            if (std::abs(inputs[i].distMean() - inputs[i].nominal) > 1e-12 * (1 + std::abs(inputs[i].nominal))) {
                auto xm = x0;
                xm[i] = inputs[i].distMean();
                atMean[i] = xs.size();
                xs.push_back(xm);
            }
    int failed = 0;
    std::string err;
    auto ys = evaluateAll(model, xs, opt, failed, 0.0, mc ? 0.2 : 1.0, err);
    res.evaluations += static_cast<int>(xs.size());
    if (failed > 0 && ys[0].empty()) {
        res.failedEvaluations = failed;
        res.notes.push_back("номинальный расчёт не выполнен" + (err.empty() ? std::string() : ": " + err));
        return res;
    }
    // Шумные величины: шаг по входу увеличивается, пока разность не станет ≥ minDeltaOverNoise шумов.
    // Для каждого такого входа — расчёты в x0 ± H и x0 ± H/2 (проверка линейности).
    struct Wide { double H = 0; std::size_t idx = 0; };  // idx: xs[idx]=+H, +1=−H, +2=+H/2, +3=−H/2
    std::vector<Wide> wide(n);
    if (wantD && !opt.noise.empty() && !ys[0].empty()) {
        std::vector<std::vector<double>> xw;
        // вклад входа в σ величины по первой разности: |ΔQ|·σ/(2h); вход, у которого даже с поправкой на шум
        // (|ΔQ| + 2·шум)·σ/(2h) < 0,1 наибольшего вклада (доля дисперсии < 1 %), шаг не увеличивает
        std::map<std::string, double> maxPart;
        for (const auto& [k, nz] : opt.noise)
            for (std::size_t i = 0; i < n; ++i) {
                const double yp = valueOf(ys[1 + 2 * i], k), ym = valueOf(ys[2 + 2 * i], k);
                if (std::isfinite(yp) && std::isfinite(ym))
                    maxPart[k] = std::max(maxPart[k], std::abs(yp - ym) * inputs[i].distSd() / (2 * inputs[i].halfStep()));
            }
        for (std::size_t i = 0; i < n; ++i) {
            const double h = inputs[i].halfStep();
            double factor = 1;
            for (const auto& [k, nz] : opt.noise) {
                if (!(nz > 0)) continue;
                const double yp = valueOf(ys[1 + 2 * i], k), ym = valueOf(ys[2 + 2 * i], k);
                if (!std::isfinite(yp) || !std::isfinite(ym)) continue;
                const double d = std::abs(yp - ym);
                if ((d + 2 * nz) * inputs[i].distSd() / (2 * h) < 0.1 * maxPart[k]) continue;
                factor = std::max(factor, d > 0 ? opt.minDeltaOverNoise * nz / d : 1e9);
            }
            if (factor <= 1) continue;
            double H = h * factor * 1.1;  // запас 10 % на кривизну и сам шум
            const double sd = inputs[i].distSd();
            if (sd > 0) H = std::min(H, std::max(h, opt.maxStepSd * sd));
            if (!(H > h)) continue;
            wide[i].H = H;
            wide[i].idx = xs.size() + xw.size();
            for (double s : {H, -H, 0.5 * H, -0.5 * H}) {
                auto x = x0;
                x[i] += s;
                xw.push_back(x);
            }
        }
        if (!xw.empty()) {
            int fw = 0;
            auto yw = evaluateAll(model, xw, opt, fw, mc ? 0.2 : 1.0, mc ? 0.2 : 1.0, err);
            failed += fw;
            res.evaluations += static_cast<int>(xw.size());
            ys.insert(ys.end(), std::make_move_iterator(yw.begin()), std::make_move_iterator(yw.end()));
        }
    }
    for (const auto& [k, v] : ys[0]) {
        if (!std::isfinite(v)) continue;
        QuantityStats& s = res.q[k];
        s.nominal = v;
        s.dQdx.assign(n, kNaN);
        s.deltaQ.assign(n, kNaN);
        s.varShare.assign(n, 0);
        s.halfStep.assign(n, kNaN);
        s.dQdxRelErr.assign(n, kNaN);
        const auto nzIt = opt.noise.find(k);
        const double nz = nzIt != opt.noise.end() && nzIt->second > 0 ? nzIt->second : 0.0;
        if (wantD)
            for (std::size_t i = 0; i < n; ++i) {
                const double yp = valueOf(ys[1 + 2 * i], k), ym = valueOf(ys[2 + 2 * i], k), h = inputs[i].halfStep();
                s.halfStep[i] = h;
                if (std::isfinite(yp) && std::isfinite(ym)) {
                    s.dQdx[i] = (yp - ym) / (2 * h);
                    s.deltaQ[i] = yp - ym;
                } else if (std::isfinite(yp) || std::isfinite(ym)) {  // одна сторона не посчиталась
                    s.dQdx[i] = std::isfinite(yp) ? (yp - v) / h : (v - ym) / h;
                    res.notes.push_back(k + " по " + inputs[i].name + ": односторонняя разность (вторая сторона не посчиталась)");
                }
                bool errDone = false;
                if (nz > 0 && wide[i].H > 0) {
                    const double H = wide[i].H;
                    const double a = valueOf(ys[wide[i].idx], k), b = valueOf(ys[wide[i].idx + 1], k);
                    const double c = valueOf(ys[wide[i].idx + 2], k), d = valueOf(ys[wide[i].idx + 3], k);
                    if (std::isfinite(a) && std::isfinite(b)) {
                        s.dQdx[i] = (a - b) / (2 * H);
                        s.deltaQ[i] = a - b;
                        s.halfStep[i] = H;
                        if (std::isfinite(c) && std::isfinite(d)) {
                            // МНК-прямая по 5 точкам (0, ±H/2, ±H): наклон (квадратичный член на него не влияет —
                            // точки симметричны), шум — по остаткам (3 степени свободы), а не только заданная константа
                            const double sx2 = 2.5 * H * H;
                            const double ym = (v + a + b + c + d) / 5;
                            const double slope = (H * (a - b) + 0.5 * H * (c - d)) / sx2;
                            double rss = 0;
                            for (const auto& [xx, yy] : {std::pair{0.0, v}, {H, a}, {-H, b}, {0.5 * H, c}, {-0.5 * H, d}})
                                rss += std::pow(yy - ym - slope * xx, 2);
                            const double sRes = std::sqrt(rss / 3);
                            s.dQdx[i] = slope;
                            s.deltaQ[i] = 2 * H * slope;
                            // 95 %: заданный шум — 2σ; измеренный по 3 степеням свободы — t(0,975; 3) = 3,18
                            const double e95 = std::max(2 * nz, 3.18 * sRes) / std::sqrt(sx2);
                            s.dQdxRelErr[i] = std::abs(slope) > 0 ? e95 / std::abs(slope) : kInf;
                            errDone = true;
                            if (sRes > 2 * nz)
                                res.notes.push_back(k + " по " + inputs[i].name + ": разброс расчётов на шаге ±" + fmt(H) +
                                                    " (σ ≈ " + fmt(sRes) + ") больше заданного шума " + fmt(nz) +
                                                    " — погрешность производной оценена по нему");
                            // линейность: d(H) против d(H/2) (кубический член или скачок решения), допуск 3σ
                            // заданного шума + 5 % (остатки МНК сами содержат кубический член, поэтому не по ним)
                            const double dH = (a - b) / (2 * H), dH2 = (c - d) / H;
                            const double sig = std::sqrt(5.0) * std::sqrt(2.0) * nz / (2 * H);
                            if (std::abs(dH - dH2) > 3 * sig + 0.05 * std::abs(dH))
                                res.notes.push_back(k + " по " + inputs[i].name + ": производная при шаге ±" + fmt(H) +
                                                    " и вдвое меньшем различается больше шума — величина нелинейна на шаге");
                        }
                    }
                }
                if (!errDone && nz > 0 && std::isfinite(s.deltaQ[i]))
                    s.dQdxRelErr[i] = std::abs(s.deltaQ[i]) > 0 ? 2 * std::sqrt(2.0) * nz / std::abs(s.deltaQ[i]) : kInf;
            }
        // линейная оценка (и доли дисперсии — для Монте-Карло тоже)
        double mean = v, var = 0;
        bool complete = true;
        std::vector<double> part(n, 0);
        bool uniformMatters = false;
        for (std::size_t i = 0; i < n && wantD; ++i) {
            if (!std::isfinite(s.dQdx[i])) { complete = false; continue; }
            double shift = s.dQdx[i] * (inputs[i].distMean() - inputs[i].nominal);
            if (atMean[i]) {
                const double ya = valueOf(ys[atMean[i]], k);
                if (std::isfinite(ya)) shift = ya - v;
            }
            mean += shift;
            part[i] = std::pow(s.dQdx[i] * inputs[i].distSd(), 2);
            var += part[i];
        }
        if (var > 0)
            for (std::size_t i = 0; i < n; ++i) {
                s.varShare[i] = part[i] / var;
                if (inputs[i].dist == UncertainInput::Dist::Uniform && s.varShare[i] > 0.01) uniformMatters = true;
            }
        if (!mc) {
            if (!complete) res.notes.push_back(k + ": часть разностей не посчиталась, разброс занижен");
            s.mean = mean;
            s.sd = std::sqrt(var);
            if (!uniformMatters) {  // сумма нормальных — нормальна, квантили точны
                s.p05 = mean - kZ95 * s.sd;
                s.p95 = mean + kZ95 * s.sd;
            } else {  // есть равномерные входы: квантили по выборке линейной модели (без новых расчётов)
                std::mt19937 g(opt.seed);
                std::vector<double> v2(20000);
                for (double& q : v2) {
                    q = mean;
                    for (std::size_t i = 0; i < n; ++i) {
                        if (!std::isfinite(s.dQdx[i])) continue;
                        const auto& in = inputs[i];
                        const double x = in.dist == UncertainInput::Dist::Normal ? in.mean + in.sd * normal01(g)
                                                                                 : in.lo + (in.hi - in.lo) * uniform01(g);
                        q += s.dQdx[i] * (x - in.distMean());
                    }
                }
                std::sort(v2.begin(), v2.end());
                s.p05 = percentile(v2, 0.05);
                s.p95 = percentile(v2, 0.95);
            }
        }
    }

    if (mc) {
        std::mt19937 g(opt.seed);
        std::vector<std::vector<double>> xsm(static_cast<std::size_t>(std::max(0, opt.samples)), std::vector<double>(n));
        for (auto& x : xsm)
            for (std::size_t i = 0; i < n; ++i) {
                const auto& in = inputs[i];
                x[i] = in.dist == UncertainInput::Dist::Normal ? in.mean + in.sd * normal01(g) : in.lo + (in.hi - in.lo) * uniform01(g);
            }
        int fm = 0;
        const auto ym = evaluateAll(model, xsm, opt, fm, 0.2, 1.0, err);
        failed += fm;
        res.evaluations += static_cast<int>(xsm.size());
        for (auto& [k, s] : res.q) {
            std::vector<double> v;
            v.reserve(ym.size());
            for (const auto& y : ym) {
                const double a = valueOf(y, k);
                if (std::isfinite(a)) v.push_back(a);
            }
            s.samples = static_cast<int>(v.size());
            if (v.size() < 2) continue;
            double m = 0;
            for (double a : v) m += a;
            m /= static_cast<double>(v.size());
            double q = 0;
            for (double a : v) q += (a - m) * (a - m);
            s.mean = m;
            s.sd = std::sqrt(q / static_cast<double>(v.size() - 1));
            std::sort(v.begin(), v.end());
            s.p05 = percentile(v, 0.05);
            s.p95 = percentile(v, 0.95);
            if (static_cast<int>(v.size()) < opt.samples)
                res.notes.push_back(k + ": посчитано " + std::to_string(v.size()) + " образцов из " + std::to_string(opt.samples));
        }
    }
    res.failedEvaluations = failed;
    if (failed > 0 && !err.empty()) res.notes.push_back("первая ошибка расчёта: " + err);
    return res;
}

// ---------------------------------------------------------------------------------------------
// Параметры проекта по пути
namespace {

std::vector<std::string> splitPath(const std::string& p) {
    std::vector<std::string> v;
    std::string cur;
    for (char c : p) {
        if (c == '/') { if (!cur.empty()) v.push_back(cur); cur.clear(); }
        else cur += c;
    }
    if (!cur.empty()) v.push_back(cur);
    return v;
}

bool isIndex(const std::string& s) {
    return !s.empty() && std::all_of(s.begin(), s.end(), [](char c) { return c >= '0' && c <= '9'; });
}

[[noreturn]] void noPath(const std::string& path, const std::string& what) {
    throw std::runtime_error("параметр \"" + path + "\": " + what);
}

template <class T, class Key>
std::vector<T*> pick(std::vector<T>& list, const std::string& seg, Key key, const std::string& path) {
    std::vector<T*> v;
    if (seg == "*") {
        for (auto& e : list) v.push_back(&e);
    } else if (isIndex(seg)) {
        const std::size_t i = std::stoul(seg);
        if (i < list.size()) v.push_back(&list[i]);
    } else {
        for (auto& e : list)
            if (key(e) == seg) { v.push_back(&e); break; }
    }
    if (v.empty()) noPath(path, "нет элемента \"" + seg + "\"");
    return v;
}

double* vecRef(Vec3& v, const std::string& seg, const std::string& path) {
    if (seg == "0" || seg == "x") return &v.x;
    if (seg == "1" || seg == "y") return &v.y;
    if (seg == "2" || seg == "z") return &v.z;
    noPath(path, "компонента вектора — 0/1/2 или x/y/z, а не \"" + seg + "\"");
}

// Поле структуры: имя → указатель. Vec3-поля обрабатываются отдельно (нужен ещё один сегмент).
struct FieldSet {
    std::vector<std::pair<const char*, double*>> num;
    std::vector<std::pair<const char*, Vec3*>> vec;
};

std::vector<double*> resolveField(const FieldSet& f, const std::vector<std::string>& seg, std::size_t k, const std::string& path) {
    if (k >= seg.size()) noPath(path, "путь не доходит до числа");
    for (const auto& [n, p] : f.num)
        if (seg[k] == n) {
            if (k + 1 != seg.size()) noPath(path, "после \"" + seg[k] + "\" лишние сегменты");
            return {p};
        }
    for (const auto& [n, p] : f.vec)
        if (seg[k] == n) {
            if (k + 2 != seg.size()) noPath(path, "вектор \"" + seg[k] + "\" задаётся индексом: .../" + seg[k] + "/0");
            return {vecRef(*p, seg[k + 1], path)};
        }
    noPath(path, "нет числового поля \"" + seg[k] + "\"");
}

std::vector<double*> refs(Aircraft& ac, const std::string& path) {
    const auto s = splitPath(path);
    if (s.empty()) noPath(path, "пустой путь");
    std::vector<double*> out;
    auto add = [&out](const std::vector<double*>& v) { out.insert(out.end(), v.begin(), v.end()); };
    auto need = [&](std::size_t k) { if (s.size() <= k) noPath(path, "путь короткий"); };
    const std::string& top = s[0];
    if (top == "refArea" || top == "refChord" || top == "refSpan" || top == "refPoint") {
        FieldSet f{{{"refArea", &ac.refArea}, {"refChord", &ac.refChord}, {"refSpan", &ac.refSpan}}, {{"refPoint", &ac.refPoint}}};
        return resolveField(f, s, 0, path);
    }
    if (top == "surfaces") {
        need(2);
        for (auto* sf : pick(ac.surfaces, s[1], [](const LiftingSurface& x) { return x.id; }, path)) {
            if (s[2] == "sections") {
                need(4);
                for (auto* sec : pick(sf->sections, s[3], [](const WingSection&) { return std::string(); }, path))
                    add(resolveField({{{"chord", &sec->chord}, {"incidenceDeg", &sec->incidenceDeg}}, {{"leadingEdge", &sec->leadingEdge}}},
                                     s, 4, path));
            } else if (s[2] == "controls") {
                need(4);
                for (auto* c : pick(sf->controls, s[3], [](const ControlSurface& x) { return x.name; }, path))
                    add(resolveField({{{"hingeChordFrac", &c->hingeChordFrac}, {"etaStart", &c->etaStart}, {"etaEnd", &c->etaEnd},
                                       {"minDeg", &c->minDeg}, {"maxDeg", &c->maxDeg}, {"gainSym", &c->gainSym}, {"gainAnti", &c->gainAnti}},
                                      {}},
                                     s, 4, path));
            } else {
                add(resolveField({{{"roughnessKs", &sf->roughnessKs}}, {}}, s, 2, path));
            }
        }
        return out;
    }
    if (top == "bodies") {
        need(2);
        for (auto* b : pick(ac.bodies, s[1], [](const Body& x) { return x.id; }, path)) {
            if (s[2] == "stations") {
                need(4);
                for (auto* st : pick(b->stations, s[3], [](const BodyStation&) { return std::string(); }, path))
                    add(resolveField({{{"x", &st->x}, {"halfWidth", &st->halfWidth}, {"zTop", &st->zTop}, {"zBottom", &st->zBottom},
                                       {"chamfer", &st->chamfer}},
                                      {}},
                                     s, 4, path));
            } else {
                add(resolveField({{{"superEllipseExponent", &b->superEllipseExponent}}, {{"origin", &b->origin}}}, s, 2, path));
            }
        }
        return out;
    }
    if (top == "rotors") {
        need(2);
        for (auto* r : pick(ac.rotors, s[1], [](const Rotor& x) { return x.id; }, path)) {
            if (s[2] == "blade") {
                need(4);
                for (auto* bs : pick(r->blade, s[3], [](const BladeStation&) { return std::string(); }, path))
                    add(resolveField({{{"rR", &bs->rR}, {"chordR", &bs->chordR}, {"twistDeg", &bs->twistDeg}}, {}}, s, 4, path));
            } else {
                add(resolveField({{{"diameter", &r->diameter}, {"pitchInch", &r->pitchInch}, {"ductChord", &r->ductChord},
                                   {"tiltMinDeg", &r->tiltMinDeg}, {"tiltMaxDeg", &r->tiltMaxDeg}},
                                  {{"hub", &r->hub}, {"tiltPivot", &r->tiltPivot}, {"thrustAxisCruise", &r->thrustAxisCruise}, {"tiltAxis", &r->tiltAxis}}},
                                 s, 2, path));
            }
        }
        return out;
    }
    if (top == "motors") {
        need(2);
        for (auto* m : pick(ac.motors, s[1], [](const Motor& x) { return x.id; }, path))
            add(resolveField({{{"kv", &m->kv}, {"r0", &m->r0}, {"i0", &m->i0}, {"maxCurrent", &m->maxCurrent}, {"mass", &m->mass}}, {}}, s, 2, path));
        return out;
    }
    if (top == "batteries") {
        need(2);
        for (auto* b : pick(ac.batteries, s[1], [](const Battery& x) { return x.id; }, path))
            add(resolveField({{{"nominalVoltage", &b->nominalVoltage}, {"maxVoltage", &b->maxVoltage}, {"minVoltage", &b->minVoltage},
                               {"energyWh", &b->energyWh}, {"internalResistance", &b->internalResistance}},
                              {}},
                             s, 2, path));
        return out;
    }
    if (top == "masses") {
        need(2);
        for (auto* m : pick(ac.masses, s[1], [](const MassItem& x) { return x.name; }, path))
            add(resolveField({{{"mass", &m->mass}}, {{"position", &m->position}}}, s, 2, path));
        return out;
    }
    noPath(path, "неизвестный раздел \"" + top + "\" (surfaces, bodies, rotors, motors, batteries, masses, ref…)");
}

}  // namespace

double aircraftValue(const Aircraft& ac, const std::string& path) {
    Aircraft tmp = ac;  // refs берёт неконстантные указатели; копия дешевле, чем дублировать разбор
    return *refs(tmp, path).front();
}

void setAircraftValue(Aircraft& ac, const std::string& path, double value) {
    auto r = refs(ac, path);
    const double d = value - *r.front();
    for (double* p : r) *p += d;
}

// ---------------------------------------------------------------------------------------------
// Погрешности методов в полярах
void scalePolarRows(std::vector<std::array<double, 4>>& rows, double kClMax, double cdFactor) {
    if (rows.size() < 3) return;
    std::sort(rows.begin(), rows.end(), [](const auto& a, const auto& b) { return a[0] < b[0]; });
    if (kClMax != 1) {
        // положительная сторона: cl max на α ≥ 0, от первой точки с cl ≥ 0.5·cl max — растяжение к k·cl max
        std::size_t iMax = rows.size(), iMin = rows.size();
        for (std::size_t i = 0; i < rows.size(); ++i) {
            if (rows[i][0] >= 0 && (iMax == rows.size() || rows[i][1] > rows[iMax][1])) iMax = i;
            if (rows[i][0] <= 0 && (iMin == rows.size() || rows[i][1] < rows[iMin][1])) iMin = i;
        }
        if (iMax < rows.size() && rows[iMax][1] > 0) {
            const double cm = rows[iMax][1];
            std::size_t j0 = iMax;
            for (std::size_t i = 0; i <= iMax; ++i)
                if (rows[i][0] >= 0 && rows[i][1] >= 0.5 * cm) { j0 = i; break; }
            const double c0 = rows[j0][1];
            if (cm - c0 > 1e-9) {
                const double s = (kClMax * cm - c0) / (cm - c0);
                for (std::size_t i = j0; i < rows.size(); ++i) rows[i][1] = c0 + (rows[i][1] - c0) * s;
            }
        }
        if (iMin < rows.size() && rows[iMin][1] < 0) {
            const double cm = rows[iMin][1];
            std::size_t j0 = iMin;
            for (std::size_t i = rows.size(); i-- > iMin;)
                if (rows[i][0] <= 0 && rows[i][1] <= 0.5 * cm) { j0 = i; break; }
            const double c0 = rows[j0][1];
            if (c0 - cm > 1e-9) {
                const double s = (kClMax * cm - c0) / (cm - c0);
                for (std::size_t i = 0; i <= j0; ++i) rows[i][1] = c0 + (rows[i][1] - c0) * s;
            }
        }
    }
    if (cdFactor != 1)
        for (auto& r : rows) {
            const double a = std::abs(r[0]);
            const double t = clampd((a - 8) / 2, 0, 1);
            const double w = t * t * (3 - 2 * t);
            r[2] *= 1 + w * (cdFactor - 1);
        }
}

// ---------------------------------------------------------------------------------------------
// Решатель
namespace {

const char* kVersion = "0.1.6";
// σ шума мощности балансировки (замер МНК по 21 trim по массе ±0,4 кг, tilt-tri, test_uncertainty): с точным решением
// глубокого срыва полос VLM (physics PR 56) висение с обдувом σ < 0,005 Вт, max 0,01 Вт (было σ 1,9–2,6 Вт, max 5 Вт);
// крейсер 20 м/с σ 0,23 Вт, max 0,44 Вт при allocTol 1e-3; с allocTol 1e-4 (trimOptions, physics PR 61) σ 0,031 Вт,
// max 0,07 Вт (test_uncertainty, 2026-12-20)
constexpr double kCruiseTrimPowerNoiseW = 0.05;
constexpr double kHoverTrimPowerNoiseW = 0.01;
constexpr double kNoSlipPowerNoiseW = 0.01;

class LocalRegistry final : public SolverRegistry {
public:
    void add(const SolverInfo& info, SolverFactory f) override { items_[info.id] = {info, std::move(f)}; }
    void setAirfoilAnalyzer(std::shared_ptr<IAirfoilAnalyzer> a) override { an_ = std::move(a); }
    std::shared_ptr<IAirfoilAnalyzer> airfoilAnalyzer() const override { return an_; }
    std::vector<SolverInfo> list() const override {
        std::vector<SolverInfo> v;
        for (const auto& [k, it] : items_) v.push_back(it.first);
        return v;
    }
    std::unique_ptr<ISolver> create(const std::string& id) const override {
        auto it = items_.find(id);
        return it == items_.end() ? nullptr : it->second.second();
    }

private:
    std::map<std::string, std::pair<SolverInfo, SolverFactory>> items_;
    std::shared_ptr<IAirfoilAnalyzer> an_;
};

const LocalRegistry& physicsSolvers() {
    static const LocalRegistry* r = [] {
        auto* x = new LocalRegistry;
        registerSolvers(*x);
        return x;
    }();
    return *r;
}

PointResult runSolver(const std::string& id, const Aircraft& ac, const FlightCondition& fc,
                      const std::map<std::string, std::string>& o) {
    auto s = physicsSolvers().create(id);
    if (!s) throw std::runtime_error("нет решателя " + id);
    ProgressSink sink;
    PointResult pr = s->solvePoint(ac, fc, o, sink);
    if (pr.status == Status::Error || pr.status == Status::InvalidInput) {
        std::string t = id + ": ошибка";
        for (const auto& m : pr.messages)
            if (m.level == Message::Level::Error) t = m.text;
        throw std::runtime_error(t);
    }
    return pr;
}

// trim для конечных разностей: допуск остановки распределения MinPower 1e-4 (шум крейсера σ 0,23 → 0,002 Вт,
// physics PR 61; 3e-4 немонотонен), если не задан пользователем
std::map<std::string, std::string> trimOptions(std::map<std::string, std::string> o) {
    if (!o.count("allocTol")) o["allocTol"] = "1e-4";
    return o;
}

double scalarOr(const PointResult& pr, const std::string& k) {
    auto it = pr.scalars.find(k);
    return it == pr.scalars.end() ? kNaN : it->second;
}

// ключи опций самого решателя uncertainty (не передаются базовому)
bool ownKey(const std::string& k) {
    static const char* own[] = {"base", "inputs", "method", "samples", "seed", "threads", "methodErrors", "hover", "hoverSlipstream", "step", "noiseRatio", "quantities"};
    for (const char* o : own)
        if (k == o) return true;
    return k.rfind("err.", 0) == 0;
}

std::vector<std::string> splitList(const std::string& s) {
    std::vector<std::string> v;
    std::string cur;
    for (char c : s) {
        if (c == ';' || c == ',' || c == '\n') {
            if (!cur.empty()) v.push_back(cur);
            cur.clear();
        } else if (c != ' ' && c != '\t') {
            cur += c;
        }
    }
    if (!cur.empty()) v.push_back(cur);
    return v;
}

// Что меняет вход
enum class Kind { Path, Mass, CgX, DragArea, Airspeed, Alpha, ErrClMax, ErrCd, ErrBody, ErrCt, ErrCp, ErrClb };

struct InputDef {
    Kind kind = Kind::Path;
    std::string path;
};

struct Context {
    Aircraft ac;                  // с явными лопастями, если учитывается погрешность CT
    FlightCondition fc;
    std::map<std::string, std::string> fwd;  // опции базовому решателю
    std::string base = "vlm";
    bool hover = false;
    std::vector<InputDef> defs;
    double mass0 = 0, cgx0 = 0;
    // исходные поляры профилей сечений (airfoilKey → внешние поляры по сетке Re)
    std::map<std::string, std::vector<MeasuredPolar>> polars;
    std::map<std::string, double> bodyDelta;  // Q(тела 100 %) − Q(без тел) в номинале
    bool useBodyDelta = false;
    // висение: trim без обдува поверхностей (гладко), обдув — постоянный множитель из номинала
    bool hoverNoSlip = false;
    double hoverSlipRatio = 1;    // P_эл(обдув) / P_эл(без обдува) в номинале: download ∝ тяге, доля постоянна
};

bool hasMasses(const Aircraft& ac) { return !ac.masses.empty(); }

// Внешние поляры профиля по сетке Re базы поляр: те же точки, что строит airfoil2d (без них база
// считает то же самое, поэтому номинал не меняется).
std::vector<MeasuredPolar> polarsOnGrid(const Airfoil& af) {
    std::vector<MeasuredPolar> out;
    bool usable = false;
    for (const auto& p : af.polars)
        if (p.Re > 0 && p.rows.size() >= 8) usable = true;
    if (usable) return af.polars;
    const PolarDBOptions po = PolarDB::instance().options();
    const auto& grid = PolarDB::reGrid();
    out.resize(grid.size());
    PanelAirfoil pa(airfoilCoordinates(af, 160));
    std::vector<std::thread> th;
    for (std::size_t g = 0; g < grid.size(); ++g)
        th.emplace_back([&, g] {
            MeasuredPolar& m = out[g];
            m.Re = grid[g];
            m.nCrit = po.nCrit;
            m.source = "airfoil2d (uncertainty)";
            ViscousOptions vo;
            vo.Re = grid[g];
            vo.nCrit = po.nCrit;
            for (double a = po.alphaFromDeg; a <= po.alphaToDeg + 1e-9; a += po.stepDeg) {
                Airfoil2DPoint r = pa.solve(deg2rad(a), vo);
                m.rows.push_back({a, r.cl, r.cd, r.cm});
            }
        });
    for (auto& t : th) t.join();
    return out;
}

FlightCondition hoverCondition(const Aircraft& ac, const FlightCondition& fc) {
    FlightCondition f;
    f.label = "висение (uncertainty)";
    f.altitude = fc.altitude;
    f.atm = fc.atm;
    f.heightAboveGround = fc.heightAboveGround;
    for (const auto& r : ac.rotors) {
        RotorState st;
        auto it = fc.rotors.find(r.id);
        if (it != fc.rotors.end()) st.enabled = it->second.enabled;
        st.tiltDeg = r.tiltMaxDeg;
        f.rotors[r.id] = st;
    }
    return f;
}

// Величины проекта для одного варианта аппарата
UncertaintyOutputs quantities(const Context& c, const Aircraft& ac, const FlightCondition& fc,
                              const std::map<std::string, std::string>& o) {
    UncertaintyOutputs y;
    auto put = [&y](const char* k, double v) { if (std::isfinite(v)) y[k] = v; };
    if (fc.airspeed > 0.5 && (!ac.surfaces.empty() || !ac.bodies.empty())) {
        std::map<std::string, std::string> od = o;
        od["derivatives"] = "1";
        od["modes"] = "0";
        od["fields"] = "0";
        PointResult d;
        bool ok = true;
        if (c.base == "trim") {
            PointResult t = runSolver("trim", ac, fc, trimOptions(o));
            if (scalarOr(t, "trim_converged") == 1 && scalarOr(t, "trim_feasible") == 1) {
                put("power_cruise_W", scalarOr(t, "power_electric_W"));
                put("trim_alpha_deg", scalarOr(t, "trim_alpha_deg"));
                d = runSolver("coupled", ac, t.condition, od);
            } else {
                ok = false;
            }
        } else {
            d = runSolver(c.base, ac, fc, od);
            if (c.base == "coupled" && !ac.rotors.empty()) put("power_cruise_W", scalarOr(d, "power_electric_W"));
        }
        if (ok) {
            if (d.derivatives) {
                put("Xnp_m", d.derivatives->neutralPointX);
                put("static_margin_mac", d.derivatives->staticMarginMac);
                put("CLa", d.derivatives->CLa);
                put("Cnb", d.derivatives->Cnb);
                put("Clb", d.derivatives->Clb);
            }
            if (d.coeffs.has(Coefficients::kCL)) put("CL", d.coeffs.CL);
            if (d.coeffs.has(Coefficients::kCD)) put("CD", d.coeffs.CD);
        }
    }
    if (c.hover && !ac.rotors.empty()) {
        FlightCondition fh = hoverCondition(ac, fc);
        auto oh = o;
        if (c.hoverNoSlip) oh["slipstream"] = "0";
        PointResult t = runSolver("trim", ac, fh, trimOptions(oh));
        if (scalarOr(t, "trim_converged") == 1 && scalarOr(t, "trim_feasible") == 1) {
            put("power_hover_W", scalarOr(t, "power_electric_W") * (c.hoverNoSlip ? c.hoverSlipRatio : 1.0));
            PointResult b = runSolver("bemt", ac, t.condition, o);
            put("hover_T_over_W_max", scalarOr(b, "hover_T_over_W_max"));
        }
    }
    return y;
}

UncertaintyOutputs evalModel(const Context& c, const std::vector<double>& x) {
    Aircraft ac = c.ac;
    FlightCondition fc = c.fc;
    auto o = c.fwd;
    double kCl = 1, kCd = 1, kBody = 1, kCt = 1, kCp = 1, kClb = 1;
    for (std::size_t i = 0; i < c.defs.size(); ++i) {
        const double v = x[i];
        switch (c.defs[i].kind) {
            case Kind::Path: setAircraftValue(ac, c.defs[i].path, v); break;
            case Kind::Mass:
                if (hasMasses(ac)) {
                    for (auto& m : ac.masses) m.mass *= v / c.mass0;
                    for (auto& m : ac.motors) m.mass *= v / c.mass0;
                } else {
                    o["mass"] = fmt(v);
                }
                break;
            case Kind::CgX:
                if (hasMasses(ac)) for (auto& m : ac.masses) m.position.x += v - c.cgx0;
                else ac.refPoint.x = v;
                break;
            case Kind::DragArea: { std::ostringstream os; os.precision(17); os << v; o["dragAreaExtra_m2"] = os.str(); } break;
            case Kind::Airspeed: fc.airspeed = v; break;
            case Kind::Alpha: fc.alphaDeg = v; break;
            case Kind::ErrClMax: kCl = v; break;
            case Kind::ErrCd: kCd = v; break;
            case Kind::ErrBody: kBody = v; break;
            case Kind::ErrCt: kCt = v; break;
            case Kind::ErrCp: kCp = v; break;
            case Kind::ErrClb: kClb = v; break;
        }
    }
    if (!c.polars.empty())
        for (auto& s : ac.surfaces)
            for (auto& sec : s.sections) {
                auto it = c.polars.find(airfoilKey(sec.airfoil));
                if (it == c.polars.end()) continue;
                sec.airfoil.polars = it->second;
                for (auto& p : sec.airfoil.polars) scalePolarRows(p.rows, kCl, kCd);
            }
    if (kCt != 1) {
        std::ostringstream os;
        os.precision(17);
        os << kCt * optNum(c.fwd, "bladeChordScale", 1.0);
        o["bladeChordScale"] = os.str();
    }
    if (kCp != 1) {
        std::ostringstream os;
        os.precision(17);
        os << kCp * optNum(c.fwd, "bladeCdScale", 1.0);
        o["bladeCdScale"] = os.str();
    }
    UncertaintyOutputs y = quantities(c, ac, fc, o);
    if (c.useBodyDelta)
        for (auto& [k, v] : y) {
            auto it = c.bodyDelta.find(k);
            if (it != c.bodyDelta.end()) v += (kBody - 1) * it->second;
        }
    if (auto it = y.find("Clb"); it != y.end()) it->second *= kClb;
    return y;
}

class UncertaintySolver final : public ISolver {
public:
    const SolverInfo& info() const override {
        static const SolverInfo i = makeInfo(
            "uncertainty", "Чувствительность и неопределённость",
            "центральные разности по входам проекта и погрешностям методов; перенос разброса линейно или Монте-Карло",
            CapDerivatives | CapSurface3D | CapRotor | CapTrim, kVersion,
            std::vector<SolverInfo::Option>{
                makeOption("base", "Базовый решатель", "vlm", "vlm, coupled или trim (крейсер по балансировке)"),
                makeOption("inputs", "Входы и их σ", "",
                           "через ; путь:σ, σ в единицах параметра или в %: surfaces/vtail/sections/*/chord:0.005; mass:0.3; cg_x:0.005; "
                           "dragAreaExtra_m2:0.003; airspeed:1; alphaDeg:0.5"),
                makeOption("method", "Метод", "linear", "linear — по производным (2N+1 расчётов); mc — Монте-Карло полным расчётом"),
                makeOption("samples", "Образцов Монте-Карло", "200", "погрешность σ ≈ 1/√(2N): 200 — ±5 %, 2000 — ±1.6 %"),
                makeOption("seed", "Зерно случайных чисел", "1", "та же выборка на всех платформах"),
                makeOption("methodErrors", "Погрешности методов", "1", "0 — только входы проекта"),
                makeOption("err.clmax", "cl max, ±доля (2σ)", "0.10", "physics/README: срыв"),
                makeOption("err.cdStallLo", "Cd за 10°: занижен от", "0.20", "доля; множитель Cd 1/(1−доля), равномерно"),
                makeOption("err.cdStallHi", "Cd за 10°: занижен до", "0.50", ""),
                makeOption("err.bodyLo", "Тела: доля тонкого тела от", "0.40", "равномерно до err.bodyHi; номинал physics = 1"),
                makeOption("err.bodyHi", "Тела: доля тонкого тела до", "1.00", ""),
                makeOption("err.ct", "CT лопасти, ±доля (2σ)", "0.20",
                           "разброс CT лопасти (bladeChordScale); сверка BEMT (test_bemt, Beaver/DJI 9443): висение +5 %, слабая "
                           "нагрузка +20…35 %. Явная лопасть без калибровки (NACA TR-640): CT ×1,23…1,40 при CT ≥ 0,02, до ×1,62 "
                           "у нулевой тяги — это систематика, err.ct её не покрывает (Warning)"),
                makeOption("err.cp", "Мощность винта в висении при той же тяге, ±доля (2σ)", "0.032",
                           "через bladeCdScale (Cd лопасти, σ — по доле профильной мощности в висении, взвешенно по роторам); "
                           "нижняя оценка — невязка подгонки на стенде Hobbywing V6215 по моменту −3,2…+1,2 %, перенос на "
                           "другие винты не установлен: одна точка NACA TR-640 (β 25°, η max) с Cd×2 даёт η +0,011, но CT "
                           "при этом ×1,22. В крейсере доля профильной мощности больше — разброс мощности крейсера от "
                           "того же множителя больше err.cp"),
                makeOption("err.clb", "Clβ, ±доля (2σ)", "0.15", "сверка с AVL"),
                makeOption("hover", "Висение", "auto", "auto — если есть роторы: мощность висения и запас тяги"),
                makeOption("hoverSlipstream", "Обдув в висении", "full",
                           "full — обдув поверхностей в каждом расчёте (шум trim 0,01 Вт после точного решения срыва полос VLM); "
                           "constant — trim без обдува, обдув (download оперения) — постоянный множитель P(обдув)/P(без) из "
                           "номинала, рост доли download по входу теряется (граница 2·(f − 1) в relerr)"),
                makeOption("step", "Шаг разности, доля σ", "0.5", ""),
                makeOption("noiseRatio", "Разность мощности ≥ шумов trim", "60",
                           "для мощностей шаг по входу растёт (до 2σ), пока разность не станет ≥ стольких σ шума балансировки "
                           "(trim с allocTol 1e-4: висение 0,01 Вт, крейсер 0,05 Вт); погрешность производной (95 %) 2√2/noiseRatio, при 60 — 4,7 %; линейность сверяется с половинным шагом"),
                makeOption("threads", "Потоков", "0", "0 — по числу ядер (до 8)"),
                makeOption("check.static_margin_p05_min", "Порог запаса при p05", "0", "доля САХ")});
        return i;
    }

    PointResult solvePoint(const Aircraft& acIn, const FlightCondition& fc, const std::map<std::string, std::string>& o,
                           const ProgressSink& sink) override {
        PointResult pr;
        pr.condition = fc;
        try {
            Context c;
            c.ac = acIn;
            c.fc = fc;
            c.base = optStr(o, "base", "vlm");
            if (c.base != "vlm" && c.base != "coupled" && c.base != "trim" && c.base != "llt")
                throw std::runtime_error("base = \"" + c.base + "\": нужно vlm, llt, coupled или trim");
            for (const auto& [k, v] : o)
                if (!ownKey(k)) c.fwd[k] = v;
            const std::string hv = optStr(o, "hover", "auto");
            c.hover = hv == "auto" ? !acIn.rotors.empty() : optNum(o, "hover", 0) != 0;
            const bool methods = optNum(o, "methodErrors", 1) != 0;
            const double hStep = optNum(o, "step", 0.5);
            if (hasMasses(acIn)) {
                MassProperties mp = computeMassProperties(acIn, fc);
                c.mass0 = mp.mass;
                c.cgx0 = mp.cg.x;
            } else {
                c.mass0 = optNum(o, "mass", 0);
                c.cgx0 = acIn.refPoint.x;
            }

            std::vector<UncertainInput> ins;
            auto addIn = [&](InputDef d, UncertainInput u) {
                if (u.step == 0 && u.distSd() > 0) u.step = hStep * u.distSd();
                c.defs.push_back(std::move(d));
                ins.push_back(std::move(u));
            };
            // входы проекта
            for (const auto& item : splitList(optStr(o, "inputs", ""))) {
                const auto colon = item.rfind(':');
                if (colon == std::string::npos) throw std::runtime_error("вход \"" + item + "\": нужно путь:σ");
                const std::string name = item.substr(0, colon);
                std::string sdText = item.substr(colon + 1);
                const bool pct = !sdText.empty() && sdText.back() == '%';
                if (pct) sdText.pop_back();
                double sdv = 0;
                try { sdv = std::stod(sdText); } catch (...) { throw std::runtime_error("вход \"" + item + "\": σ не число"); }
                InputDef d;
                double nom = 0;
                if (name == "mass") { d.kind = Kind::Mass; nom = c.mass0; if (nom <= 0) throw std::runtime_error("вход mass: нет масс проекта и опции mass"); }
                else if (name == "cg_x") { d.kind = Kind::CgX; nom = c.cgx0; }
                else if (name == "dragAreaExtra_m2") { d.kind = Kind::DragArea; nom = optNum(o, "dragAreaExtra_m2", 0); }
                else if (name == "airspeed") { d.kind = Kind::Airspeed; nom = fc.airspeed; }
                else if (name == "alphaDeg") { d.kind = Kind::Alpha; nom = fc.alphaDeg; }
                else { d.kind = Kind::Path; d.path = name; nom = aircraftValue(acIn, name); }
                UncertainInput u;
                u.name = name;
                u.nominal = u.mean = nom;
                u.sd = pct ? std::abs(nom) * sdv / 100 : sdv;
                if (u.sd <= 0) u.step = std::abs(nom) > 0 ? 1e-2 * std::abs(nom) : 1e-3;  // только чувствительность
                addIn(d, u);
            }
            // погрешности методов physics
            const bool viscous = optNum(o, "viscous", 1) != 0;
            const bool aero = fc.airspeed > 0.5 && !acIn.surfaces.empty();
            bool bodiesOn = optNum(o, "bodies", 1) != 0 && !acIn.bodies.empty() && aero;
            bool ctOn = false, cpOn = false;
            if (methods) {
                if (viscous && !acIn.surfaces.empty()) {
                    UncertainInput u;
                    u.name = "err:clmax";
                    u.nominal = u.mean = 1;
                    u.sd = optNum(o, "err.clmax", 0.10) / 2;
                    if (u.sd > 0) addIn({Kind::ErrClMax, ""}, u);
                    const double lo = optNum(o, "err.cdStallLo", 0.20), hi = optNum(o, "err.cdStallHi", 0.50);
                    if (hi > lo && hi < 1) {
                        UncertainInput w;
                        w.name = "err:cd_stall";
                        w.dist = UncertainInput::Dist::Uniform;
                        w.nominal = 1;
                        w.lo = 1 / (1 - lo);
                        w.hi = 1 / (1 - hi);
                        w.step = 0.05;  // ×1.05: Cd за 10° — производная в номинале
                        addIn({Kind::ErrCd, ""}, w);
                    }
                    for (const auto& s : acIn.surfaces)
                        for (const auto& sec : s.sections) {
                            const std::string k = airfoilKey(sec.airfoil);
                            if (!c.polars.count(k)) c.polars[k] = polarsOnGrid(sec.airfoil);
                        }
                }
                if (bodiesOn) {
                    UncertainInput u;
                    u.name = "err:body";
                    u.dist = UncertainInput::Dist::Uniform;
                    u.nominal = 1;
                    u.lo = optNum(o, "err.bodyLo", 0.4);
                    u.hi = optNum(o, "err.bodyHi", 1.0);
                    u.step = 0.1;
                    if (u.hi > u.lo) addIn({Kind::ErrBody, ""}, u);
                    else bodiesOn = false;
                }
                const bool rotorsUsed = !acIn.rotors.empty() && (c.hover || c.base == "coupled" || c.base == "trim");
                if (rotorsUsed && optNum(o, "err.ct", 0.20) > 0) {
                    // множитель хорды лопасти BemtOptions::bladeChordScale (калибровка makeBlade сохраняется);
                    // σ множителя — та, при которой σ(CT) = err.ct/2: dlnCT/dlnc по BEMT в висении
                    double g = 1;
                    for (const auto& r : acIn.rotors) {
                        if (r.diameter <= 0) continue;
                        BemtOptions bo;
                        bo.rho = fc.atm.rho; bo.mu = fc.atm.mu; bo.a = fc.atm.a;
                        BemtOptions b2 = bo;
                        b2.bladeChordScale = 1.05;
                        const double w = 0.6 * rotorOmegaMax(acIn, r, fc.atm.a);
                        const double T1 = solveBemt(makeBlade(r, bo), w, DiskInflow{}, r.spin, bo).T;
                        const double T2 = solveBemt(makeBlade(r, b2), w, DiskInflow{}, r.spin, b2).T;
                        if (T1 > 0 && T2 > T1) g = std::log(T2 / T1) / std::log(1.05);
                        break;
                    }
                    UncertainInput u;
                    u.name = "err:ct";
                    u.nominal = u.mean = 1;
                    u.sd = optNum(o, "err.ct", 0.20) / 2 / std::max(0.2, g);
                    addIn({Kind::ErrCt, ""}, u);
                    ctOn = true;
                    pr.messages.push_back(makeMessage(Message::Level::Info,
                        "CT лопасти: bladeChordScale; dlnCT/dln(хорда) = " + fmt(g) + ", σ множителя хорды " + fmt(u.sd)));
                }
                if (rotorsUsed && optNum(o, "err.cp", 0.032) > 0) {
                    // множитель Cd лопасти BemtOptions::bladeCdScale (один на все роторы); σ множителя — та, при которой
                    // σ(P при той же тяге) = err.cp/2: g = Σ g_i·P_i / Σ P_i, g_i = dlnP_i/dln(Cd) по BEMT в висении
                    // при постоянной тяге (доля профильной мощности), P_i — мощность ротора в той же точке
                    double sumGP = 0, sumP = 0;
                    for (const auto& r : acIn.rotors) {
                        if (r.diameter <= 0) continue;
                        BemtOptions bo;
                        bo.rho = fc.atm.rho; bo.mu = fc.atm.mu; bo.a = fc.atm.a;
                        BemtOptions b2 = bo;
                        b2.bladeCdScale = 1.05;
                        const double wMax = rotorOmegaMax(acIn, r, fc.atm.a);
                        const BladeGeom bg1 = makeBlade(r, bo), bg2 = makeBlade(r, b2);
                        const BemtResult s1 = solveBemt(bg1, 0.6 * wMax, DiskInflow{}, r.spin, bo);
                        const double w2 = omegaForThrust(bg2, s1.T, DiskInflow{}, r.spin, b2, 2 * wMax);
                        if (s1.T > 0 && s1.P > 0 && w2 > 0) {
                            const BemtResult s2 = solveBemt(bg2, w2, DiskInflow{}, r.spin, b2);
                            // поправка на невязку тяги бисекции: P ∝ T^1.5
                            const double p2 = s2.P * std::pow(s1.T / s2.T, 1.5);
                            if (p2 > s1.P) { sumGP += s1.P * std::log(p2 / s1.P) / std::log(1.05); sumP += s1.P; }
                        }
                    }
                    const double g = sumP > 0 ? sumGP / sumP : 0;
                    if (g > 0.02) {
                        UncertainInput u;
                        u.name = "err:cp";
                        u.nominal = u.mean = 1;
                        u.sd = optNum(o, "err.cp", 0.032) / 2 / g;
                        addIn({Kind::ErrCp, ""}, u);
                        cpOn = true;
                        pr.messages.push_back(makeMessage(Message::Level::Info,
                            "мощность винта: bladeCdScale; dlnP/dln(Cd) при той же тяге = " + fmt(g) + ", σ множителя Cd " +
                                fmt(u.sd)));
                    }
                }
                if (aero) {
                    UncertainInput u;
                    u.name = "err:clb";
                    u.nominal = u.mean = 1;
                    u.sd = optNum(o, "err.clb", 0.15) / 2;
                    if (u.sd > 0) addIn({Kind::ErrClb, ""}, u);
                }
            }
            if (ins.empty()) throw std::runtime_error("нет входов: задайте inputs или methodErrors = 1");

            // вклад тел: Q(100 %) − Q(без тел) в номинале — линейная поправка (k − 1)·ΔQ
            if (bodiesOn && methods) {
                sink.report(0.02, "вклад тел");
                std::vector<double> x0;
                for (const auto& u : ins) x0.push_back(u.nominal);
                Context c0 = c;
                const UncertaintyOutputs yOn = evalModel(c0, x0);
                c0.fwd["bodies"] = "0";
                const UncertaintyOutputs yOff = evalModel(c0, x0);
                for (const auto& [k, v] : yOn) {
                    auto it = yOff.find(k);
                    if (it != yOff.end()) c.bodyDelta[k] = v - it->second;
                }
                c.useBodyDelta = true;
            }

            // висение: constant — обдув постоянным множителем (до physics PR 56 полосы в струе за срывом шумели ±2–5 Вт)
            const std::string hs = optStr(o, "hoverSlipstream", "full");
            if (hs != "constant" && hs != "full") throw std::runtime_error("hoverSlipstream: constant или full");
            if (c.hover && !acIn.rotors.empty() && hs == "constant" && optNum(c.fwd, "slipstream", 1) != 0) {
                Context c1 = c;
                std::vector<double> x0;
                for (const auto& u : ins) x0.push_back(u.nominal);
                c1.useBodyDelta = false;
                const UncertaintyOutputs ySlip = evalModel(c1, x0);
                c1.hoverNoSlip = true;
                c1.hoverSlipRatio = 1;
                const UncertaintyOutputs yNo = evalModel(c1, x0);
                auto a = ySlip.find("power_hover_W"), b = yNo.find("power_hover_W");
                if (a != ySlip.end() && b != yNo.end() && b->second > 0) {
                    c.hoverNoSlip = true;
                    c.hoverSlipRatio = a->second / b->second;
                    pr.scalars["hover_slipstream_ratio"] = c.hoverSlipRatio;
                    pr.messages.push_back(makeMessage(Message::Level::Info,
                        "висение: производные — trim без обдува поверхностей (slipstream=0, шум " + fmt(kNoSlipPowerNoiseW) +
                            " Вт); обдув (download оперения ∝ тяге) — множитель " + fmt(c.hoverSlipRatio) + " (" +
                            fmt(100 * (c.hoverSlipRatio - 1)) + " %) из номинала; рост доли download по входу в производные не входит — граница 2·(f − 1) включена в "
                            "relerr (tilt-tri по массе: −0,1 % к dlnP/dln m против МНК с обдувом); hoverSlipstream=full (по умолчанию) — с обдувом"));
                }
            }

            PropagationOptions po;
            po.method = optStr(o, "method", "linear");
            po.samples = static_cast<int>(optNum(o, "samples", 200));
            po.seed = static_cast<unsigned>(optNum(o, "seed", 1));
            po.threads = static_cast<int>(optNum(o, "threads", 0));
            po.cancelled = [&sink] { return sink.isCancelled(); };
            po.progress = [&sink](double f) { sink.report(0.05 + 0.95 * f, "uncertainty"); };
            // шум балансировки: шаг по входу для мощностей подбирается автоматически (≥ 60 шумов в разности)
            po.noise["power_cruise_W"] = kCruiseTrimPowerNoiseW;
            po.noise["power_hover_W"] = c.hoverNoSlip ? kNoSlipPowerNoiseW : kHoverTrimPowerNoiseW;
            po.minDeltaOverNoise = optNum(o, "noiseRatio", 60);
            const Context& cc = c;
            PropagationResult r = propagate([&cc](const std::vector<double>& x) { return evalModel(cc, x); }, ins, po);
            // constant: постоянный множитель обдува теряет рост доли download по входу — граница k_f·(f − 1), k_f ≤ 2
            // (tilt-tri по массе k_f ≈ 1,5: МНК с обдувом 1,440 против 1,421 без); добавляется к погрешности производной
            if (c.hoverNoSlip)
                if (auto it = r.q.find("power_hover_W"); it != r.q.end())
                    for (double& e : it->second.dQdxRelErr)
                        if (std::isfinite(e)) e += 2 * std::abs(c.hoverSlipRatio - 1);
            if (sink.isCancelled()) { pr.status = Status::Cancelled; return pr; }
            if (r.q.empty()) throw std::runtime_error("номинальный расчёт не дал величин");

            for (const auto& [k, s] : r.q) {
                pr.scalars[k + "_nominal"] = s.nominal;
                pr.scalars[k + "_mean"] = s.mean;
                pr.scalars[k + "_sd"] = s.sd;
                pr.scalars[k + "_p05"] = s.p05;
                pr.scalars[k + "_p95"] = s.p95;
                for (std::size_t i = 0; i < ins.size(); ++i) {
                    if (std::isfinite(s.dQdx[i])) pr.scalars["d(" + k + ")/d(" + ins[i].name + ")"] = s.dQdx[i];
                    if (s.varShare[i] > 0) pr.scalars["share(" + k + "," + ins[i].name + ")"] = s.varShare[i];
                    if (std::isfinite(s.dQdxRelErr[i])) pr.scalars["relerr(d(" + k + ")/d(" + ins[i].name + "))"] = s.dQdxRelErr[i];
                }
            }
            pr.scalars["uncertainty_evaluations"] = r.evaluations;
            pr.scalars["uncertainty_failed"] = r.failedEvaluations;
            {
                std::ostringstream os;
                os << "uncertainty: base " << c.base << ", метод " << po.method << (po.method == "mc" ? " (" + std::to_string(po.samples) + " образцов)" : "")
                   << ", расчётов " << r.evaluations << ". Входы:";
                for (const auto& u : ins)
                    os << " " << u.name << (u.dist == UncertainInput::Dist::Normal ? " N(" + fmt(u.mean) + ", σ " + fmt(u.sd) + ")"
                                                                                  : " U[" + fmt(u.lo) + ", " + fmt(u.hi) + "]");
                pr.messages.push_back(makeMessage(Message::Level::Info, os.str()));
            }
            if (c.useBodyDelta)
                pr.messages.push_back(makeMessage(Message::Level::Info,
                    "тела: Q = Q(тонкое тело) + (k − 1)·ΔQ, ΔQ = Q(тела) − Q(без тел) в номинале (взаимодействие с другими входами не учтено)"));
            if (ctOn && po.method == "mc")
                pr.messages.push_back(makeMessage(Message::Level::Info, "Монте-Карло: нормальные входы — полный расчёт, тела — линейная поправка"));
            for (const auto& n : r.notes) pr.messages.push_back(makeMessage(Message::Level::Warning, "uncertainty: " + n));
            if (po.method == "linear")
                pr.messages.push_back(makeMessage(Message::Level::Info,
                    "linear: среднее — расчётом в среднем каждого смещённого входа; p05/p95 — по выборке линейной модели "
                    "(20000), если есть равномерные входы, иначе нормальные квантили"));
            // явная лопасть (Rotor::blade) идёт в BEMT без калибровки стенда (+0,8°, Cd×2): по сверкам test_bemt
            // (NACA TR-640, Beaver) смещение CT и η много больше err.ct/err.cp — разброс его не покрывает
            // сгенерированная лопасть калибрована по одному винту (22.1×7.4, 2 лопасти): для винта другого D, P/D
            // или числа лопастей перенос калибровки не установлен
            if (!acIn.rotors.empty() && (c.hover || c.base == "coupled" || c.base == "trim")) {
                std::string ids, far;
                for (const auto& ro : acIn.rotors) {
                    if (!ro.blade.empty()) { ids += (ids.empty() ? "" : ", ") + ro.id; continue; }
                    const double pd = ro.diameter > 0 ? ro.pitchInch * 0.0254 / ro.diameter : 0;
                    if (std::abs(ro.diameter / kGeneratedBladeCalDiameterM - 1) > 0.10 ||
                        std::abs(pd / kGeneratedBladeCalPitchOverD - 1) > 0.10 || ro.blades != kGeneratedBladeCalBlades)
                        far += (far.empty() ? "" : ", ") + ro.id;
                }
                if (!ids.empty())
                    pr.messages.push_back(makeMessage(Message::Level::Warning,
                        "uncertainty: лопасть задана явно (" + ids + ") и идёт в BEMT без калибровки стенда — по сверке "
                        "NACA TR-640 и Beaver CT завышен на 23…40 % (до ×1,6 у нулевой тяги), КПД крейсера завышен на "
                        "0,02…0,07 (мощность занижена на 2…9 %); это систематика, err:ct и err:cp её не покрывают"));
                if (!far.empty())
                    pr.messages.push_back(makeMessage(Message::Level::Warning,
                        "uncertainty: винт (" + far + ") отличается от калибровочного 22.1×7.4, 2 лопасти, по D, P/D или числу "
                        "лопастей больше чем на 10 % — перенос калибровки лопасти (+0,8°, Cd×2) не установлен; err:ct и "
                        "err:cp могут занижать погрешность (без калибровки — до +23…40 % CT, −2…9 % мощности)"));
            }
            if (r.q.count("power_hover_W") || r.q.count("power_cruise_W"))
                pr.messages.push_back(makeMessage(Message::Level::Warning,
                    cpOn ? std::string("uncertainty: err:cp — нижняя оценка погрешности винта по мощности (невязка стенда Hobbywing "
                                       "V6215 по моменту −3,2…+1,2 %); перенос на другие винты не установлен — разброс мощности "
                                       "может быть занижен")
                         : std::string("uncertainty: разброс мощности занижен — погрешность винта по мощности (err:cp) не учтена")));
            // шум балансировки (trim): оценка погрешности производной √2·шум/|ΔQ| при выбранном шаге
            for (const char* q : {"power_hover_W", "power_cruise_W"}) {
                auto it = r.q.find(q);
                if (it == r.q.end()) continue;
                for (std::size_t i = 0; i < ins.size(); ++i) {
                    const double e = it->second.dQdxRelErr[i];
                    if (std::isfinite(e) ? e > 3.0 / po.minDeltaOverNoise && it->second.varShare[i] > 0.01 : false)
                        pr.messages.push_back(makeMessage(Message::Level::Warning,
                            std::string("uncertainty: ") + q + " по " + ins[i].name + ": погрешность производной от шума балансировки (≈" +
                                fmt(po.noise[q]) + " Вт) ±" + fmt(100 * e) + " % (95 %) при шаге ±" + fmt(it->second.halfStep[i]) +
                                " (предел шага " + fmt(po.maxStepSd) + "σ) — увеличить σ входа или уточнить trim"));
                    else if (std::isfinite(e) && e <= 3.0 / po.minDeltaOverNoise && it->second.halfStep[i] > ins[i].halfStep() * 1.0000001)
                        pr.messages.push_back(makeMessage(Message::Level::Info,
                            std::string("uncertainty: ") + q + " по " + ins[i].name + ": шаг увеличен до ±" + fmt(it->second.halfStep[i]) +
                                " из-за шума балансировки, погрешность производной ±" + fmt(100 * e) + " % (95 %)"));
                }
            }
            if (r.failedEvaluations > 0)
                pr.messages.push_back(makeMessage(Message::Level::Warning,
                    "uncertainty: не посчитано " + std::to_string(r.failedEvaluations) + " вариантов из " + std::to_string(r.evaluations)));

            // замечание: запас устойчивости может быть отрицательным
            auto sm = r.q.find("static_margin_mac");
            const double lim = optNum(o, "check.static_margin_p05_min", 0);
            if (sm != r.q.end() && std::isfinite(sm->second.p05) && sm->second.p05 < lim) {
                std::size_t top = 0;
                for (std::size_t i = 1; i < ins.size(); ++i)
                    if (sm->second.varShare[i] > sm->second.varShare[top]) top = i;
                pr.findings.push_back(makeFinding(
                    DesignFinding::Severity::Warning, "static_margin_uncertain", "stability",
                    "С учётом разброса входов и погрешностей методов запас устойчивости может быть меньше порога (p05)", "aircraft",
                    sm->second.p05, lim, "доля САХ",
                    "главный вклад в разброс: " + ins[top].name + " (" + fmt(100 * sm->second.varShare[top]) +
                        " % дисперсии); уточнить его или сдвинуть ЦТ вперёд"));
            }
        } catch (const std::exception& e) {
            pr.status = Status::Error;
            pr.messages.push_back(makeMessage(Message::Level::Error, std::string("uncertainty: ") + e.what()));
        }
        return pr;
    }
};

}  // namespace

void registerUncertainty(SolverRegistry& reg) {
    reg.add(UncertaintySolver().info(), [] { return std::make_unique<UncertaintySolver>(); });
}

}  // namespace vtol::physics
