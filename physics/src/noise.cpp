// Шум винтов: ФВ–Х (формулировка 1 Фарассата, компактные элементы) + широкополосный по Пеггу.
// Определения и допущения — в vtol/physics/noise.hpp.
#include "vtol/physics/noise.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <map>
#include <memory>

#include "vtol/physics/aero_eval.hpp"
#include "vtol/physics/bemt.hpp"
#include "vtol/physics/trim.hpp"
#include "vtol/physics/util.hpp"

#include "contract_init.hpp"

namespace vtol::physics {

namespace {

using cd = std::complex<double>;
constexpr double kPref = 20e-6;   // Па

// Ортонормированный базис плоскости диска: e1 × e2 = axis.
void diskBasis(const Vec3& axis, Vec3& e1, Vec3& e2) {
    const Vec3 a = axis.normalized();
    const Vec3 t = std::abs(a.x) < 0.9 ? Vec3{1, 0, 0} : Vec3{0, 1, 0};
    e1 = (t - a * a.dot(t)).normalized();
    e2 = a.cross(e1);
}

// Относительная толщина по имени профиля NACA (последние две цифры 4/5-значного обозначения).
double thicknessRatio(const std::string& name) {
    std::string digits;
    for (char ch : name)
        if (std::isdigit(static_cast<unsigned char>(ch))) digits += ch;
    if (digits.size() == 4 || digits.size() == 5) {
        const double tc = std::stod(digits.substr(digits.size() - 2)) / 100.0;
        if (tc > 0.01 && tc < 0.5) return tc;
    }
    return 0.10;
}

// 1/3-октавные центры 20 Гц … 20 кГц (точные основания 10^(k/10)).
std::vector<double> thirdOctaveCentres() {
    std::vector<double> f;
    for (int k = -17; k <= 13; ++k) f.push_back(1000.0 * std::pow(10.0, k / 10.0));
    return f;
}

}  // namespace

// ---------------------------------------------------------------------------------------------
ToneSpectrum rotorTones(const RotorAcousticSource& s, const Vec3& x, int nHarm, const AcousticMedium& med, int nTau) {
    ToneSpectrum out;
    const int B = std::max(1, s.blades);
    out.f1 = B * s.omega / (2 * kPi);
    nHarm = std::max(0, nHarm);
    out.p.assign(static_cast<std::size_t>(nHarm), cd{});
    out.pLoad = out.p;
    out.pThick = out.p;
    if (s.omega <= 0 || nHarm == 0 || s.r.empty()) return out;
    const int nMax = nHarm * B;   // старший номер гармоники частоты вращения
    const int N = nTau > 0 ? nTau : 4 * nMax + 64;
    Vec3 e1, e2;
    diskBasis(s.axis, e1, e2);
    const Vec3 a = s.axis.normalized();
    const double Tper = 2 * kPi / s.omega, dtau = Tper / N;
    const std::size_t ne = s.r.size();
    std::vector<cd> A1(static_cast<std::size_t>(nHarm)), A2 = A1, A3 = A1;
    for (int k = 0; k < N; ++k) {
        const double tau = k * dtau;
        const double psi = s.phase0 - s.spin * s.omega * tau;   // вращение вокруг −axis при spin = +1
        const double cp = std::cos(psi), sp = std::sin(psi);
        const Vec3 radial = e1 * cp + e2 * sp;
        const Vec3 vhat = (e1 * (-sp) + e2 * cp) * static_cast<double>(-s.spin);   // направление движения
        for (std::size_t i = 0; i < ne; ++i) {
            const Vec3 y = s.hub + radial * s.r[i];
            // сила лопасти на воздух: против тяги и по направлению движения (сопротивление вращению)
            const Vec3 F = a * (-s.thrust[i] / B) + vhat * (s.torque[i] / (B * s.r[i]));
            const Vec3 d = x - y;
            const double R = d.norm();
            if (R <= 1e-9) continue;
            const double Fr = F.dot(d) / R;
            const double g1 = Fr / R, g2 = Fr / (R * R), g3 = med.rho * s.volume[i] / R;
            const double phi = s.omega * (tau + R / med.c0);
            const cd base = std::polar(1.0, -B * phi);   // e^{−iBφ}
            cd e = base;
            for (int m = 0; m < nHarm; ++m) {
                A1[static_cast<std::size_t>(m)] += g1 * e;
                A2[static_cast<std::size_t>(m)] += g2 * e;
                A3[static_cast<std::size_t>(m)] += g3 * e;
                e *= base;
            }
        }
    }
    const cd I(0, 1);
    for (int m = 0; m < nHarm; ++m) {
        const std::size_t j = static_cast<std::size_t>(m);
        const double n = static_cast<double>((m + 1) * B);
        const cd G1 = A1[j] / static_cast<double>(N), G2 = A2[j] / static_cast<double>(N), G3 = A3[j] / static_cast<double>(N);
        const cd load = (I * (n * s.omega / med.c0) * G1 + G2) / (4 * kPi);
        const cd thick = -(n * s.omega) * (n * s.omega) * G3 / (4 * kPi);
        out.pLoad[j] = static_cast<double>(B) * load;
        out.pThick[j] = static_cast<double>(B) * thick;
        out.p[j] = out.pLoad[j] + out.pThick[j];
    }
    return out;
}

double harmonicRms(cd p) { return std::sqrt(2.0) * std::abs(p); }

double splFromRms(double prms) { return prms > 0 ? 20 * std::log10(prms / kPref) : -1e9; }

double sumDb(const std::vector<double>& levels) {
    double e = 0;
    for (double L : levels)
        if (L > -300) e += std::pow(10.0, L / 10);
    return e > 0 ? 10 * std::log10(e) : -1e9;
}

double gutinHarmonicRms(double T, double Q, double omega, int B, int m, double Re, double r, double theta,
                        const AcousticMedium& med) {
    const int n = m * B;
    const double kx = n * omega * Re * std::sin(theta) / med.c0;
    return n * omega / (2 * std::sqrt(2.0) * kPi * med.c0 * r) * std::abs(-T * std::cos(theta) + Q * med.c0 / (omega * Re * Re)) *
           std::abs(std::cyl_bessel_j(static_cast<double>(n), std::abs(kx)));
}

double compactThicknessHarmonicRms(double Vtot, double omega, int B, int m, double Re, double r, double theta,
                                   const AcousticMedium& med) {
    const int n = m * B;
    const double kx = n * omega * Re * std::sin(theta) / med.c0;
    return med.rho * Vtot * (n * omega) * (n * omega) * std::abs(std::cyl_bessel_j(static_cast<double>(n), std::abs(kx))) /
           (2 * std::sqrt(2.0) * kPi * r);
}

double aWeightingDb(double f) {
    const double f2 = f * f;
    const double ra = 12194.0 * 12194.0 * f2 * f2 /
                      ((f2 + 20.6 * 20.6) * std::sqrt((f2 + 107.7 * 107.7) * (f2 + 737.9 * 737.9)) * (f2 + 12194.0 * 12194.0));
    return 20 * std::log10(ra) + 2.00;
}

// Пегг: f(CL) = 10 lg(CL/0,4) при CL ≤ 0,48. Для CL > 0,48 опубликованная (в пересказах ANOPP) ветвь —
// 0,8 + 80 lg(CL/0,48) (stallBranch = true); в тексте TM-80200 она опирается на «предварительные данные».
// По умолчанию НЕ по Пеггу: продолжение 10 lg(CL/0,4), выбранное по замеру гексакоптера 15 кг, 6×21″, CL 0,79
// (64,7 против 64,9 дБА; опубликованная ветвь даёт ≈ +16 дБ). Основание — один замер, помечено предупреждением.
double peggClCorrectionDb(double CL, bool stallBranch) {
    if (CL <= 0) return -1e9;
    return (CL <= 0.48 || !stallBranch) ? 10 * std::log10(CL / 0.4) : 0.8 + 80 * std::log10(CL / 0.48);
}

double peggPeakFrequency(double thrust, double tipSpeed) {
    return -240 * std::log10(std::max(thrust, 1e-6)) + 2.448 * tipSpeed + 942;
}

BandSpectrum peggBroadband(double thrust, double tipSpeed, double bladeArea, double diskRadius, double r, double theta1,
                           const AcousticMedium& med, bool stallBranch) {
    BandSpectrum b;
    if (thrust <= 0 || tipSpeed <= 0 || bladeArea <= 0 || r <= 0) return b;
    (void)diskRadius;   // CL = 6CT/σ = 6T/(ρ·A_b·V_T²) — от R не зависит
    b.CL = 6 * thrust / (med.rho * bladeArea * tipSpeed * tipSpeed);
    b.fPeak = peggPeakFrequency(thrust, tipSpeed);
    if (b.fPeak <= 0) return b;
    // S(f/f_p) с шагом октава, lg2(f/f_p) = −5 … +6
    static const double S[12] = {-29.0, -24.5, -19.5, -15.3, -11.7, -7.5, -11.5, -12.1, -16.5, -17.0, -21.8, -26.4};
    const double c = std::cos(theta1);
    const double base = 60 * std::log10(tipSpeed / med.c0) + 10 * std::log10(bladeArea / (r * r) * (c * c + 0.1)) +
                        peggClCorrectionDb(b.CL, stallBranch) + 130;
    for (double f : thirdOctaveCentres()) {
        const double l2 = std::log2(f / b.fPeak);
        if (l2 < -5 - 1e-9 || l2 > 6 + 1e-9) continue;
        const double u = clampd(l2 + 5, 0, 11);
        const int i = std::min(10, static_cast<int>(std::floor(u)));
        const double t = u - i;
        b.f.push_back(f);
        b.spl.push_back(base + S[i] + t * (S[i + 1] - S[i]));
    }
    return b;
}

RotorAcousticSource acousticSource(const Rotor& rotor, const RotorResult& rr, const Vec3& hub, const Vec3& axis, double omega) {
    RotorAcousticSource s;
    s.id = rotor.id;
    s.hub = hub;
    s.axis = axis.normalized();
    s.blades = std::max(1, rotor.blades);
    s.spin = rotor.spin >= 0 ? 1 : -1;
    s.omega = omega;
    const BladeGeom b = makeBlade(rotor);
    s.radius = b.R;
    const std::size_t n = b.r.size();
    if (n == 0 || b.R <= 0) return s;
    std::vector<double> dr(n);
    for (std::size_t i = 0; i < n; ++i) {
        const double lo = i == 0 ? b.Rhub : 0.5 * (b.r[i - 1] + b.r[i]);
        const double hi = i + 1 == n ? b.R : 0.5 * (b.r[i] + b.r[i + 1]);
        dr[i] = std::max(0.0, hi - lo);
    }
    double sumT = 0, sumQ = 0, sumC = 0, sumDr = 0;
    for (std::size_t i = 0; i < n; ++i) {
        const double x = b.r[i] / b.R;
        const double dT = rr.dTdr.empty() ? 0 : interp1(rr.rR, rr.dTdr, x) * dr[i];
        const double dQ = rr.dQdr.empty() ? 0 : interp1(rr.rR, rr.dQdr, x) * dr[i];
        s.r.push_back(b.r[i]);
        s.thrust.push_back(dT);
        s.torque.push_back(dQ);
        const double tc = thicknessRatio(b.airfoil[i].name);
        s.volume.push_back(0.685 * tc * b.chord[i] * b.chord[i] * dr[i]);
        sumT += dT;
        sumQ += dQ;
        sumC += b.chord[i] * dr[i];
        sumDr += dr[i];
    }
    // нормировка распределения на итоговые T и Q расчёта ротора (интеграл по сетке лопасти отличается на доли %)
    if (std::abs(sumT) > 1e-12)
        for (auto& v : s.thrust) v *= rr.thrust / sumT;
    if (std::abs(sumQ) > 1e-12)
        for (auto& v : s.torque) v *= rr.torque / sumQ;
    s.chordMean = sumDr > 0 ? sumC / sumDr : 0;
    s.bladeArea = s.blades * sumC;
    return s;
}

// ---------------------------------------------------------------------------------------------
namespace {

struct ObserverLevels {
    double oaspl = -1e9, dBA = -1e9, tonal = -1e9, broadband = -1e9;
    std::vector<std::pair<double, double>> tones;   // (f, p_rms) после суммирования
    std::vector<std::pair<double, double>> bands;   // (f, SPL) сумма по роторам
    std::map<std::string, std::vector<double>> harmonicSpl;   // по роторам
};

struct NoiseSetup {
    std::vector<RotorAcousticSource> src;
    std::vector<double> thrust;   // T ротора, Н
    AcousticMedium med;
    int nHarm = 10;
    bool coherent = false, broadband = true, stallBranch = false;
};

ObserverLevels evalObserver(const NoiseSetup& S, const Vec3& x) {
    ObserverLevels L;
    // тона: (частота, комплексная амплитуда); при когерентной сумме — сложение на совпадающих частотах
    std::vector<std::pair<double, cd>> tones;
    double eTonal = 0;
    for (std::size_t k = 0; k < S.src.size(); ++k) {
        const auto& s = S.src[k];
        const ToneSpectrum ts = rotorTones(s, x, S.nHarm, S.med);
        auto& hs = L.harmonicSpl[s.id];
        for (std::size_t m = 0; m < ts.p.size(); ++m) {
            const double f = ts.f1 * static_cast<double>(m + 1);
            hs.push_back(splFromRms(harmonicRms(ts.p[m])));
            bool merged = false;
            if (S.coherent)
                for (auto& t : tones)
                    if (std::abs(t.first - f) <= 1e-6 * f) { t.second += ts.p[m]; merged = true; break; }
            if (!merged) tones.emplace_back(f, ts.p[m]);
        }
    }
    double eA = 0, eTot = 0;
    for (const auto& [f, p] : tones) {
        const double pr = harmonicRms(p);
        const double e = pr * pr / (kPref * kPref);
        L.tones.emplace_back(f, pr);
        eTonal += e;
        eA += e * std::pow(10.0, aWeightingDb(f) / 10);
    }
    eTot = eTonal;
    double eBb = 0;
    if (S.broadband) {
        std::map<long, std::pair<double, double>> bandE;   // ключ — номер 1/3-октавы
        for (std::size_t k = 0; k < S.src.size(); ++k) {
            const auto& s = S.src[k];
            const Vec3 d = x - s.hub;
            const double r = d.norm();
            if (r <= 1e-9) continue;
            const double cth1 = clampd(d.dot(-s.axis) / r, -1, 1);
            const BandSpectrum b = peggBroadband(S.thrust[k], s.omega * s.radius, s.bladeArea, s.radius, r, std::acos(cth1), S.med, S.stallBranch);
            for (std::size_t i = 0; i < b.f.size(); ++i) {
                const long key = std::lround(10 * std::log10(b.f[i] / 1000.0));
                auto& be = bandE[key];
                be.first = b.f[i];
                be.second += std::pow(10.0, b.spl[i] / 10);
            }
        }
        for (const auto& [key, fe] : bandE) {
            (void)key;
            L.bands.emplace_back(fe.first, 10 * std::log10(fe.second));
            eBb += fe.second;
            eA += fe.second * std::pow(10.0, aWeightingDb(fe.first) / 10);
        }
    }
    eTot += eBb;
    L.tonal = eTonal > 0 ? 10 * std::log10(eTonal) : -1e9;
    L.broadband = eBb > 0 ? 10 * std::log10(eBb) : -1e9;
    L.oaspl = eTot > 0 ? 10 * std::log10(eTot) : -1e9;
    L.dBA = eA > 0 ? 10 * std::log10(eA) : -1e9;
    return L;
}

const char* kNoiseVersion = "0.1.0";

class NoiseSolver final : public ISolver {
public:
    const SolverInfo& info() const override {
        static const SolverInfo i = makeInfo(
            "noise", "Шум винтов",
            "Фокс Уильямс – Хоукингс (форм. 1 Фарассата), компактные элементы лопасти по BEMT: шум нагрузки и толщины на "
            "гармониках BPF; широкополосный — Пегг (NASA TM-80200); сумма по роторам; OASPL и дБА (IEC 61672)",
            CapRotor | CapFieldOutput, kNoiseVersion,
            std::vector<SolverInfo::Option>{
                makeOption("distance", "Расстояние до наблюдателя, м", "10", "от центра роторов; основной наблюдатель — прямо под аппаратом"),
                makeOption("harmonics", "Гармоник BPF", "10", "компактная модель надёжна для первых гармоник (хорда ≪ длины волны)"),
                makeOption("sum", "Сумма по роторам", "energy", "energy — некогерентно (+3 дБ на два одинаковых); coherent — с фазами на совпадающих частотах (фазы лопастей неизвестны: оценка сверху/снизу)"),
                makeOption("broadband", "Широкополосный шум", "1", "модель Пегга, 1/3-октавы"),
                makeOption("peggHighCL", "Пегг: ветвь срыва при CL > 0,48", "0", "1 — ветвь Пегга 0,8 + 80 lg(CL/0,48) (оценка сверху); 0 — продолжение 10 lg(CL/0,4), подобрано по замеру гексакоптера"),
                makeOption("dirStep", "Шаг диаграммы направленности, °", "10", "в плоскости x–z: 0° — вниз, 90° — вперёд, 180° — вверх"),
                makeOption("ground", "Карта на земле", "1", "сетка noise_ground: OASPL_dB, dBA"),
                makeOption("height", "Высота над землёй, м", "10", "если в условии не задана высота над землёй"),
                makeOption("groundHalfWidth", "Полуширина карты, м", "30", ""),
                makeOption("groundN", "Узлов карты по стороне", "21", ""),
                makeOption("fields", "Линии и карта для GUI", "1", "0 — только числа"),
                makeOption("nPsi", "Точек по азимуту (BEMT)", "24", ""),
                makeOption("driveEfficiency", "КПД мотор+регулятор", "0.75", "P_эл = P_вал/η")});
        return i;
    }

    PointResult solvePoint(const Aircraft& ac, const FlightCondition& fc, const std::map<std::string, std::string>& o,
                           const ProgressSink& sink) override {
        PointResult pr;
        pr.condition = fc;
        try {
            if (sink.isCancelled()) { pr.status = Status::Cancelled; return pr; }
            if (ac.rotors.empty()) {
                pr.status = Status::InvalidInput;
                pr.messages.push_back(makeMessage(Message::Level::Error, "noise: в проекте нет роторов"));
                return pr;
            }
            bool given = false;
            for (const auto& [id, st] : fc.rotors) {
                (void)id;
                if (st.enabled && (st.rpm > 0 || st.thrustN > 0)) given = true;
            }
            AircraftEval ev;
            if (given) {
                ev = evaluateAircraft(ac, fc, evalOptionsFrom(o, "bemt"));
            } else if (!ac.masses.empty()) {
                sink.report(0.05, "балансировка (обороты роторов не заданы)");
                EvalOptions eo = evalOptionsFrom(o, "trim");
                eo.fields = false;
                TrimResult tr = trimAircraft(ac, fc, eo, TrimOptions{});
                ev = std::move(tr.eval);
                ev.pr.scalars["trim_converged"] = tr.converged ? 1 : 0;
                ev.pr.scalars["trim_feasible"] = tr.feasible ? 1 : 0;
                if (!tr.converged)
                    ev.pr.messages.push_back(makeMessage(Message::Level::Warning, "noise: балансировка не сошлась, уровни по последней итерации"));
            } else {
                pr.status = Status::InvalidInput;
                pr.messages.push_back(makeMessage(Message::Level::Error,
                                                  "noise: не заданы обороты или тяги роторов, и нет масс для балансировки"));
                return pr;
            }
            pr = std::move(ev.pr);
            pr.condition = fc;
            pr.fields.clear();
            pr.lines.clear();
            if (sink.isCancelled()) { pr.status = Status::Cancelled; return pr; }

            NoiseSetup S;
            S.med.rho = fc.atm.rho;
            S.med.c0 = fc.atm.a;
            S.nHarm = std::clamp(static_cast<int>(optNum(o, "harmonics", 10)), 1, 50);
            S.coherent = optStr(o, "sum", "energy") == "coherent";
            S.broadband = optNum(o, "broadband", 1) != 0;
            S.stallBranch = optNum(o, "peggHighCL", 0) != 0;
            Vec3 ref{};
            for (const auto& re : ev.rotors) {
                if (!re.active || re.omega <= 0) continue;
                const Rotor* rot = nullptr;
                for (const auto& r : ac.rotors)
                    if (r.id == re.id) rot = &r;
                if (!rot) continue;
                S.src.push_back(acousticSource(*rot, re.result, re.pose.hub, re.pose.axis, re.omega));
                S.thrust.push_back(re.result.thrust);
                ref += re.pose.hub;
                pr.scalars["BPF_" + re.id + "_Hz"] = S.src.back().blades * re.omega / (2 * kPi);
            }
            if (S.src.empty()) {
                pr.status = Status::InvalidInput;
                pr.messages.push_back(makeMessage(Message::Level::Error, "noise: нет работающих роторов"));
                return pr;
            }
            ref /= static_cast<double>(S.src.size());
            for (std::size_t k = 0; k < S.src.size() && S.broadband; ++k) {
                const auto& s = S.src[k];
                const double VT = s.omega * s.radius;
                const double CL = s.bladeArea > 0 && VT > 0 ? 6 * S.thrust[k] / (S.med.rho * s.bladeArea * VT * VT) : 0;
                pr.scalars["noise_CL_" + s.id] = CL;
                if (CL > 0.48) {
                    char buf[640];
                    std::snprintf(buf, sizeof buf,
                                  "noise: %s — средний CL лопасти %.2f > 0,48: по Пеггу здесь ветвь 0,8 + 80 lg(CL/0,48); по умолчанию "
                                  "взято продолжение 10 lg(CL/0,4), подобранное по одному замеру гексакоптера (не по Пеггу); "
                                  "peggHighCL = 1 — ветвь Пегга (≈ +15 дБ, оценка сверху)",
                                  s.id.c_str(), CL);
                    pr.messages.push_back(makeMessage(Message::Level::Warning, buf));
                }
            }
            pr.messages.push_back(makeMessage(Message::Level::Warning,
                "noise: нагрузка лопастей осесимметричная — тоны от нестационарной нагрузки (взаимное влияние винтов, "
                "конструкция в струе) не моделируются; у реальных мультироторов они вблизи оси винтов (под аппаратом) "
                "обычно преобладают, поэтому тональный уровень и дБА там — оценка снизу"));
            if (fc.airspeed > 5)
                pr.messages.push_back(makeMessage(Message::Level::Warning,
                    "noise: модель для висения и малых скоростей (осесимметричная нагрузка, неподвижная среда); при V = " +
                    std::to_string(static_cast<int>(std::lround(fc.airspeed))) + " м/с уровни — оценка"));
            // компактность: k·c ≤ 1 (хорда меньше λ/2π)
            for (const auto& s : S.src) {
                const double f = s.blades * s.omega / (2 * kPi);
                const int mOk = s.chordMean > 0 ? static_cast<int>(S.med.c0 / (2 * kPi * f * s.chordMean)) : S.nHarm;
                if (mOk < S.nHarm) {
                    char buf[200];
                    std::snprintf(buf, sizeof buf, "noise: %s — гармоники выше %d-й некомпактны по хорде (оценка)", s.id.c_str(),
                                  std::max(mOk, 0));
                    pr.messages.push_back(makeMessage(Message::Level::Info, buf));
                }
            }
            const double d = std::max(0.1, optNum(o, "distance", 10));
            pr.scalars["noise_distance_m"] = d;
            sink.report(0.2, "шум: основной наблюдатель");
            const ObserverLevels L0 = evalObserver(S, ref + Vec3{0, 0, -d});
            pr.scalars["noise_OASPL_dB"] = L0.oaspl;
            pr.scalars["noise_dBA"] = L0.dBA;
            pr.scalars["noise_tonal_dB"] = L0.tonal;
            if (S.broadband) pr.scalars["noise_broadband_dB"] = L0.broadband;
            for (const auto& [id, hs] : L0.harmonicSpl)
                for (std::size_t m = 0; m < hs.size(); ++m) pr.scalars["noise_h" + std::to_string(m + 1) + "_" + id + "_dB"] = hs[m];

            const bool fields = optNum(o, "fields", 1) != 0;
            // направленность в плоскости x–z
            const double step = std::clamp(optNum(o, "dirStep", 10), 1.0, 90.0);
            Polyline dir;
            dir.name = "noise_directivity";
            double maxL = -1e9, maxPhi = 0;
            for (double phi = 0; phi <= 180 + 1e-9; phi += step) {
                const double a = deg2rad(phi);
                const Vec3 x = ref + Vec3{-std::sin(a), 0, -std::cos(a)} * d;
                const ObserverLevels L = evalObserver(S, x);
                char key[48];
                std::snprintf(key, sizeof key, "noise_OASPL_dB_phi%g", phi);
                pr.scalars[key] = L.oaspl;
                if (L.oaspl > maxL) { maxL = L.oaspl; maxPhi = phi; }
                dir.points.push_back(x);
                dir.scalar.push_back(L.oaspl);
                if (sink.isCancelled()) { pr.status = Status::Cancelled; return pr; }
            }
            pr.scalars["noise_OASPL_max_dB"] = maxL;
            pr.scalars["noise_OASPL_max_phi_deg"] = maxPhi;
            if (fields) {
                pr.lines.push_back(dir);
                Polyline sp;
                sp.name = "noise_spectrum";   // x — частота, Гц; z и scalar — SPL, дБ (не для 3D)
                std::vector<std::pair<double, double>> t = L0.tones;
                std::sort(t.begin(), t.end());
                for (const auto& [f, prms] : t) {
                    sp.points.push_back(Vec3{f, 0, splFromRms(prms)});
                    sp.scalar.push_back(splFromRms(prms));
                }
                pr.lines.push_back(sp);
                if (S.broadband) {
                    Polyline bb;
                    bb.name = "noise_spectrum_broadband";
                    for (const auto& [f, L] : L0.bands) {
                        bb.points.push_back(Vec3{f, 0, L});
                        bb.scalar.push_back(L);
                    }
                    pr.lines.push_back(bb);
                }
            }
            if (fields && optNum(o, "ground", 1) != 0) {
                const double h = fc.heightAboveGround > 0 ? fc.heightAboveGround : std::max(0.1, optNum(o, "height", 10));
                const double hw = std::max(0.5, optNum(o, "groundHalfWidth", 30));
                const int n = std::clamp(static_cast<int>(optNum(o, "groundN", 21)), 2, 201);
                FieldMesh g;
                g.name = "noise_ground";
                auto& oa = g.pointScalars["OASPL_dB"];
                auto& da = g.pointScalars["dBA"];
                for (int j = 0; j < n; ++j) {
                    sink.report(0.3 + 0.7 * j / n, "шум: карта на земле");
                    if (sink.isCancelled()) { pr.status = Status::Cancelled; return pr; }
                    for (int i = 0; i < n; ++i) {
                        const Vec3 x{ref.x - hw + 2 * hw * i / (n - 1), ref.y - hw + 2 * hw * j / (n - 1), ref.z - h};
                        const ObserverLevels L = evalObserver(S, x);
                        g.points.push_back(x);
                        oa.push_back(L.oaspl);
                        da.push_back(L.dBA);
                    }
                }
                for (int j = 0; j + 1 < n; ++j)
                    for (int i = 0; i + 1 < n; ++i) {
                        const int a = j * n + i;
                        g.cells.push_back({a, a + 1, a + n + 1, a + n});
                    }
                pr.scalars["noise_ground_height_m"] = h;
                pr.fields.push_back(std::move(g));
            }
            sink.report(1.0, "шум: готово");
        } catch (const std::exception& e) {
            pr.status = Status::Error;
            pr.messages.push_back(makeMessage(Message::Level::Error, std::string("noise: ") + e.what()));
        }
        return pr;
    }
};

}  // namespace

void registerNoise(SolverRegistry& reg) {
    reg.add(NoiseSolver().info(), [] { return std::make_unique<NoiseSolver>(); });
}

}  // namespace vtol::physics
