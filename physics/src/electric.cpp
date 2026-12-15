// electric.cpp — привод винта: мотор постоянного тока, регулятор, батарея. Формулы — в electric.hpp.
#include "vtol/physics/electric.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

#include "vtol/types.hpp"

namespace vtol::physics {

namespace {

struct Stage {
    double Im = 0, Um = 0, Pm = 0, Pin = 0, etaEsc = 0;
};

// Мотор и регулятор при заданных ω и Q.
Stage motorEsc(const Motor& m, double kvRad, double omega, double Q, const ElectricOptions& o) {
    Stage s;
    s.Im = Q * kvRad + m.i0;
    s.Um = omega / kvRad + s.Im * m.r0;
    s.Pm = s.Um * s.Im;
    if (o.escEfficiency > 0) {
        s.etaEsc = std::min(o.escEfficiency, 1.0);
        s.Pin = s.Pm / s.etaEsc;
    } else {
        s.Pin = s.Pm + s.Im * s.Im * o.escResistance + o.escFixedLossW;
        s.etaEsc = s.Pin > 0 ? s.Pm / s.Pin : 1.0;
    }
    return s;
}

// Напряжение батареи под нагрузкой: U² − (U_oc − R·I_доп)·U + R·N·P_вх = 0, больший корень.
// Возвращает false, если батарея не может отдать такую мощность.
bool loadedVoltage(double Uoc, double R, double extraCurrent, int n, double Pin, double& U) {
    const double Up = Uoc - R * extraCurrent;
    if (R <= 0) {
        U = Up;
        return U > 0;
    }
    const double disc = Up * Up - 4 * R * n * Pin;
    if (disc < 0 || Up <= 0) return false;
    U = 0.5 * (Up + std::sqrt(disc));
    return U > 0;
}

void addNote(std::string& note, const std::string& s) {
    if (!note.empty()) note += "; ";
    note += s;
}

std::string fmt(const char* f, double a, double b) {
    char buf[160];
    std::snprintf(buf, sizeof buf, f, a, b);
    return buf;
}

}  // namespace

double batteryOpenCircuitVoltage(const Battery& b, double soc) {
    // Опорные точки с подстановкой недостающих: (0, min), (0.5, nominal), (1, max).
    double vMin = b.minVoltage, vNom = b.nominalVoltage, vMax = b.maxVoltage;
    if (vNom <= 0) vNom = vMax > 0 && vMin > 0 ? 0.5 * (vMax + vMin) : std::max(vMax, vMin);
    if (vMax <= 0) vMax = vNom;
    if (vMin <= 0) vMin = vNom;
    const double s = std::clamp(soc, 0.0, 1.0);
    return s < 0.5 ? vMin + (vNom - vMin) * (s / 0.5) : vNom + (vMax - vNom) * ((s - 0.5) / 0.5);
}

ElectricPoint electricPoint(const Motor& m, const Battery& b, double omega, double shaftTorque, int motorsOnBattery,
                            const ElectricOptions& o) {
    ElectricPoint e;
    if (m.kv <= 0) {
        e.note = "у мотора «" + m.id + "» не задан Kv";
        return e;
    }
    if (!(omega >= 0) || !(shaftTorque >= 0) || !std::isfinite(omega) || !std::isfinite(shaftTorque)) {
        e.note = "обороты и момент на валу должны быть ≥ 0 (рекуперация не моделируется)";
        return e;
    }
    const int n = std::max(motorsOnBattery, 1);
    const double Uoc = batteryOpenCircuitVoltage(b, o.soc);
    if (Uoc <= 0) {
        e.note = "у батареи «" + b.id + "» не заданы напряжения";
        return e;
    }
    const double kvRad = m.kv * 2 * kPi / 60;
    const double R = std::max(b.internalResistance, 0.0);
    e.ok = true;
    if (m.r0 <= 0 && m.i0 <= 0) addNote(e.note, "нет паспортных R0 и I0 мотора: потери мотора не учтены (η_м = 1)");

    const Stage s = motorEsc(m, kvRad, omega, shaftTorque, o);
    e.currentMotor = s.Im;
    e.voltageMotor = s.Um;
    e.efficiencyEsc = s.etaEsc;
    e.efficiencyMotor = s.Pm > 0 ? shaftTorque * omega / s.Pm : 1.0;
    e.powerElectric = s.Pin;

    double Ub = 0;
    if (!loadedVoltage(Uoc, R, o.extraCurrent, n, s.Pin, Ub)) {
        e.ok = false;
        addNote(e.note, fmt("батарея не отдаёт %.0f Вт на %.0f моторов: превышена мощность при её внутреннем сопротивлении",
                            s.Pin, n));
        e.voltageBattery = 0.5 * (Uoc - R * o.extraCurrent);  // напряжение в точке максимальной мощности
        e.current = e.voltageBattery > 0 ? s.Pin / e.voltageBattery : 0;
    } else {
        e.voltageBattery = Ub;
        e.current = s.Pin / Ub;
    }
    e.currentBatteryTotal = n * e.current + o.extraCurrent;

    // паспортный предел относится к току мотора (фазному), а не к току со стороны батареи: на частичном газе
    // регулятор понижает напряжение, и ток мотора больше тока батареи
    if (m.maxCurrent > 0 && e.currentMotor > m.maxCurrent) {
        e.ok = false;
        addNote(e.note, fmt("ток мотора %.1f А больше паспортного %.1f А", e.currentMotor, m.maxCurrent));
    }
    if (o.batteryMaxCurrent > 0 && e.currentBatteryTotal > o.batteryMaxCurrent) {
        e.ok = false;
        addNote(e.note, fmt("ток батареи %.1f А больше предельного %.1f А", e.currentBatteryTotal, o.batteryMaxCurrent));
    }
    if (e.voltageBattery > 0 && s.Um > o.maxDuty * e.voltageBattery) {
        e.ok = false;
        addNote(e.note, fmt("мотору нужно %.1f В, а на полном газе доступно %.1f В: обороты недостижимы", s.Um,
                            o.maxDuty * e.voltageBattery));
    }

    // Предел оборотов при законе винта Q = k·ω²: корень U_м(ω) = maxDuty·U_б(ω) бисекцией.
    const double k = omega > 0 ? shaftTorque / (omega * omega) : 0.0;
    auto excess = [&](double w) {
        const Stage t = motorEsc(m, kvRad, w, k * w * w, o);
        double U = 0;
        if (!loadedVoltage(Uoc, R, o.extraCurrent, n, t.Pin, U)) return 1.0;  // батарея не тянет — за пределом
        return t.Um - o.maxDuty * U;
    };
    double lo = 0, hi = kvRad * Uoc * 1.05 + 1;  // выше оборотов холостого хода при полном U_oc не бывает
    if (excess(lo) >= 0) {
        e.omegaMaxUnderLoad = 0;
    } else {
        for (int i = 0; i < 200 && hi - lo > 1e-9 * hi; ++i) {
            const double mid = 0.5 * (lo + hi);
            (excess(mid) < 0 ? lo : hi) = mid;
        }
        e.omegaMaxUnderLoad = lo;
    }
    return e;
}

}  // namespace vtol::physics
