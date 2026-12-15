// Привод винта (electric): мотор, регулятор, батарея.
//  1) Аналитика мотора постоянного тока: при I0 = 0 η_м = 1 − I·R0/U; при R0 = I0 = 0 η_м = 1 и P_эл = Q·ω.
//  2) Закон Ома для батареи: U_б = U_oc − I_общ·R_вн, I_общ = N·P_вх/U_б + I_доп; предел мощности U_oc²/(4R).
//  3) ЭДС батареи по степени заряда, модель потерь регулятора, проверки пределов.
//  4) Независимый эталон: стенд Hobbywing V6215 210KV + MV 22.1×7.4 при 46 В (hobbywing.com/en/products/hv6215210kv):
//     по паспортным Kv = 210, R0 = 48,2 мОм, I0 = 2,6 А и стендовому моменту считаем ток от источника, ±10 %.
//     КПД регулятора 0,95 — допущение (не из паспорта). Предел оборотов на полном газе — данные калибровки maxDuty.
#include <cmath>
#include <string>

#include "support/check.hpp"
#include "vtol/physics/electric.hpp"

using namespace vtol;
using namespace vtol::physics;
namespace T = vtol::test;

namespace {
Motor motor(double kv, double r0, double i0, double maxCurrent = 0) {
    Motor m;
    m.id = "m";
    m.kv = kv;
    m.r0 = r0;
    m.i0 = i0;
    m.maxCurrent = maxCurrent;
    return m;
}
Battery battery(double vMin, double vNom, double vMax, double r) {
    Battery b;
    b.id = "b";
    b.minVoltage = vMin;
    b.nominalVoltage = vNom;
    b.maxVoltage = vMax;
    b.internalResistance = r;
    return b;
}
constexpr double rpm2rad(double rpm) { return rpm * kPi / 30; }
}  // namespace

int main() {
    VT_SECTION("Аналитика мотора постоянного тока");
    {
        const Battery src = battery(50, 50, 50, 0);
        ElectricOptions o;
        o.escEfficiency = 1;
        o.maxDuty = 1;
        // I0 = 0: η = 1 − I·R0/U
        const Motor m = motor(100, 0.1, 0);
        const double w = rpm2rad(3000), Q = 1.2, kvRad = 100 * 2 * kPi / 60;
        const ElectricPoint e = electricPoint(m, src, w, Q, 1, o);
        const double I = Q * kvRad, U = w / kvRad + I * 0.1;
        T::rel("ток мотора I = Q·Kv_рад, А", e.currentMotor, I, 1e-12);
        T::rel("напряжение U = ω/Kv_рад + I·R0, В", e.voltageMotor, U, 1e-12);
        T::rel("КПД мотора при I0 = 0: 1 − I·R0/U", e.efficiencyMotor, 1 - I * 0.1 / U, 1e-12);
        T::rel("ток от источника = P/U_ист, А", e.current, U * I / 50, 1e-12);
        // R0 = I0 = 0: идеальный мотор
        const ElectricPoint id = electricPoint(motor(100, 0, 0), src, w, Q, 1, o);
        T::near("КПД мотора при R0 = I0 = 0", id.efficiencyMotor, 1.0, 1e-12);
        T::rel("P_эл = Q·ω при R0 = I0 = 0 и η_esc = 1, Вт", id.powerElectric, Q * w, 1e-12);
        T::truth("при R0 = I0 = 0 есть пометка об отсутствии паспорта", id.note.find("R0") != std::string::npos);
        // I0 > 0, R0 = 0: η = Q·ω/(U·(I + I0)) = I/(I + I0)
        const ElectricPoint i0 = electricPoint(motor(100, 0, 2), src, w, Q, 1, o);
        T::rel("КПД мотора при R0 = 0: I/(I + I0)", i0.efficiencyMotor, I / (I + 2), 1e-12);
    }

    VT_SECTION("Регулятор");
    {
        const Battery src = battery(48, 48, 48, 0);
        ElectricOptions o;
        o.maxDuty = 1;
        const Motor m = motor(210, 0.05, 1);
        const double w = rpm2rad(4000), Q = 1.0;
        o.escEfficiency = 0.9;
        const ElectricPoint a = electricPoint(m, src, w, Q, 1, o);
        T::rel("P_вх = P_м/η_esc", a.powerElectric, a.voltageMotor * a.currentMotor / 0.9, 1e-12);
        T::near("η_esc по опции", a.efficiencyEsc, 0.9, 1e-12);
        o.escEfficiency = 0;
        o.escResistance = 0.01;
        o.escFixedLossW = 3;
        const ElectricPoint b = electricPoint(m, src, w, Q, 1, o);
        T::rel("P_вх = P_м + I²·R_esc + P_пост, Вт", b.powerElectric,
               b.voltageMotor * b.currentMotor + b.currentMotor * b.currentMotor * 0.01 + 3, 1e-12);
    }

    VT_SECTION("Батарея: ЭДС, закон Ома, предел мощности");
    {
        const Battery bt = battery(39.6, 43.2, 50.4, 0.03);
        T::near("U_oc(SOC 0) = minVoltage", batteryOpenCircuitVoltage(bt, 0), 39.6, 1e-12);
        T::near("U_oc(SOC 0.5) = nominalVoltage", batteryOpenCircuitVoltage(bt, 0.5), 43.2, 1e-12);
        T::near("U_oc(SOC 1) = maxVoltage", batteryOpenCircuitVoltage(bt, 1), 50.4, 1e-12);
        T::near("U_oc(SOC 0.75) — линейно между nominal и max", batteryOpenCircuitVoltage(bt, 0.75), 46.8, 1e-12);
        T::near("U_oc только с nominal", batteryOpenCircuitVoltage(battery(0, 44, 0, 0), 0.2), 44, 1e-12);

        ElectricOptions o;
        o.soc = 1;
        o.extraCurrent = 2;
        o.maxDuty = 1;
        const Motor m = motor(210, 0.0482, 2.6);
        const double w = rpm2rad(5500), Q = 2.0;
        const ElectricPoint e = electricPoint(m, bt, w, Q, 3, o);
        T::rel("закон Ома: U_б = U_oc − I_общ·R", e.voltageBattery, 50.4 - e.currentBatteryTotal * 0.03, 1e-10);
        T::rel("I_общ = 3·P_вх/U_б + I_доп, А", e.currentBatteryTotal, 3 * e.powerElectric / e.voltageBattery + 2, 1e-10);
        T::truth("точка достижима", e.ok);
        // Мощность больше U_oc²/(4R): батарея не отдаёт
        const ElectricPoint big = electricPoint(motor(210, 0.0482, 2.6), battery(10, 10, 10, 1.0), rpm2rad(1500), 3.0, 1, o);
        T::truth("мощность больше U²/4R — точка недостижима", !big.ok);
    }

    VT_SECTION("Пределы и неверный ввод");
    {
        const Battery src = battery(46, 46, 46, 0);
        ElectricOptions o;
        const ElectricPoint c = electricPoint(motor(210, 0.0482, 2.6, 40), src, rpm2rad(6500), 2.86, 1, o);
        T::truth("ток больше паспортного maxCurrent — ok = false", !c.ok && c.note.find("паспортного") != std::string::npos);
        // частичный газ: ток мотора больше тока батареи; предел между ними должен срабатывать (по току мотора)
        const ElectricPoint pg = electricPoint(motor(210, 0.0482, 2.6), src, rpm2rad(3000), 2.0, 1, o);
        std::printf("   частичный газ: ток мотора %.1f А, ток батареи %.1f А\n", pg.currentMotor, pg.current);
        T::truth("частичный газ: ток мотора > тока батареи", pg.currentMotor > pg.current * 1.3);
        const double lim = 0.5 * (pg.currentMotor + pg.current);
        const ElectricPoint pl = electricPoint(motor(210, 0.0482, 2.6, lim), src, rpm2rad(3000), 2.0, 1, o);
        T::truth("предел мотора между током батареи и током мотора — ok = false", !pl.ok && pl.note.find("паспортного") != std::string::npos);
        o.batteryMaxCurrent = 100;
        const ElectricPoint d = electricPoint(motor(210, 0.0482, 2.6), src, rpm2rad(5500), 2.05, 4, o);
        T::truth("общий ток 4 моторов больше предела батареи — ok = false", !d.ok);
        o.batteryMaxCurrent = 0;
        const ElectricPoint v = electricPoint(motor(210, 0.0482, 2.6), src, rpm2rad(9000), 1.0, 1, o);
        T::truth("обороты выше доступного напряжения — ok = false", !v.ok);
        T::truth("Kv = 0 — ok = false", !electricPoint(motor(0, 0, 0), src, 100, 1, 1, o).ok);
        T::truth("отрицательный момент — ok = false", !electricPoint(motor(210, 0, 0), src, 100, -1, 1, o).ok);
        T::truth("нет напряжений батареи — ok = false",
                 !electricPoint(motor(210, 0, 0), battery(0, 0, 0, 0), 100, 1, 1, o).ok);
        // Предел оборотов без нагрузки (R0 = I0 = 0, duty 1): ω = Kv_рад·U
        ElectricOptions o1;
        o1.maxDuty = 1;
        o1.escEfficiency = 1;
        const ElectricPoint z = electricPoint(motor(100, 0, 0), battery(40, 40, 40, 0), 0, 0, 1, o1);
        T::rel("ω_max без нагрузки = Kv_рад·U, рад/с", z.omegaMaxUnderLoad, 100 * 2 * kPi / 60 * 40, 1e-6);
    }

    VT_SECTION("Стенд Hobbywing V6215 210KV + MV 22.1×7.4, 46 В: ток от источника (независимый эталон)");
    {
        // hobbywing.com/en/products/hv6215210kv: ток А, об/мин, момент Н·м (22 точки, газ 32…100 %)
        const double I[] = {4.9,  5.1,  6.3,  7.9,  9.6,  11.6, 13.7, 15.9, 18.3, 20.7, 23.2,
                            25.9, 28.8, 31.9, 35.3, 39.2, 43.4, 48.1, 53.3, 58.9, 64.7, 81.2};
        const double n[] = {2931, 2968, 3216, 3477, 3736, 3981, 4210, 4424, 4624, 4813, 4995,
                            5174, 5352, 5533, 5719, 5909, 6104, 6301, 6495, 6681, 6851, 7220};
        const double Q[] = {0.56, 0.57, 0.67, 0.78, 0.91, 1.03, 1.16, 1.29, 1.41, 1.54, 1.66,
                            1.79, 1.92, 2.05, 2.20, 2.35, 2.51, 2.68, 2.86, 3.05, 3.23, 3.68};
        const Motor m = motor(210, 0.0482, 2.6, 81);
        const Battery src = battery(46, 46, 46, 0);  // стенд: источник 46 В
        const ElectricOptions o;                       // η_esc 0,95, maxDuty 0,83
        bool allOk = true;
        for (int i = 0; i < 22; ++i) {
            const ElectricPoint e = electricPoint(m, src, rpm2rad(n[i]), Q[i], 1, o);
            T::rel("стенд " + std::to_string(static_cast<int>(n[i])) + " об/мин: ток от источника, А", e.current, I[i], 0.10);
            if (i < 21 && !e.ok) allOk = false;
        }
        T::truth("точки до 90 % газа достижимы (ok)", allOk);
        // Калибровка maxDuty: предел оборотов при моменте полного газа
        const ElectricPoint full = electricPoint(m, src, rpm2rad(7220), 3.68, 1, o);
        T::rel("предел оборотов на полном газе (калибровка), об/мин", full.omegaMaxUnderLoad * 30 / kPi, 7220, 0.02);
        // Проверка вне калибровки: тот же предел, предсказанный из точки 32 % газа по закону винта Q ∝ ω²
        const ElectricPoint low = electricPoint(m, src, rpm2rad(2931), 0.56, 1, o);
        T::rel("предел оборотов из точки 32 % газа, об/мин", low.omegaMaxUnderLoad * 30 / kPi, 7220, 0.05);
    }
    return T::finish("test_electric");
}
