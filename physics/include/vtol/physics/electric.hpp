// vtol/physics/electric.hpp — привод винта: бесколлекторный мотор, регулятор (ESC) и батарея.
//
// Вместо постоянного КПД привода считается рабочая точка цепи «батарея → регулятор → мотор → вал».
//
// Мотор — модель постоянного тока (эквивалент BLDC по средним величинам):
//   Kv_рад = Kv·2π/60 [рад/с/В], Kt = 1/Kv_рад [Н·м/А];
//   I_м = Q/Kt + I0 = Q·Kv_рад + I0;   U_м = ω/Kv_рад + I_м·R0;   P_м = U_м·I_м;   η_м = Q·ω / P_м.
//   При R0 = 0 и I0 = 0 η_м = 1 ровно.
// Регулятор: P_вх = P_м / η_esc (опция escEfficiency) или P_вх = P_м + I_м²·R_esc + P_пост (escEfficiency ≤ 0).
// Батарея: ЭДС U_oc(SOC) кусочно-линейно через (0, minVoltage), (0,5, nominalVoltage), (1, maxVoltage)
//   (допущение: средняя кривая Li-ion/LiPo; если какой-то из напряжений не задан, берётся соседний);
//   просадка под общим током: U_б = U_oc − I_общ·R_вн, I_общ = N·P_вх/U_б + I_доп  — решается точно
//   (квадратное уравнение). Нет решения = батарея не отдаёт такую мощность.
// Предел оборотов под нагрузкой: U_м(ω) ≤ maxDuty·U_б(ω) при моменте Q(ω) = Q·(ω/ω₀)² (закон винта при
//   неизменном обдуве). maxDuty — эффективная доля напряжения батареи на моторе на полном газе.
//   По умолчанию 0,83 — калибровка по стенду Hobbywing V6215 210KV + MV 22.1×7.4 при 46 В (полный газ
//   7220 об/мин, 3,68 Н·м); без неё модель с паспортными R0/I0 завышает максимум оборотов на 18 %,
//   то есть запас тяги примерно на 40 %.
#pragma once
#include <string>

#include "vtol/geometry.hpp"

namespace vtol::physics {

struct ElectricOptions {
    double escEfficiency = 0.95;  // КПД регулятора; ≤ 0 — модель потерь на ключах ниже (допущение 0,95: типичный ESC)
    double escResistance = 0;     // Ом, эквивалентное сопротивление ключей (если escEfficiency ≤ 0)
    double escFixedLossW = 0;     // Вт, постоянные потери регулятора (если escEfficiency ≤ 0)
    double soc = 1.0;             // степень заряда 0…1
    double maxDuty = 0.83;        // доля U_б, доступная мотору на полном газе (калибровка, см. выше)
    double batteryMaxCurrent = 0; // А, предельный ток батареи; 0 — не проверять
    double extraCurrent = 0;      // А, прочие потребители на той же батарее (авионика)
};

struct ElectricPoint {
    double current = 0;            // А, ток одного мотора на стороне батареи (как измеряет стенд)
    double currentMotor = 0;       // А, ток мотора (фазный эквивалент постоянного тока)
    double currentBatteryTotal = 0;// А, общий ток батареи: все моторы + extraCurrent
    double voltageBattery = 0;     // В, напряжение батареи под нагрузкой
    double voltageMotor = 0;       // В, эквивалентное напряжение на моторе
    double powerElectric = 0;      // Вт, потребляемая от батареи мощность одного мотора с регулятором
    double efficiencyMotor = 0;    // Q·ω / P_м
    double efficiencyEsc = 0;      // P_м / P_вх
    double omegaMaxUnderLoad = 0;  // рад/с, предел оборотов при законе винта Q ∝ ω²
    bool ok = false;               // false — точка недостижима или превышен предел (причина в note)
    std::string note;              // причины и допущения, по-русски
};

// Напряжение ЭДС батареи при степени заряда soc (0…1).
double batteryOpenCircuitVoltage(const Battery& b, double soc);

// Рабочая точка одного мотора. omega — рад/с, shaftTorque — Н·м на валу (≥ 0),
// motorsOnBattery — сколько одинаково нагруженных моторов питается от этой батареи (≥ 1).
ElectricPoint electricPoint(const Motor& m, const Battery& b, double omega, double shaftTorque, int motorsOnBattery,
                            const ElectricOptions& o);

}  // namespace vtol::physics
