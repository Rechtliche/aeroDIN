// vtol/physics/uncertainty.hpp — чувствительность и неопределённость расчёта.
//
// Решатель "uncertainty" (registerUncertainty): для выбранного базового решателя (vlm, coupled, trim)
// считает центральными разностями производные величин проекта (фокус, запас, CLα, Cnβ, Clβ, мощность
// висения и крейсера, запас тяги висения) по входам — параметрам проекта (пути как в Sweep::Geometry),
// массе, x ЦТ, добавочному сопротивлению — и по погрешностям методов physics (cl max, Cd за 10°,
// подъёмная сила тел, CT лопасти, Clβ). Затем переносит разброс входов на величины: линейно (по
// производным) или методом Монте-Карло (каждый образец — полный расчёт).
//
// Общая часть (propagate) не знает об аппарате: модель — любая функция входов. Так её можно проверить
// на функциях с известным ответом.
#pragma once
#include <array>
#include <functional>
#include <limits>
#include <map>
#include <string>
#include <vector>

#include "vtol/geometry.hpp"
#include "vtol/solver.hpp"

namespace vtol::physics {

// Случайный вход. Normal: mean, sd. Uniform: [lo, hi]. Модель для производных вызывается в nominal
// (у погрешностей методов nominal = 1 — «как считает physics», а среднее распределения может быть
// другим: например, Cd за 10° занижен, множитель 1.25…2).
struct UncertainInput {
    enum class Dist { Normal, Uniform };
    std::string name;
    Dist dist = Dist::Normal;
    double nominal = 0;
    double mean = 0, sd = 0;   // Normal
    double lo = 0, hi = 0;     // Uniform
    double step = 0;           // полушаг центральной разности; 0 — 0.5·σ (σ = 0: 1e-3·|nominal| или 1e-6)
    double distMean() const { return dist == Dist::Normal ? mean : 0.5 * (lo + hi); }
    double distSd() const;
    double halfStep() const;
};

using UncertaintyOutputs = std::map<std::string, double>;  // величина → значение (NaN — не посчиталась)
using UncertaintyModel = std::function<UncertaintyOutputs(const std::vector<double>& x)>;

struct PropagationOptions {
    std::string method = "linear";  // "linear" — по производным; "mc" — Монте-Карло полным расчётом
    int samples = 200;              // Монте-Карло
    unsigned seed = 1;
    int threads = 0;                // 0 — по числу ядер (не больше 8)
    bool derivatives = true;        // центральные разности (для "linear" обязательны)
    // Шум расчёта по величинам (σ, абсолютный, например невязка балансировки, Вт). Для такой величины шаг по входу
    // увеличивается, пока |Q(x+h) − Q(x−h)| ≥ minDeltaOverNoise·шум (погрешность производной 95 % 2√2·шум/|ΔQ|:
    // 4,7 % при 60), но не больше maxStepSd·σ входа; линейность проверяется сравнением с половинным шагом.
    // Вход, вклад которого в σ величины даже с поправкой на шум < 10 % наибольшего, шаг не увеличивает.
    std::map<std::string, double> noise;
    double minDeltaOverNoise = 60;
    double maxStepSd = 2;
    std::function<bool()> cancelled;
    std::function<void(double)> progress;
};

struct QuantityStats {
    double nominal = std::numeric_limits<double>::quiet_NaN();
    double mean = std::numeric_limits<double>::quiet_NaN(), sd = std::numeric_limits<double>::quiet_NaN();
    double p05 = std::numeric_limits<double>::quiet_NaN(), p95 = std::numeric_limits<double>::quiet_NaN();
    int samples = 0;                 // Монте-Карло: число образцов, где величина посчиталась
    std::vector<double> dQdx;        // по входам, NaN — разность не посчиталась
    std::vector<double> varShare;    // доля дисперсии от входа (линейно), 0…1
    std::vector<double> deltaQ;      // Q(x+h) − Q(x−h) по входам: сравнивать с шумом расчёта
    std::vector<double> halfStep;    // использованный полушаг по входам (увеличен для шумных величин)
    std::vector<double> dQdxRelErr;  // относительная погрешность производной от шума (95 %): 2√2·шум/|ΔQ|; NaN — шум не задан
};

struct PropagationResult {
    std::map<std::string, QuantityStats> q;
    int evaluations = 0, failedEvaluations = 0;
    std::vector<std::string> notes;
};

// Перенос разброса. Нормальное распределение и равномерное — свои генераторы поверх std::mt19937
// (std::normal_distribution у компиляторов разный), поэтому выборка одинакова на Windows и Linux.
PropagationResult propagate(const UncertaintyModel& model, const std::vector<UncertainInput>& inputs,
                            const PropagationOptions& opt);

// Числовой параметр проекта по пути "surfaces/vtail/sections/0/chord". Элемент списка — по id (name у
// масс и рулей) или индексу; "*" — все элементы (setAircraftValue прибавляет ко всем одно приращение);
// вектор — индексом 0/1/2 или x/y/z. Бросает std::runtime_error, если пути нет.
double aircraftValue(const Aircraft& ac, const std::string& path);
void setAircraftValue(Aircraft& ac, const std::string& path, double value);

// Поляры профиля с погрешностью метода: cl выше 0.5·cl max растягивается так, что cl max ×kClMax
// (отрицательная сторона так же к cl min), Cd при |α| ≥ 10° ×cdFactor (плавно с 8°). rows: alpha, cl, cd, cm.
void scalePolarRows(std::vector<std::array<double, 4>>& rows, double kClMax, double cdFactor);

void registerUncertainty(SolverRegistry& registry);

}  // namespace vtol::physics
