// Внутренние части движка, открытые для тестов и CLI: реестр решателей, развёртка серий,
// экспорт. GUI пользуется только vtol::IEngine (vtol/engine.hpp).
#pragma once
#include <map>
#include <memory>
#include <mutex>
#include <string>
#include <vector>

#include "vtol/engine.hpp"

namespace vtol::core {

class Registry final : public SolverRegistry {
public:
    void add(const SolverInfo& info, SolverFactory factory) override;
    void setAirfoilAnalyzer(std::shared_ptr<IAirfoilAnalyzer> a) override;
    std::shared_ptr<IAirfoilAnalyzer> airfoilAnalyzer() const override;
    std::vector<SolverInfo> list() const override;  // в порядке регистрации
    std::unique_ptr<ISolver> create(const std::string& id) const override;
    bool has(const std::string& id) const;

private:
    mutable std::mutex m_;
    std::vector<std::pair<SolverInfo, SolverFactory>> items_;
    std::shared_ptr<IAirfoilAnalyzer> analyzer_;
};

// Рабочая точка серии. aircraft = nullptr — аппарат кейса без изменений; иначе — копия
// с подставленным параметром (серия geometry).
struct SweepPoint {
    FlightCondition condition;
    std::shared_ptr<const Aircraft> aircraft;
};
// Развернуть серии RunCase в список рабочих точек (внешний цикл — sweeps[0]).
// Значения серии: from, from+step, ... до to включительно (с допуском 1e-9·step).
// Tilt/Rpm с пустым target применяются ко всем роторам; altitude пересчитывает atm по ISA;
// geometry: target — путь в Aircraft через "/" (элемент массива — по id/name или индексу),
// например "surfaces/vtail/sections/1/chord"; значение в СИ. label дополняется значениями.
std::vector<SweepPoint> expandSweeps(const RunCase& rc, const Aircraft& ac);
// Подставить число по пути (см. выше) в копию аппарата. Бросает с понятным текстом.
Aircraft setAircraftParameter(const Aircraft& ac, const std::string& path, double value);

// Пороги проверок конструкции (designChecks из проекта; значения по умолчанию — CONTRACT.md).
struct DesignChecks {
    double staticMarginMin = 0.05;
    double stallMarginFrac = 0.8;     // CL > frac·CLmax
    double hoverThrustMarginMin = 1.3;
};
// Сводка замечаний: findings всех кейсов + проверки ядра по производным (запас, Cnβ),
// без повторов (code+where), по убыванию severity.
std::vector<DesignFinding> reviewFindings(const Aircraft& ac, const std::vector<CaseResult>& results,
                                          const DesignChecks& checks = {});
void writeFindingsCsv(const std::vector<DesignFinding>& f, const std::string& path);
size_t sweepCount(const Sweep& s);  // бросает при step == 0 или неверном знаке

// Столбцы CSV (заголовок с единицами) и строки — для exportCsv и тестов.
std::vector<std::string> csvHeader(const CaseResult& r);
std::vector<std::vector<std::string>> csvRows(const CaseResult& r);

// Массы без physics (запасной вариант): точечные массы, поворот attachedTo = id ротора по tiltDeg.
MassProperties simpleMassProperties(const Aircraft& ac, const FlightCondition& fc);

std::unique_ptr<IEngine> createEngine(std::shared_ptr<Registry> registry);

}  // namespace vtol::core
