// vtol/engine.hpp — фасад ядра для GUI и CLI. Контракт v0.1. Реализует core.
// GUI вызывает только этот интерфейс; он не знает о конкретных решателях.
#pragma once
#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "vtol/mass.hpp"
#include "vtol/solver.hpp"

namespace vtol {

struct Project {
    std::string path;              // *.vtol.json
    Aircraft aircraft;
    std::vector<RunCase> cases;
    std::vector<CaseResult> results;  // последние результаты по caseId
};

using JobId = int;

struct JobEvents {
    std::function<void(JobId, double fraction, const std::string& stage)> onProgress;
    std::function<void(JobId, const Message&)> onLog;
    std::function<void(JobId, const PointResult&)> onPoint;     // по мере готовности точек
    std::function<void(JobId, const CaseResult&)> onFinished;   // вызывается всегда, и при отмене
};

class IEngine {
public:
    virtual ~IEngine() = default;

    // Проект (формат — docs/data-format.md).
    virtual Project loadProject(const std::string& path) = 0;      // бросает std::runtime_error с понятным текстом
    virtual void saveProject(const Project& p, const std::string& path) = 0;
    virtual Aircraft importGeometry(const std::string& path) = 0;  // .avl, .stl (меш тела), .json
    virtual std::vector<std::string> validate(const Aircraft& ac) const = 0;  // пусто = ок

    // Решатели.
    virtual std::vector<SolverInfo> solvers() const = 0;
    virtual MassProperties massProperties(const Aircraft& ac, const FlightCondition& fc) const = 0;

    // Асинхронный запуск. События приходят из рабочего потока — GUI сам перекладывает в UI-поток.
    virtual JobId run(const Aircraft& ac, const RunCase& rc, JobEvents events) = 0;
    virtual void cancel(JobId id) = 0;
    virtual CaseResult runBlocking(const Aircraft& ac, const RunCase& rc) = 0;  // для CLI и тестов

    // Экспорт.
    virtual void exportCsv(const CaseResult& r, const std::string& path) const = 0;
    virtual void exportVtk(const PointResult& r, const std::string& dir) const = 0;     // .vtu/.vtp для ParaView
    virtual void exportAvl(const Aircraft& ac, const std::string& path) const = 0;      // для сверки с AVL

    // v0.3: обзор конструкции по всем посчитанным кейсам (устойчивость, запасы, висение, OEI).
    // Реализация по умолчанию пуста, чтобы v0.2-реализации собирались без изменений.
    virtual std::vector<DesignFinding> reviewDesign(const Aircraft& ac,
                                                    const std::vector<CaseResult>& results) const {
        (void)ac;
        (void)results;
        return {};
    }
};

namespace core {
// Создаёт движок и регистрирует решатели физики (vtol::physics::registerSolvers).
std::unique_ptr<IEngine> createEngine();
}  // namespace core

}  // namespace vtol
