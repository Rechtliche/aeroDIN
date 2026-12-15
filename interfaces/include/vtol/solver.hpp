// vtol/solver.hpp — интерфейс решателя и реестр. Контракт v0.1.
// Физика (physics) реализует ISolver; ядро (core) хранит реестр и гоняет RunCase;
// GUI видит только IEngine (engine.hpp).
#pragma once
#include <atomic>
#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "vtol/condition.hpp"
#include "vtol/geometry.hpp"
#include "vtol/results.hpp"

namespace vtol {

// Что решатель умеет — GUI показывает только подходящие решатели и поля.
enum Capability : unsigned {
    CapAirfoil2D     = 1u << 0,   // поляры профиля
    CapSurface3D     = 1u << 1,   // крыло/оперение
    CapRotor         = 1u << 2,   // винты
    CapBody          = 1u << 3,   // фюзеляж/гондолы
    CapInteraction   = 1u << 4,   // винт–крыло, винт–конструкция
    CapViscous       = 1u << 5,
    CapUnsteady      = 1u << 6,
    CapGroundEffect  = 1u << 7,
    CapFieldOutput   = 1u << 8,   // заполняет PointResult::fields
    CapDerivatives   = 1u << 9,
    CapTrim          = 1u << 10,
    CapLoads         = 1u << 11,
};

struct SolverInfo {
    std::string id;            // уникальный, латиница: "panel2d", "vlm", "bemt"
    std::string displayName;   // для GUI, по-русски
    std::string method;        // "Хесс–Смит + интегральный ПС, e^N"
    unsigned capabilities = 0;
    std::string version;
    // Описание параметров для формы в GUI: ключ, подпись, значение по умолчанию, подсказка.
    struct Option { std::string key, label, defaultValue, hint; };
    std::vector<Option> options;
};

// Обратная связь во время счёта. Решатель обязан периодически проверять cancelled.
struct ProgressSink {
    std::function<void(double fraction, const std::string& stage)> progress;  // 0..1
    std::function<void(const Message&)> log;
    const std::atomic<bool>* cancelled = nullptr;
    bool isCancelled() const { return cancelled && cancelled->load(); }
    void report(double f, const std::string& s) const { if (progress) progress(f, s); }
};

class ISolver {
public:
    virtual ~ISolver() = default;
    virtual const SolverInfo& info() const = 0;
    // Одна рабочая точка. Не должен бросать исключения наружу: ошибки — через status/messages.
    // Должен быть потокобезопасным для разных точек (core может считать sweep параллельно),
    // либо выставить threadSafe() = false.
    virtual PointResult solvePoint(const Aircraft& ac, const FlightCondition& fc,
                                   const std::map<std::string, std::string>& options,
                                   const ProgressSink& sink) = 0;
    virtual bool threadSafe() const { return true; }
};

// Отдельный интерфейс для поляр профиля: вызывается и пользователем, и другими решателями
// (LLT/VLM/BEMT берут вязкие поляры сечений через него).
class IAirfoilAnalyzer {
public:
    virtual ~IAirfoilAnalyzer() = default;
    virtual Polar polar(const Airfoil& af, double Re, double Mach,
                        double alphaFromDeg, double alphaToDeg, double stepDeg,
                        double nCrit, const ProgressSink& sink) = 0;
};

using SolverFactory = std::function<std::unique_ptr<ISolver>()>;

class SolverRegistry {
public:
    virtual ~SolverRegistry() = default;
    virtual void add(const SolverInfo& info, SolverFactory factory) = 0;
    virtual void setAirfoilAnalyzer(std::shared_ptr<IAirfoilAnalyzer> a) = 0;
    virtual std::shared_ptr<IAirfoilAnalyzer> airfoilAnalyzer() const = 0;
    virtual std::vector<SolverInfo> list() const = 0;
    virtual std::unique_ptr<ISolver> create(const std::string& id) const = 0;
};

}  // namespace vtol

// Точки входа модулей (реализуют соответствующие треды):
namespace vtol::physics {
// Регистрирует все решатели физики и анализатор профилей.
void registerSolvers(SolverRegistry& registry);
}
