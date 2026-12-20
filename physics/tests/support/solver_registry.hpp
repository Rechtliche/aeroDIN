// Только для тестов physics: реестр решателей, запуск решателя по id, тестовые схемы (квадрокоптер X).
#pragma once
#include <cmath>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "vtol/geometry.hpp"
#include "vtol/solver.hpp"

namespace vtol::test {

class TestRegistry final : public SolverRegistry {
public:
    void add(const SolverInfo& info, SolverFactory f) override { items_[info.id] = {info, std::move(f)}; }
    void setAirfoilAnalyzer(std::shared_ptr<IAirfoilAnalyzer> a) override { af_ = std::move(a); }
    std::shared_ptr<IAirfoilAnalyzer> airfoilAnalyzer() const override { return af_; }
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
    std::shared_ptr<IAirfoilAnalyzer> af_;
};

inline TestRegistry& registry() {
    static TestRegistry r;
    static bool init = false;
    if (!init) {
        physics::registerSolvers(r);
        init = true;
    }
    return r;
}

inline PointResult run(const std::string& id, const Aircraft& ac, const FlightCondition& fc,
                       const std::map<std::string, std::string>& o) {
    auto s = registry().create(id);
    if (!s) throw std::runtime_error("нет решателя " + id);
    ProgressSink sink;
    return s->solvePoint(ac, fc, o, sink);
}

inline bool hasFinding(const PointResult& pr, const std::string& code, DesignFinding::Severity* sev = nullptr) {
    for (const auto& f : pr.findings)
        if (f.code == code) {
            if (sev) *sev = f.severity;
            return true;
        }
    return false;
}

inline double scalar(const PointResult& pr, const std::string& k) {
    auto it = pr.scalars.find(k);
    return it == pr.scalars.end() ? std::nan("") : it->second;
}

inline MassItem pointMass(const std::string& name, double m, const Vec3& p) {
    MassItem mi;
    mi.name = name;
    mi.mass = m;
    mi.position = p;
    mi.group = "structure";
    return mi;
}

// Квадрокоптер X 1,5 кг, винты 10×4.5 (как в test_solvers): ось тяги вверх, наклона нет.
// Вид сверху: передний правый и задний левый CW, остальные CCW.
inline Aircraft quadX(double massKg = 1.5, double kv = 920) {
    Aircraft ac;
    ac.name = "квадрокоптер X (тест)";
    ac.configuration = "quad-x";
    const double arm = 0.25 / std::sqrt(2.0);
    struct P { const char* id; double x, y; int spin; };
    const P ps[4] = {{"fr", -arm, arm, 1}, {"fl", -arm, -arm, -1}, {"rl", arm, -arm, 1}, {"rr", arm, arm, -1}};
    for (const auto& p : ps) {
        Rotor r;
        r.id = p.id;
        r.role = RotorRole::Lift;
        r.hub = {p.x, p.y, 0.03};
        r.thrustAxisCruise = {0, 0, 1};
        r.tiltPivot = r.hub;
        r.tiltMinDeg = r.tiltMaxDeg = 0;
        r.diameter = 0.254;
        r.pitchInch = 4.5;
        r.spin = p.spin;
        r.motorId = "m";
        ac.rotors.push_back(r);
    }
    Motor m;
    m.id = "m";
    m.kv = kv;
    ac.motors.push_back(m);
    Battery b;
    b.id = "4s";
    b.nominalVoltage = 14.8;
    b.maxVoltage = 16.8;
    ac.batteries.push_back(b);
    ac.masses.push_back(pointMass("всё", massKg, {0, 0, 0}));
    ac.refPoint = {0, 0, 0};
    return ac;
}

}  // namespace vtol::test
