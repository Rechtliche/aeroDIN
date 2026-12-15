// Проверяет, что контракт компилируется и что фиктивный решатель встаёт в реестр.
#include <string>
#include <cstdio>
#include <cstdlib>

// Проверка, которая работает и в Release (assert там отключён).
#define CHECK(cond) do { if (!(cond)) { std::fprintf(stderr, "FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond); std::exit(1); } } while (0)
#include <map>

#include "vtol/engine.hpp"

namespace {
class DummySolver final : public vtol::ISolver {
public:
    const vtol::SolverInfo& info() const override { return info_; }
    vtol::PointResult solvePoint(const vtol::Aircraft& ac, const vtol::FlightCondition& fc,
                                 const std::map<std::string, std::string>&,
                                 const vtol::ProgressSink& sink) override {
        vtol::PointResult r;
        r.condition = fc;
        const double q = 0.5 * fc.atm.rho * fc.airspeed * fc.airspeed;
        r.coeffs.CL = 2 * vtol::kPi * vtol::deg2rad(fc.alphaDeg);  // тонкая пластина
        r.total.force = {0, 0, r.coeffs.CL * q * ac.refArea};
        r.total.ref = ac.refPoint;
        sink.report(1.0, "done");
        return r;
    }
private:
    vtol::SolverInfo info_{"dummy", "Тест", "2πα", vtol::CapSurface3D, "0", {}};
};

class Registry final : public vtol::SolverRegistry {
public:
    void add(const vtol::SolverInfo& i, vtol::SolverFactory f) override { m_[i.id] = {i, std::move(f)}; }
    void setAirfoilAnalyzer(std::shared_ptr<vtol::IAirfoilAnalyzer> a) override { af_ = std::move(a); }
    std::shared_ptr<vtol::IAirfoilAnalyzer> airfoilAnalyzer() const override { return af_; }
    std::vector<vtol::SolverInfo> list() const override {
        std::vector<vtol::SolverInfo> v; for (auto& [k, e] : m_) v.push_back(e.first); return v;
    }
    std::unique_ptr<vtol::ISolver> create(const std::string& id) const override {
        auto it = m_.find(id); return it == m_.end() ? nullptr : it->second.second();
    }
private:
    std::map<std::string, std::pair<vtol::SolverInfo, vtol::SolverFactory>> m_;
    std::shared_ptr<vtol::IAirfoilAnalyzer> af_;
};
}  // namespace

int main() {
    Registry reg;
    reg.add({"dummy", "Тест", "2πα", vtol::CapSurface3D, "0", {}},
            [] { return std::make_unique<DummySolver>(); });
    auto s = reg.create("dummy");
    CHECK(s);
    vtol::Aircraft ac; ac.refArea = 0.95; ac.refPoint = {0.7945, 0, 0.132};
    vtol::FlightCondition fc; fc.airspeed = 20; fc.alphaDeg = 4;
    vtol::PointResult r = s->solvePoint(ac, fc, {}, {});
    CHECK(r.status == vtol::Status::Ok && r.coeffs.CL > 0.4 && r.coeffs.CL < 0.5);
    vtol::Wrench w = vtol::moveTo(r.total, {0, 0, 0});
    CHECK(w.moment.norm() > 0);
    // v0.3: контракт описывает любую схему, не только tilt-tri.
    vtol::Aircraft plane; plane.configuration = "conventional";
    vtol::LiftingSurface wing; wing.id = "wing"; wing.role = vtol::SurfaceRole::Wing;
    vtol::LiftingSurface ht; ht.id = "htail"; ht.role = vtol::SurfaceRole::HorizontalTail;
    vtol::LiftingSurface vt; vt.id = "fin"; vt.role = vtol::SurfaceRole::VerticalTail;
    plane.surfaces = {wing, ht, vt};
    vtol::Rotor prop; prop.id = "nose"; prop.role = vtol::RotorRole::Cruise;
    plane.rotors = {prop};
    CHECK(plane.surfaces.size() == 3 && !plane.surfaces[0].tilt);
    vtol::Aircraft quad; quad.configuration = "quad+pusher, tilt-wing";
    for (int i = 0; i < 4; ++i) {
        vtol::Rotor lr; lr.id = "lift_" + std::to_string(i); lr.role = vtol::RotorRole::Lift;
        lr.ducted = (i % 2 == 0); quad.rotors.push_back(lr);
    }
    vtol::LiftingSurface tw; tw.id = "wing"; tw.role = vtol::SurfaceRole::Wing;
    tw.tilt = vtol::TiltJoint{}; tw.tilt->controlName = "wing_tilt"; tw.tilt->maxDeg = 90;
    quad.surfaces = {tw};
    CHECK(quad.rotors.size() == 4 && quad.surfaces[0].tilt && quad.surfaces[0].tilt->maxDeg == 90);
    vtol::CaseResult cr;
    cr.findings.push_back({vtol::DesignFinding::Severity::Warning, "spiral_unstable", "stability",
                           "Спиральная мода неустойчива", "aircraft", 0.099, 0.0, "1/s", ""});
    CHECK(cr.findings.size() == 1 && cr.findings[0].value > cr.findings[0].threshold);
    std::printf("contract v%d.%d ok, CL=%.3f\n", vtol::kContractVersionMajor,
                vtol::kContractVersionMinor, r.coeffs.CL);
    return 0;
}
