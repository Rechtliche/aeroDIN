// vtol_cli: vtol_cli <проект.vtol.json> [--case id] [--out dir] [--list]
#include <cstdio>
#include <exception>
#include <filesystem>
#include <string>

#include "vtol/engine.hpp"

int main(int argc, char** argv) {
    if (argc < 2) {
        std::fprintf(stderr, "usage: vtol_cli project.vtol.json [--case id] [--out dir] [--list]\n");
        return 2;
    }
    std::string path = argv[1], caseId, out = "out";
    bool list = false;
    for (int i = 2; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--case" && i + 1 < argc) caseId = argv[++i];
        else if (a == "--out" && i + 1 < argc) out = argv[++i];
        else if (a == "--list") list = true;
    }
    try {
        auto engine = vtol::core::createEngine();
        if (list) {
            for (const auto& s : engine->solvers())
                std::printf("%-10s %s — %s\n", s.id.c_str(), s.displayName.c_str(), s.method.c_str());
            return 0;
        }
        vtol::Project p = engine->loadProject(path);
        for (const auto& err : engine->validate(p.aircraft)) std::fprintf(stderr, "warning: %s\n", err.c_str());
        auto mp = engine->massProperties(p.aircraft, {});
        std::printf("%s rev %s: m=%.2f kg, cg x=%.1f mm (%.1f%% MAC)\n", p.aircraft.name.c_str(),
                    p.aircraft.revision.c_str(), mp.mass, mp.cg.x * 1000, mp.cgPercentMac);
        std::filesystem::create_directories(out);
        int failed = 0;
        for (const auto& rc : p.cases) {
            if (!caseId.empty() && rc.id != caseId) continue;
            vtol::CaseResult r = engine->runBlocking(p.aircraft, rc);
            std::printf("case %s [%s]: %zu points, %.2f s, status %d\n", rc.id.c_str(), r.solverId.c_str(),
                        r.points.size(), r.wallTimeSec, static_cast<int>(r.status));
            for (const auto& m : r.messages) std::printf("  %s\n", m.text.c_str());
            engine->exportCsv(r, (std::filesystem::path(out) / (rc.id + ".csv")).string());
            if (r.status != vtol::Status::Ok) ++failed;
        }
        return failed ? 1 : 0;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "error: %s\n", e.what());
        return 1;
    }
}
