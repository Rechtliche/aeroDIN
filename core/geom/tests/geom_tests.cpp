// Юнит-тесты vtol::geom. Без внешних библиотек: свой мини-фреймворк, код выхода = число провалов.
// Тесты с файлами аппарата (STL) пропускаются, если файлов нет.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "vtol/geom/airfoil.hpp"
#include "vtol/geom/gmsh_io.hpp"
#include "vtol/geom/lattice.hpp"
#include "vtol/geom/polar_io.hpp"
#include "vtol/geom/rotor.hpp"
#include "vtol/geom/spline.hpp"
#include "vtol/geom/stl.hpp"
#include "vtol/geom/vtk_io.hpp"

using namespace vtol;
using namespace vtol::geom;
namespace fs = std::filesystem;

static int g_fail = 0, g_checks = 0;
#define CHECK(c)                                                                 \
    do {                                                                         \
        ++g_checks;                                                              \
        if (!(c)) { ++g_fail; std::printf("  FAIL %s:%d: %s\n", __FILE__, __LINE__, #c); } \
    } while (0)
#define CHECK_NEAR(a, b, tol)                                                                       \
    do {                                                                                            \
        ++g_checks;                                                                                 \
        double _a = (a), _b = (b);                                                                  \
        if (!(std::fabs(_a - _b) <= (tol))) {                                                       \
            ++g_fail;                                                                               \
            std::printf("  FAIL %s:%d: %s = %.6g, ожидалось %.6g ± %.2g\n", __FILE__, __LINE__, #a, _a, _b, double(tol)); \
        }                                                                                           \
    } while (0)

static std::vector<std::pair<const char*, std::function<void()>>>& tests() {
    static std::vector<std::pair<const char*, std::function<void()>>> t;
    return t;
}
struct Reg { Reg(const char* n, std::function<void()> f) { tests().push_back({n, std::move(f)}); } };
#define TEST(name) static void name(); static Reg reg_##name(#name, name); static void name()

static fs::path tmpDir() {
    fs::path p = fs::temp_directory_path() / "vtol_geom_tests";
    fs::create_directories(p);
    return p;
}

// Аппарат по проекту ред. 7.4 (крыло и V-оперение), без чтения JSON — geom не зависит от core.
static Aircraft tiltTri() {
    Aircraft ac;
    ac.refArea = 0.95; ac.refChord = 0.322; ac.refSpan = 3.0; ac.refPoint = {0.7945, 0, 0.132};
    LiftingSurface w;
    w.id = "wing";
    w.sections = {{{0.7, 0, 0.1665}, 0.384, 2.0, {"NACA 4412", {}, {}}}, {{0.7335, 1.5, 0.1665}, 0.25, 2.0, {"NACA 4412", {}, {}}}};
    w.controls = {{"aileron", 0.75, 0.5333, 0.9667, -25, 25, 0, 1}};
    LiftingSurface v;
    v.id = "vtail";
    v.sections = {{{1.25, 0, 0.16}, 0.275, -2.0, {"NACA 0010", {}, {}}}, {{1.28, 0.48, 0.612}, 0.275, -2.0, {"NACA 0010", {}, {}}}};
    v.controls = {{"ruddervator", 0.71, 0, 1, -20, 20, 1, 1}};
    ac.surfaces = {w, v};
    Rotor rr;
    rr.id = "rear"; rr.hub = {1.774, 0, 0.16}; rr.tiltPivot = {1.7, 0, 0.16}; rr.diameter = 0.5613; rr.pitchInch = 7.4;
    Rotor fr;
    fr.id = "front_r"; fr.hub = {0.228, 0.75, 0.172}; fr.tiltPivot = {0.35, 0.75, 0.172}; fr.diameter = 0.5613; fr.pitchInch = 7.4;
    ac.rotors = {fr, rr};
    return ac;
}

TEST(naca_thickness_camber) {
    auto a = AirfoilShape::naca4("0012").properties();
    CHECK_NEAR(a.maxThickness, 0.12, 0.002);
    CHECK_NEAR(a.xMaxThickness, 0.30, 0.02);
    CHECK_NEAR(a.maxCamber, 0.0, 1e-9);
    auto b = AirfoilShape::naca4("4412").properties();
    CHECK_NEAR(b.maxCamber, 0.04, 0.0005);
    CHECK_NEAR(b.xMaxCamber, 0.40, 0.01);
    CHECK_NEAR(b.maxThickness, 0.12, 0.003);
    CHECK_NEAR(b.teThickness, 0.0, 1e-9);  // замкнутая кромка
    // Площадь сечения NACA 00xx ≈ 0.685·t
    CHECK_NEAR(a.area, 0.685 * 0.12, 0.002);
    auto c = AirfoilShape::naca5("23012").properties();
    CHECK_NEAR(c.maxThickness, 0.12, 0.003);
    CHECK_NEAR(c.xMaxCamber, 0.15, 0.03);
    CHECK_NEAR(c.maxCamber, 0.0184, 0.0015);
    CHECK(AirfoilShape::fromNacaDesignation("naca 4412").name() == "NACA 4412");
}

TEST(airfoil_dat_selig_lednicer) {
    auto a = AirfoilShape::naca4("4412", 60);
    fs::path p = tmpDir() / "n4412.dat";
    a.saveDat(p.string());
    auto b = AirfoilShape::loadDat(p.string());
    CHECK(b.points().size() == a.points().size());
    CHECK(b.name() == "NACA 4412");
    CHECK_NEAR(b.properties().maxThickness, a.properties().maxThickness, 1e-5);
    // Lednicer: верх и низ от носка
    std::string led = "TEST LEDNICER\n4. 4.\n\n0 0\n0.3 0.06\n0.7 0.04\n1 0\n\n0 0\n0.3 -0.05\n0.7 -0.02\n1 0\n";
    auto c = AirfoilShape::parseDat(led);
    CHECK(c.points().size() == 7);
    CHECK_NEAR(c.points().front().x, 1.0, 1e-12);
    CHECK_NEAR(c.points()[1].y, 0.04, 1e-12);   // сначала верх
    CHECK_NEAR(c.yLower(0.3), -0.05, 1e-12);
}

TEST(airfoil_repanel_normalize_flap) {
    auto a = AirfoilShape::naca4("4412", 40);
    auto r = a.repanel(200);
    CHECK(r.panelCount() == 200);
    CHECK_NEAR(r.properties().maxThickness, a.properties().maxThickness, 0.002);
    CHECK_NEAR(r.points()[r.leadingEdgeIndex()].x, 0.0, 5e-4);
    auto n = r.normalized();
    CHECK_NEAR(n.points()[n.leadingEdgeIndex()].x, 0.0, 1e-12);
    CHECK_NEAR(0.5 * (n.points().front().x + n.points().back().x), 1.0, 1e-9);
    auto f = AirfoilShape::naca4("0012").withFlap(0.75, 10);
    CHECK(f.points().front().y < -0.03);  // задняя кромка опустилась на ≈ 0.25·sin10° = 0.043
    auto ct = a.toContract();
    CHECK(AirfoilShape::fromContract(ct).points().size() == a.points().size());
}

TEST(spline) {
    std::vector<double> x, y;
    for (int i = 0; i <= 20; ++i) { x.push_back(i * 0.1); y.push_back(std::sin(i * 0.1)); }
    CubicSpline s(x, y);
    CHECK_NEAR(s(0.55), std::sin(0.55), 1e-5);
    CHECK_NEAR(s.derivative(1.0), std::cos(1.0), 1e-4);
    CHECK_NEAR(interpLinear({0, 1}, {0, 10}, 0.25), 2.5, 1e-12);
}

TEST(lattice_wing_vtail) {
    Aircraft ac = tiltTri();
    LatticeOptions o;
    o.nChord = 8; o.nSpan = 24;
    VortexLattice wing = buildLattice(ac.surfaces[0], o, 0);
    // Площадь панелей 2 · 1.5 · (0.384 + 0.25)/2 = 0.951 (истинная, не проекция)
    CHECK_NEAR(wing.referenceArea(), 0.951, 1e-6);
    CHECK(wing.panels.size() == size_t(2 * 24 * 8));
    int ail = 0;
    for (const auto& p : wing.panels) {
        CHECK(p.normal.z > 0.99);                         // нормаль вверх
        CHECK((p.vortexB - p.vortexA).y > 0);             // A->B вдоль +y на обеих половинах
        if (p.control_surface == 0) ++ail;
    }
    CHECK(ail > 0);
    // Элерон на 75% хорды: узел решётки точно на шарнире
    bool hingeNode = false;
    for (const auto& p : wing.panels)
        if (p.surface == 0 && p.chordIndex > 0 && p.control_surface == 0) {
            const auto& s = wing.strips[size_t(p.strip)];
            double xc = (p.corners[0].x - s.le.x) / s.chord;
            if (std::fabs(xc - 0.75) < 0.02) hingeNode = true;
        }
    CHECK(hingeNode);

    VortexLattice v = buildLattice(ac.surfaces[1], o, 1);
    for (const auto& p : v.panels) {
        CHECK(p.normal.z > 0.6);                          // V 44°: нормаль вверх-внутрь
        CHECK(p.normal.y * p.control.y < 0);
    }
    VortexLattice all = buildLattice(ac, o);
    CHECK(all.panels.size() == wing.panels.size() + v.panels.size());
    CHECK(all.surfaceNames.size() == 2);
    CHECK(all.toSurfaceMesh().faces.size() == all.panels.size());
}

TEST(lattice_controls) {
    Aircraft ac = tiltTri();
    VortexLattice lat = buildLattice(ac);
    auto d = applyControls(lat, ac, {{"aileron", 10.0}, {"ruddervator_sym", -5.0}});
    int right = 0, left = 0;
    for (size_t k = 0; k < lat.panels.size(); ++k) {
        const auto& p = lat.panels[k];
        if (p.surface == 0 && p.control_surface == 0) {
            if (p.control.y > 0) { CHECK_NEAR(d[k], 10, 1e-12); CHECK(p.normal.x > 0.1); ++right; }  // кромка вниз
            else { CHECK_NEAR(d[k], -10, 1e-12); CHECK(p.normal.x < -0.1); ++left; }
        }
        if (p.surface == 1 && p.control_surface == 0) CHECK_NEAR(d[k], -5, 1e-12);
    }
    CHECK(right > 0 && left == right);
    ControlSurface rv{"ruddervator", 0.71, 0, 1, -20, 20, 1, 1};
    CHECK_NEAR(controlDeflectionDeg(rv, {{"ruddervator_sym", 3}, {"ruddervator_anti", 2}}, false), 5, 1e-12);
    CHECK_NEAR(controlDeflectionDeg(rv, {{"ruddervator_sym", 3}, {"ruddervator_anti", 2}}, true), 1, 1e-12);
    CHECK_NEAR(controlDeflectionDeg(rv, {{"ruddervator_sym", 30}}, false), 20, 1e-12);  // упор
}

TEST(skins) {
    Aircraft ac = tiltTri();
    SurfaceMesh w = buildSurfaceSkin(ac.surfaces[0], 40, 30);
    // Объём крыла: ∫ A(c) c² dy ≈ 0.0822·(c_r² + c_r c_t + c_t²)/3 · b
    double cr = 0.384, ct = 0.25;
    double vExp = AirfoilShape::naca4("4412").properties().area * (cr * cr + cr * ct + ct * ct) / 3 * 3.0;
    CHECK_NEAR(w.signedVolume(), vExp, 0.03 * vExp);
    CHECK(w.signedVolume() > 0);  // нормали наружу
    Body b;
    b.id = "box";
    b.stations = {{0, 0.1, 0.1, -0.1, 0}, {1, 0.1, 0.1, -0.1, 0}};
    SurfaceMesh bm = buildBodySkin(b);
    CHECK_NEAR(bm.totalArea(), 4 * 0.2 * 1.0, 1e-9);
    Body nose;
    nose.id = "nose";
    nose.stations = {{0, 0, 0, 0, 0}, {0.5, 0.1, 0.1, -0.1, 0.02}, {1, 0, 0, 0, 0}};
    SurfaceMesh nm = buildBodySkin(nose);
    CHECK(nm.topology().closed());
    CHECK(nm.signedVolume() > 0);
}

TEST(rotor_pose_blade) {
    Aircraft ac = tiltTri();
    const Rotor& rear = ac.rotors[1];
    RotorPose p0 = rotorPose(rear, 0);
    CHECK_NEAR(p0.thrustAxis.x, -1, 1e-12);
    RotorPose p90 = rotorPose(rear, 90);
    CHECK_NEAR(p90.thrustAxis.z, 1, 1e-12);
    CHECK_NEAR(p90.hub.z, 0.086, 1e-9);   // лист 16: в висении под балкой z 86
    CHECK_NEAR(p90.hub.x, 1.7, 1e-9);
    CHECK_NEAR(p90.inPlaneRef.dot(p90.thrustAxis), 0, 1e-12);
    CHECK_NEAR(p90.inPlane90.dot(p90.thrustAxis), 0, 1e-12);
    // spin=+1: ω = −t, т.е. inPlaneRef × inPlane90 = ω направление
    CHECK_NEAR(cross(p90.inPlaneRef, p90.inPlane90).dot(p90.thrustAxis), -1, 1e-12);
    auto st = bladeStations(rear);
    CHECK(st.size() == 25);
    double R = 0.5 * rear.diameter, P = 7.4 * 0.0254;
    CHECK_NEAR(st.back().rR, 1.0, 1e-12);
    CHECK_NEAR(st.back().twistDeg, rad2deg(std::atan(P / (2 * kPi * R))), 1e-9);
    double sig = solidity(rear, st);
    CHECK(sig > 0.05 && sig < 0.10);
    SurfaceMesh disk = buildRotorDisk(rear, 90);
    CHECK(disk.faceNormal(0).z > 0.99);
    CHECK_NEAR(disk.totalArea(), kPi * R * R * (1 - 0.15 * 0.15), 0.01 * kPi * R * R);
    SurfaceMesh blades = buildBladeSkin(rear, 90);
    CHECK(!blades.faces.empty());
}

TEST(stl_roundtrip) {
    Aircraft ac = tiltTri();
    SurfaceMesh w = buildSurfaceSkin(ac.surfaces[0], 20, 10);
    fs::path p = tmpDir() / "wing.stl";
    writeStl(w, p.string(), 1000.0);  // мм
    StlInfo inf;
    SurfaceMesh r = readStl(p.string(), {}, &inf);
    CHECK(inf.binary);
    CHECK_NEAR(inf.appliedScale, 0.001, 1e-15);
    CHECK_NEAR(r.totalArea(), w.totalArea(), 1e-4 * w.totalArea());
    CHECK_NEAR(r.signedVolume(), w.signedVolume(), 1e-3 * w.signedVolume());
    // ASCII
    fs::path pa = tmpDir() / "tri.stl";
    std::ofstream(pa) << "solid t\nfacet normal 0 0 1\nouter loop\nvertex 0 0 0\nvertex 1 0 0\nvertex 0 1 0\nendloop\nendfacet\nendsolid t\n";
    SurfaceMesh t = readStl(pa.string());
    CHECK(t.faces.size() == 1);
    CHECK_NEAR(t.totalArea(), 0.5, 1e-12);
}

TEST(stl_aircraft_models) {
    fs::path p = fs::path(VTOL_DATA_DIR) / "cad" / "VTOL_rev7_maket_shrinkwrap_1-1.stl";
    if (!fs::exists(p)) { std::printf("  (нет %s — пропуск)\n", p.string().c_str()); return; }
    StlInfo inf;
    SurfaceMesh m = readStl(p.string(), {}, &inf);
    BoundingBox bb = m.bounds();
    CHECK_NEAR(bb.size().y, 3.0, 0.005);           // размах 3000 мм
    CHECK_NEAR(bb.min.z, -0.1424, 0.001);          // грунт z = −142.4
    CHECK(inf.topology.boundaryEdges == 0);        // оболочка замкнута
    CHECK(m.signedVolume() > 0);
}

TEST(vtk_roundtrip) {
    Aircraft ac = tiltTri();
    VortexLattice lat = buildLattice(ac);
    FieldMesh f = toFieldMesh(lat.toSurfaceMesh(), "lattice");
    std::vector<double> cp;
    for (const auto& p : f.points) cp.push_back(p.x);
    f.pointScalars["Cp"] = cp;
    f.pointVectors["V"] = std::vector<Vec3>(f.points.size(), Vec3{20, 0, 0});
    fs::path p = tmpDir() / "lat.vtu";
    writeVtu(f, p.string());
    FieldMesh r = readVtu(p.string());
    CHECK(r.name == "lattice");
    CHECK(r.points.size() == f.points.size());
    CHECK(r.cells.size() == f.cells.size());
    CHECK_NEAR(r.pointScalars["Cp"][5], cp[5], 1e-7);
    CHECK_NEAR(r.pointVectors["V"][3].x, 20, 1e-12);
    writeVtu(f, (tmpDir() / "lat_bin.vtu").string(), true);
    CHECK(fs::file_size(tmpDir() / "lat_bin.vtu") < fs::file_size(p) * 2);
    Polyline l{"wake", {{0, 0, 0}, {1, 0, 0}, {2, 0, 0.1}}, {1, 2, 3}};
    writeVtp({l, l}, (tmpDir() / "wake.vtp").string());
    writePvd({{"lat.vtu", 0}, {"lat_bin.vtu", 1}}, (tmpDir() / "series.pvd").string());
    CHECK(fs::exists(tmpDir() / "series.pvd"));
}

TEST(atmosphere) {
    auto a0 = Atmosphere::isa(0);
    CHECK_NEAR(a0.rho, 1.2250, 1e-4);
    CHECK_NEAR(a0.mu, 1.7894e-5, 1e-8);
    CHECK_NEAR(a0.a, 340.29, 0.05);
    CHECK_NEAR(Atmosphere::isa(1000).rho, 1.1117, 1e-4);
    CHECK_NEAR(Atmosphere::isa(11000).rho, 0.36392, 1e-4);
}

TEST(gmsh_msh_and_run) {
    // .msh 2.2 вручную: два треугольника
    fs::path p = tmpDir() / "t22.msh";
    std::ofstream(p) << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$PhysicalNames\n1\n2 7 \"fluid\"\n$EndPhysicalNames\n"
                        "$Nodes\n4\n1 0 0 0\n2 1 0 0\n3 1 1 0\n4 0 1 0\n$EndNodes\n$Elements\n2\n1 2 2 7 1 1 2 3\n2 2 2 7 1 1 3 4\n$EndElements\n";
    VolumeMesh m = readMsh(p.string());
    CHECK(m.nodes.size() == 4);
    CHECK(m.elements.size() == 2);
    CHECK(m.dimension() == 2);
    CHECK((m.physicalNames[{2, 7}] == "fluid"));
    // Реальный Gmsh, если есть (VTOL_GMSH или gmsh в PATH)
    const char* env = std::getenv("VTOL_GMSH");
    if (!env) { std::printf("  (VTOL_GMSH не задан — запуск Gmsh пропущен)\n"); return; }
    fs::path geo = tmpDir() / "n0012.geo", msh = tmpDir() / "n0012.msh";
    Airfoil2DMeshOptions o;
    o.layers = 10; o.wallSize = 0.02; o.farSize = 3;
    writeGeoAirfoil2D(AirfoilShape::naca4("0012", 120), geo.string(), o);
    int rc = runGmsh(geo.string(), msh.string(), 2);
    CHECK(rc == 0);
    if (rc != 0) return;
    VolumeMesh g = readMsh(msh.string());
    CHECK(g.dimension() == 2);
    CHECK(g.countOfDim(2) > 1000);
    bool wall = false;
    for (auto& [k, v] : g.physicalNames) if (v == "wall") wall = true;
    CHECK(wall);
    writeVtu(toFieldMesh(g, "n0012_mesh"), (tmpDir() / "n0012_mesh.vtu").string());
}

#define GCHECK_THROWS(expr)                                                                        \
    do {                                                                                           \
        ++g_checks;                                                                                \
        bool _t = false;                                                                           \
        try { (void)(expr); } catch (const std::exception&) { _t = true; }                         \
        if (!_t) { ++g_fail; std::printf("  FAIL %s:%d: не бросило: %s\n", __FILE__, __LINE__, #expr); } \
    } while (0)

static std::string writeText(const std::string& name, const std::string& text) {
    fs::path p = tmpDir() / name;
    std::ofstream(p, std::ios::binary) << text;
    return p.string();
}

// Шапка и колонки — как в файле XFOIL 6.99 (OPER > PACC). Цифры условные: проверяется разбор.
static const char* kXfoilPol =
    " \n"
    "       XFOIL         Version 6.99\n"
    " \n"
    " Calculated polar for: NACA 4412\n"
    " \n"
    " 1 1 Reynolds number fixed          Mach number fixed         \n"
    " \n"
    " xtrf =   1.000 (top)        1.000 (bottom)  \n"
    " Mach =   0.050     Re =     0.400 e 6     Ncrit =   9.000\n"
    " \n"
    "  alpha    CL        CD       CDp       CM     Top_Xtr  Bot_Xtr\n"
    " ------ -------- --------- --------- -------- -------- --------\n"
    "   0.000   0.4800   0.00720   0.00210  -0.1050   0.6500   1.0000\n"
    "   2.000   0.7000   0.00780   0.00250  -0.1040   0.5600   1.0000\n"
    "   4.000   0.9100   0.00900   0.00330  -0.1020   0.4500   1.0000\n"
    "   0.000   0.4801   0.00721   0.00210  -0.1050   0.6500   1.0000\n"   // повтор при развороте развёртки
    "  -2.000   0.2600   0.00740   0.00220  -0.1060   0.7300   0.9500\n";

TEST(polar_xfoil_csv) {
    PolarHeader h;
    auto rows = readPolarRows(writeText("n4412.pol", kXfoilPol), "xfoil", &h);
    CHECK(rows.size() == 4);  // повтор alpha = 0 убран
    CHECK_NEAR(rows[0][0], -2, 0);
    CHECK_NEAR(rows[1][1], 0.48, 1e-12);   // первая строка из повторов
    CHECK_NEAR(rows[3][0], 4, 0);
    CHECK_NEAR(rows[3][1], 0.91, 1e-12);
    CHECK_NEAR(rows[3][2], 0.009, 1e-12);
    CHECK_NEAR(rows[3][3], -0.102, 1e-12);  // CM — 5-я колонка, CDp пропущен
    CHECK_NEAR(h.Re, 4e5, 1e-6);
    CHECK_NEAR(h.Mach, 0.05, 1e-12);
    CHECK_NEAR(h.nCrit, 9, 0);
    CHECK(h.airfoilName == "NACA 4412");

    // XFLR5: другие имена/порядок колонок, Re без "e"
    auto x5 = readPolarRows(writeText("x5.txt",
        "xflr5 v6.47\n\n Calculated polar for: S1223\n\n Mach =   0.000     Re =   200000     Ncrit =   5.000\n\n"
        "  alpha      CL        CD       CDp       Cm    Top Xtr  Bot Xtr   Cpmin    Chinge\n"
        " ------- -------- --------- --------- -------- ------- ------- -------- ---------\n"
        "  1.000   1.2000   0.01500   0.00800  -0.2500   0.5000   0.0100  -2.0000   0.0000\n"
        "  3.000   1.4000   0.01700   0.00900  -0.2400   0.4000   0.0100  -2.5000   0.0000\n"), "xfoil", &h);
    CHECK(x5.size() == 2);
    CHECK_NEAR(x5[1][3], -0.24, 1e-12);
    CHECK_NEAR(h.Re, 2e5, 0);
    CHECK_NEAR(h.nCrit, 5, 0);

    // csv с заголовком в другом порядке, ; и BOM
    auto c1 = readPolarRows(writeText("a.csv", "\xEF\xBB\xBF# продувка\ncd;alpha_deg;cm;cl\r\n0.02;5;-0.1;0.9\r\n0.01;-1;-0.09;0.2\r\n"), "csv");
    CHECK(c1.size() == 2);
    CHECK_NEAR(c1[0][0], -1, 0);
    CHECK_NEAR(c1[0][1], 0.2, 1e-12);
    CHECK_NEAR(c1[1][2], 0.02, 1e-12);
    CHECK_NEAR(c1[1][3], -0.1, 1e-12);
    // csv без заголовка; запись и чтение обратно
    auto c2 = readPolarRows(writeText("b.csv", "0,0.1,0.01,0\n1,0.2,0.011,-0.01\n"), "csv");
    CHECK(c2.size() == 2);
    writePolarCsv((tmpDir() / "rt.csv").string(), rows);
    auto rt = readPolarRows((tmpDir() / "rt.csv").string(), "csv");
    CHECK(rt.size() == rows.size());
    for (size_t i = 0; i < rt.size(); ++i)
        for (int k = 0; k < 4; ++k) CHECK_NEAR(rt[i][size_t(k)], rows[i][size_t(k)], 1e-6);

    // ошибки
    GCHECK_THROWS(readPolarRows((tmpDir() / "нет.pol").string(), "xfoil"));
    GCHECK_THROWS(readPolarRows(writeText("e1.pol", "alpha CL CD\n0 0.1 0.01\n1 0.2 0.01\n"), "xfoil"));   // нет CM
    GCHECK_THROWS(readPolarRows(writeText("e2.pol", "junk only\n"), "xfoil"));
    GCHECK_THROWS(readPolarRows(writeText("e3.csv", "alpha,cl,cd\n0,0.1,0.01\n1,0.2,0.01\n"), "csv"));     // нет cm
    GCHECK_THROWS(readPolarRows(writeText("e4.csv", "0,0.1,0.01,0\n1,x,0.01,0\n"), "csv"));
    GCHECK_THROWS(readPolarRows(writeText("e5.csv", "0,0.1,0,0\n1,0.2,0.01,0\n"), "csv"));                 // cd = 0
    GCHECK_THROWS(readPolarRows(writeText("e6.csv", "0,0.1,0.01,0\n0,0.2,0.01,0\n"), "csv"));              // один угол
    GCHECK_THROWS(readPolarRows(writeText("e7.csv", "0,0.1,0.01,0\n1,0.2,0.01,0\n"), "dat"));

    // loadMeasuredPolar: Re/Mach/nCrit из шапки, совпадение с проектом
    const double nan = std::numeric_limits<double>::quiet_NaN();
    MeasuredPolar mp;
    mp.file = (tmpDir() / "n4412.pol").string();
    mp.Re = nan; mp.Mach = nan; mp.nCrit = nan;
    loadMeasuredPolar(mp);
    CHECK(mp.rows.size() == 4);
    CHECK_NEAR(mp.Re, 4e5, 1e-6);
    CHECK_NEAR(mp.Mach, 0.05, 1e-12);
    CHECK_NEAR(mp.nCrit, 9, 0);
    MeasuredPolar bad = mp;
    bad.Re = 3e5;
    GCHECK_THROWS(loadMeasuredPolar(bad));
    bad = mp; bad.Mach = 0.2;
    GCHECK_THROWS(loadMeasuredPolar(bad));
    MeasuredPolar dflt;                       // как создаст GUI: только file, Re/Mach/nCrit по умолчанию контракта
    dflt.file = mp.file;
    loadMeasuredPolar(dflt);
    CHECK_NEAR(dflt.Re, 4e5, 1e-6);
    CHECK_NEAR(dflt.Mach, 0.05, 1e-12);
    CHECK_NEAR(dflt.nCrit, 9, 0);
    MeasuredPolar neg = dflt; neg.Re = -1; neg.Mach = 0;
    loadMeasuredPolar(neg);
    CHECK_NEAR(neg.Re, 4e5, 1e-6);
    MeasuredPolar ok = mp; ok.Re = 4.02e5;  // в пределах 1 %
    loadMeasuredPolar(ok);
    CHECK_NEAR(ok.Re, 4.02e5, 0);
    MeasuredPolar csvp;
    csvp.file = (tmpDir() / "b.csv").string(); csvp.format = "csv";
    csvp.Re = nan; csvp.Mach = nan; csvp.nCrit = nan;
    loadMeasuredPolar(csvp);  // в csv шапки нет — умолчания
    CHECK_NEAR(csvp.Re, 0, 0);
    CHECK_NEAR(csvp.nCrit, 9, 0);
    MeasuredPolar inl;
    inl.rows = {{4, 0.9, 0.01, -0.1}, {0, 0.5, 0.008, -0.1}};
    loadMeasuredPolar(inl);
    CHECK_NEAR(inl.rows[0][0], 0, 0);  // отсортировано
}

// Проверка №1, п. 6: профиль полосы — по сегменту и ближайшему сечению, на обеих половинах.
TEST(lattice_strip_airfoil_three_sections) {
    LiftingSurface w;
    w.id = "w";
    auto sec = [](Vec3 le, double c, const char* af) {  // по полям: не зависит от состава структур контракта
        WingSection s;
        s.leadingEdge = le;
        s.chord = c;
        s.airfoil.name = af;
        return s;
    };
    w.sections = {sec({0, 0, 0}, 1.0, "NACA 2412"),
                  sec({0, 0.6, 0}, 0.8, "NACA 0012"),   // излом на eta 0.3
                  sec({0, 2.0, 0}, 0.5, "NACA 0009")};
    LatticeOptions o;
    o.nChord = 2; o.nSpan = 24;
    auto lat = buildLattice(w, o, 0);
    int n = 0;
    for (const auto& st : lat.strips) {
        double eta = std::fabs(st.yCenter) / 2.0;
        std::string exp = eta < 0.15 ? "NACA 2412" : eta < 0.65 ? "NACA 0012" : "NACA 0009";
        if (std::fabs(eta - 0.15) < 1e-3 || std::fabs(eta - 0.65) < 1e-3) continue;  // ровно на середине сегмента
        CHECK(st.airfoil == exp);
        if (st.airfoil != exp) std::printf("    eta %.3f: %s, ожидалось %s\n", eta, st.airfoil.c_str(), exp.c_str());
        ++n;
    }
    CHECK(n == int(lat.strips.size()) || n > 40);
    // Две половины одинаковы
    std::vector<std::string> r, l;
    for (const auto& st : lat.strips) (st.yCenter > 0 ? r : l).push_back(st.airfoil);
    CHECK(r.size() == l.size());
    // Ровно у излома с обеих сторон — профиль излома
    bool nearKinkOk = true;
    for (const auto& st : lat.strips) {
        double eta = std::fabs(st.yCenter) / 2.0;
        if (eta > 0.25 && eta < 0.35 && st.airfoil != "NACA 0012") nearKinkOk = false;
    }
    CHECK(nearKinkOk);
}

int main() {
    for (auto& [name, fn] : tests()) {
        int before = g_fail;
        std::printf("[ RUN  ] %s\n", name);
        try {
            fn();
        } catch (const std::exception& e) {
            ++g_fail;
            std::printf("  FAIL исключение: %s\n", e.what());
        }
        std::printf("[ %s ] %s\n", g_fail == before ? " OK " : "FAIL", name);
    }
    std::printf("\n%d проверок, %d провалов\n", g_checks, g_fail);
    return g_fail == 0 ? 0 : 1;
}
