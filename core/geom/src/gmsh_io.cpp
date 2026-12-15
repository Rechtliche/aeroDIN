#include "vtol/geom/gmsh_io.hpp"

#include <cstdlib>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <unordered_map>

namespace vtol::geom {

void writeGeoAirfoil2D(const AirfoilShape& afIn, const std::string& geoPath, const Airfoil2DMeshOptions& o) {
    AirfoilShape af = afIn.normalized();
    std::ofstream f(geoPath);
    if (!f) throw std::runtime_error("Gmsh: не удалось записать " + geoPath);
    f.precision(10);
    const auto& p = af.points();
    // Замкнуть заднюю кромку: если зазор > 0, последняя точка соединяется с первой отрезком.
    bool openTE = norm(p.front() - p.back()) > 1e-9;
    size_t n = openTE ? p.size() : p.size() - 1;
    f << "// vtol-solver: область вокруг профиля " << af.name() << "\n";
    f << "SetFactory(\"Built-in\");\nMesh.Algorithm = 6;\n";
    for (size_t i = 0; i < n; ++i) f << "Point(" << i + 1 << ") = {" << p[i].x << ", " << p[i].y << ", 0, " << o.wallSize << "};\n";
    size_t ile = af.leadingEdgeIndex();
    // Два сплайна: верх (TE -> LE) и низ (LE -> TE); отрезок задней кромки при зазоре
    f << "Spline(1) = {";
    for (size_t i = 0; i <= ile; ++i) f << (i ? ", " : "") << i + 1;
    f << "};\nSpline(2) = {";
    for (size_t i = ile; i < n; ++i) f << (i > ile ? ", " : "") << i + 1;
    if (!openTE) f << ", 1";
    f << "};\n";
    int wallCurves = 2;
    if (openTE) { f << "Line(3) = {" << n << ", 1};\n"; wallCurves = 3; }
    double R = o.farfieldChords;
    size_t c0 = n + 1;
    f << "Point(" << c0 << ") = {0.5, 0, 0, " << o.farSize << "};\n";
    f << "Point(" << c0 + 1 << ") = {" << 0.5 + R << ", 0, 0, " << o.farSize << "};\n";
    f << "Point(" << c0 + 2 << ") = {0.5, " << R << ", 0, " << o.farSize << "};\n";
    f << "Point(" << c0 + 3 << ") = {" << 0.5 - R << ", 0, 0, " << o.farSize << "};\n";
    f << "Point(" << c0 + 4 << ") = {0.5, " << -R << ", 0, " << o.farSize << "};\n";
    f << "Circle(11) = {" << c0 + 1 << ", " << c0 << ", " << c0 + 2 << "};\n";
    f << "Circle(12) = {" << c0 + 2 << ", " << c0 << ", " << c0 + 3 << "};\n";
    f << "Circle(13) = {" << c0 + 3 << ", " << c0 << ", " << c0 + 4 << "};\n";
    f << "Circle(14) = {" << c0 + 4 << ", " << c0 << ", " << c0 + 1 << "};\n";
    f << "Curve Loop(1) = {11, 12, 13, 14};\n";
    f << "Curve Loop(2) = {" << (wallCurves == 3 ? "1, 2, 3" : "1, 2") << "};\n";
    f << "Plane Surface(1) = {1, 2};\n";
    if (o.layers > 0) {
        f << "Field[1] = BoundaryLayer;\nField[1].CurvesList = {1, 2" << (wallCurves == 3 ? ", 3" : "") << "};\n"
          << "Field[1].Size = " << o.firstLayer << ";\nField[1].Ratio = " << o.growth << ";\n"
          << "Field[1].NbLayers = " << o.layers << ";\nField[1].Quads = " << (o.quadLayers ? 1 : 0) << ";\n"
          << "Field[1].PointsList = {1};\n"  // веер на задней кромке
          << "BoundaryLayer Field = 1;\n";
    }
    f << "Physical Curve(\"wall\") = {1, 2" << (wallCurves == 3 ? ", 3" : "") << "};\n";
    f << "Physical Curve(\"farfield\") = {11, 12, 13, 14};\n";
    f << "Physical Surface(\"fluid\") = {1};\n";
}

void writeGeoExternal3D(const std::string& stlPath, const BoundingBox& b, const std::string& geoPath,
                        const External3DMeshOptions& o) {
    std::ofstream f(geoPath);
    if (!f) throw std::runtime_error("Gmsh: не удалось записать " + geoPath);
    f.precision(10);
    std::string stlName = stlPath.substr(stlPath.find_last_of("/\\") + 1);
    f << "// vtol-solver: внешняя область вокруг " << stlName << "\n";
    f << "SetFactory(\"Built-in\");\n";
    f << "Merge \"" << stlName << "\";\n";
    f << "ClassifySurfaces{40 * Pi / 180, 1, 1, 180 * Pi / 180};\nCreateGeometry;\n";
    f << "Mesh.CharacteristicLengthMin = " << o.wallSize << ";\n";
    f << "Mesh.CharacteristicLengthMax = " << o.farSize << ";\n";
    f << "bodySurfs[] = Surface{:};\nSurface Loop(1) = bodySurfs[];\n";
    Vec3 lo{b.min.x - o.upstream, b.min.y - o.lateral, b.min.z - o.vertical};
    Vec3 hi{b.max.x + o.downstream, b.max.y + o.lateral, b.max.z + o.vertical};
    // Параллелепипед из 8 точек
    double xs[2] = {lo.x, hi.x}, ys[2] = {lo.y, hi.y}, zs[2] = {lo.z, hi.z};
    int pid = 100000;
    for (int k = 0; k < 2; ++k)
        for (int j = 0; j < 2; ++j)
            for (int i = 0; i < 2; ++i)
                f << "Point(" << pid + i + 2 * j + 4 * k << ") = {" << xs[i] << ", " << ys[j] << ", " << zs[k] << ", " << o.farSize << "};\n";
    auto P = [&](int i, int j, int k) { return pid + i + 2 * j + 4 * k; };
    int lid = 100000;
    auto line = [&](int a, int bb) { f << "Line(" << lid << ") = {" << a << ", " << bb << "};\n"; return lid++; };
    int l[12] = {line(P(0, 0, 0), P(1, 0, 0)), line(P(1, 0, 0), P(1, 1, 0)), line(P(1, 1, 0), P(0, 1, 0)),
                 line(P(0, 1, 0), P(0, 0, 0)), line(P(0, 0, 1), P(1, 0, 1)), line(P(1, 0, 1), P(1, 1, 1)),
                 line(P(1, 1, 1), P(0, 1, 1)), line(P(0, 1, 1), P(0, 0, 1)), line(P(0, 0, 0), P(0, 0, 1)),
                 line(P(1, 0, 0), P(1, 0, 1)), line(P(1, 1, 0), P(1, 1, 1)), line(P(0, 1, 0), P(0, 1, 1))};
    int cl = 100000, sid = 100000;
    auto face = [&](std::initializer_list<int> ls) {
        f << "Curve Loop(" << cl << ") = {";
        bool first = true;
        for (int x : ls) { f << (first ? "" : ", ") << x; first = false; }
        f << "};\nPlane Surface(" << sid << ") = {" << cl << "};\n";
        ++cl;
        return sid++;
    };
    int s1 = face({-l[3], -l[2], -l[1], -l[0]});
    int s2 = face({l[4], l[5], l[6], l[7]});
    int s3 = face({l[0], l[9], -l[4], -l[8]});
    int s4 = face({l[1], l[10], -l[5], -l[9]});
    int s5 = face({l[2], l[11], -l[6], -l[10]});
    int s6 = face({l[3], l[8], -l[7], -l[11]});
    f << "Surface Loop(2) = {" << s1 << ", " << s2 << ", " << s3 << ", " << s4 << ", " << s5 << ", " << s6 << "};\n";
    f << "Volume(1) = {2, 1};\n";
    if (o.layers > 0 && o.firstLayer > 0)
        f << "// Призматический слой: Mesh.BoundaryLayer... для STL-геометрии надёжнее строить в GUI Gmsh\n";
    f << "Physical Surface(\"wall\") = bodySurfs[];\n";
    f << "Physical Surface(\"farfield\") = {" << s1 << ", " << s2 << ", " << s3 << ", " << s4 << ", " << s5 << ", " << s6 << "};\n";
    f << "Physical Volume(\"fluid\") = {1};\n";
}

int runGmsh(const std::string& geo, const std::string& msh, int dim, const std::string& exeIn) {
    std::string exe = exeIn;
    if (exe.empty()) {
        const char* env = std::getenv("VTOL_GMSH");
        exe = env ? env : "gmsh";
    }
    std::string cmd = "\"" + exe + "\" \"" + geo + "\" -" + std::to_string(dim) + " -format msh41 -o \"" + msh + "\"";
#ifdef _WIN32
    cmd = "\"" + cmd + "\"";  // cmd.exe снимает внешние кавычки
#endif
    return std::system(cmd.c_str());
}

namespace {
int dimOfType(int t) {
    switch (t) {
        case 15: return 0;
        case 1: case 8: return 1;
        case 2: case 3: case 9: case 10: return 2;
        default: return 3;
    }
}
int nodesOfType(int t) {
    switch (t) {
        case 15: return 1; case 1: return 2; case 2: return 3; case 3: return 4; case 4: return 4;
        case 5: return 8; case 6: return 6; case 7: return 5; case 8: return 3; case 9: return 6;
        case 10: return 9; case 11: return 10;
        default: return -1;
    }
}
}  // namespace

VolumeMesh readMsh(const std::string& path) {
    std::ifstream f(path);
    if (!f) throw std::runtime_error("MSH: не удалось открыть " + path);
    VolumeMesh m;
    std::unordered_map<long long, int64_t> tag2idx;
    std::string line;
    double version = 0;
    std::vector<std::pair<long long, std::vector<long long>>> rawEls;  // для перенумерации
    std::vector<VolumeMesh::Element> els;
    while (f >> line) {
        if (line == "$MeshFormat") {
            int ft, ds;
            f >> version >> ft >> ds;
            if (ft != 0) throw std::runtime_error("MSH: поддержан только ASCII (Mesh.Binary = 0)");
        } else if (line == "$PhysicalNames") {
            int n;
            f >> n;
            for (int i = 0; i < n; ++i) {
                int dim, tag;
                f >> dim >> tag;
                std::string rest;
                std::getline(f, rest);
                auto a = rest.find('"'), b = rest.rfind('"');
                m.physicalNames[{dim, tag}] = (a != std::string::npos && b > a) ? rest.substr(a + 1, b - a - 1) : rest;
            }
        } else if (line == "$Entities" && version >= 4) {
            size_t np, nc, ns, nv;
            f >> np >> nc >> ns >> nv;
            auto readEnt = [&](int dim, size_t cnt) {
                for (size_t i = 0; i < cnt; ++i) {
                    int tag;
                    double d;
                    f >> tag;
                    for (int k = 0; k < (dim == 0 ? 3 : 6); ++k) f >> d;
                    size_t nph;
                    f >> nph;
                    std::vector<int> ph(nph);
                    for (auto& x : ph) f >> x;
                    m.entityPhysicals[{dim, tag}] = ph;
                    if (dim > 0) {
                        size_t nb;
                        f >> nb;
                        for (size_t k = 0; k < nb; ++k) f >> d;
                    }
                }
            };
            readEnt(0, np); readEnt(1, nc); readEnt(2, ns); readEnt(3, nv);
        } else if (line == "$Nodes") {
            if (version >= 4) {
                size_t nb, nn, mn, mx;
                f >> nb >> nn >> mn >> mx;
                m.nodes.reserve(nn);
                for (size_t b = 0; b < nb; ++b) {
                    int edim, etag, param;
                    size_t cnt;
                    f >> edim >> etag >> param >> cnt;
                    std::vector<long long> tags(cnt);
                    for (auto& t : tags) f >> t;
                    for (size_t i = 0; i < cnt; ++i) {
                        double x, y, z;
                        f >> x >> y >> z;
                        if (param) for (int k = 0; k < edim; ++k) { double u; f >> u; }
                        tag2idx[tags[i]] = int64_t(m.nodes.size());
                        m.nodes.push_back({x, y, z});
                    }
                }
            } else {
                size_t nn;
                f >> nn;
                for (size_t i = 0; i < nn; ++i) {
                    long long t;
                    double x, y, z;
                    f >> t >> x >> y >> z;
                    tag2idx[t] = int64_t(m.nodes.size());
                    m.nodes.push_back({x, y, z});
                }
            }
        } else if (line == "$Elements") {
            if (version >= 4) {
                size_t nb, ne, mn, mx;
                f >> nb >> ne >> mn >> mx;
                for (size_t b = 0; b < nb; ++b) {
                    int edim, etag, type;
                    size_t cnt;
                    f >> edim >> etag >> type >> cnt;
                    int nn = nodesOfType(type);
                    if (nn < 0) throw std::runtime_error("MSH: неизвестный тип элемента " + std::to_string(type));
                    for (size_t i = 0; i < cnt; ++i) {
                        long long id;
                        f >> id;
                        VolumeMesh::Element e;
                        e.type = type; e.dim = edim; e.entityTag = etag;
                        for (int k = 0; k < nn; ++k) {
                            long long t;
                            f >> t;
                            e.nodes.push_back(tag2idx.at(t));
                        }
                        m.elements.push_back(std::move(e));
                    }
                }
            } else {  // 2.2: id type ntags tags... nodes
                size_t ne;
                f >> ne;
                for (size_t i = 0; i < ne; ++i) {
                    long long id;
                    int type, ntags;
                    f >> id >> type >> ntags;
                    std::vector<int> tags(size_t(std::max(0, ntags)));
                    for (auto& t : tags) f >> t;
                    VolumeMesh::Element e;
                    e.type = type; e.dim = dimOfType(type);
                    e.entityTag = ntags > 1 ? tags[1] : 0;
                    if (ntags > 0) m.entityPhysicals[{e.dim, e.entityTag}] = {tags[0]};
                    int nn = nodesOfType(type);
                    if (nn < 0) throw std::runtime_error("MSH: неизвестный тип элемента " + std::to_string(type));
                    for (int k = 0; k < nn; ++k) {
                        long long t;
                        f >> t;
                        e.nodes.push_back(tag2idx.at(t));
                    }
                    m.elements.push_back(std::move(e));
                }
            }
        }
    }
    if (m.nodes.empty()) throw std::runtime_error("MSH: нет узлов в " + path);
    return m;
}

}  // namespace vtol::geom
