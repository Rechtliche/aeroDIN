#include "vtol/geom/vtk_io.hpp"

#include <cstdint>
#include <cstring>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>

namespace vtol::geom {

namespace {

std::string xmlEscape(const std::string& s) {
    std::string o;
    for (char c : s) {
        if (c == '&') o += "&amp;";
        else if (c == '<') o += "&lt;";
        else if (c == '>') o += "&gt;";
        else if (c == '"') o += "&quot;";
        else o += c;
    }
    return o;
}

std::string base64(const std::vector<uint8_t>& in) {
    static const char* t = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    std::string o;
    size_t i = 0;
    for (; i + 2 < in.size(); i += 3) {
        uint32_t v = (uint32_t(in[i]) << 16) | (uint32_t(in[i + 1]) << 8) | in[i + 2];
        o += t[v >> 18]; o += t[(v >> 12) & 63]; o += t[(v >> 6) & 63]; o += t[v & 63];
    }
    if (i + 1 == in.size()) {
        uint32_t v = uint32_t(in[i]) << 16;
        o += t[v >> 18]; o += t[(v >> 12) & 63]; o += "==";
    } else if (i + 2 == in.size()) {
        uint32_t v = (uint32_t(in[i]) << 16) | (uint32_t(in[i + 1]) << 8);
        o += t[v >> 18]; o += t[(v >> 12) & 63]; o += t[(v >> 6) & 63]; o += '=';
    }
    return o;
}

template <class T>
void writeArray(std::ostream& f, const char* type, const std::string& name, int comps, const std::vector<T>& v,
                bool binary) {
    f << "        <DataArray type=\"" << type << "\" Name=\"" << xmlEscape(name) << "\"";
    if (comps > 1) f << " NumberOfComponents=\"" << comps << "\"";
    if (binary) {
        f << " format=\"binary\">\n";
        std::vector<uint8_t> bytes(4 + v.size() * sizeof(T));
        uint32_t n = uint32_t(v.size() * sizeof(T));
        std::memcpy(bytes.data(), &n, 4);
        if (!v.empty()) std::memcpy(bytes.data() + 4, v.data(), v.size() * sizeof(T));
        f << "          " << base64(bytes) << "\n";
    } else {
        f << " format=\"ascii\">\n          ";
        for (size_t i = 0; i < v.size(); ++i) {
            f << v[i] << ((i + 1) % 12 == 0 ? "\n          " : " ");
        }
        f << "\n";
    }
    f << "        </DataArray>\n";
}

uint8_t vtkCellType(FieldMesh::CellKind kind, size_t n) {
    if (kind == FieldMesh::CellKind::Polygon) {
        if (n == 1) return 1;   // VTK_VERTEX
        if (n == 2) return 3;   // VTK_LINE
        if (n == 3) return 5;   // VTK_TRIANGLE
        if (n == 4) return 9;   // VTK_QUAD
        return 7;               // VTK_POLYGON
    }
    switch (n) {               // объёмные: тип по числу узлов
        case 4: return 10;     // VTK_TETRA
        case 5: return 14;     // VTK_PYRAMID
        case 6: return 13;     // VTK_WEDGE
        case 8: return 12;     // VTK_HEXAHEDRON
        case 3: return 5;
        default: return 7;
    }
}

}  // namespace

void writeVtu(const FieldMesh& fm, const std::string& path, bool binary) {
    std::ofstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("VTU: не удалось записать " + path);
    f.precision(9);
    f << "<?xml version=\"1.0\"?>\n<!-- vtol-solver: " << xmlEscape(fm.name) << " -->\n";
    f << "<VTKFile type=\"UnstructuredGrid\" version=\"1.0\" byte_order=\"LittleEndian\" header_type=\"UInt32\">\n";
    f << "  <UnstructuredGrid>\n";
    f << "    <Piece NumberOfPoints=\"" << fm.points.size() << "\" NumberOfCells=\"" << fm.cells.size() << "\">\n";

    f << "      <PointData>\n";
    for (const auto& [name, v] : fm.pointScalars) {
        if (v.size() != fm.points.size())
            throw std::runtime_error("VTU: поле \"" + name + "\" не совпадает по числу точек");
        writeArray(f, "Float64", name, 1, v, binary);
    }
    for (const auto& [name, v] : fm.pointVectors) {
        if (v.size() != fm.points.size())
            throw std::runtime_error("VTU: поле \"" + name + "\" не совпадает по числу точек");
        std::vector<double> flat;
        for (const auto& p : v) { flat.push_back(p.x); flat.push_back(p.y); flat.push_back(p.z); }
        writeArray(f, "Float64", name, 3, flat, binary);
    }
    f << "      </PointData>\n      <CellData>\n";
    for (const auto& [name, v] : fm.cellScalars) {
        if (v.size() != fm.cells.size())
            throw std::runtime_error("VTU: поле ячеек \"" + name + "\" не совпадает по числу ячеек");
        writeArray(f, "Float64", name, 1, v, binary);
    }
    f << "      </CellData>\n      <Points>\n";
    std::vector<double> pts;
    pts.reserve(fm.points.size() * 3);
    for (const auto& p : fm.points) { pts.push_back(p.x); pts.push_back(p.y); pts.push_back(p.z); }
    writeArray(f, "Float64", "Points", 3, pts, binary);
    f << "      </Points>\n      <Cells>\n";
    std::vector<int32_t> conn, offs;
    std::vector<uint8_t> types;
    int32_t off = 0;
    for (const auto& c : fm.cells) {
        for (int i : c) {
            if (i < 0 || size_t(i) >= fm.points.size()) throw std::runtime_error("VTU: индекс точки вне диапазона");
            conn.push_back(i);
        }
        off += int32_t(c.size());
        offs.push_back(off);
        types.push_back(vtkCellType(fm.kind, c.size()));
    }
    writeArray(f, "Int32", "connectivity", 1, conn, binary);
    writeArray(f, "Int32", "offsets", 1, offs, binary);
    if (binary) {
        writeArray(f, "UInt8", "types", 1, types, true);
    } else {
        std::vector<int> t(types.begin(), types.end());  // uint8 в ASCII пишется как символ — переводим
        f << "        <DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">\n          ";
        for (size_t i = 0; i < t.size(); ++i) f << t[i] << ((i + 1) % 24 == 0 ? "\n          " : " ");
        f << "\n        </DataArray>\n";
    }
    f << "      </Cells>\n    </Piece>\n  </UnstructuredGrid>\n</VTKFile>\n";
}

void writeVtp(const std::vector<Polyline>& lines, const std::string& path) {
    std::ofstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("VTP: не удалось записать " + path);
    f.precision(9);
    size_t np = 0;
    bool hasScalar = true;
    for (const auto& l : lines) {
        np += l.points.size();
        if (l.scalar.size() != l.points.size()) hasScalar = false;
    }
    f << "<?xml version=\"1.0\"?>\n<VTKFile type=\"PolyData\" version=\"1.0\" byte_order=\"LittleEndian\">\n"
      << "  <PolyData>\n    <Piece NumberOfPoints=\"" << np << "\" NumberOfLines=\"" << lines.size() << "\">\n";
    f << "      <PointData>\n";
    if (hasScalar && np > 0) {
        std::vector<double> s;
        for (const auto& l : lines) s.insert(s.end(), l.scalar.begin(), l.scalar.end());
        writeArray(f, "Float64", "scalar", 1, s, false);
    }
    f << "      </PointData>\n      <CellData>\n";
    std::vector<double> id;
    for (size_t i = 0; i < lines.size(); ++i) id.push_back(double(i));
    writeArray(f, "Float64", "line_id", 1, id, false);
    f << "      </CellData>\n      <Points>\n";
    std::vector<double> pts;
    for (const auto& l : lines)
        for (const auto& p : l.points) { pts.push_back(p.x); pts.push_back(p.y); pts.push_back(p.z); }
    writeArray(f, "Float64", "Points", 3, pts, false);
    f << "      </Points>\n      <Lines>\n";
    std::vector<int32_t> conn, offs;
    int32_t k = 0;
    for (const auto& l : lines) {
        for (size_t i = 0; i < l.points.size(); ++i) conn.push_back(k++);
        offs.push_back(k);
    }
    writeArray(f, "Int32", "connectivity", 1, conn, false);
    writeArray(f, "Int32", "offsets", 1, offs, false);
    f << "      </Lines>\n    </Piece>\n  </PolyData>\n</VTKFile>\n";
    // Имена линий — в комментарии (VTK не хранит строковые атрибуты ячеек в простом виде).
    f << "<!-- lines:";
    for (const auto& l : lines) f << " " << xmlEscape(l.name);
    f << " -->\n";
}

void writePvd(const std::vector<std::pair<std::string, double>>& ds, const std::string& path) {
    std::ofstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("PVD: не удалось записать " + path);
    f << "<?xml version=\"1.0\"?>\n<VTKFile type=\"Collection\" version=\"1.0\" byte_order=\"LittleEndian\">\n"
      << "  <Collection>\n";
    for (const auto& [file, t] : ds)
        f << "    <DataSet timestep=\"" << t << "\" group=\"\" part=\"0\" file=\"" << xmlEscape(file) << "\"/>\n";
    f << "  </Collection>\n</VTKFile>\n";
}

FieldMesh toFieldMesh(const SurfaceMesh& m, const std::string& name) {
    FieldMesh f;
    f.name = name;
    f.kind = FieldMesh::CellKind::Polygon;
    f.points = m.nodes;
    std::vector<double> group, area;
    for (size_t i = 0; i < m.faces.size(); ++i) {
        const auto& F = m.faces[i];
        f.cells.emplace_back(F.n.begin(), F.n.begin() + F.count());
        group.push_back(double(F.group));
    }
    f.cellScalars["group"] = std::move(group);
    return f;
}

FieldMesh toFieldMesh(const VolumeMesh& m, const std::string& name) {
    FieldMesh f;
    f.name = name;
    int dim = m.dimension();
    f.kind = dim == 3 ? FieldMesh::CellKind::Tetra : FieldMesh::CellKind::Polygon;
    f.points = m.nodes;
    std::vector<double> ent;
    for (const auto& e : m.elements) {
        if (e.dim != dim) continue;
        std::vector<int> c;
        for (auto n : e.nodes) c.push_back(int(n));
        f.cells.push_back(std::move(c));
        ent.push_back(e.entityTag);
    }
    f.cellScalars["entity"] = std::move(ent);
    return f;
}

// ---- чтение ASCII .vtu (наш собственный вывод) ----
namespace {
std::string attr(const std::string& tag, const std::string& key) {
    auto p = tag.find(key + "=\"");
    if (p == std::string::npos) return {};
    p += key.size() + 2;
    return tag.substr(p, tag.find('"', p) - p);
}
}  // namespace

FieldMesh readVtu(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("VTU: не удалось открыть " + path);
    std::string s((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
    FieldMesh fm;
    if (auto c = s.find("<!-- vtol-solver: "); c != std::string::npos) {
        c += 18;
        fm.name = s.substr(c, s.find(" -->", c) - c);
    }
    std::vector<int32_t> conn, offs;
    std::vector<int> types;
    std::string section;
    size_t pos = 0;
    while (true) {
        size_t t = s.find('<', pos);
        if (t == std::string::npos) break;
        size_t e = s.find('>', t);
        std::string tag = s.substr(t, e - t + 1);
        pos = e + 1;
        if (tag.rfind("<PointData", 0) == 0) section = "point";
        else if (tag.rfind("<CellData", 0) == 0) section = "cell";
        else if (tag.rfind("<Points", 0) == 0) section = "points";
        else if (tag.rfind("<Cells", 0) == 0) section = "cells";
        else if (tag.rfind("<DataArray", 0) == 0) {
            if (attr(tag, "format") != "ascii") throw std::runtime_error("VTU: читается только ASCII");
            size_t end = s.find("</DataArray>", pos);
            std::istringstream in(s.substr(pos, end - pos));
            pos = end;
            std::string name = attr(tag, "Name");
            int comps = attr(tag, "NumberOfComponents").empty() ? 1 : std::stoi(attr(tag, "NumberOfComponents"));
            std::vector<double> v;
            double d;
            while (in >> d) v.push_back(d);
            if (section == "points") {
                for (size_t i = 0; i + 2 < v.size(); i += 3) fm.points.push_back({v[i], v[i + 1], v[i + 2]});
            } else if (section == "cells") {
                if (name == "connectivity") for (double x : v) conn.push_back(int32_t(x));
                else if (name == "offsets") for (double x : v) offs.push_back(int32_t(x));
                else if (name == "types") for (double x : v) types.push_back(int(x));
            } else if (section == "point") {
                if (comps == 3) {
                    auto& vv = fm.pointVectors[name];
                    for (size_t i = 0; i + 2 < v.size(); i += 3) vv.push_back({v[i], v[i + 1], v[i + 2]});
                } else {
                    fm.pointScalars[name] = v;
                }
            } else if (section == "cell") {
                fm.cellScalars[name] = v;
            }
        }
    }
    int32_t prev = 0;
    for (int32_t o : offs) {
        fm.cells.emplace_back(conn.begin() + prev, conn.begin() + o);
        prev = o;
    }
    for (int t : types)
        if (t == 10 || t == 12 || t == 13 || t == 14) fm.kind = FieldMesh::CellKind::Tetra;
    return fm;
}

}  // namespace vtol::geom
