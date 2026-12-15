#include "vtol/geom/stl.hpp"

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace vtol::geom {

namespace {
float readF32(const char* p) {
    float f;
    std::memcpy(&f, p, 4);  // STL — little-endian, как x86/ARM Windows
    return f;
}
uint32_t readU32(const char* p) {
    uint32_t v;
    std::memcpy(&v, p, 4);
    return v;
}
}  // namespace

SurfaceMesh readStl(const std::string& path, const StlReadOptions& opt, StlInfo* info) {
    std::ifstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("STL: не удалось открыть " + path);
    std::string data((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
    StlInfo inf;
    SurfaceMesh m;
    m.groupNames = {opt.group};

    bool binary = false;
    if (data.size() >= 84) {
        uint32_t n = readU32(data.data() + 80);
        // Двоичный, если размер сходится (заголовок может начинаться со "solid" — так пишет SolidWorks).
        binary = (84ull + 50ull * n == data.size());
    }
    if (binary) {
        inf.binary = true;
        inf.header.assign(data.data(), 80);
        while (!inf.header.empty() && (inf.header.back() == ' ' || inf.header.back() == '\0'))
            inf.header.pop_back();
        uint32_t n = readU32(data.data() + 80);
        m.nodes.reserve(size_t(n) * 3);
        m.faces.reserve(n);
        const char* p = data.data() + 84;
        for (uint32_t i = 0; i < n; ++i, p += 50) {
            int idx[3];
            for (int k = 0; k < 3; ++k) {
                const char* q = p + 12 + 12 * k;
                idx[k] = m.addNode({readF32(q), readF32(q + 4), readF32(q + 8)});
            }
            m.addTri(idx[0], idx[1], idx[2]);
        }
    } else {
        if (data.rfind("solid", 0) != 0 && data.find("facet") == std::string::npos)
            throw std::runtime_error("STL: файл не похож ни на двоичный, ни на ASCII STL: " + path);
        std::istringstream in(data);
        std::string tok;
        std::vector<int> loop;
        in >> tok;  // solid
        std::getline(in, inf.header);
        while (in >> tok) {
            if (tok == "vertex") {
                double x, y, z;
                if (!(in >> x >> y >> z)) throw std::runtime_error("STL ASCII: плохая вершина");
                loop.push_back(m.addNode({x, y, z}));
            } else if (tok == "endloop") {
                for (size_t k = 1; k + 1 < loop.size(); ++k) m.addTri(loop[0], loop[k], loop[k + 1]);
                loop.clear();
            }
        }
    }
    inf.triangles = m.faces.size();
    inf.nodesBeforeMerge = m.nodes.size();
    if (m.faces.empty()) throw std::runtime_error("STL: нет треугольников в " + path);

    double scale = opt.scale;
    BoundingBox bb = m.bounds();
    Vec3 sz = bb.size();
    double extent = std::max({sz.x, sz.y, sz.z});
    if (opt.unitsAuto && opt.scale == 1.0 && extent > 20.0) scale = 0.001;
    if (scale != 1.0) m.scale(scale);
    inf.appliedScale = scale;

    double tol = opt.mergeTolerance;
    if (tol < 0) tol = 1e-6 * extent * scale;
    if (tol > 0) m.mergeNodes(tol);
    inf.topology = m.topology();
    if (info) *info = inf;
    return m;
}

void writeStl(const SurfaceMesh& mIn, const std::string& path, double scale, const std::string& header) {
    SurfaceMesh m = mIn.triangulated();
    std::ofstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("STL: не удалось записать " + path);
    char hdr[80] = {};
    std::memcpy(hdr, header.data(), std::min<size_t>(header.size(), 80));
    f.write(hdr, 80);
    uint32_t n = uint32_t(m.faces.size());
    f.write(reinterpret_cast<const char*>(&n), 4);
    for (size_t i = 0; i < m.faces.size(); ++i) {
        float buf[12];
        Vec3 nn = m.faceNormal(i);
        buf[0] = float(nn.x); buf[1] = float(nn.y); buf[2] = float(nn.z);
        for (int k = 0; k < 3; ++k) {
            const Vec3& p = m.nodes[size_t(m.faces[i].n[k])];
            buf[3 + 3 * k] = float(p.x * scale);
            buf[4 + 3 * k] = float(p.y * scale);
            buf[5 + 3 * k] = float(p.z * scale);
        }
        f.write(reinterpret_cast<const char*>(buf), 48);
        uint16_t attr = 0;
        f.write(reinterpret_cast<const char*>(&attr), 2);
    }
}

}  // namespace vtol::geom
