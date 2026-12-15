#include "vtol/geom/mesh.hpp"

#include <algorithm>
#include <cmath>
#include <unordered_map>

namespace vtol::geom {

void BoundingBox::add(const Vec3& p) {
    min = {std::min(min.x, p.x), std::min(min.y, p.y), std::min(min.z, p.z)};
    max = {std::max(max.x, p.x), std::max(max.y, p.y), std::max(max.z, p.z)};
}

int SurfaceMesh::addGroup(const std::string& name) {
    for (size_t i = 0; i < groupNames.size(); ++i)
        if (groupNames[i] == name) return int(i);
    groupNames.push_back(name);
    return int(groupNames.size()) - 1;
}

void SurfaceMesh::append(const SurfaceMesh& o) {
    int base = int(nodes.size());
    nodes.insert(nodes.end(), o.nodes.begin(), o.nodes.end());
    std::vector<int> gmap(o.groupNames.size());
    for (size_t g = 0; g < o.groupNames.size(); ++g) gmap[g] = addGroup(o.groupNames[g]);
    for (auto f : o.faces) {
        for (auto& i : f.n)
            if (i >= 0) i += base;
        f.group = gmap[size_t(f.group)];
        faces.push_back(f);
    }
}

Vec3 SurfaceMesh::faceCentroid(size_t f) const {
    const auto& F = faces[f];
    Vec3 c;
    for (int k = 0; k < F.count(); ++k) c += nodes[size_t(F.n[k])];
    return c / F.count();
}

// Векторная площадь (половина суммы векторных произведений) — работает и для неплоских quad.
static Vec3 vectorArea(const SurfaceMesh& m, const SurfaceMesh::Face& F) {
    if (F.isQuad()) {
        const Vec3 &a = m.nodes[size_t(F.n[0])], &b = m.nodes[size_t(F.n[1])], &c = m.nodes[size_t(F.n[2])],
                   &d = m.nodes[size_t(F.n[3])];
        return cross(c - a, d - b) * 0.5;
    }
    const Vec3 &a = m.nodes[size_t(F.n[0])], &b = m.nodes[size_t(F.n[1])], &c = m.nodes[size_t(F.n[2])];
    return cross(b - a, c - a) * 0.5;
}

Vec3 SurfaceMesh::faceNormal(size_t f) const { return normalized(vectorArea(*this, faces[f])); }
double SurfaceMesh::faceArea(size_t f) const { return norm(vectorArea(*this, faces[f])); }
double SurfaceMesh::totalArea() const {
    double a = 0;
    for (size_t f = 0; f < faces.size(); ++f) a += faceArea(f);
    return a;
}
double SurfaceMesh::signedVolume() const {
    double v = 0;
    for (const auto& F : faces) {
        const Vec3& a = nodes[size_t(F.n[0])];
        for (int k = 1; k + 1 < F.count(); ++k)
            v += dot(a, cross(nodes[size_t(F.n[k])], nodes[size_t(F.n[k + 1])]));
    }
    return v / 6.0;
}
BoundingBox SurfaceMesh::bounds() const {
    BoundingBox b;
    for (const auto& p : nodes) b.add(p);
    return b;
}
void SurfaceMesh::transform(const Transform& T) {
    for (auto& p : nodes) p = T.apply(p);
}
void SurfaceMesh::scale(double s) {
    for (auto& p : nodes) p *= s;
}

size_t SurfaceMesh::mergeNodes(double tol) {
    if (nodes.empty()) return 0;
    if (tol <= 0) tol = 1e-9;
    struct Key {
        int64_t x, y, z;
        bool operator==(const Key&) const = default;
    };
    struct H {
        size_t operator()(const Key& k) const {
            return size_t(k.x * 73856093LL ^ k.y * 19349663LL ^ k.z * 83492791LL);
        }
    };
    auto key = [tol](const Vec3& p) {
        return Key{int64_t(std::floor(p.x / tol)), int64_t(std::floor(p.y / tol)), int64_t(std::floor(p.z / tol))};
    };
    std::unordered_map<Key, std::vector<int>, H> grid;
    grid.reserve(nodes.size());
    std::vector<int> remap(nodes.size());
    std::vector<Vec3> out;
    out.reserve(nodes.size() / 4);
    for (size_t i = 0; i < nodes.size(); ++i) {
        const Vec3& p = nodes[i];
        Key k = key(p);
        int found = -1;
        for (int dx = -1; dx <= 1 && found < 0; ++dx)
            for (int dy = -1; dy <= 1 && found < 0; ++dy)
                for (int dz = -1; dz <= 1 && found < 0; ++dz) {
                    auto it = grid.find({k.x + dx, k.y + dy, k.z + dz});
                    if (it == grid.end()) continue;
                    for (int j : it->second)
                        if (norm(out[size_t(j)] - p) <= tol) { found = j; break; }
                }
        if (found < 0) {
            found = int(out.size());
            out.push_back(p);
            grid[k].push_back(found);
        }
        remap[i] = found;
    }
    size_t merged = nodes.size() - out.size();
    nodes = std::move(out);
    for (auto& F : faces)
        for (auto& n : F.n)
            if (n >= 0) n = remap[size_t(n)];
    removeDegenerate(0);
    return merged;
}

size_t SurfaceMesh::removeDegenerate(double areaTol) {
    size_t before = faces.size();
    std::erase_if(faces, [&](const Face& F) {
        // число различных узлов грани (без сортировки — GCC 13 -O3 даёт ложное -Warray-bounds)
        const int n = F.count();
        int distinct = 0;
        for (int a = 0; a < n; ++a) {
            bool seen = false;
            for (int b = 0; b < a; ++b) seen = seen || (F.n[size_t(a)] == F.n[size_t(b)]);
            if (!seen) ++distinct;
        }
        if (distinct < 3) return true;
        return norm(vectorArea(*this, F)) <= areaTol;
    });
    // quad с повторяющимся узлом -> tri
    for (auto& F : faces) {
        if (!F.isQuad()) continue;
        for (int k = 0; k < 4; ++k)
            if (F.n[k] == F.n[(k + 1) % 4]) {
                std::array<int32_t, 4> t{-1, -1, -1, -1};
                int j = 0;
                for (int m = 0; m < 4; ++m)
                    if (m != k) t[j++] = F.n[m];
                F.n = t;
                break;
            }
    }
    return before - faces.size();
}

SurfaceMesh::Topology SurfaceMesh::topology() const {
    std::unordered_map<uint64_t, int> edges;
    edges.reserve(faces.size() * 2);
    for (const auto& F : faces)
        for (int k = 0; k < F.count(); ++k) {
            uint64_t a = uint32_t(F.n[k]), b = uint32_t(F.n[(k + 1) % F.count()]);
            if (a > b) std::swap(a, b);
            ++edges[(a << 32) | b];
        }
    Topology t;
    t.edges = edges.size();
    for (const auto& [e, c] : edges) {
        if (c == 1) ++t.boundaryEdges;
        else if (c > 2) ++t.nonManifoldEdges;
    }
    return t;
}

SurfaceMesh SurfaceMesh::triangulated() const {
    SurfaceMesh m;
    m.nodes = nodes;
    m.groupNames = groupNames;
    for (const auto& F : faces) {
        if (!F.isQuad()) { m.faces.push_back(F); continue; }
        m.addTri(F.n[0], F.n[1], F.n[2], F.group);
        m.addTri(F.n[0], F.n[2], F.n[3], F.group);
    }
    return m;
}

double VortexLattice::referenceArea() const {
    double a = 0;
    for (const auto& p : panels) a += p.area;
    return a;
}

SurfaceMesh VortexLattice::toSurfaceMesh() const {
    SurfaceMesh m;
    m.groupNames.clear();
    for (const auto& s : surfaceNames) m.groupNames.push_back(s);
    if (m.groupNames.empty()) m.groupNames.push_back("lattice");
    for (const auto& p : panels) {
        int a = m.addNode(p.corners[0]), b = m.addNode(p.corners[1]), c = m.addNode(p.corners[2]),
            d = m.addNode(p.corners[3]);
        // corners: LEвн, LEвнеш, TEвнеш, TEвн. Обход a-d-c-b даёт нормаль «вверх» при размахе вдоль +y
        m.addQuad(a, d, c, b, std::min<int>(p.surface, int(m.groupNames.size()) - 1));
    }
    return m;
}

int VolumeMesh::dimension() const {
    int d = 0;
    for (const auto& e : elements) d = std::max(d, e.dim);
    return d;
}
size_t VolumeMesh::countOfDim(int dim) const {
    return size_t(std::count_if(elements.begin(), elements.end(), [dim](const Element& e) { return e.dim == dim; }));
}

}  // namespace vtol::geom
