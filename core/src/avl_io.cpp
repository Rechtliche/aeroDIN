#include "vtol/core/avl_io.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

#include "vtol/geom/airfoil.hpp"
#include "vtol/geom/lattice.hpp"

namespace fs = std::filesystem;

namespace vtol::core {

namespace {

struct Lines {
    std::vector<std::string> v;
    std::vector<int> lineNo;
    size_t i = 0;
    std::string file;
    bool eof() const { return i >= v.size(); }
    const std::string& peek() const { return v[i]; }
    std::string next() {
        if (eof()) fail("неожиданный конец файла");
        return v[i++];
    }
    [[noreturn]] void fail(const std::string& m) const {
        int ln = i < lineNo.size() ? lineNo[i] : (lineNo.empty() ? 0 : lineNo.back());
        throw std::runtime_error("AVL " + file + ", строка " + std::to_string(ln) + ": " + m);
    }
};

Lines readLines(const std::string& path) {
    std::ifstream f(path);
    if (!f) throw std::runtime_error("AVL: не удалось открыть " + path);
    Lines L;
    L.file = fs::path(path).filename().string();
    std::string s;
    int n = 0;
    while (std::getline(f, s)) {
        ++n;
        if (!s.empty() && s.back() == '\r') s.pop_back();
        if (n == 1 && s.size() >= 3 && (unsigned char)s[0] == 0xEF) s = s.substr(3);  // BOM
        auto p = s.find_first_not_of(" \t");
        if (p == std::string::npos) continue;
        if (s[p] == '#' || s[p] == '!' || s[p] == '%') continue;
        // встроенный комментарий после '!' или '#'
        auto c = s.find_first_of("!#", p);
        std::string t = s.substr(p, c == std::string::npos ? std::string::npos : c - p);
        while (!t.empty() && (t.back() == ' ' || t.back() == '\t')) t.pop_back();
        if (t.empty()) continue;
        L.v.push_back(t);
        L.lineNo.push_back(n);
    }
    return L;
}

std::vector<double> numbers(const std::string& s, bool* allNumeric = nullptr) {
    std::istringstream in(s);
    std::vector<double> r;
    std::string tok;
    bool ok = true;
    while (in >> tok) {
        try {
            size_t used = 0;
            double d = std::stod(tok, &used);
            if (used != tok.size()) { ok = false; break; }
            r.push_back(d);
        } catch (...) {
            ok = false;
            break;
        }
    }
    if (allNumeric) *allNumeric = ok && !r.empty();
    return r;
}
bool isNumericLine(const std::string& s) {
    bool ok;
    numbers(s, &ok);
    return ok;
}
std::string key4(const std::string& s) {
    std::string k;
    for (char c : s) {
        if (std::isspace((unsigned char)c)) break;
        k += char(std::toupper((unsigned char)c));
    }
    return k.substr(0, 4);
}
std::vector<double> need(Lines& L, size_t n, const char* what) {
    std::string s = L.next();
    auto v = numbers(s);
    if (v.size() < n) {
        --L.i;
        L.fail(std::string("ожидалось ") + std::to_string(n) + " чисел: " + what);
    }
    return v;
}

struct RawControl {
    std::string name;
    double gain = 1, xhinge = 0.75;
    double sgn = 1;
};
struct RawSection {
    Vec3 le;
    double chord = 0, ainc = 0;
    Airfoil af;
    std::vector<RawControl> controls;
};

// BFIL/AFILE: координаты (имя в первой строке, затем пары)
std::vector<std::array<double, 2>> readCoordFile(const std::string& path, std::string* name) {
    std::ifstream f(path);
    if (!f) throw std::runtime_error("AVL: не найден файл " + path);
    std::vector<std::array<double, 2>> pts;
    std::string s;
    while (std::getline(f, s)) {
        if (!s.empty() && s.back() == '\r') s.pop_back();
        bool ok;
        auto v = numbers(s, &ok);
        if (ok && v.size() >= 2) pts.push_back({v[0], v[1]});
        else if (pts.empty() && name && name->empty()) {
            auto p = s.find_first_not_of(" \t");
            if (p != std::string::npos) *name = s.substr(p);
        }
    }
    return pts;
}

// Обвод тела -> станции. Если x верха и низа совпадают (наш экспорт) — станции ровно в этих x.
std::vector<BodyStation> stationsFromOutline(const std::vector<std::array<double, 2>>& pts, double sx, double sz) {
    std::vector<BodyStation> st;
    if (pts.size() < 4) return st;
    size_t ile = 0;
    for (size_t i = 1; i < pts.size(); ++i)
        if (pts[i][0] < pts[ile][0]) ile = i;
    std::vector<std::array<double, 2>> up(pts.begin(), pts.begin() + long(ile) + 1), lo(pts.begin() + long(ile), pts.end());
    std::reverse(up.begin(), up.end());  // по возрастанию x
    auto interp = [](const std::vector<std::array<double, 2>>& side, double x) {
        if (x <= side.front()[0]) return side.front()[1];
        if (x >= side.back()[0]) return side.back()[1];
        for (size_t i = 1; i < side.size(); ++i)
            if (side[i][0] >= x) {
                double t = (x - side[i - 1][0]) / std::max(1e-15, side[i][0] - side[i - 1][0]);
                return side[i - 1][1] + t * (side[i][1] - side[i - 1][1]);
            }
        return side.back()[1];
    };
    std::vector<double> xs;
    bool same = up.size() == lo.size();
    for (size_t i = 0; same && i < up.size(); ++i) same = std::fabs(up[i][0] - lo[i][0]) < 1e-9;
    if (same) {
        for (auto& p : up) xs.push_back(p[0]);
    } else {
        double x0 = pts[ile][0], x1 = std::min(up.back()[0], lo.back()[0]);
        int n = 40;
        for (int i = 0; i <= n; ++i) xs.push_back(x0 + (x1 - x0) * 0.5 * (1 - std::cos(vtol::kPi * i / n)));
    }
    for (double x : xs) {
        double zu = interp(up, x) * sz, zl = interp(lo, x) * sz;
        if (zu < zl) std::swap(zu, zl);
        double r = 0.5 * (zu - zl);
        st.push_back({x * sx, r, zu, zl, r * (2 - std::sqrt(2.0))});
    }
    return st;
}

}  // namespace

AvlImport readAvl(const std::string& path) {
    Lines L = readLines(path);
    std::string base = fs::path(path).parent_path().string();
    AvlImport out;
    Aircraft& ac = out.aircraft;
    if (L.eof()) L.fail("пустой файл");
    out.header.title = L.next();
    ac.name = out.header.title;
    out.header.mach = need(L, 1, "Mach")[0];
    {
        auto v = need(L, 3, "IYsym IZsym Zsym");
        out.header.iysym = int(v[0]);
        out.header.izsym = int(v[1]);
        out.header.zsym = v[2];
        if (out.header.iysym != 0)
            out.warnings.push_back("IYsym != 0: поверхность симметрии y = 0 не моделируется, используйте YDUPLICATE");
    }
    {
        auto v = need(L, 3, "Sref Cref Bref");
        ac.refArea = v[0]; ac.refChord = v[1]; ac.refSpan = v[2];
    }
    {
        auto v = need(L, 3, "Xref Yref Zref");
        ac.refPoint = {v[0], v[1], v[2]};
    }
    if (!L.eof() && isNumericLine(L.peek())) out.header.cdp = numbers(L.next())[0];

    while (!L.eof()) {
        std::string k = key4(L.next());
        if (k == "SURF") {
            LiftingSurface s;
            s.id = L.next();
            s.mirrorY = false;
            need(L, 1, "Nchord Cspace [Nspan Sspace]");
            double angle = 0;
            Vec3 scale{1, 1, 1}, tr{};
            std::vector<RawSection> secs;
            while (!L.eof()) {
                std::string kk = key4(L.peek());
                if (kk == "SURF" || kk == "BODY") break;
                L.next();
                if (kk == "YDUP") {
                    double y = need(L, 1, "YDUPLICATE")[0];
                    if (std::fabs(y) > 1e-12) out.warnings.push_back(s.id + ": YDUPLICATE " + std::to_string(y) + " != 0 — отражение относительно y = 0");
                    s.mirrorY = true;
                } else if (kk == "ANGL") {
                    angle = need(L, 1, "ANGLE")[0];
                } else if (kk == "SCAL") {
                    auto v = need(L, 3, "SCALE");
                    scale = {v[0], v[1], v[2]};
                } else if (kk == "TRAN") {
                    auto v = need(L, 3, "TRANSLATE");
                    tr = {v[0], v[1], v[2]};
                } else if (kk == "SECT") {
                    auto v = need(L, 5, "Xle Yle Zle Chord Ainc");
                    RawSection r;
                    r.le = {v[0], v[1], v[2]};
                    r.chord = v[3];
                    r.ainc = v[4];
                    r.af.name = "NACA 0012";  // AVL по умолчанию — плоская пластина; ставим тонкий симметричный
                    r.af.xy.clear();
                    secs.push_back(r);
                } else if (kk == "NACA") {
                    if (secs.empty()) L.fail("NACA до SECTION");
                    std::string d = L.next();
                    std::string digits;
                    for (char c : d)
                        if (std::isdigit((unsigned char)c)) digits += c;
                        else if (!digits.empty()) break;
                    if (digits.size() != 4 && digits.size() != 5) L.fail("NACA: ожидалось 4 или 5 цифр");
                    secs.back().af = {"NACA " + digits, {}, {}};
                } else if (kk == "AFIL" || kk == "AFILE") {
                    if (secs.empty()) L.fail("AFILE до SECTION");
                    std::string fn = L.next();
                    if (fn.size() > 1 && fn.front() == '"') fn = fn.substr(1, fn.find('"', 1) - 1);
                    auto shape = geom::AirfoilShape::loadDat((fs::path(base) / fn).string());
                    secs.back().af = shape.toContract();
                } else if (kk == "AIRF") {
                    if (secs.empty()) L.fail("AIRFOIL до SECTION");
                    Airfoil a;
                    a.name = "AVL inline";
                    while (!L.eof() && isNumericLine(L.peek())) {
                        auto v = numbers(L.next());
                        if (v.size() >= 2) a.xy.push_back({v[0], v[1]});
                    }
                    secs.back().af = a;
                } else if (kk == "CONT") {
                    if (secs.empty()) L.fail("CONTROL до SECTION");
                    std::string s2 = L.next();
                    std::istringstream in(s2);
                    RawControl c;
                    double hx, hy, hz;
                    if (!(in >> c.name >> c.gain >> c.xhinge >> hx >> hy >> hz >> c.sgn)) {
                        --L.i;
                        L.fail("CONTROL: name gain Xhinge XYZhvec SgnDup");
                    }
                    if (std::fabs(hx) + std::fabs(hy) + std::fabs(hz) > 0)
                        out.warnings.push_back(s.id + "/" + c.name + ": задан вектор шарнира — используется линия шарнира по хорде");
                    // AVL: Xhinge < 0 — руль у передней кромки (0…|Xhinge| хорды). В контракте только рули
                    // у задней кромки (hingeChordFrac…1), поэтому такой файл не читаем молча неверно.
                    if (c.xhinge < 0) {
                        --L.i;
                        L.fail("CONTROL " + c.name + ": Xhinge < 0 — руль у передней кромки (0…" + std::to_string(-c.xhinge) +
                               " хорды) не поддерживается: в контракте только рули у задней кромки");
                    }
                    // Xhinge = 0 — цельноповоротная поверхность (вся хорда), в контракте hingeChordFrac = 0.
                    if (!(c.xhinge >= 0 && c.xhinge < 1)) {
                        --L.i;
                        L.fail("CONTROL " + c.name + ": Xhinge должен быть в [0, 1)");
                    }
                    secs.back().controls.push_back(c);
                } else if (kk == "COMP" || kk == "INDE" || kk == "CLAF") {
                    L.next();
                    out.warnings.push_back(s.id + ": " + kk + " пропущен");
                } else if (kk == "CDCL") {
                    L.next();
                    out.warnings.push_back(s.id + ": CDCL (вязкая поляра) пропущен — у нас поляры считает физика");
                } else if (kk == "DESI") {
                    L.next();
                } else if (kk == "NOWA" || kk == "NOAL" || kk == "NOLO") {
                    out.warnings.push_back(s.id + ": " + kk + " пропущен");
                } else if (isNumericLine(L.v[L.i - 1])) {
                    // числа Nspan/Sspace после SECTION на отдельной строке — пропуск
                } else {
                    --L.i;
                    L.fail("неизвестный ключ \"" + L.peek() + "\"");
                }
            }
            if (secs.size() < 2) L.fail("поверхность " + s.id + ": меньше двух SECTION");
            for (const auto& r : secs) {
                WingSection w;
                w.leadingEdge = {r.le.x * scale.x + tr.x, r.le.y * scale.y + tr.y, r.le.z * scale.z + tr.z};
                w.chord = r.chord * scale.x;
                w.incidenceDeg = r.ainc + angle;
                w.airfoil = r.af;
                s.sections.push_back(w);
            }
            // Рули: непрерывные участки сечений с одним именем
            geom::SpanParam sp = geom::spanParam(s);
            std::vector<double> eta{0};
            double acc = 0;
            for (double l : sp.segLength) { acc += l; eta.push_back(sp.total > 0 ? acc / sp.total : 0); }
            std::map<std::string, ControlSurface> merged;
            std::vector<std::string> order;
            std::set<std::string> names;
            for (const auto& r : secs)
                for (const auto& c : r.controls) names.insert(c.name);
            for (const auto& nm : names) {
                size_t first = secs.size(), last = 0;
                RawControl rc;
                for (size_t i = 0; i < secs.size(); ++i)
                    for (const auto& c : secs[i].controls)
                        if (c.name == nm) { first = std::min(first, i); last = std::max(last, i); rc = c; }
                if (first == last) {
                    out.warnings.push_back(s.id + "/" + nm + ": CONTROL только в одном сечении — руль нулевого размаха пропущен");
                    continue;
                }
                std::string root = nm;
                bool isSym = false, isAnti = false;
                if (root.size() > 4 && root.compare(root.size() - 4, 4, "_sym") == 0) { root.resize(root.size() - 4); isSym = true; }
                else if (root.size() > 5 && root.compare(root.size() - 5, 5, "_anti") == 0) { root.resize(root.size() - 5); isAnti = true; }
                auto it = merged.find(root);
                if (it == merged.end()) {
                    ControlSurface c;
                    c.name = root;
                    c.hingeChordFrac = rc.xhinge;
                    c.etaStart = eta[first];
                    c.etaEnd = eta[last];
                    c.gainSym = 0;
                    c.gainAnti = 0;
                    it = merged.emplace(root, c).first;
                    order.push_back(root);
                }
                bool sym = isSym || (!isAnti && rc.sgn > 0);
                if (sym) it->second.gainSym = rc.gain;
                else it->second.gainAnti = rc.gain;
            }
            for (const auto& nm : order) s.controls.push_back(merged[nm]);
            ac.surfaces.push_back(s);
        } else if (k == "BODY") {
            Body b;
            b.id = L.next();
            need(L, 1, "Nbody Bspace");
            Vec3 scale{1, 1, 1}, tr{};
            std::string bfil;
            while (!L.eof()) {
                std::string kk = key4(L.peek());
                if (kk == "SURF" || kk == "BODY") break;
                L.next();
                if (kk == "YDUP") { need(L, 1, "YDUPLICATE"); b.mirrorY = true; }
                else if (kk == "SCAL") { auto v = need(L, 3, "SCALE"); scale = {v[0], v[1], v[2]}; }
                else if (kk == "TRAN") { auto v = need(L, 3, "TRANSLATE"); tr = {v[0], v[1], v[2]}; }
                else if (kk == "BFIL") {
                    bfil = L.next();
                    if (bfil.size() > 1 && bfil.front() == '"') bfil = bfil.substr(1, bfil.find('"', 1) - 1);
                } else { --L.i; L.fail("неизвестный ключ в BODY: \"" + L.peek() + "\""); }
            }
            b.origin = tr;
            if (!bfil.empty()) {
                std::string nm;
                auto pts = readCoordFile((fs::path(base) / bfil).string(), &nm);
                b.stations = stationsFromOutline(pts, scale.x, scale.z);
            } else {
                out.warnings.push_back("тело " + b.id + " без BFIL — пропущено");
                continue;
            }
            ac.bodies.push_back(b);
        } else {
            --L.i;
            L.fail("ожидалось SURFACE или BODY, а получено \"" + L.peek() + "\"");
        }
    }
    // Массы рядом: <stem>.mass или vtol.mass в той же папке
    fs::path massPath = fs::path(path).replace_extension(".mass");
    if (!fs::exists(massPath)) {
        fs::path alt = fs::path(base) / "vtol.mass";
        if (fs::exists(alt)) massPath = alt;
    }
    if (fs::exists(massPath)) {
        ac.masses = readAvlMass(massPath.string());
        out.warnings.push_back("массы взяты из " + massPath.filename().string());
    }
    return out;
}

std::vector<MassItem> readAvlMass(const std::string& path) {
    std::ifstream f(path);
    if (!f) throw std::runtime_error("AVL mass: не удалось открыть " + path);
    double Lu = 1, Mu = 1;
    std::vector<double> mul(10, 1.0), add(10, 0.0);
    std::vector<MassItem> out;
    std::string s;
    int n = 0;
    while (std::getline(f, s)) {
        ++n;
        if (!s.empty() && s.back() == '\r') s.pop_back();
        std::string name;
        if (auto c = s.find('!'); c != std::string::npos) {
            name = s.substr(c + 1);
            auto a = name.find_first_not_of(" \t");
            name = a == std::string::npos ? "" : name.substr(a);
            s = s.substr(0, c);
        }
        if (auto c = s.find('#'); c != std::string::npos) s = s.substr(0, c);
        auto p = s.find_first_not_of(" \t");
        if (p == std::string::npos) continue;
        s = s.substr(p);
        auto eq = s.find('=');
        if (eq != std::string::npos) {
            std::string key = s.substr(0, eq);
            key.erase(key.find_last_not_of(" \t") + 1);
            double v = 0;
            try { v = std::stod(s.substr(eq + 1)); } catch (...) {}
            if (key == "Lunit") Lu = v;
            else if (key == "Munit") Mu = v;
            continue;  // Tunit, g, rho — нам не нужны
        }
        if (s[0] == '*' || s[0] == '+') {
            auto v = numbers(s.substr(1));
            for (size_t i = 0; i < v.size() && i < 10; ++i) (s[0] == '*' ? mul : add)[i] = v[i];
            continue;
        }
        bool ok;
        auto v = numbers(s, &ok);
        if (!ok || v.size() < 4)
            throw std::runtime_error("AVL mass " + fs::path(path).filename().string() + ", строка " + std::to_string(n) +
                                     ": ожидалось «mass x y z [Ixx Iyy Izz]»");
        v.resize(10, 0.0);
        for (size_t i = 0; i < 10; ++i) v[i] = v[i] * mul[i] + add[i];
        MassItem m;
        m.name = name.empty() ? "mass_" + std::to_string(n) : name;
        m.mass = v[0] * Mu;
        m.position = Vec3{v[1], v[2], v[3]} * Lu;
        m.group = "avl";
        double I2 = Mu * Lu * Lu;
        if (v[4] != 0 || v[5] != 0 || v[6] != 0 || v[7] != 0 || v[8] != 0 || v[9] != 0) {
            // AVL: Ixy, Ixz, Iyz — интегралы ∫xy dm (знак как в AVL: тензор = [Ixx −Ixy −Ixz; ...])
            Mat3 I{{{v[4] * I2, -v[7] * I2, -v[8] * I2}, {-v[7] * I2, v[5] * I2, -v[9] * I2}, {-v[8] * I2, -v[9] * I2, v[6] * I2}}};
            m.inertiaOwn = I;
        }
        out.push_back(m);
    }
    return out;
}

void writeAvlMass(const std::vector<MassItem>& masses, const std::string& path) {
    std::ofstream f(path);
    if (!f) throw std::runtime_error("AVL mass: не удалось записать " + path);
    f << "# vtol-solver: массы для AVL\nLunit = 1.0 m\nMunit = 1.0 kg\nTunit = 1.0 s\ng = 9.81\nrho = 1.225\n";
    f << "#  mass   x     y     z    Ixx Iyy Izz Ixy Ixz Iyz\n";
    f.precision(8);
    for (const auto& m : masses) {
        Mat3 I = m.inertiaOwn ? *m.inertiaOwn : Mat3{};
        for (int k = 0; k < std::max(1, m.count); ++k)
            f << m.mass << " " << m.position.x << " " << m.position.y << " " << m.position.z << " " << I[0][0] << " "
              << I[1][1] << " " << I[2][2] << " " << -I[0][1] << " " << -I[0][2] << " " << -I[1][2] << "  ! " << m.name << "\n";
    }
}

void writeAvl(const Aircraft& ac, const std::string& path, const AvlHeader& h) {
    std::ofstream f(path);
    if (!f) throw std::runtime_error("AVL: не удалось записать " + path);
    f.precision(9);
    fs::path pp(path);
    std::string stem = pp.stem().string();
    f << (h.title.empty() ? (ac.name.empty() ? "vtol-solver" : ac.name) : h.title) << "\n";
    f << "#Mach\n" << h.mach << "\n#IYsym IZsym Zsym\n" << h.iysym << " " << h.izsym << " " << h.zsym << "\n";
    f << "#Sref Cref Bref\n" << ac.refArea << " " << ac.refChord << " " << ac.refSpan << "\n";
    f << "#Xref Yref Zref\n" << ac.refPoint.x << " " << ac.refPoint.y << " " << ac.refPoint.z << "\n";
    f << "#CDp\n" << h.cdp << "\n";
    for (const auto& s : ac.surfaces) {
        if (s.sections.size() < 2) continue;
        f << "#==========================================================\nSURFACE\n" << s.id << "\n";
        f << "#Nchord Cspace Nspan Sspace\n12 1.0 " << (s.mirrorY ? 30 : 20) << " " << (s.mirrorY ? -2.0 : 1.0) << "\n";
        if (s.mirrorY) f << "YDUPLICATE\n0.0\n";
        // Узлы по размаху: сечения + границы рулей
        geom::SpanParam sp = geom::spanParam(s);
        std::vector<double> secEta{0};
        double acc = 0;
        for (double l : sp.segLength) { acc += l; secEta.push_back(acc / sp.total); }
        std::vector<double> etas = secEta;
        for (const auto& c : s.controls) { etas.push_back(std::clamp(c.etaStart, 0.0, 1.0)); etas.push_back(std::clamp(c.etaEnd, 0.0, 1.0)); }
        std::sort(etas.begin(), etas.end());
        etas.erase(std::unique(etas.begin(), etas.end(), [](double a, double b) { return std::fabs(a - b) < 1e-9; }), etas.end());
        for (double e : etas) {
            size_t seg = 0;
            while (seg + 2 < secEta.size() && e > secEta[seg + 1] + 1e-12) ++seg;
            double t = std::clamp((e - secEta[seg]) / (secEta[seg + 1] - secEta[seg]), 0.0, 1.0);
            const auto& A = s.sections[seg];
            const auto& B = s.sections[seg + 1];
            Vec3 le = A.leadingEdge + (B.leadingEdge - A.leadingEdge) * t;
            double c = A.chord + (B.chord - A.chord) * t, inc = A.incidenceDeg + (B.incidenceDeg - A.incidenceDeg) * t;
            const Airfoil& af = (t < 0.5 ? A : B).airfoil;
            f << "#----------------------------\nSECTION\n#Xle Yle Zle Chord Ainc\n"
              << le.x << " " << le.y << " " << le.z << " " << c << " " << inc << "\n";
            std::string digits;
            for (char ch : af.name) if (std::isdigit((unsigned char)ch)) digits += ch;
            if (af.xy.empty() && (digits.size() == 4 || digits.size() == 5)) {
                f << "NACA\n" << digits << "\n";
            } else if (!af.xy.empty()) {
                f << "AIRFOIL\n";
                for (const auto& p : af.xy) f << p[0] << " " << p[1] << "\n";
            }
            for (const auto& cs : s.controls) {
                if (e < cs.etaStart - 1e-9 || e > cs.etaEnd + 1e-9) continue;
                bool both = cs.gainSym != 0 && cs.gainAnti != 0;
                if (cs.gainSym != 0)
                    f << "CONTROL\n" << cs.name << (both ? "_sym" : "") << " " << cs.gainSym << " " << cs.hingeChordFrac << " 0 0 0 1\n";
                if (cs.gainAnti != 0)
                    f << "CONTROL\n" << cs.name << (both ? "_anti" : "") << " " << cs.gainAnti << " " << cs.hingeChordFrac << " 0 0 0 -1\n";
            }
        }
    }
    for (const auto& b : ac.bodies) {
        if (b.stations.size() < 2) continue;
        std::string fn = stem + "_" + b.id + ".dat";
        {
            std::ofstream bf((pp.parent_path() / fn).string());
            if (!bf) throw std::runtime_error("AVL: не удалось записать " + fn);
            bf.precision(9);
            bf << b.id << "\n";
            for (auto it = b.stations.rbegin(); it != b.stations.rend(); ++it) bf << it->x << " " << it->zTop << "\n";
            for (size_t i = 1; i < b.stations.size(); ++i) bf << b.stations[i].x << " " << b.stations[i].zBottom << "\n";
        }
        f << "#==========================================================\nBODY\n" << b.id << "\n20 1.0\n";
        if (b.mirrorY) f << "YDUPLICATE\n0.0\n";
        f << "TRANSLATE\n" << b.origin.x << " " << b.origin.y << " " << b.origin.z << "\nBFIL\n" << fn << "\n";
    }
}

}  // namespace vtol::core
