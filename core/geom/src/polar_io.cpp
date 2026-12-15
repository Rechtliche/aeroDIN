#include "vtol/geom/polar_io.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace vtol::geom {

namespace {

std::string lower(std::string s) {
    for (auto& c : s) c = char(std::tolower(static_cast<unsigned char>(c)));
    return s;
}

std::string trim(const std::string& s) {
    size_t a = 0, b = s.size();
    while (a < b && std::isspace(static_cast<unsigned char>(s[a]))) ++a;
    while (b > a && std::isspace(static_cast<unsigned char>(s[b - 1]))) --b;
    return s.substr(a, b - a);
}

bool toNumber(const std::string& t, double& v) {
    std::string s = trim(t);
    if (s.empty()) return false;
    try {
        size_t n = 0;
        v = std::stod(s, &n);
        return n == s.size();
    } catch (...) {
        return false;
    }
}

std::vector<std::string> splitWs(const std::string& line) {
    std::istringstream is(line);
    std::vector<std::string> out;
    std::string t;
    while (is >> t) out.push_back(t);
    return out;
}

std::vector<std::string> splitCsv(const std::string& line) {
    char d = ',';
    if (line.find(',') == std::string::npos) d = line.find(';') != std::string::npos ? ';' : '\t';
    std::vector<std::string> out;
    std::string cur;
    for (char c : line) {
        if (c == d) { out.push_back(trim(cur)); cur.clear(); }
        else cur += c;
    }
    out.push_back(trim(cur));
    return out;
}

std::vector<std::string> readLines(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("поляра: не открыть файл " + path);
    std::vector<std::string> lines;
    std::string l;
    while (std::getline(f, l)) {
        if (!l.empty() && l.back() == '\r') l.pop_back();
        lines.push_back(l);
    }
    if (!lines.empty() && lines[0].rfind("\xEF\xBB\xBF", 0) == 0) lines[0].erase(0, 3);
    return lines;
}

// "Re =     0.400 e 6" -> 4e5; "Mach =   0.000" -> 0
bool headerValue(const std::string& line, const std::string& key, double& v) {
    size_t p = line.find(key);
    if (p == std::string::npos) return false;
    p = line.find('=', p + key.size());
    if (p == std::string::npos) return false;
    auto tok = splitWs(line.substr(p + 1));
    if (tok.empty() || !toNumber(tok[0], v)) return false;
    if (tok.size() >= 3 && lower(tok[1]) == "e") {
        double ex;
        if (toNumber(tok[2], ex)) v *= std::pow(10.0, ex);
    }
    return true;
}

std::string at(const std::string& path, size_t line) { return path + ":" + std::to_string(line + 1); }

}  // namespace

void normalizePolarRows(std::vector<std::array<double, 4>>& rows, const std::string& where) {
    for (size_t i = 0; i < rows.size(); ++i) {
        for (double v : rows[i])
            if (!std::isfinite(v)) throw std::runtime_error(where + ": строка " + std::to_string(i + 1) + ": не число");
        if (!(rows[i][2] > 0)) throw std::runtime_error(where + ": строка " + std::to_string(i + 1) + ": cd должен быть > 0");
    }
    std::stable_sort(rows.begin(), rows.end(), [](const auto& a, const auto& b) { return a[0] < b[0]; });
    std::vector<std::array<double, 4>> u;
    for (const auto& r : rows)
        if (u.empty() || std::fabs(r[0] - u.back()[0]) > 1e-9) u.push_back(r);
    rows.swap(u);
    if (rows.size() < 2) throw std::runtime_error(where + ": в поляре меньше 2 разных углов атаки");
}

std::vector<std::array<double, 4>> readPolarRows(const std::string& path, const std::string& format, PolarHeader* hdr) {
    auto lines = readLines(path);
    std::vector<std::array<double, 4>> rows;
    PolarHeader h;
    if (format == "xfoil") {
        size_t hl = lines.size();
        int ia = -1, il = -1, id = -1, im = -1;
        for (size_t i = 0; i < lines.size(); ++i) {
            const std::string& l = lines[i];
            if (size_t p = l.find("polar for:"); p != std::string::npos) h.airfoilName = trim(l.substr(p + 10));
            double v;
            if (headerValue(l, "Mach", v)) h.Mach = v;
            if (headerValue(l, "Re ", v) || headerValue(l, "Re=", v)) h.Re = v;
            if (headerValue(l, "Ncrit", v)) h.nCrit = v;
            auto tok = splitWs(l);
            for (size_t k = 0; k < tok.size(); ++k) {
                std::string t = lower(tok[k]);
                if (t == "alpha") ia = int(k);
                else if (t == "cl") il = int(k);
                else if (t == "cd") id = int(k);
                else if (t == "cm") im = int(k);
            }
            if (ia >= 0 && il >= 0 && id >= 0) { hl = i; break; }
            ia = il = id = im = -1;
        }
        if (hl == lines.size()) throw std::runtime_error("поляра " + path + ": не найдена строка заголовка с колонками alpha CL CD");
        if (im < 0) throw std::runtime_error("поляра " + path + ": в заголовке нет колонки CM");
        int need = std::max({ia, il, id, im});
        for (size_t i = hl + 1; i < lines.size(); ++i) {
            std::string t = trim(lines[i]);
            if (t.empty() || t.find_first_not_of("- ") == std::string::npos) continue;  // строка "------"
            auto tok = splitWs(t);
            if (int(tok.size()) <= need) throw std::runtime_error("поляра " + at(path, i) + ": мало колонок");
            std::array<double, 4> r{};
            int cols[4] = {ia, il, id, im};
            for (int c = 0; c < 4; ++c)
                if (!toNumber(tok[size_t(cols[c])], r[size_t(c)]))
                    throw std::runtime_error("поляра " + at(path, i) + ": не число \"" + tok[size_t(cols[c])] + "\"");
            rows.push_back(r);
        }
    } else if (format == "csv") {
        int cols[4] = {0, 1, 2, 3};
        bool header = false;
        for (size_t i = 0; i < lines.size(); ++i) {
            std::string t = trim(lines[i]);
            if (t.empty() || t[0] == '#') continue;
            auto tok = splitCsv(t);
            double v;
            bool numeric = std::all_of(tok.begin(), tok.end(), [&](const std::string& s) { return toNumber(s, v); });
            if (!numeric) {
                if (header || !rows.empty()) throw std::runtime_error("поляра " + at(path, i) + ": не число в строке данных");
                header = true;
                for (auto& c : cols) c = -1;
                for (size_t k = 0; k < tok.size(); ++k) {
                    std::string n = lower(tok[k]);
                    if (n == "alpha_deg" || n == "alpha" || n == "aoa") cols[0] = int(k);
                    else if (n == "cl") cols[1] = int(k);
                    else if (n == "cd") cols[2] = int(k);
                    else if (n == "cm") cols[3] = int(k);
                }
                const char* names[4] = {"alpha_deg", "cl", "cd", "cm"};
                for (int c = 0; c < 4; ++c)
                    if (cols[c] < 0) throw std::runtime_error("поляра " + at(path, i) + ": в заголовке нет колонки " + names[c]);
                continue;
            }
            int need = std::max({cols[0], cols[1], cols[2], cols[3]});
            if (int(tok.size()) <= need) throw std::runtime_error("поляра " + at(path, i) + ": мало колонок");
            std::array<double, 4> r{};
            for (int c = 0; c < 4; ++c) toNumber(tok[size_t(cols[c])], r[size_t(c)]);
            rows.push_back(r);
        }
    } else {
        throw std::runtime_error("поляра " + path + ": неизвестный format \"" + format + "\" (ожидалось xfoil или csv)");
    }
    normalizePolarRows(rows, "поляра " + path);
    if (hdr) *hdr = h;
    return rows;
}

void loadMeasuredPolar(MeasuredPolar& p) {
    if (p.file.empty()) {
        if (!(p.Re > 0)) p.Re = 0;
        if (!(p.Mach > 0)) p.Mach = 0;
        if (!(p.nCrit > 0)) p.nCrit = 9;
        normalizePolarRows(p.rows, "поляра" + (p.source.empty() ? std::string() : " (" + p.source + ")"));
        return;
    }
    PolarHeader h;
    p.rows = readPolarRows(p.file, p.format, &h);
    auto check = [&](double& mine, double fromFile, double def, bool relative, const char* name) {
        // NaN и значение <= 0 (умолчание контракта Re = 0, Mach = 0) — «не задано в проекте»
        bool unset = std::isnan(mine) || !(mine > 0);
        if (std::isnan(fromFile)) { if (unset) mine = def; return; }
        if (unset) { mine = fromFile; return; }
        double tol = relative ? 0.01 * std::fabs(fromFile) : 0.005;
        if (std::fabs(mine - fromFile) > tol)
            throw std::runtime_error("поляра " + p.file + ": " + name + " в проекте (" + std::to_string(mine) +
                                     ") не совпадает с файлом (" + std::to_string(fromFile) + ")");
    };
    check(p.Re, h.Re, 0, true, "Re");
    check(p.Mach, h.Mach, 0, false, "Mach");
    check(p.nCrit, h.nCrit, 9, true, "nCrit");
}

void writePolarCsv(const std::string& path, const std::vector<std::array<double, 4>>& rows) {
    std::ofstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("поляра: не записать " + path);
    f << "alpha_deg,cl,cd,cm\n";
    char buf[128];
    for (const auto& r : rows) {
        std::snprintf(buf, sizeof buf, "%.6g,%.6g,%.6g,%.6g\n", r[0], r[1], r[2], r[3]);
        f << buf;
    }
}

}  // namespace vtol::geom
