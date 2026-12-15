#include "vtol/core/json.hpp"

#include <charconv>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <sstream>

namespace vtol::core {

Json::Json(const std::vector<double>& a) {
    JsonArray arr;
    arr.reserve(a.size());
    for (double d : a) arr.emplace_back(d);
    v_ = std::make_shared<JsonArray>(std::move(arr));
}

void Json::detach() {
    if (auto* p = std::get_if<std::shared_ptr<JsonArray>>(&v_)) {
        if (p->use_count() > 1) *p = std::make_shared<JsonArray>(**p);
    } else if (auto* q = std::get_if<std::shared_ptr<JsonObject>>(&v_)) {
        if (q->use_count() > 1) *q = std::make_shared<JsonObject>(**q);
    }
}

static const char* typeName(Json::Type t) {
    switch (t) {
        case Json::Type::Null: return "null";
        case Json::Type::Bool: return "bool";
        case Json::Type::Number: return "number";
        case Json::Type::String: return "string";
        case Json::Type::Array: return "array";
        case Json::Type::Object: return "object";
    }
    return "?";
}
[[noreturn]] static void typeErr(Json::Type want, Json::Type got) {
    throw JsonError(std::string("JSON: ожидался ") + typeName(want) + ", а получен " + typeName(got));
}

bool Json::asBool() const {
    if (!isBool()) typeErr(Type::Bool, type());
    return std::get<bool>(v_);
}
double Json::asNumber() const {
    if (!isNumber()) typeErr(Type::Number, type());
    return std::get<double>(v_);
}
const std::string& Json::asString() const {
    if (!isString()) typeErr(Type::String, type());
    return std::get<std::string>(v_);
}
const JsonArray& Json::asArray() const {
    if (!isArray()) typeErr(Type::Array, type());
    return *std::get<std::shared_ptr<JsonArray>>(v_);
}
JsonArray& Json::asArray() {
    if (isNull()) v_ = std::make_shared<JsonArray>();
    if (!isArray()) typeErr(Type::Array, type());
    detach();
    return *std::get<std::shared_ptr<JsonArray>>(v_);
}
const JsonObject& Json::asObject() const {
    if (!isObject()) typeErr(Type::Object, type());
    return *std::get<std::shared_ptr<JsonObject>>(v_);
}
JsonObject& Json::asObject() {
    if (isNull()) v_ = std::make_shared<JsonObject>();
    if (!isObject()) typeErr(Type::Object, type());
    detach();
    return *std::get<std::shared_ptr<JsonObject>>(v_);
}
std::vector<double> Json::asNumberArray() const {
    std::vector<double> r;
    for (const auto& e : asArray()) r.push_back(e.asNumber());
    return r;
}

const Json* Json::find(std::string_view key) const {
    if (!isObject()) return nullptr;
    for (const auto& [k, v] : asObject())
        if (k == key) return &v;
    return nullptr;
}
bool Json::contains(std::string_view key) const { return find(key) != nullptr; }
const Json& Json::at(std::string_view key) const {
    const Json* j = find(key);
    if (!j) throw JsonError("JSON: нет ключа \"" + std::string(key) + "\"");
    return *j;
}
Json& Json::operator[](std::string_view key) {
    auto& o = asObject();
    for (auto& [k, v] : o)
        if (k == key) return v;
    o.emplace_back(std::string(key), Json());
    return o.back().second;
}
double Json::value(std::string_view key, double def) const {
    const Json* j = find(key);
    return j && j->isNumber() ? j->asNumber() : def;
}
int Json::value(std::string_view key, int def) const {
    const Json* j = find(key);
    return j && j->isNumber() ? j->asInt() : def;
}
bool Json::value(std::string_view key, bool def) const {
    const Json* j = find(key);
    return j && j->isBool() ? j->asBool() : def;
}
std::string Json::value(std::string_view key, const char* def) const {
    const Json* j = find(key);
    return j && j->isString() ? j->asString() : std::string(def);
}

size_t Json::size() const {
    if (isArray()) return asArray().size();
    if (isObject()) return asObject().size();
    return 0;
}
const Json& Json::operator[](size_t i) const {
    const auto& a = asArray();
    if (i >= a.size()) throw JsonError("JSON: индекс за пределами массива");
    return a[i];
}
void Json::push_back(Json j) { asArray().push_back(std::move(j)); }

// ---------- dump ----------
static void dumpString(std::string& out, const std::string& s) {
    out += '"';
    for (unsigned char c : s) {
        switch (c) {
            case '"': out += "\\\""; break;
            case '\\': out += "\\\\"; break;
            case '\n': out += "\\n"; break;
            case '\r': out += "\\r"; break;
            case '\t': out += "\\t"; break;
            case '\b': out += "\\b"; break;
            case '\f': out += "\\f"; break;
            default:
                if (c < 0x20) {
                    char buf[8];
                    std::snprintf(buf, sizeof buf, "\\u%04x", c);
                    out += buf;
                } else {
                    out += char(c);  // UTF-8 пишем как есть
                }
        }
    }
    out += '"';
}
static void dumpNumber(std::string& out, double d) {
    if (!std::isfinite(d)) {  // JSON не умеет NaN/Inf — пишем null
        out += "null";
        return;
    }
    if (d == std::floor(d) && std::fabs(d) < 1e15) {
        char buf[32];
        std::snprintf(buf, sizeof buf, "%.0f", d);
        out += buf;
        return;
    }
    char buf[32];
    auto r = std::to_chars(buf, buf + sizeof buf, d);  // кратчайшее точное представление
    out.append(buf, r.ptr);
}

void Json::dumpTo(std::string& out, int indent, int level) const {
    auto nl = [&](int lv) {
        if (indent > 0) {
            out += '\n';
            out.append(size_t(indent * lv), ' ');
        }
    };
    switch (type()) {
        case Type::Null: out += "null"; break;
        case Type::Bool: out += std::get<bool>(v_) ? "true" : "false"; break;
        case Type::Number: dumpNumber(out, std::get<double>(v_)); break;
        case Type::String: dumpString(out, std::get<std::string>(v_)); break;
        case Type::Array: {
            const auto& a = asArray();
            if (a.empty()) { out += "[]"; break; }
            // Массивы чисел пишем в одну строку — координаты профилей не растягиваются на тысячи строк.
            bool flat = true;
            for (const auto& e : a)
                if (e.isArray() || e.isObject()) { flat = false; break; }
            out += '[';
            for (size_t i = 0; i < a.size(); ++i) {
                if (i) out += flat ? ", " : ",";
                if (!flat) nl(level + 1);
                a[i].dumpTo(out, indent, level + 1);
            }
            if (!flat) nl(level);
            out += ']';
            break;
        }
        case Type::Object: {
            const auto& o = asObject();
            if (o.empty()) { out += "{}"; break; }
            out += '{';
            for (size_t i = 0; i < o.size(); ++i) {
                if (i) out += ',';
                nl(level + 1);
                dumpString(out, o[i].first);
                out += indent > 0 ? ": " : ":";
                o[i].second.dumpTo(out, indent, level + 1);
            }
            nl(level);
            out += '}';
            break;
        }
    }
}
std::string Json::dump(int indent) const {
    std::string s;
    dumpTo(s, indent, 0);
    return s;
}

// ---------- parse ----------
namespace {
struct Parser {
    std::string_view s;
    size_t p = 0;
    int line = 1;

    [[noreturn]] void fail(const std::string& msg) {
        throw JsonError("JSON, строка " + std::to_string(line) + ": " + msg);
    }
    void ws() {
        while (p < s.size()) {
            char c = s[p];
            if (c == '\n') { ++line; ++p; }
            else if (c == ' ' || c == '\t' || c == '\r') ++p;
            else break;
        }
    }
    bool lit(std::string_view w) {
        if (s.substr(p, w.size()) == w) { p += w.size(); return true; }
        return false;
    }
    static void utf8(std::string& o, uint32_t cp) {
        if (cp < 0x80) o += char(cp);
        else if (cp < 0x800) { o += char(0xC0 | (cp >> 6)); o += char(0x80 | (cp & 0x3F)); }
        else if (cp < 0x10000) {
            o += char(0xE0 | (cp >> 12)); o += char(0x80 | ((cp >> 6) & 0x3F)); o += char(0x80 | (cp & 0x3F));
        } else {
            o += char(0xF0 | (cp >> 18)); o += char(0x80 | ((cp >> 12) & 0x3F));
            o += char(0x80 | ((cp >> 6) & 0x3F)); o += char(0x80 | (cp & 0x3F));
        }
    }
    uint32_t hex4() {
        if (p + 4 > s.size()) fail("обрыв \\u");
        uint32_t v = 0;
        for (int i = 0; i < 4; ++i) {
            char c = s[p++];
            v <<= 4;
            if (c >= '0' && c <= '9') v |= c - '0';
            else if (c >= 'a' && c <= 'f') v |= c - 'a' + 10;
            else if (c >= 'A' && c <= 'F') v |= c - 'A' + 10;
            else fail("плохой \\u");
        }
        return v;
    }
    std::string str() {
        ++p;  // "
        std::string o;
        while (true) {
            if (p >= s.size()) fail("незакрытая строка");
            char c = s[p++];
            if (c == '"') break;
            if (c == '\\') {
                if (p >= s.size()) fail("обрыв escape");
                char e = s[p++];
                switch (e) {
                    case '"': o += '"'; break;
                    case '\\': o += '\\'; break;
                    case '/': o += '/'; break;
                    case 'b': o += '\b'; break;
                    case 'f': o += '\f'; break;
                    case 'n': o += '\n'; break;
                    case 'r': o += '\r'; break;
                    case 't': o += '\t'; break;
                    case 'u': {
                        uint32_t cp = hex4();
                        if (cp >= 0xD800 && cp < 0xDC00 && lit("\\u")) {
                            uint32_t lo = hex4();
                            cp = 0x10000 + ((cp - 0xD800) << 10) + (lo - 0xDC00);
                        }
                        utf8(o, cp);
                        break;
                    }
                    default: fail("неизвестный escape");
                }
            } else {
                if (c == '\n') ++line;
                o += c;
            }
        }
        return o;
    }
    Json value() {
        ws();
        if (p >= s.size()) fail("неожиданный конец");
        char c = s[p];
        if (c == '{') {
            ++p;
            JsonObject o;
            ws();
            if (p < s.size() && s[p] == '}') { ++p; return Json(std::move(o)); }
            while (true) {
                ws();
                if (p >= s.size() || s[p] != '"') fail("ожидался ключ");
                std::string k = str();
                ws();
                if (p >= s.size() || s[p] != ':') fail("ожидалось ':'");
                ++p;
                o.emplace_back(std::move(k), value());
                ws();
                if (p < s.size() && s[p] == ',') { ++p; continue; }
                if (p < s.size() && s[p] == '}') { ++p; break; }
                fail("ожидалось ',' или '}'");
            }
            return Json(std::move(o));
        }
        if (c == '[') {
            ++p;
            JsonArray a;
            ws();
            if (p < s.size() && s[p] == ']') { ++p; return Json(std::move(a)); }
            while (true) {
                a.push_back(value());
                ws();
                if (p < s.size() && s[p] == ',') { ++p; continue; }
                if (p < s.size() && s[p] == ']') { ++p; break; }
                fail("ожидалось ',' или ']'");
            }
            return Json(std::move(a));
        }
        if (c == '"') return Json(str());
        if (lit("true")) return Json(true);
        if (lit("false")) return Json(false);
        if (lit("null")) return Json();
        // число
        size_t start = p;
        if (s[p] == '-' || s[p] == '+') ++p;
        while (p < s.size() && (isdigit((unsigned char)s[p]) || s[p] == '.' || s[p] == 'e' || s[p] == 'E' ||
                                s[p] == '-' || s[p] == '+'))
            ++p;
        if (start == p) fail(std::string("неожиданный символ '") + c + "'");
        double d = 0;
        const char* b = s.data() + start;
        if (*b == '+') ++b;
        auto r = std::from_chars(b, s.data() + p, d);
        if (r.ec != std::errc() || r.ptr != s.data() + p) fail("плохое число");
        return Json(d);
    }
};
}  // namespace

Json Json::parse(std::string_view text) {
    Parser ps{text};
    if (text.size() >= 3 && (unsigned char)text[0] == 0xEF && (unsigned char)text[1] == 0xBB &&
        (unsigned char)text[2] == 0xBF)
        ps.p = 3;  // BOM, который любит Блокнот Windows
    Json j = ps.value();
    ps.ws();
    if (ps.p != text.size()) ps.fail("лишние символы после значения");
    return j;
}

Json Json::loadFile(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) throw JsonError("Не удалось открыть " + path);
    std::stringstream ss;
    ss << f.rdbuf();
    return parse(ss.str());
}

void Json::saveFile(const std::string& path, int indent) const {
    std::ofstream f(path, std::ios::binary);
    if (!f) throw JsonError("Не удалось записать " + path);
    f << dump(indent) << '\n';
}

}  // namespace vtol::core
