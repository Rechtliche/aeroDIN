// Минимальный JSON (RFC 8259) для файлов проекта и метаданных результатов.
// Свой, чтобы ядро не тянуло зависимостей. Числа хранятся как double.
// Порядок ключей объекта сохраняется (файлы проекта удобно читать и сравнивать в git).
#pragma once
#include <cstdint>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <variant>
#include <vector>

namespace vtol::core {

class Json;
using JsonArray = std::vector<Json>;
using JsonObject = std::vector<std::pair<std::string, Json>>;

struct JsonError : std::runtime_error {
    using std::runtime_error::runtime_error;
};

class Json {
public:
    enum class Type { Null, Bool, Number, String, Array, Object };

    Json() = default;
    Json(std::nullptr_t) {}
    Json(bool b) : v_(b) {}
    Json(double d) : v_(d) {}
    Json(int i) : v_(double(i)) {}
    Json(long i) : v_(double(i)) {}
    Json(long long i) : v_(double(i)) {}
    Json(unsigned i) : v_(double(i)) {}
    Json(unsigned long i) : v_(double(i)) {}
    Json(unsigned long long i) : v_(double(i)) {}
    Json(const char* s) : v_(std::string(s)) {}
    Json(std::string s) : v_(std::move(s)) {}
    Json(std::string_view s) : v_(std::string(s)) {}
    Json(JsonArray a) : v_(std::make_shared<JsonArray>(std::move(a))) {}
    Json(JsonObject o) : v_(std::make_shared<JsonObject>(std::move(o))) {}
    Json(const std::vector<double>& a);

    static Json array() { return Json(JsonArray{}); }
    static Json object() { return Json(JsonObject{}); }

    Type type() const { return Type(v_.index()); }
    bool isNull() const { return type() == Type::Null; }
    bool isBool() const { return type() == Type::Bool; }
    bool isNumber() const { return type() == Type::Number; }
    bool isString() const { return type() == Type::String; }
    bool isArray() const { return type() == Type::Array; }
    bool isObject() const { return type() == Type::Object; }

    bool asBool() const;
    double asNumber() const;
    int asInt() const { return int(asNumber()); }
    const std::string& asString() const;
    const JsonArray& asArray() const;
    JsonArray& asArray();
    const JsonObject& asObject() const;
    JsonObject& asObject();
    std::vector<double> asNumberArray() const;

    // Объект: доступ по ключу. operator[] на не-const создаёт ключ (и превращает null в объект).
    bool contains(std::string_view key) const;
    const Json& at(std::string_view key) const;  // бросает JsonError, если нет
    Json& operator[](std::string_view key);
    const Json* find(std::string_view key) const;

    // Значения с умолчанием — для обратной совместимости файлов проекта.
    double value(std::string_view key, double def) const;
    int value(std::string_view key, int def) const;
    bool value(std::string_view key, bool def) const;
    std::string value(std::string_view key, const char* def) const;

    // Массив.
    size_t size() const;
    const Json& operator[](size_t i) const;
    void push_back(Json j);

    std::string dump(int indent = 2) const;
    static Json parse(std::string_view text);
    static Json loadFile(const std::string& path);
    void saveFile(const std::string& path, int indent = 2) const;

private:
    void dumpTo(std::string& out, int indent, int level) const;
    std::variant<std::nullptr_t, bool, double, std::string, std::shared_ptr<JsonArray>,
                 std::shared_ptr<JsonObject>>
        v_;
    // shared_ptr делает копии дешёвыми; перед изменением делаем копию при записи (detach).
    void detach();
};

}  // namespace vtol::core
