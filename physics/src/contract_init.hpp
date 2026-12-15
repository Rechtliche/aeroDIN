// contract_init.hpp — сборка структур контракта по именам полей (внутренний заголовок physics).
// Позиционная агрегатная инициализация ломается (-Wmissing-field-initializers, -Werror) или молча
// сдвигает поля, когда в контракт добавляют поле; здесь каждое поле присваивается по имени.
#pragma once
#include <string>
#include <utility>
#include <vector>

#include "vtol/results.hpp"
#include "vtol/solver.hpp"
#include "vtol/types.hpp"

namespace vtol::physics {

inline Message makeMessage(Message::Level level, std::string text) {
    Message m;
    m.level = level;
    m.text = std::move(text);
    return m;
}

inline DesignFinding makeFinding(DesignFinding::Severity severity, std::string code, std::string category, std::string text,
                                 std::string where, double value, double threshold, std::string unit,
                                 std::string suggestion) {
    DesignFinding f;
    f.severity = severity;
    f.code = std::move(code);
    f.category = std::move(category);
    f.text = std::move(text);
    f.where = std::move(where);
    f.value = value;
    f.threshold = threshold;
    f.unit = std::move(unit);
    f.suggestion = std::move(suggestion);
    return f;
}

inline SolverInfo::Option makeOption(std::string key, std::string label, std::string defaultValue, std::string hint) {
    SolverInfo::Option o;
    o.key = std::move(key);
    o.label = std::move(label);
    o.defaultValue = std::move(defaultValue);
    o.hint = std::move(hint);
    return o;
}

inline SolverInfo makeInfo(std::string id, std::string displayName, std::string method, unsigned capabilities,
                           std::string version, std::vector<SolverInfo::Option> options) {
    SolverInfo i;
    i.id = std::move(id);
    i.displayName = std::move(displayName);
    i.method = std::move(method);
    i.capabilities = capabilities;
    i.version = std::move(version);
    i.options = std::move(options);
    return i;
}

inline PolarPoint makePolarPoint(double alphaDeg, double cl, double cd, double cm, double xtrTop, double xtrBot) {
    PolarPoint p;
    p.alphaDeg = alphaDeg;
    p.cl = cl;
    p.cd = cd;
    p.cm = cm;
    p.xtrTop = xtrTop;
    p.xtrBot = xtrBot;
    return p;
}

}  // namespace vtol::physics
