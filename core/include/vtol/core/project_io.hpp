// Чтение и запись проекта *.vtol.json (docs/data-format.md) и результатов.
//
// Неизвестные ключи не теряются: при записи свежие данные вливаются в исходный документ
// (mergeInto), поэтому поля других модулей и комментарии вида "_note" сохраняются.
// Пути (Body::meshFile, Airfoil "file") в памяти абсолютные, в файле — относительно проекта.
//
// Результаты хранятся рядом с проектом: <имя>.results/<caseId>/result.json + points.csv
// + поля VTU/VTP по точкам (p000_<имя>.vtu ...) + series.pvd.
#pragma once
#include <string>

#include "vtol/core/json.hpp"
#include "vtol/engine.hpp"

namespace vtol::core {

// ---- сериализация структур контракта ----
Json toJson(const Vec3& v);
Vec3 vec3FromJson(const Json& j);
Json toJson(const Aircraft& ac, const std::string& baseDir = "");
Aircraft aircraftFromJson(const Json& j, const std::string& baseDir = "", double lengthScale = 1.0);
Json toJson(const FlightCondition& fc);
FlightCondition conditionFromJson(const Json& j);
Json toJson(const RunCase& rc);
RunCase runCaseFromJson(const Json& j);
std::string sweepParamName(Sweep::Param p);
Sweep::Param sweepParamFromName(const std::string& s);  // бросает std::runtime_error

// Результаты (без полей FieldMesh/Polyline — они пишутся файлами VTK, в JSON только имена).
Json toJson(const PointResult& r);
PointResult pointResultFromJson(const Json& j);
Json toJson(const CaseResult& r);
Json findingsToJson(const std::vector<DesignFinding>& f);
std::vector<DesignFinding> findingsFromJson(const Json& j);
CaseResult caseResultFromJson(const Json& j);

// ---- документ проекта ----
struct ProjectDocument {
    Json doc;          // исходный документ целиком (для сохранения чужих ключей)
    Project project;
};
ProjectDocument loadProjectDocument(const std::string& path);
// original может быть null — тогда пишется новый документ.
void saveProjectDocument(const Project& p, const std::string& path, const Json& original);

// Влить fresh в orig: ключи объекта рекурсивно, массивы объектов одинаковой длины — поэлементно,
// иначе — заменить. Ключи orig, которых нет в fresh, сохраняются.
void mergeInto(Json& orig, const Json& fresh);

// Каталог результатов проекта: "<dir>/<stem>.results".
std::string resultsDir(const std::string& projectPath);
void saveCaseResult(const CaseResult& r, const std::string& dir);   // dir/<caseId>/...
CaseResult loadCaseResult(const std::string& caseDir);

// Пути: относительный от base / абсолютный.
std::string makeRelative(const std::string& path, const std::string& baseDir);
std::string makeAbsolute(const std::string& path, const std::string& baseDir);

}  // namespace vtol::core
