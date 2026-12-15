// Чтение внешних поляр профиля (контракт v0.5, MeasuredPolar).
//
// Форматы:
//  - "xfoil": файл .pol из XFOIL (и совместимый экспорт XFLR5). Колонки ищутся по именам
//    в строке заголовка (alpha, CL, CD, CM), поэтому порядок и лишние колонки не важны.
//    Из шапки берутся Mach, Re ("0.400 e 6") и Ncrit.
//  - "csv": разделитель , ; или табуляция; строки '#' — комментарии. Первая строка с
//    нечисловым полем — заголовок: колонки alpha_deg|alpha|aoa, cl, cd, cm (регистр не важен).
//    Без заголовка — по порядку alpha_deg, cl, cd, cm.
//
// После чтения строки сортируются по alpha; повтор того же alpha (XFOIL при развороте
// направления развёртки) — берётся первая строка. Ошибки (нет колонки, не число, NaN,
// меньше 2 строк, cd <= 0) — std::runtime_error с именем файла и номером строки.
#pragma once
#include <limits>
#include <string>

#include "vtol/geometry.hpp"

namespace vtol::geom {

struct PolarHeader {
    // NaN — в файле не найдено
    double Re = std::numeric_limits<double>::quiet_NaN(), Mach = Re, nCrit = Re;
    std::string airfoilName;             // "Calculated polar for: <имя>"
};

// Только строки и шапка. format: "xfoil" | "csv".
std::vector<std::array<double, 4>> readPolarRows(const std::string& path, const std::string& format,
                                                 PolarHeader* header = nullptr);

// Заполнить p.rows из p.file (путь уже абсолютный). Re/Mach/nCrit: NaN или <= 0 в p — «не задано в проекте»
// (Re = 0 и Mach = 0 — умолчания контракта),
// берётся из шапки файла (если и там нет — Re 0, Mach 0, nCrit 9). Заданные в проекте и в шапке
// должны совпадать (Re и nCrit 1 %, Mach ±0.005), иначе ошибка.
// Пустой p.file — ничего не делает (rows заданы в JSON), только проверка rows.
void loadMeasuredPolar(MeasuredPolar& p);

// Проверка и упорядочивание rows (сортировка, удаление повторов, cd > 0, конечные числа).
void normalizePolarRows(std::vector<std::array<double, 4>>& rows, const std::string& where);

// Запись в формате csv (alpha_deg,cl,cd,cm) — для экспорта и тестов.
void writePolarCsv(const std::string& path, const std::vector<std::array<double, 4>>& rows);

}  // namespace vtol::geom
