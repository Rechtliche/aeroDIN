// Импорт и экспорт геометрии AVL 3.5 (.avl) и масс (.mass).
//
// Что поддержано: заголовок (Mach, симметрия, Sref/Cref/Bref, Xref/Yref/Zref, CDp),
// SURFACE (YDUPLICATE, ANGLE, SCALE, TRANSLATE, SECTION, NACA, AFILE, AIRFOIL, CONTROL),
// BODY (YDUPLICATE, SCALE, TRANSLATE, BFIL). Ключи COMPONENT/INDEX/NOWAKE/NOALBE/NOLOAD/
// CDCL/CLAF/DESIGN читаются и пропускаются (в контракте им нет места) — в warnings.
//
// Отображение на контракт:
//  * ANGLE складывается с Ainc сечений -> incidenceDeg;
//  * CONTROL c SgnDup = +1 -> gainSym = gain, −1 -> gainAnti = gain; имена "<x>_sym"/"<x>_anti"
//    (так пишет наш экспорт) сливаются обратно в один руль <x>;
//  * диапазон руля по размаху — от первого до последнего сечения с этим CONTROL (eta по длине);
//  * BODY из BFIL -> станции тела: радиус = половина толщины обвода, центр = средняя линия,
//    halfWidth = радиус, скос = r(2−√2) (восьмигранник, вписанный в круг). ДОПУЩЕНИЕ: AVL
//    считает тела осесимметричными, ширину гондол из чертежей так не получить.
#pragma once
#include <string>
#include <vector>

#include "vtol/geometry.hpp"

namespace vtol::core {

struct AvlHeader {
    std::string title;
    double mach = 0;
    int iysym = 0, izsym = 0;
    double zsym = 0;
    double cdp = 0;
};

struct AvlImport {
    Aircraft aircraft;
    AvlHeader header;
    std::vector<std::string> warnings;
};

AvlImport readAvl(const std::string& path);  // бросает std::runtime_error с номером строки

// Массы AVL: Lunit/Munit, строки "m x y z [Ixx Iyy Izz [Ixy Ixz Iyz]]", множители "*" и сдвиги "+".
// Имя позиции — из комментария после "!" на строке, иначе "mass_<номер строки>".
std::vector<MassItem> readAvlMass(const std::string& path);
void writeAvlMass(const std::vector<MassItem>& masses, const std::string& path);

// Пишет .avl и рядом BFIL-файлы тел (<stem>_<body>.dat). cdp — в заголовок.
// Сечения добавляются на границах рулей, чтобы CONTROL покрывал ровно etaStart..etaEnd.
void writeAvl(const Aircraft& ac, const std::string& path, const AvlHeader& header = {});

}  // namespace vtol::core
