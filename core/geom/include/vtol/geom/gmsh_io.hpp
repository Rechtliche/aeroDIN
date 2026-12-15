// Связь с Gmsh для сеток CFD. Gmsh (GPL) вызывается как отдельная программа — так
// закрытая программа может его использовать (см. раздел «Лицензии» плана).
//   * writeGeoAirfoil2D — расчётная область вокруг профиля (окружность R·c) с пограничным слоем;
//   * writeGeoExternal3D — объём вокруг замкнутой поверхности (STL) в параллелепипеде;
//   * runGmsh — запустить gmsh.exe и дождаться .msh;
//   * readMsh — прочитать .msh 4.1 или 2.2 (ASCII) с физическими группами.
// Физические группы (имена фиксированы, их ждут решатели RANS): "wall", "farfield", "fluid".
#pragma once
#include <string>

#include "vtol/geom/airfoil.hpp"
#include "vtol/geom/mesh.hpp"

namespace vtol::geom {

struct Airfoil2DMeshOptions {
    double farfieldChords = 20;     // радиус внешней границы, хорд
    double wallSize = 0.005;        // размер элемента на стенке, доли хорды
    double farSize = 2.0;           // размер у внешней границы, хорд
    double firstLayer = 1e-5;       // толщина первой ячейки ПС (доли хорды), y+ ~ 1 при Re ~ 5e5
    double growth = 1.15;           // рост слоёв
    int layers = 30;
    bool quadLayers = true;         // четырёхугольники в ПС
};
void writeGeoAirfoil2D(const AirfoilShape& af, const std::string& geoPath, const Airfoil2DMeshOptions& o = {});

struct External3DMeshOptions {
    double upstream = 5, downstream = 10, lateral = 5, vertical = 5;  // размеры области, м от габарита
    double wallSize = 0.01, farSize = 0.5;   // м
    double firstLayer = 0;                    // 0 = без призматического слоя
    int layers = 0;
};
// stlPath — путь к STL в метрах (writeStl), записанный рядом с .geo.
void writeGeoExternal3D(const std::string& stlPath, const BoundingBox& body, const std::string& geoPath,
                        const External3DMeshOptions& o = {});

// Возвращает код выхода gmsh. gmshExe по умолчанию "gmsh" (ищется в PATH) или VTOL_GMSH из окружения.
int runGmsh(const std::string& geoPath, const std::string& mshPath, int dim, const std::string& gmshExe = "");

VolumeMesh readMsh(const std::string& path);

}  // namespace vtol::geom
