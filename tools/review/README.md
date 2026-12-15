# Независимая проверка (тред проверяющего)

Отдельная от physics реализация VLM (подковообразные вихри, Био–Савар, след вдоль +x), которая берёт решётку из `vtol::geom::buildLattice`. Нужна, чтобы проверить саму решётку и эталоны `tests/benchmarks`, не опираясь на код physics.

| Файл | Что проверяет |
| --- | --- |
| `bertin_example.cpp` | пример из Bertin & Cummings, Aerodynamics for Engineers (AR 5, стреловидность 45°, 4×1 панели): учебник 3,443 1/рад, наш 3,4439 |
| `vlm_vs_llt.cpp` | CLα VLM (10 панелей по хорде) и Вайсингера (1 панель) против `llt.json` при λ 4–50 |
| `vlm_independent.cpp` | знаки: установка, элерон (Cl < 0 при правом элероне вниз, как в AVL), руль высоты и направления V-оперения, поворот tilt |

Сборка (после `tools/check.sh build`):

```
g++ -std=c++20 -O2 -Icore/geom/include -Iinterfaces/include tools/review/vlm_vs_llt.cpp build/core/geom/libvtol_geom.a -o vlm_vs_llt
```
