# Винты с известной геометрией и профилями: независимая сверка BEMT

Файлы геометрии, контуров профилей и поляр взяты из базы [FLOWUnsteady](https://github.com/byuflowlab/FLOWUnsteady)
(`database/rotors`, `database/airfoils`, ветка master, декабрь 2026), лицензия MIT — текст в `LICENSE`.
Экспериментальные точки — оттуда же (примеры `propeller_incidence.jl`, `rotorhover_postprocessing.jl`); первоисточники указаны
в заголовках `exp_*.csv`. Файлы не изменены, кроме добавленных `exp_*.csv`.

| Винт | Геометрия | Профили | Эксперимент |
|---|---|---|---|
| Beaver (TU Delft), 4 лопасти, D 0.237 м | Sinnige & de Vries (2018), `beaver_chorddist/twistdist.csv` (угол к плоскости вращения, °) | контуры `beaver-sec*_rfl.csv`, поляры XFOIL `beaver-sec*-ncrit*-Re*.csv` (FLOWUnsteady) | CT от угла атаки при J 0.9, V 40 м/с (Sinnige et al. 2019, Fig. 10) |
| DJI 9443, 2 лопасти, D 0.24 м | сканирование, `DJI9443_chorddist/pitchdist.csv` | контуры `DJI9443-airfoilsec*.csv`, сглаженные поляры `dji9443-sec*-Re*.csv` | CT в висении 5400 об/мин (Zawodny & Boyd 2016) |

Формат: `r/R, c/R` и `r/R, twist (deg)`; поляры `Alpha, Cl, Cd, Cm`; контуры `x/c, y/c`. Число Re поляры — в имени файла.
Выбор профиля по радиусу — по таблицам `*_airfoils.csv` (столбец Aero file: ближайшая станция).
