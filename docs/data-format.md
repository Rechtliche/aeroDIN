# Формат проекта `*.vtol.json` (v0.2)

Один JSON-файл. Поля один к одному повторяют структуры из `interfaces/include/vtol/geometry.hpp` и `condition.hpp` (имена в camelCase). Пример — `data/vtol_tilt_tri_rev7.4.vtol.json`.

```
{
  "format": "vtol-project", "formatVersion": "0.2",
  "units": {"length": "m", "mass": "kg", "angle": "deg"},
  "aircraft": { Aircraft },
  "cases": [ RunCase ],
  "reference": { эталонные значения для сверки, читаются тестами },
  "designChecks": { "staticMarginMin": 0.05, "spiralDoubleTimeMinSec": 20, ... },
  "assumptions": [ "строки" ]
}
```

- `Vec3` — массив `[x, y, z]`.
- `Sweep.param` — строкой: `alpha`, `beta`, `airspeed`, `tilt`, `rpm`, `control`, `heightAboveGround`, `altitude`, `geometry` (с `target` — путь в проекте через `/`, индексы массивов числами: `surfaces/vtail/sections/1/chord`).
- Шаг серии `step` — со знаком, от `from` к `to`: для 90 → 0 шаг −10. Шаг 0 или знак, уводящий от `to`, ядро отвергает. Значения: from, from+step, … до `to` включительно.
- Перечисления — строками как в C++: `"role": "VTail"`, `"shape": "Revolution"`, `"role": "LiftAndCruise"`.
- `tilt` у поверхности или тела: `{"pivot": [x,y,z], "axis": [0,1,0], "minDeg": 0, "maxDeg": 90, "controlName": "wing_tilt"}`.
- Ротор: `ducted`, `ductChord`, `variablePitch`, `coaxialWith` (id), `mountedOn` (id поверхности, v0.6) и `mountedSide` (+1 правая, −1 левая, 0 по знаку y втулки; пишутся только если заданы), `inertiaKgM2` (v0.7: момент инерции винта с ротором мотора относительно оси, кг·м² при units "m"; при других единицах длины — кг·(ед.)², как `inertiaOwn`; 0 или нет — не задан). `RotorState.collectiveDeg` в кейсах.
- Силовой набор (v0.8): `aircraft.materials[]` — `id`, `E`, `G`, `density`, `allowBending`, `allowShear`, `source`, всегда в СИ (Па, кг/м³). `surfaces[].structure` — `elasticAxisXc` (−1 — по элементам), `massFromMembers` (false — массы только из `masses`, чтобы не учесть дважды), `members[]`: `name`, `kind` (`Tube`, `RectTube`, `Skin`, `Explicit`), `material`, `sStart`/`sEnd` (от корня вдоль половины, как s в `loads`), `xc`, `outerDiameter`, `wall`, `width`, `height`, `xcFront`/`xcRear` (Skin), `bending`, `torsion`; у `Explicit` — `EI`, `EIchord`, `GJ` (Н·м²), `massPerLength` (кг/м), `inertiaPerLength` (кг·м). Длины и размеры сечения — в единицах файла, жёсткости `Explicit` — в СИ. Нет `structure` — не пишется.
- `Airfoil.polars`: `[{"file": "polars/naca4412_re4e5.pol", "format": "xfoil", "Re": 4e5, "nCrit": 9, "source": "XFOIL 6.99"}]` или с `rows` прямо в JSON. При записи ядро сохраняет `file`, если он задан, а не `rows`.
- `aircraft.configuration` — свободный текст для людей, решатели его не читают.
- Файл v0.1 читается без изменений: отсутствующие поля получают значения по умолчанию.
- `Airfoil`: `{"name": "NACA 4412"}` или `{"name": "...", "xy": [[x, y], ...]}` (Selig) или `{"file": "airfoils/xxx.dat"}` — путь относительно файла проекта.
- `Body.meshFile`, `Airfoil.file` — пути относительно файла проекта.
- Неизвестные ключи читатель сохраняет как есть и пишет обратно (не теряет данные других модулей).

## Результаты

- Замечания к конструкции (`DesignFinding`) — `findings.csv`: `severity,code,category,where,value,threshold,unit,text,suggestion`.

- CSV: одна строка на точку, первая строка — заголовки с единицами (`alpha_deg,CL,CD,Cm,...`), разделитель `,`, десятичная точка.
- Поля для 3D: VTK XML (`.vtu` для сеток, `.vtp` для линий), по файлу на `FieldMesh`/`Polyline`, плюс `.pvd` на серию. Открываются в ParaView и во встроенном VTK-окне GUI.
- Распределения по размаху: CSV `spanload_<surface>.csv`.
