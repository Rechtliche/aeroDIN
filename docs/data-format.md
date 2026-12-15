# Формат проекта `*.vtol.json` (v0.1)

Один JSON-файл. Поля один к одному повторяют структуры из `interfaces/include/vtol/geometry.hpp` и `condition.hpp` (имена в camelCase). Пример — `data/vtol_tilt_tri_rev7.4.vtol.json`.

```
{
  "format": "vtol-project", "formatVersion": "0.1",
  "units": {"length": "m", "mass": "kg", "angle": "deg"},
  "aircraft": { Aircraft },
  "cases": [ RunCase ],
  "reference": { эталонные значения для сверки, читаются тестами },
  "assumptions": [ "строки" ]
}
```

- `Vec3` — массив `[x, y, z]`.
- `Sweep.param` — строкой: `alpha`, `beta`, `airspeed`, `tilt`, `rpm`, `control`, `heightAboveGround`.
- `Airfoil`: `{"name": "NACA 4412"}` или `{"name": "...", "xy": [[x, y], ...]}` (Selig) или `{"file": "airfoils/xxx.dat"}` — путь относительно файла проекта.
- `Body.meshFile`, `Airfoil.file` — пути относительно файла проекта.
- Неизвестные ключи читатель сохраняет как есть и пишет обратно (не теряет данные других модулей).

## Результаты

- CSV: одна строка на точку, первая строка — заголовки с единицами (`alpha_deg,CL,CD,Cm,...`), разделитель `,`, десятичная точка.
- Поля для 3D: VTK XML (`.vtu` для сеток, `.vtp` для линий), по файлу на `FieldMesh`/`Polyline`, плюс `.pvd` на серию. Открываются в ParaView и во встроенном VTK-окне GUI.
- Распределения по размаху: CSV `spanload_<surface>.csv`.
