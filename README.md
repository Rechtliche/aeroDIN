# aeroDIN

Собственная программа аэродинамического анализа для VTOL tilt-tri (C++20, Windows, Qt 6): профили, крыло, винты, взаимодействие винт–крыло, переход, устойчивость, нагрузки, 3D-поля.

- План: https://claude.ai/artifact/HyCLW3c7o6SjfMDcN9EXdb
- Контракт модулей: [docs/CONTRACT.md](docs/CONTRACT.md)
- Формат проекта: [docs/data-format.md](docs/data-format.md)
- Порядок работы с ветками: [CONTRIBUTING.md](CONTRIBUTING.md)

Сборка:

```
cmake -S . -B build
cmake --build build
ctest --test-dir build
```
