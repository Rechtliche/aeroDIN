// StubEngine.h — заглушка vtol::IEngine для разработки GUI, пока ядро (core) не готово.
// Читает и пишет *.vtol.json (docs/data-format.md) через QJson и выдаёт ПРАВДОПОДОБНЫЕ, НО НЕ ФИЗИЧЕСКИЕ
// результаты (простые формулы теории крыла и импульсной теории винта). Каждая точка помечена
// предупреждением «заглушка». Когда в сборке есть цель vtol::core, GUI берёт core::createEngine().
#pragma once
#include <memory>

#include "vtol/engine.hpp"

namespace vtol::gui {
std::unique_ptr<IEngine> createStubEngine();
}
