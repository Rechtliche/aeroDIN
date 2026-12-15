// cpu_state.hpp — состояние векторных регистров процессора (x86-64) для потоков расчёта.
//
// Зачем: если у потока старшие половины регистров YMM «грязные» (до этого выполнялся AVX-код без
// vzeroupper, например в библиотеках Qt), то SSE-код физики и VEX-варианты libm (__sincos_fma,
// __pow_fma) платят штраф перехода SSE<->AVX почти на каждой операции. GUI измерил замедление
// примерно в 5 раз (cruise_20: 20 с против 3,8 с в CLI). Ядро вызывает clearUpperVectorState() в начале
// каждого потока, который само создаёт, и в начале runBlocking.
// Перенесено из gui/src/CpuState.* (PR 24), чтобы им пользовались ядро и GUI.
#pragma once

namespace vtol::geom {

// Обнулить старшие половины YMM в текущем потоке (vzeroupper), если процессор и ОС поддерживают AVX.
// На других процессорах и платформах ничего не делает. Дёшево: можно звать перед каждым расчётом.
void clearUpperVectorState();

// true, если в текущем потоке старшие половины YMM не в начальном состоянии
// (XGETBV с ECX = 1, бит 2 XINUSE). false, если проверить нельзя (см. canInspectVectorState).
bool upperVectorStateDirty();

// Поддерживает ли процессор проверку состояния (XGETBV с ECX = 1).
bool canInspectVectorState();

// Для тестов: сделать старшие половины YMM текущего потока «грязными» (запись в ymm15).
// false, если испачкать не удалось (нет AVX; MSVC сам ставит vzeroupper на выходе из функции).
bool dirtyUpperVectorStateForTest();

}  // namespace vtol::geom
