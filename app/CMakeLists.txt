# vtol_cli — пакетный запуск (интеграция). Собирается, когда ядро готово.
if(TARGET vtol::core)
  add_executable(vtol_cli src/main.cpp)
  target_link_libraries(vtol_cli PRIVATE vtol::interfaces vtol::core)
  # Тест прогоняет кейс с решателем "vlm", поэтому нужен physics.
  if(VTOL_BUILD_TESTS AND TARGET vtol::physics)
    add_test(NAME app.cli_cruise
             COMMAND vtol_cli ${PROJECT_SOURCE_DIR}/data/vtol_tilt_tri_rev7.4.vtol.json --case cruise_20 --out ${CMAKE_CURRENT_BINARY_DIR}/out)
    # Решатели через публичный контракт на эталонах tests/benchmarks (независимые решения).
    add_executable(vtol_benchmarks_test tests/benchmarks_test.cpp)
    target_link_libraries(vtol_benchmarks_test PRIVATE vtol::interfaces vtol::core vtol::physics)
    target_compile_definitions(vtol_benchmarks_test PRIVATE VTOL_BENCH_DIR="${PROJECT_SOURCE_DIR}/tests/benchmarks")
    add_test(NAME app.benchmarks COMMAND vtol_benchmarks_test)
  endif()
else()
  message(STATUS "vtol: vtol::core ещё нет — vtol_cli пропущен")
endif()
