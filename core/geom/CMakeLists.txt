# vtol::geom — геометрия и сетки ядра (тред «ядро»). Зависит только от контракта.
# Его используют и physics (решатели), и core (движок). Внешних библиотек нет.
file(GLOB VTOL_GEOM_SOURCES CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/src/*.cpp)
add_library(vtol_geom STATIC ${VTOL_GEOM_SOURCES})
if(MSVC)
  # getenv/sscanf используются корректно; убираем C4996
  target_compile_definitions(vtol_geom PRIVATE _CRT_SECURE_NO_WARNINGS)
endif()
add_library(vtol::geom ALIAS vtol_geom)
target_include_directories(vtol_geom PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(vtol_geom PUBLIC vtol::interfaces)
target_compile_features(vtol_geom PUBLIC cxx_std_20)
if(VTOL_USE_OPENMP AND OpenMP_CXX_FOUND)
  target_link_libraries(vtol_geom PRIVATE OpenMP::OpenMP_CXX)
endif()

if(VTOL_BUILD_TESTS)
  add_executable(vtol_geom_tests tests/geom_tests.cpp)
  if(MSVC)
    target_compile_definitions(vtol_geom_tests PRIVATE _CRT_SECURE_NO_WARNINGS)
  endif()
  target_link_libraries(vtol_geom_tests PRIVATE vtol::geom)
  target_compile_definitions(vtol_geom_tests PRIVATE
    VTOL_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/../../data")
  add_test(NAME geom.unit COMMAND vtol_geom_tests)
endif()
