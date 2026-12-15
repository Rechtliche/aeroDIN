# Заголовочная библиотека контракта. Без внешних зависимостей — только стандартная библиотека.
add_library(vtol_interfaces INTERFACE)
add_library(vtol::interfaces ALIAS vtol_interfaces)
target_include_directories(vtol_interfaces INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_features(vtol_interfaces INTERFACE cxx_std_20)

if(VTOL_BUILD_TESTS)
  add_executable(vtol_interfaces_test tests/contract_test.cpp)
  target_link_libraries(vtol_interfaces_test PRIVATE vtol::interfaces)
  add_test(NAME interfaces.contract COMMAND vtol_interfaces_test)
endif()
