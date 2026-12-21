foreach(check VerifyTSP VerifyScalar VerifyRegular VerifyDerivativeOrder VerifySelectedOutput)
  add_executable(${check} Validation/${check}.cpp)
  target_link_libraries(${check} PRIVATE tsp_mmsi)
  add_test(NAME ${check} COMMAND ${check})
  set_tests_properties(${check} PROPERTIES TIMEOUT 240)
endforeach()

find_package(Python3 QUIET COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
  foreach(check VerifyWorkflow VerifyShell)
    add_test(NAME ${check} COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/Validation/${check}.py"
      --bin-dir "$<TARGET_FILE_DIR:Work1_GravityEstimate>")
    set_tests_properties(${check} PROPERTIES TIMEOUT 240)
  endforeach()
endif()
