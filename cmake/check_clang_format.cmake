if(NOT DEFINED CLANG_FORMAT_EXECUTABLE)
  message(FATAL_ERROR "CLANG_FORMAT_EXECUTABLE is required")
endif()

if(NOT DEFINED FORMAT_FILES)
  message(FATAL_ERROR "FORMAT_FILES is required")
endif()

foreach(source_file IN LISTS FORMAT_FILES)
  execute_process(
    COMMAND "${CLANG_FORMAT_EXECUTABLE}" --dry-run --Werror "${source_file}"
    RESULT_VARIABLE format_result
    OUTPUT_VARIABLE format_output
    ERROR_VARIABLE format_error
  )
  if(NOT format_result EQUAL 0)
    message(SEND_ERROR
      "clang-format check failed for ${source_file}\n${format_output}${format_error}")
  endif()
endforeach()
