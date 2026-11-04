function(cosseratshell_spdlog_ranges_compatibility)
    # Detect through imported targets, not a machine-specific /usr/include path.
    # Keep the compatibility include private to the locally built dependency.
    if(NOT TARGET tight_inclusion)
        return()
    endif()
    # Imported targets found in Tight-Inclusion's sibling directory are not
    # necessarily visible here. Reuse its selected package in this directory.
    if(NOT TARGET spdlog::spdlog_header_only)
        find_package(spdlog CONFIG QUIET)
    endif()
    if(NOT TARGET spdlog::spdlog_header_only)
        return()
    endif()
    get_target_property(_cs_tight_imported tight_inclusion IMPORTED)
    get_target_property(_cs_spdlog_imported spdlog::spdlog_header_only IMPORTED)
    if(_cs_tight_imported OR NOT _cs_spdlog_imported)
        # A prebuilt dependency needs no shim. Source-built spdlog uses the version
        # requested by Tight-Inclusion's own recipe, rather than a system package.
        unset(_cs_tight_imported)
        unset(_cs_spdlog_imported)
        return()
    endif()
    
    include(CMakePushCheckState)
    include(CheckCXXSourceCompiles)
    cmake_push_check_state(RESET)
    set(CMAKE_REQUIRED_LIBRARIES spdlog::spdlog_header_only)
    set(CMAKE_REQUIRED_DEFINITIONS -DFMT_HEADER_ONLY)
    # Re-probe when reconfiguring: the selected spdlog package can change.
    unset(COSSERATSHELL_SPDLOG_HAS_RANGES CACHE)
    check_cxx_source_compiles("
        #include <spdlog/spdlog.h>
        #include <spdlog/fmt/ranges.h>
        int main() { return 0; }
    " COSSERATSHELL_SPDLOG_HAS_RANGES)
    if(NOT COSSERATSHELL_SPDLOG_HAS_RANGES)
        unset(COSSERATSHELL_SPDLOG_EXTERNAL_FMT_HAS_RANGES CACHE)
        check_cxx_source_compiles("
            #include <spdlog/spdlog.h>
            #ifndef SPDLOG_FMT_EXTERNAL
            #error This compatibility header requires external fmt.
            #endif
            #include <fmt/ranges.h>
            #include <vector>
            int main() {
                const std::vector<int> values{1, 2};
                return fmt::format(\"{}\", values).empty();
            }
        " COSSERATSHELL_SPDLOG_EXTERNAL_FMT_HAS_RANGES)
        if(COSSERATSHELL_SPDLOG_EXTERNAL_FMT_HAS_RANGES)
            target_include_directories(tight_inclusion PRIVATE
                "${CMAKE_CURRENT_FUNCTION_LIST_DIR}/compat")
            message(STATUS "CosseratShell: using local external-fmt ranges compatibility header")
        else()
            message(WARNING
                "Selected spdlog has no ranges header and external fmt is unavailable. "
                "Provide a compatible spdlog package through spdlog_DIR.")
        endif()
    endif()
    cmake_pop_check_state()
    unset(_cs_tight_imported)
    unset(_cs_spdlog_imported)
endfunction()
