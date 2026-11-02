# Called from the clean generated package directory, never the local work tree.
set(cosserat_install_options)
if(NOT PROJECT_IS_TOP_LEVEL)
    list(APPEND cosserat_install_options RELOCATABLE "plugins")
endif()
sofa_create_package_with_targets(
    PACKAGE_NAME CosseratShell PACKAGE_VERSION ${PROJECT_VERSION}
    TARGETS CosseratShell AUTO_SET_TARGET_PROPERTIES
    INCLUDE_SOURCE_DIR "${COSSERAT_SOURCE_ROOT}/src"
    INCLUDE_INSTALL_DIR Cosserat OPTIMIZE_BUILD_DIR OFF
    ${cosserat_install_options})
