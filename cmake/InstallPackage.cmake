# Called from the clean generated package directory, never the local work tree.
set(cosseratshell_install_options)
if(NOT PROJECT_IS_TOP_LEVEL)
    list(APPEND cosseratshell_install_options RELOCATABLE "plugins")
endif()
sofa_create_package_with_targets(
    PACKAGE_NAME CosseratShell PACKAGE_VERSION ${PROJECT_VERSION}
    TARGETS CosseratShell AUTO_SET_TARGET_PROPERTIES
    INCLUDE_SOURCE_DIR "${COSSERATSHELL_SOURCE_ROOT}/src"
    INCLUDE_INSTALL_DIR CosseratShell OPTIMIZE_BUILD_DIR OFF
    ${cosseratshell_install_options})
