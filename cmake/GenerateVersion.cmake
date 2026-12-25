# cmake/GenerateVersion.cmake
# Run at BUILD time (cmake -P) to regenerate auto_show_version.C from git.
# Expects: SOURCE_DIR, OUTPUT_FILE, MODULE_DIR
include("${MODULE_DIR}/WriteIfDifferent.cmake")

set(GIT_BRANCH "")
set(GIT_REVISION "")
set(GIT_DIFF "")
find_package(Git QUIET)
if (GIT_FOUND AND EXISTS "${SOURCE_DIR}/.git")
    execute_process(COMMAND ${GIT_EXECUTABLE} --no-optional-locks rev-parse --abbrev-ref HEAD
        WORKING_DIRECTORY "${SOURCE_DIR}" OUTPUT_VARIABLE GIT_BRANCH
        OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
    execute_process(COMMAND ${GIT_EXECUTABLE} --no-optional-locks rev-parse HEAD
        WORKING_DIRECTORY "${SOURCE_DIR}" OUTPUT_VARIABLE GIT_REVISION
        OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
    execute_process(COMMAND ${GIT_EXECUTABLE} --no-optional-locks diff HEAD
        WORKING_DIRECTORY "${SOURCE_DIR}" OUTPUT_VARIABLE GIT_DIFF
        ERROR_QUIET)
endif()
if (NOT GIT_BRANCH)
    set(GIT_BRANCH "unknown")
endif()
if (NOT GIT_REVISION)
    set(GIT_REVISION "unknown")
endif()

if (GIT_DIFF STREQUAL "")
    write_if_different("${OUTPUT_FILE}"
"#include <stdio.h>
void auto_show_version(FILE *fp) {
   fprintf (fp,\"\\n\");
   fprintf (fp,\"Git Branch   ${GIT_BRANCH}\\n\");
   fprintf (fp,\"Git Revision ${GIT_REVISION}\\n\");
   fprintf (fp,\"Git Status   clean\\n\");
   fprintf (fp,\"\\n\");
}
")
else()
    string(HEX "${GIT_DIFF}" GIT_DIFF_HEX)
    string(REGEX REPLACE "([0-9a-f][0-9a-f])" "0x\\1," GIT_DIFF_BYTES "${GIT_DIFF_HEX}")
    string(REGEX REPLACE "((0x[0-9a-f][0-9a-f],){16})" "\\1\n  " GIT_DIFF_BYTES "${GIT_DIFF_BYTES}")
    write_if_different("${OUTPUT_FILE}"
"#include <stdio.h>
static const unsigned char kEnzoGitDiff[] = {
  ${GIT_DIFF_BYTES}
};
void auto_show_version(FILE *fp) {
   fprintf (fp,\"\\n\");
   fprintf (fp,\"Git Branch   ${GIT_BRANCH}\\n\");
   fprintf (fp,\"Git Revision ${GIT_REVISION}\\n\");
   fprintf (fp,\"Git Status   modified\\n\");
   fprintf (fp,\"\\n=== BEGIN GIT DIFF ===\\n\");
   fwrite (kEnzoGitDiff, 1, sizeof(kEnzoGitDiff), fp);
   fprintf (fp,\"=== END GIT DIFF ===\\n\\n\");
}
")
endif()
