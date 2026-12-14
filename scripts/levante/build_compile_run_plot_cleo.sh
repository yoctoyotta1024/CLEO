#!/bin/bash

### ============================================================ ###
###                        Levante script                        ###
### ============================================================ ###
###
### Usage:
###   ./build_compile_run_plot_cleo.sh [example] [buildtype] [compilername] \
###                                    [path2CLEO] [path2build] [build_flags] \
###                                    [yacyaxtroot] [enabledebug] \
###                                    [stacksize_limit] [steps]
###
###   All arguments are optional; pass "" to keep a default.
###   path2build is the exact build directory (default: <path2CLEO>/build_xxx).
###   The arguments are the same on every machine, see
###   common/build_compile_run_plot_cleo.sh for their full description.
###
### Machine defaults / supported values:
###   buildtype        serial threads openmp cuda (default: openmp)
###   compilername     gcc intel (default: gcc)
###   stacksize_limit  204800 (kB)
###   CLEO_MAKE_JOBS   32
###
###   steps            configure,compile,inputs,run,plot,all (default: all)
###                    The run stage generates input files and runs the executable.
###
### Supported examples (see common/examples.sh for full details):
###   as2017 cuspbifurc breakup coalescence shima2009 constthermo2d divfree2d
###   eurec4a1d rainshaft1d python_bindings fromfile
###   fromfile_irreg bubble3d roughpaper unit_tests
###   Note: cuda and the python_bindings example require compilername=gcc.
### ============================================================ ###

set -e

### ---------------- machine configuration ------------- ###
export CLEO_MACHINE="levante"
machine_default_buildtype="openmp"
machine_buildtypes=(serial threads openmp cuda)
machine_compilers=(gcc intel)
machine_examples=(
  as2017 cuspbifurc breakup coalescence shima2009 constthermo2d divfree2d
  eurec4a1d rainshaft1d python_bindings fromfile
  fromfile_irreg bubble3d roughpaper unit_tests
)
machine_default_stacksize="204800"
machine_default_make_jobs=32

machine_check_inputs() {
  if [[ "${buildtype}" == "cuda" && "${compilername}" != "gcc" ]]; then
    echo "Error: CUDA build on Levante requires compilername='gcc'."
    exit 1
  fi
  if [[ "${example}" == "python_bindings" && "${compilername}" != "gcc" ]]; then
    echo "Error: the python_bindings example on Levante requires compilername='gcc'."
    exit 1
  fi
}
### ---------------------------------------------------- ###

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../common" &>/dev/null && pwd)/build_compile_run_plot_cleo.sh"
build_compile_run_plot_cleo "$@"
