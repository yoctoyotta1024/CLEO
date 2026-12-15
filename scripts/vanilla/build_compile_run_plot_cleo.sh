#!/bin/bash

### ============================================================ ###
###                        Vanilla script                        ###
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
###   buildtype        serial threads openmp (default: serial)
###   compilername     gcc (default: gcc)
###   stacksize_limit  unchanged (kB)
###   CLEO_MAKE_JOBS   8
###
###   steps            configure,compile,inputs,run,plot,all (default: all)
###                    The run stage generates input files and runs the executable.
###
### Supported examples (see common/examples.sh for full details):
###   as2017 cuspbifurc breakup coalescence shima2009 constthermo2d divfree2d
###   eurec4a1d rainshaft1d python_bindings roughpaper unit_tests
###   Note: fromfile, fromfile_irreg and bubble3d need an HPC machine
###   (levante or jupiter).
### ============================================================ ###

set -e

### ---------------- machine configuration ------------- ###
export CLEO_MACHINE="vanilla"
machine_default_buildtype="serial"
machine_buildtypes=(serial threads openmp)
machine_compilers=(gcc)
machine_examples=(
  as2017 cuspbifurc breakup coalescence shima2009 constthermo2d divfree2d
  eurec4a1d rainshaft1d python_bindings roughpaper unit_tests
)
# TODO(CB): allow ``fromfile``, ``fromfile_irreg`` and ``bubble3d`` to run on vanilla machines
#           (also update their vanilla tabs in docs/source/usage/examples/examples_list.rst)
machine_default_stacksize=""
machine_default_make_jobs=8
### ---------------------------------------------------- ###

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../common" &>/dev/null && pwd)/build_compile_run_plot_cleo.sh"
build_compile_run_plot_cleo "$@"
