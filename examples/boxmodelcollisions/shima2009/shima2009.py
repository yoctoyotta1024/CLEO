"""
Copyright (c) 2024 MPI-M, Clara Bayley


----- CLEO -----
File: shima2009.py
Project: shima2009
Created Date: Friday 17th November 2023
Author: Clara Bayley (CB)
Additional Contributors:
-----
License: BSD 3-Clause "New" or "Revised" License
https://opensource.org/licenses/BSD-3-Clause
-----
File Description:
Script generates input files, runs CLEO 0-D box model executables for collisions
with selected collision kernels, e.g. Golovin's kernel or Berry 1967's Hydrodynamic kernel.
Then plots results comparable to Shima et al. 2009 Fig. 2.
"""

# %%
### -------------------------------- IMPORTS ------------------------------- ###
import argparse
import shutil
import subprocess
import sys
from pathlib import Path

from ruamel.yaml import YAML

# %%
### --------------------------- PARSE ARGUMENTS ---------------------------- ###
parser = argparse.ArgumentParser()
parser.add_argument(
    "path2CLEO", type=Path, help="Absolute path to CLEO directory (for cleopy)"
)
parser.add_argument("path2build", type=Path, help="Absolute path to build directory")
parser.add_argument(
    "src_config_filename",
    type=Path,
    help="Absolute path to source configuration YAML file",
)
parser.add_argument(
    "--kernels",
    nargs="*",
    choices=["golovin", "hydro1", "hydro2"],
    type=str,
    help="kernel examples to run",
)
parser.add_argument(
    "--do_inputfiles",
    action="store_true",  # default is False
    help="Generate initial condition binary files",
)
parser.add_argument(
    "--do_run_executable",
    action="store_true",  # default is False
    help="Run executable",
)
parser.add_argument(
    "--do_plot_results",
    action="store_true",  # default is False
    help="Plot results of example",
)
parser.add_argument(
    "--ensemble_size",
    type=int,
    default=1,
    help="Number of runs, each with its own seed 1..ensemble_size and its own initial "
    "superdroplets, plotted together",
)
args = parser.parse_args()

# %%
### -------------------------- INPUT PARAMETERS ---------------------------- ###
### --- command line parsed arguments --- ###
path2CLEO = args.path2CLEO
path2build = args.path2build
src_config_filename = args.src_config_filename
kernels = args.kernels
ensemble_size = args.ensemble_size

### --- additional/derived arguments --- ###
tmppath = path2build / "tmp"
sharepath = path2build / "share"
binpath = path2build / "bin"
savefigpath = binpath

kernel_configs = {}  # kernel: [config_filename, config_params]

isfigures = [False, True]  # booleans for [showing, saving] initialisation figures

if "golovin" in kernels:
    k = "golovin"
    cf = path2build / "tmp" / f"shima2009_{k}_config.yaml"
    cp = {
        "constants_filename": str(path2CLEO / "libs" / "cleoconstants.hpp"),
        "grid_filename": str(sharepath / "shima2009_dimlessGBxboundaries.dat"),
        "COLLTSTEP": 1,
        "maxnsupers": 4096,
        "initsupers_filename": str(sharepath / f"shima2009_{k}_dimlessSDsinit.dat"),
        "setup_filename": str(binpath / f"shima2009_{k}_setup.txt"),
        "zarrbasedir": str(binpath / f"shima2009_{k}_sol.zarr"),
    }
    kernel_configs[k] = [cf, cp]

if "hydro1" in kernels:
    k = "hydro1"
    cf = path2build / "tmp" / f"shima2009_{k}_config.yaml"
    cp = {
        "constants_filename": str(path2CLEO / "libs" / "cleoconstants.hpp"),
        "grid_filename": str(sharepath / "shima2009_dimlessGBxboundaries.dat"),
        "COLLTSTEP": 1,
        "maxnsupers": 4096,
        "initsupers_filename": str(sharepath / f"shima2009_{k}_dimlessSDsinit.dat"),
        "setup_filename": str(binpath / f"shima2009_{k}_setup.txt"),
        "zarrbasedir": str(binpath / f"shima2009_{k}_sol.zarr"),
    }
    kernel_configs[k] = [cf, cp]

if "hydro2" in kernels:
    k = "hydro2"
    cf = path2build / "tmp" / f"shima2009_{k}_config.yaml"
    cp = {
        "constants_filename": str(path2CLEO / "libs" / "cleoconstants.hpp"),
        "grid_filename": str(sharepath / "shima2009_dimlessGBxboundaries.dat"),
        "COLLTSTEP": 0.1,
        "maxnsupers": 8192,
        "initsupers_filename": str(sharepath / f"shima2009_{k}_dimlessSDsinit.dat"),
        "setup_filename": str(binpath / f"shima2009_{k}_setup.txt"),
        "zarrbasedir": str(binpath / f"shima2009_{k}_sol.zarr"),
    }
    kernel_configs[k] = [cf, cp]

executables = {
    "golovin": "golcolls",
    "hydro1": "berrycolls",
    "hydro2": "berrycolls",
}


# %%
### ------------------------- FUNCTION DEFINITIONS ------------------------- ###
def inputfiles(
    path2CLEO,
    path2build,
    tmppath,
    sharepath,
    binpath,
    savefigpath,
    src_config_filename,
    config_filename,
    config_params,
    kernel,
    gen_config,
    gen_gbxs,
    gen_supers,
    isfigures,
):
    from cleopy import editconfigfile

    ### --- ensure build, share and bin directories exist --- ###
    if path2CLEO == path2build:
        raise ValueError("build directory cannot be CLEO")
    path2build.mkdir(exist_ok=True)
    tmppath.mkdir(exist_ok=True)
    sharepath.mkdir(exist_ok=True)
    binpath.mkdir(exist_ok=True)
    if savefigpath is not None:
        savefigpath.mkdir(exist_ok=True)

    ### --- copy src_config_filename into tmp and edit parameters --- ###
    if gen_config:
        config_filename.unlink(missing_ok=True)  # delete any existing config
        shutil.copy(src_config_filename, config_filename)
        editconfigfile.edit_config_params(config_filename, config_params)

    ### --- delete any existing initial conditions --- ###
    yaml = YAML()
    with open(config_filename, "r") as file:
        config = yaml.load(file)
    if gen_gbxs:
        Path(config["inputfiles"]["grid_filename"]).unlink(missing_ok=True)
    if gen_supers:
        Path(config["initsupers"]["initsupers_filename"]).unlink(missing_ok=True)

    ### --- input binary files generation --- ###
    # equivalent to ``import shima2009_inputfiles`` followed by
    # ``shima2009_inputfiles.main(path2CLEO, path2build, ...)``
    inputfiles_script = (
        path2CLEO
        / "examples"
        / "boxmodelcollisions"
        / "shima2009"
        / "shima2009_inputfiles.py"
    )
    python = sys.executable
    cmd = [
        python,
        inputfiles_script,
        path2CLEO,
        path2build,
        config_filename,
        kernel,
    ]
    if gen_gbxs:
        cmd.append("--gen_gbxs")
    if gen_supers:
        cmd.append("--gen_supers")
    if isfigures[0]:
        cmd.append("--show_figures")
    if isfigures[1]:
        cmd.append("--save_figures")
        cmd.append(f"--savefigpath={savefigpath}")
    print(" ".join([str(c) for c in cmd]))
    subprocess.run(cmd, check=True)


def seed_config(config_filename, seed):
    """config file of one ensemble member, e.g. tmp/shima2009_golovin_config_seed3.yaml"""
    return config_filename.with_name(
        f"{config_filename.stem}_seed{seed}{config_filename.suffix}"
    )


def ensemble_inputfiles(
    path2CLEO,
    path2build,
    tmppath,
    sharepath,
    binpath,
    src_config_filename,
    config_filename,
    config_params,
    kernel,
    ensemble_size,
):
    """one config and one initial superdroplets file per seed 1..ensemble_size.
    The grid is the same for every run, so it is not generated again here."""
    initsupers = Path(config_params["initsupers_filename"])
    for seed in range(1, ensemble_size + 1):
        seed_initsupers = initsupers.with_name(
            f"{initsupers.stem}_seed{seed}{initsupers.suffix}"
        )
        seed_params = config_params | {
            "seed": seed,
            "initsupers_filename": str(seed_initsupers),
        }
        inputfiles(
            path2CLEO,
            path2build,
            tmppath,
            sharepath,
            binpath,
            None,
            src_config_filename,
            seed_config(config_filename, seed),
            seed_params,
            kernel,
            True,  # gen_config
            False,  # gen_gbxs
            True,  # gen_supers
            [False, False],  # isfigures
        )


def ensemble_outputs(config_filename, ensemble_size):
    """setup file and dataset of each run: as in the config, or for an ensemble
    one bin/seed{seed}/ folder per run (with {seed} left in for the plotting script)"""
    yaml = YAML()
    with open(config_filename, "r") as file:
        config = yaml.load(file)
    setupfile = Path(config["outputdata"]["setup_filename"])
    dataset = Path(config["outputdata"]["zarrbasedir"])
    if ensemble_size > 1:
        setupfile = setupfile.parent / "seed{seed}" / setupfile.name
        dataset = dataset.parent / "seed{seed}" / dataset.name
    return setupfile, dataset


def run_ensemble(executable, config_filename, ensemble_size):
    """run the executable once per seed 1..ensemble_size with that seed's config
    (from ensemble_inputfiles), each into its own folder"""
    from cleopy import editconfigfile

    setupfile, dataset = ensemble_outputs(config_filename, ensemble_size)
    for seed in range(1, ensemble_size + 1):
        seed_setupfile = Path(str(setupfile).replace("{seed}", str(seed)))
        seed_dataset = Path(str(dataset).replace("{seed}", str(seed)))
        seed_setupfile.parent.mkdir(exist_ok=True)
        seed_config_filename = seed_config(config_filename, seed)
        editconfigfile.edit_config_params(
            seed_config_filename,
            {
                "setup_filename": str(seed_setupfile),
                "zarrbasedir": str(seed_dataset),
            },
        )
        run_executable(executable, seed_config_filename)


def run_executable(executable, config_filename):
    ### --- delete any existing output dataset and setup files --- ###
    yaml = YAML()
    with open(config_filename, "r") as file:
        config = yaml.load(file)
    Path(config["outputdata"]["setup_filename"]).unlink(missing_ok=True)
    shutil.rmtree(Path(config["outputdata"]["zarrbasedir"]), ignore_errors=True)

    ### --- run executable with given config file --- ###
    cmd = [executable, config_filename]
    print(" ".join([str(c) for c in cmd]))
    subprocess.run(cmd, check=True)


def plot_results(path2CLEO, config_filename, savefigpath, kernel, ensemble_size):
    plotting_script = (
        path2CLEO
        / "examples"
        / "boxmodelcollisions"
        / "shima2009"
        / "shima2009_plotting.py"
    )
    python = sys.executable

    yaml = YAML()
    with open(config_filename, "r") as file:
        config = yaml.load(file)
    grid_filename = Path(config["inputfiles"]["grid_filename"])
    setupfile, dataset = ensemble_outputs(config_filename, ensemble_size)

    # equivalent to ``import shima2009_plotting`` followed by
    # ``shima2009_plotting.main(path2CLEO, savefigpath, ...)``
    cmd = [
        python,
        plotting_script,
        f"--path2CLEO={path2CLEO}",
        f"--savefigpath={savefigpath}",
        f"--grid_filename={grid_filename}",
        f"--setupfile={setupfile}",
        f"--dataset={dataset}",
        f"--kernel={kernel}",
        f"--ensemble_size={ensemble_size}",
    ]
    print(" ".join([str(c) for c in cmd]))
    subprocess.run(cmd, check=True)


# %%
### --------------------- RUN EXAMPLE FOR EACH KERNEL ---------------------- ###
for kernel, [config_filename, config_params] in kernel_configs.items():
    if args.do_inputfiles:
        gen_config = True
        gen_gbxs = True
        gen_supers = True
        inputfiles(
            path2CLEO,
            path2build,
            tmppath,
            sharepath,
            binpath,
            savefigpath,
            src_config_filename,
            config_filename,
            config_params,
            kernel,
            gen_config,
            gen_gbxs,
            gen_supers,
            isfigures,
        )
        if ensemble_size > 1:
            ensemble_inputfiles(
                path2CLEO,
                path2build,
                tmppath,
                sharepath,
                binpath,
                src_config_filename,
                config_filename,
                config_params,
                kernel,
                ensemble_size,
            )

    if args.do_run_executable:
        executable = (
            path2build / "examples" / "boxmodelcollisions" / "src" / executables[kernel]
        )
        if ensemble_size == 1:
            run_executable(executable, config_filename)
        else:
            run_ensemble(executable, config_filename, ensemble_size)

    if args.do_plot_results:
        plot_results(path2CLEO, config_filename, savefigpath, kernel, ensemble_size)
