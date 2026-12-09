"""
Copyright (c) 2025 MPI-M, Clara Bayley


----- CLEO -----
File: breakup_inputfiles.py
Project: boxmodelcollisions
Created Date: Friday 22nd August 2025
Author: Clara Bayley (CB)
Additional Contributors:
-----
License: BSD 3-Clause "New" or "Revised" License
https://opensource.org/licenses/BSD-3-Clause
-----
File Description:
Script for generating input files for CLEO 0-D box model for collisions using
selected collision kernels with breakup (e.g. Low and Lists's) in a way
comparable to Shima et al. 2009 Fig. 2(b)
"""


# %%
### ------------------------- FUNCTION DEFINITIONS ------------------------- ###
def parse_arguments():
    import argparse
    from pathlib import Path

    parser = argparse.ArgumentParser()
    parser.add_argument(
        "path2CLEO", type=Path, help="Absolute path to CLEO directory (for cleopy)"
    )
    parser.add_argument(
        "path2build", type=Path, help="Absolute path to build directory"
    )
    parser.add_argument(
        "config_filename", type=Path, help="Absolute path to configuration YAML file"
    )
    parser.add_argument(
        "kernel",
        type=str,
        choices=[
            "berry",
            "constcoal",
            "consteffhydro",
            "long1974",
            "simmel",
            "lowlist",
            "straub",
            "szakallurbich",
            "testikstraub",
        ],
        help="kernel example to run",
    )
    parser.add_argument(
        "--gen_gbxs",
        action="store_true",  # default is False
        help="Generate gridbox boundaries binary file conditions",
    )
    parser.add_argument(
        "--gen_supers",
        action="store_true",  # default is False
        help="Generate initial superdroplet conditions binary file",
    )
    parser.add_argument(
        "--savefigpath",
        type=Path,
        default=None,
        help="Directory to save initialiation figures in (is save_figures is True)",
    )
    parser.add_argument(
        "--show_figures",
        action="store_true",  # default is False
        help="Show initialiation figures",
    )
    parser.add_argument(
        "--save_figures",
        action="store_true",  # default is False
        help="Save initialiation figures in savefigpath",
    )
    return parser.parse_args()


# %%
### -------------------------------- MAIN ---------------------------------- ###
def main(
    path2CLEO,
    path2build,
    config_filename,
    kernel,
    gen_gbxs=False,
    gen_supers=False,
    savefigpath=None,
    show_figures=False,
    save_figures=False,
):
    from pathlib import Path

    import numpy as np
    from ruamel.yaml import YAML

    from cleopy import geninitconds
    from cleopy.initsuperdropsbinary_src import attrsgen, probdists, rgens

    if path2CLEO == path2build:
        raise ValueError("build directory cannot be CLEO")

    ### --- Load the config YAML file --- ###
    yaml = YAML()
    with open(config_filename, "r") as file:
        config = yaml.load(file)
    pyconfig = config["python_inputfiles"]

    ### ------------------------ INPUT PARAMETERS -------------------------- ###
    ### --- required CLEO cleoconstants.hpp file --- ###
    constants_filename = Path(config["inputfiles"]["constants_filename"])

    ### --- plots of initial conditions --- ###
    isfigures = [
        show_figures,
        save_figures,
    ]  # booleans for [showing, saving] initialisation figures
    SDgbxs2plt = "all"  # gbxindex of initial SDs to plot if any(isfigures) (nb. "all" can be very slow)

    ### --- settings for 0-D Model gridbox boundaries --- ###
    zgrid = np.asarray([0, pyconfig["zgrid"]])
    xgrid = np.asarray([0, pyconfig["xgrid"]])
    ygrid = np.asarray([0, pyconfig["ygrid"]])

    ### --- settings for initial superdroplets --- ###
    # settings for superdroplet coordinates
    nsupers = int(config["domain"]["maxnsupers"])

    # settings for superdroplet attributes
    dryradius = pyconfig["dryradius"]
    coord3gen = None  # do not generate superdroplet coords
    coord1gen = None
    coord2gen = None

    # radius distribution from exponential in droplet volume
    rspan = list(pyconfig["rspan"])
    volexpr0 = pyconfig["volexpr0"]
    numconc = pyconfig["numconc"]

    # attribute generators
    xiprobdist = probdists.VolExponential(volexpr0, rspan)
    radiigen = rgens.SampleLog10RadiiGen(rspan)  # radii are sampled from rspan [m]
    dryradiigen = rgens.MonoAttrGen(dryradius)

    ### --------------------- BINARY FILES GENERATION ---------------------- ###
    ### ----- write gridbox boundaries binary ----- ###
    grid_filename = Path(config["inputfiles"]["grid_filename"])
    if gen_gbxs:
        geninitconds.generate_gridbox_boundaries(
            grid_filename,
            zgrid,
            xgrid,
            ygrid,
            constants_filename,
            isprintinfo=True,
            isfigures=isfigures,
            savefigpath=savefigpath,
        )

    ### ----- write initial superdroplets binary ----- ###
    if gen_supers:
        initsupers_filename = Path(config["initsupers"]["initsupers_filename"])
        initattrsgen = attrsgen.AttrsGenerator(
            radiigen, dryradiigen, xiprobdist, coord3gen, coord1gen, coord2gen
        )
        geninitconds.generate_initial_superdroplet_conditions(
            initattrsgen,
            initsupers_filename,
            config_filename,
            constants_filename,
            grid_filename,
            nsupers,
            numconc,
            isprintinfo=True,
            isfigures=isfigures,
            savefigpath=savefigpath,
            gbxs2plt=SDgbxs2plt,
            savelabel=f"_{kernel}",
        )


# %%
### --------------------------- RUN PROGRAM -------------------------------- ###
if __name__ == "__main__":
    args = parse_arguments()
    main(
        args.path2CLEO,
        args.path2build,
        args.config_filename,
        args.kernel,
        gen_gbxs=args.gen_gbxs,
        gen_supers=args.gen_supers,
        savefigpath=args.savefigpath,
        show_figures=args.show_figures,
        save_figures=args.save_figures,
    )
