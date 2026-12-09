.. _examples_jupiter:

Examples on JUPITER
===================

Having :ref:`installed plotcleo<install_plotcleo>`, the following instructions are intended to guide you
through running each example using the bash scripts in ``scripts/jupiter/``. See
:ref:`how the bash scripts work<how_bashscripts_work>` for an overview of these scripts.

*Note*: on JUPITER, Cleo is built for the Grace CPUs and, with the GPU job script
``scripts/jupiter/gpu.sh``, for the Hopper GPUs of the booster partition. Both job scripts
therefore run on the booster partition.

*Note*: JUPITER's compute nodes have no internet access, but building Cleo does (CMake downloads
some of Cleo's dependencies, e.g. Kokkos). So always build Cleo and compile the examples on a
login node with ``configure,compile``, and then submit a job with ``inputs,run,plot``. This is also
true when building from scratch.


.. _configurebash_jupiter:

Configure the Bash Scripts
--------------------------

Every example is run with the same job script, ``scripts/jupiter/cpu.sh``
(or ``scripts/jupiter/gpu.sh`` to use GPUs).
Before using it for the first time, you will need to set the paths in the section at the top of
the script marked ``paths (EDIT THESE FOR YOUR SITE)``:

.. code-block:: console

  export CLEO_PATH2CLEO="${CLEO_PATH2CLEO:-${SLURM_SUBMIT_DIR:-$(pwd)}}"
  export CLEO_PYTHON="${CLEO_PYTHON:-${CLEO_PATH2CLEO}/.venv/bin/python3}"
  export CLEO_YACYAXTROOT="${CLEO_YACYAXTROOT:-<PATH/TO/YACYAXT/INSTALL>}"

You will need to configure ``cpu.sh`` and ``gpu.sh`` in the following ways:

* Set the path to your YAC and YAXT installations:

  replace ``<PATH/TO/YACYAXT/INSTALL>`` with the path to the directory containing a directory for each
  compiler (e.g. ``gcc/``), each with your yac and yaxt directories inside (see
  :ref:`how to install YAC and YAXT<install_yac>`).

* Use your Python version:

  by default ``CLEO_PYTHON`` is the Python interpreter in the ``.venv`` which ``uv`` creates in your
  Cleo directory. If you use a different one, replace this path with the path to your Python
  interpreter. (*hint*: if you used ``uv`` to install python for Cleo, you can find the interpreter
  path via ``uv python find``.)

* Set your Slurm options:

  replace ``<YOUR_ACCOUNT>`` in the ``#SBATCH --account`` line at the top of the job script with
  your project account. You may also want to change e.g. the ``--time``.

  *Note*: the number of threads each example uses is set by ``num_threads`` in its configuration
  file (e.g. 128 for the constant 2-D thermodynamics example), so make sure it is not larger
  than the job script's ``--cpus-per-task``.

Instead of editing the job script, you can also set these variables in your terminal, or add them to
your ``.bashrc`` or ``.bash_profile`` file, before using the job script, e.g.

.. code-block:: console

  export CLEO_YACYAXTROOT=your/path/to/yacyaxtroot

The job script stops with an error if any of these paths are still set to their ``<...>``
placeholders. *Note*: unless you export ``CLEO_PATH2CLEO``, it is the directory you submit the
job script from, so then submit it from your Cleo directory.

You can optionally configure the job script in the following ways:

* Choose which examples to run:

  edit the ``examples`` list in the ``configuration`` section of the job script. Each entry
  states an example, its build configuration and its compiler, e.g. ``"as2017 serial gcc"``. You
  can instead choose one example when you submit the job script (see below).

* Choose your build configuration:

  choose which parallelism to utilise via the ``buildtype``. The options are
  ``serial``, ``threads``, ``openmp`` or ``cuda``. The default is ``openmp``. *Note*: setting ``buildtype`` to
  ``cuda`` requires you to use the GPU job script, ``gpu.sh``, and also uses OpenMP on the host.

* Choose your compiler:

  choose which compilers to use via the ``compilername``. The only option on JUPITER is
  ``gcc`` (via MPI wrappers).

* Choose your build directory:

  by default each example is built in its own directory inside your Cleo directory, e.g. the
  Arabas and Shima 2017 example in ``[CLEO_PATH2CLEO]/build_adia0d/as2017/``. To use a different
  directory, set ``CLEO_PATH2BUILD`` in the job script's optional settings (or export it) to that
  exact directory. Because every example would then share it, this only works when you run a
  single example.

* Build from scratch:

  delete the example's build directory, e.g. ``rm -rf [CLEO_PATH2CLEO]/build_const2d``, before
  configuring Cleo with CMake again, e.g. after changing your compiler or build configuration.


.. _executebash_jupiter:

Execute the Bash Scripts
------------------------

From your Cleo directory, submit the job script to Slurm:

.. code-block:: console

  $ sbatch scripts/jupiter/cpu.sh [steps] [example] [buildtype] [compilername]

(or ``gpu.sh`` in place of ``cpu.sh`` to use GPUs). Submit the job script from your Cleo
directory, because this is how the job script finds Cleo, or export ``CLEO_PATH2CLEO`` first.

All the arguments are optional:

* ``steps``: a comma-separated list of the steps to do, ``configure``, ``compile``, ``inputs``,
  ``run`` and ``plot``, or ``all`` (the default) for all of them (see
  :ref:`running the examples<examples>`).

* ``example``: the example to run. If it is not given, every example in the job script's
  ``examples`` list is run.

* ``buildtype`` and ``compilername``: the build configuration and compiler for the example. If
  they are not given, the defaults for JUPITER are used, except that ``gpu.sh`` always uses the
  ``cuda`` build configuration.

For example, to build Cleo and compile the executable for the constant 2-D thermodynamics
example on a login node, and then submit a job to run and plot it:

.. code-block:: console

  $ scripts/jupiter/cpu.sh configure,compile constthermo2d
  $ sbatch scripts/jupiter/cpu.sh inputs,run,plot constthermo2d


The Examples
------------

.. dropdown:: Adiabatic Parcel
  :animate: fade-in

  The examples, ``as2017.py`` and ``cuspbifurc.py``, in ``examples/adiabaticparcel/`` are for a
  0-D model of a parcel of air expanding and contracting adiabatically with a two-way coupling between
  the SDM microphysics and the thermodynamics. The setup mimics that in Arabas and Shima 2017
  section 7 :cite:`arabasshima2017`. *Note*: due to numerical differences, the conditions for cusp
  bifurcation and the plots will not be exactly identical to this reference.

  .. dropdown:: a) Arabas and Shima 2017
    :animate: fade-in-slide-down

    1. :ref:`Configure the bash scripts<configurebash_jupiter>`.

    2. Build Cleo and compile the example on a login node, then submit the job script to run
    and plot it, e.g. from your Cleo directory:

    .. code-block:: console

      $ scripts/jupiter/cpu.sh configure,compile as2017
      $ sbatch scripts/jupiter/cpu.sh inputs,run,plot as2017

    The plot produced, by default called ``${CLEO_PATH2CLEO}/build_adia0d/as2017/bin/as2017fig.png``, should be
    similar to figure 5 from Arabas and Shima 2017 :cite:`arabasshima2017`.

  .. dropdown:: b) Cusp Bifurcation
    :animate: fade-in-slide-down

    1. :ref:`Configure the bash scripts<configurebash_jupiter>`.

    2. Build Cleo and compile the example on a login node, then submit the job script to run
    and plot it, e.g. from your Cleo directory:

    .. code-block:: console

      $ scripts/jupiter/cpu.sh configure,compile cuspbifurc
      $ sbatch scripts/jupiter/cpu.sh inputs,run,plot cuspbifurc

    The plots produced, by default called ``${CLEO_PATH2CLEO}/build_adia0d/cuspbifurc/bin/cuspbifurc_validation.png`` and
    ``${CLEO_PATH2CLEO}/build_adia0d/cuspbifurc/bin/cuspbifurc_SDgrowth.png`` illustrate an example of cusp bifurcation, analagous
    to the third column of figure 5 from Arabas and Shima 2017 :cite:`arabasshima2017`.


.. dropdown:: Box Model Collisions
  :animate: fade-in

  These examples, ``shima2009.py``, ``coalescence.py`` and ``breakup.py``, in
  ``examples/boxmodelcollisions/shima2009/``, ``examples/boxmodelcollisions/coalescence/`` and
  ``examples/boxmodelcollisions/breakup/`` are for a 0-D box model with various collision kernels.
  The setup mimics that in Shima et al. 2009 section 5.1.4 :cite:`shima2009`. *Note*: due to the
  randomness of the initial super-droplet conditions and the collision algorithm, each run of
  these examples will not be completely identical, but they should be reasonably similar, and
  have the same mean behaviour.

  .. container:: large-text

    **The Collision Kernels:**

  *Golovin*

  The ``shima2009.py`` example models collision-coalescence using Golovin's kernel.

  The plot produced, by default called ``${CLEO_PATH2CLEO}/build_colls0d/shima2009/bin/golovin_validation.png``,
  should be similar to Fig.2(a) of Shima et al. 2009 :cite:p:`shima2009`.

  *Hydrodynamic*

  The ``shima2009.py`` example models collision-coalescence using the hydrodynamic kernel with
  Berry's parameterisation of the collision efficiency :cite:`berry1967`.

  The plot produced, by default called ``${CLEO_PATH2CLEO}/build_colls0d/shima2009/bin/hydro_validation_[X].png``,
  should be similar to Fig.2(b) of Shima et al. 2009 :cite:p:`shima2009`.

  *Other Hydrodynamic Kernels*

  The ``coalescence.py`` example models collision-coalescence (without breakup or rebound) using
  the hydrodynamic kernel with four different formulations: Berry's parameterisation of the
  collision efficiency :cite:`berry1967` (``berry``), a constant collision efficiency
  (``consteffhydro``), and Long's collision efficiency as given by equation 13 of Simmel et al. 2002
  :cite:`simmel2002` (``simmel``), and finally Long's polynomial approximation to the
  hydrodynamic kernel :cite:`long1974` (``long``).

  This example produces a plot for each kernel, by default called
  ``${CLEO_PATH2CLEO}/build_colls0d/coalescence/bin/[kernel]_validation.png``, and a plot comparing
  all the kernels, ``${CLEO_PATH2CLEO}/build_colls0d/coalescence/bin/coalescence_validation.png``.

  *Low and List*

  The ``breakup.py`` example models collision-coalescence-rebound-breakup using the hydrodynamic
  kernel as given by equation 9(a,b) of Berry 1967 :cite:`berry1967`,
  and the coalescence/breakup/rebound probability from Low and List 1982(a) :cite:`lowlist1982a`
  (see also McFarquhar 2004 :cite:`mcfarquhar2004`). If breakup occurs, a constant
  number of fragments is produced.

  This example produces a plot, by default called ``${CLEO_PATH2CLEO}/build_colls0d/breakup/bin/lowlist_validation.png``.

  *Szakáll and Urbich*

  The ``breakup.py`` example models collision-coalescence-rebound-breakup using
  the hydrodynamic kernel as given by equation 9(a,b) of Berry 1967 :cite:`berry1967`, and the
  coalescence/breakup/rebound probability from Szakáll and Urbich 2018 :cite:`szakall2018`.
  If breakup occurs, a constant number of fragments is produced.

  This example produces a plot, by default called ``${CLEO_PATH2CLEO}/build_colls0d/breakup/bin/szakallurbich_validation.png``.

  *Testik and Straub*

  The ``breakup.py`` example models collision-coalescence-rebound-breakup using
  the hydrodynamic kernel as given by equation 9(a,b) of Berry 1967 :cite:`berry1967`, and the
  coalescence/breakup/rebound probability based on section 4 of Testik et al. 2011 (figure 12)
  :cite:`testik2011` (first proposed in :cite:`testik2009`), as well as coalescence efficiency and number of fragements
  produced from Straub et al. 2010 and Schlottke et al. 2010 respectively (:cite:`schlottke2010`, :cite:`straub2010`).

  This example produces a plot, by default called ``${CLEO_PATH2CLEO}/build_colls0d/breakup/bin/testikstraub_validation.png``.

  *Straub*

  The ``breakup.py`` example models collision-coalescence-breakup (without rebound) using
  the hydrodynamic kernel as given by equation 9(a,b) of Berry 1967 :cite:`berry1967`, and the
  coalescence efficiency from equation 3 of Straub et al. 2010 :cite:`straub2010` (with the
  definition of terms from Schlottke et al. 2010 :cite:`schlottke2010`) to decide between
  coalescence and breakup. The number of fragments produced by breakup is based on the collision
  kinetic energy, as for the Testik and Straub kernel.

  This example produces a plot, by default called ``${CLEO_PATH2CLEO}/build_colls0d/breakup/bin/straub_validation.png``.

  .. container:: large-text

    **Running the Box Model Collisions Examples:**

  .. dropdown:: a) Shima et al. 2009
    :animate: fade-in-slide-down

    1. :ref:`Configure the bash scripts<configurebash_jupiter>`.

    2. Build Cleo and compile the example on a login node, then submit the job script to run
    and plot it, e.g. from your Cleo directory:

    .. code-block:: console

      $ scripts/jupiter/cpu.sh configure,compile shima2009
      $ sbatch scripts/jupiter/cpu.sh inputs,run,plot shima2009

    By default the golovin executable and two examples using the ``berrycolls`` executable will be
    compiled and run. You can change this by editing ``--kernels golovin hydro1 hydro2`` in
    the ``shima2009`` entry of ``scripts/common/examples.sh``.

    **Golovin**

    This example models collision-coalescence using Golovin's kernel.

    The plot produced, by default called ``${CLEO_PATH2CLEO}/build_colls0d/shima2009/bin/golovin_validation.png``, should be
    comparable to Fig.2(a) of Shima et al. 2009 :cite:p:`shima2009`.

    **Hydro1 and Hydro2**

    These examples model collision-coalescence using the hydrodynamic kernel with Berry's
    parameterisation of the collision efficiency :cite:`berry1967`. The two
    examples use almost identical initial conditions and collision timesteps, as in Shima et al.
    2009 :cite:p:`shima2009`.

    The plots produced, by default called ``${CLEO_PATH2CLEO}/build_colls0d/shima2009/bin/hydro_validation_1.png`` and
    ``${CLEO_PATH2CLEO}/build_colls0d/shima2009/bin/hydro_validation_2.png``, should be comparable to
    Fig.2(b) and Fig.2(c) of Shima et al. 2009 :cite:p:`shima2009`.

  .. dropdown:: b) Breakup
    :animate: fade-in-slide-down

    1. :ref:`Configure the bash scripts<configurebash_jupiter>`.

    2. Build Cleo and compile the example on a login node, then submit the job script to run
    and plot it, e.g. from your Cleo directory:

    .. code-block:: console

      $ scripts/jupiter/cpu.sh configure,compile breakup
      $ sbatch scripts/jupiter/cpu.sh inputs,run,plot breakup

    By default kernels including collision-coalescence, breakup and rebound will be compiled and
    run. You can change this by editing
    ``--kernels berry constcoal lowlist szakallurbich testikstraub straub``
    in the ``breakup`` entry of ``scripts/common/examples.sh``.

  .. dropdown:: c) Coalescence
    :animate: fade-in-slide-down

    1. :ref:`Configure the bash scripts<configurebash_jupiter>`.

    2. Build Cleo and compile the example on a login node, then submit the job script to run
    and plot it, e.g. from your Cleo directory:

    .. code-block:: console

      $ scripts/jupiter/cpu.sh configure,compile coalescence
      $ sbatch scripts/jupiter/cpu.sh inputs,run,plot coalescence

    By default four collision-coalescence kernels will be compiled and run. You
    can change this by editing ``--kernels berry simmel long consteffhydro``
    in the ``coalescence`` entry of ``scripts/common/examples.sh``.


.. dropdown:: Divergence Free Motion
  :animate: fade-in

  This example is run from the ``examples/divfreemotion/divfree2d.py`` script.

  1. :ref:`Configure the bash scripts<configurebash_jupiter>`.

  2. Build Cleo and compile the example on a login node, then submit the job script to run
  and plot it, e.g. from your Cleo directory:

  .. code-block:: console

    $ scripts/jupiter/cpu.sh configure,compile divfree2d
    $ sbatch scripts/jupiter/cpu.sh inputs,run,plot divfree2d

  This example plots the motion of super-droplets without a terminal velocity in a 2-D divergence
  free wind field. It produces a plot showing the motion of a sample of super-droplets, by default
  called ``${CLEO_PATH2CLEO}/build_divfree2d/bin/divfree2d_motion2d_validation.png``. The number of super-droplets in the domain
  should remain constant over time, as shown in the plot produced and by default called
  ``${CLEO_PATH2CLEO}/build_divfree2d/bin/divfree2d_maxnsupers_validation.png``.


.. dropdown:: 1-D Rainshafts
  :animate: fade-in

  .. dropdown:: The Original 1-D Rainshaft
    :animate: fade-in-slide-down

    This example is run from the ``examples/rainshaft1d/rainshaft1d.py`` script.

    1. :ref:`Configure the bash scripts<configurebash_jupiter>`.

    2. Build Cleo and compile the example on a login node, then submit the job script to run
    and plot it, e.g. from your Cleo directory:

    .. code-block:: console

      $ scripts/jupiter/cpu.sh configure,compile rainshaft1d
      $ sbatch scripts/jupiter/cpu.sh inputs,run,plot rainshaft1d

    Several plots and animations are produced by this example. If you would like to compare to our
    reference solutions please :ref:`contact us <contact>`.


  .. dropdown:: The EUREC4A 1-D Rainshaft
    :animate: fade-in-slide-down

    This example is a variant on the 1-d rainshaft, it runs analagously but with different inputs,
    outputs, microphysics and boundary conditions, and it produces some different plots.
    It is run from the ``examples/eurec4a1d/eurec4a1d.py`` script.

    1. :ref:`Configure the bash scripts<configurebash_jupiter>`.

    2. Build Cleo and compile the example on a login node, then submit the job script to run
    and plot it, e.g. from your Cleo directory:

    .. code-block:: console

      $ scripts/jupiter/cpu.sh configure,compile eurec4a1d
      $ sbatch scripts/jupiter/cpu.sh inputs,run,plot eurec4a1d


.. dropdown:: Constant 2-D Thermodynamics
  :animate: fade-in

  This example is run from the ``examples/constthermo2d/constthermo2d.py`` script.

  1. :ref:`Configure the bash scripts<configurebash_jupiter>`.

  2. Build Cleo and compile the example on a login node, then submit the job script to run
  and plot it, e.g. from your Cleo directory:

  .. code-block:: console

    $ scripts/jupiter/cpu.sh configure,compile constthermo2d
    $ sbatch scripts/jupiter/cpu.sh inputs,run,plot constthermo2d

  Several plots and animations are produced by this example. If you would like to compare to our
  reference solutions please :ref:`contact us <contact>`.


.. dropdown:: 3-D Thermodynamics From File (CPU only)
  :animate: fade-in

  *Note: currently these examples are not GPU compatible, therefore they can only be run with
  ``cpu.sh``, not ``gpu.sh``.*

  The examples, ``fromfile.py`` and ``fromfile_irreg.py``, in ``examples/fromfile/`` and
  ``examples/fromfile_irreg/`` are for a 3-D domain with time varying thermodynamics read from
  binary files. The ``fromfile_irreg.py`` example uses an irregular 3-D grid. These examples run
  the executable with MPI via ``srun``, by default with 4 MPI processes (``--ntasks=4`` in their
  entries of ``scripts/common/examples.sh``).

  .. dropdown:: a) Regular Grid
    :animate: fade-in-slide-down

    1. :ref:`Configure the bash scripts<configurebash_jupiter>`.

    2. Build Cleo and compile the example on a login node, then submit the job script to run
    and plot it, e.g. from your Cleo directory:

    .. code-block:: console

      $ scripts/jupiter/cpu.sh configure,compile fromfile
      $ sbatch scripts/jupiter/cpu.sh inputs,run,plot fromfile

    The plots produced, by default called ``${CLEO_PATH2CLEO}/build_fromfile/bin/ntasks4/fromfile_motion2d_validation.png``
    and ``${CLEO_PATH2CLEO}/build_fromfile/bin/ntasks4/fromfile_maxnsupers_validation.png``, show the motion of a
    sample of super-droplets and the number of super-droplets in the domain over time.

  .. dropdown:: b) Irregular Grid
    :animate: fade-in-slide-down

    1. :ref:`Configure the bash scripts<configurebash_jupiter>`.

    2. Build Cleo and compile the example on a login node, then submit the job script to run
    and plot it, e.g. from your Cleo directory:

    .. code-block:: console

      $ scripts/jupiter/cpu.sh configure,compile fromfile_irreg
      $ sbatch scripts/jupiter/cpu.sh inputs,run,plot fromfile_irreg

    The plots produced are analagous to the regular grid example's, by default in
    ``${CLEO_PATH2CLEO}/build_fromfile_irreg/bin/ntasks4/``.


.. dropdown:: 3-D Bubble (CPU only)
  :animate: fade-in

  *Note: currently this example is not GPU compatible, therefore it can only be run with
  ``cpu.sh``, not ``gpu.sh``.*

  This example is run from the ``examples/bubble3d/bubble3d.py`` script. It couples Cleo to the
  dynamics of ICON's bubble test case via YAC, so it requires Cleo to be built with the ``gcc``
  compiler and :ref:`YAC and YAXT<install_yac>` to be installed. Unlike the other examples,
  the input files / output files directories are set independently from the build directory, through
  ``path2experiment=[...]`` in the ``bubble3d`` entry of ``scripts/common/examples.sh``. This is so
  that the structure of the example's build vs. input/output directories can be analogous to ICON's.
  Additionally, this example reads the ICON grid and data files from the directory given by
  ``path2iconfiles``, and copies the YAC coupling configuration from ``src_yac_config_filename``;
  both of these, along with ``path2experiment``, are also set in the ``bubble3d`` entry of
  ``scripts/common/examples.sh``. You will need to edit these paths to point to your
  own bubble experiment and ICON grid/data directories on JUPITER.

  1. :ref:`Configure the bash scripts<configurebash_jupiter>`.

  2. Build Cleo and compile the example on a login node, then submit the job script to run
  and plot it, e.g. from your Cleo directory:

  .. code-block:: console

    $ scripts/jupiter/cpu.sh configure,compile bubble3d
    $ sbatch scripts/jupiter/cpu.sh inputs,run,plot bubble3d

  Plots of the super-droplets' motion and of the thermodynamics are produced, by default called
  ``${CLEO_PATH2CLEO}/build_bubble3d/bin/bubble_motion.png`` and ``${CLEO_PATH2CLEO}/build_bubble3d/bin/bubble_[variable].png``.


.. dropdown:: Python Bindings
  :animate: fade-in

  This example is run from the ``examples/python_bindings/python_bindings.py`` script.

  1. :ref:`Configure the bash scripts<configurebash_jupiter>`.

  2. Build Cleo and compile the example on a login node, then submit the job script to run
  and plot it, e.g. from your Cleo directory:

  .. code-block:: console

    $ scripts/jupiter/cpu.sh configure,compile python_bindings
    $ sbatch scripts/jupiter/cpu.sh inputs,run,plot python_bindings

  No plots are produced by this example but it should run sucessfully multiple times and produce
  ``no plotting script for python bindings example`` messages. Please note the output during
  time-stepping may not be ordered due to parallel execution.


.. dropdown:: Roughpaper → Towards Your Own Experiment
  :animate: fade-in

  In ``CLEO/roughpaper`` we provide a source of inspiration for you to run your own experiment with
  Cleo. ``roughpaper`` is not an example with a reference solution, but it acts analogously and
  demonstrates most of the settings you can choose from when designing your own experiment.
  See our :ref:`tutorial <tutorial_new_example>` for more information
  on how to create your own experiment and how roughpaper can be useful for that.

  ``roughpaper`` is not in the job scripts' default ``examples`` list, however, if you wish to
  do so, you can run the roughpaper setup with Cleo's bash scripts just like you would for
  an example. ``roughpaper`` builds and runs the executable ``cleocoupledsdm`` from
  ``roughpaper/src/main.cpp`` with the configuration file ``roughpaper/src/config/config.yaml``.
  Its input files are made by ``roughpaper/roughpaper_inputfiles.py`` and the run is driven by
  ``roughpaper/roughpaper.py``, all in an analogous way to Cleo's actual examples.

  1. :ref:`Configure the bash scripts<configurebash_jupiter>`.

  2. Build Cleo and compile the executable on a login node, then submit the job script to run
  it, e.g. from your Cleo directory:

  .. code-block:: console

    $ scripts/jupiter/cpu.sh configure,compile roughpaper
    $ sbatch scripts/jupiter/cpu.sh inputs,run,plot roughpaper

  To adapt the roughpaper setup, edit ``roughpaper/src/main.cpp``, ``roughpaper/src/main_impl.hpp``,
  ``roughpaper/src/config/config.yaml``, ``roughpaper/roughpaper.py``, and
  ``roughpaper/roughpaper_inputfiles.py``. If your new roughpaper executable uses different
  coupled dynamics (e.g. ``cvode`` or ``yac``), also change ``-DCLEO_COUPLED_DYNAMICS`` in the
  ``roughpaper`` entry of ``scripts/common/examples.sh`` and build from scratch
  (delete your build directory first). Again, rather than edit roughpaper, we recommend you build
  your own experiment as explained :ref:`by the tutorial<tutorial_new_example>`.

  Figures of the initial conditions are saved by default in ``${CLEO_PATH2CLEO}/build_roughpaper/bin/``
  and the output dataset is ``${CLEO_PATH2CLEO}/build_roughpaper/bin/SDMdata.zarr``. No plots
  of the results are made.


Extension
---------
Explore ``examples/exampleplotting`` which gives examples of how to plot output from Cleo
with ``cleopy`` and ``plotcleo``, a few examples are demonstrated in the
``examples/exampleplotting/exampleplotting.py`` script.

Finished!
---------

Want to learn more? Edit an example or create your own simulation? Take a look into Cleo's
:doc:`programming guide<../../prog_guide/prog_guide>` to find out how...
