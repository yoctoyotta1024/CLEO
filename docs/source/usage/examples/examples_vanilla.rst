.. _examples_vanilla:

Examples on "Vanilla" Machines
===============================

Having :ref:`installed plotcleo<install_plotcleo>`, the following instructions are intended to guide you
through running each example using the bash scripts in ``scripts/vanilla/``. See
:ref:`how the bash scripts work<how_bashscripts_work>` for an overview of these scripts.


.. _configurebash_vanilla:

Configure the Bash Scripts
--------------------------

Every example is run with the same job script, ``scripts/vanilla/cpu.sh``.
Before using it for the first time, you will need to set the paths in the section at the top of
the script marked ``paths (EDIT THESE FOR YOUR SITE)``:

.. code-block:: console

  export CLEO_PATH2CLEO="${CLEO_PATH2CLEO:-$(pwd)}"
  export CLEO_PYTHON="${CLEO_PYTHON:-${CLEO_PATH2CLEO}/.venv/bin/python3}"
  export CLEO_YACYAXTROOT="${CLEO_YACYAXTROOT:-<PATH/TO/YACYAXT/INSTALL>}"

You will need to configure ``cpu.sh`` in the following ways:

* Set the path to your YAC and YAXT installations:

  replace ``<PATH/TO/YACYAXT/INSTALL>`` with the path to the directory containing a directory for each
  compiler (e.g. ``gcc/``), each with your yac and yaxt directories inside (see
  :ref:`how to install YAC and YAXT<install_yac>`).

* Use your Python version:

  by default ``CLEO_PYTHON`` is the Python interpreter in the ``.venv`` which ``uv`` creates in your
  Cleo directory. If you use a different one, replace this path with the path to your Python
  interpreter. (*hint*: if you used ``uv`` to install python for Cleo, you can find the interpreter
  path via ``uv python find``.)

Instead of editing the job script, you can also set these variables in your terminal, or add them to
your ``.bashrc`` or ``.bash_profile`` file, before using the job script, e.g.

.. code-block:: console

  export CLEO_YACYAXTROOT=your/path/to/yacyaxtroot

The job script stops with an error if any of these paths are still set to their ``<...>``
placeholders. *Note*: unless you export ``CLEO_PATH2CLEO``, it is the directory you execute
the job script from, so then execute it from your Cleo directory.

.. admonition:: On a vanilla machine, Cleo uses the MPI compiler wrappers ``mpic++`` and ``mpicc``
   (and ``cmake``) found in your ``PATH``, skipping any which do not work (e.g. broken wrappers
   from Anaconda). On some systems you may need to specify the compilers used by these wrappers.
   For example, on a Mac with Homebrew-installed OpenMPI and GCC-16, to prevent the clang
   compiler being used by default you may need to add:

   .. code-block:: console

     export CC=gcc-16
     export CXX=g++-16
     export OMPI_CC=gcc-16
     export OMPI_CXX=g++-16
     export OMPI_FC=gfortran-16

You can optionally configure the job script in the following ways:

* Choose which examples to run:

  edit the ``examples`` list in the ``configuration`` section of the job script. Each entry
  states an example, its build configuration and its compiler, e.g. ``"as2017 serial gcc"``. You
  can instead choose one example when you execute the job script (see below).

* Choose your build configuration:

  choose which parallelism to utilise via the ``buildtype``. The options are
  ``serial``, ``threads`` or ``openmp``. The default is ``serial``.

* Choose your compiler:

  choose which compilers to use via the ``compilername``. The only option on a vanilla
  machine is ``gcc`` (via MPI wrappers).

* Choose your build directory:

  by default each example is built in its own directory inside your Cleo directory, e.g. the
  Arabas and Shima 2017 example in ``[CLEO_PATH2CLEO]/build_adia0d/as2017/``. To use a different
  directory, set ``CLEO_PATH2BUILD`` in the job script's optional settings (or export it) to that
  exact directory. Because every example would then share it, this only works when you run a
  single example.

* Build from scratch:

  delete the example's build directory, e.g. ``rm -rf [CLEO_PATH2CLEO]/build_const2d``, before
  configuring Cleo with CMake again, e.g. after changing your compiler or build configuration.


.. _executebash_vanilla:

Execute the Bash Scripts
------------------------

From your Cleo directory (or anywhere, if you exported ``CLEO_PATH2CLEO``), execute the job script:

.. code-block:: console

  $ scripts/vanilla/cpu.sh [steps] [example] [buildtype] [compilername]

All the arguments are optional:

* ``steps``: a comma-separated list of the steps to do, ``configure``, ``compile``, ``inputs``,
  ``run`` and ``plot``, or ``all`` (the default) for all of them (see
  :ref:`running the examples<examples>`).

* ``example``: the example to run. If it is not given, every example in the job script's
  ``examples`` list is run.

* ``buildtype`` and ``compilername``: the build configuration and compiler for the example. If
  they are not given, the defaults for a vanilla machine are used.

For example, to build Cleo, compile the executable, run and plot the Arabas and Shima 2017
example using OpenMP:

.. code-block:: console

  $ scripts/vanilla/cpu.sh all as2017 openmp

and then, having changed e.g. the example's configuration file, to recompile, generate the input
files, run and plot it again without reconfiguring Cleo:

.. code-block:: console

  $ scripts/vanilla/cpu.sh compile,inputs,run,plot as2017 openmp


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

    1. :ref:`Configure the bash scripts<configurebash_vanilla>`.

    2. Execute the job script, e.g. from your Cleo directory:

    .. code-block:: console

      $ scripts/vanilla/cpu.sh all as2017

    The plot produced, by default called ``${CLEO_PATH2CLEO}/build_adia0d/as2017/bin/as2017fig.png``, should be
    similar to figure 5 from Arabas and Shima 2017 :cite:`arabasshima2017`.

  .. dropdown:: b) Cusp Bifurcation
    :animate: fade-in-slide-down

    1. :ref:`Configure the bash scripts<configurebash_vanilla>`.

    2. Execute the job script, e.g. from your Cleo directory:

    .. code-block:: console

      $ scripts/vanilla/cpu.sh all cuspbifurc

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

    1. :ref:`Configure the bash scripts<configurebash_vanilla>`.

    2. Execute the job script, e.g. from your Cleo directory:

    .. code-block:: console

      $ scripts/vanilla/cpu.sh all shima2009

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

    1. :ref:`Configure the bash scripts<configurebash_vanilla>`.

    2. Execute the job script, e.g. from your Cleo directory:

    .. code-block:: console

      $ scripts/vanilla/cpu.sh all breakup

    By default kernels including collision-coalescence, breakup and rebound will be compiled and
    run. You can change this by editing
    ``--kernels berry constcoal lowlist szakallurbich testikstraub straub``
    in the ``breakup`` entry of ``scripts/common/examples.sh``.

  .. dropdown:: c) Coalescence
    :animate: fade-in-slide-down

    1. :ref:`Configure the bash scripts<configurebash_vanilla>`.

    2. Execute the job script, e.g. from your Cleo directory:

    .. code-block:: console

      $ scripts/vanilla/cpu.sh all coalescence

    By default four collision-coalescence kernels will be compiled and run. You
    can change this by editing ``--kernels berry simmel long consteffhydro``
    in the ``coalescence`` entry of ``scripts/common/examples.sh``.


.. dropdown:: Divergence Free Motion
  :animate: fade-in

  This example is run from the ``examples/divfreemotion/divfree2d.py`` script.

  1. :ref:`Configure the bash scripts<configurebash_vanilla>`.

  2. Execute the job script, e.g. from your Cleo directory:

  .. code-block:: console

    $ scripts/vanilla/cpu.sh all divfree2d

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

    1. :ref:`Configure the bash scripts<configurebash_vanilla>`.

    2. Execute the job script, e.g. from your Cleo directory:

    .. code-block:: console

      $ scripts/vanilla/cpu.sh all rainshaft1d

    Several plots and animations are produced by this example. If you would like to compare to our
    reference solutions please :ref:`contact us <contact>`.


  .. dropdown:: The EUREC4A 1-D Rainshaft
    :animate: fade-in-slide-down

    This example is a variant on the 1-d rainshaft, it runs analagously but with different inputs,
    outputs, microphysics and boundary conditions, and it produces some different plots.
    It is run from the ``examples/eurec4a1d/eurec4a1d.py`` script.

    1. :ref:`Configure the bash scripts<configurebash_vanilla>`.

    2. Execute the job script, e.g. from your Cleo directory:

    .. code-block:: console

      $ scripts/vanilla/cpu.sh all eurec4a1d


.. dropdown:: Constant 2-D Thermodynamics
  :animate: fade-in

  This example is run from the ``examples/constthermo2d/constthermo2d.py`` script.

  1. :ref:`Configure the bash scripts<configurebash_vanilla>`.

  2. Execute the job script, e.g. from your Cleo directory:

  .. code-block:: console

    $ scripts/vanilla/cpu.sh all constthermo2d

  Several plots and animations are produced by this example. If you would like to compare to our
  reference solutions please :ref:`contact us <contact>`.


.. dropdown:: Python Bindings
  :animate: fade-in

  This example is run from the ``examples/python_bindings/python_bindings.py`` script.

  1. :ref:`Configure the bash scripts<configurebash_vanilla>`.

  2. Execute the job script, e.g. from your Cleo directory:

  .. code-block:: console

    $ scripts/vanilla/cpu.sh all python_bindings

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

  1. :ref:`Configure the bash scripts<configurebash_vanilla>`.

  2. Execute the job script, e.g. from your Cleo directory:

  .. code-block:: console

    $ scripts/vanilla/cpu.sh all roughpaper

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
