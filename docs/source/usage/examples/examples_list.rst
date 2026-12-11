.. _examples_list:

The Examples
============

Having :ref:`installed plotcleo<install_plotcleo>` and
:ref:`configured your job script<configure_jobscript>`, you can run each of the examples below.
Choose your machine in any of the tabs and every tab on this page will show the commands for that
machine (see :ref:`your machine<examples_machines>` for what is specific to it).


.. dropdown:: Adiabatic Parcel
  :animate: fade-in

  The examples, ``as2017.py`` and ``cuspbifurc.py``, in ``examples/adiabaticparcel/`` are for a
  0-D model of a parcel of air expanding and contracting adiabatically with a two-way coupling between
  the SDM microphysics and the thermodynamics. The setup mimics that in Arabas and Shima 2017
  section 7 :cite:`arabasshima2017`. *Note*: due to numerical differences, the conditions for cusp
  bifurcation and the plots will not be exactly identical to this reference.

  .. dropdown:: a) Arabas and Shima 2017
    :animate: fade-in-slide-down

    Run it with your :ref:`job script<execute_jobscript>`, e.g. from your Cleo directory:

    .. tab-set::
      :sync-group: machine

      .. tab-item:: Vanilla
        :sync: vanilla

        .. code-block:: console

          $ scripts/vanilla/cpu.sh all as2017

      .. tab-item:: Levante
        :sync: levante

        .. code-block:: console

          $ sbatch scripts/levante/cpu.sh all as2017

      .. tab-item:: JUPITER
        :sync: jupiter

        .. code-block:: console

          $ scripts/jupiter/cpu.sh configure,compile as2017
          $ sbatch scripts/jupiter/cpu.sh inputs,run,plot as2017

    The plot produced, by default called ``${CLEO_PATH2CLEO}/build_adia0d/as2017/bin/as2017fig.png``, should be
    similar to figure 5 from Arabas and Shima 2017 :cite:`arabasshima2017`.

  .. dropdown:: b) Cusp Bifurcation
    :animate: fade-in-slide-down

    Run it with your :ref:`job script<execute_jobscript>`, e.g. from your Cleo directory:

    .. tab-set::
      :sync-group: machine

      .. tab-item:: Vanilla
        :sync: vanilla

        .. code-block:: console

          $ scripts/vanilla/cpu.sh all cuspbifurc

      .. tab-item:: Levante
        :sync: levante

        .. code-block:: console

          $ sbatch scripts/levante/cpu.sh all cuspbifurc

      .. tab-item:: JUPITER
        :sync: jupiter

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

    Run it with your :ref:`job script<execute_jobscript>`, e.g. from your Cleo directory:

    .. tab-set::
      :sync-group: machine

      .. tab-item:: Vanilla
        :sync: vanilla

        .. code-block:: console

          $ scripts/vanilla/cpu.sh all shima2009

      .. tab-item:: Levante
        :sync: levante

        .. code-block:: console

          $ sbatch scripts/levante/cpu.sh all shima2009

      .. tab-item:: JUPITER
        :sync: jupiter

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

    With ``--ensemble_size N`` (e.g. added to ``script_args`` in the ``shima2009`` entry of
    ``scripts/common/examples.sh``), the example runs N times, each run with its own random initial
    super-droplets and its own seed for the collisions, and plots all runs together in one figure
    (their mean, with mean :math:`\pm` 1 standard deviation shaded). Cleo's CI runs this example
    with N = 30 and checks it against the analytical solution, see :doc:`../for_develop/ci`.

    .. figure:: ../../figs/ci_golovin_validation.png
      :width: 80%
      :align: center

      The Golovin example with ``--ensemble_size 30``, as plotted by Cleo's CI.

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

    Run it with your :ref:`job script<execute_jobscript>`, e.g. from your Cleo directory:

    .. tab-set::
      :sync-group: machine

      .. tab-item:: Vanilla
        :sync: vanilla

        .. code-block:: console

          $ scripts/vanilla/cpu.sh all breakup

      .. tab-item:: Levante
        :sync: levante

        .. code-block:: console

          $ sbatch scripts/levante/cpu.sh all breakup

      .. tab-item:: JUPITER
        :sync: jupiter

        .. code-block:: console

          $ scripts/jupiter/cpu.sh configure,compile breakup
          $ sbatch scripts/jupiter/cpu.sh inputs,run,plot breakup

    By default kernels including collision-coalescence, breakup and rebound will be compiled and
    run. You can change this by editing
    ``--kernels berry constcoal lowlist szakallurbich testikstraub straub``
    in the ``breakup`` entry of ``scripts/common/examples.sh``.

  .. dropdown:: c) Coalescence
    :animate: fade-in-slide-down

    Run it with your :ref:`job script<execute_jobscript>`, e.g. from your Cleo directory:

    .. tab-set::
      :sync-group: machine

      .. tab-item:: Vanilla
        :sync: vanilla

        .. code-block:: console

          $ scripts/vanilla/cpu.sh all coalescence

      .. tab-item:: Levante
        :sync: levante

        .. code-block:: console

          $ sbatch scripts/levante/cpu.sh all coalescence

      .. tab-item:: JUPITER
        :sync: jupiter

        .. code-block:: console

          $ scripts/jupiter/cpu.sh configure,compile coalescence
          $ sbatch scripts/jupiter/cpu.sh inputs,run,plot coalescence

    By default four collision-coalescence kernels will be compiled and run. You
    can change this by editing ``--kernels berry simmel long consteffhydro``
    in the ``coalescence`` entry of ``scripts/common/examples.sh``.


.. dropdown:: Divergence Free Motion
  :animate: fade-in

  This example is run from the ``examples/divfreemotion/divfree2d.py`` script.

  Run it with your :ref:`job script<execute_jobscript>`, e.g. from your Cleo directory:

  .. tab-set::
    :sync-group: machine

    .. tab-item:: Vanilla
      :sync: vanilla

      .. code-block:: console

        $ scripts/vanilla/cpu.sh all divfree2d

    .. tab-item:: Levante
      :sync: levante

      .. code-block:: console

        $ sbatch scripts/levante/cpu.sh all divfree2d

    .. tab-item:: JUPITER
      :sync: jupiter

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

    Run it with your :ref:`job script<execute_jobscript>`, e.g. from your Cleo directory:

    .. tab-set::
      :sync-group: machine

      .. tab-item:: Vanilla
        :sync: vanilla

        .. code-block:: console

          $ scripts/vanilla/cpu.sh all rainshaft1d

      .. tab-item:: Levante
        :sync: levante

        .. code-block:: console

          $ sbatch scripts/levante/cpu.sh all rainshaft1d

      .. tab-item:: JUPITER
        :sync: jupiter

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

    Run it with your :ref:`job script<execute_jobscript>`, e.g. from your Cleo directory:

    .. tab-set::
      :sync-group: machine

      .. tab-item:: Vanilla
        :sync: vanilla

        .. code-block:: console

          $ scripts/vanilla/cpu.sh all eurec4a1d

      .. tab-item:: Levante
        :sync: levante

        .. code-block:: console

          $ sbatch scripts/levante/cpu.sh all eurec4a1d

      .. tab-item:: JUPITER
        :sync: jupiter

        .. code-block:: console

          $ scripts/jupiter/cpu.sh configure,compile eurec4a1d
          $ sbatch scripts/jupiter/cpu.sh inputs,run,plot eurec4a1d


.. dropdown:: Constant 2-D Thermodynamics
  :animate: fade-in

  This example is run from the ``examples/constthermo2d/constthermo2d.py`` script.

  Run it with your :ref:`job script<execute_jobscript>`, e.g. from your Cleo directory:

  .. tab-set::
    :sync-group: machine

    .. tab-item:: Vanilla
      :sync: vanilla

      .. code-block:: console

        $ scripts/vanilla/cpu.sh all constthermo2d

    .. tab-item:: Levante
      :sync: levante

      .. code-block:: console

        $ sbatch scripts/levante/cpu.sh all constthermo2d

    .. tab-item:: JUPITER
      :sync: jupiter

      .. code-block:: console

        $ scripts/jupiter/cpu.sh configure,compile constthermo2d
        $ sbatch scripts/jupiter/cpu.sh inputs,run,plot constthermo2d

  Several plots and animations are produced by this example. If you would like to compare to our
  reference solutions please :ref:`contact us <contact>`.


.. dropdown:: 3-D Thermodynamics From File (HPC and CPU only)
  :animate: fade-in

  *Note: currently these examples cannot be run on a vanilla machine, and they are not GPU
  compatible, therefore they can only be run with ``cpu.sh``, not ``gpu.sh``.*

  The examples, ``fromfile.py`` and ``fromfile_irreg.py``, in ``examples/fromfile/`` and
  ``examples/fromfile_irreg/`` are for a 3-D domain with time varying thermodynamics read from
  binary files. The ``fromfile_irreg.py`` example uses an irregular 3-D grid. These examples run
  the executable with MPI via ``srun``, by default with 4 MPI processes (``--ntasks=4`` in their
  entries of ``scripts/common/examples.sh``).

  .. dropdown:: a) Regular Grid
    :animate: fade-in-slide-down

    Run it with your :ref:`job script<execute_jobscript>`, e.g. from your Cleo directory:

    .. tab-set::
      :sync-group: machine

      .. tab-item:: Vanilla
        :sync: vanilla

        Not available on a vanilla machine yet.

      .. tab-item:: Levante
        :sync: levante

        .. code-block:: console

          $ sbatch scripts/levante/cpu.sh all fromfile

      .. tab-item:: JUPITER
        :sync: jupiter

        .. code-block:: console

          $ scripts/jupiter/cpu.sh configure,compile fromfile
          $ sbatch scripts/jupiter/cpu.sh inputs,run,plot fromfile

    The plots produced, by default called ``${CLEO_PATH2CLEO}/build_fromfile/bin/ntasks4/fromfile_motion2d_validation.png``
    and ``${CLEO_PATH2CLEO}/build_fromfile/bin/ntasks4/fromfile_maxnsupers_validation.png``, show the motion of a
    sample of super-droplets and the number of super-droplets in the domain over time.

  .. dropdown:: b) Irregular Grid
    :animate: fade-in-slide-down

    Run it with your :ref:`job script<execute_jobscript>`, e.g. from your Cleo directory:

    .. tab-set::
      :sync-group: machine

      .. tab-item:: Vanilla
        :sync: vanilla

        Not available on a vanilla machine yet.

      .. tab-item:: Levante
        :sync: levante

        .. code-block:: console

          $ sbatch scripts/levante/cpu.sh all fromfile_irreg

      .. tab-item:: JUPITER
        :sync: jupiter

        .. code-block:: console

          $ scripts/jupiter/cpu.sh configure,compile fromfile_irreg
          $ sbatch scripts/jupiter/cpu.sh inputs,run,plot fromfile_irreg

    The plots produced are analagous to the regular grid example's, by default in
    ``${CLEO_PATH2CLEO}/build_fromfile_irreg/bin/ntasks4/``.


.. dropdown:: 3-D Bubble (HPC, CPU and GCC only)
  :animate: fade-in

  *Note: currently this example cannot be run on a vanilla machine, and it is not GPU compatible,
  therefore it can only be run with ``cpu.sh``, not ``gpu.sh``. Additionally, this example is not yet compatible with intel compilers
  on Levante, therefore it can only be run with ``gcc``, not ``intel``.*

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
  own bubble experiment and ICON grid/data directories on your machine.

  Run it with your :ref:`job script<execute_jobscript>`, e.g. from your Cleo directory:

  .. tab-set::
    :sync-group: machine

    .. tab-item:: Vanilla
      :sync: vanilla

      Not available on a vanilla machine yet.

    .. tab-item:: Levante
      :sync: levante

      .. code-block:: console

        $ sbatch scripts/levante/cpu.sh all bubble3d

    .. tab-item:: JUPITER
      :sync: jupiter

      .. code-block:: console

        $ scripts/jupiter/cpu.sh configure,compile bubble3d
        $ sbatch scripts/jupiter/cpu.sh inputs,run,plot bubble3d

  Plots of the super-droplets' motion and of the thermodynamics are produced, by default called
  ``${CLEO_PATH2CLEO}/build_bubble3d/bin/bubble_motion.png`` and ``${CLEO_PATH2CLEO}/build_bubble3d/bin/bubble_[variable].png``.


.. dropdown:: Python Bindings (GCC only)
  :animate: fade-in

  *Note: currently this example is not compatible with intel compilers on Levante, therefore it
  can only be run with ``gcc``, not ``intel``.*

  This example is run from the ``examples/python_bindings/python_bindings.py`` script.

  Run it with your :ref:`job script<execute_jobscript>`, e.g. from your Cleo directory:

  .. tab-set::
    :sync-group: machine

    .. tab-item:: Vanilla
      :sync: vanilla

      .. code-block:: console

        $ scripts/vanilla/cpu.sh all python_bindings

    .. tab-item:: Levante
      :sync: levante

      .. code-block:: console

        $ sbatch scripts/levante/cpu.sh all python_bindings

    .. tab-item:: JUPITER
      :sync: jupiter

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

  Run it with your :ref:`job script<execute_jobscript>`, e.g. from your Cleo directory:

  .. tab-set::
    :sync-group: machine

    .. tab-item:: Vanilla
      :sync: vanilla

      .. code-block:: console

        $ scripts/vanilla/cpu.sh all roughpaper

    .. tab-item:: Levante
      :sync: levante

      .. code-block:: console

        $ sbatch scripts/levante/cpu.sh all roughpaper

    .. tab-item:: JUPITER
      :sync: jupiter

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
