.. _examples:

Examples
========

There are various examples of Cleo, with different build configurations, domains, microphysics,
coupling, and super-droplet motion etc. They can be found in the ``CLEO/examples`` directory. If you
would like to a copy of the reference solutions please :ref:`contact us <contact>`.


.. _install_plotcleo:

Installing ``plotcleo``:
------------------------

Before being able to run the examples you will need to locally install the ``plotcleo`` python
package from the ``examples/exampleplotting/`` directory. E.g.

.. code-block:: console

  $ uv build examples/exampleplotting/plotcleo
  $ uv pip install examples/exampleplotting/plotcleo/dist/plotcleo-[version].tar.gz
  $ uv run python -c "import plotcleo"


Running Examples on Different Machines:
----------------------------------------

Each example can be run by building Cleo, compiling the relevant executable, and then running the
example's Python script. There are bash scripts in ``scripts/`` to help you to do all this
relatively smoothly on DKRZ's Levante HPC, on JSC's JUPITER HPC, or on a generic/arbitrary,
so-called "vanilla", machine.


.. _how_bashscripts_work:

The Bash Scripts
#################

Each machine has its own bash scripts directory (``scripts/vanilla/``, ``scripts/levante/`` or
``scripts/jupiter/``). Scripts which are common to all the machines are kept in
``scripts/common/``.

The bash scripts for every machine are organised in the same way and your entry point is either
the ``cpu.sh`` or ``gpu.sh`` script inside ``scripts/[your_machine]/`` for your machine.
(Alternatively you can call ``build_compile_run_plot_cleo.sh`` directly,
see below: :ref:`build_compile_run_plot_cleo`.)

Inside ``scripts/[your_machine]/`` you will find:

* ``cpu.sh`` (and ``gpu.sh`` on an HPC): your entry point; the job script(s) you execute,
  or submit with ``sbatch``, to run one or more of the examples
* ``build_compile_run_plot_cleo.sh``: the script the job scripts (``cpu.sh`` and ``gpu.sh``)
  call for each example. It states which examples, build configurations and compilers your
  machine supports
* ``build_flags.sh`` and ``runtime_settings.sh``: the compiler flags, Kokkos flags and runtime
  environment for your machine
* ``helpers/``: the packages/modules used by your machine (and the helper script for you to
  :ref:`install YAC and YAXT<install_yac>`). It's highly unlikely that you need to familiarise
  yourself with scripts inside ``helpers/``

Additionally, every example is setup once, for all machines, in ``scripts/common/examples.sh``.
This is where you can find (or change) an example's default build directory, CMake flags,
executable(s), its Python script and the arguments given to that Python script.

Running An Example
####################

Running an example has five steps:

1) ``configure``: **configure Cleo's build** (with CMake in your chosen build directory)
2) ``compile``: **compile Cleo's executable(s)** (only the ones relevant to the chosen example)
3) ``inputs``: **generate the example's input files** (by calling the example's Python script)
4) ``run``: **run the executable(s)** (by calling the example's Python script)
5) ``plot``: **plot the results** (by calling the example's Python script)

You choose which steps a job script does with a comma-separated list, or ``all`` (the default)
for all five. The steps are always done in the order above. For example:

* ``all``: configure, compile, generate the input files, run and plot
* ``configure,compile``: e.g. on an HPC's login node before submitting a job to run the example
* ``compile,inputs,run,plot``: recompile, then generate the input files, run and plot, reusing an
  existing build
* ``compile,run``: recompile and run again without generating new input files
* ``plot``: only plot the results again

*Note*: the ``configure`` step needs internet access, because CMake downloads some of Cleo's
dependencies (e.g. Kokkos) when it configures Cleo. On machines whose compute nodes have no
internet access, such as JUPITER, first do ``configure,compile`` on a login node, and then submit a
job which does ``inputs,run,plot``.


.. _configure_jobscript:

Configure Your Job Script
###########################

Every example is run with the same job script, ``scripts/[machine]/cpu.sh`` (or, on an HPC,
``scripts/[machine]/gpu.sh`` to use GPUs). Before using it for the first time, you will need to
set the paths in the section at the top of the script marked ``paths (EDIT THESE FOR YOUR SITE)``,
e.g. on a vanilla machine:

.. code-block:: console

  export CLEO_PATH2CLEO="${CLEO_PATH2CLEO:-$(pwd)}"
  export CLEO_PYTHON="${CLEO_PYTHON:-${CLEO_PATH2CLEO}/.venv/bin/python3}"
  export CLEO_YACYAXTROOT="${CLEO_YACYAXTROOT:-<PATH/TO/YACYAXT/INSTALL>}"

You will need to configure the job script(s) in the following ways:

* Set the path to your YAC and YAXT installations:

  replace ``<PATH/TO/YACYAXT/INSTALL>`` with the path to the directory containing a directory for
  each compiler (e.g. ``gcc/``), each with your yac and yaxt directories inside (see
  :ref:`how to install YAC and YAXT<install_yac>`).

* Use your Python version:

  by default ``CLEO_PYTHON`` is the Python interpreter in the ``.venv`` which ``uv`` creates in
  your Cleo directory. If you use a different one, replace this path with the path to your Python
  interpreter. (*hint*: if you used ``uv`` to install python for Cleo, you can find the
  interpreter path via ``uv python find``.)

* On an HPC, set your Slurm options:

  replace the ``<...>`` placeholders in the ``#SBATCH`` lines at the top of the job script (see
  :ref:`your machine<examples_machines>` for which ones). You may also want to change e.g. the
  ``--time``. *Note*: the number of threads each example uses is set by ``num_threads`` in its
  configuration file (e.g. 128 for the constant 2-D thermodynamics example), so make sure it is
  not larger than the job script's ``--cpus-per-task``.

Instead of editing the job script, you can also set these variables in your terminal, or add them
to your ``.bashrc`` or ``.bash_profile`` file, before using the job script, e.g.

.. code-block:: console

  export CLEO_YACYAXTROOT=your/path/to/yacyaxtroot

The job script stops with an error if any of these paths are still set to their ``<...>``
placeholders. *Note*: unless you export ``CLEO_PATH2CLEO``, it is the directory you execute (or
submit) the job script from, so then execute (or submit) it from your Cleo directory.

You can optionally configure the job script in the following ways:

* Choose which examples to run:

  edit the ``examples`` list in the ``configuration`` section of the job script. Each entry
  states an example, its build configuration and its compiler, e.g. ``"as2017 serial gcc"``. You
  can instead choose one example when you execute the job script (see below).

* Choose your build configuration and compiler:

  choose which parallelism to utilise via the ``buildtype`` (``serial``, ``threads``, ``openmp``
  or ``cuda``), and which compilers to use via the ``compilername``. The options and defaults
  depend on :ref:`your machine<examples_machines>`.

* Choose your build directory:

  by default each example is built in its own directory inside your Cleo directory, e.g. the
  Arabas and Shima 2017 example in ``[CLEO_PATH2CLEO]/build_adia0d/as2017/``. To use a different
  directory, set ``CLEO_PATH2BUILD`` in the job script's optional settings (or export it) to that
  exact directory. Because every example would then share it, this only works when you run a
  single example.


.. _execute_jobscript:

Execute Your Job Script
#########################

From your Cleo directory (or anywhere, if you exported ``CLEO_PATH2CLEO``), execute the job
script, or on an HPC submit it to Slurm with ``sbatch``:

.. code-block:: console

  $ scripts/[machine]/cpu.sh [steps] [example] [buildtype] [compilername]

All the arguments are optional:

* ``steps``: a comma-separated list of the steps to do (see above), or ``all`` (the default).

* ``example``: the example to run. If it is not given, every example in the job script's
  ``examples`` list is run.

* ``buildtype`` and ``compilername``: the build configuration and compiler for the example. If
  they are not given, your machine's defaults are used, except that ``gpu.sh`` always uses the
  ``cuda`` build configuration.

For example, to configure Cleo, compile the executable, generate the input files, run and plot
the constant 2-D thermodynamics example:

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

and then, having changed e.g. the example's configuration file, to recompile, generate the input
files, run and plot it again without reconfiguring Cleo, use the steps
``compile,inputs,run,plot`` instead of ``all`` (or, on JUPITER, ``compile`` on a login node and then
submit ``inputs,run,plot``).


The Examples On Your Machine
###############################

Now you understand the bash scripts, check what is specific to your machine and then try to run
the examples:

.. toctree::
   :maxdepth: 1

   examples_machines
   examples_list


A little bit of extra information....
----------------------------------------

.. _build_compile_run_plot_cleo:

Using ``build_compile_run_plot_cleo.sh`` directly
##################################################

You can also skip the job scripts and call a machine's ``build_compile_run_plot_cleo.sh`` script
directly. It takes the same arguments on every machine:

.. code-block:: console

  $ scripts/[machine]/build_compile_run_plot_cleo.sh [example] [buildtype] [compilername] \
      [path2CLEO] [path2build] [build_flags] [yacyaxtroot] [enabledebug] \
      [stacksize_limit] [steps]

All the arguments are optional; use ``""`` to keep an argument's default:

* ``example``, ``buildtype``, ``compilername``: as for the job scripts.
* ``path2CLEO``: your Cleo directory (default: ``CLEO_PATH2CLEO``).
* ``path2build``: the example's exact build directory (default: its directory inside your Cleo
  directory, e.g. ``build_colls0d/shima2009``).
* ``build_flags``: CMake flags which replace the example's own (default: the example's flags in
  ``scripts/common/examples.sh``).
* ``yacyaxtroot``: the directory containing your YAC and YAXT installations for each compiler
  (default: ``CLEO_YACYAXTROOT``).
* ``enabledebug``: ``true`` or ``false`` (the default) to build Cleo in debug mode.
* ``stacksize_limit``: the stack size limit (``ulimit -s``) in kB (default: your machine's).
* ``steps``: a comma-separated list of the steps above, or ``all`` (the default).

E.g. to only configure and compile the Shima et al. 2009 example with OpenMP and in debug mode on
a vanilla machine, from your Cleo directory:

.. code-block:: console

  $ scripts/vanilla/build_compile_run_plot_cleo.sh shima2009 openmp gcc $(pwd) /your/path/to/builds "" "" true "" configure,compile


The Bash Scripts in More Detail
#################################

You can learn more about the bash scripts :ref:`in Cleo's programming guide<bashscripts_detail>`.
