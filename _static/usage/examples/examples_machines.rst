.. _examples_machines:

Your Machine
============

Having :ref:`configured your job script<configure_jobscript>`, this page lists what is specific to
running the examples on each machine with the bash scripts in ``scripts/vanilla/``,
``scripts/levante/`` or ``scripts/jupiter/``.


.. _examples_vanilla:

"Vanilla" Machines
------------------

* Execute the job script directly, e.g. ``scripts/vanilla/cpu.sh all as2017``. There is no GPU job
  script.

* ``buildtype``: ``serial`` (the default), ``threads`` or ``openmp``.

* ``compilername``: ``gcc`` (via MPI wrappers) is the only option.

* The 3-D examples (``fromfile``, ``fromfile_irreg`` and ``bubble3d``) cannot be run on a vanilla
  machine yet.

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


.. _examples_levante:

Levante
-------

* Submit the job script to Slurm from your Cleo directory, e.g.
  ``sbatch scripts/levante/cpu.sh all as2017`` (or ``gpu.sh`` in place of ``cpu.sh`` to use GPUs).
  The GPU job script must run on a node in the GPU partition of Levante
  (`see here <https://docs.dkrz.de/doc/levante/running-jobs/partitions-and-limits.html>`_
  for documentation on Levante's partitions).

* Slurm options: replace ``<YOUR_ACCOUNT>`` and ``<YOUR_EMAIL>`` in the ``#SBATCH`` lines with
  your project account and email address. You may also want to change the ``--partition``.

* ``buildtype``: ``serial``, ``threads``, ``openmp`` (the default) or ``cuda``. The ``cuda``
  build configuration requires the GPU job script, ``gpu.sh``, and the ``gcc`` compiler.

* ``compilername``: ``gcc`` or ``intel`` (both via MPI wrappers). The 3-D bubble and Python
  bindings examples are not yet compatible with ``intel``.


.. _examples_jupiter:

JUPITER
-------

* Cleo is built for the Grace CPUs and, with the GPU job script ``scripts/jupiter/gpu.sh``, for the
  Hopper GPUs of the booster partition. Both job scripts therefore run on the booster partition.

* JUPITER's compute nodes have no internet access, but configuring Cleo does (CMake downloads some
  of Cleo's dependencies, e.g. Kokkos). So always configure Cleo and compile the examples on a
  login node with ``configure,compile``, and then submit a job with ``inputs,run,plot``, e.g.

  .. code-block:: console

    $ scripts/jupiter/cpu.sh configure,compile as2017
    $ sbatch scripts/jupiter/cpu.sh inputs,run,plot as2017

  This is also true when building from scratch.

* Slurm options: replace ``<YOUR_ACCOUNT>`` in the ``#SBATCH --account`` line with your project
  account.

* ``buildtype``: ``serial``, ``threads``, ``openmp`` (the default) or ``cuda``. The ``cuda``
  build configuration requires the GPU job script, ``gpu.sh``, and also uses OpenMP on the host.

* ``compilername``: ``gcc`` (via MPI wrappers) is the only option.
