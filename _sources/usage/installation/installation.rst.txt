.. _installation:

Installation
============


Basic Setup
-----------

First clone Cleo's GitHub repository. Everything will be much easier for you if you clone Cleo in
your home directory. It’s not essential, but if you choose to do otherwise you may have to change
some extra paths in the bash and Python scripts.

.. code-block:: console

  $ git clone https://github.com/yoctoyotta1024/CLEO.git


Everything will also be much easier for you if you setup and use Cleo with a python version and
all the packages as listed in our ``pyproject.toml`` file. You can acheive this quickly and
simply using `uv <https://docs.astral.sh/uv/>`_ (*hint*: optionally, you can install ``uv`` within
a Conda/Micromamba environment using our ``environment.yml`` file,
e.g. ``mamba create --file=environment.yml``). Using ``uv`` to setup python, simply do:

.. code-block:: console

  $ uv sync --extra examples --extra yac

Alternatively, to only install the python dependencies required by Cleo's python package,
``cleopy``, you can just do ``uv sync --no-dev``.

.. admonition:: mpi4py on HPCs

  On HPCs, running python with MPI via a conda/mamba environment can create all sorts of issues
  because you want to use the HPC's MPI installation, but conda/mamba installs it's own
  (see e.g. https://conda-forge.org/docs/user/tipsandtricks/#using-external-message-passing-interface-mpi-libraries).
  On Levante, we have found that installing conda's mpi wrapper, de- and re-installing mpi4py and then
  deleting any mpi libraries installed by mamba/conda seems to do the trick via this sequence of
  commands:

  .. code-block:: console

    $ module load python3 gcc/11.2.0-gcc-11.2.0 openmpi/4.1.2-gcc-11.2.0
    $ uv pip uninstall mpi4py
    $ export MPI4PY_BUILD_MPICC=/sw/spack-levante/openmpi-4.1.2-mnmady/bin/mpicc  # mpicc wrapper
    $ export MPI4PY_BUILD_MPILD=/sw/spack-levante/openmpi-4.1.2-mnmady/lib  # path to mpi libraries (libmpi.so)
    $ uv pip install --no-cache-dir --no-binary=mpi4py mpi4py
    $ uv run python -c 'from mpi4py import MPI; print(f"MPI version: {MPI.Get_version()}")'  # check installation

  (*still not working?* If this still doesn't work: try creating a ``cleodev`` environment from a clone of
  another environment that does work with MPI, then install mpi4py, and afterwards
  install the other requirements (``uv sync``). Delete any ``libmpi.so`` and ``libmpi.so.40``
  libraries created in the process by ``uv`` or ``mamba``, e.g.
  ``rm  ./.venv/lib/libmpi.so.40`` and ``rm ./.venv/lib/libmpi.so``.)

  See the `mpi4py documentation <https://mpi4py.readthedocs.io/en/stable/install.html#build-backends>`_
  for more information.

For advanced users/developers, even if you already have ``uv`` installed elsewhere you may
want to install Cleo's non-python dependencies sourced from conda-forge via our ``environment.yml``,
(e.g. ``doxygen``), for examples with Micromamba: ``mamba create --file=environment.yml``.

Finally we suggest you use pre-commit. You can install our hooks via:

.. code-block:: console

  $ uv run pre-commit install


That's it, you're done!


Completing The Installation
---------------------------

If you want to actually use Cleo, you will of course need to make sure you have the right
requirements and dependencies as well. The following pages will guide you through these.

.. toctree::
   :maxdepth: 1
   :caption: Up-Next:

   requirements
   extern


Finished!
---------

Now maybe you want to run some of Cleo's :doc:`examples <../examples/examples>` or explore
Cleo's :doc:`programming guide<../../prog_guide/prog_guide>`...
