Continuous Integration
======================

How it is Laid Out
------------------

Every pull request runs ``.github/workflows/ci.yml``. It first prepares a cached build of YAC,
then calls one workflow file per experiment, ``.github/workflows/<experiment>.yml``. Each
experiment has its own jobs, named ``<stage>:<arch>:<compiler>``, so GitHub shows the checks as
``<experiment> / <stage>:<arch>:<compiler>``, e.g. ``golcolls / build:x86:gnu``.

.. code-block:: console

  ci.yml ──┬── adia0d / build:x86:gnu
           ├── fromfile / build:x86:gnu ──→ run:x86:gnu
           └── golcolls / build:x86:gnu ──┐
                          inputs ─────────┴→ run:x86:gnu ──→ analysis:plot, analysis:rms

A run job reuses the executable from its own build job, and jobs pass files to each other as
artifacts. The steps shared by all experiments (e.g. ``compile_cleo``, ``run_cleo``) are
composite actions in ``.github/actions/``.

How to Add an Experiment
------------------------

1. Create ``.github/workflows/<experiment>.yml`` from this template. Fill in the ``<...>`` and keep
   only the jobs you need: every experiment builds, a run and an analysis are optional.

   .. code-block:: yaml

     name: <experiment>

     on: workflow_call

     jobs:
       build_<arch>_<compiler>:
         name: build:<arch>:<compiler>
         runs-on: <runner>                          # e.g. ubuntu-latest for x86
         steps:
           - uses: actions/checkout@v7
           - uses: ./.github/actions/compile_cleo
             with:
               target: <target>                   # make target, e.g. golcolls
               cmake_flags: <cmake flags>         # e.g. -DCLEO_COUPLED_DYNAMICS=null -DCLEO_DOMAIN=cartesian
               upload: true                       # only if a run job follows

       run_<arch>_<compiler>:                     # optional
         name: run:<arch>:<compiler>
         needs: build_<arch>_<compiler>
         runs-on: <runner>
         steps:
           - uses: actions/checkout@v7
           - uses: ./.github/actions/run_cleo
             with:
               target: <target>
               config: <config file>              # e.g. examples/<example>/src/config/<config>.yaml
               ranks: 1                           # MPI ranks, e.g. "1 2 4", outputs in build/bin_<ranks>
               output_artifact: run_<experiment>  # only if an analysis job follows

       analysis_plot:                             # optional
         name: analysis:plot
         needs: run_<arch>_<compiler>
         runs-on: ubuntu-latest
         steps:
           - uses: actions/checkout@v7
           - uses: ./.github/actions/analyse_cleo
             with:
               name: analysis_<experiment>_plot
               run_artifact: run_<experiment>
               command: uv run python <plotting script> <arguments>
               results: <plot files>              # e.g. build/bin_1/*.png

   ``run_cleo`` can also download input files (``input_files``), check the output (``check``) or run
   an ensemble (``nseeds``); see ``fromfile.yml`` and ``golcolls.yml`` for full examples, and
   ``.github/actions/*/action.yml`` for all inputs.

2. Add it to ``ci.yml``:

   .. code-block:: yaml

     <experiment>:
       needs: setup
       uses: ./.github/workflows/<experiment>.yml

Name any artifact your jobs upload ``<stage>_<experiment>[_<what>]``, e.g. ``run_golcolls`` or
``analysis_golcolls_plot``. To test on another architecture or compiler, add another set of jobs
with its own ``<arch>`` and ``<compiler>`` to the experiment's file, e.g. ``build:arm64:gnu``.

Example: Golovin Box Model
--------------------------

``golcolls.yml`` checks Cleo's collision-coalescence against an analytical solution. It runs the 0-D
box model of Shima et al. 2009 section 5.1.4 :cite:`shima2009` with Golovin's kernel, for which the
stochastic collection equation can be solved exactly :cite:`golovin1963`. The droplets start with an
exponential distribution in volume (total number concentration :math:`2^{23}\,\mathrm{m^{-3}}`, peak
radius :math:`30.531\,\mu\mathrm{m}`), represented by 4096 superdroplets, and collide for one hour.

Because the initial superdroplets and the collisions are random, one run is noisy. CI therefore
runs an ensemble of 30 runs, each with its own random initial superdroplets and its own seed for
the collisions:

* ``analysis:plot`` plots the mass density distribution of all 30 runs, as their mean with
  mean :math:`\pm` 1 standard deviation shaded, against the analytical solution at
  t = 0, 1200, 2400 and 3600 s.

* ``analysis:rms`` (``tests/examples/test_golovin.py``) computes the root-mean-square error of
  each run's mass density distribution against the analytical solution at t = 1200, 2400 and
  3600 s. The test fails if the mean over the 30 runs is above 0.25 g m\ :sup:`-3` / unit lnR at
  any of these times.

.. figure:: ../../figs/ci_golovin_validation.png
   :alt: Mass density distribution of the 30 Golovin runs against the analytical solution
   :align: center

   Mass density distribution of the 30-run ensemble (lines: mean, shaded: mean :math:`\pm` 1
   standard deviation) and the analytical solution (dashed), from CI. The lower panel shows the
   difference to the analytical solution.

RMS error [g m\ :sup:`-3` / unit lnR] over the 30 runs, from CI:

.. list-table::
   :header-rows: 1

   * - t = 1200 s
     - t = 2400 s
     - t = 3600 s
   * - 0.0234 ± 0.0090
     - 0.0327 ± 0.0138
     - 0.0475 ± 0.0185
