# Changelog
All notable changes to this project will be documented in this file. See [conventional commits](https://www.conventionalcommits.org/) for commit guidelines.

- - -
## [v0.85.0](https://github.com/yoctoyotta1024/CLEO/compare/df1b618c2fd99b3aaa02f70eb3c56c4fd5a20a6a..v0.85.0) - 2026-12-16
#### Features
- own initial superdroplets per ensemble member in shima2009 - ([05fd62f](https://github.com/yoctoyotta1024/CLEO/commit/05fd62f6884795b0a03ef1a7068dd587ed4ddc5e)) - Harshada Balasubramanian
- plot all ensemble in one plot - ([be817ee](https://github.com/yoctoyotta1024/CLEO/commit/be817eeaaf0004b4fdc09ab39654ed214cfac1c7)) - Harshada Balasubramanian
#### Bug Fixes
- pass ensemble_size to shima2009 plotting main - ([b41ace7](https://github.com/yoctoyotta1024/CLEO/commit/b41ace780225cad4586893578eb565d888401976)) - Harshada Balasubramanian
#### Continuous Integration
- remove unused cleopy input from run_cleo - ([0d6d0e6](https://github.com/yoctoyotta1024/CLEO/commit/0d6d0e6876cb7373c324b865c126904a6d48e671)) - Harshada Balasubramanian
- generate 30 golovin input files, one per run - ([f21b0df](https://github.com/yoctoyotta1024/CLEO/commit/f21b0df6ce3cc174cfd57b2670441dee6b93d2e2)) - Harshada Balasubramanian
- follow shima2009 move into its own folder and plot all 30 golovin runs - ([a3e5284](https://github.com/yoctoyotta1024/CLEO/commit/a3e5284c9ee33a2d97a7a491831fd63a7ff386b7)) - Harshada Balasubramanian
- name golovin analysis artifacts analysis_golcolls_*, drop step summary - ([c9b964c](https://github.com/yoctoyotta1024/CLEO/commit/c9b964c7c78993ffe2871089285592969ba10f91)) - Harshada Balasubramanian
- add golovin RMS pytest as a parallel analysis job - ([0f6c17c](https://github.com/yoctoyotta1024/CLEO/commit/0f6c17c8fa43ba9be315f9942319f0e272b06ca0)) - Harshada Balasubramanian
- rename golovin plot artifact to plot_golcolls - ([12eb9ef](https://github.com/yoctoyotta1024/CLEO/commit/12eb9ef99ed278b511e9943c442a6d2d63d2efe7)) - Harshada Balasubramanian
- name artifacts by stage and experiment - ([6263e17](https://github.com/yoctoyotta1024/CLEO/commit/6263e17137f9fb838e95a1dab4f9d2170b258585)) - Harshada Balasubramanian
- plot only one golovin run - ([4e74af4](https://github.com/yoctoyotta1024/CLEO/commit/4e74af48d267dcf6b66bfe81c4c71856f0b2a4a7)) - Harshada Balasubramanian
- move golovin plotting into its own analysis job - ([04640a9](https://github.com/yoctoyotta1024/CLEO/commit/04640a9d212e1763d3a29c841db3002a9607d09c)) - Harshada Balasubramanian
- plot each golovin run with the shima2009 plotting script - ([fc18677](https://github.com/yoctoyotta1024/CLEO/commit/fc18677f9d967e498ee880ee1f714d56e4317b2f)) - Harshada Balasubramanian
- generate golovin input files in parallel with the build - ([1c67a7e](https://github.com/yoctoyotta1024/CLEO/commit/1c67a7ebf66c4612de1770a7a8cb15aa6a8c02a8)) - Harshada Balasubramanian
- run golovin experiment as a 30-seed ensemble - ([924da19](https://github.com/yoctoyotta1024/CLEO/commit/924da1903c49c05201972506246a351dea5ae8e1)) - Harshada Balasubramanian
- run golovin box model as an experiment - ([df1b618](https://github.com/yoctoyotta1024/CLEO/commit/df1b618c2fd99b3aaa02f70eb3c56c4fd5a20a6a)) - Harshada Balasubramanian
#### Refactoring
- read the output paths from each run's config, drop output_paths - ([03e3ec6](https://github.com/yoctoyotta1024/CLEO/commit/03e3ec601320cab70ffb55e9db583ffafa5271aa)) - Harshada Balasubramanian
- set each run's output files in inputfiles, with its config - ([209cb19](https://github.com/yoctoyotta1024/CLEO/commit/209cb19fcc2a33e422de44d3be2813bcda080733)) - Harshada Balasubramanian
- name ensemble outputs like their configs and clearer names - ([382f204](https://github.com/yoctoyotta1024/CLEO/commit/382f204fa4c1c75b37f07a88a007057de5b87d18)) - Harshada Balasubramanian
- name ensemble members by run, not seed - ([a7fb2d2](https://github.com/yoctoyotta1024/CLEO/commit/a7fb2d284e02bdf3999a3a5b05ba86b2add3ba75)) - Harshada Balasubramanian
- loop over ensemble runs in the existing shima2009 functions - ([8401506](https://github.com/yoctoyotta1024/CLEO/commit/84015062a1fc75e6990ea1200f205c8daf380b34)) - Harshada Balasubramanian
- use CLEO_PATH2BUILD instead of CLEO_BUILD in test_golovin - ([bc3c792](https://github.com/yoctoyotta1024/CLEO/commit/bc3c7924e8bd2c53c7283873c236689446bd2e68)) - Harshada Balasubramanian

- - -

## [v0.84.0](https://github.com/yoctoyotta1024/CLEO/compare/4ec8ef83a3cbb4b82d58d9e7dc24a210ce6ab634..v0.84.0) - 2026-12-15
#### Features
- build the unit tests with build_compile_run_plot_cleo.sh - ([7faf32b](https://github.com/yoctoyotta1024/CLEO/commit/7faf32b8a28c0d73536a235930c36ab23cd4e680)) - Harshada Balasubramanian
#### Documentation
- describe every argument of build_compile_run_plot_cleo.sh - ([5559d3a](https://github.com/yoctoyotta1024/CLEO/commit/5559d3a25a0eea31a5aeabe370cc267774fda40e)) - Harshada Balasubramanian, Claude Opus 5.5
- merge the three machine example pages into one - ([508c3e4](https://github.com/yoctoyotta1024/CLEO/commit/508c3e412e7f1f87e37e17ae354d02b011bfd04f)) - Harshada Balasubramanian, Claude Opus 5.5
- add unit tests to SOURCES and LINKLIBS - ([b35b76a](https://github.com/yoctoyotta1024/CLEO/commit/b35b76a85197cd77e9a3ef4bedaccaf9adf0905a)) - Harshada Balasubramanian
#### Build system
- list unit test sources and libraries in variables - ([4ec8ef8](https://github.com/yoctoyotta1024/CLEO/commit/4ec8ef83a3cbb4b82d58d9e7dc24a210ce6ab634)) - Harshada Balasubramanian
#### Continuous Integration
- pass coupled dynamics and domain per experiment in cmake_flags - ([2090062](https://github.com/yoctoyotta1024/CLEO/commit/20900620e3ec70a0c74f40f298fe9dafeed5f9c2)) - Harshada Balasubramanian

- - -

## [v0.83.0](https://github.com/yoctoyotta1024/CLEO/compare/a7bf1ded5b97fdc7f99d87505418f4f92f739bd3..v0.83.0) - 2026-12-09
#### Features
- run Straub kernel in breakup example by default - ([b1ef7ff](https://github.com/yoctoyotta1024/CLEO/commit/b1ef7ffc38f4e48dd1d1bbc6a21e5b0909ce3eb7)) - clara.bayley, Claude Opus 5.5
- ![BREAKING](https://img.shields.io/badge/BREAKING-red) new boxmodelcollisions example "coalescence" for coalescence-only kernels - ([885bfef](https://github.com/yoctoyotta1024/CLEO/commit/885bfefb4e80efb4b9230a1eba8f5d0ab5b8f358)) - clara.bayley, Claude Opus 5.5
#### Refactoring
- ![BREAKING](https://img.shields.io/badge/BREAKING-red) move shima2009 and breakup boxmodelcollisions examples into their own folders - ([a7bf1de](https://github.com/yoctoyotta1024/CLEO/commit/a7bf1ded5b97fdc7f99d87505418f4f92f739bd3)) - clara.bayley, Claude Opus 5.5

- - -

## [v0.82.0](https://github.com/yoctoyotta1024/CLEO/compare/f134f3e5bb38d8a7b2ae69dd9fc152e2a333fa94..v0.82.0) - 2026-12-09
#### Features
- add berry1967 as option for collision kernel of python bindings - ([f134f3e](https://github.com/yoctoyotta1024/CLEO/commit/f134f3e5bb38d8a7b2ae69dd9fc152e2a333fa94)) - clara.bayley, Claude Opus 5.5
#### Documentation
- update breakup example kernels from using Simmel et al. 2002 to Berry 1967 - ([21471a9](https://github.com/yoctoyotta1024/CLEO/commit/21471a9dff041c20e4beba7de8fd2b54826aada2)) - clara.bayley
- update examples information for Berry 1967 kernel in shima2009 - ([ce51720](https://github.com/yoctoyotta1024/CLEO/commit/ce51720efa4cbe72a6632b2f7b8d83fd1613b873)) - clara.bayley, Claude Opus 5.5
#### Refactoring
- ![BREAKING](https://img.shields.io/badge/BREAKING-red) use Berry kernel in Low and List breakup formulation - ([885f5a7](https://github.com/yoctoyotta1024/CLEO/commit/885f5a7d08d9df6d5a8de387f0f04a3f459ecc7b)) - clara.bayley
- use uses Berry kernel in bubble3d example - ([afbc4c2](https://github.com/yoctoyotta1024/CLEO/commit/afbc4c2c281197ec1475b4b6da7b462294dab73f)) - clara.bayley
- ![BREAKING](https://img.shields.io/badge/BREAKING-red) use Berry in breakup example executables kernels - ([3065b27](https://github.com/yoctoyotta1024/CLEO/commit/3065b27ceb0803d6cd971551e41fda3a43938df1)) - clara.bayley
- ![BREAKING](https://img.shields.io/badge/BREAKING-red) rename long1974 -> long in breakup example and longcolls executable - ([e521a9c](https://github.com/yoctoyotta1024/CLEO/commit/e521a9c517cd0bf9ec95e847eb58d42df7110113)) - clara.bayley
- make colours easier to distinguish - ([da9027b](https://github.com/yoctoyotta1024/CLEO/commit/da9027b85673746f91db9538f02cb49ac570b44a)) - clara.bayley
- ![BREAKING](https://img.shields.io/badge/BREAKING-red) set berry1967 as default kernel for python bindings - ([ef88a67](https://github.com/yoctoyotta1024/CLEO/commit/ef88a67ed3ec2fb1ba83e751bfcc502e3f6cdf22)) - clara.bayley
- ![BREAKING](https://img.shields.io/badge/BREAKING-red) run shima2009 hydro1 and hydro2 with Berry 1967 kernel instead of Simmel et al. 2002 - ([913fc59](https://github.com/yoctoyotta1024/CLEO/commit/913fc5996004853f82391fc7f4dc5157087f18fc)) - clara.bayley, Claude Opus 5.5
#### Miscellaneous Chores
- delete unwanted scratch dir in roughpaper - ([ab338c8](https://github.com/yoctoyotta1024/CLEO/commit/ab338c85c0917ea15c0a254a8e3c02a0dd8640aa)) - clara.bayley
- correct comment - ([8e6c56e](https://github.com/yoctoyotta1024/CLEO/commit/8e6c56ed016db161a3354269add783fac84ae2d3)) - clara.bayley

- - -

## [v0.81.0](https://github.com/yoctoyotta1024/CLEO/compare/e2cbe48d81d730e0f58da593baf73fb9f1a23a27..v0.81.0) - 2026-12-09
#### Features
- add berry kernel to breakup example - ([d85b4f9](https://github.com/yoctoyotta1024/CLEO/commit/d85b4f9155648c55a43311e0d7c99244727493a9)) - clara.bayley, Claude Opus 5.5
- add berrycolls executable for Berry 1967 kernel and its CI build test - ([1cb3dde](https://github.com/yoctoyotta1024/CLEO/commit/1cb3dde348530aaadfb216a64c5397fcd986b060)) - clara.bayley, Claude Opus 5.5
- new collision kernel from Berry 1967 - ([e2cbe48](https://github.com/yoctoyotta1024/CLEO/commit/e2cbe48d81d730e0f58da593baf73fb9f1a23a27)) - clara.bayley
#### Documentation
- update examples information for Berry 1967 kernel in breakup example - ([007a6d4](https://github.com/yoctoyotta1024/CLEO/commit/007a6d4d438e054ecd1e42782a2908ed960c3f9f)) - clara.bayley
#### Refactoring
- berry kernel demonstrated in roughpaper and programming guide - ([3289325](https://github.com/yoctoyotta1024/CLEO/commit/328932500b21a7186e856ab96ef93f954ba5c969)) - clara.bayley

- - -

## [v0.80.0](https://github.com/yoctoyotta1024/CLEO/compare/f4a35d6f991ec3b83f4a540cb199d84738bdbcdd..v0.80.0) - 2026-12-09
#### Features
- ![BREAKING](https://img.shields.io/badge/BREAKING-red) bubble3d, constthermo2d, and rainshaft1d example now all use Long 1974 hydrodynamic kernel instead of Simmel et al. 2002 - ([cdab72d](https://github.com/yoctoyotta1024/CLEO/commit/cdab72d3b6542a442f07934fd817efacc2622ec2)) - clara.bayley
- add long1974 and consteffhydro kernels to breakup example - ([2e71f91](https://github.com/yoctoyotta1024/CLEO/commit/2e71f911d7d8c7032e3694f055af292d417ae7d8)) - clara.bayley
- add long1974 and consteffhydro kernel executables - ([3b31dce](https://github.com/yoctoyotta1024/CLEO/commit/3b31dce9ffdae06b9ca38a2602d0da01ca6f9388)) - clara.bayley
- ![BREAKING](https://img.shields.io/badge/BREAKING-red) add option to switch collision kernel in python bindings; default kernel is now long1974 - ([772b7ed](https://github.com/yoctoyotta1024/CLEO/commit/772b7ed4164c4aec6e49c71ede00e90945f7cc48)) - clara.bayley
- add colleff as optional parameter to Cleo configuration - ([0ff2eca](https://github.com/yoctoyotta1024/CLEO/commit/0ff2ecaba7bfddab8b39d0db71ba9a39d9f97be7)) - clara.bayley
- new collision-coalescence probability with constant collision effiency in hydrodynamic formula - ([a917c63](https://github.com/yoctoyotta1024/CLEO/commit/a917c63d75f1b2b254ba123974c87b42502d48b4)) - clara.bayley
- new collision-coalescence probability according to Long 1974 - ([5c89e48](https://github.com/yoctoyotta1024/CLEO/commit/5c89e488593bda0da7d935278e244bf38a3e5263)) - clara.bayley
#### Bug Fixes
- rlim is inclusive in Long 1974 paper - ([7f8698a](https://github.com/yoctoyotta1024/CLEO/commit/7f8698aa0f2d07c6debdda072aec941ae12b0c16)) - clara.bayley
#### Documentation
- update to use Long1974Prob as example instead of SimmelHydroProb - ([aaa6cd1](https://github.com/yoctoyotta1024/CLEO/commit/aaa6cd1caf5e855a45b07486dedad7613d22dc42)) - clara.bayley
- update examples information and add optional collision prob API - ([cc50686](https://github.com/yoctoyotta1024/CLEO/commit/cc50686c05e31a739800b9a350d8115261fde0d3)) - clara.bayley
- add ConstEffHydroProb API - ([34c8180](https://github.com/yoctoyotta1024/CLEO/commit/34c818095d7bd4a7ba7a18b9615531f04dc49798)) - clara.bayley
- add Long1974 API - ([84f9b6a](https://github.com/yoctoyotta1024/CLEO/commit/84f9b6addab79235d606665ff7337659156218f1)) - clara.bayley
- make consistent with renaming LongHydroProb to SimmelHydroProb - ([113cc82](https://github.com/yoctoyotta1024/CLEO/commit/113cc825331a1d4a618806001d3002229a001974)) - clara.bayley
#### Continuous Integration
- add new executable build tests for Long1974 and ConstEffHydro colls - ([54f4051](https://github.com/yoctoyotta1024/CLEO/commit/54f405197db7880c87f18147f200a47cd21bf71e)) - clara.bayley
#### Refactoring
- simmel2002 is default collision kernel of python bindings - ([e15f926](https://github.com/yoctoyotta1024/CLEO/commit/e15f9266208ac41a9e66902bbb0f5808608c0047)) - clara.bayley
- revert to using simmel prob - ([8639bc5](https://github.com/yoctoyotta1024/CLEO/commit/8639bc5781c3ef1a05ca258512fc58fce0d0a19f)) - clara.bayley
- ![BREAKING](https://img.shields.io/badge/BREAKING-red) use Long 1974 formulation not Simmel et al. 2002 in Low and List prob calcs - ([3213d04](https://github.com/yoctoyotta1024/CLEO/commit/3213d0453a20fd237b76ca0c410341642e8a8548)) - clara.bayley
- ![BREAKING](https://img.shields.io/badge/BREAKING-red) run shima2009 with Long 1974 not Simmel Hydrodynamic kernel formulation - ([14e0307](https://github.com/yoctoyotta1024/CLEO/commit/14e0307909faae260e2f16cdb5a6a0ec5dee8029)) - clara.bayley
- demonstrate use of Long1974Prob in roughpaper - ([88d140e](https://github.com/yoctoyotta1024/CLEO/commit/88d140eda62ca417fc68b61b939629a62272001e)) - clara.bayley
- demonstrate use of ConstEffHydroProb in roughpaper - ([a61078c](https://github.com/yoctoyotta1024/CLEO/commit/a61078ced2223f95024744ac734ced08008b192d)) - clara.bayley
- use consteffhydro kernel in python bindings example - ([8c0b965](https://github.com/yoctoyotta1024/CLEO/commit/8c0b96588298e95faa973b54b58b3f5b853d4e41)) - clara.bayley
- demonstrate colleff parameter in roughpaper config - ([22490fa](https://github.com/yoctoyotta1024/CLEO/commit/22490faa6b7c24fb12dcdeb81ea4e6eafe3b983d)) - clara.bayley
- rename long -> simmel in box model collisions examples - ([7f55d5c](https://github.com/yoctoyotta1024/CLEO/commit/7f55d5ccec0b654a1b50e264517284343e3da21f)) - clara.bayley
- make Low and List probs compatible with SimmelHydroProb renaming - ([d7d6caa](https://github.com/yoctoyotta1024/CLEO/commit/d7d6caa38c7c29e4197e161fece9f0b60cd69cc4)) - clara.bayley
- ![BREAKING](https://img.shields.io/badge/BREAKING-red) rename LongHydroProb -> SimmelHydroProb - ([73064bb](https://github.com/yoctoyotta1024/CLEO/commit/73064bb8e3628dd936a3a257c45862b3bdb6062e)) - clara.bayley
#### Miscellaneous Chores
- (**deps**) bump https://github.com/astral-sh/uv-pre-commit - ([f4a35d6](https://github.com/yoctoyotta1024/CLEO/commit/f4a35d6f991ec3b83f4a540cb199d84738bdbcdd)) - dependabot[bot]
- include terminalvelocity.hpp explicitly - ([7a10304](https://github.com/yoctoyotta1024/CLEO/commit/7a103049a470c10c6ab3640e4f1bd3df1be44650)) - clara.bayley
- make python bindings compatible with renaming LongHydroProb to SimmelHydroProb - ([e64ed2c](https://github.com/yoctoyotta1024/CLEO/commit/e64ed2c4831a0cc33e65c8a6908c294730e2c7a6)) - clara.bayley
- make examples and roughpaper compatible with renaming LongHydroProb to SimmelHydroProb - ([2553de4](https://github.com/yoctoyotta1024/CLEO/commit/2553de48cb9f79042156828fb7d141203c31cc5f)) - clara.bayley

- - -

## [v0.79.1](https://github.com/yoctoyotta1024/CLEO/compare/5f5cceaa29a2ef5135ca51b32be5d70864f6c234..v0.79.1) - 2026-12-07
#### Bug Fixes
- pass URBG by reference so shuffle advances the RNG state - ([2cbcf73](https://github.com/yoctoyotta1024/CLEO/commit/2cbcf732418a37d9515188bbf0200ed84dd72617)) - Harshada Balasubramanian
#### Tests
- (**collisions**) unit tests of shuffle_supers for empty and single-element views - ([0753c7a](https://github.com/yoctoyotta1024/CLEO/commit/0753c7a5a314c6ba005446c02f06a8af037edb40)) - Harshada Balasubramanian
- statistical test that all shuffle orders are equally likely - ([444c660](https://github.com/yoctoyotta1024/CLEO/commit/444c660ef94893fc24b8f73c49432a08e9768e2e)) - Harshada Balasubramanian
- shuffle_supers keeps all droplets and stays within subview - ([a42726f](https://github.com/yoctoyotta1024/CLEO/commit/a42726f3a13ec395f02491f231d4726d03d335f0)) - Harshada Balasubramanian
- add more unit tests part I - ([bc39ff2](https://github.com/yoctoyotta1024/CLEO/commit/bc39ff2bc0a79b46a1752c5366b4365721546e2f)) - Harshada Balasubramanian
#### Miscellaneous Chores
- update contributing guidelines - ([5f5ccea](https://github.com/yoctoyotta1024/CLEO/commit/5f5cceaa29a2ef5135ca51b32be5d70864f6c234)) - Harshada Balasubramanian

- - -

## [v0.79.0](https://github.com/yoctoyotta1024/CLEO/compare/f8d39eecc717f7fa890860e64ca970f079436eca..v0.79.0) - 2026-12-07
#### Features
- googletest cmake + skeleton - ([d10f746](https://github.com/yoctoyotta1024/CLEO/commit/d10f746c4fb6c33b7973c8f3436bb396cb8f1056)) - Harshada Balasubramanian
#### Documentation
- unit tests with GoogleTest in contributing guide - ([f1c0cbc](https://github.com/yoctoyotta1024/CLEO/commit/f1c0cbcd2c6e40ef11180073d4a3d9a499b22c11)) - Harshada Balasubramanian
#### Build system
- pin GoogleTest download with SHA256 - ([b090fc1](https://github.com/yoctoyotta1024/CLEO/commit/b090fc1f3bd9692ca06206111868c50b63f07037)) - Harshada Balasubramanian
#### Continuous Integration
- run C++ unit tests with ctest - ([6bf8d9d](https://github.com/yoctoyotta1024/CLEO/commit/6bf8d9d6e49a7ecff1e1e30d693de816622f5ebc)) - Harshada Balasubramanian
#### Refactoring
- (**roughpaper**) rename scratch target from test to scratch_main - ([f8d39ee](https://github.com/yoctoyotta1024/CLEO/commit/f8d39eecc717f7fa890860e64ca970f079436eca)) - Harshada Balasubramanian

- - -

## [v0.78.3](https://github.com/yoctoyotta1024/CLEO/compare/61f8ae51b6945e3a94f15284d319c2ae76c4fb51..v0.78.3) - 2026-12-07
#### Bug Fixes
- (**ci**) separate setup job, restore YAC cache in compile_cleo - ([b208846](https://github.com/yoctoyotta1024/CLEO/commit/b20884616faf4b56812fb4ad4593c3e21257de01)) - Harshada Balasubramanian
#### Continuous Integration
- refresh YAC cache weekly so it doesn't expire - ([d631ef2](https://github.com/yoctoyotta1024/CLEO/commit/d631ef2ebee2909d867dd8909eabee58f137a4e6)) - Harshada Balasubramanian
- read-only token permissions - ([503b8f9](https://github.com/yoctoyotta1024/CLEO/commit/503b8f9d9e594bb98bfd655b02b6ccee1d623e80)) - Harshada Balasubramanian
- fail clearly when fromfile input download fails - ([749d820](https://github.com/yoctoyotta1024/CLEO/commit/749d820988c948cde657157262eeaa0af99cb9e9)) - Harshada Balasubramanian
- let dependabot update actions used in composite actions - ([8a199e6](https://github.com/yoctoyotta1024/CLEO/commit/8a199e696a4aefd1b54dc45d985fe803e89ec844)) - Harshada Balasubramanian
- warm YAC cache on main and cancel superseded PR runs - ([7dc0ce8](https://github.com/yoctoyotta1024/CLEO/commit/7dc0ce8b2a421087b10e793a47db5695568250b7)) - Harshada Balasubramanian
- rename run_target to run_cleo - ([5a53f4b](https://github.com/yoctoyotta1024/CLEO/commit/5a53f4bf34394c0f37316e60fdd02660d82422a6)) - Harshada Balasubramanian
- fold make_target into compile_cleo - ([39c7f7a](https://github.com/yoctoyotta1024/CLEO/commit/39c7f7a9b88320bfa13fcbd612bb0209144dff87)) - Harshada Balasubramanian
- only upload executables for builds that have a run job - ([2ca0992](https://github.com/yoctoyotta1024/CLEO/commit/2ca09923adc969c8327be433b7b22bb3bc889629)) - Harshada Balasubramanian
- cleo_python_bindings as its own experiment, drop make all - ([cfa5db0](https://github.com/yoctoyotta1024/CLEO/commit/cfa5db0f635a0c94d18314360358669c29148e40)) - Harshada Balasubramanian
- one workflow file per experiment - ([07c517b](https://github.com/yoctoyotta1024/CLEO/commit/07c517ba7cfe94e52b92f9535cf3f37e0f6ae7c1)) - Harshada Balasubramanian
- run step as an action so checks have flat names - ([56c2a61](https://github.com/yoctoyotta1024/CLEO/commit/56c2a61ae41e2c244f6b6541047f09298765bab1)) - Harshada Balasubramanian
- generic run workflow with MPI ranks, input and check commands - ([6617e8d](https://github.com/yoctoyotta1024/CLEO/commit/6617e8d07a8d13336fcfe4e771bca4c3c068832e)) - Harshada Balasubramanian
- build each target in its own job and reuse the executables - ([01d3ce1](https://github.com/yoctoyotta1024/CLEO/commit/01d3ce1b4c21ac2807a5729b28316e22d409d601)) - Harshada Balasubramanian
- one top-level CI workflow with a shared YAC setup job - ([b1b5c87](https://github.com/yoctoyotta1024/CLEO/commit/b1b5c8775230e1f241d0fb7fffe77902cede1c9a)) - Harshada Balasubramanian
#### Refactoring
- reusable setup and build actions, parallel tests in own workflow - ([558cbb9](https://github.com/yoctoyotta1024/CLEO/commit/558cbb93f8eb68391e5d01d61d772f9b278cdfbd)) - Harshada Balasubramanian
- normalise number concentration in constthermo2d with density - ([ee8fd7c](https://github.com/yoctoyotta1024/CLEO/commit/ee8fd7c96ff7c07b03847ec2304076397ed0b1f6)) - clara.bayley
- ![BREAKING](https://img.shields.io/badge/BREAKING-red) generalise xi_by_pressure to simply xi set proportional to some quantity - ([61f8ae5](https://github.com/yoctoyotta1024/CLEO/commit/61f8ae51b6945e3a94f15284d319c2ae76c4fb51)) - clara.bayley
#### Miscellaneous Chores
- (**deps**) bump cython - ([876b314](https://github.com/yoctoyotta1024/CLEO/commit/876b31456ee0a6d72b74690a47a49638701325d0)) - dependabot[bot]
- (**deps**) bump https://github.com/astral-sh/uv-pre-commit - ([81e4c37](https://github.com/yoctoyotta1024/CLEO/commit/81e4c37c8ddae4b198ba3b98fa858b3d80c8a8ba)) - dependabot[bot]

- - -

## [v0.78.2](https://github.com/yoctoyotta1024/CLEO/compare/a3fedfa18f49647ffe2f9bf20fab7ac6f4d3083d..v0.78.2) - 2026-12-02
#### Bug Fixes
- add device/host syncing to timestepping and remove wrong kokkos flags - ([5a0f6f4](https://github.com/yoctoyotta1024/CLEO/commit/5a0f6f4d2daeb01156ab339bd4104379af2e2856)) - clara.bayley
#### Refactoring
- ![BREAKING](https://img.shields.io/badge/BREAKING-red) coupling back to dynamics in python bindings example happens on t_next not t_mdl - ([1b63872](https://github.com/yoctoyotta1024/CLEO/commit/1b63872f7472a4df5e2ad592c04515fda0d888cd)) - clara.bayley
- ensure python bindings example always ends on a multiple of coupling - ([3eba0cb](https://github.com/yoctoyotta1024/CLEO/commit/3eba0cb7e3a9bd47e421e574d49f4ab014a66351)) - clara.bayley
- expose aftertimestepping of observers in cleo's python bindings - ([89febdf](https://github.com/yoctoyotta1024/CLEO/commit/89febdf1e5d38f58ec12a3aa2ab3acf58f9b690b)) - clara.bayley
- expose at_last_step of SDM in cleo's python bindings - ([a3fedfa](https://github.com/yoctoyotta1024/CLEO/commit/a3fedfa18f49647ffe2f9bf20fab7ac6f4d3083d)) - clara.bayley

- - -

## [v0.78.1](https://github.com/yoctoyotta1024/CLEO/compare/860ee57492172bd30c9a4aa1a48435d3a095fdc6..v0.78.1) - 2026-12-02
#### Bug Fixes
- creating coordinate array of collective dataset requires local number of gridboxes - ([29ada5e](https://github.com/yoctoyotta1024/CLEO/commit/29ada5efb64169a828fa1b53c1512c26a3ef7e83)) - clara.bayley
- match examples with updated time observer - ([6c134ec](https://github.com/yoctoyotta1024/CLEO/commit/6c134ec3b834b909934ad14033b9aecf5e4ecc20)) - clara.bayley
#### Documentation
- update note on mpi4py installation on HPC difficulties - ([481af7c](https://github.com/yoctoyotta1024/CLEO/commit/481af7cec1c0f2a0c32c4f78ecdfbf9ea332f338)) - clara.bayley
- match updated time obsever signature and include info about reading a crash run's dataset - ([e3710ac](https://github.com/yoctoyotta1024/CLEO/commit/e3710ac73742326e6c6a0379cbb32c3867adfaa5)) - clara.bayley
#### Refactoring
- use updated time observer in roughpaper and turn back on simple dataset to filestore - ([5a633c2](https://github.com/yoctoyotta1024/CLEO/commit/5a633c2fb703d4ede73690dccc7ced5e32c8fd75)) - clara.bayley
- ![BREAKING](https://img.shields.io/badge/BREAKING-red) write arrayshape on construction of XarrayZarrArray unless it is a ragged array - ([dd11e83](https://github.com/yoctoyotta1024/CLEO/commit/dd11e83891db06d4297b0585076aea6809157bfc)) - clara.bayley
- ![BREAKING](https://img.shields.io/badge/BREAKING-red) set time dimension to fill length upon creation of observer - ([3ba15ee](https://github.com/yoctoyotta1024/CLEO/commit/3ba15ee48e0315f315550a39a5ace7a772cd8eb9)) - clara.bayley
- ![BREAKING](https://img.shields.io/badge/BREAKING-red) choose chunk shape for 1-D ararys with function good1dchunkshape - ([0904b13](https://github.com/yoctoyotta1024/CLEO/commit/0904b137d765550797d3a20848a98d13110fca2d)) - clara.bayley
- ![BREAKING](https://img.shields.io/badge/BREAKING-red) change from null to nan/max-int fill value - ([66535f7](https://github.com/yoctoyotta1024/CLEO/commit/66535f757cdeb3f0b03baafaa57c877fc98930d3)) - clara.bayley
#### Miscellaneous Chores
- correct info in doctrings - ([3837f92](https://github.com/yoctoyotta1024/CLEO/commit/3837f9220584d93c0610586b745e9c556696664f)) - clara.bayley
- delete redundant create_raggedcount_array function in null dataset - ([860ee57](https://github.com/yoctoyotta1024/CLEO/commit/860ee57492172bd30c9a4aa1a48435d3a095fdc6)) - clara.bayley

- - -

## [v0.78.0](https://github.com/yoctoyotta1024/CLEO/compare/97220a0aa0eb1c39d9d1c66a1ee4e862389f195e..v0.78.0) - 2026-12-02
#### Features
- new empty dataset can be used to avoid any .zarr output when not desired - ([c58b2e3](https://github.com/yoctoyotta1024/CLEO/commit/c58b2e36835f15cc3abeec5811c47bc5cf3ba288)) - clara.bayley
#### Performance Improvements
- delete redundant create_raggedcount_array func - ([80bcf6f](https://github.com/yoctoyotta1024/CLEO/commit/80bcf6f3a992e33bbcc1ff94cd933448dfd15775)) - clara.bayley
#### Continuous Integration
- run parallel execution test in release not debug mode - ([97220a0](https://github.com/yoctoyotta1024/CLEO/commit/97220a0aa0eb1c39d9d1c66a1ee4e862389f195e)) - clara.bayley
#### Refactoring
- add dask as cleopy dependency - ([e4e2933](https://github.com/yoctoyotta1024/CLEO/commit/e4e29335aa592227dac3342e9b269c400ef352d8)) - clara.bayley
- open zarr datasets with open_cleo_zarr - ([1686268](https://github.com/yoctoyotta1024/CLEO/commit/1686268996d035e011c9fb65356779c90488f90b)) - clara.bayley
- use null dataset in roughpaper - ([36db186](https://github.com/yoctoyotta1024/CLEO/commit/36db186baa9fa4c82acf90fbf26c904db323253e)) - clara.bayley
#### Miscellaneous Chores
- delete accidentally readded files - ([6cf509e](https://github.com/yoctoyotta1024/CLEO/commit/6cf509e9746bdc38da4be987570e25cfe4b291ed)) - clara.bayley
- correct void return in docstring - ([36bfe27](https://github.com/yoctoyotta1024/CLEO/commit/36bfe27543dab6f39f76e4526dabc8eddc3de370)) - clara.bayley

- - -

## [v0.77.1](https://github.com/yoctoyotta1024/CLEO/compare/e8b0f5b6c542f8f8b648efadf40460fbcffd72e2..v0.77.1) - 2026-12-01
#### Bug Fixes
- use 64-bit start positions in binary input files - ([e8b0f5b](https://github.com/yoctoyotta1024/CLEO/commit/e8b0f5b6c542f8f8b648efadf40460fbcffd72e2)) - Harshada Balasubramanian, Claude Opus 5.5
#### Continuous Integration
- inputfiles for parallel execution test updated to be compatible with 64 bit format input - ([d96bdea](https://github.com/yoctoyotta1024/CLEO/commit/d96bdeabe47d932e0446be2ebe82bb96db4eee93)) - clara.bayley

- - -

## [v0.77.0](https://github.com/yoctoyotta1024/CLEO/compare/61c0dcaa2bea01350b682feb22ee90565ab936a1..v0.77.0) - 2026-12-01
#### Features
- datasets write out basic setup information as attributes upon their creation - ([61c0dca](https://github.com/yoctoyotta1024/CLEO/commit/61c0dcaa2bea01350b682feb22ee90565ab936a1)) - clara.bayley
#### Performance Improvements
- don't hardcode RAINDROP_RADIUS in dataset metadata - ([ed191f4](https://github.com/yoctoyotta1024/CLEO/commit/ed191f49b79af934b4c711218ed3423620baa0c4)) - clara.bayley
- use string() not wrap string{} - ([cb63a10](https://github.com/yoctoyotta1024/CLEO/commit/cb63a1076c0e104e9a7976d3b790595427caad40)) - clara.bayley
#### Documentation
- update API with new dataset attributes - ([5b49fa9](https://github.com/yoctoyotta1024/CLEO/commit/5b49fa938d4e7e74ef346dfc3bb6c790e63d9639)) - clara.bayley
#### Continuous Integration
- don't compare time created when comparing datasets - ([711e41e](https://github.com/yoctoyotta1024/CLEO/commit/711e41efa16268d8abb614198d897d031a7b3935)) - clara.bayley
#### Refactoring
- add note on cleo constants list - ([0eba576](https://github.com/yoctoyotta1024/CLEO/commit/0eba57661e443e3a89f2f6df7b506644ae668ef1)) - clara.bayley
- make examples and roughpaper compatible with new dataset signature - ([20485c4](https://github.com/yoctoyotta1024/CLEO/commit/20485c40ea6fa797d2d5e97742b436f8d582511e)) - clara.bayley

- - -

## [v0.76.0](https://github.com/yoctoyotta1024/CLEO/compare/f5d69e118db6aee35afe6640207fdb23f4d361b7..v0.76.0) - 2026-11-30
#### Features
- new observers for qrain, qcloud and qaero - ([41ebec8](https://github.com/yoctoyotta1024/CLEO/commit/41ebec8f338a1035e8705dae6b5e4cab41222341)) - clara.bayley
#### Documentation
- add new observer files to API - ([2612aae](https://github.com/yoctoyotta1024/CLEO/commit/2612aaef0c4ea9e20209415b26ec141f362c9d7e)) - clara.bayley
#### Refactoring
- add mass mixing ratio observers to roughpaper - ([e01fec6](https://github.com/yoctoyotta1024/CLEO/commit/e01fec6ac6ddabe73d3f96b6818c8c87eff468c5)) - clara.bayley
#### Miscellaneous Chores
- formatting - ([f5d69e1](https://github.com/yoctoyotta1024/CLEO/commit/f5d69e118db6aee35afe6640207fdb23f4d361b7)) - clara.bayley

- - -

## [v0.75.2](https://github.com/yoctoyotta1024/CLEO/compare/7a0b5f3bbe3a499dcbdfbf89ff8eee25a83138fd..v0.75.2) - 2026-11-30
#### Bug Fixes
- only finalize MPI if Cleo initialised it - ([11be725](https://github.com/yoctoyotta1024/CLEO/commit/11be72515aa5efa828e28fc99cae2275299acd54)) - clara.bayley
- make pybind compatible with python > 3.13 - ([99aac2d](https://github.com/yoctoyotta1024/CLEO/commit/99aac2d65a043754ddf43f1f1dde03ac7d9fe176)) - clara.bayley
#### Documentation
- note on pybind compatibility updated - ([da346f8](https://github.com/yoctoyotta1024/CLEO/commit/da346f8691faf458bb89fc032bce5adcf20cca66)) - clara.bayley
- update additional relative paths since library restructuring - ([7a0b5f3](https://github.com/yoctoyotta1024/CLEO/commit/7a0b5f3bbe3a499dcbdfbf89ff8eee25a83138fd)) - clara.bayley

- - -

## [v0.75.1](https://github.com/yoctoyotta1024/CLEO/compare/f76405968e603bb702610c7b3a7c64bb0ac80275..v0.75.1) - 2026-11-26
#### Bug Fixes
- Cocogitto 7 doesn't support empty packages - ([08ed7d5](https://github.com/yoctoyotta1024/CLEO/commit/08ed7d5c3e2b13195e0d85798c88b391a553f3d9)) - clara.bayley
#### Documentation
- update relative paths since library restructuring - ([4e63a8c](https://github.com/yoctoyotta1024/CLEO/commit/4e63a8cdb93ab962f1029093d97348b18a48561a)) - clara.bayley
- minor update of drifted documentation - ([93fb5bf](https://github.com/yoctoyotta1024/CLEO/commit/93fb5bf7e197ab34bbc9f472449ab4ba6abe0bc5)) - clara.bayley
#### Miscellaneous Chores
- (**deps**) bump cocogitto/cocogitto-action - ([f764059](https://github.com/yoctoyotta1024/CLEO/commit/f76405968e603bb702610c7b3a7c64bb0ac80275)) - dependabot[bot]

- - -

## [v0.75.0](https://github.com/yoctoyotta1024/CLEO/compare/a7f4b620bce82c559fe8f9209ba24f3298b16d87..v0.75.0) - 2026-11-26
#### Features
- handling of new metadata in zarr - ([d3cc0b5](https://github.com/yoctoyotta1024/CLEO/commit/d3cc0b5a20a48b4f7b19fcda1620ea5c48f12b99)) - clara.bayley
- use new metadata in observers - ([7f98fb3](https://github.com/yoctoyotta1024/CLEO/commit/7f98fb3fa381e462d79ce0e7237a4d585461a03f)) - clara.bayley
- new metadata for datasets and new files to organise variable metadata - ([ca0f5d2](https://github.com/yoctoyotta1024/CLEO/commit/ca0f5d2158678b2dc7f8e543f3e33653c7da53b9)) - clara.bayley
#### Bug Fixes
- make examples and roughpaper compatible with new metadata - ([0c5d42f](https://github.com/yoctoyotta1024/CLEO/commit/0c5d42f650f945c95b2b8947af501df78ff0619f)) - clara.bayley
#### Refactoring
- move raindrop radius size limit into cleoconstants - ([a7f4b62](https://github.com/yoctoyotta1024/CLEO/commit/a7f4b620bce82c559fe8f9209ba24f3298b16d87)) - clara.bayley

- - -

## [v0.74.2](https://github.com/yoctoyotta1024/CLEO/compare/12e21b0cd804003db45749ab937d62105285e3c6..v0.74.2) - 2026-11-26
#### Bug Fixes
- return newton raphson convergence to an abort - ([b23b938](https://github.com/yoctoyotta1024/CLEO/commit/b23b938ce4d715f0d676cbb68d053c86245455b7)) - clara.bayley
- missing include for nested libraries inside grids and coupled_dynamics - ([a3c7246](https://github.com/yoctoyotta1024/CLEO/commit/a3c7246c1f5bee76c04ce68d2ce658c50f76a3e1)) - clara.bayley
- zarr library missing mpi dependency - ([f90bdd4](https://github.com/yoctoyotta1024/CLEO/commit/f90bdd4583bbe4e3f4e133a533a0303385d48fe1)) - clara.bayley
- missing cartesiandomain linking in coupldyn_fromfile - ([9e1853a](https://github.com/yoctoyotta1024/CLEO/commit/9e1853a9e42ffcd11da7ec41570bd0a7194f0ea6)) - clara.bayley
- initialise shouldn't depend on cartesiandomain libs - ([372079b](https://github.com/yoctoyotta1024/CLEO/commit/372079b027380f2e43f080bd707d40f928642426)) - clara.bayley
#### Performance Improvements
- clearer path in note - ([89ece1d](https://github.com/yoctoyotta1024/CLEO/commit/89ece1d28ea5dfd30e62a52e6dd217e3d247c27f)) - clara.bayley
#### Documentation
- make compatible with moved around files and cleaner cmake - ([aed0a7e](https://github.com/yoctoyotta1024/CLEO/commit/aed0a7e6a94637c99e7f1009706c305d20f61573)) - clara.bayley
- correct mentions of coupled dynamics and grids - ([169b8d9](https://github.com/yoctoyotta1024/CLEO/commit/169b8d9f2d079a6209ad1c923c0343e7b9714dc1)) - clara.bayley
#### Refactoring
- update includes in examples and roughpaper - ([489671a](https://github.com/yoctoyotta1024/CLEO/commit/489671a9c4039b822070a5da05c42e0d7f792601)) - clara.bayley
- tidy up cmake includes and linking - ([edf4148](https://github.com/yoctoyotta1024/CLEO/commit/edf41485b3f4547deb5034cd1981c9ca0ab95514)) - clara.bayley
- tidy-up cmakes of examples and roughpaper - ([92764ff](https://github.com/yoctoyotta1024/CLEO/commit/92764ffa3d75b86724a6da59c7c13645171382b3)) - clara.bayley
- update includes in examples and roughpaper - ([035ed5a](https://github.com/yoctoyotta1024/CLEO/commit/035ed5add78efb1890eca79b3597e3f2f85316ed)) - clara.bayley
- move cmake options for grids - ([04eeca9](https://github.com/yoctoyotta1024/CLEO/commit/04eeca9e7e92634b4b96e8da26e5667ef7fd3ad5)) - clara.bayley
- move cmake options for coupled dynamics - ([74ae51c](https://github.com/yoctoyotta1024/CLEO/commit/74ae51cd64001759da01b14fef38f6d5fe1b225a)) - clara.bayley
#### Miscellaneous Chores
- remove relative paths into libs - ([b6f8ab3](https://github.com/yoctoyotta1024/CLEO/commit/b6f8ab3bec80f17d51c3d7afea2fa77504cb15ba)) - clara.bayley
- move all grids/domains into grids library - ([6adccaa](https://github.com/yoctoyotta1024/CLEO/commit/6adccaa34af6e6cf7a52638094facbd7f1132125)) - clara.bayley
- move all coupled dynamics into coupled_dynamics - ([12e21b0](https://github.com/yoctoyotta1024/CLEO/commit/12e21b0cd804003db45749ab937d62105285e3c6)) - clara.bayley

- - -

## [v0.74.1](https://github.com/yoctoyotta1024/CLEO/compare/c4f40b3daf8b13614674e8e48f19c4c620c6aada..v0.74.1) - 2026-11-26
#### Bug Fixes
- cocogitto-action now lives under cocogitto - ([92f9956](https://github.com/yoctoyotta1024/CLEO/commit/92f9956898c803a91d7de50567706d8fb42254c4)) - clara.bayley
#### Miscellaneous Chores
- (**deps**) bump the actions group with 5 updates - ([c4f40b3](https://github.com/yoctoyotta1024/CLEO/commit/c4f40b3daf8b13614674e8e48f19c4c620c6aada)) - dependabot[bot]

- - -

## [v0.74.0](https://github.com/yoctoyotta1024/CLEO/compare/75fe1816102759d829d1efc195ef7e8feafc14b3..v0.74.0) - 2026-11-26
#### Bug Fixes
- update bubble script to be compatible with new bubble python example and new scripting - ([1685d81](https://github.com/yoctoyotta1024/CLEO/commit/1685d813ec0ca04bd0e624d7bfa9f461506665cf)) - clara.bayley
- smaller cond/evap minimum timestep - ([e4cf054](https://github.com/yoctoyotta1024/CLEO/commit/e4cf054bf5b6087ffd1e4f5f8bd5f908f2c37bc1)) - clara.bayley
- sdid must be first sd observer - ([4ba9231](https://github.com/yoctoyotta1024/CLEO/commit/4ba92311079d178b7e61492704f69c0c115ce25b)) - clara.bayley
- temporary fix while collective dataset cannot handle more than one unsigned int sd output - ([a8cb5f3](https://github.com/yoctoyotta1024/CLEO/commit/a8cb5f3ca9ca61af8176e38f448249a070e18b14)) - clara.bayley
#### Documentation
- update args explained in documentation - ([ad8481e](https://github.com/yoctoyotta1024/CLEO/commit/ad8481ed55b8b5cf898cf287518e334697079ce9)) - clara.bayley
- improve explanation of roughapper - ([78dcc97](https://github.com/yoctoyotta1024/CLEO/commit/78dcc978783feb23eaee7a133be52309318d0da8)) - clara.bayley
- more explanation how to use the bash scripts for yourself - ([ffd2fc1](https://github.com/yoctoyotta1024/CLEO/commit/ffd2fc1629d7d67181a1647d10ef05826a38274c)) - clara.bayley
- make compatible with new scripting - ([a55dde1](https://github.com/yoctoyotta1024/CLEO/commit/a55dde16546ab75a9fbda36207d633f98613423a)) - clara.bayley
- overhaul of developer guidelines - ([dc403e2](https://github.com/yoctoyotta1024/CLEO/commit/dc403e280ed581252aef24fe20e8bdd672414292)) - clara.bayley
- reorganise for developers section - ([99ab3c7](https://github.com/yoctoyotta1024/CLEO/commit/99ab3c79d02091ea9e06c52ffb3e1603b1f7b1cd)) - clara.bayley
- chore rename index to prog_guide - ([a0b1f2b](https://github.com/yoctoyotta1024/CLEO/commit/a0b1f2be1296ad440f5d37bc4430df4d1d3df3aa)) - clara.bayley
- re-arrange developer docs - ([8dfb5cb](https://github.com/yoctoyotta1024/CLEO/commit/8dfb5cbb38556f27ed9edb5e83f21f0d0c204caa)) - clara.bayley
- rename deep dive as programming guide - ([c885cbf](https://github.com/yoctoyotta1024/CLEO/commit/c885cbf7af5bd585e51fc4bb2819f234692351ff)) - clara.bayley
- update introductory figures - ([7e233fc](https://github.com/yoctoyotta1024/CLEO/commit/7e233fc5f7ae475eb1aa85874667a79f8e2c1a16)) - clara.bayley
- change path to figures - ([8c3c2b1](https://github.com/yoctoyotta1024/CLEO/commit/8c3c2b1a3a32278c4397d39660a3522e8e2405eb)) - clara.bayley
- merge motivation and background pages - ([85eb556](https://github.com/yoctoyotta1024/CLEO/commit/85eb5561f554cf437f5bdd12b1e904fefc1197e5)) - clara.bayley
- rename programming guide as general introduction - ([5687c5a](https://github.com/yoctoyotta1024/CLEO/commit/5687c5a1dbd759a1f6a584cc97844b8e171c5248)) - clara.bayley
- correct list of deep dive doc pages - ([a8e2ed7](https://github.com/yoctoyotta1024/CLEO/commit/a8e2ed7974cd23a3dafde2cffd0da7044cd54c8c)) - clara.bayley
- re-write external project how-to deep dive - ([cc69ee6](https://github.com/yoctoyotta1024/CLEO/commit/cc69ee69b65f1559eccac46f759786f5b53e6d53)) - clara.bayley
- update coupled dynamics code deep dive - ([91d1441](https://github.com/yoctoyotta1024/CLEO/commit/91d144199634b0a7be3ba16c7faa4c3bc8aeacb0)) - clara.bayley
- correct note on clashing CartesianDynamics struct API names - ([0416aab](https://github.com/yoctoyotta1024/CLEO/commit/0416aab0f9c839a793e0e811c2569c6089aa7c73)) - clara.bayley
- minor tweaks to environment info - ([eb70069](https://github.com/yoctoyotta1024/CLEO/commit/eb70069dcd238e617d04c5b81d88053897775ea3)) - clara.bayley
- update C++ libs API - ([de470e7](https://github.com/yoctoyotta1024/CLEO/commit/de470e7353262075442098f72b6949aef22e5948)) - clara.bayley
- update cleopy API - ([db4966c](https://github.com/yoctoyotta1024/CLEO/commit/db4966c68a8156f738cdbacf89bdaf27eb1c33c0)) - clara.bayley
- include all libs in doxygen input and conf projects - ([f7179bc](https://github.com/yoctoyotta1024/CLEO/commit/f7179bcbe42b2abce83f34798d250ffa2e3ddf60)) - clara.bayley
- ammendments to the deep dive - ([fed525f](https://github.com/yoctoyotta1024/CLEO/commit/fed525fa847c300272ce8deca8cb811e50d597db)) - clara.bayley
- expansion on coupling guide - ([021683a](https://github.com/yoctoyotta1024/CLEO/commit/021683a3043f20af39da59ed124c351be8adc5b2)) - clara.bayley
- add links to intro - ([3b46629](https://github.com/yoctoyotta1024/CLEO/commit/3b46629b7ddf87a85bfad086dd62f1adfe9517e2)) - clara.bayley
- include cleo references and change bib style - ([1592423](https://github.com/yoctoyotta1024/CLEO/commit/1592423da44bd112b686a13cb437e9348ad04d74)) - clara.bayley
- improve landing page and remove quickstart - ([cd6be56](https://github.com/yoctoyotta1024/CLEO/commit/cd6be566d47a2389621970a45833cef5379191f9)) - clara.bayley
- change project name CLEO to Cleo - ([df69ac9](https://github.com/yoctoyotta1024/CLEO/commit/df69ac9b9a0ccd207fdd8b7b884a8d46d22c6e05)) - clara.bayley
- better admonition rather than note - ([aeb3cc7](https://github.com/yoctoyotta1024/CLEO/commit/aeb3cc7f5de9f03b112ab21c42cc17a4086196dc)) - clara.bayley
- rename and remove index lookups on landing pages - ([1b642d1](https://github.com/yoctoyotta1024/CLEO/commit/1b642d14a64501e1fad86d6a64437a1b38815075)) - clara.bayley
- remove redundant note - ([7677da4](https://github.com/yoctoyotta1024/CLEO/commit/7677da47239128a2aebfde959821c1fa8e851765)) - clara.bayley
#### Features
- copy yac source config into tmp like for cleo config - ([253d78e](https://github.com/yoctoyotta1024/CLEO/commit/253d78ed0a87fe4bca94fbd27ebac6a9cc8af94e)) - clara.bayley
#### Miscellaneous Chores
- **(deps)** bump the python-minor-patch group with 2 updates - ([1a61b61](https://github.com/yoctoyotta1024/CLEO/commit/1a61b61200b9aa426f5a466f343f80106989ab9c)) - dependabot[bot]
- **(deps)** bump the pre-commit-hooks group with 2 updates - ([75fe181](https://github.com/yoctoyotta1024/CLEO/commit/75fe1816102759d829d1efc195ef7e8feafc14b3)) - dependabot[bot]
- delete redundant run_bubble_tmp.sh - ([4c41c36](https://github.com/yoctoyotta1024/CLEO/commit/4c41c36805d01a828a7611a12814e896a788e9af)) - clara.bayley
- update icon-mpim to icon - ([b6886db](https://github.com/yoctoyotta1024/CLEO/commit/b6886dbdd7ffa276ed67400039f711981b44453c)) - clara.bayley
- change location of icon-mpim bubble data - ([adcfb8c](https://github.com/yoctoyotta1024/CLEO/commit/adcfb8c6e6941917f5a5584ea2fb38bed4f2df63)) - clara.bayley
- delete redundant out-of-date quickstart doc - ([88c2562](https://github.com/yoctoyotta1024/CLEO/commit/88c256240e67b60f6c1b915c9399ef7205deccc2)) - clara.bayley
- correct typo - ([0dcd3af](https://github.com/yoctoyotta1024/CLEO/commit/0dcd3af3b7f0b9f7f55fb32a2778fe2d541336c7)) - clara.bayley
- delete very old depreciated files - ([2f2a6b0](https://github.com/yoctoyotta1024/CLEO/commit/2f2a6b0d6f9233694e063c9246e138429ea0a680)) - clara.bayley
- typos - ([0ef5bb7](https://github.com/yoctoyotta1024/CLEO/commit/0ef5bb708f0299dad352b619f4d6cdcdbf7f437b)) - clara.bayley
- delete unwanted file descriptions - ([21f515d](https://github.com/yoctoyotta1024/CLEO/commit/21f515dc530fb47a74ad2eefaeb480a8e828ec90)) - clara.bayley
#### Performance Improvements
- clean-up comments - ([f614913](https://github.com/yoctoyotta1024/CLEO/commit/f614913aaeb1e0da93121c2c80d33145e07f24d9)) - clara.bayley
#### Refactoring
- improve interpolation stack for two-way coupling from Cleo to ICON - ([1bdd4fe](https://github.com/yoctoyotta1024/CLEO/commit/1bdd4fe6969b7501ffd4201b9d99f8f93daa8d82)) - clara.bayley
- do alter thermo in bubble - ([a5d254f](https://github.com/yoctoyotta1024/CLEO/commit/a5d254f8cb7b3297a7bf5c9f959877d17428c251)) - clara.bayley
- improve interpolation stack and use high resolution - ([c9bb688](https://github.com/yoctoyotta1024/CLEO/commit/c9bb6889fe6d1f6c6382ea73741cfb63b8504dcb)) - clara.bayley
- make bubble domain smaller - ([eca47fb](https://github.com/yoctoyotta1024/CLEO/commit/eca47fbfd8dd9b2b3612fc7d384277866839f43f)) - clara.bayley
- loosen conditions on condensation settings for bubble - ([e2e1f38](https://github.com/yoctoyotta1024/CLEO/commit/e2e1f38f87ef627d18289cf27b63b5817b96a533)) - clara.bayley
- error on Newton Raphson (NR) method changed to a warning - ([51ea7d2](https://github.com/yoctoyotta1024/CLEO/commit/51ea7d2fbd53d69ecd2b41491fc3c337002f5b0b)) - clara.bayley
- avoid errors with rspan and microphysics timestepping changes - ([c4a28a3](https://github.com/yoctoyotta1024/CLEO/commit/c4a28a36aedad944441f8fabdebbab7502be3d57)) - clara.bayley
- give bubble dry aerosol initial conditions and microphysics - ([b2b813b](https://github.com/yoctoyotta1024/CLEO/commit/b2b813bf5703ae28a57b633b91690f23f758f38d)) - clara.bayley
- change location of tmp, bin and share for bubble example - ([fcc896b](https://github.com/yoctoyotta1024/CLEO/commit/fcc896bb5a3a7235a222556e95817b11fd39700a)) - clara.bayley
- make bubble example suitable for mpi domain decomposition - ([2b0eac8](https://github.com/yoctoyotta1024/CLEO/commit/2b0eac83f2818554ae307290305548da67404d71)) - clara.bayley
- re-organise the examples landing page - ([9bbf0e6](https://github.com/yoctoyotta1024/CLEO/commit/9bbf0e6e51a4ed4ae28e1858284d77cd768f1aad)) - clara.bayley
- reorganise where restrictions on running certain examples are documented - ([200f03c](https://github.com/yoctoyotta1024/CLEO/commit/200f03c0e0de6b19f668a40c703fae0949cd508a)) - clara.bayley
- move bashscripts_detail into programming guide and rename - ([9d52e8a](https://github.com/yoctoyotta1024/CLEO/commit/9d52e8ad4daaf51beb3e12c8a601f1f3992e645b)) - clara.bayley
- rename functions to avoid confusion with cleopy - ([a87f2e3](https://github.com/yoctoyotta1024/CLEO/commit/a87f2e3c240576653d4ae574f4d82e776e8c377e)) - clara.bayley
- missing allsupers parameter in docstring - ([09505ba](https://github.com/yoctoyotta1024/CLEO/commit/09505bafa331606ee20462e98c1aa7d0daee77d7)) - clara.bayley
- first draft deep_dive section to docs - ([d5605bb](https://github.com/yoctoyotta1024/CLEO/commit/d5605bbcdfea5a31934a0819dd053ef0084cda35)) - clara.bayley

- - -

## [v0.73.0](https://github.com/yoctoyotta1024/CLEO/compare/b91025529976297116fa5378247ae6d1fa9d0238..v0.73.0) - 2026-11-26
#### Features
- add dependabot version updating - ([21c3bf0](https://github.com/yoctoyotta1024/CLEO/commit/21c3bf07bde2569a446df65edfd57b1d25359aef)) - clara.bayley
- add uv.lock file to repo - ([0da174e](https://github.com/yoctoyotta1024/CLEO/commit/0da174e0ea3cb401f29d3e2402a597056fcc8df1)) - clara.bayley
- include clang-format guidelines in repo - ([b910255](https://github.com/yoctoyotta1024/CLEO/commit/b91025529976297116fa5378247ae6d1fa9d0238)) - clara.bayley
#### Miscellaneous Chores
- formatting roughpaper python files with updated ruff - ([24b6c46](https://github.com/yoctoyotta1024/CLEO/commit/24b6c46de78978c79d170c0a714ae5d60ca1de42)) - clara.bayley
- update ruff pre-commit name to ruff-check - ([355b2ff](https://github.com/yoctoyotta1024/CLEO/commit/355b2ffdea9153a37511292ec420ad9813b11663)) - clara.bayley
- formatting python files with updated ruff - ([fe5f45d](https://github.com/yoctoyotta1024/CLEO/commit/fe5f45d5bfc2825557b90c0233a286fead5f2870)) - clara.bayley
- update pre-commit hooks - ([250ec97](https://github.com/yoctoyotta1024/CLEO/commit/250ec9705429a5561ddc4ba64de492920dd6be14)) - clara.bayley
- update python package dependencies' versions - ([440ea49](https://github.com/yoctoyotta1024/CLEO/commit/440ea49c25925f1e732276e43d4c4da881ddcbc0)) - clara.bayley
#### Refactoring
- update readme - ([5fe43d3](https://github.com/yoctoyotta1024/CLEO/commit/5fe43d396e021934545162e47482b2f03c902a47)) - clara.bayley
- add uv lock to pre-commit - ([50ae93b](https://github.com/yoctoyotta1024/CLEO/commit/50ae93b6470fcc9f27c2611715fc35c56d0077ae)) - clara.bayley

- - -

## [v0.72.0](https://github.com/yoctoyotta1024/CLEO/compare/c82b7e8f948d769f97845135dbe5057b7ac7ffe6..v0.72.0) - 2026-11-26
#### Bug Fixes
- drop the x86-only -mpc64 from the vanilla debug flags - ([39dd458](https://github.com/yoctoyotta1024/CLEO/commit/39dd458ee9d65b861dad79dbb848d3d0acab94ab)) - Claude
- reset modules at the start of the JUPITER job scripts - ([9363a43](https://github.com/yoctoyotta1024/CLEO/commit/9363a437b01b0c359fbe2e9bc6cde702ce744337)) - Harshada Balasubramanian
- quote the source and build paths for cmake and make - ([f955055](https://github.com/yoctoyotta1024/CLEO/commit/f955055ac80f83261882e3c3b2d0a1f63fceb75f)) - Harshada Balasubramanian
- reject a build directory equal to the CLEO source directory - ([75edf8c](https://github.com/yoctoyotta1024/CLEO/commit/75edf8c7115bda7189095da0cc7d197afa43825e)) - Harshada Balasubramanian
- set Kokkos_ARCH_AMPERE80 for Levante CUDA builds - ([2b8f81e](https://github.com/yoctoyotta1024/CLEO/commit/2b8f81e6fd63c7f572cd8378d32984095dfc4b6a)) - Harshada Balasubramanian
- drop curl --retry-all-errors in Levante's install_yac.sh - ([2e5fd6d](https://github.com/yoctoyotta1024/CLEO/commit/2e5fd6d65edc9107d475ba65294155d17e9ee833)) - Harshada Balasubramanian
- point CLEO_YAC_MODULE_PATH at libs/configuration/cmake - ([b8ebadb](https://github.com/yoctoyotta1024/CLEO/commit/b8ebadbedba7a5fadd59b5ba7c4ad0de14187b10)) - Harshada Balasubramanian
- put Open MPI's lib folder on LD_LIBRARY_PATH at runtime on Levante - ([542c48e](https://github.com/yoctoyotta1024/CLEO/commit/542c48e25ab580337c620258d58166927ab6c768)) - Harshada Balasubramanian
- get all examples building and running on JUPITER - ([49b605b](https://github.com/yoctoyotta1024/CLEO/commit/49b605b32b6e5cb23eac40f1d26906660112d15e)) - Harshada Balasubramanian
- load the machine toolchain before compiling in run mode - ([942cc13](https://github.com/yoctoyotta1024/CLEO/commit/942cc13d1aada6178ac8db1a49d4833d5297df6c)) - Harshada Balasubramanian
- documentation version 1 - ([4d071e0](https://github.com/yoctoyotta1024/CLEO/commit/4d071e085e900a731b304c5990aa21792f516698)) - Harshada Balasubramanian
- make scripts_2 shell scripts executable - ([70063fd](https://github.com/yoctoyotta1024/CLEO/commit/70063fdf25f45b5b35e6c5bd55681f066dab2f4d)) - Harshada Balasubramanian
- spelt jupiter wrong - ([08c0f79](https://github.com/yoctoyotta1024/CLEO/commit/08c0f7975b5ffd868f6edc063afe6eeedc1e425b)) - Harshada Balasubramanian
- simplify kokkostools env behavior across machines - ([2b55106](https://github.com/yoctoyotta1024/CLEO/commit/2b5510678cc09b23725ffc5d724be165ddd81834)) - Harshada Balasubramanian
- correct kokkostools argument wiring by build type - ([c58b052](https://github.com/yoctoyotta1024/CLEO/commit/c58b052e12615eea69b72275516d94a7bfbfa734)) - Harshada Balasubramanian
- pass CMake build type from CLEO_ENABLEDEBUG - ([318b8e0](https://github.com/yoctoyotta1024/CLEO/commit/318b8e07c1be277e5011cba8886660300c76399d)) - Harshada Balasubramanian
- restrict vanilla experiments to supported set - ([f6428c1](https://github.com/yoctoyotta1024/CLEO/commit/f6428c18d2a02bdf5a99d63139c0471297f3c6d4)) - Harshada Balasubramanian
- skip broken MPI wrappers and always require CLEO_YACYAXTROOT - ([43ff63b](https://github.com/yoctoyotta1024/CLEO/commit/43ff63bd92abe2d153317f4ab9b6f34365ad8338)) - Harshada Balasubramanian
#### Continuous Integration
- owncloud yacyaxt to nextcloud migration - ([7712a78](https://github.com/yoctoyotta1024/CLEO/commit/7712a78dd6a68cfd808b971192cefa5722c54c8f)) - clara.bayley
#### Documentation
- list all modes in the job scripts' usage, keep login-node builds for Jupiter only - ([0d91ff2](https://github.com/yoctoyotta1024/CLEO/commit/0d91ff2fba81a1c2a1ac11f7d8368ca3a723d905)) - Harshada Balasubramanian
- drop the Jupiter Kokkos architecture note from extern.rst - ([f98a4af](https://github.com/yoctoyotta1024/CLEO/commit/f98a4afa765c9b3ce612cc8a76d4577f3fb03e96)) - Harshada Balasubramanian
- remove the note that the YAC path is unused in the machine pages - ([363ce7e](https://github.com/yoctoyotta1024/CLEO/commit/363ce7ed867bd98d69dfb0a9a3f223e956204899)) - Harshada Balasubramanian
- remove the CLEO_YACYAXTROOT note from bashscripts.rst - ([15444a5](https://github.com/yoctoyotta1024/CLEO/commit/15444a5f5a44c66205179863769cb340dbbb4d7f)) - Harshada Balasubramanian
- drop confusing "(for debug and release builds)" in bashscripts.rst - ([e935f3d](https://github.com/yoctoyotta1024/CLEO/commit/e935f3d1641de0f0cdf6012be3312e690b93f559)) - Harshada Balasubramanian
- note that the MPI examples only work on CPUs - ([e8777b2](https://github.com/yoctoyotta1024/CLEO/commit/e8777b2edea223d13a98aa720f6e8ccc1622050a)) - Harshada Balasubramanian
- add "The Bash Scripts in Detail" page and scripts/README.md - ([51b8223](https://github.com/yoctoyotta1024/CLEO/commit/51b8223a32b523b7f5081ff217945bb536c42dfb)) - Harshada Balasubramanian
#### Features
- CLEO_PATH2BUILD is the exact build directory - ([85c7379](https://github.com/yoctoyotta1024/CLEO/commit/85c737948aed20a50183436218a168e1127ac10a)) - Harshada Balasubramanian
- python_bindings on Levante requires gcc - ([3cdfab9](https://github.com/yoctoyotta1024/CLEO/commit/3cdfab9b4b70065b68626bbbdfd16ac7c8de4ab3)) - Harshada Balasubramanian
- CLEO_YACYAXTROOT holds one YAC/YAXT install per compiler - ([4f9c780](https://github.com/yoctoyotta1024/CLEO/commit/4f9c780260492a45c85c81f49b2e476a92696e01)) - Harshada Balasubramanian
- let an exported CLEO_PATH2CLEO override the job scripts' default - ([3243e41](https://github.com/yoctoyotta1024/CLEO/commit/3243e4112e38b9a234b7731d5836bc571c6af2b2)) - Harshada Balasubramanian
- job scripts take a list of steps; rename the build step to configure - ([f25fce8](https://github.com/yoctoyotta1024/CLEO/commit/f25fce8ce5b4d0c49843c7a70fc8fb4f58c35a8e)) - Harshada Balasubramanian
- split generating the input files from running the executable - ([5dbd5a8](https://github.com/yoctoyotta1024/CLEO/commit/5dbd5a8fc3dd59b6db0b11767f860ebe6f113987)) - Harshada Balasubramanian
- gpu.sh always uses the cuda build type - ([5cd66a8](https://github.com/yoctoyotta1024/CLEO/commit/5cd66a8cd9f76bebadfc02b67be79afc491f31d6)) - Harshada Balasubramanian
- add threads builds to the vanilla example list - ([4ad9883](https://github.com/yoctoyotta1024/CLEO/commit/4ad9883f639e6a0f4ffeee5edffbb6c100e060c4)) - Harshada Balasubramanian
- optional settings section in the job scripts - ([46e352c](https://github.com/yoctoyotta1024/CLEO/commit/46e352c1ecb142f56872870243c7d3cb5073aa68)) - Harshada Balasubramanian
- run roughpaper with the scripts; remove scripts_old - ([fef4d2b](https://github.com/yoctoyotta1024/CLEO/commit/fef4d2be3c05eff68314ece824575b51f37bec45)) - Harshada Balasubramanian
- make_clean builds from scratch - ([0830900](https://github.com/yoctoyotta1024/CLEO/commit/08309006e50e4f4c09295149fa96444a44e3072b)) - Harshada Balasubramanian
- upgrade kokkos to run with cuda 13.0 - ([4d84b70](https://github.com/yoctoyotta1024/CLEO/commit/4d84b7098a17b3c4185fe2c6de1a70d9340992cb)) - Harshada Balasubramanian
- cpu scripts for jupyter - ([49eabb4](https://github.com/yoctoyotta1024/CLEO/commit/49eabb48d3f080239b882b1f2e6b6632d2304a39)) - Harshada Balasubramanian
- helper scripts for jupyter - ([3bf48ab](https://github.com/yoctoyotta1024/CLEO/commit/3bf48ab23dcc71b29f36594ee80dddae9a195d6e)) - Harshada Balasubramanian
- add opt-in auto install for kokkostools experiment - ([b0b5b70](https://github.com/yoctoyotta1024/CLEO/commit/b0b5b70a9f2069eec30adc435cab0fc4f3c07bfc)) - Harshada Balasubramanian
- update levante scripts - ([542d3ec](https://github.com/yoctoyotta1024/CLEO/commit/542d3ec6a8de76e4497b3a8606c4918332a8d2db)) - Harshada Balasubramanian
- script version for vanilla - ([cb7623c](https://github.com/yoctoyotta1024/CLEO/commit/cb7623cdb5115293a3c1990880330377a575ba3e)) - Harshada Balasubramanian
#### Miscellaneous Chores
- small fixes from review - ([c044e2a](https://github.com/yoctoyotta1024/CLEO/commit/c044e2a3049ee4292ec4c746d45046a7262cebab)) - Harshada Balasubramanian
- use a <YOUR_ACCOUNT> placeholder in the JUPITER job scripts - ([c40ff4f](https://github.com/yoctoyotta1024/CLEO/commit/c40ff4f240062c23a3746a6df7f5569684a8bf81)) - Harshada Balasubramanian
- take roughpaper out of the default example lists - ([48b8a70](https://github.com/yoctoyotta1024/CLEO/commit/48b8a701285e5f735de6034bea22182ac789ddf9)) - Harshada Balasubramanian
- update list of tested experiments - ([ac32e80](https://github.com/yoctoyotta1024/CLEO/commit/ac32e805e47cad142549f2019ffd4c94fce27ebe)) - Harshada Balasubramanian
- add all experiments for testing on vanilla - ([68513bd](https://github.com/yoctoyotta1024/CLEO/commit/68513bded7b68c7e8955e7af4628f0e4a92e5abd)) - Harshada Balasubramanian
- examples.sh, "machine" wording, JUPITER login-node builds, docs fixes - ([22e274f](https://github.com/yoctoyotta1024/CLEO/commit/22e274f9d279db8f146d5edbc35a621b12558dc1)) - Harshada Balasubramanian
- remove run_launcher; request full Levante cores in job scripts - ([29e2398](https://github.com/yoctoyotta1024/CLEO/commit/29e2398bb6b953c9a4f176fea80e93c6553aa0cd)) - Harshada Balasubramanian
- rename scripts to scripts_old and scripts_2 to scripts - ([cf1ab8b](https://github.com/yoctoyotta1024/CLEO/commit/cf1ab8ba4b31ccdc851e6968c97b10323788de5a)) - Harshada Balasubramanian
- remove old scripts replaced by scripts_2 - ([6839286](https://github.com/yoctoyotta1024/CLEO/commit/683928678d2a9c6ea60acc8c63b2b82a755e0baa)) - Harshada Balasubramanian
- remove kokkos tools profiling and NSYS_PREFIX - ([9672fd8](https://github.com/yoctoyotta1024/CLEO/commit/9672fd85f8983bf41d4f5a4f1fffca8d66480985)) - Harshada Balasubramanian
- remove redundancy in the experiment - ([e31e987](https://github.com/yoctoyotta1024/CLEO/commit/e31e98717a708eabf4af4963614c2ba6b2d8ad2e)) - Harshada Balasubramanian
- rm kokkos_tools related dinge - ([d8b3e33](https://github.com/yoctoyotta1024/CLEO/commit/d8b3e33ff2044457c4007bb787292d9d77025dc3)) - Harshada Balasubramanian
- consistency across different builds - ([13ae1c2](https://github.com/yoctoyotta1024/CLEO/commit/13ae1c224b0225cbc823de81d5ffbf683be41383)) - Harshada Balasubramanian
- add machine specific build flags - ([bfd9ffc](https://github.com/yoctoyotta1024/CLEO/commit/bfd9ffc4c1ed673ff95ce3e2c8909017f5096753)) - Harshada Balasubramanian
- cleanup - ([ea06b2d](https://github.com/yoctoyotta1024/CLEO/commit/ea06b2dbc223d1ac90c124d14523b3e3e0977a5f)) - Harshada Balasubramanian
- update gpu scripts for levante - ([0a32931](https://github.com/yoctoyotta1024/CLEO/commit/0a32931275120bb8a5f57e258aa43a95d69d6a08)) - Harshada Balasubramanian
- edit gpu scripts - ([c52b7db](https://github.com/yoctoyotta1024/CLEO/commit/c52b7dbdeb1728cffcdbfaf3d5f5dead7af070c2)) - Harshada Balasubramanian
- remove changes from scripts - ([dd0ee43](https://github.com/yoctoyotta1024/CLEO/commit/dd0ee43e0f44b1df6cfa244406a7e3a98c343e06)) - Harshada Balasubramanian
- update experiment list for levante testing - ([2de11c5](https://github.com/yoctoyotta1024/CLEO/commit/2de11c52382c7cfe5ac7b8682bca82d3da0b5cee)) - Harshada Balasubramanian
- document required env vars in script entrypoints - ([852c643](https://github.com/yoctoyotta1024/CLEO/commit/852c64398bf5220c228fa26e634f858f071b78aa)) - Harshada Balasubramanian
- unify levante loading and enable gpu flow - ([fe096b1](https://github.com/yoctoyotta1024/CLEO/commit/fe096b1a591abe1f148705fc8ce613637bfbe79f)) - Harshada Balasubramanian
- refactor levante scripts to explicit helper APIs - ([f9fd438](https://github.com/yoctoyotta1024/CLEO/commit/f9fd438762d34adb89c6fa07b25c5fe425d63afb)) - Harshada Balasubramanian
- restructure script2 file structure - ([4dc32d7](https://github.com/yoctoyotta1024/CLEO/commit/4dc32d710596d29e33a78bfafe1297fe7d66a00a)) - Harshada Balasubramanian
- restructure script2 file structure - ([20b40a5](https://github.com/yoctoyotta1024/CLEO/commit/20b40a515a627a396cac0459f92afe4fbd172702)) - Harshada Balasubramanian
- update sbatch scripts - ([da43076](https://github.com/yoctoyotta1024/CLEO/commit/da430763d9c5e1d672865a9d94c989e23e56fe0b)) - Harshada Balasubramanian
- formatting - ([c82b7e8](https://github.com/yoctoyotta1024/CLEO/commit/c82b7e8f948d769f97845135dbe5057b7ac7ffe6)) - clara.bayley
#### Refactoring
- tidy the load_example_config interface - ([31c969a](https://github.com/yoctoyotta1024/CLEO/commit/31c969ad418c66cccc2e3eeb6876e75fed2d2e9a)) - Harshada Balasubramanian
- load the build toolchain once in the driver - ([dafdb1a](https://github.com/yoctoyotta1024/CLEO/commit/dafdb1a48ab6ce970ab4af78201e173955724e7e)) - Harshada Balasubramanian
- drop the unused NONE branch, eval and check_yac - ([7d6ff22](https://github.com/yoctoyotta1024/CLEO/commit/7d6ff226b35e96098a651ad39d5c65a2625d5f16)) - Harshada Balasubramanian
- remove the CLEO_MAKE_CLEAN option - ([0770cfb](https://github.com/yoctoyotta1024/CLEO/commit/0770cfbe81864014fd1b15f36e98f3d132919c24)) - Harshada Balasubramanian

- - -

## [v0.71.0](https://github.com/yoctoyotta1024/CLEO/compare/d2b7de5e844eefef26c6f0fbb8b3f1aa797bae36..v0.71.0) - 2026-10-29
#### Bug Fixes
- missing cartesiandomain library dependency - ([aecbd37](https://github.com/yoctoyotta1024/CLEO/commit/aecbd37022ba9eda6451e98cb205f3783e159d05)) - clara.bayley
- add fallback nnn in case max distance exceeded - ([f880676](https://github.com/yoctoyotta1024/CLEO/commit/f880676042b2ec46876d6d0d42e8913019963256)) - clara.bayley
- fix two-way coupling filling and deleting of buffer - ([21467a3](https://github.com/yoctoyotta1024/CLEO/commit/21467a37528e5baad90f3be18c02f8818d550028)) - clara.bayley
- correct sending of fields function - ([38d8613](https://github.com/yoctoyotta1024/CLEO/commit/38d861387dc005e3e5e7a12f247d51aa732e1cd3)) - clara.bayley
- bad naming of function - ([fd98449](https://github.com/yoctoyotta1024/CLEO/commit/fd98449c2e0e07e084dc319ec0735ebb94869686)) - clara.bayley
- don't need conversion for qcond and qvap - ([1907c0f](https://github.com/yoctoyotta1024/CLEO/commit/1907c0f1ce32f83ff4e4e639d8f14b18c7cea4bf)) - clara.bayley
- further correcting receiving of horizontal wind fields - ([bddd7cd](https://github.com/yoctoyotta1024/CLEO/commit/bddd7cdfd85d576d0c924a01c7cb0a0fc65776fd)) - clara.bayley
- correct receiving of horizontal wind fields - ([a26466c](https://github.com/yoctoyotta1024/CLEO/commit/a26466c6c4a60f1dcfddfa465f1fef429d414b74)) - clara.bayley
- revert f496c6efb1e7528c992bc205c2242099d00b338b - ([cd6a3c0](https://github.com/yoctoyotta1024/CLEO/commit/cd6a3c01cf6779f05fdbb8184fe815197e8f5157)) - clara.bayley
- division to convert to radians from meters - ([d9f3f95](https://github.com/yoctoyotta1024/CLEO/commit/d9f3f95ea35e13ac11acb152128b74ebfff1a180)) - clara.bayley
- add error tolerance on CartesianCheckBounds i.e. check_bounds - ([adb50c0](https://github.com/yoctoyotta1024/CLEO/commit/adb50c01d51418809b5cd6bda0458091c9520516)) - clara.bayley
- incorrect grid setting with rounding errors - ([e0a8294](https://github.com/yoctoyotta1024/CLEO/commit/e0a8294b50ac6c4e1dc65d5ed24dc3c850e8b813)) - clara.bayley
- remove broken unique cell ids check - ([dd85231](https://github.com/yoctoyotta1024/CLEO/commit/dd852313cfbd234583c078153114ad7c7bd0aeb1)) - clara.bayley
- compile time warnings - ([e05a778](https://github.com/yoctoyotta1024/CLEO/commit/e05a778abbd540726795d9d15f91f243085a57ce)) - clara.bayley
- adapt cleo domain for bubble of icon x-y domain - ([7fd9189](https://github.com/yoctoyotta1024/CLEO/commit/7fd9189d6a943c3db3c960e1d56334655f4b68d5)) - clara.bayley
- correct domain dimensions to be consistent with sub-section of bubble domain - ([b1a7f19](https://github.com/yoctoyotta1024/CLEO/commit/b1a7f19110c8e5a9df8eef024ff59533fc29eb92)) - clara.bayley
#### Features
- functions to calculate rain and cloud mass in each gbx - ([e69d6c2](https://github.com/yoctoyotta1024/CLEO/commit/e69d6c22a67ad2ae554fcc40337dc8a640082b69)) - clara.bayley
- use seperate yac coupling config instead of settings within cleo - ([e397c68](https://github.com/yoctoyotta1024/CLEO/commit/e397c684e15dc91c251cded592ee2a79edb96377)) - clara.bayley
- new struct for yac settings seperate from yac cartesian dynamics - ([c83d15d](https://github.com/yoctoyotta1024/CLEO/commit/c83d15d4ddba4bf3356335144b22b2bc2c9b091c)) - clara.bayley
- add yac debug_file to config params - ([4ecf495](https://github.com/yoctoyotta1024/CLEO/commit/4ecf495bd11e159be5a2d1f707cc68ea54feab28)) - clara.bayley
- use long/lat to meters conversion from config for yac grid defs - ([fd9065d](https://github.com/yoctoyotta1024/CLEO/commit/fd9065d21d1a022864297a57c6a98016ff402a20)) - clara.bayley
- Added a feature to read component metadata and interpret it as a coupling flag to switch between oneway and twoway coupling with ICON. - ([d9c2646](https://github.com/yoctoyotta1024/CLEO/commit/d9c26469702f4406ccbd230c025ad9aef9075373)) - dlaparna7
- Further development of modified grid definitions. - ([47caea4](https://github.com/yoctoyotta1024/CLEO/commit/47caea4cd32e5134fb794b7c4b3dd8ec70d0a3e3)) - dlaparna7
- First draft of modified grid definition with local sizes - ([6d0f3c2](https://github.com/yoctoyotta1024/CLEO/commit/6d0f3c2d72c69de21deda0d312446ab95733c925)) - dlaparna7
#### Miscellaneous Chores
- rename received variables for clarity - ([fa23ac1](https://github.com/yoctoyotta1024/CLEO/commit/fa23ac11e9f0b0c17efd5031ab5e8004d8cf443f)) - clara.bayley
- formatting - ([102881e](https://github.com/yoctoyotta1024/CLEO/commit/102881eb8cb7767babb31a1a895caad80666c351)) - clara.bayley
- rename buffer for clarity - ([76e5ae3](https://github.com/yoctoyotta1024/CLEO/commit/76e5ae330c69e75998b072989339a49e995619c8)) - clara.bayley
- rename YacDynamics to YacCartesianDynamics - ([458f91e](https://github.com/yoctoyotta1024/CLEO/commit/458f91eca7fd69b852546b2aad7fe54817db5dd6)) - clara.bayley
- Renamed yac field ids appropriately and cleaned up unnecessary debugging comments - ([17db1ca](https://github.com/yoctoyotta1024/CLEO/commit/17db1ca9b7523416c8228eecb31674000a5ae4bc)) - dlaparna7
#### Performance Improvements
- remove redundant arguments - ([c86748e](https://github.com/yoctoyotta1024/CLEO/commit/c86748ebe110e3332a331e783e4463e65394c586)) - clara.bayley
#### Refactoring
- move FindYAC.cmake into configuration libs - ([4907fcf](https://github.com/yoctoyotta1024/CLEO/commit/4907fcf72e065ba31d14edc343c1822cd8fcc9d2)) - clara.bayley
- move mass to mixing ratio calculation into thermodynamic equations - ([cc065b1](https://github.com/yoctoyotta1024/CLEO/commit/cc065b1922e6456d0a88de6100894b19ad23207c)) - clara.bayley
- clearer calculation of deltas in send_dynamics - ([0600fcc](https://github.com/yoctoyotta1024/CLEO/commit/0600fcc37688e745329ebfa4968913a63a4c22f0)) - clara.bayley
- send back tendencies for cloud and rain seperately - ([ea9e412](https://github.com/yoctoyotta1024/CLEO/commit/ea9e41226ecdf39d2d62f24584576da9a545d112)) - clara.bayley
- send temp and qvap deltas not whole fields - ([7819c56](https://github.com/yoctoyotta1024/CLEO/commit/7819c560536fe7e2dd45817c8bc059cbd0639060)) - clara.bayley
- tidy up send/receiving - ([0b63418](https://github.com/yoctoyotta1024/CLEO/commit/0b634185bc41b73718a9d08841c0f1a12f50e3f0)) - clara.bayley
- do not send cloud liquid water from ICON to Cleo - ([a1104ce](https://github.com/yoctoyotta1024/CLEO/commit/a1104cefd9581a5b56f0566231712ada284ef019)) - clara.bayley
- cleanup receive functions - ([d70d49a](https://github.com/yoctoyotta1024/CLEO/commit/d70d49a99b2f951b6921b8141a3599c59b7ab70b)) - clara.bayley
- use CF naming conventions for variable names - ([02dde4b](https://github.com/yoctoyotta1024/CLEO/commit/02dde4b407a873a495748540168f65c54d52dc43)) - clara.bayley
- add action checks on edge field receives like those for cells - ([ab62f2f](https://github.com/yoctoyotta1024/CLEO/commit/ab62f2f20eb43fbcf0d2968310f96a882c298faf)) - clara.bayley
- de-acivate the two-way coupling - ([5dfe8df](https://github.com/yoctoyotta1024/CLEO/commit/5dfe8df304dcacb80306b5392282ff43a5a80377)) - clara.bayley
- move field and grid and coupling parameters into yac settings - ([6debfc0](https://github.com/yoctoyotta1024/CLEO/commit/6debfc0958f4c61e50c727b593477ee61014d361)) - clara.bayley
- change yac interpolation method and cleo bubble resolution - ([616b81b](https://github.com/yoctoyotta1024/CLEO/commit/616b81b0f1cb1747643d617bcc3756e9fa768270)) - clara.bayley
- move yac interpolation stack settings into config file - ([4d530f2](https://github.com/yoctoyotta1024/CLEO/commit/4d530f28d9c0e864bfab299a1215175daec0e6b3)) - clara.bayley
- set Cleo bubble domain to match ICON bubble - ([a20c899](https://github.com/yoctoyotta1024/CLEO/commit/a20c899237abd69835dcdd21d2a1d1235c9a32d2)) - clara.bayley
- Increased the penalization for decomposition in vertical dimension - ([ca4578e](https://github.com/yoctoyotta1024/CLEO/commit/ca4578ed7e95bed1bfc0b191b71b340c495f0074)) - dlaparna7
- Improved the yac interpolation stack call - ([e21a970](https://github.com/yoctoyotta1024/CLEO/commit/e21a9705e97cee23f0a150f0a1a1cc0410b96c26)) - dlaparna7
- make coupled dyanmics compatible with new coupling comms concept - ([44fdc88](https://github.com/yoctoyotta1024/CLEO/commit/44fdc88eb081d485ddba8b10eccbf8e4d744dd0a)) - clara.bayley
- send_dyanmics function in CouplingComms takes gbxs and superdroplets - ([d2b7de5](https://github.com/yoctoyotta1024/CLEO/commit/d2b7de5e844eefef26c6f0fbb8b3f1aa797bae36)) - clara.bayley

- - -

## [v0.70.0](https://github.com/yoctoyotta1024/CLEO/compare/2b138ab2eab7e4df4080b7db7c78124bb357cc18..v0.70.0) - 2026-10-29
#### Bug Fixes
- comparison of integer expressions of different signedness: ‘int’ and ‘long unsigned int’ - ([6d12e8b](https://github.com/yoctoyotta1024/CLEO/commit/6d12e8b55a053f67354f125d449efe677217f736)) - clara.bayley
- unused variable ‘field_size’ and ‘collection_data’ - ([60e1bb5](https://github.com/yoctoyotta1024/CLEO/commit/60e1bb5f7e52b0dd37eb0a0b9adeaff68c1a43b7)) - clara.bayley
#### Continuous Integration
- better diffs comparison script on parallel execution test - ([ed8ec74](https://github.com/yoctoyotta1024/CLEO/commit/ed8ec748e03f4c9834d883c995935cd1f888eaf2)) - clara.bayley
- allow oversubscripbed cores - ([6a5c0ad](https://github.com/yoctoyotta1024/CLEO/commit/6a5c0ad5ee4a7aece88ecc661cbd5fe7dbdb268b)) - clara.bayley
#### Features
- Further development of two-way coupling - ([1a4dbb7](https://github.com/yoctoyotta1024/CLEO/commit/1a4dbb7cb6ca886a9f0059684638c79659bd91f4)) - dlaparna7
- Initial draft of two way coupling. - ([412d7a7](https://github.com/yoctoyotta1024/CLEO/commit/412d7a7267ad3a1b2e9b2cb9089d014f0c456e22)) - dlaparna7
#### Refactoring
- reduce coupling and obs timestep - ([46c7af5](https://github.com/yoctoyotta1024/CLEO/commit/46c7af55e36108fb32b37752272e940952acccc6)) - clara.bayley
- add more observers to bubble test case - ([2b138ab](https://github.com/yoctoyotta1024/CLEO/commit/2b138ab2eab7e4df4080b7db7c78124bb357cc18)) - clara.bayley

- - -

## [v0.69.3](https://github.com/yoctoyotta1024/CLEO/compare/09f9f976478e7f7246e0e515c60fb83fcb397c59..v0.69.3) - 2026-10-28
#### Bug Fixes
- restore set_null_cartesian_maps kernel label - ([8b2ad45](https://github.com/yoctoyotta1024/CLEO/commit/8b2ad45dc798f6f1d4adbcaf86d62e209ee3a899)) - Harshada Balasubramanian
- optimisations to fix CLEO performance - ([980ef8e](https://github.com/yoctoyotta1024/CLEO/commit/980ef8e66af583ee81e1bab67a96e9a0da7e4473)) - Harshada Balasubramanian
#### Refactoring
- find YAC via its pkg-config files - ([09f9f97](https://github.com/yoctoyotta1024/CLEO/commit/09f9f976478e7f7246e0e515c60fb83fcb397c59)) - Benjamin Rodenberg

- - -

## [v0.69.2](https://github.com/yoctoyotta1024/CLEO/compare/4103a7618729425bf5152360ad7f0cb9968e8e43..v0.69.2) - 2026-09-29
#### Bug Fixes
- link libyac_pak when present - ([9fd34d5](https://github.com/yoctoyotta1024/CLEO/commit/9fd34d58a08d7253f7f77a1a1564923d40e80f56)) - Benjamin Rodenberg
- find YAC and YAXT without deprecated artifacts - ([e683f52](https://github.com/yoctoyotta1024/CLEO/commit/e683f521927b5f6f9b7953523bd45aab3ad2e271)) - Moritz Hanke
#### Refactoring
- change to cleo time-stepping so last time-step doesn't occur - ([4103a76](https://github.com/yoctoyotta1024/CLEO/commit/4103a7618729425bf5152360ad7f0cb9968e8e43)) - clara.bayley

- - -

## [v0.69.1](https://github.com/yoctoyotta1024/CLEO/compare/c2b88382472f3c0cdb3921a36bea63235f5fe910..v0.69.1) - 2026-08-25
#### Bug Fixes
- require yac only after yac_root is set - ([b1b8a7c](https://github.com/yoctoyotta1024/CLEO/commit/b1b8a7cc5c7cdcce44386ee94d13fdf85014dabe)) - clara.bayley
#### Miscellaneous Chores
- update yac version - ([c2b8838](https://github.com/yoctoyotta1024/CLEO/commit/c2b88382472f3c0cdb3921a36bea63235f5fe910)) - clara.bayley

- - -

## [v0.69.0](https://github.com/yoctoyotta1024/CLEO/compare/0b64f49814ecd4eb08f9c73efee9fd9ae359622d..v0.69.0) - 2026-08-20
#### Bug Fixes
- bad const - ([fd55e84](https://github.com/yoctoyotta1024/CLEO/commit/fd55e84095692c8288f90fac6736a6b3702587c1)) - clara.bayley
- missing arguments - ([b7226ad](https://github.com/yoctoyotta1024/CLEO/commit/b7226adad1023207f15a9d1d840e42be6ad769dd)) - clara.bayley
- missing type declarations - ([26974ef](https://github.com/yoctoyotta1024/CLEO/commit/26974efe39676e12b0120b7861cad2395a83ebb5)) - clara.bayley
#### Features
- number of superdroplets is allowed to change during microphysics - ([6d2a825](https://github.com/yoctoyotta1024/CLEO/commit/6d2a825e631d14267abe117df21b6d5d7817aa6b)) - clara.bayley
#### Miscellaneous Chores
- better note in configs - ([cbb3f76](https://github.com/yoctoyotta1024/CLEO/commit/cbb3f764314743ab38a4f25f25fe8ce5a5bc070e)) - clara.bayley
- replace is_null boolean with number of oob supers - ([2594a4f](https://github.com/yoctoyotta1024/CLEO/commit/2594a4f4d45d01a207949a044ef6e9ba295ef2f4)) - clara.bayley
- is_null boolean to explicit words - ([6f8ff5c](https://github.com/yoctoyotta1024/CLEO/commit/6f8ff5cdbd5c996f7c03f53f0efb5b9782b3e0ab)) - clara.bayley
- better comment - ([d27154f](https://github.com/yoctoyotta1024/CLEO/commit/d27154f32387ad4055d8c72c73814b862d37f769)) - clara.bayley
- correct name of file - ([4b2b420](https://github.com/yoctoyotta1024/CLEO/commit/4b2b42029e2cb0eb58c7e6a7b49ba53fd6b2a1f5)) - clara.bayley
- better comments - ([8bb53af](https://github.com/yoctoyotta1024/CLEO/commit/8bb53af4452792880162d3fa56732294ae8744aa)) - clara.bayley
- remove duplicated parameter - ([d794d34](https://github.com/yoctoyotta1024/CLEO/commit/d794d34395ee65aa5df8a718c42aaec4f8d60488)) - clara.bayley
#### Refactoring
- **(as2017)** add boolean for gen_config - ([287436a](https://github.com/yoctoyotta1024/CLEO/commit/287436ae36bc8ee67508fec4a3c780523e1b8431)) - clara.bayley
- **(as2017)** remove hardcoded-values from as2017 inputfiles - ([ea0d198](https://github.com/yoctoyotta1024/CLEO/commit/ea0d19853ce7c4e49a24df18a687f1163699291d)) - clara.bayley
- **(breakup)** remove hardcoded values from inputfiles - ([cea0167](https://github.com/yoctoyotta1024/CLEO/commit/cea0167969b6c7bffe69da8667c8148298820900)) - clara.bayley
- **(breakup)** add booleans for gen_config, gen_gbxs and gen_supers - ([f0a646d](https://github.com/yoctoyotta1024/CLEO/commit/f0a646d1ddb27883f3a569e2b40c7f871d59fcab)) - clara.bayley
- **(constthermo2d)** remove hardcoded values from inputfiles - ([ea58b55](https://github.com/yoctoyotta1024/CLEO/commit/ea58b55b90079e12d5c5f22095cc4ae59bbc35bb)) - clara.bayley
- **(constthermo2d)** add booleans for gen_config, gen_gbxs, gen_supers and gen_thermo - ([d191ecf](https://github.com/yoctoyotta1024/CLEO/commit/d191ecf7a8182a7aa72ab5db4e42ea615da11795)) - clara.bayley
- **(cuspbifurc)** remove hardcoded values from inputfiles - ([6871e09](https://github.com/yoctoyotta1024/CLEO/commit/6871e091781d962e6d8603b8af14fbf2b8d6f282)) - clara.bayley
- **(cuspbifurc)** add booleans for gen_config, gen_gbxs and gen_supers - ([cfc222b](https://github.com/yoctoyotta1024/CLEO/commit/cfc222bb710921ac357c36eceed144f7ead6425f)) - clara.bayley
- **(divfree2d)** remove hardcoded values from inputfiles - ([d20ba9b](https://github.com/yoctoyotta1024/CLEO/commit/d20ba9b121e1a5497be74654e6ff0a4505409f17)) - clara.bayley
- **(divfree2d)** add booleans for gen_config, gen_gbxs, gen_supers and gen_thermo - ([0a10b89](https://github.com/yoctoyotta1024/CLEO/commit/0a10b89f8402fe75a87208ae1be5cb834ac13ded)) - clara.bayley
- **(eurec4a1d)** remove hardcoded values from inputfiles - ([55f270d](https://github.com/yoctoyotta1024/CLEO/commit/55f270dca04e6cf7b59035cd0905696fa3e38e02)) - clara.bayley
- **(eurec4a1d)** add booleans for gen_config, gen_gbxs, gen_supers and gen_thermo - ([e918feb](https://github.com/yoctoyotta1024/CLEO/commit/e918febd1092234a4d63df8aaaf660db4a65c658)) - clara.bayley
- **(fromfile)** remove hardcoded values from inputfiles - ([7ed076b](https://github.com/yoctoyotta1024/CLEO/commit/7ed076bc769472c3ee46c4ef56f6c1dd4730de85)) - clara.bayley
- **(fromfile)** add booleans for gen_config, gen_gbxs, gen_supers and gen_thermo - ([474ab65](https://github.com/yoctoyotta1024/CLEO/commit/474ab652fe849cb316f2792898587dc06c7d7b20)) - clara.bayley
- **(fromfile_irreg)** remove hardcoded values from inputfiles - ([355ec4f](https://github.com/yoctoyotta1024/CLEO/commit/355ec4f8c47d61c158f99ebb95dc2a5076894e76)) - clara.bayley
- **(fromfile_irreg)** add booleans for gen_config, gen_gbxs, gen_supers and gen_thermo - ([bb8db8b](https://github.com/yoctoyotta1024/CLEO/commit/bb8db8b986a0e52d7ade8c9cf0645eb7fee0e6c2)) - clara.bayley
- **(kokkostools)** delete kokkostools example and associated bash scripts - ([0b64f49](https://github.com/yoctoyotta1024/CLEO/commit/0b64f49814ecd4eb08f9c73efee9fd9ae359622d)) - clara.bayley
- **(python_bindings)** remove hardcoded values from inputfiles - ([9322765](https://github.com/yoctoyotta1024/CLEO/commit/932276532a9f58e55957ef33539238f3778f3bf3)) - clara.bayley
- **(python_bindings)** add booleans for gen_config, gen_gbxs and gen_supers - ([d807073](https://github.com/yoctoyotta1024/CLEO/commit/d8070731650f74f6b0dd5f30dd22d0586580a1aa)) - clara.bayley
- **(rainshaft1d)** remove hardcoded values from inputfiles - ([18980ce](https://github.com/yoctoyotta1024/CLEO/commit/18980ce2882dad9e87dd72ce381ca16d04e98771)) - clara.bayley
- **(rainshaft1d)** add booleans for gen_config, gen_gbxs, gen_supers and gen_thermo - ([f18a74a](https://github.com/yoctoyotta1024/CLEO/commit/f18a74aaa7f3edbb8ee10824c610425f685c525f)) - clara.bayley
- **(shima2009)** remove hardcoded values from inputfiles - ([e3157f1](https://github.com/yoctoyotta1024/CLEO/commit/e3157f193d97e933dbf350741e081a66c41bee64)) - clara.bayley
- **(shima2009)** add booleans for gen_config, gen_gbxs and gen_supers - ([36af451](https://github.com/yoctoyotta1024/CLEO/commit/36af451191ada6861826ca941662312aad07c292)) - clara.bayley
- sort superdroplets after null SD is detected and return modified supers - ([112ac04](https://github.com/yoctoyotta1024/CLEO/commit/112ac0497e5123a89cbbd2f71cb008cc5a5050be)) - clara.bayley
- move superdroplet is_null chekc into superdrop struct - ([2c9c1e5](https://github.com/yoctoyotta1024/CLEO/commit/2c9c1e583e7ef5a549dd7b0614314d438dc270ad)) - clara.bayley
- set sgbxindex to oob if xi=0 - ([fbf4b51](https://github.com/yoctoyotta1024/CLEO/commit/fbf4b516814d438229e51494e36174a45026b2e8)) - clara.bayley
- abort on is_any_null at end of collisions - ([fc6aaff](https://github.com/yoctoyotta1024/CLEO/commit/fc6aaffe79b8c962954676b1324a45c1dd1fc728)) - clara.bayley
- calculate reduction over any null superdroplets during collisions - ([d64e7f1](https://github.com/yoctoyotta1024/CLEO/commit/d64e7f1b973a24b8441330ddd41907d5933e4f28)) - clara.bayley
- breakup returns is_null boolean - ([0b2919e](https://github.com/yoctoyotta1024/CLEO/commit/0b2919e74cb51e998e544a308fcc30cd7c37546a)) - clara.bayley
- replace abort in coalescence with true for null superdroplet case - ([46b9ab0](https://github.com/yoctoyotta1024/CLEO/commit/46b9ab0690375eb0c5ff25cd61eefa2a28acae5e)) - clara.bayley
- return supers of a gridbox from microphysical process - ([1347bb3](https://github.com/yoctoyotta1024/CLEO/commit/1347bb3f9061bd3739fc9bee58a2fb2dacad5b15)) - clara.bayley

- - -

## [v0.68.2](https://github.com/yoctoyotta1024/CLEO/compare/cee64060907c45b6a91f09e3aac9d1557b47fc9b..v0.68.2) - 2026-08-17
#### Bug Fixes
- use zcoord not xcoord for rhotilda - ([1ad307a](https://github.com/yoctoyotta1024/CLEO/commit/1ad307a27eb55db1ffa1fb0c1c6880877bbe5a36)) - clara.bayley
#### Continuous Integration
- only run publishing and version control on yoctoyotta1024/CLEO repo - ([4e187a5](https://github.com/yoctoyotta1024/CLEO/commit/4e187a50bea8fa0f2e4daf99d80ae0d5bc3272d9)) - clara.bayley
#### Documentation
- fixes to html building and add breakup doc - ([526e10b](https://github.com/yoctoyotta1024/CLEO/commit/526e10b2e230f9a68bde4ef437fd17e9d8c17a8b)) - clara.bayley
- correct docstrings for doxygen - ([562acdb](https://github.com/yoctoyotta1024/CLEO/commit/562acdb44754fe3080fb8b8ca76c608446212527)) - clara.bayley
- update gcc in note - ([d5b6a16](https://github.com/yoctoyotta1024/CLEO/commit/d5b6a16ded7f9128489bac0c34a5375c59982ed7)) - clara.bayley
- correct cocogitto link - ([6dcc425](https://github.com/yoctoyotta1024/CLEO/commit/6dcc425e4e1e7b36a12726118639a869a42ce427)) - clara.bayley
#### Miscellaneous Chores
- format all CLEO libraries except coupldyn_yac (and bubble example) - ([36019e2](https://github.com/yoctoyotta1024/CLEO/commit/36019e260cd7c76813fadd2fd13643b5526046f5)) - clara.bayley
- format examples except bubble - ([16af919](https://github.com/yoctoyotta1024/CLEO/commit/16af919befc452cc25effdd8583176b50b88bd97)) - clara.bayley
- formatting hpp in libs - ([2a83315](https://github.com/yoctoyotta1024/CLEO/commit/2a8331535d87246ebcb4c251b6b482e41b41cfc1)) - clara.bayley
- formatting roughpaper - ([cee6406](https://github.com/yoctoyotta1024/CLEO/commit/cee64060907c45b6a91f09e3aac9d1557b47fc9b)) - clara.bayley

- - -

## [v0.68.1](https://github.com/yoctoyotta1024/CLEO/compare/ff7765503372606b892dbb28ff02af2aae3c6805..v0.68.1) - 2026-07-31
#### Bug Fixes
- missing stdexcept lib - ([495d0ee](https://github.com/yoctoyotta1024/CLEO/commit/495d0ee41b492d4ab36c50376f31aff48b1a1f98)) - clara.bayley
- creation of b4 array must come before call to get_local_bounding_gridbox_index - ([0db63b3](https://github.com/yoctoyotta1024/CLEO/commit/0db63b32b17293a09513d484dc76e3845b9eada2)) - clara.bayley
- for adia0d - ([10ed505](https://github.com/yoctoyotta1024/CLEO/commit/10ed505a97e2ac3dde8fef26764d604e8e0c552b)) - Harshada Balasubramanian
- Kokkos Abort and runtime Error - ([2972088](https://github.com/yoctoyotta1024/CLEO/commit/2972088ad4e6d4494c89bf2156c11960073ffe69)) - Harshada Balasubramanian
- typos for debug mode - ([e981a97](https://github.com/yoctoyotta1024/CLEO/commit/e981a97b0bb5ffc53b3e5f59f2580cf3f8954540)) - Harshada Balasubramanian
- introduce -DCMAKE_BUILD_TYPE= - ([c6df85d](https://github.com/yoctoyotta1024/CLEO/commit/c6df85d9e29f5be5ad7d89fc464f46ed78d9e717)) - Harshada Balasubramanian
#### Miscellaneous Chores
- formatting and remove unused cassert lib - ([b0cd77b](https://github.com/yoctoyotta1024/CLEO/commit/b0cd77bcfcae52ce400ab2c995db932a3745bdaa)) - clara.bayley
- extend logic for gridbox - ([6172e99](https://github.com/yoctoyotta1024/CLEO/commit/6172e99187597f9ddd351efed574e862115164b0)) - Harshada Balasubramanian
-  wrap sdinit check inside NDEBUG macro - ([ff77655](https://github.com/yoctoyotta1024/CLEO/commit/ff7765503372606b892dbb28ff02af2aae3c6805)) - Harshada Balasubramanian
#### Refactoring
- rename BUILD_TYPE to CLEO_CMAKE_BUILD_TYPE - ([f99e09b](https://github.com/yoctoyotta1024/CLEO/commit/f99e09b54ffb6cefdddf768fb719dc792ae5c086)) - clara.bayley
- use std runtime error instead of kokkos abort in cvode solver - ([0c899f7](https://github.com/yoctoyotta1024/CLEO/commit/0c899f7bce0e989ccfbcaafdca17c2feec2aac9d)) - clara.bayley
- use DEBUG flag for more print statements - ([0203003](https://github.com/yoctoyotta1024/CLEO/commit/02030033e7be47b9240fbbc8c8493856c970c1dc)) - clara.bayley
- pass Debug to CMAKE build as flag if CLEO_ENABLEDEBUG is true - ([b23a5ff](https://github.com/yoctoyotta1024/CLEO/commit/b23a5ffbb45773e88cb7cfd9bc7515d7d128f0b8)) - clara.bayley

- - -

## [v0.68.0](https://github.com/yoctoyotta1024/CLEO/compare/1901abf456a060b443332db225f7ee03b8718b88..v0.68.0) - 2026-07-30
#### Bug Fixes
- errors in rebase conflicts corrected - ([cf9a67d](https://github.com/yoctoyotta1024/CLEO/commit/cf9a67d84f2211d9076d247fba9cb1874a41a4fd)) - clara.bayley
#### Features
- collisions struct can take a fixed seed for the random number generator pool - ([5d005a2](https://github.com/yoctoyotta1024/CLEO/commit/5d005a21d8fbb530a985720c5a78ed74527b3e5c)) - clara.bayley
- configuration allows option fixed seed for collisions - ([de0cb18](https://github.com/yoctoyotta1024/CLEO/commit/de0cb18d1a5d6d9e1d51d5b06a9e6f2cc14df9cf)) - clara.bayley
#### Miscellaneous Chores
- comment out seed in roughpaper - ([7b4c2bd](https://github.com/yoctoyotta1024/CLEO/commit/7b4c2bd7e2a80efe5dd848ef232f1d2cdb19a85b)) - clara.bayley
- formatting - ([ad633ea](https://github.com/yoctoyotta1024/CLEO/commit/ad633ea75c0f58d3be757508b6a6a3ab2d3e0af4)) - clara.bayley
- formatting - ([1901abf](https://github.com/yoctoyotta1024/CLEO/commit/1901abf456a060b443332db225f7ee03b8718b88)) - clara.bayley
#### Refactoring
- add clearer note on seed in configs - ([0406ed3](https://github.com/yoctoyotta1024/CLEO/commit/0406ed33f957f14dfb905d70517a086cdd852331)) - clara.bayley
- show example with fixed seed in roughpaper - ([5c9627e](https://github.com/yoctoyotta1024/CLEO/commit/5c9627ec5fbe3d952f4a4a4ede787d577373bc8b)) - clara.bayley
- use fixed seed for golovin kernel in shima2009 example - ([f11160a](https://github.com/yoctoyotta1024/CLEO/commit/f11160a2d8884576576e7286c736f849f4846692)) - clara.bayley

- - -

## [v0.67.0](https://github.com/yoctoyotta1024/CLEO/compare/2d5ee9e9a36bce65fb7d1244437cc4af300a25aa..v0.67.0) - 2026-07-29
#### Bug Fixes
- remove stray creation of terminalv from RogersGKTerminalVelocity - ([b409aef](https://github.com/yoctoyotta1024/CLEO/commit/b409aefe56d52f8c72fb1a705601c70c6b412735)) - clara.bayley
#### Continuous Integration
- compile two more breakup example executables - ([7f0dc05](https://github.com/yoctoyotta1024/CLEO/commit/7f0dc0543175d5089bba0ca599b6d839d2e9a98e)) - clara.bayley
#### Features
- new breakup examples for other flag options - ([e76556c](https://github.com/yoctoyotta1024/CLEO/commit/e76556c33a539e33fb31064fc28e1f62f0e7bfb3)) - clara.bayley
#### Miscellaneous Chores
- **(version)** v0.66.1 - ([2d5ee9e](https://github.com/yoctoyotta1024/CLEO/commit/2d5ee9e9a36bce65fb7d1244437cc4af300a25aa)) - yoctoyotta1024
- add note on use of phi_out - ([bd4d4f2](https://github.com/yoctoyotta1024/CLEO/commit/bd4d4f2ade65a125c8473cacf9c5a1ba489bf561)) - clara.bayley
- formatting for robustness - ([0a41043](https://github.com/yoctoyotta1024/CLEO/commit/0a41043a984d4c97461f764a441287424be348a2)) - clara.bayley
#### Refactoring
- change colours - ([5f52cfd](https://github.com/yoctoyotta1024/CLEO/commit/5f52cfdb0bfeeac8b1a4f54a865493e3a9f8aed7)) - clara.bayley
- make examples compatible with changes to TSCoalBuReFlag - ([3ee27bf](https://github.com/yoctoyotta1024/CLEO/commit/3ee27bfd196795c6221d5ed02ad4742bbcaedfc4)) - clara.bayley
- make examples compatible with changes to SUCoalBuReFlag - ([764c9e9](https://github.com/yoctoyotta1024/CLEO/commit/764c9e9a12a12da0acde66d9d8de1c5ef01e02d8)) - clara.bayley
- make examples compatible with changes to LowListCoalProb and LowListBuProb - ([bb52c12](https://github.com/yoctoyotta1024/CLEO/commit/bb52c121620c9c500489aed152fdefef060de7a6)) - clara.bayley
- make examples compatible with changes for CollisionKineticEnergyNFrags - ([0918b01](https://github.com/yoctoyotta1024/CLEO/commit/0918b01dad1a8b42911f6ae968c0ee425600cdcc)) - clara.bayley
- remove deleted files from cmake - ([ba90725](https://github.com/yoctoyotta1024/CLEO/commit/ba90725a6b5fc87adbafeab2fb08787c52825515)) - clara.bayley
- remove contrained RogersGKTerminalVelocity from TSCoalBuReFlag - ([9f1563b](https://github.com/yoctoyotta1024/CLEO/commit/9f1563bfdec4beb162a938e014412326873d3e4f)) - clara.bayley
- remove contrained RogersGKTerminalVelocity from SUCoalBuReFlag - ([efa2a4d](https://github.com/yoctoyotta1024/CLEO/commit/efa2a4d67146759582e378dfd9c97e23f0b6e427)) - clara.bayley
- remove contrained RogersGKTerminalVelocity from LowListCoalProb - ([b016ca3](https://github.com/yoctoyotta1024/CLEO/commit/b016ca3ceb13878c5cffabfed2bb28a5a4c4604c)) - clara.bayley
- remove contrained RogersGKTerminalVelocity from CollisionKineticEnergyNFrags - ([f5d5ed4](https://github.com/yoctoyotta1024/CLEO/commit/f5d5ed4ea96fd1e24657290b9663b3a6e5056e5e)) - clara.bayley
- add comment on examples with E_coal = 1.0 - ([d7bfe30](https://github.com/yoctoyotta1024/CLEO/commit/d7bfe301eb6cc80eb276a29b53675a45e0d834ab)) - clara.bayley
- add note clarifying coaleff in example of LongHydroProb box model - ([476e745](https://github.com/yoctoyotta1024/CLEO/commit/476e745d6d8d40ddf49a628d5b8fe8e6c42d034c)) - clara.bayley
- show possible collision configurations more clearly - ([9d86190](https://github.com/yoctoyotta1024/CLEO/commit/9d86190a8905aeab44bdaa007cd969604e69577f)) - clara.bayley

- - -

## [v0.66.1](https://github.com/yoctoyotta1024/CLEO/compare/1a493246e3c9edf6c1e6ee64603803a4de56b388..v0.66.1) - 2026-07-29
#### Bug Fixes
- remove redundant initialisation of supers - ([65bbf47](https://github.com/yoctoyotta1024/CLEO/commit/65bbf473d38acb8d34a85b9b426f4ac8c0aab0c3)) - Harshada Balasubramanian
- YAC issues with netcdf dependencies - ([ee938c5](https://github.com/yoctoyotta1024/CLEO/commit/ee938c570f1289a28631d4332b8eb416d82315cc)) - Harshada Balasubramanian
- resolve yaml-cpp cmake version compatibility - ([1a49324](https://github.com/yoctoyotta1024/CLEO/commit/1a493246e3c9edf6c1e6ee64603803a4de56b388)) - Harshada Balasubramanian
#### Build system
- **(deps)** upgrade yaml-cpp to  0.9.0 - ([62a1e16](https://github.com/yoctoyotta1024/CLEO/commit/62a1e162e91e5ff4437f02799ee7afd90548e8bf)) - Harshada Balasubramanian
#### Documentation
- update documentation for netcdf dependency - ([d8bd50d](https://github.com/yoctoyotta1024/CLEO/commit/d8bd50d793b89ffdf41d784a953a4b8e77c1d8a4)) - Harshada Balasubramanian
#### Miscellaneous Chores
- extend logic for gridbox - ([e12080a](https://github.com/yoctoyotta1024/CLEO/commit/e12080a8f454259d638d983d52951c6e75a5d8df)) - Harshada Balasubramanian
-  wrap sdinit check inside NDEBUG macro - ([2cf9149](https://github.com/yoctoyotta1024/CLEO/commit/2cf9149cbad65fdb0d9fce78c0135dbaf3840072)) - Harshada Balasubramanian
- use yaml-cpp CMakeLists from main - ([e689c00](https://github.com/yoctoyotta1024/CLEO/commit/e689c00523e6a1c24616d9dc6cf41c76a8cfd014)) - Harshada Balasubramanian

- - -

## [v0.66.0](https://github.com/yoctoyotta1024/CLEO/compare/4be7e09846e5be8fa3b5bbba70c4c9f3b09c0715..v0.66.0) - 2026-07-29
#### Bug Fixes
- replace rescaling phi with drawing independent random number for coalbure algorithm - ([f5b04fb](https://github.com/yoctoyotta1024/CLEO/commit/f5b04fba45d19fadd5d4c08523c725a680807380)) - clara.bayley
#### Documentation
- mention testik 2009 as well as testik et al. 2011 - ([c341d0b](https://github.com/yoctoyotta1024/CLEO/commit/c341d0b57f139600848b74832a7214f8a2457137)) - clara.bayley
#### Features
- option to use only straub2010 for coalescence or breakup - ([76cb1df](https://github.com/yoctoyotta1024/CLEO/commit/76cb1dfa5df9d6a0bd76d3762c5e18af14ee908d)) - clara.bayley
- option for constant coaleff coalescence or breakup - ([f60b8b0](https://github.com/yoctoyotta1024/CLEO/commit/f60b8b0ddac53a9e5ff5ba0b4c861f339da337db)) - clara.bayley
- new optional configuration to set coaleff - ([4be7e09](https://github.com/yoctoyotta1024/CLEO/commit/4be7e09846e5be8fa3b5bbba70c4c9f3b09c0715)) - clara.bayley
#### Miscellaneous Chores
- formatting - ([439ad5a](https://github.com/yoctoyotta1024/CLEO/commit/439ad5afa2b557e15f6ffb154678d4f9054b4e00)) - clara.bayley
- formatting - ([f2b45d4](https://github.com/yoctoyotta1024/CLEO/commit/f2b45d4e41b1d5d8de2fd4fa6c9ca4e502aa4fe8)) - clara.bayley
- formatting - ([9ce1a91](https://github.com/yoctoyotta1024/CLEO/commit/9ce1a91c0c4c1a4b19a9ae6cf181df00a71844b2)) - clara.bayley
- formatting - ([f65fceb](https://github.com/yoctoyotta1024/CLEO/commit/f65fceb72475ae2b9b0453382b51273ea09f88ae)) - clara.bayley
#### Refactoring
- add Testik 2009 reference in comments - ([d37edf3](https://github.com/yoctoyotta1024/CLEO/commit/d37edf3defc8d1997226bc1bae59b0eec3d328c7)) - clara.bayley
- demonstrate use of new coalbure flags in roughpaper - ([8dedc7b](https://github.com/yoctoyotta1024/CLEO/commit/8dedc7bfd98388c2b5844508124f98c7c5cbfa6f)) - clara.bayley
- move straub collision eff calc into seperate file - ([9e29cee](https://github.com/yoctoyotta1024/CLEO/commit/9e29cee62782e7ce528971d074e38a0927dbd158)) - clara.bayley
- demonstrate const coaleff usage in roughpaper main - ([3cd9bb7](https://github.com/yoctoyotta1024/CLEO/commit/3cd9bb71da858fa46a5b2d417575d185d6609031)) - clara.bayley

- - -

## [v0.65.2](https://github.com/yoctoyotta1024/CLEO/compare/b3688572967ff34c044588c0066c97ddc2ff1f3a..v0.65.2) - 2026-07-29
#### Bug Fixes
- download yac and yaxt from owncloud servers - ([9033bf1](https://github.com/yoctoyotta1024/CLEO/commit/9033bf18c2a5c7424ce58228c9e6e0ae2614f09e)) - clara.bayley
- update yac and yaxt versions - ([2ff3d03](https://github.com/yoctoyotta1024/CLEO/commit/2ff3d038e8045221925b49d79c25dcfc475b3721)) - clara.bayley
#### Continuous Integration
- update setup python - ([eaad482](https://github.com/yoctoyotta1024/CLEO/commit/eaad48290e3cca6f92cf775b9d4b32d2de04d0a7)) - clara.bayley
- update artifacts - ([560e885](https://github.com/yoctoyotta1024/CLEO/commit/560e8856595b45260f01ff498cb3c1143a8875b7)) - clara.bayley
- update miniconda setup - ([55cd573](https://github.com/yoctoyotta1024/CLEO/commit/55cd573d3fc49eadacd01e5da05c62cae8a86145)) - clara.bayley
- update action-gh-release - ([83693f4](https://github.com/yoctoyotta1024/CLEO/commit/83693f44c6f2eef984d5b162ced2aabae6119e1c)) - clara.bayley
- fix missing python in mamba environment setup - ([03ce75f](https://github.com/yoctoyotta1024/CLEO/commit/03ce75f2214b48c53317dac0ce60efa59810915b)) - clara.bayley
- update checkout - ([f91250a](https://github.com/yoctoyotta1024/CLEO/commit/f91250ad8229620021a049d349a90ada79f00f19)) - clara.bayley
#### Miscellaneous Chores
- update version of yaml-cpp - ([4e3c4a4](https://github.com/yoctoyotta1024/CLEO/commit/4e3c4a41f04c85dd866ab085367ff6710c1fc8bc)) - clara.bayley
#### Refactoring
- change color in plot - ([b368857](https://github.com/yoctoyotta1024/CLEO/commit/b3688572967ff34c044588c0066c97ddc2ff1f3a)) - clara.bayley

- - -

## [v0.65.1](https://github.com/yoctoyotta1024/CLEO/compare/7caad851999035354b0be0a1f6d97b94a598cf56..v0.65.1) - 2026-02-18
#### Bug Fixes
- typos in examples_levante.rst - ([ce5fee3](https://github.com/yoctoyotta1024/CLEO/commit/ce5fee315a2e81f017c5f4c145a1022463ed194f)) - Sylwester Arabas
- typos in examples_vanilla.rst - ([b6361fa](https://github.com/yoctoyotta1024/CLEO/commit/b6361fade74b9210003d333f5767d58cb61b08a1)) - Sylwester Arabas
#### Miscellaneous Chores
- update levante account - ([17f26e6](https://github.com/yoctoyotta1024/CLEO/commit/17f26e6e4c6cf4bfae8561c9d8098b1ce800d467)) - clara.bayley
#### Refactoring
- execute examples - ([0c85ec2](https://github.com/yoctoyotta1024/CLEO/commit/0c85ec2aabce21ebbad5f00e0493e8ad7a5f4712)) - clara.bayley
- update levante account on bubble scripts - ([b10c192](https://github.com/yoctoyotta1024/CLEO/commit/b10c1923bde9aac4904f6b44282431ea5596966e)) - clara.bayley
- delete unnecesary titles with dropdowns - ([7caad85](https://github.com/yoctoyotta1024/CLEO/commit/7caad851999035354b0be0a1f6d97b94a598cf56)) - clara.bayley

- - -

## [v0.65.0](https://github.com/yoctoyotta1024/CLEO/compare/12ada9a667b02f89a540a4cd0c3559a66fd8ed90..v0.65.0) - 2026-01-23
#### Bug Fixes
- missing pip requirement - ([a66f056](https://github.com/yoctoyotta1024/CLEO/commit/a66f05632ddda74ffa32464de19ae7da30f8a90f)) - clara.bayley
- prevent bad directories at root of installations - ([2b850f0](https://github.com/yoctoyotta1024/CLEO/commit/2b850f0ada99b02bc78c2f01fcf3a98750e28f7f)) - clara.bayley
- missing yac python dependency - ([0a719f8](https://github.com/yoctoyotta1024/CLEO/commit/0a719f8b89df3c0bba07380a773aaacda9827dd6)) - clara.bayley
#### Continuous Integration
- missing uv sync to build docs - ([06c925a](https://github.com/yoctoyotta1024/CLEO/commit/06c925a6d23620b7d65f793844292c5763cec0cf)) - clara.bayley
- add fyamllib path for cmake - ([70c7191](https://github.com/yoctoyotta1024/CLEO/commit/70c7191c778580fe70cfae89298150120f3f52db)) - clara.bayley
#### Documentation
- reformat toctree captions - ([03a353c](https://github.com/yoctoyotta1024/CLEO/commit/03a353c049fa47090f263cfa4ffb6661b3c815f2)) - clara.bayley
- use dropdowns for examples - ([f735e44](https://github.com/yoctoyotta1024/CLEO/commit/f735e44069c800f4ed909e610ee3f7123de9d252)) - clara.bayley
- notes on eurec4a1d and python bindings examples - ([7980799](https://github.com/yoctoyotta1024/CLEO/commit/7980799de27a6764834ff4177be8514d97df5296)) - clara.bayley
- update pre-commit hooks install - ([5ccf8c0](https://github.com/yoctoyotta1024/CLEO/commit/5ccf8c0499a0b8e01289cc263f73082aa8d3ea64)) - clara.bayley
- don't specify CLEO version on doxygen and conf - ([972fd83](https://github.com/yoctoyotta1024/CLEO/commit/972fd8368f703dd61882442509deda61bc45a87f)) - clara.bayley
- update documentation on running examples - ([5e34e50](https://github.com/yoctoyotta1024/CLEO/commit/5e34e50f91ff722ca21f0e6a1044b1be7ac809b4)) - clara.bayley
#### Features
- new helper scripts to install kokkos tools - ([b7457e8](https://github.com/yoctoyotta1024/CLEO/commit/b7457e84cf4c2612a32ddf7f3bb2fa7204b42348)) - clara.bayley
- new build, compile and run scripts for arbitrary 'vanilla' computer - ([59ef893](https://github.com/yoctoyotta1024/CLEO/commit/59ef893d573974448bfe466378347540e6bdad7c)) - clara.bayley
#### Miscellaneous Chores
- CLEO -> Cleo - ([12ada9a](https://github.com/yoctoyotta1024/CLEO/commit/12ada9a667b02f89a540a4cd0c3559a66fd8ed90)) - clara.bayley
#### Performance Improvements
- missing exit - ([07c347c](https://github.com/yoctoyotta1024/CLEO/commit/07c347c41c6358ba2e499bd406be11db5fd848c7)) - clara.bayley
- formatting - ([4da61e0](https://github.com/yoctoyotta1024/CLEO/commit/4da61e0c4f8162623fa97d88ae0eb667a7586bce)) - clara.bayley
#### Refactoring
- add print after timestepping - ([54a9566](https://github.com/yoctoyotta1024/CLEO/commit/54a95661806bcd1dae49a5daf6c46533a777c831)) - clara.bayley
- include making directory in instructions - ([808c891](https://github.com/yoctoyotta1024/CLEO/commit/808c891cbcc78d6e4e3f415d1b1ac7ee19d1edcd)) - clara.bayley
- path2kokkostools and kokkos_tools_lib are different - ([3e6ac82](https://github.com/yoctoyotta1024/CLEO/commit/3e6ac82363c106e61b19eef14f7d7ac44f7e10e2)) - clara.bayley
- assert that tools exist in kokkostools example - ([c119c6b](https://github.com/yoctoyotta1024/CLEO/commit/c119c6bba969651b3833f7cd4c9b6a950e61fcd6)) - clara.bayley
- explicitly mention path to kokkostools example - ([9b8e787](https://github.com/yoctoyotta1024/CLEO/commit/9b8e787050679a3a931777aa5f6481027ef913e4)) - clara.bayley
- rename spdtest to kokkostools - ([d9541f4](https://github.com/yoctoyotta1024/CLEO/commit/d9541f4f061b8f1b719b04b0c5ea28a5c028a1e1)) - clara.bayley
- modularise pytests from build tests - ([b3af67e](https://github.com/yoctoyotta1024/CLEO/commit/b3af67e03bdad495eb2b96f2d81c980d958cf644)) - clara.bayley
- delete scripts for work-in-progress examples in vanilla - ([2cec9bf](https://github.com/yoctoyotta1024/CLEO/commit/2cec9bfd078d554cb3b594d860328b669f782637)) - clara.bayley
- make examples scripts work - ([8e898ed](https://github.com/yoctoyotta1024/CLEO/commit/8e898ed464429db981a3262af2b2e2a50c8c1b17)) - clara.bayley
- generalise vanilla scripts - ([5ecc245](https://github.com/yoctoyotta1024/CLEO/commit/5ecc245cf31f1d799031c925c41d03752767975d)) - clara.bayley
- adapt inputfiles vanilla script - ([144506e](https://github.com/yoctoyotta1024/CLEO/commit/144506e93cb6f1c4bd81e7aea3c027c269dca9d4)) - clara.bayley
- delete sbatch commands - ([d94460e](https://github.com/yoctoyotta1024/CLEO/commit/d94460e717fdaf2be824836ab1eb206bc4674812)) - clara.bayley
- move fyamllib path into cmake flag during build - ([5651c4c](https://github.com/yoctoyotta1024/CLEO/commit/5651c4c478ab102b2578d2f7047a463a195d3adc)) - clara.bayley
- add developer credit - ([9c359fa](https://github.com/yoctoyotta1024/CLEO/commit/9c359fadcaf0e54f6206d98580f3ad0e045f50fe)) - clara.bayley

- - -

## [v0.64.0](https://github.com/yoctoyotta1024/CLEO/compare/06ac74d21ef29190297484338b28f7482a4c0c3f..v0.64.0) - 2025-12-12
#### Features
- replace constant dry air density with formula for calculing dry air density - ([897eca7](https://github.com/yoctoyotta1024/CLEO/commit/897eca77982835a4f9e1a25212501e08a5b30d0a)) - clara.bayley
#### Miscellaneous Chores
- formatting - ([2e98bc2](https://github.com/yoctoyotta1024/CLEO/commit/2e98bc2e34996b2b5faa457d04a752a5eb490076)) - clara.bayley
#### Refactoring
- remove RHO_DRY from python constants - ([06ac74d](https://github.com/yoctoyotta1024/CLEO/commit/06ac74d21ef29190297484338b28f7482a4c0c3f)) - clara.bayley

- - -

## [v0.63.0](https://github.com/yoctoyotta1024/CLEO/compare/8660fcf30a2d9fba719ee521fa8d6c8ca33b2eef..v0.63.0) - 2025-11-28
#### Features
- option for wipe clean added to cmake - ([c0cd96d](https://github.com/yoctoyotta1024/CLEO/commit/c0cd96de0a1282da6794ce51991652a3b0128fe0)) - clara.bayley
- option for dist clean added to cmake - ([1b4175c](https://github.com/yoctoyotta1024/CLEO/commit/1b4175c3b25aac90b89d5d9047578344616b6954)) - clara.bayley
#### Refactoring
- make tmp, bin and share folders during build - ([8660fcf](https://github.com/yoctoyotta1024/CLEO/commit/8660fcf30a2d9fba719ee521fa8d6c8ca33b2eef)) - clara.bayley

- - -

## [v0.62.0](https://github.com/yoctoyotta1024/CLEO/compare/36324932d6881e25171cbf2da29d117c684991dc..v0.62.0) - 2025-11-18
#### Features
- new function to get pressure into dictionary form from thermofiles - ([8b1ea83](https://github.com/yoctoyotta1024/CLEO/commit/8b1ea837b436b87f5dd7ad023fe8339708cdb253)) - clara.bayley
- option to initialise superdroplet number concentration as function of pressure - ([ec7f043](https://github.com/yoctoyotta1024/CLEO/commit/ec7f043a4e5b6eb03d610edbdc7ac9ee059f17c5)) - clara.bayley
#### Miscellaneous Chores
- rename variable - ([1fc5de3](https://github.com/yoctoyotta1024/CLEO/commit/1fc5de377702938438a1dfb05dd719a11d550887)) - clara.bayley
- update yac version - ([06574a3](https://github.com/yoctoyotta1024/CLEO/commit/06574a39d8247c27ce5d68146ca29cbbe43cc822)) - clara.bayley
#### Refactoring
- const2dthermo example uses pressure initialisation - ([2803127](https://github.com/yoctoyotta1024/CLEO/commit/2803127c9f4ef5f84ef13c5cd015a2b9980abb8b)) - clara.bayley
- print with CLEO name - ([23fafd3](https://github.com/yoctoyotta1024/CLEO/commit/23fafd3d8b865726a671f0b2f0c72a99353be661)) - clara.bayley
- change location of icon build - ([e7502a8](https://github.com/yoctoyotta1024/CLEO/commit/e7502a83a1a4c50878ea4b299f4d50359b8f9bc8)) - clara.bayley
- don't compile python bindings with bubble tmp - ([9f70bf8](https://github.com/yoctoyotta1024/CLEO/commit/9f70bf8946cdbcc63182bde65dceb5da3d550dc7)) - clara.bayley
- add option to specify reference pressure in initial conditions of theta plot - ([3632493](https://github.com/yoctoyotta1024/CLEO/commit/36324932d6881e25171cbf2da29d117c684991dc)) - clara.bayley

- - -

## [v0.61.1](https://github.com/yoctoyotta1024/CLEO/compare/db047615ddabddc2eb784b906410d85c66d2baeb..v0.61.1) - 2025-09-24
#### Bug Fixes
- handle zero or unspecified numconc - ([65081ab](https://github.com/yoctoyotta1024/CLEO/commit/65081ab749300842f94baf764b71eb676344cbd3)) - clara.bayley
- fig_ax is None by default - ([3b7fb46](https://github.com/yoctoyotta1024/CLEO/commit/3b7fb46e500db95380c22e6a180c9ea261bc2a64)) - clara.bayley
#### Refactoring
- load compilers compatible with loaded modules - ([db04761](https://github.com/yoctoyotta1024/CLEO/commit/db047615ddabddc2eb784b906410d85c66d2baeb)) - clara.bayley

- - -

## [v0.61.0](https://github.com/yoctoyotta1024/CLEO/compare/de13b39079cbd6d34498d4b6e4985872c3b144af..v0.61.0) - 2025-09-18
#### Features
- python bindings to cartesian sdm can have boundary conditions - ([f8ec597](https://github.com/yoctoyotta1024/CLEO/commit/f8ec597ed9037759c12b0e12b646fe680abcbab9)) - clara.bayley
#### Miscellaneous Chores
- formatting - ([de13b39](https://github.com/yoctoyotta1024/CLEO/commit/de13b39079cbd6d34498d4b6e4985872c3b144af)) - clara.bayley
#### Refactoring
- run example for both null and non-null sdm bindings - ([e229936](https://github.com/yoctoyotta1024/CLEO/commit/e22993680bdaffaf8372c974d5059cb903b5905f)) - clara.bayley
- python bindings example uses updated boundary conditions - ([8b1c30e](https://github.com/yoctoyotta1024/CLEO/commit/8b1c30e8c836619dbbc096cf1f702d6854d69409)) - clara.bayley

- - -

## [v0.60.1](https://github.com/yoctoyotta1024/CLEO/compare/2c4d0f55c35b95717650cb3f9a9c46b01284ebee..v0.60.1) - 2025-09-18
#### Bug Fixes
- error in reduction sumation of nsupers - ([c9b34cf](https://github.com/yoctoyotta1024/CLEO/commit/c9b34cf54de5b69e8a8ae4694f2ec8f825e3c89d)) - clara.bayley
#### Refactoring
- include check that eurec4a executable successfully runs - ([2c4d0f5](https://github.com/yoctoyotta1024/CLEO/commit/2c4d0f55c35b95717650cb3f9a9c46b01284ebee)) - clara.bayley

- - -

## [v0.60.0](https://github.com/yoctoyotta1024/CLEO/compare/54c898aa5aac74fa4aa6a2f13118cd15b2b7a1c3..v0.60.0) - 2025-09-18
#### Features
- function to plots superdroplet distributions with variable in specific range - ([2246018](https://github.com/yoctoyotta1024/CLEO/commit/2246018439af8f171bd7d0432dde0c13a6730b31)) - clara.bayley
- plotting script for eurec4a 1-d example - ([6ae38de](https://github.com/yoctoyotta1024/CLEO/commit/6ae38de3dd96d65a75b99edecba11158c9b2a76d)) - clara.bayley
- file for eurec4a test case input file generation - ([847208e](https://github.com/yoctoyotta1024/CLEO/commit/847208e5d5f8ed36738f41c47cd390b7c9775026)) - clara.bayley
#### Miscellaneous Chores
- formatting - ([d433346](https://github.com/yoctoyotta1024/CLEO/commit/d433346304c0715a1759d0cd5dc62d9ff8f0bacf)) - clara.bayley
- formatting - ([d596c50](https://github.com/yoctoyotta1024/CLEO/commit/d596c508932aa879fdc70c07e371c92aa978a5b9)) - clara.bayley
- formatting - ([9063ccc](https://github.com/yoctoyotta1024/CLEO/commit/9063ccc7dc718d997eda905cc9564d87a9757fe3)) - clara.bayley
#### Refactoring
- edit eure4ca boundary conditions - ([2cef27b](https://github.com/yoctoyotta1024/CLEO/commit/2cef27b8b5c2908742cee83845b52a3135ccb20d)) - clara.bayley
- eurec4a example setup with only boundary conditions active - ([7c8c04d](https://github.com/yoctoyotta1024/CLEO/commit/7c8c04dafd67563bb097015d58579d21ea78487a)) - clara.bayley
- add distributions plot to eurec4a plotting script - ([8e1d46b](https://github.com/yoctoyotta1024/CLEO/commit/8e1d46b143a8c8dc6edd24c57a5304fccdfe4bca)) - clara.bayley
- add ability to add superdroplets to bottom of domain - ([3a98b6b](https://github.com/yoctoyotta1024/CLEO/commit/3a98b6baf060beb3b2042b430ef6c9e84f8f539a)) - clara.bayley
- config params give upper and lower coord3 lims for BCs - ([b4575d1](https://github.com/yoctoyotta1024/CLEO/commit/b4575d1912681501cbb1329c003a2737d5cebf30)) - clara.bayley
- rename AddSupersAtDomainTop to AddSupersToDomain - ([03fc929](https://github.com/yoctoyotta1024/CLEO/commit/03fc9292a85daa833b5901188481d79016fc2c8b)) - clara.bayley
- rename add_supers_at_domain_top to add_supers_to_domain - ([0604bf3](https://github.com/yoctoyotta1024/CLEO/commit/0604bf3c7fcc7186209156a02308c3bf499c72b4)) - clara.bayley
- dry radius can be set to radius when generating new superdroplets - ([78acc06](https://github.com/yoctoyotta1024/CLEO/commit/78acc06543ba93fa1c954d6b549ac805c4af9722)) - clara.bayley
- edit eurec4a config params - ([54c898a](https://github.com/yoctoyotta1024/CLEO/commit/54c898aa5aac74fa4aa6a2f13118cd15b2b7a1c3)) - clara.bayley

- - -

## [v0.59.0](https://github.com/yoctoyotta1024/CLEO/compare/affe44880410175013db9dea4a688f3494d8f4ad..v0.59.0) - 2025-09-17
#### Features
- new function in python superdroplets to select superdroplets based on a range - ([affe448](https://github.com/yoctoyotta1024/CLEO/commit/affe44880410175013db9dea4a688f3494d8f4ad)) - clara.bayley

- - -

## [v0.58.0](https://github.com/yoctoyotta1024/CLEO/compare/8368705e15be212fb6ed7754290a86fd083d53df..v0.58.0) - 2025-08-29
#### Documentation
- add instructions on plotcleo installation - ([9bfa7d5](https://github.com/yoctoyotta1024/CLEO/commit/9bfa7d56e0a13d0d7b07f8b7a7f77ec0e4b76817)) - clara.bayley
- reorder and naming for readability - ([3725d3b](https://github.com/yoctoyotta1024/CLEO/commit/3725d3bd71d49d44daf403e81252a97e33c90d7d)) - clara.bayley
#### Features
- minimum pyproject.toml to build examplesplotting locally - ([d29eda1](https://github.com/yoctoyotta1024/CLEO/commit/d29eda1e1685a93763404a3f8c4cf542bac6c478)) - clara.bayley
#### Refactoring
- delete redundant path append - ([f19e995](https://github.com/yoctoyotta1024/CLEO/commit/f19e995fcc185e30c7a518e47d269eff09fcd2cc)) - clara.bayley
- package plotcleo inside plotcleo - ([2bc8bb2](https://github.com/yoctoyotta1024/CLEO/commit/2bc8bb24c9ac5ec39f5ae26e7c90ec25e266c4f2)) - clara.bayley
- rename plotssrc -> plotcleo - ([5024eed](https://github.com/yoctoyotta1024/CLEO/commit/5024eedd4c4f4c587b006ca8d631f733d1b90229)) - clara.bayley
- don't call error when eurec4a example fails to run - ([69f0b74](https://github.com/yoctoyotta1024/CLEO/commit/69f0b74954e44c4064bde238aacb968574d92552)) - clara.bayley
- update yac and yaxt versions - ([8368705](https://github.com/yoctoyotta1024/CLEO/commit/8368705e15be212fb6ed7754290a86fd083d53df)) - clara.bayley

- - -

## [v0.57.29](https://github.com/yoctoyotta1024/CLEO/compare/edc0392e7afbfe0c1e89f67188b158513e976b65..v0.57.29) - 2025-08-29
#### Bug Fixes
- correct syntax - ([c7aac60](https://github.com/yoctoyotta1024/CLEO/commit/c7aac6004c64acc1374d0c532ce95c40b9b5d4e5)) - clara.bayley
#### Refactoring
- clearer notes - ([edc0392](https://github.com/yoctoyotta1024/CLEO/commit/edc0392e7afbfe0c1e89f67188b158513e976b65)) - clara.bayley

- - -

## [v0.57.28](https://github.com/yoctoyotta1024/CLEO/compare/b4550227e1c44a4341296cdd479594d9a2b284d3..v0.57.28) - 2025-08-29
#### Bug Fixes
- correct syntax - ([b455022](https://github.com/yoctoyotta1024/CLEO/commit/b4550227e1c44a4341296cdd479594d9a2b284d3)) - clara.bayley

- - -

## [v0.57.27](https://github.com/yoctoyotta1024/CLEO/compare/2a817b64635dd2d9aae5c4aacbda6de272caa01d..v0.57.27) - 2025-08-29
#### Bug Fixes
- correct use of diff to changelog step to publish cleopy - ([2a817b6](https://github.com/yoctoyotta1024/CLEO/commit/2a817b64635dd2d9aae5c4aacbda6de272caa01d)) - clara.bayley
#### Refactoring
- delete unused cmakelists edit - ([d9a5822](https://github.com/yoctoyotta1024/CLEO/commit/d9a5822e91899a4fbe7f930a388647b920257dac)) - clara.bayley

- - -

## [v0.57.26](https://github.com/yoctoyotta1024/CLEO/compare/67748291bffa7c6d578e652e1a9bbe7d21d1f0b9..v0.57.26) - 2025-08-29
#### Bug Fixes
- publish cleopy when changelog changes - ([fb76522](https://github.com/yoctoyotta1024/CLEO/commit/fb765224c0fc0dcabd19318c63dc5ca86456cd4d)) - clara.bayley
- missing E in grep - ([aee7cfc](https://github.com/yoctoyotta1024/CLEO/commit/aee7cfc539141cad65314e3a6f801823b02eb0f7)) - clara.bayley
#### Refactoring
- list changed_files detected in cleopy ci - ([181a4e2](https://github.com/yoctoyotta1024/CLEO/commit/181a4e26ac492c7fd4cc88e733b21f1c086f2f88)) - clara.bayley
- no version in citation and cmake - ([611f931](https://github.com/yoctoyotta1024/CLEO/commit/611f9315ee1fd59cea93a665ee63cbd4a721ab77)) - clara.bayley
- remove temporary ci debugging statements - ([6774829](https://github.com/yoctoyotta1024/CLEO/commit/67748291bffa7c6d578e652e1a9bbe7d21d1f0b9)) - clara.bayley

- - -

## [v0.57.25](https://github.com/yoctoyotta1024/CLEO/compare/67bb2d647f306d17e8c8299aab41ecc2f239b69d..v0.57.25) - 2025-08-29
#### Bug Fixes
- upload edited CITATION.cff and CMakeLists.txt with release - ([7af612d](https://github.com/yoctoyotta1024/CLEO/commit/7af612de0e21efe7bb28760a99c91697cc029a89)) - clara.bayley
#### Refactoring
- temporary ci debugging statements - ([6e438e4](https://github.com/yoctoyotta1024/CLEO/commit/6e438e4668330f44667746f1e206a9ad1ca6e59b)) - clara.bayley
- small ci notes - ([67bb2d6](https://github.com/yoctoyotta1024/CLEO/commit/67bb2d647f306d17e8c8299aab41ecc2f239b69d)) - clara.bayley

- - -

## [v0.57.24](https://github.com/yoctoyotta1024/CLEO/compare/de699232a873cc1b204c8f554da4bae78f21ca03..v0.57.24) - 2025-08-29
#### Bug Fixes
- only trigger on main - ([de69923](https://github.com/yoctoyotta1024/CLEO/commit/de699232a873cc1b204c8f554da4bae78f21ca03)) - clara.bayley

- - -

## [v0.57.23](https://github.com/yoctoyotta1024/CLEO/compare/54f26ef3a32a393fe10720757c21ebfba0ff005f..v0.57.23) - 2025-08-29
#### Bug Fixes
- only on push to main - ([54f26ef](https://github.com/yoctoyotta1024/CLEO/commit/54f26ef3a32a393fe10720757c21ebfba0ff005f)) - clara.bayley

- - -

## [v0.57.22](https://github.com/yoctoyotta1024/CLEO/compare/17b94a21e80abe145ff301f043d49080a7411d40..v0.57.22) - 2025-08-29
#### Bug Fixes
- only run cleopy when push to main changes changelog - ([0ae816d](https://github.com/yoctoyotta1024/CLEO/commit/0ae816dd47d8f5453c4107684c26a6bdcb41b4d4)) - clara.bayley
#### Continuous Integration
- cocogitto ci updates hard-coded versions - ([2da6584](https://github.com/yoctoyotta1024/CLEO/commit/2da6584c5377130fad42065441c92a5c045ca314)) - clara.bayley
#### Refactoring
- add print statement - ([00811a2](https://github.com/yoctoyotta1024/CLEO/commit/00811a2042809dd7f053e12e4419c758a9d44e19)) - clara.bayley
- delete copyright on citation and license files - ([28c61d5](https://github.com/yoctoyotta1024/CLEO/commit/28c61d510931edca58ab3d1d130a41775f07d560)) - clara.bayley
- put headers in markdown files in code blocks - ([c50f03d](https://github.com/yoctoyotta1024/CLEO/commit/c50f03dce19275f987814fdc1584c6fa979dda75)) - clara.bayley
- python_bindings example only works with gcc - ([17b94a2](https://github.com/yoctoyotta1024/CLEO/commit/17b94a21e80abe145ff301f043d49080a7411d40)) - clara.bayley

- - -

## [v0.57.21](https://github.com/yoctoyotta1024/CLEO/compare/fad6ef76c34eeaf5010849641d8578386884a8fb..v0.57.21) - 2025-08-28
#### Bug Fixes
- missing path for libs in LD_LIBRARY_PATH at runtime - ([26c8ae4](https://github.com/yoctoyotta1024/CLEO/commit/26c8ae486f2457857952dbb78476b3dadb87a210)) - clara.bayley
#### Documentation
- missing space for formattings - ([fad6ef7](https://github.com/yoctoyotta1024/CLEO/commit/fad6ef76c34eeaf5010849641d8578386884a8fb)) - clara.bayley

- - -

## [v0.57.20](https://github.com/yoctoyotta1024/CLEO/compare/c0a0ecc63219846ff9135efb183274acc9fadca0..v0.57.20) - 2025-08-28
#### Bug Fixes
- only run cleopy on pushes to main - ([66594bc](https://github.com/yoctoyotta1024/CLEO/commit/66594bc05945a008a219a501ef610e0bcb539fb3)) - clara.bayley
#### Documentation
- update on mpi4py installation on HPCs - ([c0a0ecc](https://github.com/yoctoyotta1024/CLEO/commit/c0a0ecc63219846ff9135efb183274acc9fadca0)) - clara.bayley

- - -

## [v0.57.19](https://github.com/yoctoyotta1024/CLEO/compare/3536fbb158d890f690bf46db4e62c99bb79629f8..v0.57.19) - 2025-08-28
#### Bug Fixes
- only publish cleopy when CHANGELOG.md changes - ([e6104fc](https://github.com/yoctoyotta1024/CLEO/commit/e6104fcdab49b0ee8feb4afe78d898759df7bdb5)) - clara.bayley
#### Refactoring
- use cleopy from pip install not path append - ([3536fbb](https://github.com/yoctoyotta1024/CLEO/commit/3536fbb158d890f690bf46db4e62c99bb79629f8)) - clara.bayley

- - -

## [v0.57.18](https://github.com/yoctoyotta1024/CLEO/compare/febfafbd908b5fba0392ff97e2659e7fe40cbb1e..v0.57.18) - 2025-08-28
#### Bug Fixes
- trigger cleopy when cocogitto finished and changelgog changes - ([febfafb](https://github.com/yoctoyotta1024/CLEO/commit/febfafbd908b5fba0392ff97e2659e7fe40cbb1e)) - clara.bayley

- - -

## [v0.57.17](https://github.com/yoctoyotta1024/CLEO/compare/b6b2b5e862cc6c0011513a637f511021ff4f4d8f..v0.57.17) - 2025-08-28
#### Bug Fixes
- trigger cleopy on push to main that chanegs CHANGELOG - ([7f4350b](https://github.com/yoctoyotta1024/CLEO/commit/7f4350b8a6722fb93e8ea678f71357d283b91d09)) - clara.bayley
#### Refactoring
- add name to cleopy - ([b6b2b5e](https://github.com/yoctoyotta1024/CLEO/commit/b6b2b5e862cc6c0011513a637f511021ff4f4d8f)) - clara.bayley

- - -

## [v0.57.16](https://github.com/yoctoyotta1024/CLEO/compare/8b6d59cb7d9caf71d3feb049edcc058cc1daf25a..v0.57.16) - 2025-08-28
#### Bug Fixes
- move trigger-ypi-publish into workflow - ([8b6d59c](https://github.com/yoctoyotta1024/CLEO/commit/8b6d59cb7d9caf71d3feb049edcc058cc1daf25a)) - clara.bayley

- - -

## [v0.57.15](https://github.com/yoctoyotta1024/CLEO/compare/795d3f7ef120f2d5f473b88525f1e57d06d7638b..v0.57.15) - 2025-08-28
#### Bug Fixes
- delete tags after trigger push - ([795d3f7](https://github.com/yoctoyotta1024/CLEO/commit/795d3f7ef120f2d5f473b88525f1e57d06d7638b)) - clara.bayley

- - -

## [v0.57.14](https://github.com/yoctoyotta1024/CLEO/compare/6dd0af46f7574db9150fde909a7b76a01f179645..v0.57.14) - 2025-08-28
#### Bug Fixes
- publish to pypi after version release - ([bd6f6ee](https://github.com/yoctoyotta1024/CLEO/commit/bd6f6eec96c6ccb1955389b936ba69237f605161)) - clara.bayley
- hack with pushing trigger-pypi-publish to trigger cleopy publishing - ([6dd0af4](https://github.com/yoctoyotta1024/CLEO/commit/6dd0af46f7574db9150fde909a7b76a01f179645)) - clara.bayley
#### Miscellaneous Chores
- **(version)** v0.57.14 - ([e22d8ee](https://github.com/yoctoyotta1024/CLEO/commit/e22d8ee77b6b5769edd74348a6fd0dcc2ef4749a)) - yoctoyotta1024

- - -

## [v0.57.14](https://github.com/yoctoyotta1024/CLEO/compare/6dd0af46f7574db9150fde909a7b76a01f179645..v0.57.14) - 2025-08-28
#### Bug Fixes
- hack with pushing trigger-pypi-publish to trigger cleopy publishing - ([6dd0af4](https://github.com/yoctoyotta1024/CLEO/commit/6dd0af46f7574db9150fde909a7b76a01f179645)) - clara.bayley

- - -

## [v0.57.13](https://github.com/yoctoyotta1024/CLEO/compare/2a80f874f7348e047b8450d7fd21e33c66416ace..v0.57.13) - 2025-08-28
#### Bug Fixes
- hotfix missing , - ([6752875](https://github.com/yoctoyotta1024/CLEO/commit/67528754d5319dbbbbcf6b0f0fa4c3db088c283b)) - clara.bayley
- build before publish - ([2a80f87](https://github.com/yoctoyotta1024/CLEO/commit/2a80f874f7348e047b8450d7fd21e33c66416ace)) - clara.bayley

- - -

## [v0.57.12](https://github.com/yoctoyotta1024/CLEO/compare/bd0b5b92e8a049b2e3dc306e3424d651344a85e6..v0.57.12) - 2025-08-28
#### Bug Fixes
- trigger cleopy on tags vXXX push - ([bd0b5b9](https://github.com/yoctoyotta1024/CLEO/commit/bd0b5b92e8a049b2e3dc306e3424d651344a85e6)) - clara.bayley

- - -

## [v0.57.11](https://github.com/yoctoyotta1024/CLEO/compare/fae80c6b8a29ba13a2b31309608e64feb4d6d617..v0.57.11) - 2025-08-28
#### Bug Fixes
- don't wait for cocogitto - ([cbdd3df](https://github.com/yoctoyotta1024/CLEO/commit/cbdd3df3277bead18bebae6bcf963b9cc83e286b)) - clara.bayley
#### Refactoring
- run on push to main - ([fae80c6](https://github.com/yoctoyotta1024/CLEO/commit/fae80c6b8a29ba13a2b31309608e64feb4d6d617)) - clara.bayley

- - -

## [v0.57.10](https://github.com/yoctoyotta1024/CLEO/compare/577c7bb1710f3444c95393e79c8981102046adaf..v0.57.10) - 2025-08-28
#### Bug Fixes
- missing origin - ([ae1ee2b](https://github.com/yoctoyotta1024/CLEO/commit/ae1ee2b58dd58d00a740590d1a5ed2628dd2c7cf)) - clara.bayley
- try to trigger cleopy on tag push from cocogitto - ([577c7bb](https://github.com/yoctoyotta1024/CLEO/commit/577c7bb1710f3444c95393e79c8981102046adaf)) - clara.bayley
#### Miscellaneous Chores
- **(version)** v0.57.10 - ([b070c74](https://github.com/yoctoyotta1024/CLEO/commit/b070c744ebe8866533696c7ba5332daa41c5544b)) - yoctoyotta1024

- - -

## [v0.57.10](https://github.com/yoctoyotta1024/CLEO/compare/577c7bb1710f3444c95393e79c8981102046adaf..v0.57.10) - 2025-08-28
#### Bug Fixes
- try to trigger cleopy on tag push from cocogitto - ([577c7bb](https://github.com/yoctoyotta1024/CLEO/commit/577c7bb1710f3444c95393e79c8981102046adaf)) - clara.bayley

- - -

## [v0.57.9](https://github.com/yoctoyotta1024/CLEO/compare/c290fe0f0c3c1f450a809d16183acd600bce1636..v0.57.9) - 2025-08-28
#### Bug Fixes
- perform upload with pypi action without uv - ([ca6690d](https://github.com/yoctoyotta1024/CLEO/commit/ca6690d81b4063c77347c78946a57955f5d68197)) - clara.bayley
- add env name and pypi-publish - ([7aab2d8](https://github.com/yoctoyotta1024/CLEO/commit/7aab2d8247f56501803199075decd2df79e4fc8a)) - clara.bayley
- perform publish via cocogitto - ([c290fe0](https://github.com/yoctoyotta1024/CLEO/commit/c290fe0f0c3c1f450a809d16183acd600bce1636)) - clara.bayley
#### Miscellaneous Chores
- **(version)** v0.57.9 - ([41b412f](https://github.com/yoctoyotta1024/CLEO/commit/41b412fb63841ce1d93e389bc30809cc2e81049e)) - yoctoyotta1024
- **(version)** v0.57.9 - ([abee51f](https://github.com/yoctoyotta1024/CLEO/commit/abee51ff10cd3eac2ae221c9127b24a34e416ea2)) - yoctoyotta1024
#### Refactoring
- try to trigger cleopy on tags push - ([de44858](https://github.com/yoctoyotta1024/CLEO/commit/de4485851bfab2d48017736a6ff14489037d07be)) - clara.bayley

- - -

## [v0.57.9](https://github.com/yoctoyotta1024/CLEO/compare/c290fe0f0c3c1f450a809d16183acd600bce1636..v0.57.9) - 2025-08-28
#### Bug Fixes
- perform upload with pypi action without uv - ([ca6690d](https://github.com/yoctoyotta1024/CLEO/commit/ca6690d81b4063c77347c78946a57955f5d68197)) - clara.bayley
- add env name and pypi-publish - ([7aab2d8](https://github.com/yoctoyotta1024/CLEO/commit/7aab2d8247f56501803199075decd2df79e4fc8a)) - clara.bayley
- perform publish via cocogitto - ([c290fe0](https://github.com/yoctoyotta1024/CLEO/commit/c290fe0f0c3c1f450a809d16183acd600bce1636)) - clara.bayley
#### Miscellaneous Chores
- **(version)** v0.57.9 - ([abee51f](https://github.com/yoctoyotta1024/CLEO/commit/abee51ff10cd3eac2ae221c9127b24a34e416ea2)) - yoctoyotta1024

- - -

## [v0.57.9](https://github.com/yoctoyotta1024/CLEO/compare/c290fe0f0c3c1f450a809d16183acd600bce1636..v0.57.9) - 2025-08-28
#### Bug Fixes
- perform publish via cocogitto - ([c290fe0](https://github.com/yoctoyotta1024/CLEO/commit/c290fe0f0c3c1f450a809d16183acd600bce1636)) - clara.bayley

- - -

## [v0.57.8](https://github.com/yoctoyotta1024/CLEO/compare/7db42f768c9dc2e98a70c7bb300fa3a42a397df2..v0.57.8) - 2025-08-28
#### Bug Fixes
- run on main push with tags - ([7db42f7](https://github.com/yoctoyotta1024/CLEO/commit/7db42f768c9dc2e98a70c7bb300fa3a42a397df2)) - clara.bayley

- - -

## [v0.57.7](https://github.com/yoctoyotta1024/CLEO/compare/527b10650dcf2365e058f7278473a81391a56b70..v0.57.7) - 2025-08-28
#### Bug Fixes
- run on main push with tags - ([527b106](https://github.com/yoctoyotta1024/CLEO/commit/527b10650dcf2365e058f7278473a81391a56b70)) - clara.bayley

- - -

## [v0.57.6](https://github.com/yoctoyotta1024/CLEO/compare/da14a5073c1cdc7c98b99ee8517a50c1f2d7c2f8..v0.57.6) - 2025-08-28
#### Bug Fixes
- only run cleopy on version tags push - ([da14a50](https://github.com/yoctoyotta1024/CLEO/commit/da14a5073c1cdc7c98b99ee8517a50c1f2d7c2f8)) - clara.bayley

- - -

## [v0.57.5](https://github.com/yoctoyotta1024/CLEO/compare/b55fd260bbda4359c575fb931cc63ce3cabd6886..v0.57.5) - 2025-08-28
#### Bug Fixes
- cleopy trigger of ci - ([b1e6a20](https://github.com/yoctoyotta1024/CLEO/commit/b1e6a2054752f551f71d50164ce0822415718416)) - clara.bayley
- project name - ([b55fd26](https://github.com/yoctoyotta1024/CLEO/commit/b55fd260bbda4359c575fb931cc63ce3cabd6886)) - clara.bayley

- - -

## [v0.57.4](https://github.com/yoctoyotta1024/CLEO/compare/36f88d7219441f39fdc16bbdd6cbea10e7fea46e..v0.57.4) - 2025-08-28
#### Bug Fixes
- trigger cleopy ci - ([36f88d7](https://github.com/yoctoyotta1024/CLEO/commit/36f88d7219441f39fdc16bbdd6cbea10e7fea46e)) - clara.bayley

- - -

## [v0.57.3](https://github.com/yoctoyotta1024/CLEO/compare/69f79a08a8560c40039d312cf4a2abde29c44b0d..v0.57.3) - 2025-08-28
#### Bug Fixes
- cleopy versioning - ([69f79a0](https://github.com/yoctoyotta1024/CLEO/commit/69f79a08a8560c40039d312cf4a2abde29c44b0d)) - clara.bayley

- - -

## [v0.57.2](https://github.com/yoctoyotta1024/CLEO/compare/5f49a2d0884753053ccd72ca6b7a4c95032927bb..v0.57.2) - 2025-08-28
#### Bug Fixes
- cleopy versioning - ([5f49a2d](https://github.com/yoctoyotta1024/CLEO/commit/5f49a2d0884753053ccd72ca6b7a4c95032927bb)) - clara.bayley

- - -

## [v0.57.1](https://github.com/yoctoyotta1024/CLEO/compare/a2a0b7e5117fc19475cbfbad61ea202e65daa1f8..v0.57.1) - 2025-08-28
#### Bug Fixes
- ci cleopy package publishing - ([a2a0b7e](https://github.com/yoctoyotta1024/CLEO/commit/a2a0b7e5117fc19475cbfbad61ea202e65daa1f8)) - clara.bayley

- - -

## [v0.57.0](https://github.com/yoctoyotta1024/CLEO/compare/6ecea4d01f9ab2c5f8517222f3061228bb339671..v0.57.0) - 2025-08-27
#### Bug Fixes
- ci cleopy package publishing - ([7b8eae0](https://github.com/yoctoyotta1024/CLEO/commit/7b8eae02b45005901b1a6c872dace9122ba5e291)) - clara.bayley
- missing permissions - ([b5a13d9](https://github.com/yoctoyotta1024/CLEO/commit/b5a13d9453bbf070857d3a545a5a41fdf2a2e286)) - clara.bayley
#### Features
- publish cleoopy with py-pi in cocogitto releases - ([6ecea4d](https://github.com/yoctoyotta1024/CLEO/commit/6ecea4d01f9ab2c5f8517222f3061228bb339671)) - clara.bayley
#### Miscellaneous Chores
- **(version)** v0.57.0 - ([7663eab](https://github.com/yoctoyotta1024/CLEO/commit/7663eab2398fbb7856e6e467b8e2205cd87bcd81)) - yoctoyotta1024
- **(version)** v0.57.0 - ([582bb90](https://github.com/yoctoyotta1024/CLEO/commit/582bb9050c94757d70d22c799e9e7ef722131301)) - yoctoyotta1024
- **(version)** v0.57.0 - ([92673f5](https://github.com/yoctoyotta1024/CLEO/commit/92673f5b2c328bdc845506687c60196ade56b05d)) - yoctoyotta1024

- - -

## [v0.57.0](https://github.com/yoctoyotta1024/CLEO/compare/6ecea4d01f9ab2c5f8517222f3061228bb339671..v0.57.0) - 2025-08-27
#### Bug Fixes
- missing permissions - ([b5a13d9](https://github.com/yoctoyotta1024/CLEO/commit/b5a13d9453bbf070857d3a545a5a41fdf2a2e286)) - clara.bayley
#### Features
- publish cleoopy with py-pi in cocogitto releases - ([6ecea4d](https://github.com/yoctoyotta1024/CLEO/commit/6ecea4d01f9ab2c5f8517222f3061228bb339671)) - clara.bayley
#### Miscellaneous Chores
- **(version)** v0.57.0 - ([582bb90](https://github.com/yoctoyotta1024/CLEO/commit/582bb9050c94757d70d22c799e9e7ef722131301)) - yoctoyotta1024
- **(version)** v0.57.0 - ([92673f5](https://github.com/yoctoyotta1024/CLEO/commit/92673f5b2c328bdc845506687c60196ade56b05d)) - yoctoyotta1024

- - -

## [v0.57.0](https://github.com/yoctoyotta1024/CLEO/compare/6ecea4d01f9ab2c5f8517222f3061228bb339671..v0.57.0) - 2025-08-27
#### Bug Fixes
- missing permissions - ([7ae4c5c](https://github.com/yoctoyotta1024/CLEO/commit/7ae4c5c0cf98d1c817fdf08db290d6069502a951)) - clara.bayley
- missing permissions - ([5d6ad89](https://github.com/yoctoyotta1024/CLEO/commit/5d6ad899d8a607232d9e8f15806b810c974d16f6)) - clara.bayley
#### Features
- publish cleoopy with py-pi in cocogitto releases - ([6ecea4d](https://github.com/yoctoyotta1024/CLEO/commit/6ecea4d01f9ab2c5f8517222f3061228bb339671)) - clara.bayley
#### Miscellaneous Chores
- **(version)** v0.57.0 - ([92673f5](https://github.com/yoctoyotta1024/CLEO/commit/92673f5b2c328bdc845506687c60196ade56b05d)) - yoctoyotta1024

- - -

## [v0.57.0](https://github.com/yoctoyotta1024/CLEO/compare/6ecea4d01f9ab2c5f8517222f3061228bb339671..v0.57.0) - 2025-08-27
#### Features
- publish cleoopy with py-pi in cocogitto releases - ([6ecea4d](https://github.com/yoctoyotta1024/CLEO/commit/6ecea4d01f9ab2c5f8517222f3061228bb339671)) - clara.bayley

- - -

## [v0.56.0](https://github.com/yoctoyotta1024/CLEO/compare/919e4f5c3cbee89d7369e56e2668bddc55f6bbde..v0.56.0) - 2025-08-27
#### Bug Fixes
- make examples compatible with pySD renaming - ([0fc7244](https://github.com/yoctoyotta1024/CLEO/commit/0fc7244f6ea2a4ac0fbab102eabb210a870567b6)) - clara.bayley
- ci needs to use correct python - ([cbcf595](https://github.com/yoctoyotta1024/CLEO/commit/cbcf595284b9ca2ac74653d551478dc3ca9bc079)) - clara.bayley
#### Continuous Integration
- use uv for docs building and cleopy publishing - ([dc6641a](https://github.com/yoctoyotta1024/CLEO/commit/dc6641aef058371a508c0badfe7ef3e8c2fb1400)) - clara.bayley
#### Documentation
- update environment and python handling in docs - ([c484d6e](https://github.com/yoctoyotta1024/CLEO/commit/c484d6e01ec31e7c24b02c8342b623940a1b4b1c)) - clara.bayley
- rename documentation folders for cleopy and libs - ([949d4e6](https://github.com/yoctoyotta1024/CLEO/commit/949d4e6c2e4d6cdad88a1ab3a45c2e2a444c901a)) - clara.bayley
#### Features
- convert cleopy into pip installable package - ([8b153ad](https://github.com/yoctoyotta1024/CLEO/commit/8b153ad632936967c76bda7989b436fe09d1c04c)) - clara.bayley
#### Miscellaneous Chores
- delete redundant files - ([919e4f5](https://github.com/yoctoyotta1024/CLEO/commit/919e4f5c3cbee89d7369e56e2668bddc55f6bbde)) - clara.bayley
#### Refactoring
- manage python dependencies with uv - ([f1af0ac](https://github.com/yoctoyotta1024/CLEO/commit/f1af0ac24704af95ebcd0f5577b28761709fc44c)) - clara.bayley
- delete unwanted __all__ on module imports - ([881cb3c](https://github.com/yoctoyotta1024/CLEO/commit/881cb3c1106ffbbec132d85d44ec3317ba46a88d)) - clara.bayley
- rename pySD as cleopy - ([f04722c](https://github.com/yoctoyotta1024/CLEO/commit/f04722c0a18ec1ee97a7b7d3f3a8445f5217bb53)) - clara.bayley
- alphabetise requirements - ([9923ed2](https://github.com/yoctoyotta1024/CLEO/commit/9923ed28562f9d1206121fd1df65f782c5acb520)) - clara.bayley
- use argparse - ([f2fa2ca](https://github.com/yoctoyotta1024/CLEO/commit/f2fa2ca69404c32cf42661db70a27de689ee9311)) - clara.bayley

- - -

## [v0.55.1](https://github.com/yoctoyotta1024/CLEO/compare/9baf8bdcb25a26b0006032b0184ce61c7b39d72f..v0.55.1) - 2025-08-26
#### Bug Fixes
- make examples, docs and ci compatible with bindings renaming - ([d017638](https://github.com/yoctoyotta1024/CLEO/commit/d0176387d6ae3089d084c976d4e1224d81f4e06f)) - clara.bayley
#### Refactoring
- rename pycleo as cleo_python_bindings - ([9baf8bd](https://github.com/yoctoyotta1024/CLEO/commit/9baf8bdcb25a26b0006032b0184ce61c7b39d72f)) - clara.bayley

- - -

## [v0.55.0](https://github.com/yoctoyotta1024/CLEO/compare/b5828bd09a47dd3ba5f5b39a53c490b1e8f5165f..v0.55.0) - 2025-08-26
#### Bug Fixes
- delete post processed files before running executable in kokkostools example - ([42e119d](https://github.com/yoctoyotta1024/CLEO/commit/42e119d4d026511fd9a6cd5f0116f64be61101f0)) - clara.bayley
- perform multiple runs for kokkos tools profiling example - ([f389020](https://github.com/yoctoyotta1024/CLEO/commit/f389020abfacc300e65d20039ca1d2698d560dbb)) - clara.bayley
#### Continuous Integration
- no longer hardcode ntasks4 directory in fromfile parallel test - ([2475933](https://github.com/yoctoyotta1024/CLEO/commit/2475933598e97cfcb760685a598726258595fada)) - clara.bayley
#### Documentation
- minor doc fixes - ([d2f42b1](https://github.com/yoctoyotta1024/CLEO/commit/d2f42b12bd6bdc304c5cec9dd074c994e03242a1)) - clara.bayley
- update how to run examples - ([c67832b](https://github.com/yoctoyotta1024/CLEO/commit/c67832bd1d4b8bc0d0d8f44661ffcabc1deb73a7)) - clara.bayley
#### Features
- first python script for eurec4a example - ([6ca6c16](https://github.com/yoctoyotta1024/CLEO/commit/6ca6c16a2791858a8b7f79fd9d1ecaac264e7193)) - clara.bayley
#### Miscellaneous Chores
- remove todos - ([2a2e06e](https://github.com/yoctoyotta1024/CLEO/commit/2a2e06e81fd61f65860810acd57e642fa6dd6832)) - clara.bayley
- better formatting - ([0a11570](https://github.com/yoctoyotta1024/CLEO/commit/0a11570fc6bdb7d6cc1392f9323f2a615ae1fb76)) - clara.bayley
- typo - ([416baaf](https://github.com/yoctoyotta1024/CLEO/commit/416baaf5df0fe2a0dfcf68f901f63fdec13c1d3a)) - clara.bayley
- variable rename - ([d8e134e](https://github.com/yoctoyotta1024/CLEO/commit/d8e134e00f494b8beb19837ee07441b1d248d4b0)) - clara.bayley
- typo - ([4c903f1](https://github.com/yoctoyotta1024/CLEO/commit/4c903f1790d4c5862b1db9b2ae0a6a140b18e637)) - clara.bayley
- clearer formatting - ([9e09030](https://github.com/yoctoyotta1024/CLEO/commit/9e09030a0fff4974f78afcb6090c7e986009b257)) - clara.bayley
#### Performance Improvements
- delete commented neatness lines - ([a9f9ccf](https://github.com/yoctoyotta1024/CLEO/commit/a9f9ccfaee28e77cc28754a0f61084f193785611)) - clara.bayley
- remove unnecessary line - ([ad2089d](https://github.com/yoctoyotta1024/CLEO/commit/ad2089dac5970bddd1f823fd498fe7978b07a184)) - clara.bayley
- delete unused argument - ([54fc08e](https://github.com/yoctoyotta1024/CLEO/commit/54fc08eb861604b368b7a77a6939f41d49642657)) - clara.bayley
- plotting variables together - ([3a9f89b](https://github.com/yoctoyotta1024/CLEO/commit/3a9f89b538b0e4c6be74d1d8cc3e535ea484171b)) - clara.bayley
#### Refactoring
- update example solution to kokkostools profiling - ([1b3eb84](https://github.com/yoctoyotta1024/CLEO/commit/1b3eb84cf774258c8dee3ae7772a8e12eb07a464)) - clara.bayley
- check error code of subprocess is zero - ([6aca62d](https://github.com/yoctoyotta1024/CLEO/commit/6aca62d036902b70288e86811afd87519cbbfd20)) - clara.bayley
- clean up as1027 example - ([71a37f7](https://github.com/yoctoyotta1024/CLEO/commit/71a37f7da26d4055c526dc25d85179cac0b8b883)) - clara.bayley
- assert data lengths are equal - ([db62b01](https://github.com/yoctoyotta1024/CLEO/commit/db62b016245cc574cbc76f35cdacc001ee97903a)) - clara.bayley
- add end lines to print statements - ([c4062e5](https://github.com/yoctoyotta1024/CLEO/commit/c4062e568f21c1bbeb35f73b693e821911380f01)) - clara.bayley
- rename speedtest kokkostools - ([3503636](https://github.com/yoctoyotta1024/CLEO/commit/350363633452e51ae5b033f69af1fe39afe56fef)) - clara.bayley
- clean up cuspbifurc example - ([cdf52ca](https://github.com/yoctoyotta1024/CLEO/commit/cdf52ca5ad4e05ec76575d8cb74ee7f68076b49e)) - clara.bayley
- clean up speedtest example - ([ce76610](https://github.com/yoctoyotta1024/CLEO/commit/ce766103c2c82703273a3b656a79bda3ab7f373e)) - clara.bayley
- clean up constthermo2d example - ([2815080](https://github.com/yoctoyotta1024/CLEO/commit/28150808128076bb86111ea61ae0946cf9ed0f8a)) - clara.bayley
- correct order for z,x,y velocities - ([ff3feb8](https://github.com/yoctoyotta1024/CLEO/commit/ff3feb8a2bd7006c40e08ebe75e3bf5c19d9095f)) - clara.bayley
- double frames per second in example animations - ([b07c8a2](https://github.com/yoctoyotta1024/CLEO/commit/b07c8a2366fd061ba34cec52a8161b8e3dce9614)) - clara.bayley
- clean up divfreemotion example scripts - ([8e8b1e1](https://github.com/yoctoyotta1024/CLEO/commit/8e8b1e142cceb6071111b7ab01a0f2f1d5ad116e)) - clara.bayley
- clean up rainshaft1d example script - ([a32c287](https://github.com/yoctoyotta1024/CLEO/commit/a32c287fb3d7af6501bce71a2781afd5f86d5306)) - clara.bayley
- clean up breakup example script - ([678534e](https://github.com/yoctoyotta1024/CLEO/commit/678534e89f0118df858033d6b8aeaa9eac190812)) - clara.bayley
- ensure paths from configs read as paths - ([514b3a5](https://github.com/yoctoyotta1024/CLEO/commit/514b3a56841a8350101f7f3d37ca4216d586a7fb)) - clara.bayley
- clean up shima2009 example script - ([11a8aab](https://github.com/yoctoyotta1024/CLEO/commit/11a8aab2bebb1257207fdba778d4203544dc9b48)) - clara.bayley
- clean up python_bindings example script - ([c512877](https://github.com/yoctoyotta1024/CLEO/commit/c512877560796e4dfa01d79cb99e6b527d5cc396)) - clara.bayley
- better logic in example  mkdirs - ([46cb666](https://github.com/yoctoyotta1024/CLEO/commit/46cb66613b99e1ee6b3384349ad0a7db45ccc1b8)) - clara.bayley
- rename python bindings source config - ([685310b](https://github.com/yoctoyotta1024/CLEO/commit/685310b476250eb107f2756898a05e8d0cad890a)) - clara.bayley
- add boolean for building/compiling or not - ([218e37a](https://github.com/yoctoyotta1024/CLEO/commit/218e37aee8b696071371cfcaffe758e3821876b0)) - clara.bayley
- clean up fromfile and fromfile_irreg example scripts - ([3142e32](https://github.com/yoctoyotta1024/CLEO/commit/3142e3266e6ebc64cfd568b84d2aa2d7aa3a5e8d)) - clara.bayley
- clean up bubble example scripts - ([d410a6d](https://github.com/yoctoyotta1024/CLEO/commit/d410a6d78e878ac9ecfcc8da049d9e31cf9849e1)) - clara.bayley
- use booleans correctly with argparse - ([00725ac](https://github.com/yoctoyotta1024/CLEO/commit/00725ac493ac819e5e90ef8e41bc2d37e94f7919)) - clara.bayley
- move bash scripts into levante bash - ([4e80091](https://github.com/yoctoyotta1024/CLEO/commit/4e800919353e3589cec03892343ca14d5440cf88)) - clara.bayley
- use isfigures to show/save figs - ([6d57229](https://github.com/yoctoyotta1024/CLEO/commit/6d5722940bc113f937149b3a2077b105c898657a)) - clara.bayley
- reduce code duplicaiton in boxmodelcollisions - ([bce1b78](https://github.com/yoctoyotta1024/CLEO/commit/bce1b78435a800df9eac1f8a0bf59e2ca1cc8372)) - clara.bayley
- move boxmodelcollision configs into src - ([b5828bd](https://github.com/yoctoyotta1024/CLEO/commit/b5828bd09a47dd3ba5f5b39a53c490b1e8f5165f)) - clara.bayley

- - -

## [v0.54.0](https://github.com/yoctoyotta1024/CLEO/compare/c4545fd5929862701be345c5c1d3b45612a28aea..v0.54.0) - 2025-08-20
#### Bug Fixes
- bubble plotting script works using updated sample of superdrops class - ([f2f775a](https://github.com/yoctoyotta1024/CLEO/commit/f2f775a98e71bd207d821c92de1e4791e603a01e)) - clara.bayley
#### Continuous Integration
- use matrix for two parallel execution tests - ([b02208f](https://github.com/yoctoyotta1024/CLEO/commit/b02208fbe7601686c8903d75826346357f36cec6)) - clara.bayley
- delete bins after tests - ([af314df](https://github.com/yoctoyotta1024/CLEO/commit/af314df52e45cbcfdeaeabf666c2a9fa5f126bb8)) - clara.bayley
- test fromfile_irreg as well as fromfile - ([4312710](https://github.com/yoctoyotta1024/CLEO/commit/4312710c0e20109c02d18ca9a3f8eb029b222aed)) - clara.bayley
- download fromfile and fromfile irreg correct solutions from swift source - ([82efb9a](https://github.com/yoctoyotta1024/CLEO/commit/82efb9ad60abbdb001f9a1a31c3f72a73e5169e0)) - clara.bayley
- use matrix for two parallel execution tests - ([c901719](https://github.com/yoctoyotta1024/CLEO/commit/c901719ee279fb36526a57f0acdee5662c1ec060)) - clara.bayley
- delete bins after tests - ([52e24d5](https://github.com/yoctoyotta1024/CLEO/commit/52e24d547aebdff778894a1a3551cfa1a4e519d1)) - clara.bayley
- test fromfile_irreg as well as fromfile - ([e7e7f71](https://github.com/yoctoyotta1024/CLEO/commit/e7e7f71288e9122f0225e06b65c7c950c0edabe2)) - clara.bayley
- download fromfile and fromfile irreg correct solutions from swift source - ([07c111d](https://github.com/yoctoyotta1024/CLEO/commit/07c111dd4da240c7479f27a6664bb59cccab3998)) - clara.bayley
#### Documentation
- use communicator not MPI directly - ([9371d58](https://github.com/yoctoyotta1024/CLEO/commit/9371d582ac58d680fde932a11e73c51ce4b50ebf)) - clara.bayley
#### Features
- Added MPI abort message in communicator class, removed commented lines in SupersInDomain - ([c4545fd](https://github.com/yoctoyotta1024/CLEO/commit/c4545fd5929862701be345c5c1d3b45612a28aea)) - k202203
#### Miscellaneous Chores
- corrected the lint error - ([ea6f330](https://github.com/yoctoyotta1024/CLEO/commit/ea6f330ae40d07db1ba77a8ed9af345f5b2c2dec)) - k202203
#### Performance Improvements
- space before printing bool - ([26783ca](https://github.com/yoctoyotta1024/CLEO/commit/26783ca18f023073895708ac24fdba8498a91016)) - clara.bayley
- space before printing bool - ([00f1205](https://github.com/yoctoyotta1024/CLEO/commit/00f12057dc14647fc2088f5eaedd600180fac64a)) - clara.bayley
#### Refactoring
- larger figsize - ([a6466e7](https://github.com/yoctoyotta1024/CLEO/commit/a6466e7cb7f22c12eb965bc04ccbf41f220b270a)) - clara.bayley
- run fromfile examples with more coupling and for longer - ([0dba167](https://github.com/yoctoyotta1024/CLEO/commit/0dba1670927f72fd22071d44faaf136c0d1ec641)) - clara.bayley
- run levante examples requires compilername - ([7babe64](https://github.com/yoctoyotta1024/CLEO/commit/7babe64f9412e883488c086152d7a402d5e8daa6)) - clara.bayley
- larger figsize - ([edb60fc](https://github.com/yoctoyotta1024/CLEO/commit/edb60fc40c24e8485a5aa4b445502c17a5ead440)) - clara.bayley
- run fromfile examples with more coupling and for longer - ([641f0ca](https://github.com/yoctoyotta1024/CLEO/commit/641f0ca617dc445be20cf1f925446856f6b43126)) - clara.bayley
- make python bindings example compatible with new communicator - ([6b5ef56](https://github.com/yoctoyotta1024/CLEO/commit/6b5ef5692594f077609e50eb3f6d246aae069839)) - clara.bayley
- only call MPI_Init if MPI not already initialised - ([ec2cb15](https://github.com/yoctoyotta1024/CLEO/commit/ec2cb1567f11843acbfcad74111330bce6ea99de)) - clara.bayley
- make all examples compatible with new communicator - ([cc37b49](https://github.com/yoctoyotta1024/CLEO/commit/cc37b49dfbf25655be7e566054c26b2f2686b336)) - clara.bayley
- make adiabatic parcel example compatible with new communicator - ([3050deb](https://github.com/yoctoyotta1024/CLEO/commit/3050debfe66a37aef46bdd425ed0c62029b431d4)) - clara.bayley

- - -

## [v0.53.0](https://github.com/yoctoyotta1024/CLEO/compare/33c3ae5610c4609547827dccbda9ab51297da201..v0.53.0) - 2025-08-20
#### Bug Fixes
- missing monitor in function signature - ([9c2567d](https://github.com/yoctoyotta1024/CLEO/commit/9c2567db2935af53b43045cd990b353e46977253)) - clara.bayley
- Adapted the main files according to the newly modified communicator class - ([4cebe91](https://github.com/yoctoyotta1024/CLEO/commit/4cebe9133cdb8c22ef223b4bb3a9b921dc0520c4)) - dlaparna7
- Fix the communicator class to make it work with test examples that do not use yac - ([c57a514](https://github.com/yoctoyotta1024/CLEO/commit/c57a5141ccb41e12ff82ffac359c874e555f19e3)) - dlaparna7
- remove mpi processes > 1 guard from communicator - ([459a12a](https://github.com/yoctoyotta1024/CLEO/commit/459a12a151d6a516b16ead28b0c9ea356454247c)) - clara.bayley
- fixed minor comm scope related bugs - ([ff63ee8](https://github.com/yoctoyotta1024/CLEO/commit/ff63ee8e8e2628084495b46dc6f92e46fa3bfe4d)) - clara.bayley
#### Continuous Integration
- fix parallel execution tests - ([812579f](https://github.com/yoctoyotta1024/CLEO/commit/812579fce962a767e12a617cfb903e210fea5e2d)) - clara.bayley
#### Documentation
- use communicator not MPI directly - ([4320339](https://github.com/yoctoyotta1024/CLEO/commit/432033967a0a4119a3fd3dedb6bed5e01cc56959)) - clara.bayley
#### Features
- Added MPI abort message in communicator class, removed commented lines in SupersInDomain - ([0afb79e](https://github.com/yoctoyotta1024/CLEO/commit/0afb79ec048c3cc715c38d6c239545b2b12ceb57)) - k202203
- Modified domain_bounds field to include lower bounds of the domain as well - ([ea47087](https://github.com/yoctoyotta1024/CLEO/commit/ea47087c8e8d951f0f1660a03f7d5c544198b5b1)) - dlaparna7
- Implemented binary search algorithm. - ([7e89ab0](https://github.com/yoctoyotta1024/CLEO/commit/7e89ab0612e223536340dc8a0be43e7d5577f2bc)) - dlaparna7
- Variable gridbox implementation: further corrections and compatible with more than 1 process for fromfile experiment - ([c5f4252](https://github.com/yoctoyotta1024/CLEO/commit/c5f425298476519103722a6faef421c7a5a9d9f6)) - dlaparna7
- First draft of the variable gridbox sizes implementation - ([9e5a573](https://github.com/yoctoyotta1024/CLEO/commit/9e5a5731c2e367f7513deae2f0175e852eb658a1)) - dlaparna7
- two files lay groundwork for communicator initialization - ([9106da1](https://github.com/yoctoyotta1024/CLEO/commit/9106da1f688d4b4cd53063c611b7e46a4c66375f)) - clara.bayley
#### Miscellaneous Chores
- corrected the lint error - ([be162e2](https://github.com/yoctoyotta1024/CLEO/commit/be162e2dfdbe40e44626a1d024939d51943a9eed)) - k202203
- cleanup, added comments, renamed get_local_bounding_gridbox function - ([e769e80](https://github.com/yoctoyotta1024/CLEO/commit/e769e80c77633b3d90e926ab7c287d35375eeedf)) - dlaparna7
- formatting - ([93848fa](https://github.com/yoctoyotta1024/CLEO/commit/93848fa1ea69ad7ee8ce1f696708f0865abe86f1)) - clara.bayley
- make comparable to old branch - ([8cbe450](https://github.com/yoctoyotta1024/CLEO/commit/8cbe4503234ccd9cfae6bb4fdc95d30c01e11383)) - clara.bayley
- add todos - ([33c3ae5](https://github.com/yoctoyotta1024/CLEO/commit/33c3ae5610c4609547827dccbda9ab51297da201)) - clara.bayley
#### Performance Improvements
- delete unnecessary call to destructor - ([2c5693e](https://github.com/yoctoyotta1024/CLEO/commit/2c5693ea06981369d005965a85e80c8199166277)) - clara.bayley
#### Refactoring
- make python bindings example compatible with new communicator - ([c2bfda6](https://github.com/yoctoyotta1024/CLEO/commit/c2bfda6ec6aa9a42239c7dba6114d9e1a3d961d8)) - clara.bayley
- only call MPI_Init if MPI not already initialised - ([2b9585d](https://github.com/yoctoyotta1024/CLEO/commit/2b9585df87c1f9fbc8d0a3173fb2ef8ee0f7d0f1)) - clara.bayley
- make all examples compatible with new communicator - ([f7fb506](https://github.com/yoctoyotta1024/CLEO/commit/f7fb506e6ba98123421a5a686dd66b6597db523c)) - clara.bayley
- make adiabatic parcel example compatible with new communicator - ([5d72deb](https://github.com/yoctoyotta1024/CLEO/commit/5d72deb8dd5c118643ec2f8ef7dcb3157572a842)) - clara.bayley
- Removed the commented out lines - ([1f141e1](https://github.com/yoctoyotta1024/CLEO/commit/1f141e157f7757aa45a1423a238f1a02122786ca)) - dlaparna7
- Modified the field gridbox_upperbounds to gridbox_bounds for semantic correctness - ([4713b82](https://github.com/yoctoyotta1024/CLEO/commit/4713b828dd69e22238562ac50dc4212f9ab78556)) - dlaparna7
- fromfile examples use communicator instead of MPI directly - ([aca088f](https://github.com/yoctoyotta1024/CLEO/commit/aca088f5476bf6acd7224952b5d5e59d41ce5fec)) - clara.bayley
- Adapted further files to use getter function for comm, rank, size from communicator class. - ([520c9c4](https://github.com/yoctoyotta1024/CLEO/commit/520c9c44ab13988cdfe4ffd80d0633d0a4448632)) - dlaparna7
- Adapted module files to use getter functions for comm, rank, size and yac_comp_id - ([df70f52](https://github.com/yoctoyotta1024/CLEO/commit/df70f529fdbcd853044feb8af5b1d110ab77430f)) - dlaparna7
- Added destructor and getter functions for rank, size and yac_comp_id in communicator class - ([208d005](https://github.com/yoctoyotta1024/CLEO/commit/208d0058636ff1810e8dda367437812659abf40c)) - dlaparna7
- use MPI communicator instead of direct MPI calls continued - ([045f697](https://github.com/yoctoyotta1024/CLEO/commit/045f697fdd3e58b1fd1fc9f0668e28ef98abccb5)) - clara.bayley
- use MPI communicator instead of direct MPI calls continued - ([1a6b542](https://github.com/yoctoyotta1024/CLEO/commit/1a6b54228bb7f3c47a3d03e1db3efd74a1250776)) - clara.bayley
- updated to communicator including YAC dependency in CMake - ([1110a28](https://github.com/yoctoyotta1024/CLEO/commit/1110a28acb4a0a9362ff699465a2b81f265e74c3)) - clara.bayley
- move includes to header file - ([c45e31e](https://github.com/yoctoyotta1024/CLEO/commit/c45e31e2729491744ec898c119515bed36ff0028)) - clara.bayley
- use MPI communicator instead of direct MPI calls - ([f6a4bb1](https://github.com/yoctoyotta1024/CLEO/commit/f6a4bb1c1f2e5a753e4e8b4c668bb1dde0fb1707)) - clara.bayley
- move communicator into configuration library - ([868ecf4](https://github.com/yoctoyotta1024/CLEO/commit/868ecf4b800e3df326de349e2792a9d287d42efd)) - clara.bayley
- use communicator in bubble3d - ([985ac6f](https://github.com/yoctoyotta1024/CLEO/commit/985ac6f12f1a1d9c522ea3fef745e7166639f576)) - clara.bayley
- move configuration related files into seperate library from initialisation - ([d533ee6](https://github.com/yoctoyotta1024/CLEO/commit/d533ee6f5864be05b49e251ef293721e65e5d173)) - clara.bayley

- - -

## [v0.52.0](https://github.com/yoctoyotta1024/CLEO/compare/601db8338386377196e9dab747c47310c9012284..v0.52.0) - 2025-07-23
#### Bug Fixes
- compilers for levante cuda build fail type deduction - ([c3daa3c](https://github.com/yoctoyotta1024/CLEO/commit/c3daa3c997245064d9ae6af69bf5f82df9b97034)) - clara.bayley
- add tolerance to mass check - ([2c34db4](https://github.com/yoctoyotta1024/CLEO/commit/2c34db4d04947ad189c59186c7207bd771af03b9)) - clara.bayley
- error in calculation of condensed mass during condensation - ([93da4c9](https://github.com/yoctoyotta1024/CLEO/commit/93da4c9fd8fddee35fe0c8590f320224f6527e19)) - clara.bayley
- order of variable declaration - ([47c70b6](https://github.com/yoctoyotta1024/CLEO/commit/47c70b6e3596c81b1edc3f78b62714092c8a6406)) - clara.bayley
- change mass moms calculates change from previous call to monitor - ([6343802](https://github.com/yoctoyotta1024/CLEO/commit/63438020ff67eea4c07123d6a86dc2b00714ad38)) - clara.bayley
- combined distrib missing arg - ([990b6e0](https://github.com/yoctoyotta1024/CLEO/commit/990b6e050663a62597634ebe0b38446b9c451b7e)) - clara.bayley
- correct view typo in name and comment - ([664fb54](https://github.com/yoctoyotta1024/CLEO/commit/664fb54cf2575e2f9e1a6a20c48fbc27b91e56b7)) - clara.bayley
#### Features
- new monitor for precipitation - ([b89fda2](https://github.com/yoctoyotta1024/CLEO/commit/b89fda2a9bb19bea195e1993dbcd231097fb937e)) - clara.bayley
#### Miscellaneous Chores
- rename variable - ([91438d6](https://github.com/yoctoyotta1024/CLEO/commit/91438d61f9962d4a515d685cf71ef803f35ae22d)) - clara.bayley
- rename files - ([9cb2e0f](https://github.com/yoctoyotta1024/CLEO/commit/9cb2e0fcbc2b662eb3e7359bc8b0e92c7a29d32f)) - clara.bayley
- renaming variables - ([97163ec](https://github.com/yoctoyotta1024/CLEO/commit/97163ec8fbb434d7d75072aada3202414124725c)) - clara.bayley
- formatting - ([45aacbd](https://github.com/yoctoyotta1024/CLEO/commit/45aacbd44dee02ef0f4d34b080c1d8fff495999c)) - clara.bayley
- carry over new line - ([baca646](https://github.com/yoctoyotta1024/CLEO/commit/baca646d281a649cf554159e0986794bc8901baf)) - clara.bayley
- delete last modified - ([1e7b925](https://github.com/yoctoyotta1024/CLEO/commit/1e7b925aee390ce343a357a46b86e49d85959a47)) - clara.bayley
#### Refactoring
- add precip observer to python bindings - ([1e0586e](https://github.com/yoctoyotta1024/CLEO/commit/1e0586e6272aacf7a0ee945db9086c63a562d694)) - clara.bayley
- don't allow m_cond return < 0.0 - ([e8dc639](https://github.com/yoctoyotta1024/CLEO/commit/e8dc639aec2c6efbd48d02e168a071a643f78246)) - clara.bayley
- use compiler name for yacyaxtroot - ([ed368a5](https://github.com/yoctoyotta1024/CLEO/commit/ed368a5751087eb86907beb99e7835ab39f66ebd)) - clara.bayley
- add functionality for precipitation monitor - ([f4203d2](https://github.com/yoctoyotta1024/CLEO/commit/f4203d28390d5a00ce1ee8c0cb935441db24f62f)) - clara.bayley
- assert mass > 0.0 - ([d9470f4](https://github.com/yoctoyotta1024/CLEO/commit/d9470f434fe6070c55d66cbd09d72abe95d745d8)) - clara.bayley
- loosen constraint on motion monitor - ([7eebb0d](https://github.com/yoctoyotta1024/CLEO/commit/7eebb0d83f707bab2e1b4d627af704a23b0361ca)) - clara.bayley
- some initial conditions for testing - ([9d28b05](https://github.com/yoctoyotta1024/CLEO/commit/9d28b05be3635e8bf3054462aedc9defa6218ed6)) - clara.bayley
- calculate mass moments in monitor before timestepping - ([743d568](https://github.com/yoctoyotta1024/CLEO/commit/743d5685aa0602301dad191d405b1d21c6014ab4)) - clara.bayley
- before timestepping of observations has domainsupers - ([711a987](https://github.com/yoctoyotta1024/CLEO/commit/711a9870d31d4c8d04731bf45461efb813d304d2)) - clara.bayley
- monitors have before timestepping function - ([db966aa](https://github.com/yoctoyotta1024/CLEO/commit/db966aa1d68df663fe428829946ed1e320e8dcfa)) - clara.bayley
- massmoment monitors monitor cumulative change - ([2bcb37d](https://github.com/yoctoyotta1024/CLEO/commit/2bcb37db9638181268e3c5e531b5fc0701ef1b81)) - clara.bayley
- pass values not entire views for calculating mass moments - ([eb10195](https://github.com/yoctoyotta1024/CLEO/commit/eb1019597164c11d559e7c2f3a9dfc388c1c5dc0)) - clara.bayley
- allow optional tolerance to error on numconc check - ([e3e89c7](https://github.com/yoctoyotta1024/CLEO/commit/e3e89c75839a403d0c42a465cab95dc06e8e7774)) - clara.bayley
- use mpi domain decomposition in fromfile irreg - ([6a8a025](https://github.com/yoctoyotta1024/CLEO/commit/6a8a02546b125cd891d8360e2ecdcb14b299a565)) - clara.bayley
- options to run fromfile_irreg with more than one task - ([e03a200](https://github.com/yoctoyotta1024/CLEO/commit/e03a200b4e638dbbba2cffbea0b20f9c529cf33f)) - clara.bayley
- better making/deleting of files - ([f33d043](https://github.com/yoctoyotta1024/CLEO/commit/f33d043f2b717241ea964ab11f2404c95a1b5b11)) - clara.bayley
- more figure plotting params into input file args - ([601db83](https://github.com/yoctoyotta1024/CLEO/commit/601db8338386377196e9dab747c47310c9012284)) - clara.bayley

- - -

## [v0.51.0](https://github.com/yoctoyotta1024/CLEO/compare/c789c12287ca2d6ae792ef45981cbe628b0c5c6f..v0.51.0) - 2025-07-15
#### Bug Fixes
- missing includes - ([141a5bf](https://github.com/yoctoyotta1024/CLEO/commit/141a5bf9773994d1a6ee96577168d74e4015c4fc)) - clara.bayley
- typo - ([c789c12](https://github.com/yoctoyotta1024/CLEO/commit/c789c12287ca2d6ae792ef45981cbe628b0c5c6f)) - clara.bayley
#### Features
- add superdrops observer to python bindings for observer - ([c7174ee](https://github.com/yoctoyotta1024/CLEO/commit/c7174ee89ddb9185d90f2c9d71ad723c2893ce15)) - clara.bayley
- add gridbox observer to python bindings for observer - ([43cd315](https://github.com/yoctoyotta1024/CLEO/commit/43cd3150dadc7fd2f0f1f5c7bc961b8005b04566)) - clara.bayley
- add rain mass moments observer to python bindings for observer - ([002ac75](https://github.com/yoctoyotta1024/CLEO/commit/002ac7566da0df0bd77a8a3bfd62047fde0a6477)) - clara.bayley
- add mass moments observer to python bindings for observer - ([b697a32](https://github.com/yoctoyotta1024/CLEO/commit/b697a321742bf0fffb4db510ef498b5eed2d72c4)) - clara.bayley
#### Miscellaneous Chores
- formatting - ([802ad0c](https://github.com/yoctoyotta1024/CLEO/commit/802ad0c40b8653faad5b3a4c4270fd5dca0fe9c8)) - clara.bayley
#### Performance Improvements
- use nicer type - ([f61b3a9](https://github.com/yoctoyotta1024/CLEO/commit/f61b3a95b4627de8755c4db357fb2578263729e8)) - clara.bayley
#### Refactoring
- add superdrops observer to option in python binding params - ([9eae6b4](https://github.com/yoctoyotta1024/CLEO/commit/9eae6b407650921ed3e71363c9b6d202aa3a81aa)) - clara.bayley
- add gridboxes observer to option in python binding params - ([79d627a](https://github.com/yoctoyotta1024/CLEO/commit/79d627a363d5d6e0ab3fbe0abe0dec7300c9dc00)) - clara.bayley

- - -

## [v0.50.1](https://github.com/yoctoyotta1024/CLEO/compare/7368a80d9a4ae666e76720357d415cf792375fe1..v0.50.1) - 2025-07-15
#### Bug Fixes
- make operator for combining CollectDataForDataset types more specific - ([3d786a5](https://github.com/yoctoyotta1024/CLEO/commit/3d786a55dbd62724b04183edc4374eff19a55e10)) - clara.bayley
#### Refactoring
- make examples compatible with more specific operator - ([0d65eca](https://github.com/yoctoyotta1024/CLEO/commit/0d65ecadc2ee2975cfc29786590291d665d1826f)) - clara.bayley
- add totnsupers observer to bindings - ([05f7585](https://github.com/yoctoyotta1024/CLEO/commit/05f7585175572beb359bda70d14ef53d35bb5ef4)) - clara.bayley
- add more options for observers to config - ([7368a80](https://github.com/yoctoyotta1024/CLEO/commit/7368a80d9a4ae666e76720357d415cf792375fe1)) - clara.bayley

- - -

## [v0.50.0](https://github.com/yoctoyotta1024/CLEO/compare/ab34a927b4c7d3b73cde11f17262cfd3589206f3..v0.50.0) - 2025-07-15
#### Features
- config params to enable/disable different observers - ([5739351](https://github.com/yoctoyotta1024/CLEO/commit/573935151145b57f2d68e41003e74e5bb636ce83)) - clara.bayley
- SDMMethods uses observer - ([d617a18](https://github.com/yoctoyotta1024/CLEO/commit/d617a18850dbc2037ff66364e397790b4d844695)) - clara.bayley
- new bindings for zarr lib - ([e5e7117](https://github.com/yoctoyotta1024/CLEO/commit/e5e7117f3f0340f2587967cf1666421d7776f395)) - clara.bayley
#### Miscellaneous Chores
- formatting - ([ab34a92](https://github.com/yoctoyotta1024/CLEO/commit/ab34a927b4c7d3b73cde11f17262cfd3589206f3)) - clara.bayley
#### Refactoring
- option to turn off time observer in python bindings - ([6d00cb4](https://github.com/yoctoyotta1024/CLEO/commit/6d00cb47b8712e5679c291b10bd5896d982675b9)) - clara.bayley
- add option to turn off consttstep observations - ([eb4aa84](https://github.com/yoctoyotta1024/CLEO/commit/eb4aa84802357137b18b3352bd250db4a9b4e0ea)) - clara.bayley
- make python bindings example compatible with new observer - ([9688392](https://github.com/yoctoyotta1024/CLEO/commit/9688392024f0f532610ef022dc9e810c6c64d3dd)) - clara.bayley
- get_zarrbasedir accessible from python - ([706ad19](https://github.com/yoctoyotta1024/CLEO/commit/706ad1960577c973c7f0253605cc78858bd87016)) - clara.bayley
- use alias for pymicrophysical process - ([31d3e0c](https://github.com/yoctoyotta1024/CLEO/commit/31d3e0cb12c33d0be048a447b11f5b34228e2891)) - clara.bayley

- - -

## [v0.49.0](https://github.com/yoctoyotta1024/CLEO/compare/263e95a14b654d898927645e71b2f0acfb837843..v0.49.0) - 2025-07-11
#### Features
- add collisions to python bindings of SDM - ([53513ff](https://github.com/yoctoyotta1024/CLEO/commit/53513ff174c66b39cec71824bba15e428ae38c33)) - clara.bayley
#### Refactoring
- delete unwanted consts - ([263e95a](https://github.com/yoctoyotta1024/CLEO/commit/263e95a14b654d898927645e71b2f0acfb837843)) - clara.bayley

- - -

## [v0.48.0](https://github.com/yoctoyotta1024/CLEO/compare/54f23fbf192aa5ac2d2cbccc92128737f2f2ab78..v0.48.0) - 2025-07-11
#### Features
- optional parameters for setting pycleo python binding options in config - ([07dc993](https://github.com/yoctoyotta1024/CLEO/commit/07dc993a118a42cc31171a617bef81d01edcf56e)) - clara.bayley
#### Refactoring
- make terminal velocity in python bindings to superdroplet motion - ([54f23fb](https://github.com/yoctoyotta1024/CLEO/commit/54f23fbf192aa5ac2d2cbccc92128737f2f2ab78)) - clara.bayley

- - -

## [v0.47.0](https://github.com/yoctoyotta1024/CLEO/compare/18cac2f50cfbd54c447138ec36f13fb742474182..v0.47.0) - 2025-07-10
#### Bug Fixes
- after superdroplet motion condensate in each state must be recalculated - ([b572440](https://github.com/yoctoyotta1024/CLEO/commit/b572440c016636dbbdb9cb0bb8ecdab5504273c0)) - clara.bayley
#### Features
- new functions to get superdroplet mass without solute - ([18cac2f](https://github.com/yoctoyotta1024/CLEO/commit/18cac2f50cfbd54c447138ec36f13fb742474182)) - clara.bayley

- - -

## [v0.46.0](https://github.com/yoctoyotta1024/CLEO/compare/e315c7e0ee53b2681bdeb7fd6529b25b6aab688e..v0.46.0) - 2025-07-10
#### Features
- numpy dynamics provides winds fields - ([e315c7e](https://github.com/yoctoyotta1024/CLEO/commit/e315c7e0ee53b2681bdeb7fd6529b25b6aab688e)) - clara.bayley

- - -

## [v0.45.0](https://github.com/yoctoyotta1024/CLEO/compare/e7eae4a5db23a7a818820d3f72c637ec30ea41b6..v0.45.0) - 2025-07-01
#### Bug Fixes
- make example compatible with new sdmmethods python bindings - ([6509350](https://github.com/yoctoyotta1024/CLEO/commit/65093503be51f915df8db688a39c7d1722404bcc)) - clara.bayley
#### Continuous Integration
- clean up mamba environment - ([e7eae4a](https://github.com/yoctoyotta1024/CLEO/commit/e7eae4a5db23a7a818820d3f72c637ec30ea41b6)) - clara.bayley
#### Features
- add superdroplet motion to SDMMethods bindings - ([6633e64](https://github.com/yoctoyotta1024/CLEO/commit/6633e6447837a84b59c3ac10725acf6aa72b909a)) - clara.bayley
#### Miscellaneous Chores
- renaming - ([f7b7995](https://github.com/yoctoyotta1024/CLEO/commit/f7b799550563b4243d9e390c1a945e4d7775bc15)) - clara.bayley
#### Performance Improvements
- note in function description - ([984274b](https://github.com/yoctoyotta1024/CLEO/commit/984274be803312910b32a0484145049ef8a78e9d)) - clara.bayley
#### Refactoring
- show option of not using motion in SDM bindings example - ([b416e6a](https://github.com/yoctoyotta1024/CLEO/commit/b416e6af07ff3014eb0167ab29e9855dbdfc3106)) - clara.bayley
- add callout at end of creating microphysics bindings - ([079184b](https://github.com/yoctoyotta1024/CLEO/commit/079184b74153617b6383820149dac3c64f9a16f5)) - clara.bayley
- special case for maximum interval or predcorr motion - ([970c5fb](https://github.com/yoctoyotta1024/CLEO/commit/970c5fbcdc9775a5b85f894c5da7bf6ce85dd422)) - clara.bayley
- add option to turn off motion in predcorr motion bindings - ([490d337](https://github.com/yoctoyotta1024/CLEO/commit/490d3373cd6c7d7223079fde9fdc0096ffaf5743)) - clara.bayley
- add patches to gitignore - ([538abc4](https://github.com/yoctoyotta1024/CLEO/commit/538abc4f53b1236c622ab396c17438526888f27e)) - clara.bayley

- - -

## [v0.44.4](https://github.com/yoctoyotta1024/CLEO/compare/a804686c5fe7d1a83303158107544693054aa432..v0.44.4) - 2025-06-30
#### Bug Fixes
- missing MPI_INCLUDE_PATH - ([bfbd9a1](https://github.com/yoctoyotta1024/CLEO/commit/bfbd9a15c4e71d26dae74acb18fd978fc2729a1a)) - clara.bayley
- only use C part of MPI - ([b918c51](https://github.com/yoctoyotta1024/CLEO/commit/b918c517ef0036bb7a529d4b3119e5f559229b18)) - clara.bayley
#### Refactoring
- C is also language of cleo (due to MPI) - ([5e61d2b](https://github.com/yoctoyotta1024/CLEO/commit/5e61d2b1cd25af91185e2500ef7815525a20fd89)) - clara.bayley
- make MPI requirement more explicit - ([b9e5ffa](https://github.com/yoctoyotta1024/CLEO/commit/b9e5ffa58b4a8498b154d5238d5fe133b2176317)) - clara.bayley
- package list after apt-get for debugging - ([37205a5](https://github.com/yoctoyotta1024/CLEO/commit/37205a5da9dbe57d94997d96a9f0b1882eaa4e09)) - clara.bayley
- update pre-commit - ([a804686](https://github.com/yoctoyotta1024/CLEO/commit/a804686c5fe7d1a83303158107544693054aa432)) - clara.bayley

- - -

## [v0.44.3](https://github.com/yoctoyotta1024/CLEO/compare/88166164197cf06f0cda37ea463dfe49cf0385e1..v0.44.3) - 2025-06-27
#### Bug Fixes
- no longer need finalize in example - ([77a5029](https://github.com/yoctoyotta1024/CLEO/commit/77a5029fa44b1751316d0a7fe49a9d932f2076af)) - clara.bayley
- construct arrays by reference not copy - ([8816616](https://github.com/yoctoyotta1024/CLEO/commit/88166164197cf06f0cda37ea463dfe49cf0385e1)) - clara.bayley

- - -

## [v0.44.2](https://github.com/yoctoyotta1024/CLEO/compare/c1ab081fb2a53556b85a0389de8af438c2250161..v0.44.2) - 2025-06-26
#### Bug Fixes
- prevent multiple kokkos init/finalize in python bindings with at exit call - ([34ac7af](https://github.com/yoctoyotta1024/CLEO/commit/34ac7af6f26a25d11b35c09b8a47b58545cfdff3)) - clara.bayley
#### Documentation
- update YAC requirements information - ([a64cda0](https://github.com/yoctoyotta1024/CLEO/commit/a64cda0cac4420e1d12acb4bbf4bc7e779eab069)) - clara.bayley
#### Refactoring
- python bindings example uses new generalised SDMMethods - ([e5ac1dc](https://github.com/yoctoyotta1024/CLEO/commit/e5ac1dcc5323861fe145ca7f8fb6245e0c27955e)) - clara.bayley
- binding for combined null and condensation microphysical process - ([363ed08](https://github.com/yoctoyotta1024/CLEO/commit/363ed084f9533d25f390952de82bf912ccdca1ca)) - clara.bayley
- generalise sdm methods bindings - ([bf82ca3](https://github.com/yoctoyotta1024/CLEO/commit/bf82ca344dcf17c66e770e251f53b02a46863c2e)) - clara.bayley
- python bound function to return a combination of null and condensation microphysics - ([f3474dd](https://github.com/yoctoyotta1024/CLEO/commit/f3474dd9a9621eaf505734fb54f029d5bfa53a8a)) - clara.bayley
- add sdm methods bindings for condensation-only - ([8890be0](https://github.com/yoctoyotta1024/CLEO/commit/8890be0fc6b8baf049a2fe35823518cfea7d0552)) - clara.bayley
- special case for maximum interval of microphysics - ([753b32e](https://github.com/yoctoyotta1024/CLEO/commit/753b32eb0373b52ff56ccf57f23f6a39c250b40c)) - clara.bayley
- add guard on kokkos initialise - ([9753575](https://github.com/yoctoyotta1024/CLEO/commit/97535751ffdf14bffa032545d4ec41da25c39851)) - clara.bayley
- module not spack to load openmpi and use newer intel compiler - ([c1ab081](https://github.com/yoctoyotta1024/CLEO/commit/c1ab081fb2a53556b85a0389de8af438c2250161)) - clara.bayley

- - -

## [v0.44.1](https://github.com/yoctoyotta1024/CLEO/compare/636db598409bf012ff1c50b506efc8dd221e7a2e..v0.44.1) - 2025-06-23
#### Bug Fixes
- zarr library does not depend on cartesian decomposition - ([a6eb12a](https://github.com/yoctoyotta1024/CLEO/commit/a6eb12ac1ee0ce4ff32587c32f5ae8b066d1374f)) - clara.bayley
- zarr lib depends on cartesiandomain - ([dc18395](https://github.com/yoctoyotta1024/CLEO/commit/dc18395f9a38f6097242390169b12fc1fcde5126)) - clara.bayley
- use gcc compiler in run examples - ([3499eb9](https://github.com/yoctoyotta1024/CLEO/commit/3499eb9e35c37c86a698f0549807823c1562485a)) - clara.bayley
- bubble requires two mpi tasks in SLURM - ([f702f7f](https://github.com/yoctoyotta1024/CLEO/commit/f702f7f77cae03300495f7de0b3c8476768b4e33)) - clara.bayley
- Fixed a compiler warning related error (fallthrough error) - ([636db59](https://github.com/yoctoyotta1024/CLEO/commit/636db598409bf012ff1c50b506efc8dd221e7a2e)) - clara.bayley
#### Continuous Integration
- all examples not need yaxt/yac in build - ([284af75](https://github.com/yoctoyotta1024/CLEO/commit/284af7520cc30f07343ffcd569c8f67030037ccd)) - clara.bayley
#### Miscellaneous Chores
- rename Dataset -> Simple or Collective Dataset - ([cac0dbf](https://github.com/yoctoyotta1024/CLEO/commit/cac0dbf323c7e38128c2d9cb3a31dc190dbe3ca3)) - clara.bayley
- add todo - ([feb4b49](https://github.com/yoctoyotta1024/CLEO/commit/feb4b49d34f50218748e2dc2a7ba24409df3922a)) - clara.bayley
#### Performance Improvements
- remove unwanted comment - ([bc00384](https://github.com/yoctoyotta1024/CLEO/commit/bc00384b73e8eb22b36c65b9772349ece71a82a3)) - clara.bayley
#### Refactoring
- generalise operator to combine two CollectDataForDataset types - ([e80fde8](https://github.com/yoctoyotta1024/CLEO/commit/e80fde842154fb3212e22f3e3d7ec50ca9ca978b)) - clara.bayley
- make examples compatible with templated dataset - ([ec19973](https://github.com/yoctoyotta1024/CLEO/commit/ec19973dde412b08d5bdbd0ca424d0087b692bdf)) - clara.bayley
- template over dataset - ([4bc7cdd](https://github.com/yoctoyotta1024/CLEO/commit/4bc7cdde00fd59386293130f74f0f569209f3f29)) - clara.bayley
- remove guard on collective dataset - ([69c70f3](https://github.com/yoctoyotta1024/CLEO/commit/69c70f353d646e698cc50c93c496e0c422513d40)) - clara.bayley
- fix sbatch tasks and nthreads for bubble test case - ([ee350a4](https://github.com/yoctoyotta1024/CLEO/commit/ee350a4113865d3d3acc2a8a7e9b5e9527fa8282)) - clara.bayley
- make pycleo compatible with new configuration library - ([a343c3f](https://github.com/yoctoyotta1024/CLEO/commit/a343c3f751c18d20d9d9f98d68d40cf562141c28)) - clara.bayley
- move configuration related files into seperate library from initialisation - ([c663c30](https://github.com/yoctoyotta1024/CLEO/commit/c663c30bd1eba2819148e497fbec45d14b7e8713)) - clara.bayley
- change order of cmake building - ([2dbca64](https://github.com/yoctoyotta1024/CLEO/commit/2dbca64753fc9324a53831bfe20b44bded688f61)) - clara.bayley
- generalise yac installation to allow intel compiler on Levante - ([711714c](https://github.com/yoctoyotta1024/CLEO/commit/711714c8bc72fa4f8365b0b8fdb1b4ed4bd88211)) - clara.bayley
- delete redundant enableyacpython flag - ([72e4577](https://github.com/yoctoyotta1024/CLEO/commit/72e4577034a2d3c8614549a791a97797f05bd86d)) - clara.bayley
- make building yac an essential requirement of CLEO build scripts - ([b61c1bb](https://github.com/yoctoyotta1024/CLEO/commit/b61c1bb19e3060ff083178358d2fbf87b70e437a)) - clara.bayley
- enableyac -> enable_yacpython flag renaming - ([8883c60](https://github.com/yoctoyotta1024/CLEO/commit/8883c6085e06b46b71f14e4d158051c90f98a487)) - clara.bayley
- long time for python bindings example - ([dbbfc71](https://github.com/yoctoyotta1024/CLEO/commit/dbbfc71d9447fa9ba2849c51b9a5fdc7158a4524)) - clara.bayley

- - -

## [v0.44.0](https://github.com/yoctoyotta1024/CLEO/compare/3b38b2c1c6665568cb10eb08d48130a06796d2d6..v0.44.0) - 2025-06-12
#### Bug Fixes
- coupldyn_numpy is submodule of pycleo - ([a0c42bb](https://github.com/yoctoyotta1024/CLEO/commit/a0c42bb4f85597b6342132367d72e55455882bc8)) - clara.bayley
#### Features
- python class for thermodynamics of example - ([9dc56f3](https://github.com/yoctoyotta1024/CLEO/commit/9dc56f3ded58362a2fec8d22b30933332e1ca869)) - clara.bayley
- new library for numpy arrays coupled dynamics - ([439289e](https://github.com/yoctoyotta1024/CLEO/commit/439289e2c1b727d26e2a534296b32a5ed8242384)) - clara.bayley
#### Miscellaneous Chores
- renaming config conflicting variables - ([42d4cff](https://github.com/yoctoyotta1024/CLEO/commit/42d4cff787356cf4b1706c18f2d8a2fe3a19b155)) - clara.bayley
#### Performance Improvements
- no inline in macro - ([cc7ae0d](https://github.com/yoctoyotta1024/CLEO/commit/cc7ae0d0d8d9a4f6d25403a33a66704c001a487b)) - clara.bayley
#### Refactoring
- use coupldyn_numpy submodule in python_bindings example - ([de975a9](https://github.com/yoctoyotta1024/CLEO/commit/de975a95d5224b9bf3c7a2d081cd0fa6aad0f48c)) - clara.bayley
- use thermodynamics in python bindings example - ([91e12e5](https://github.com/yoctoyotta1024/CLEO/commit/91e12e599f94057e3314d5c0096f90840e9c3557)) - clara.bayley
- parallelise numpy comms send/receive - ([bfeff8e](https://github.com/yoctoyotta1024/CLEO/commit/bfeff8ead50997d83862a805ba26c88b3bf7f1ca)) - clara.bayley
- bindings for time to model timestep conversion - ([01ca4f2](https://github.com/yoctoyotta1024/CLEO/commit/01ca4f28ba70ce6aefe93b6daf14c75b955e97ff)) - clara.bayley
- reduce number of gridboxes - ([038f858](https://github.com/yoctoyotta1024/CLEO/commit/038f858a1e502341873a3cb674aa050f9084377c)) - clara.bayley
- delete unused thermofiles coupled dynamics - ([0751f80](https://github.com/yoctoyotta1024/CLEO/commit/0751f80a546d217b4f27028604939ecdcfacf940)) - clara.bayley
- use cleo config struct in intialisation of cleo not python config - ([b7fdde4](https://github.com/yoctoyotta1024/CLEO/commit/b7fdde49ee44e2bddbb9dd93808111cceae8dd5b)) - clara.bayley
- include more getters in config bindings - ([3b38b2c](https://github.com/yoctoyotta1024/CLEO/commit/3b38b2c1c6665568cb10eb08d48130a06796d2d6)) - clara.bayley

- - -

## [v0.43.0](https://github.com/yoctoyotta1024/CLEO/compare/0a032e280dcee5934cfa2430884569131fa27875..v0.43.0) - 2025-06-12
#### Features
- first bindings for gridboxes - ([6480b59](https://github.com/yoctoyotta1024/CLEO/commit/6480b591fe6dac629b2df42cf4dd00ef1d30a27e)) - clara.bayley
- first bindings for superdroplets - ([085d86c](https://github.com/yoctoyotta1024/CLEO/commit/085d86c956a9d82142b3698c769ae252961a886a)) - clara.bayley
- new python bindings for initialisation/configuration - ([90bd3fc](https://github.com/yoctoyotta1024/CLEO/commit/90bd3fcf17463d2ada5180f13fb2de92a6f24188)) - clara.bayley
- first bindings for boundary conditions and movesupersindomain - ([21b595a](https://github.com/yoctoyotta1024/CLEO/commit/21b595ad739d398ab20a761e4f84344df7b183e5)) - clara.bayley
- first bindings for cartesian transport - ([59ce95c](https://github.com/yoctoyotta1024/CLEO/commit/59ce95cb12df1a017d30dd86f99788b1a1c569e6)) - clara.bayley
- create first bindings for motion and microphysics - ([9eb782a](https://github.com/yoctoyotta1024/CLEO/commit/9eb782a496c48c8e10d06f1b8c4c578708a2bb36)) - clara.bayley
- create first binding for cartesian maps - ([be74b04](https://github.com/yoctoyotta1024/CLEO/commit/be74b04b42c3613c1121412d6a4041adfc16b9c6)) - clara.bayley
- create first bindings for observers - ([57cdc4e](https://github.com/yoctoyotta1024/CLEO/commit/57cdc4ebb248d028ce41c63aae08869640e40fdc)) - clara.bayley
- create first bindings for SDMMethods - ([0a032e2](https://github.com/yoctoyotta1024/CLEO/commit/0a032e280dcee5934cfa2430884569131fa27875)) - clara.bayley
#### Miscellaneous Chores
- renaming and formatting - ([b9a81c5](https://github.com/yoctoyotta1024/CLEO/commit/b9a81c5bb6d8520a617fe6b885050ccdd9aa9956)) - clara.bayley
- add placeholder notes on rest of objects to create - ([0dfff04](https://github.com/yoctoyotta1024/CLEO/commit/0dfff0498f1a9ceaf39cd9d11dfd1953174674b4)) - clara.bayley
#### Refactoring
- create SDMMethods in python bindings example - ([85c2a42](https://github.com/yoctoyotta1024/CLEO/commit/85c2a42ecf6628cfe5eff64dcd014bf98a05826a)) - clara.bayley
- add bindings to timestep functions called by timestep_cleo - ([223ab55](https://github.com/yoctoyotta1024/CLEO/commit/223ab554f3d865f15f99006ca84fb128b33e8707)) - clara.bayley
- add sdm timestepping routines to sdmmethods bindings - ([2ed1589](https://github.com/yoctoyotta1024/CLEO/commit/2ed158993c5a7c102d51f8b90e6263fdd3f21bde)) - clara.bayley
- add access to gbxmaps from SDMMethods - ([c3a4fd8](https://github.com/yoctoyotta1024/CLEO/commit/c3a4fd8db086e5cf173c98822af5114f0731d04a)) - clara.bayley
- add function signature to cartesian maps - ([85375e5](https://github.com/yoctoyotta1024/CLEO/commit/85375e51d527ca2a325d9add554653c594d033c7)) - clara.bayley
- kokkos init takes config - ([8792764](https://github.com/yoctoyotta1024/CLEO/commit/87927643ac889caac8577053755ae33053f5a9c4)) - clara.bayley
- kokkos init and finalise via pycleo - ([03279f6](https://github.com/yoctoyotta1024/CLEO/commit/03279f657ffc90dfa3a1002f78104749dbba36b5)) - clara.bayley

- - -

## [v0.42.0](https://github.com/yoctoyotta1024/CLEO/compare/17ffe2acf119fde7ac55ed2f87132a0429c34a37..v0.42.0) - 2025-06-11
#### Bug Fixes
- add archive library destination to libs targets - ([0b07ff4](https://github.com/yoctoyotta1024/CLEO/commit/0b07ff4bbcb52007242f60d7b70905a3fc913b3a)) - clara.bayley
#### Documentation
- add pybind11 dependency description - ([34514d0](https://github.com/yoctoyotta1024/CLEO/commit/34514d0c154b8d9533447fec2f56af3eabf5acb0)) - clara.bayley
#### Features
- add new example for testing python bindings - ([bfce784](https://github.com/yoctoyotta1024/CLEO/commit/bfce78478f1819f0f95d822f4623b74dd62c2ebc)) - clara.bayley
- new flag to not build python bindings - ([b8f3ea7](https://github.com/yoctoyotta1024/CLEO/commit/b8f3ea7f237339ad1388e4aa9dffc1bd43f25498)) - clara.bayley
- new library for CLEO's python bindings - ([732c77c](https://github.com/yoctoyotta1024/CLEO/commit/732c77cd83e543bc3e28ef77176a6966a0c83511)) - clara.bayley
#### Performance Improvements
- split long lines over multiple - ([2142890](https://github.com/yoctoyotta1024/CLEO/commit/21428902ea59b72a83cef8d9e33f4cb601be2fe9)) - clara.bayley
#### Refactoring
- add option to specify python version for python bindings via cmake - ([4223ea0](https://github.com/yoctoyotta1024/CLEO/commit/4223ea075c8ad9cbd40e5820fd8276985b5547e5)) - clara.bayley
- move next_couplstep function into sdmmethods - ([17ffe2a](https://github.com/yoctoyotta1024/CLEO/commit/17ffe2acf119fde7ac55ed2f87132a0429c34a37)) - clara.bayley

- - -

## [v0.41.2](https://github.com/yoctoyotta1024/CLEO/compare/33b8848188cdacccfb958aac4a40b00e594cc5f2..v0.41.2) - 2025-06-10
#### Bug Fixes
- fix order of gridbox sizes set in cartesian decompositon - ([33b8848](https://github.com/yoctoyotta1024/CLEO/commit/33b8848188cdacccfb958aac4a40b00e594cc5f2)) - clara.bayley

- - -

## [v0.41.1](https://github.com/yoctoyotta1024/CLEO/compare/5afbfe2fba4c4d031642e7608d40021bf61a274d..v0.41.1) - 2025-06-04
#### Bug Fixes
- plotting of 2d motion - ([3cb3537](https://github.com/yoctoyotta1024/CLEO/commit/3cb353765acda16faeb60ae300546b6ef2470c5b)) - clara.bayley
- plotting of ragged data when data not available - ([b89f674](https://github.com/yoctoyotta1024/CLEO/commit/b89f67456cc6bf980c146718342c5fce31c0773e)) - clara.bayley
#### Refactoring
- add option to detach time from superdroplets - ([e6d2d67](https://github.com/yoctoyotta1024/CLEO/commit/e6d2d67194319ea8a50c18afe1fc64603308065b)) - clara.bayley
- make examples compatible with new api - ([5afbfe2](https://github.com/yoctoyotta1024/CLEO/commit/5afbfe2fba4c4d031642e7608d40021bf61a274d)) - clara.bayley

- - -

## [v0.41.0](https://github.com/yoctoyotta1024/CLEO/compare/1bc7564218e7da23f6fee626c839d1893aabc1e1..v0.41.0) - 2025-06-04
#### Features
- new superdrops module for handing ragged superdroplet arrays - ([9f0b2c8](https://github.com/yoctoyotta1024/CLEO/commit/9f0b2c8ebe5571e5abd8ba3653244931daae7b1b)) - clara.bayley
#### Miscellaneous Chores
- formatting - ([edb0e4d](https://github.com/yoctoyotta1024/CLEO/commit/edb0e4d92f3a0bda4e1ee6ad061450db6c68e51b)) - clara.bayley
#### Refactoring
- add function for selecting specific times of superdrop data - ([6882963](https://github.com/yoctoyotta1024/CLEO/commit/688296384651d72815566c965c0f8d3b716644a3)) - clara.bayley
- add option to attach time to superdroplets - ([f49d1f5](https://github.com/yoctoyotta1024/CLEO/commit/f49d1f5c39d49e29a5d54ffda04d027d1db736b7)) - clara.bayley
- add superdrop sampling functions - ([d1cabd2](https://github.com/yoctoyotta1024/CLEO/commit/d1cabd23f93aae313f1bce5d239c67b669483d77)) - clara.bayley
- add depreciation warnings - ([289e3fe](https://github.com/yoctoyotta1024/CLEO/commit/289e3feba2263b43b3ae28cc89b7b5f0da9f6e8d)) - clara.bayley
- move ensembzarr out of pySD into examples - ([7efb7c4](https://github.com/yoctoyotta1024/CLEO/commit/7efb7c417a237eb7d688a19dd42de02ce14637f6)) - clara.bayley
- better expression of supersdata class - ([a92d079](https://github.com/yoctoyotta1024/CLEO/commit/a92d0790ca14ea0c94c7a92f374cf88003f44227)) - clara.bayley
- a test setup with all superdrop observers - ([1bc7564](https://github.com/yoctoyotta1024/CLEO/commit/1bc7564218e7da23f6fee626c839d1893aabc1e1)) - clara.bayley

- - -

## [v0.40.0](https://github.com/yoctoyotta1024/CLEO/compare/29a1591c5c7142307475c5587b028c240e5c86dc..v0.40.0) - 2025-05-29
#### Bug Fixes
- fix superdroplet plotting when domain is smaller than 100km - ([0d11ffe](https://github.com/yoctoyotta1024/CLEO/commit/0d11ffe90d643e7a3d4f38168f2c4e61e86242a2)) - clara.bayley
#### Features
- new script for plotting bubble - ([b2d57d1](https://github.com/yoctoyotta1024/CLEO/commit/b2d57d10c5c05d16cf4c07f0ef0e8c0eb4bb0e25)) - clara.bayley
#### Refactoring
- export yacyaxt root if running example with yac - ([e0c1959](https://github.com/yoctoyotta1024/CLEO/commit/e0c1959cc10d3005e4daa868c6d03c88486cf967)) - clara.bayley
- use gcc compiler when enabled yac in example - ([b096fa3](https://github.com/yoctoyotta1024/CLEO/commit/b096fa3051ddfc362f825553a72146a8c6d85582)) - clara.bayley
- remove unnecesary parts of tmp_working_bubble script - ([8595efd](https://github.com/yoctoyotta1024/CLEO/commit/8595efd3e15f35d6c9bedbdf26c81aa0f8d791f9)) - clara.bayley
- use cleoenv python to run bubble - ([6c645ed](https://github.com/yoctoyotta1024/CLEO/commit/6c645ed7dcdef54ef6062f89820a74574ec59c92)) - clara.bayley
- update bubble script to run and plot bubble - ([a3d31d0](https://github.com/yoctoyotta1024/CLEO/commit/a3d31d07de86071b601eeec1d294db9d9e7fc173)) - clara.bayley
- read config from yac_bubble_data_reader - ([05b24fa](https://github.com/yoctoyotta1024/CLEO/commit/05b24fa52709549aae90f3e981128b1770ac342b)) - clara.bayley
- move icon yac init parameters into yaml config file - ([66080ef](https://github.com/yoctoyotta1024/CLEO/commit/66080ef6d616f1cb29fe6c282127cd2f2602d631)) - clara.bayley
- add alternative bubble plot - ([d33e7ff](https://github.com/yoctoyotta1024/CLEO/commit/d33e7ffb2de0087db3e034919a49b06eedc3d2a9)) - clara.bayley
- add more superdroplet attribute observers - ([4c66d8e](https://github.com/yoctoyotta1024/CLEO/commit/4c66d8e79adbcce3e2bbf4e0dbcaee53933f01ce)) - clara.bayley
- adapt cleo domain for bubble to crop inside central portion of icon domain - ([770d369](https://github.com/yoctoyotta1024/CLEO/commit/770d369dfd602188db66515917d97ef84ce99031)) - clara.bayley
- adapt cleo domain for bubble to match entire icon domain - ([5056765](https://github.com/yoctoyotta1024/CLEO/commit/5056765048a40d75327e41ad3de5398af4bc966b)) - clara.bayley
- add yacyaxt root export to compile/run cleo bash in case yac enabled - ([29a1591](https://github.com/yoctoyotta1024/CLEO/commit/29a1591c5c7142307475c5587b028c240e5c86dc)) - clara.bayley

- - -

## [v0.39.7](https://github.com/yoctoyotta1024/CLEO/compare/dbec7a4c7ea667b5241b1016a3c29f9fb9727bcd..v0.39.7) - 2025-04-19
#### Bug Fixes
- fix major bug in calculation of collision probability - ([dbec7a4](https://github.com/yoctoyotta1024/CLEO/commit/dbec7a4c7ea667b5241b1016a3c29f9fb9727bcd)) - clara.bayley

- - -

## [v0.39.6](https://github.com/yoctoyotta1024/CLEO/compare/ea79f2a57af61c360e3af46091a5971b70c0b668..v0.39.6) - 2025-04-17
#### Bug Fixes
- fix major bug in calculation of collision probability - ([ea79f2a](https://github.com/yoctoyotta1024/CLEO/commit/ea79f2a57af61c360e3af46091a5971b70c0b668)) - clara.bayley
#### Documentation
- remove no longer relevant statement - ([eb2bce7](https://github.com/yoctoyotta1024/CLEO/commit/eb2bce7a06d014f3705bb44336ada7016c440f03)) - clara.bayley
#### Refactoring
- initial conditions as in Shima et al. 2009 - ([ef16652](https://github.com/yoctoyotta1024/CLEO/commit/ef166525726af75bfaa89bcc170d3ec0c1b8d579)) - clara.bayley

- - -

## [v0.39.5](https://github.com/yoctoyotta1024/CLEO/compare/736fbcbe88438e642b358a38915a28c69970a683..v0.39.5) - 2025-04-17
#### Bug Fixes
- error in Long 1974 collision efficieny git status - ([3643b33](https://github.com/yoctoyotta1024/CLEO/commit/3643b333c3e5f298562b06dc66f69e600024056d)) - clara.bayley
#### Refactoring
- return lines not axes from figure - ([736fbcb](https://github.com/yoctoyotta1024/CLEO/commit/736fbcbe88438e642b358a38915a28c69970a683)) - clara.bayley

- - -

## [v0.39.4](https://github.com/yoctoyotta1024/CLEO/compare/25acc999a08780bbc2ee02a395bbfa156f50bb18..v0.39.4) - 2025-04-16
#### Bug Fixes
- 525da8f8c8b9c0732b97175b1b4351b5bb7ec276 need mpi at runtime when using yac - ([4d11a8a](https://github.com/yoctoyotta1024/CLEO/commit/4d11a8ac1b4f0a33780920e4ae718d39ad2d67c8)) - clara.bayley
#### Refactoring
- revert 37c296a4fe937281f7dd95526ed76d19edcbadb7 and add requirements - ([f7b513b](https://github.com/yoctoyotta1024/CLEO/commit/f7b513b2eff96d8ef74f3fa69f90ba2b16b3aa13)) - clara.bayley
- use python given as argument to create YAC python bindings - ([25acc99](https://github.com/yoctoyotta1024/CLEO/commit/25acc999a08780bbc2ee02a395bbfa156f50bb18)) - clara.bayley

- - -

## [v0.39.3](https://github.com/yoctoyotta1024/CLEO/compare/a9dd722d8b1b24b980a851e555368e0fe4ce80be..v0.39.3) - 2025-04-16
#### Bug Fixes
- need mpi4py in using yac at runtime - ([525da8f](https://github.com/yoctoyotta1024/CLEO/commit/525da8f8c8b9c0732b97175b1b4351b5bb7ec276)) - clara.bayley
#### Refactoring
- remove spack packages from yac runtime settings - ([17a5dc5](https://github.com/yoctoyotta1024/CLEO/commit/17a5dc521a10ef5693a0a15b3d0b4fdcd9a1be8d)) - clara.bayley
- lower python version to match than used to make python bindings on levante - ([37c296a](https://github.com/yoctoyotta1024/CLEO/commit/37c296a4fe937281f7dd95526ed76d19edcbadb7)) - clara.bayley
- use levante_packages bash in yac installation - ([a9dd722](https://github.com/yoctoyotta1024/CLEO/commit/a9dd722d8b1b24b980a851e555368e0fe4ce80be)) - clara.bayley

- - -

## [v0.39.2](https://github.com/yoctoyotta1024/CLEO/compare/ff2accbdbc00d2884d9597ba8702896319b69945..v0.39.2) - 2025-04-11
#### Bug Fixes
- update acyronym - ([ff2accb](https://github.com/yoctoyotta1024/CLEO/commit/ff2accbdbc00d2884d9597ba8702896319b69945)) - clara.bayley

- - -

## [v0.39.1](https://github.com/yoctoyotta1024/CLEO/compare/f5c01a097ad62b1a5544bc19b1931dc95b0af24a..v0.39.1) - 2025-04-11
#### Bug Fixes
- use relative path from current script in bash directories - ([c85b4e9](https://github.com/yoctoyotta1024/CLEO/commit/c85b4e98ec11ed07478e215c438c7d6ec8b30626)) - clara.bayley
#### Refactoring
- allow no executables to be compiled - ([1167c0e](https://github.com/yoctoyotta1024/CLEO/commit/1167c0eb9cedc3502bd2acd631480d8bf732a667)) - clara.bayley
- remove mail user from SLURM jobs - ([f5c01a0](https://github.com/yoctoyotta1024/CLEO/commit/f5c01a097ad62b1a5544bc19b1931dc95b0af24a)) - clara.bayley

- - -

## [v0.39.0](https://github.com/yoctoyotta1024/CLEO/compare/57b2f11b3c1a44bd30936477c463a28061aec4bf..v0.39.0) - 2025-03-26
#### Bug Fixes
- remove conflicting black and ruff python formatting - ([7adb597](https://github.com/yoctoyotta1024/CLEO/commit/7adb5976a5aac9c174e042984acb9668b1ad1970)) - clara.bayley
#### Features
- split thermodynamics generation into thermo and wind fields seperately - ([57b2f11](https://github.com/yoctoyotta1024/CLEO/commit/57b2f11b3c1a44bd30936477c463a28061aec4bf)) - clara.bayley
#### Refactoring
- use threads for constthermo2d and in speedtest builds - ([c0f4043](https://github.com/yoctoyotta1024/CLEO/commit/c0f40435c2ceaca1516aeea35efe6e9b81abe552)) - clara.bayley
- make examples compatible with thermogen changes - ([909f471](https://github.com/yoctoyotta1024/CLEO/commit/909f471e4a18772c2b0f685c5517e7f02e607fce)) - clara.bayley

- - -

## [v0.38.3](https://github.com/yoctoyotta1024/CLEO/compare/077501a990f4a7a06e0755a05bedfda095529784..v0.38.3) - 2025-03-25
#### Bug Fixes
- fail-safe way to use modules in bash scripts - ([077501a](https://github.com/yoctoyotta1024/CLEO/commit/077501a990f4a7a06e0755a05bedfda095529784)) - clara.bayley

- - -

## [v0.38.2](https://github.com/yoctoyotta1024/CLEO/compare/b17c906d030eabac61421e979bb8d4c105603444..v0.38.2) - 2025-03-24
#### Bug Fixes
- typo - ([b17c906](https://github.com/yoctoyotta1024/CLEO/commit/b17c906d030eabac61421e979bb8d4c105603444)) - clara.bayley
#### Documentation
- update info on examples - ([4588d2c](https://github.com/yoctoyotta1024/CLEO/commit/4588d2ce88d25d7c28791c1f3c7e7b1350f94651)) - clara.bayley
- include more information in the quickstart - ([bbf0cfd](https://github.com/yoctoyotta1024/CLEO/commit/bbf0cfdab9126b425719ce0fc75248a624765ea0)) - clara.bayley
- update requirements - ([cac5301](https://github.com/yoctoyotta1024/CLEO/commit/cac5301147c81ad783640d7f6508164471f4ecfa)) - clara.bayley
- add title - ([7ceb73a](https://github.com/yoctoyotta1024/CLEO/commit/7ceb73ac63a2330cde88ab2c94c4e5b15915a608)) - clara.bayley
- fix doxstring errors - ([5a02ed9](https://github.com/yoctoyotta1024/CLEO/commit/5a02ed9cf9299c686b44dc7f673a9e1a39558b8e)) - clara.bayley
- note on installing mpi4py on levante - ([fa4d8f4](https://github.com/yoctoyotta1024/CLEO/commit/fa4d8f4fa4943bffaf1c11f58dc1a041ed69c355)) - clara.bayley
- correct mamba/conda - ([0911c34](https://github.com/yoctoyotta1024/CLEO/commit/0911c34f901d5c29f030292fa750c99c1b27e180)) - clara.bayley
#### Performance Improvements
- two commands in one - ([fd8ea03](https://github.com/yoctoyotta1024/CLEO/commit/fd8ea03e500a3b76bb3853812ef515af3de69c26)) - clara.bayley
#### Refactoring
- cleaner env creation - ([b3f96a1](https://github.com/yoctoyotta1024/CLEO/commit/b3f96a1567729dfafb926313b7e527ad6f1b8851)) - clara.bayley

- - -

## [v0.38.1](https://github.com/yoctoyotta1024/CLEO/compare/107f77c58aa94206f3ba90a515f8927aec8cb980..v0.38.1) - 2025-03-24
#### Bug Fixes
- update openmpi package for levante when usign intel compiler - ([107f77c](https://github.com/yoctoyotta1024/CLEO/commit/107f77c58aa94206f3ba90a515f8927aec8cb980)) - clara.bayley

- - -

## [v0.38.0](https://github.com/yoctoyotta1024/CLEO/compare/0fe36e7ee4d460a91b8ca8ae46b1cf6a11cda008..v0.38.0) - 2025-03-21
#### Features
- update version number to current v0.38.0 - ([383ae3c](https://github.com/yoctoyotta1024/CLEO/commit/383ae3c0a7bb4c7fbb637afff7fcbdfbe8b08131)) - clara.bayley
#### Performance Improvements
- remove redundant variable - ([445a6d9](https://github.com/yoctoyotta1024/CLEO/commit/445a6d9845026abc898244b38529504f83a9f0a5)) - clara.bayley
#### Refactoring
- add option to color 2d motion plot - ([02b4579](https://github.com/yoctoyotta1024/CLEO/commit/02b457955d3937e82250bfe19f90985ff52d409d)) - clara.bayley
- add option to plot 2-d motion of already chosen superdrops - ([db63f5b](https://github.com/yoctoyotta1024/CLEO/commit/db63f5bea94bb41b6987e3c9eafa4a0432e1373a)) - clara.bayley
- add better option to plot without smoothing - ([0c64f7a](https://github.com/yoctoyotta1024/CLEO/commit/0c64f7a38f4a88155c1b2712b6c2b7ad58e4d7e4)) - clara.bayley
- create parent directories if not already existing - ([4892b40](https://github.com/yoctoyotta1024/CLEO/commit/4892b40b923dc78b38db2f5fd80506cefe4cb9f3)) - clara.bayley
- add option to plot on given fig,ax - ([0fe36e7](https://github.com/yoctoyotta1024/CLEO/commit/0fe36e7ee4d460a91b8ca8ae46b1cf6a11cda008)) - clara.bayley

- - -

## [v0.37.0](https://github.com/yoctoyotta1024/CLEO/compare/0660ceba4f48b21d60d8c5c5efd69d0bce61672e..v0.37.0) - 2025-03-20
#### Documentation
- clearer docstrings about urbg random number ranges - ([2468457](https://github.com/yoctoyotta1024/CLEO/commit/2468457e6e44957891f684e994332b20ed7174b8)) - clara.bayley
- correct docstring - ([0660ceb](https://github.com/yoctoyotta1024/CLEO/commit/0660ceba4f48b21d60d8c5c5efd69d0bce61672e)) - clara.bayley
#### Features
- new file for shuffling superdroplets algorithm - ([82bd2a2](https://github.com/yoctoyotta1024/CLEO/commit/82bd2a254b91534e42911dc68418299cad032127)) - clara.bayley
#### Refactoring
- more uses KCS::team_size instead of Kokkos::AUTO - ([2a000c1](https://github.com/yoctoyotta1024/CLEO/commit/2a000c14a2a71b1c0c65342ea094306b40a0c5e5)) - clara.bayley
- split shuffle implementations into .cpp file - ([ad01b1b](https://github.com/yoctoyotta1024/CLEO/commit/ad01b1b36091d2a3d59dcadfdfa26575018c072a)) - clara.bayley

- - -

## [v0.36.2](https://github.com/yoctoyotta1024/CLEO/compare/9d56849e3964350f79e5b76cf6253043199e15f6..v0.36.2) - 2025-03-14
#### Bug Fixes
- add cap to ventilation factor for droplet radii > ~3mm - ([9d56849](https://github.com/yoctoyotta1024/CLEO/commit/9d56849e3964350f79e5b76cf6253043199e15f6)) - clara.bayley

- - -

## [v0.36.1](https://github.com/yoctoyotta1024/CLEO/compare/c01d9b1dae3c71ff9cfe77d93114c7750b303dd1..v0.36.1) - 2025-03-12
#### Bug Fixes
- mistake in range of valid values for fisher-yates shuffle - ([0ed7d10](https://github.com/yoctoyotta1024/CLEO/commit/0ed7d10bfd96614886f1f88a6923b51ed02874d3)) - clara.bayley
#### Performance Improvements
- delete unused header file from examples - ([c01d9b1](https://github.com/yoctoyotta1024/CLEO/commit/c01d9b1dae3c71ff9cfe77d93114c7750b303dd1)) - clara.bayley
#### Refactoring
- kokkos configuration parameters in a struct - ([dd52dd7](https://github.com/yoctoyotta1024/CLEO/commit/dd52dd7157df52e482f7a062ecf1e3916632d4b5)) - clara.bayley
- inclue ventillation coefficient in condensation.evaporation equation - ([d489a5a](https://github.com/yoctoyotta1024/CLEO/commit/d489a5a19bd244d6ece2fafa3e3b4b008eb237c8)) - clara.bayley

- - -

## [v0.36.0](https://github.com/yoctoyotta1024/CLEO/compare/e06bdbabbf5e0d96994d4391b1f67403a1f83bb0..v0.36.0) - 2025-03-04
#### Bug Fixes
- avoid casting -1, use constants instead - ([4b6b42e](https://github.com/yoctoyotta1024/CLEO/commit/4b6b42ea84bc49e2f410ed8fbc71e18bfbce803e)) - clara.bayley
- make privacy of functions and capture of values compatible with GPUs - ([fa95f75](https://github.com/yoctoyotta1024/CLEO/commit/fa95f7573375e88a0995f41ecc901b069ce2eb81)) - clara.bayley
#### Features
- new concept to define acceptable structures for boundary conditions in superdroplet movement - ([3a8860b](https://github.com/yoctoyotta1024/CLEO/commit/3a8860b97fa73b0c7fddb218554231e8b9934e4e)) - clara.bayley
- new concept to define acceptable structures for transporting superdroplets around the domain - ([feadc96](https://github.com/yoctoyotta1024/CLEO/commit/feadc9665be9e6cdf3281a8b58886945233a7a0b)) - clara.bayley
#### Refactoring
- update timing for speedtest example solution - ([9fb90a2](https://github.com/yoctoyotta1024/CLEO/commit/9fb90a2c133d6af5b2e7846c58bf0b210ae8c2f2)) - clara.bayley
- faster cuda implementation with class capture - ([12fd7e1](https://github.com/yoctoyotta1024/CLEO/commit/12fd7e1599f3f88abb5d75b010d9b4b335171c7e)) - clara.bayley
- move functors outside of DoCondensation for clearer encapsulation - ([52402d6](https://github.com/yoctoyotta1024/CLEO/commit/52402d691ef616c68936602d67de3fbcbcfaaf9c)) - clara.bayley
- move functors outside of DoCollisions for better encapsulation and clarity - ([202bdea](https://github.com/yoctoyotta1024/CLEO/commit/202bdeaad33f9b9ec71485f0913a8f1b0d714102)) - clara.bayley
- capture by value in single thread shuffling - ([ea3d054](https://github.com/yoctoyotta1024/CLEO/commit/ea3d05426f526c9f721d1ae4a4a97befa263e881)) - clara.bayley
- capture by value in lambda for runcleo references - ([611cc6b](https://github.com/yoctoyotta1024/CLEO/commit/611cc6b06cd8de7cc028cc5f616a288aba82776d)) - clara.bayley
- move functors outside of SDMMethods for clearer encapsulation - ([26fe16a](https://github.com/yoctoyotta1024/CLEO/commit/26fe16a4483710bb5705ed7cc91cd70d1e8f11b7)) - clara.bayley
- use concepts in runcleo and examples to constrain boundary conditions and transport templates - ([02c3026](https://github.com/yoctoyotta1024/CLEO/commit/02c3026cdf2575a501b0d7a1bee61980a4b9e307)) - clara.bayley
- move functors outside of MoveSupersInDomain for better encapsulation - ([91321a8](https://github.com/yoctoyotta1024/CLEO/commit/91321a8bde566bdf61c932a58c742ba89fe6c42b)) - clara.bayley
- don't use set refs with team_member when not needing nested loops - ([ae6ae29](https://github.com/yoctoyotta1024/CLEO/commit/ae6ae29c7e7daac1937b09f3ffe17db688f91067)) - clara.bayley
- don't hold subview returned as unused variable - ([14f6210](https://github.com/yoctoyotta1024/CLEO/commit/14f6210a9e01fbb09d283f5e62b2d81bf3d11bf0)) - clara.bayley
- don't assert total nullsupers from collisions - ([e06bdba](https://github.com/yoctoyotta1024/CLEO/commit/e06bdbabbf5e0d96994d4391b1f67403a1f83bb0)) - clara.bayley

- - -

## [v0.35.1](https://github.com/yoctoyotta1024/CLEO/compare/41b23c3e0d0b2b55a7dfac6f1c76963b20ad2568..v0.35.1) - 2025-03-03
#### Bug Fixes
- export yac and yaxt root to names YAC_ROOT and YAXT_ROOT - ([1670bf3](https://github.com/yoctoyotta1024/CLEO/commit/1670bf3ee9d1d325661e75c84971a0a328e2c20a)) - clara.bayley
- bash syntax errors - ([41b23c3](https://github.com/yoctoyotta1024/CLEO/commit/41b23c3e0d0b2b55a7dfac6f1c76963b20ad2568)) - clara.bayley
#### Continuous Integration
- add coupled_dynamics and domain flags to builds - ([c78e993](https://github.com/yoctoyotta1024/CLEO/commit/c78e9930e922c973836b35cd74f6de474d20f2c2)) - clara.bayley
#### Refactoring
- set flags in bash scripts for cleo cmake macros using CLEO_BUILD_FLAGS - ([25ecbbe](https://github.com/yoctoyotta1024/CLEO/commit/25ecbbe28b022359d687e1ec588ce07843e0678b)) - clara.bayley
- improve build status messages - ([28eed21](https://github.com/yoctoyotta1024/CLEO/commit/28eed21e044cd281a160683b9eee10b497372ddb)) - clara.bayley
- rename yac root flags and delete ENABLE_YAC_COUPLING redundant flag - ([ef669ca](https://github.com/yoctoyotta1024/CLEO/commit/ef669ca0104b0438d5b663c0aa665de1dedd9a9c)) - clara.bayley
- CLEO_[XXX] macros (flags) in CMakeLists.txt to not build exmaples and/or roughpaper - ([87cb1b4](https://github.com/yoctoyotta1024/CLEO/commit/87cb1b427e1ace2cd181512b7956043cee1aa89c)) - clara.bayley
- CLEO_[XXX] macros (flags) in CMakeLists.txt which determine coupled_dynamics and domain type - ([cd348ea](https://github.com/yoctoyotta1024/CLEO/commit/cd348eadebc579a30eab6baa458035a4e3c0a376)) - clara.bayley

- - -

## [v0.35.0](https://github.com/yoctoyotta1024/CLEO/compare/d5f98316f312a19b9be9fc5f754fb6786515271b..v0.35.0) - 2025-02-28
#### Bug Fixes
- fix missing yacyaxtroot arg to bash scripts - ([0ff84d2](https://github.com/yoctoyotta1024/CLEO/commit/0ff84d217c51086d7a012785e79ad5ad44ecc717)) - yoctoyotta1024
#### Documentation
- **(examples)** docstring typo fix - ([d5f9831](https://github.com/yoctoyotta1024/CLEO/commit/d5f98316f312a19b9be9fc5f754fb6786515271b)) - Sylwester Arabas
- better file explanation - ([dd9fe6d](https://github.com/yoctoyotta1024/CLEO/commit/dd9fe6d7082a67d05d360d85a460a7962bbc0b3f)) - yoctoyotta1024
#### Features
- new bash script to run fromfile example on juwels - ([383343a](https://github.com/yoctoyotta1024/CLEO/commit/383343ae626afea6a3238ac66a2d5ed93867746e)) - yoctoyotta1024
#### Miscellaneous Chores
- correct typo in docstring - ([8ad406e](https://github.com/yoctoyotta1024/CLEO/commit/8ad406edce2487b12bc80e624868cec9f0cdd2f2)) - yoctoyotta1024
- add TODOs - ([42ae76d](https://github.com/yoctoyotta1024/CLEO/commit/42ae76dd1b47a6f225070bfa9552b91ea41a23f6)) - yoctoyotta1024
#### Performance Improvements
- formatting - ([7a9dc1f](https://github.com/yoctoyotta1024/CLEO/commit/7a9dc1fe2194f2bc27cd9fc0cf371511779643af)) - clara.bayley
- delete unwanted comment - ([28bea10](https://github.com/yoctoyotta1024/CLEO/commit/28bea10cd24acf853d3af1ed3d6e3220a55a4966)) - yoctoyotta1024
#### Refactoring
- file rename - ([9610dbe](https://github.com/yoctoyotta1024/CLEO/commit/9610dbe1ea413285a0cf6d43e11493ac95c0a119)) - clara.bayley
- move levante bash scripts into levante - ([f6b0d3e](https://github.com/yoctoyotta1024/CLEO/commit/f6b0d3edcbdaf02537955f4b659b392f3cef68e6)) - clara.bayley
- remove macros for non-gpu superdrop functions - ([81dc834](https://github.com/yoctoyotta1024/CLEO/commit/81dc834e06f94d3bde5259b347568ae52c5de431)) - yoctoyotta1024

- - -

## [v0.34.0](https://github.com/yoctoyotta1024/CLEO/compare/ea35ec8cbcbc24a252621ab656e15cf98f584e26..v0.34.0) - 2025-02-24
#### Bug Fixes
- make examples compatible with refactored movesupersindomain struct - ([dd9b56d](https://github.com/yoctoyotta1024/CLEO/commit/dd9b56d91834436d78b6f7e1915f99e8693a2d0b)) - clara.bayley
- make examples compatible with refactored movesupersindomain struct - ([2e4de85](https://github.com/yoctoyotta1024/CLEO/commit/2e4de8517e0bec5c60fc0ffac463d78be6774098)) - yoctoyotta1024
- fix missing dynamic libraries at runtime - ([41f32c5](https://github.com/yoctoyotta1024/CLEO/commit/41f32c54bde7c996bf804f2b881c952edeb5fabe)) - yoctoyotta1024
- remove spack unload - ([05e9774](https://github.com/yoctoyotta1024/CLEO/commit/05e9774812f50a46045708d7bf65f687f951c04e)) - yoctoyotta1024
- path to juwels bash folder and juwels_packages - ([b7616f1](https://github.com/yoctoyotta1024/CLEO/commit/b7616f1a02be6b2e7b1d6bca7c3552b4875b6d61)) - yoctoyotta1024
#### Features
- new bash script to run divfree2d on juwels - ([296ebb7](https://github.com/yoctoyotta1024/CLEO/commit/296ebb79d90aa4f813fe0860c4ae6f66d663b0ad)) - yoctoyotta1024
- new bash scripts to run CLEO on JUWELS - ([3b4619f](https://github.com/yoctoyotta1024/CLEO/commit/3b4619fbc9f64b5e3faa67133f730db811cb9641)) - yoctoyotta1024
#### Performance Improvements
- linting files - ([38d1b2f](https://github.com/yoctoyotta1024/CLEO/commit/38d1b2fa7e146cb596f93317aecb333a8665085d)) - clara.bayley
#### Refactoring
- rename files and move into movement directory - ([c6cb78e](https://github.com/yoctoyotta1024/CLEO/commit/c6cb78e22b743a6b42b6a79874810d09f627a0f0)) - yoctoyotta1024
- movement of superdroplets across domain in seperate structure to MoveSupersInDomain - ([b67f5d2](https://github.com/yoctoyotta1024/CLEO/commit/b67f5d2ed608dfe48bf38a055f393927832ea041)) - yoctoyotta1024
- delete redundant file - ([78791dc](https://github.com/yoctoyotta1024/CLEO/commit/78791dc91a47751ffec81a7e77460a1a04e5bb6a)) - yoctoyotta1024
- rename motion -> sdmotion for clarity - ([5b80779](https://github.com/yoctoyotta1024/CLEO/commit/5b8077906594a97193c834a9cca0dc26c9711d12)) - yoctoyotta1024
- use ParaStationMPI not OpenMPI with gcc compiler - ([f0f5a98](https://github.com/yoctoyotta1024/CLEO/commit/f0f5a9880f0f69bb61d465ceb11aa70ba68d0681)) - yoctoyotta1024
- change runtime settings - ([62c5cf5](https://github.com/yoctoyotta1024/CLEO/commit/62c5cf58bba6e08c65d24fdff15f4e09dc6935b8)) - yoctoyotta1024
- change SLURM settings - ([89b428b](https://github.com/yoctoyotta1024/CLEO/commit/89b428baecdbe471810b11e08af96491372b6d2e)) - yoctoyotta1024
- lower cpu count for compiling - ([3e9e954](https://github.com/yoctoyotta1024/CLEO/commit/3e9e954c086c3ee6e2779ddccd3b6c4a75783aa2)) - yoctoyotta1024
- change default path to CLEO repo - ([6a84aa3](https://github.com/yoctoyotta1024/CLEO/commit/6a84aa34ef5b4e0c65838a7090c69aa2848bc876)) - yoctoyotta1024
- use juwels packages for intel compilers - ([f92bf06](https://github.com/yoctoyotta1024/CLEO/commit/f92bf06d073d2ba454e0ebe5045cf5efd2cd4033)) - yoctoyotta1024
- don't support YAC builds on JUWELS - ([4e9967e](https://github.com/yoctoyotta1024/CLEO/commit/4e9967ebc76756e0c291cc83adf8f7c150f8cf3e)) - yoctoyotta1024
- don't support CUDA builds on JUWELS - ([43da6bf](https://github.com/yoctoyotta1024/CLEO/commit/43da6bf770f4a875d22a2696505ad05963c3f3c5)) - yoctoyotta1024
- use juwels packages for gcc compilers - ([a32a451](https://github.com/yoctoyotta1024/CLEO/commit/a32a4519915ca38076be6e244d15b66b8be24b31)) - yoctoyotta1024
- set team size for heirarchal parallelism - ([a5c381e](https://github.com/yoctoyotta1024/CLEO/commit/a5c381e751b2de15ecfaf6b0ee06eebe49eb6a09)) - clara.bayley
- set number of host threads in fromfile example config - ([9d833c7](https://github.com/yoctoyotta1024/CLEO/commit/9d833c7ed961b75766ff750f6dcd08db738d7ba8)) - clara.bayley
- fromfile takes ntasks as argument - ([ea35ec8](https://github.com/yoctoyotta1024/CLEO/commit/ea35ec8cbcbc24a252621ab656e15cf98f584e26)) - clara.bayley

- - -

## [v0.33.1](https://github.com/yoctoyotta1024/CLEO/compare/2b624c97d680e468a97db0e1873347cf7f8e06ec..v0.33.1) - 2025-01-30
#### Bug Fixes
- gcc compiler error from taking address of rvalue - ([71a58db](https://github.com/yoctoyotta1024/CLEO/commit/71a58db95c403b9a69d430ad190a6bbee5645ca3)) - clara.bayley
#### Refactoring
- use argparse for fromfile args - ([05cc17c](https://github.com/yoctoyotta1024/CLEO/commit/05cc17c7dea9a56bd26884f4ddd6a2102ed603b1)) - clara.bayley
- move fromfile plotting to seperate script - ([e0e45b0](https://github.com/yoctoyotta1024/CLEO/commit/e0e45b0e3d40190d564c798a1cc9355a6257caee)) - clara.bayley
- add booleans to fromfile example run script - ([2b624c9](https://github.com/yoctoyotta1024/CLEO/commit/2b624c97d680e468a97db0e1873347cf7f8e06ec)) - clara.bayley

- - -

## [v0.33.0](https://github.com/yoctoyotta1024/CLEO/compare/8f483c9f2dafc32dcd93ca2afb66a31ef97a21a9..v0.33.0) - 2025-01-28
#### Bug Fixes
- make GPU compatible - ([14d0562](https://github.com/yoctoyotta1024/CLEO/commit/14d0562901d321a510a5c0d6fb51880acba3f341)) - clara.bayley
- make find_domainrefs GPU compatible - ([17bfc0d](https://github.com/yoctoyotta1024/CLEO/commit/17bfc0df4eea6aa8e60b24937c13034f088db17c)) - clara.bayley
#### Features
- add more plugs to profile superdroplet motion - ([accfbff](https://github.com/yoctoyotta1024/CLEO/commit/accfbff1eb3519d246a456cad45a098edee66151)) - clara.bayley
- use gbxs in create_cumlcounts function to avoid atomic conflicts - ([aa1c31f](https://github.com/yoctoyotta1024/CLEO/commit/aa1c31fe30ede49c1aa9c0c906b4bd787a4f7447)) - clara.bayley
- use gbxs in counting sort algorithm to reduce atomic conflicts - ([042e4f5](https://github.com/yoctoyotta1024/CLEO/commit/042e4f5fc0dc4a1c7cb6a86660f0b05c3be78849)) - clara.bayley
#### Refactoring
- use functor for create_cumlcounts loop - ([5140f0c](https://github.com/yoctoyotta1024/CLEO/commit/5140f0c18dd75e9864a342d003f7f59d3e24e34c)) - clara.bayley
- remove optional extras from sorting algorithm - ([3345c04](https://github.com/yoctoyotta1024/CLEO/commit/3345c0467f8b0e66db88a58e15014f65941ed8a5)) - clara.bayley
- use scatter view for counts summation to abstract atomics - ([efb47c5](https://github.com/yoctoyotta1024/CLEO/commit/efb47c577749b76bc95d72de1f043ddb01b63ac9)) - clara.bayley
- use find_partition_point also in find_ref for outer level parallelism cases - ([8f483c9](https://github.com/yoctoyotta1024/CLEO/commit/8f483c9f2dafc32dcd93ca2afb66a31ef97a21a9)) - clara.bayley

- - -

## [v0.32.0](https://github.com/yoctoyotta1024/CLEO/compare/e3164e2e0059fb518492332850c05abf7f20c832..v0.32.0) - 2025-01-23
#### Features
- replace kokkos/std sorting algorithm with counting sort algorithm - ([491f841](https://github.com/yoctoyotta1024/CLEO/commit/491f841fb8af867ffbbe159d3dcff28ead91b593)) - clara.bayley
#### Refactoring
- assume first position in totsupers is start of in domain supers and add docstrings - ([e3164e2](https://github.com/yoctoyotta1024/CLEO/commit/e3164e2e0059fb518492332850c05abf7f20c832)) - clara.bayley

- - -

## [v0.31.0](https://github.com/yoctoyotta1024/CLEO/compare/1a24d6319861ff6b74b25d9d86508a6a218b3a98..v0.31.0) - 2025-01-23
#### Bug Fixes
- encapsulation of supers in parallel regions - ([61ed09a](https://github.com/yoctoyotta1024/CLEO/commit/61ed09ad62ad1cc2b790ca05cfecf52b9cc38a90)) - clara.bayley
- typos in bash script - ([e61fc3d](https://github.com/yoctoyotta1024/CLEO/commit/e61fc3d0931e884e78e5ece055cfee5c81eec5e0)) - clara.bayley
- correct initial conditions and method to get size of supers view - ([b543045](https://github.com/yoctoyotta1024/CLEO/commit/b5430452c9dcc89c53114a00548a06293e422e36)) - clara.bayley
#### Features
- new struct to handle domain superdroplets - ([5c62ef1](https://github.com/yoctoyotta1024/CLEO/commit/5c62ef18040daeffc44dc4ce405164d12063a782)) - clara.bayley
#### Miscellaneous Chores
- rename SupersInDomain object - ([d2529be](https://github.com/yoctoyotta1024/CLEO/commit/d2529be2296d99948c84b047fe875ae4203a72a1)) - clara.bayley
- rename observers supers sub-view - ([26e2eba](https://github.com/yoctoyotta1024/CLEO/commit/26e2ebae00b38d437ff87a501583522519ea369a)) - clara.bayley
- use auto - ([7d0fd95](https://github.com/yoctoyotta1024/CLEO/commit/7d0fd954eeabfb3ef48f9dc88502694761cc9e12)) - clara.bayley
#### Performance Improvements
- nicer expression to reference gbx - ([67036d3](https://github.com/yoctoyotta1024/CLEO/commit/67036d3abe282b92fbd27b06b5308d1c9fa584a5)) - clara.bayley
#### Refactoring
- control sorting of totsupers from inside SupersInDomain struct - ([1ac934a](https://github.com/yoctoyotta1024/CLEO/commit/1ac934afa5fcc6a1b829b1ea39516e77f1f17d81)) - clara.bayley
- use kokkos style element access and add assert for supers size - ([68a1aed](https://github.com/yoctoyotta1024/CLEO/commit/68a1aed168e7d900021572549360f5671519e1df)) - clara.bayley
- return totsupers after sorting - ([944fb5b](https://github.com/yoctoyotta1024/CLEO/commit/944fb5bfe83f7589bfb81c8b72ddf1b54bfdbf5c)) - clara.bayley
- initconds use gbxmaps for nullgbxs - ([c5e0268](https://github.com/yoctoyotta1024/CLEO/commit/c5e0268e94de1fff10c19d7f7852cadbbc95364a)) - clara.bayley
- remove supers entire view from supersingbx object - ([d8ebeb5](https://github.com/yoctoyotta1024/CLEO/commit/d8ebeb51691a72327a2ee5ba1d966aadded836f6)) - clara.bayley
- use domainsupers to alter superdroplets during motion - ([8a9d3e9](https://github.com/yoctoyotta1024/CLEO/commit/8a9d3e91ef4c29cb7c9b8e22c51064109725ce40)) - clara.bayley
- don't use view in predcorr deltas - ([1a24d63](https://github.com/yoctoyotta1024/CLEO/commit/1a24d6319861ff6b74b25d9d86508a6a218b3a98)) - clara.bayley

- - -

## [v0.30.1](https://github.com/yoctoyotta1024/CLEO/compare/ffbd7900b9ef26749c0fb9c6b619584b83c143a6..v0.30.1) - 2024-12-21
#### Bug Fixes
- add spdtest results for new bash scripts - ([ffbd790](https://github.com/yoctoyotta1024/CLEO/commit/ffbd7900b9ef26749c0fb9c6b619584b83c143a6)) - clara.bayley

- - -

## [v0.30.0](https://github.com/yoctoyotta1024/CLEO/compare/1eb2f8afdf612f148fbde1ced64bef78a737f0ec..v0.30.0) - 2024-12-21
#### Bug Fixes
- correctly pass stacksize_limit - ([3a90e8f](https://github.com/yoctoyotta1024/CLEO/commit/3a90e8ff3a3625fc8894cde4c5474ed4f878e92f)) - clara.bayley
- fix partition for building gpu - ([43f0467](https://github.com/yoctoyotta1024/CLEO/commit/43f04678f3dd03d4c65aa9bb3e95cccdcaa337f1)) - clara.bayley
- debugging new scripts and tinkering - ([069e504](https://github.com/yoctoyotta1024/CLEO/commit/069e504813c9a6b00324681851cfe8a9cb5a5e2b)) - clara.bayley
#### Features
- add runtime optimisations for Levante - ([dc88aed](https://github.com/yoctoyotta1024/CLEO/commit/dc88aed3e0c15bc34673a373fbbff271a3d372a0)) - clara.bayley
#### Miscellaneous Chores
- move files - ([c9fa5d4](https://github.com/yoctoyotta1024/CLEO/commit/c9fa5d4698d8385b019fcb1656d1a40001eb10a0)) - clara.bayley
#### Performance Improvements
- be clearer on arg descriptions - ([2be2e3b](https://github.com/yoctoyotta1024/CLEO/commit/2be2e3bd38c5a1fd70910537fc8d2f3c21c8f9f8)) - clara.bayley
#### Refactoring
- add YAC runtime settings - ([7873891](https://github.com/yoctoyotta1024/CLEO/commit/7873891ddb92f2823d436e32163dbdf65dba0b65)) - clara.bayley
- run examples with intel compiler unless cuda build - ([a61c2dc](https://github.com/yoctoyotta1024/CLEO/commit/a61c2dc68ecc0c8d1a875436e173edd3219730de)) - clara.bayley
- add intel compiler option - ([91ec4d5](https://github.com/yoctoyotta1024/CLEO/commit/91ec4d56c0fc0f54d9059bc937ea809e5efcbd75)) - clara.bayley
- update gcc compiler version and flags - ([1253918](https://github.com/yoctoyotta1024/CLEO/commit/125391819c9eb2cfdce849283c58858a21068e6e)) - clara.bayley
- move packages into seperate file - ([767c7e2](https://github.com/yoctoyotta1024/CLEO/commit/767c7e2b1492b4447c68a6cb745a2663b67b4f91)) - clara.bayley
- allow examples and run_cleo script to use same runtime settings - ([6f0fc26](https://github.com/yoctoyotta1024/CLEO/commit/6f0fc26b843aa2592d9614617850d8661cebe753)) - clara.bayley
- update slurm of running example submission scripts - ([500d1d0](https://github.com/yoctoyotta1024/CLEO/commit/500d1d04bb6de8220d5d0784ab41bf79e60c037b)) - clara.bayley
- failed exit to running examples if wrong name used - ([482e8f9](https://github.com/yoctoyotta1024/CLEO/commit/482e8f976ca6b63fe7ecad84794b81fe6b098211)) - clara.bayley
- first draft import from check_inputs function script - ([d120920](https://github.com/yoctoyotta1024/CLEO/commit/d120920e7a32b0d72b88df2084aafaa6b157458f)) - clara.bayley
- new scripts for compiling and running cleo first draft - ([9b5277d](https://github.com/yoctoyotta1024/CLEO/commit/9b5277d94f2ab0e454faf805afc97eeea8196bb8)) - clara.bayley
- move install yac helper script - ([87e6a94](https://github.com/yoctoyotta1024/CLEO/commit/87e6a940ea09ecb89e9311e8b0c39d14ad89be2a)) - clara.bayley
- delete old redundant bash build helper files - ([e19b12d](https://github.com/yoctoyotta1024/CLEO/commit/e19b12d3abd146f491bd2cbc11a562e2b443cc1f)) - clara.bayley
- new scripts for building cleo firsrt draft - ([3129682](https://github.com/yoctoyotta1024/CLEO/commit/312968233f9c0fd9a71524480a0b5af265d932eb)) - clara.bayley
- new bash script for interface to building and compiling CLEO - ([079b0a0](https://github.com/yoctoyotta1024/CLEO/commit/079b0a0c4c3a9c7b3c570322dd0f516cf1c5586d)) - clara.bayley
- move install yac helper script - ([1a6c932](https://github.com/yoctoyotta1024/CLEO/commit/1a6c9328d7393097ec79989a41497a0726c4dec4)) - clara.bayley
- modify inputfiles slurm settings - ([14ea428](https://github.com/yoctoyotta1024/CLEO/commit/14ea428b4e7f72deea45ae71355667b0473051ab)) - clara.bayley
- initialise kokkos from struct given by config - ([270c5ed](https://github.com/yoctoyotta1024/CLEO/commit/270c5ed2b8925d3571da7617b2183a1499b5f365)) - clara.bayley
- specify resoures for examples - ([78925f9](https://github.com/yoctoyotta1024/CLEO/commit/78925f9db5b965eec6e1e9bfff7cf7006eba6ac0)) - clara.bayley
- initialise kokkos from struct given by config - ([1eb2f8a](https://github.com/yoctoyotta1024/CLEO/commit/1eb2f8afdf612f148fbde1ced64bef78a737f0ec)) - clara.bayley

- - -

## [v0.29.5](https://github.com/yoctoyotta1024/CLEO/compare/283e6feaf54436720704f52736f09a3b348e934a..v0.29.5) - 2024-12-19
#### Bug Fixes
- revert parallelising finding partition algorithm - ([c2b01e0](https://github.com/yoctoyotta1024/CLEO/commit/c2b01e0cec57546ff952ab8c0862fb79ae269dc4)) - clara.bayley
#### Documentation
- add note on experimental parallel version of find_partition_point - ([a6c126f](https://github.com/yoctoyotta1024/CLEO/commit/a6c126f2a956088021981a10586e57ff3dd186f4)) - clara.bayley
#### Miscellaneous Chores
- delete redundant functions - ([7df6112](https://github.com/yoctoyotta1024/CLEO/commit/7df6112bbb2af157d57b443a74a0d8cd56714278)) - clara.bayley
- add note on paths in bash script - ([4bc4dad](https://github.com/yoctoyotta1024/CLEO/commit/4bc4dad18fda3b8ddb2b2fc33755f27aff604517)) - clara.bayley
- use auto - ([75d9ad0](https://github.com/yoctoyotta1024/CLEO/commit/75d9ad0a3d19dd60f62cef5f514356d5d110f9d0)) - clara.bayley
- formatting and use auto - ([cd6f393](https://github.com/yoctoyotta1024/CLEO/commit/cd6f3938a50ec8450cefc0514a4fe045bb57f033)) - clara.bayley
- use auto - ([44dc3ae](https://github.com/yoctoyotta1024/CLEO/commit/44dc3ae35000715331e8267f5b0540bf47afbf8c)) - clara.bayley
- update kokkos version - ([283e6fe](https://github.com/yoctoyotta1024/CLEO/commit/283e6feaf54436720704f52736f09a3b348e934a)) - clara.bayley
#### Performance Improvements
- use kokkos min function not selfmade one - ([6e83288](https://github.com/yoctoyotta1024/CLEO/commit/6e83288d56fac859f4d43f4e3be2c07a57fd6c4f)) - clara.bayley
#### Refactoring
- new spdtest results for performance comparison - ([83998c0](https://github.com/yoctoyotta1024/CLEO/commit/83998c09ec372840aa0137c899ef4f8d45394c3a)) - clara.bayley
- rename gbxmaps ndims - ([00d527b](https://github.com/yoctoyotta1024/CLEO/commit/00d527ba0f2d306d281b107a065dae443ace828d)) - clara.bayley
- move setting of oob_gbxindex key in maps to optimised function - ([429d371](https://github.com/yoctoyotta1024/CLEO/commit/429d3713273b0079908615bd185c35899fc1054d)) - clara.bayley
- optimise null maps initialisation - ([3e108d7](https://github.com/yoctoyotta1024/CLEO/commit/3e108d7e777cd3ed40d6383414f8be819a420f33)) - clara.bayley
- optimise map initialisation of 3D model - ([a2ed085](https://github.com/yoctoyotta1024/CLEO/commit/a2ed085ac595236ddd3ab08fcc978311ca0f6b66)) - clara.bayley
- edit cartesian maps names and constructor and use auto - ([d5a2478](https://github.com/yoctoyotta1024/CLEO/commit/d5a24780995ded2a3c1b75bf077c01423fa19fd1)) - clara.bayley
- nested parallelisism for iscorrect function - ([58b10cb](https://github.com/yoctoyotta1024/CLEO/commit/58b10cb7cc627bb606e8f9f56a015de7350e7647)) - clara.bayley
- replace invalid argument with cassert and parallelise checking of gridboxes - ([54e5fd5](https://github.com/yoctoyotta1024/CLEO/commit/54e5fd59d12d12971873bc9150a4d396cf52c25e)) - clara.bayley
- parallelise finding partition point for refs - ([03e471f](https://github.com/yoctoyotta1024/CLEO/commit/03e471fa374e529f31fad90fba48ae12cc4da6f5)) - clara.bayley
- improve performance of nested parallelism partition point finding algorithm - ([0a1cc06](https://github.com/yoctoyotta1024/CLEO/commit/0a1cc06a60bea2740650904923f4d5f55b48fdd6)) - clara.bayley
- add bool to prevent default print statements - ([7e4c910](https://github.com/yoctoyotta1024/CLEO/commit/7e4c9101a2fbc45d41e2d4e2ed270ad23658ed70)) - clara.bayley

- - -

## [v0.29.4](https://github.com/yoctoyotta1024/CLEO/compare/e86a380d3339617c30d1eab992f322ffee50b8b8..v0.29.4) - 2024-12-13
#### Bug Fixes
- correct call signature for shima init conds - ([ca75dca](https://github.com/yoctoyotta1024/CLEO/commit/ca75dca3c86e8d5d6036e8e19abe06f23a674942)) - clara.bayley
#### Documentation
- update info on speed test example - ([42400f4](https://github.com/yoctoyotta1024/CLEO/commit/42400f486450303d08b40fd548683e43b8f503a6)) - clara.bayley
#### Refactoring
- add option for savelabel to gbx and thermo plots - ([c2b227a](https://github.com/yoctoyotta1024/CLEO/commit/c2b227a78acb14a092f7dae734646a9773f547c1)) - clara.bayley
- delete stats_filename parameter of model - ([f98dd14](https://github.com/yoctoyotta1024/CLEO/commit/f98dd14378d26d82e68de25637539eceb65bbbf9)) - clara.bayley
- remove redundant stats_filename from examples config files - ([e86a380](https://github.com/yoctoyotta1024/CLEO/commit/e86a380d3339617c30d1eab992f322ffee50b8b8)) - clara.bayley

- - -

## [v0.29.3](https://github.com/yoctoyotta1024/CLEO/compare/5564bde07ed6603c079c815f9d5cc79613f55f33..v0.29.3) - 2024-12-10
#### Bug Fixes
- remove unused class capture from lambda - ([6e99b63](https://github.com/yoctoyotta1024/CLEO/commit/6e99b633df8b45c5a94a408c6c7f6afe6777fdc7)) - clara.bayley
#### Refactoring
- add missing c++ standard lib include - ([7394a8d](https://github.com/yoctoyotta1024/CLEO/commit/7394a8ddddca144b0861ca010555f0018aab080d)) - clara.bayley
- change interface to xiprobdist calc and add new class to set minimum value of any distribution - ([5564bde](https://github.com/yoctoyotta1024/CLEO/commit/5564bde07ed6603c079c815f9d5cc79613f55f33)) - clara.bayley

- - -

## [v0.29.2](https://github.com/yoctoyotta1024/CLEO/compare/8e8ecbf76cde7d01baa95bc350a4a92a9e183446..v0.29.2) - 2024-12-06
#### Bug Fixes
- create superdroplets at domain top with xi>=1 - ([4a7be0d](https://github.com/yoctoyotta1024/CLEO/commit/4a7be0d5e236dcc203b973c1c38776d1d35ee205)) - clara.bayley
#### Refactoring
- add bool in SD creation to prevent un-physical superdroplets by default - ([8e8ecbf](https://github.com/yoctoyotta1024/CLEO/commit/8e8ecbf76cde7d01baa95bc350a4a92a9e183446)) - clara.bayley

- - -

## [v0.29.1](https://github.com/yoctoyotta1024/CLEO/compare/56a3b9a996f2654669794892d6ea83018ca2d6ca..v0.29.1) - 2024-12-06
#### Bug Fixes
- reverse order of longitude edge centers - ([f496c6e](https://github.com/yoctoyotta1024/CLEO/commit/f496c6efb1e7528c992bc205c2242099d00b338b)) - clara.bayley
- update python use for yac and yac_cadd_interp_stack_config_nnn call for latest yac version - ([d268b7c](https://github.com/yoctoyotta1024/CLEO/commit/d268b7ca6f0a40cc5428d993994f15111be5f5e8)) - clara.bayley
#### Miscellaneous Chores
- update yac and yaxt versions on CI - ([fcf576d](https://github.com/yoctoyotta1024/CLEO/commit/fcf576d888b3c3e7384698d004035e67dafe1574)) - clara.bayley
#### Refactoring
- adapt cleo domain for bubble to crop inside central portion of icon domain - ([b8e7de4](https://github.com/yoctoyotta1024/CLEO/commit/b8e7de4f31a11d0519b27b6a2beed8ab307831f4)) - clara.bayley
- adapt cleo domain for bubble to match entire icon domain - ([37958a0](https://github.com/yoctoyotta1024/CLEO/commit/37958a09c4aa739ca654a4311567bd85f0449428)) - clara.bayley
- update install yac bash script to make python bindings correctly - ([7ee4a84](https://github.com/yoctoyotta1024/CLEO/commit/7ee4a84e0ba564d3c3560938032bc0348785d2ca)) - clara.bayley
- update yacyaxt root dir - ([9c163be](https://github.com/yoctoyotta1024/CLEO/commit/9c163be2e43953bdd6535719158f0a40aa1d7afa)) - clara.bayley
- update expected solutions from spdtest - ([4e53e5b](https://github.com/yoctoyotta1024/CLEO/commit/4e53e5bbc6bea1a44949432d1debe05964a3ad2f)) - clara.bayley
- delete run_stats observer - ([56a3b9a](https://github.com/yoctoyotta1024/CLEO/commit/56a3b9a996f2654669794892d6ea83018ca2d6ca)) - clara.bayley

- - -

## [v0.29.0](https://github.com/yoctoyotta1024/CLEO/compare/f30212e726ca35fe15489fc9a81bfa9d498da0f0..v0.29.0) - 2024-12-05
#### Features
- add kokkos profiling hooks to measure computational performance - ([f30212e](https://github.com/yoctoyotta1024/CLEO/commit/f30212e726ca35fe15489fc9a81bfa9d498da0f0)) - clara.bayley

- - -

## [v0.28.4](https://github.com/yoctoyotta1024/CLEO/compare/aba51cd720e11577a53c3a7947295f10c3307b3f..v0.28.4) - 2024-11-27
#### Bug Fixes
- bubble run script uses python pathlib - ([aba51cd](https://github.com/yoctoyotta1024/CLEO/commit/aba51cd720e11577a53c3a7947295f10c3307b3f)) - clara.bayley

- - -

## [v0.28.3](https://github.com/yoctoyotta1024/CLEO/compare/fbad594c2925992ae0feade58d08a983c30accfd..v0.28.3) - 2024-11-22
#### Bug Fixes
- revert running fromfile example for longer - ([6761ffb](https://github.com/yoctoyotta1024/CLEO/commit/6761ffb942791409fe7e7a90a52f4698c8646dab)) - clara.bayley
#### Continuous Integration
- added script to the CI step for comparing parallel run results - ([5d710f0](https://github.com/yoctoyotta1024/CLEO/commit/5d710f02c3f0470f9cba60d5ccfbcd898989eb41)) - Wilton Jaciel Loch
- added parallelization execution test to verify that parallel execution is possible - ([fbad594](https://github.com/yoctoyotta1024/CLEO/commit/fbad594c2925992ae0feade58d08a983c30accfd)) - Wilton Jaciel Loch
#### Miscellaneous Chores
- Merge branch 'parallelization_ci' of https://github.com/wiltonloch/CLEO into parallelization_ci - ([aa494b8](https://github.com/yoctoyotta1024/CLEO/commit/aa494b8b447abe490f26b90a0a681555bd1d49ad)) - clara.bayley
#### Performance Improvements
- replaced global communication in superdrops exchange by p2p calls - ([ba4463a](https://github.com/yoctoyotta1024/CLEO/commit/ba4463a8a0eb7287c46f2263124395a83afd2a31)) - Wilton Jaciel Loch

- - -

## [v0.28.2](https://github.com/yoctoyotta1024/CLEO/compare/b1d57e5d52a245e6ca3904f047dce7c4f2541ac3..v0.28.2) - 2024-11-22
#### Bug Fixes
- correct tarball link - ([fbf3a28](https://github.com/yoctoyotta1024/CLEO/commit/fbf3a285c812601d886718719d1168ddbf182934)) - clara.bayley
- revert running fromfile example for longer - ([0618278](https://github.com/yoctoyotta1024/CLEO/commit/0618278dda3798581dc9e2632868455de97b6058)) - clara.bayley
#### Continuous Integration
- added script to the CI step for comparing parallel run results - ([74fb42a](https://github.com/yoctoyotta1024/CLEO/commit/74fb42a5dd4509b645d76f204a23feba7c706938)) - Wilton Jaciel Loch
- added parallelization execution test to verify that parallel execution is possible - ([b1d57e5](https://github.com/yoctoyotta1024/CLEO/commit/b1d57e5d52a245e6ca3904f047dce7c4f2541ac3)) - Wilton Jaciel Loch

- - -

## [v0.28.1](https://github.com/yoctoyotta1024/CLEO/compare/aab95ef25bdf5d7712b092ad7e3e5bd89014e770..v0.28.1) - 2024-11-22
#### Bug Fixes
- update levante mamba env path - ([aab95ef](https://github.com/yoctoyotta1024/CLEO/commit/aab95ef25bdf5d7712b092ad7e3e5bd89014e770)) - clara.bayley

- - -

## [v0.28.0](https://github.com/yoctoyotta1024/CLEO/compare/d783df060fed33171cfd5024e1c6c33e7b45c80e..v0.28.0) - 2024-11-21
#### Bug Fixes
- renamed function - ([5597588](https://github.com/yoctoyotta1024/CLEO/commit/55975888f1dd590afc11f4776087cc6ad544c511)) - clara.bayley
- fix order of dataset includes - ([643588a](https://github.com/yoctoyotta1024/CLEO/commit/643588a02ba8d88bd854934f17e9c212db7a65aa)) - clara.bayley
- deltas in predcorr gpu compatible and add kokkos macros to gbxmaps gpu functions - ([d03e2ec](https://github.com/yoctoyotta1024/CLEO/commit/d03e2ecee1d07f74d3ea8046479dfefc26ac5539)) - clara.bayley
- add MPI guards to fromfile_irreg example - ([8f02d55](https://github.com/yoctoyotta1024/CLEO/commit/8f02d5512e1a90be6a8cc4502d60bb7b57e78933)) - clara.bayley
- change executable names in CI - ([c930271](https://github.com/yoctoyotta1024/CLEO/commit/c930271279f08c588917914017106f53df985f3a)) - clara.bayley
- typo in comment - ([43e08fd](https://github.com/yoctoyotta1024/CLEO/commit/43e08fdbcf42b9f7892ab3f4bc8f20187832e266)) - clara.bayley
- fix sphinx dependencies after sphinx version 8 - ([92e396b](https://github.com/yoctoyotta1024/CLEO/commit/92e396ba0ec9345ec1b7b7485cb079b064d90a9a)) - clara.bayley
- Security vulnerability - ([d26a02c](https://github.com/yoctoyotta1024/CLEO/commit/d26a02c4091ef870102739820625a0f81a235319)) - clara.bayley
- added CartesianMaps instance to receive_dynamics in yac coupling dynamics - ([2370edb](https://github.com/yoctoyotta1024/CLEO/commit/2370edb69f8051b2595ddf80e7e353f249fb1f2d)) - Wilton Jaciel Loch
- added CartesianMaps instance to cvode and null coupling dynamics - ([95598de](https://github.com/yoctoyotta1024/CLEO/commit/95598dedcd48ea1f08ecc56fcb9e98f59bf1ef9f)) - Wilton Jaciel Loch
#### Continuous Integration
- updated cmake compiler flag to use mpi wrappers - ([97f9438](https://github.com/yoctoyotta1024/CLEO/commit/97f94389f48a8516609d2249a1f93bfb5a630083)) - Wilton Jaciel Loch
- minor changes for building with more restrict compiler rules - ([ee2636a](https://github.com/yoctoyotta1024/CLEO/commit/ee2636a86ba320d79501cf3e9ed41f95ec95ee31)) - Wilton Jaciel Loch
- updated cmake compiler flag to use mpi wrappers - ([36641c3](https://github.com/yoctoyotta1024/CLEO/commit/36641c32199cafd749bf3d2105b16c228c9b53ff)) - Wilton Jaciel Loch
#### Documentation
- add notes on coupling function calls - ([e3746d5](https://github.com/yoctoyotta1024/CLEO/commit/e3746d52416f7961f4388049543f350037b0663b)) - clara.bayley
- add openmpi compiler wrappers to requirements - ([ec3a531](https://github.com/yoctoyotta1024/CLEO/commit/ec3a531bc728b5c1082477a267e275f306fb786a)) - clara.bayley
- figures for memory layout - ([44ff4bb](https://github.com/yoctoyotta1024/CLEO/commit/44ff4bb90e098096e482dd17dbde4e02d346c01c)) - clara.bayley
- more intro on memory layout - ([a8da2a3](https://github.com/yoctoyotta1024/CLEO/commit/a8da2a337ad3699881713354af13177f402e228e)) - clara.bayley
- figure for timestepping - ([b1072f6](https://github.com/yoctoyotta1024/CLEO/commit/b1072f6e1d383bc49255ddbb2c5423db7a3dc976)) - clara.bayley
- more intro on timestepping - ([fa638e8](https://github.com/yoctoyotta1024/CLEO/commit/fa638e8acf88120c8aa2737b9f1ce3b1a8f426da)) - clara.bayley
- rearrange landing page - ([06f66c5](https://github.com/yoctoyotta1024/CLEO/commit/06f66c51483316361dea90c832f0712bb9df5d18)) - clara.bayley
- update build and executable names - ([69a71c3](https://github.com/yoctoyotta1024/CLEO/commit/69a71c35f56ddee11b74435de2d882c3f40f2c79)) - clara.bayley
- figures for memory layout - ([889f35a](https://github.com/yoctoyotta1024/CLEO/commit/889f35a077698f7c5f6c5234708a0961d1a8d37d)) - clara.bayley
- more intro on memory layout - ([66b63ce](https://github.com/yoctoyotta1024/CLEO/commit/66b63ce8aadf5aef0998d0436ccdaf4cc3ec507d)) - clara.bayley
- figure for timestepping - ([734536e](https://github.com/yoctoyotta1024/CLEO/commit/734536edb5a674d170218c5fde38270fa478c7f5)) - clara.bayley
- more intro on timestepping - ([1c2d27e](https://github.com/yoctoyotta1024/CLEO/commit/1c2d27e55fb80b81ece3252052a7e6bdd80de4f2)) - clara.bayley
- rearrange landing page - ([0b8ef33](https://github.com/yoctoyotta1024/CLEO/commit/0b8ef33dbabb86396247c4cf75188ef2fea27792)) - clara.bayley
#### Features
- new bash to submit slurm for all examples - ([c51c0d8](https://github.com/yoctoyotta1024/CLEO/commit/c51c0d859bd8f6052ae036b0c8488e1094bb98eb)) - clara.bayley
- new pysd module to help with creating and ploting initial condition binary files - ([780ee6e](https://github.com/yoctoyotta1024/CLEO/commit/780ee6ecf989da5c271fae4ef34900dcf212a123)) - clara.bayley
- add fromfile_irreg to build CI check - ([eed98b0](https://github.com/yoctoyotta1024/CLEO/commit/eed98b0e3348eaf511d2cea2f98ffaa249a781d0)) - clara.bayley
- add cmake target for formfile_irreg example - ([481e675](https://github.com/yoctoyotta1024/CLEO/commit/481e675bc5a196ae8e29470f5a4e536a63d2e38b)) - clara.bayley
- new example for irregular grid version of fromfile example (for MPI devlopment) - ([a32a6f8](https://github.com/yoctoyotta1024/CLEO/commit/a32a6f84c21481c4dba4613faf140070a4b5f800)) - clara.bayley
- added a collect_global_array implementation for long unsigned int type - ([77a43dc](https://github.com/yoctoyotta1024/CLEO/commit/77a43dc8a0677badd5302688baf39476c0282b51)) - Wilton Jaciel Loch
- initial mpi parallelization - ([d783df0](https://github.com/yoctoyotta1024/CLEO/commit/d783df060fed33171cfd5024e1c6c33e7b45c80e)) - Wilton Jaciel Loch
#### Miscellaneous Chores
- **(version)** v0.27.0 - ([be63380](https://github.com/yoctoyotta1024/CLEO/commit/be633804938bb910bcc0210547d6f69a169f84bb)) - yoctoyotta1024
- **(version)** v0.26.0 - ([d6d4c3d](https://github.com/yoctoyotta1024/CLEO/commit/d6d4c3df47c73f0b5075661f6f9f89ec7189f76f)) - yoctoyotta1024
- **(version)** v0.25.1 - ([b415082](https://github.com/yoctoyotta1024/CLEO/commit/b415082f410628d814f873f29ca207d80cf310ad)) - yoctoyotta1024
- delete redundant unused functions - ([91c397d](https://github.com/yoctoyotta1024/CLEO/commit/91c397d1436e1bb46a28ab761acd2e38c68e75c2)) - clara.bayley
- fix spelling mistakes - ([d8ec48b](https://github.com/yoctoyotta1024/CLEO/commit/d8ec48b671e998fd6375e0bec3367c7f3db4d970)) - clara.bayley
- formatting - ([660ffd0](https://github.com/yoctoyotta1024/CLEO/commit/660ffd0d7b6674a6a0529eecad29ff93ad95bb8d)) - clara.bayley
- formatting - ([e515e14](https://github.com/yoctoyotta1024/CLEO/commit/e515e14cb845d9b4b1a75bcb788451149d1d6063)) - clara.bayley
#### Refactoring
- add gbxmaps functions to avoid use of non-gpu compatible domain decomposition in single process builds - ([18b91ee](https://github.com/yoctoyotta1024/CLEO/commit/18b91eefba324535ed3b3048702e3630cabbcfe9)) - clara.bayley
- consistent use of out of bounds gbxindex value from constants - ([fb4617c](https://github.com/yoctoyotta1024/CLEO/commit/fb4617c0c7a8704a5bb2292f313916669a12b047)) - clara.bayley
- ensure gbxmaps returns correct types - ([7cbb859](https://github.com/yoctoyotta1024/CLEO/commit/7cbb8593390824fd11e28cfb9fc6dd8a767f2387)) - clara.bayley
- rework gridboxmaps - ([120109a](https://github.com/yoctoyotta1024/CLEO/commit/120109a81c90ea45a2992351ed869ae8f32e5c2e)) - clara.bayley
- rework predmotion - ([f427cea](https://github.com/yoctoyotta1024/CLEO/commit/f427cea60bf9b0011207c5f9a829cb90756a5cc6)) - clara.bayley
- move send/recv supers into seperate function with guard on comms > 1 - ([3bf7df7](https://github.com/yoctoyotta1024/CLEO/commit/3bf7df70993a7892f5622eab3b248716aeb8aafd)) - clara.bayley
- run fromfile example for longer and with 4 tasks - ([69a8382](https://github.com/yoctoyotta1024/CLEO/commit/69a83828be9100d2331e51274c4a35a37fffd5cd)) - clara.bayley
- helper functions for total_local_gridboxes and total_global_gridboxes - ([bd290d5](https://github.com/yoctoyotta1024/CLEO/commit/bd290d5152fa0b80baaa1c1000cece3e4e1e6c56)) - clara.bayley
- generalise couplingcomms for any gridbox maps - ([0754c4a](https://github.com/yoctoyotta1024/CLEO/commit/0754c4ad4aa6bb26e01b48ab4e54b377e3ad8e65)) - clara.bayley
- better use auto in examples - ([87f7398](https://github.com/yoctoyotta1024/CLEO/commit/87f7398046d205095a69dc9632aee4e5c3b35877)) - clara.bayley
- add to bash scripts for Levante the use openmpi compiler wrappers - ([b6d7e14](https://github.com/yoctoyotta1024/CLEO/commit/b6d7e14ee3446f005a7d09b997e51aaf29fdd062)) - clara.bayley
- added MPI capabilities to all roughpaper programs - ([ad28dc7](https://github.com/yoctoyotta1024/CLEO/commit/ad28dc730788c97cc9a27434801835e55888e13b)) - clara.bayley
- use new python module - ([dcfa7d2](https://github.com/yoctoyotta1024/CLEO/commit/dcfa7d2da008be34c91e832d7f0891721497ad3a)) - clara.bayley
- seperate steps in build CI - ([ccb73be](https://github.com/yoctoyotta1024/CLEO/commit/ccb73be05269990243f26a5e0f522f80485120e4)) - clara.bayley
- use pathlib for Paths properly - ([04b5e73](https://github.com/yoctoyotta1024/CLEO/commit/04b5e7313b05a4589fa8e5bde69b9b39f017f089)) - clara.bayley
- change levante account in bash scripts - ([52e6ace](https://github.com/yoctoyotta1024/CLEO/commit/52e6ace74b67fb23cf3c6999463ad2f07bc1a5d5)) - clara.bayley
- format figures - ([e2210ef](https://github.com/yoctoyotta1024/CLEO/commit/e2210efb92cff995b6002e4703d664dc2faa2fe0)) - clara.bayley
- add zXxXy dimensions in print statement - ([11dc5fe](https://github.com/yoctoyotta1024/CLEO/commit/11dc5fe56174a73098091081eac193687ca9345d)) - clara.bayley
- set irregular gbx boudndaries - ([78b07aa](https://github.com/yoctoyotta1024/CLEO/commit/78b07aa0d4dea1506cd30f0ccd30b828d549fa11)) - clara.bayley
- rename example fromfile -> fromfile_irreg - ([2f2550d](https://github.com/yoctoyotta1024/CLEO/commit/2f2550db56a205de2a15d89403589d43925a32f5)) - clara.bayley
- examples renaming to get rid of bad use of capital letters - ([91af179](https://github.com/yoctoyotta1024/CLEO/commit/91af179a42e223ddbd9ab6cfd1eaa8e494a83ab6)) - clara.bayley
- improve pre-commit hooks - ([f6d28be](https://github.com/yoctoyotta1024/CLEO/commit/f6d28be779f9b1d7adda960aa353700db344d0f8)) - clara.bayley
- added check to avoid sequential examples to be run with more than one MPI process - ([219c3c8](https://github.com/yoctoyotta1024/CLEO/commit/219c3c8c9d43e90687ff55afc7f69033c833050c)) - Wilton Jaciel Loch
- added MPI capabilities to all examples - ([48018c2](https://github.com/yoctoyotta1024/CLEO/commit/48018c22e90219a5246c07405ef1b04f8982b67b)) - Wilton Jaciel Loch
- added guard to test whether the sequential dataset has been included to allow sequential examples to run normally - ([e2e51d4](https://github.com/yoctoyotta1024/CLEO/commit/e2e51d4b9757f9607798ebc9cdbaa29f279cdd64)) - Wilton Jaciel Loch

- - -

## [v0.27.0](https://github.com/yoctoyotta1024/CLEO/compare/8fe37bd7e095b58363a798381730f706aaace06a..v0.27.0) - 2024-11-08
#### Features
- new bash to submit slurm for all examples - ([9443af2](https://github.com/yoctoyotta1024/CLEO/commit/9443af2827dd49936fdd20f224a648f51e823d2b)) - clara.bayley
- new pysd module to help with creating and ploting initial condition binary files - ([5f3949c](https://github.com/yoctoyotta1024/CLEO/commit/5f3949cc5666a6c7d8a65e92ffa5d7be66716ceb)) - clara.bayley
#### Miscellaneous Chores
- formatting - ([49959bd](https://github.com/yoctoyotta1024/CLEO/commit/49959bdbf33654d2b0d79cb9bf94d14f1a82ed72)) - clara.bayley
#### Refactoring
- use new python module - ([818bd3b](https://github.com/yoctoyotta1024/CLEO/commit/818bd3b332cc4f593258671eb0a6e8f14d5862ce)) - clara.bayley
- seperate steps in build CI - ([198df4d](https://github.com/yoctoyotta1024/CLEO/commit/198df4d81f1a5a0c30b8e50e74c6d60b8db165c9)) - clara.bayley
- use pathlib for Paths properly - ([83bc5dd](https://github.com/yoctoyotta1024/CLEO/commit/83bc5dd57e273da159abfc940f64b491331ad542)) - clara.bayley
- change levante account in bash scripts - ([8fe37bd](https://github.com/yoctoyotta1024/CLEO/commit/8fe37bd7e095b58363a798381730f706aaace06a)) - clara.bayley

- - -

## [v0.26.0](https://github.com/yoctoyotta1024/CLEO/compare/d720d22535e3698bf5066e31f4d41c4d53cc3faa..v0.26.0) - 2024-09-11
#### Bug Fixes
- change executable names in CI - ([642b5e1](https://github.com/yoctoyotta1024/CLEO/commit/642b5e1295447dd610c016b335b1a1169e19f458)) - clara.bayley
- typo in comment - ([80ecf65](https://github.com/yoctoyotta1024/CLEO/commit/80ecf653d00fe37187461d60d4a3570427f68b6f)) - clara.bayley
#### Documentation
- update build and executable names - ([e7d358e](https://github.com/yoctoyotta1024/CLEO/commit/e7d358eb11372aca3dc241c3efd16f436024c64c)) - clara.bayley
#### Features
- add fromfile_irreg to build CI check - ([a684930](https://github.com/yoctoyotta1024/CLEO/commit/a684930c01679b1f82fe298d1cea38cf9d7c0ad3)) - clara.bayley
- add cmake target for formfile_irreg example - ([34786e2](https://github.com/yoctoyotta1024/CLEO/commit/34786e2be179de5c25c33b9be1fc4a5cc1fd6020)) - clara.bayley
- new example for irregular grid version of fromfile example (for MPI devlopment) - ([3b05380](https://github.com/yoctoyotta1024/CLEO/commit/3b05380b107307c9f371da408fd8ff76359d39cc)) - clara.bayley
#### Refactoring
- format figures - ([477b29c](https://github.com/yoctoyotta1024/CLEO/commit/477b29c055ad820802041d93cee1e6c1bc244e49)) - clara.bayley
- add zXxXy dimensions in print statement - ([3fe2737](https://github.com/yoctoyotta1024/CLEO/commit/3fe273762825810848242e6382db7c1261aacfd0)) - clara.bayley
- set irregular gbx boudndaries - ([e287cab](https://github.com/yoctoyotta1024/CLEO/commit/e287cabc2b113f84a2f9649b12c69d1889e6d57b)) - clara.bayley
- rename example fromfile -> fromfile_irreg - ([de332ae](https://github.com/yoctoyotta1024/CLEO/commit/de332ae97bed58d9b7a3d2fa3317161a9eb29612)) - clara.bayley
- examples renaming to get rid of bad use of capital letters - ([d720d22](https://github.com/yoctoyotta1024/CLEO/commit/d720d22535e3698bf5066e31f4d41c4d53cc3faa)) - clara.bayley

- - -

## [v0.25.1](https://github.com/yoctoyotta1024/CLEO/compare/8cf9fc790d9de7578dd2f2c9bd59bfeeaa3fae7b..v0.25.1) - 2024-09-04
#### Bug Fixes
- fix sphinx dependencies after sphinx version 8 - ([54bb0fa](https://github.com/yoctoyotta1024/CLEO/commit/54bb0fa76172579ab0140f084c94aba1109ff4cf)) - clara.bayley
- Security vulnerability - ([9ab37dc](https://github.com/yoctoyotta1024/CLEO/commit/9ab37dc81f6478a180159fc53e280a7a6b16cf23)) - clara.bayley
#### Miscellaneous Chores
- formatting - ([b6210eb](https://github.com/yoctoyotta1024/CLEO/commit/b6210eb2904c7c3f66597e8a7ad3f0299cd01f46)) - clara.bayley
#### Refactoring
- improve pre-commit hooks - ([4a854c3](https://github.com/yoctoyotta1024/CLEO/commit/4a854c36ccae0e463ad202238109ccf664c0a6e9)) - clara.bayley
- move yac_raw_data_to_target_array into receive_yac_field function - ([963774d](https://github.com/yoctoyotta1024/CLEO/commit/963774d02d62a31d19a82db4a9205837069ce900)) - clara.bayley
- avoid unneccesary use of named variables - ([8cf9fc7](https://github.com/yoctoyotta1024/CLEO/commit/8cf9fc790d9de7578dd2f2c9bd59bfeeaa3fae7b)) - clara.bayley

- - -

## [v0.25.0](https://github.com/yoctoyotta1024/CLEO/compare/55cd54fed2074aa32c44d8398d2437c24e9c8c84..v0.25.0) - 2024-08-18
#### Bug Fixes
- correctly slice icon data to account for vertical levels being top down not bottom up - ([981f486](https://github.com/yoctoyotta1024/CLEO/commit/981f486106c9411a8811b731e84dda75f1c92bb5)) - clara.bayley
- correct ordering of yac_raw_data into target_array for each variable - ([3a111f5](https://github.com/yoctoyotta1024/CLEO/commit/3a111f586417aa28bdbde3588a99d0cefbcc34dc)) - clara.bayley
- add missin types - ([f598954](https://github.com/yoctoyotta1024/CLEO/commit/f5989545e4354607891629f03baff29c510dbea6)) - clara.bayley
- minor variable renaming - ([67ca555](https://github.com/yoctoyotta1024/CLEO/commit/67ca5551a047c57abba91d2645f72618e993546d)) - clara.bayley
- ensure gbxidxs for plotting are ints - ([2e4a1a9](https://github.com/yoctoyotta1024/CLEO/commit/2e4a1a9324c23e83e7cc4e38ca26f09325184900)) - clara.bayley
- ensure gbxidxs for plotting are ints - ([1ff8812](https://github.com/yoctoyotta1024/CLEO/commit/1ff88120d5cdd98f51631d3d6344e39c1e5477cc)) - clara.bayley
- use correct grid in tmp run script - ([63e5fe2](https://github.com/yoctoyotta1024/CLEO/commit/63e5fe2fd45e74c88a94027eb173dec76b7ede5c)) - clara.bayley
- minor bug fixes for typos and naming types for args into script - ([70914cf](https://github.com/yoctoyotta1024/CLEO/commit/70914cf5e55d68c4198f4ec2fc9248815ae206fa)) - clara.bayley
- don't activate cleoenv during compilation - ([b2f2946](https://github.com/yoctoyotta1024/CLEO/commit/b2f2946ef03fd332d93a81d861375f217aad0a24)) - clara.bayley
- correct gridfile for bubble - ([dd09574](https://github.com/yoctoyotta1024/CLEO/commit/dd09574b47b6325ffcd3f51a5f302dd3d0fc20a8)) - clara.bayley
- correct python path for yac - ([55cd54f](https://github.com/yoctoyotta1024/CLEO/commit/55cd54fed2074aa32c44d8398d2437c24e9c8c84)) - clara.bayley
#### Features
- chose file  for ICONN data fom arguments passed to python script - ([259ab37](https://github.com/yoctoyotta1024/CLEO/commit/259ab37fc879921a83062df11959b71da8456759)) - clara.bayley
#### Miscellaneous Chores
- extend bubble example run time - ([33c9cbb](https://github.com/yoctoyotta1024/CLEO/commit/33c9cbb49d46da54c6fc466e2c4f8c97774e8003)) - clara.bayley
- formatting - ([bdc10d1](https://github.com/yoctoyotta1024/CLEO/commit/bdc10d14a106ffb4dea3556a59723a2c218e19ff)) - clara.bayley
- formatting - ([e0c2cae](https://github.com/yoctoyotta1024/CLEO/commit/e0c2cae69e565735898efea7ab4d19340b5a2dcc)) - clara.bayley
- formatting - ([33c97c9](https://github.com/yoctoyotta1024/CLEO/commit/33c97c9c852511e64827ac805db10718e7f5d535)) - clara.bayley
- formatting - ([e1df3b3](https://github.com/yoctoyotta1024/CLEO/commit/e1df3b324dbd203a8acaf9e51db376da686abd04)) - clara.bayley
#### Refactoring
- bubble with higher resolution settings - ([d5a026c](https://github.com/yoctoyotta1024/CLEO/commit/d5a026c228b1cbbb3ae578b33cc7f5192b3dcfde)) - clara.bayley
- set good params for bubble example - ([df9f137](https://github.com/yoctoyotta1024/CLEO/commit/df9f1377bc7f66626e10c655a51e98bea1161b47)) - clara.bayley
- reorganise functionality to remove case switch - ([e74a3f2](https://github.com/yoctoyotta1024/CLEO/commit/e74a3f237fd8411d318e4309957bdcd957df0eb7)) - clara.bayley
- demand that yac is given max and min longitude and latitude in config params - ([3e67b02](https://github.com/yoctoyotta1024/CLEO/commit/3e67b02ebebdcaa38a8a47c1b7ff2501764e910c)) - clara.bayley
- change grid for cleo in bubble3d example - ([f1d9d9f](https://github.com/yoctoyotta1024/CLEO/commit/f1d9d9f7a5d884229d34927305aa42d50d686380)) - clara.bayley
- reorganise tmp run script for clarity - ([e4a2bf7](https://github.com/yoctoyotta1024/CLEO/commit/e4a2bf72c19d4459f2f22ba5182a92cdf57ca7cf)) - clara.bayley
- make ICON grid name an input variable and aadded print statement - ([cbc9c21](https://github.com/yoctoyotta1024/CLEO/commit/cbc9c212ef8d1dc4a3b5265732b0e3f11881571c)) - clara.bayley
- make ICON grid name an input variable and aadded print statement - ([7ffa41d](https://github.com/yoctoyotta1024/CLEO/commit/7ffa41d07d6712d6fa4cb49476f815b144b6cb39)) - clara.bayley
- make yac_bubble_data_reader python script more general + formatting - ([8f8b6bf](https://github.com/yoctoyotta1024/CLEO/commit/8f8b6bf05ec487670a47d43cc9c71a8298239395)) - clara.bayley
- remove make clean from tmp file - ([dda8571](https://github.com/yoctoyotta1024/CLEO/commit/dda857127c289a240e291f2c19870d3e2102c1d1)) - clara.bayley
- change obsstep, coupling step and add another superdroplet observer - ([cd7fc9d](https://github.com/yoctoyotta1024/CLEO/commit/cd7fc9dbea79459ac45a25058a2d5664de1cbd8b)) - clara.bayley
- make yac script compatible with Torus Triangles gridfile - ([ad01628](https://github.com/yoctoyotta1024/CLEO/commit/ad0162814eecf1c25f0b646762c3d9add23cfdb9)) - clara.bayley

- - -

## [v0.24.0](https://github.com/yoctoyotta1024/CLEO/compare/aec716f2a6071ccd05e18c2406c3024d0e092932..v0.24.0) - 2024-08-15
#### Bug Fixes
- delete yac_version after moving python bindings into yac folder - ([a5e4bc7](https://github.com/yoctoyotta1024/CLEO/commit/a5e4bc7ef24fe8aeb05f185f6556e87ad2669dd4)) - clara.bayley
- debugging build ci fail with latest sphinx - ([3a7ea19](https://github.com/yoctoyotta1024/CLEO/commit/3a7ea19816cf672c1d3123eb6ce258bbbac75b87)) - clara.bayley
- debugging build ci fail with latest sphinx - ([be7706e](https://github.com/yoctoyotta1024/CLEO/commit/be7706eb10885b73e44b3627d6501d0e0a5a99a8)) - clara.bayley
- debugging build ci fail with latest sphinx - ([b2f9dd5](https://github.com/yoctoyotta1024/CLEO/commit/b2f9dd5baf5a51993d652c72143f4c39fe0c4784)) - clara.bayley
- docs fix typo - ([7303dc3](https://github.com/yoctoyotta1024/CLEO/commit/7303dc37688079bf0c30032935dd1fb56fd6e8a7)) - clara.bayley
- bubble tmp bash script working - ([402fe2a](https://github.com/yoctoyotta1024/CLEO/commit/402fe2aedab6857cf8f8f92f39c4cfff09d48db2)) - clara.bayley
- add note on how to compile without loading cleoenv - ([430bcd5](https://github.com/yoctoyotta1024/CLEO/commit/430bcd5f1921ce8b2632c800bb9886ea8722f64a)) - clara.bayley
#### Features
- raw bubble script working - ([53474be](https://github.com/yoctoyotta1024/CLEO/commit/53474bedd202ade5360de0a1fc8c15224ecbb625)) - clara.bayley
- new explicit bash for debugging bubble run - ([9ec7225](https://github.com/yoctoyotta1024/CLEO/commit/9ec722561d06c86b15aab958dd1337e3e0576fd9)) - clara.bayley
- add module purge into tmp bash - ([782c997](https://github.com/yoctoyotta1024/CLEO/commit/782c9970c90683cc5cb382b8b5b7f76da27a6fd1)) - clara.bayley
#### Miscellaneous Chores
- delet coments - ([d6382e6](https://github.com/yoctoyotta1024/CLEO/commit/d6382e6fe298dfa92aaabcb24caab1fe0745a967)) - clara.bayley
- delete unwanted comment - ([7657f23](https://github.com/yoctoyotta1024/CLEO/commit/7657f2359542dff96502741205a5fd21abdc808b)) - clara.bayley
- uncomment yaxt install - ([3ec8d71](https://github.com/yoctoyotta1024/CLEO/commit/3ec8d713362e4d3b8270858230e2fbcc23d58206)) - clara.bayley
- comment with example of yac install call - ([f872ed7](https://github.com/yoctoyotta1024/CLEO/commit/f872ed7b26b3de48f29a0febfc64af2c099df8c6)) - clara.bayley
- comment for includes needed to run example with yac - ([58dbab6](https://github.com/yoctoyotta1024/CLEO/commit/58dbab6b30cc5dfa0d491f050b3da8a32fda346e)) - clara.bayley
#### Refactoring
- remove verbose bash script in install yac - ([5c2445d](https://github.com/yoctoyotta1024/CLEO/commit/5c2445d645b5058fb8fceaee2311e77c2d7d2f99)) - clara.bayley
- generalise temporary bubble test script - ([d818018](https://github.com/yoctoyotta1024/CLEO/commit/d8180189cca27ccd27a19922eb21446a5e21a73b)) - clara.bayley
- all stages of bubble3d in tmp script - ([31fa121](https://github.com/yoctoyotta1024/CLEO/commit/31fa121eea81312edf84608f139354547ec01dd7)) - clara.bayley
- change source paths for examples - ([bb7df5c](https://github.com/yoctoyotta1024/CLEO/commit/bb7df5ce706f9dfa593c5fb3f468027aa22f384b)) - clara.bayley
- delete unwanted compiler flags for yac installation - ([e1d6efe](https://github.com/yoctoyotta1024/CLEO/commit/e1d6efeb105f0a5be1320ae70ba1a38c2ea4075c)) - clara.bayley
- use set in bash script to print commands - ([2b05f9d](https://github.com/yoctoyotta1024/CLEO/commit/2b05f9d2a2fca00ec24cf7c797b089b29b6b85d5)) - clara.bayley
- enable python bindings in yac build - ([ae26dee](https://github.com/yoctoyotta1024/CLEO/commit/ae26deebfe743152f53f1a6bb4509d54d2e73eab)) - clara.bayley
- update yac version and pythonpath export - ([aec716f](https://github.com/yoctoyotta1024/CLEO/commit/aec716f2a6071ccd05e18c2406c3024d0e092932)) - clara.bayley

- - -

## [v0.23.2](https://github.com/yoctoyotta1024/CLEO/compare/597b43cbd9bde146c122d8d94ae65b3c3afa9976..v0.23.2) - 2024-07-24
#### Bug Fixes
- corrected templating over store of monitoring mass moment xarrays - ([597b43c](https://github.com/yoctoyotta1024/CLEO/commit/597b43cbd9bde146c122d8d94ae65b3c3afa9976)) - clara.bayley

- - -

## [v0.23.1](https://github.com/yoctoyotta1024/CLEO/compare/605b536b4fa564568a92e76cd9cf1915689426ad..v0.23.1) - 2024-07-19
#### Bug Fixes
- remove units of totmass_condensed - ([605b536](https://github.com/yoctoyotta1024/CLEO/commit/605b536b4fa564568a92e76cd9cf1915689426ad)) - clara.bayley

- - -

## [v0.23.0](https://github.com/yoctoyotta1024/CLEO/compare/e9c9dad54d10db958df7f024044feef653426644..v0.23.0) - 2024-07-19
#### Features
- new monitor to observe massmoments of raindrop size distribution during motion and microphysics - ([23db516](https://github.com/yoctoyotta1024/CLEO/commit/23db5164bdb2126587b95d6f7692a3c5259ab42b)) - clara.bayley
- new monitors xarrays for writing rain mass moments to dataset - ([0eb00cb](https://github.com/yoctoyotta1024/CLEO/commit/0eb00cbc2aef629f21f659b8d7c7f30e16347348)) - clara.bayley
- new monitors views for calculating rain mass moments - ([e9c9dad](https://github.com/yoctoyotta1024/CLEO/commit/e9c9dad54d10db958df7f024044feef653426644)) - clara.bayley
#### Refactoring
- use new observer in roughpaper src main for example - ([7f587cb](https://github.com/yoctoyotta1024/CLEO/commit/7f587cbb93a7d1aca6c2f2f9fec568fed5b4841f)) - clara.bayley
- template over xarray type for monitoring mass moments - ([01dfd13](https://github.com/yoctoyotta1024/CLEO/commit/01dfd139f1da9b22e0634192d03b32837fd3c7f2)) - clara.bayley

- - -

## [v0.22.0](https://github.com/yoctoyotta1024/CLEO/compare/e80b45263ba73cbf0f933714d45bea13d35dd487..v0.22.0) - 2024-07-09
#### Continuous Integration
- removing now inexistent yac examples - ([be38da0](https://github.com/yoctoyotta1024/CLEO/commit/be38da091294569f5ee2e2810f8be926a4576b76)) - wiltonloch
#### Features
- files created for running bubble3d example through python scripts like for other examples - ([15aff21](https://github.com/yoctoyotta1024/CLEO/commit/15aff211e90112d95de69b71b5f43689f0314a32)) - clara.bayley
#### Miscellaneous Chores
- restore fromfile example's CMakeLists.txt - ([96e3dd0](https://github.com/yoctoyotta1024/CLEO/commit/96e3dd0f5666d98c08767a71a0feaf4d1925f3b9)) - clara.bayley
- restore fromfile example - ([0cd1722](https://github.com/yoctoyotta1024/CLEO/commit/0cd17222e8c85b2236056042f5f8e8c15351b7bc)) - clara.bayley
- update todo note - ([9ebee4d](https://github.com/yoctoyotta1024/CLEO/commit/9ebee4d45edac8c916016727d8bbf595725c4a8e)) - clara.bayley
- rename file for consistency - ([2fe57d6](https://github.com/yoctoyotta1024/CLEO/commit/2fe57d65a94e92baaed9a6b391a4aa9564613862)) - clara.bayley
- delete unused files - ([ebe4583](https://github.com/yoctoyotta1024/CLEO/commit/ebe4583ee8faff13ff966a8a491810daa24e3a83)) - clara.bayley
- format header - ([7f33833](https://github.com/yoctoyotta1024/CLEO/commit/7f33833e7f0df6173d0c380e7c78ca1797c204df)) - clara.bayley
- format header - ([f566239](https://github.com/yoctoyotta1024/CLEO/commit/f566239aaa6a00d4179d74383ae313b80155f38b)) - clara.bayley
- delete already deleted subdir from cmake - ([cdd81bc](https://github.com/yoctoyotta1024/CLEO/commit/cdd81bc70d681485611459a6a25229c74982f7d7)) - clara.bayley
- rename executable to be consistent with other examples - ([7d10046](https://github.com/yoctoyotta1024/CLEO/commit/7d1004679fb419da7b4cc505d7a0c2cd8bc53a00)) - clara.bayley
- rename bubble_3d to bubble3d to be consistent with other examples - ([026e9d2](https://github.com/yoctoyotta1024/CLEO/commit/026e9d2e2cec7682a3d6797828b6d7ef0c8aedf5)) - clara.bayley
- simplified yac example folder and renamed it to bubble_3d - ([8dc0692](https://github.com/yoctoyotta1024/CLEO/commit/8dc069248316a8ea3a727d25c0cce8a6a11055e6)) - wiltonloch
- removed all yac mentions in the fromfile example - ([8677e3c](https://github.com/yoctoyotta1024/CLEO/commit/8677e3c565d27bf5022a95b0e4f971f3edfc8371)) - wiltonloch
- moved fromfile example from inside yac to dedicated example folder - ([5198220](https://github.com/yoctoyotta1024/CLEO/commit/5198220f1b47ebf747490d1dd9d458532ef9828a)) - wiltonloch
- removed yac divfreemotion stale example - ([e80b452](https://github.com/yoctoyotta1024/CLEO/commit/e80b45263ba73cbf0f933714d45bea13d35dd487)) - wiltonloch
#### Refactoring
- add fromfile to CI builds - ([0fb1168](https://github.com/yoctoyotta1024/CLEO/commit/0fb11680293af85a5b91a32f17b5c70326230fba)) - clara.bayley
- delete unwanted example of fromfile 3d dynamics - ([ea9176d](https://github.com/yoctoyotta1024/CLEO/commit/ea9176dd40f75648bfec941d47d49356f3927bb0)) - clara.bayley

- - -

## [v0.21.0](https://github.com/yoctoyotta1024/CLEO/compare/d8908a94f520210b94193916644dceb2d7c1ac76..v0.21.0) - 2024-06-27
#### Bug Fixes
- fixed coupling dimension order and added enum labels for indexing - ([1dcb012](https://github.com/yoctoyotta1024/CLEO/commit/1dcb012192b3931db1da5b9dca9fdffcb520d1e9)) - wiltonloch
- added conversion factor to receive_yac_field to get data in the correct units for CLEO - ([e786de4](https://github.com/yoctoyotta1024/CLEO/commit/e786de4f762f0f08b926a9e08ff2cd461e5fc869)) - wiltonloch
- added explicit cpp std endl to avoid output srun's multicomponent output suppression - ([16a87b8](https://github.com/yoctoyotta1024/CLEO/commit/16a87b83f34eb7006bf0fe92e20935bb12be9255)) - wiltonloch
- added more robust comparison for NaN values in the yac coupling - ([b6feaf5](https://github.com/yoctoyotta1024/CLEO/commit/b6feaf502eb7b7426b02d4364e549d55298d906b)) - wiltonloch
#### Features
- **(config)** allowing partial boundaries to be defined for the CLEO YAC grid - ([d2bdcb7](https://github.com/yoctoyotta1024/CLEO/commit/d2bdcb748bc91650a63fbf9cc3c3043c1cdb0872)) - wiltonloch
#### Miscellaneous Chores
- use cleo project for binary and source directories in cmake - ([33e0a58](https://github.com/yoctoyotta1024/CLEO/commit/33e0a58dc915aa97f2b163e2c97c2fb404a67e80)) - clara.bayley
- tidy up includes - ([2ec727b](https://github.com/yoctoyotta1024/CLEO/commit/2ec727bc2df4b3617a4fd83a54ccc36c9e7d020c)) - clara.bayley
- correct includes and formatting - ([d8908a9](https://github.com/yoctoyotta1024/CLEO/commit/d8908a94f520210b94193916644dceb2d7c1ac76)) - clara.bayley
#### Refactoring
- renamed subroutine that receives all the fields from YAC - ([976fe21](https://github.com/yoctoyotta1024/CLEO/commit/976fe218dae19267cf806bf4fec85817950813d1)) - wiltonloch
- changed field and coupling timesteps to match the ones in ICON - ([b1fb996](https://github.com/yoctoyotta1024/CLEO/commit/b1fb996be81fbda84db5de9bf21b1e3c82a99a6b)) - wiltonloch
- changed python reader script component and grid names to match ICON's - ([eeb3475](https://github.com/yoctoyotta1024/CLEO/commit/eeb3475252176002e26463dd93fb7d65e4cf00e7)) - wiltonloch
- moved yac calendar and datetime definition from CLEO to the reader python script - ([22efad5](https://github.com/yoctoyotta1024/CLEO/commit/22efad5edbd298355090ad4b8364a51023c2e9d8)) - wiltonloch
- update method to set library path - ([84c0669](https://github.com/yoctoyotta1024/CLEO/commit/84c06690a55e7d804d6c5c4c79875e0a8e62d5a0)) - clara.bayley

- - -

## [v0.20.0](https://github.com/yoctoyotta1024/CLEO/compare/8be2d7068d098a9a80c8abfe5b3aa64b86954ee7..v0.20.0) - 2024-06-21
#### Features
- add binary dir to cmake for CLEO externs - ([5cb5b52](https://github.com/yoctoyotta1024/CLEO/commit/5cb5b52c984d03ee6bbddfdd933473b2858df388)) - clara.bayley
#### Miscellaneous Chores
- format .gitignore - ([8be2d70](https://github.com/yoctoyotta1024/CLEO/commit/8be2d7068d098a9a80c8abfe5b3aa64b86954ee7)) - clara.bayley
#### Refactoring
- move src into roughpaper - ([102ad41](https://github.com/yoctoyotta1024/CLEO/commit/102ad41b8df53f16a2978ae6f51ed080642eb112)) - clara.bayley
- move src into roughpaper - ([1d4e3a0](https://github.com/yoctoyotta1024/CLEO/commit/1d4e3a02647ca101487979fc0c77a1cd2020b5ae)) - clara.bayley
- change compiler flags for correctness and debugging - ([0b5931b](https://github.com/yoctoyotta1024/CLEO/commit/0b5931b2f686f66402fcca3f5847cb72d8c5b709)) - clara.bayley
- move roughpaper into roughpaper/scratch - ([c657fd2](https://github.com/yoctoyotta1024/CLEO/commit/c657fd29ce22f0c51ab0fad8ed9ac4c4ddbf0dfd)) - clara.bayley
- move roughpaper into roughpaper/scratch - ([723f7d4](https://github.com/yoctoyotta1024/CLEO/commit/723f7d46991ab4d5605daeb29ccec3ae6ccb6e1b)) - clara.bayley

- - -

## [v0.19.0](https://github.com/yoctoyotta1024/CLEO/compare/eece61da0c37e039b8327af87d03cf558833297a..v0.19.0) - 2024-06-21
#### Features
- rough paper hpp to print size of gridboxes and superdroplets - ([94615ff](https://github.com/yoctoyotta1024/CLEO/commit/94615ffc9b5f98f8ee8aa5b28cdd1263c4b1d1de)) - clara.bayley
- rough paper hpp to print size of gridboxes and superdroplets - ([eece61d](https://github.com/yoctoyotta1024/CLEO/commit/eece61da0c37e039b8327af87d03cf558833297a)) - clara.bayley

- - -

## [v0.18.1](https://github.com/yoctoyotta1024/CLEO/compare/38b44b63d0bc5ba28187628564679bd8506b4063..v0.18.1) - 2024-06-21
#### Bug Fixes
- add fallthrough statements to show logic of switch is intentional - ([38b44b6](https://github.com/yoctoyotta1024/CLEO/commit/38b44b63d0bc5ba28187628564679bd8506b4063)) - clara.bayley
#### Refactoring
- more clarity and supress unused parameter warning in test build - ([27b6e25](https://github.com/yoctoyotta1024/CLEO/commit/27b6e25450f3bf7f97d286a58a70d102b4060f39)) - clara.bayley

- - -

## [v0.18.0](https://github.com/yoctoyotta1024/CLEO/compare/edb4dd3654440336ad52ab07f309532509014326..v0.18.0) - 2024-06-21
#### Features
- new helper script to run examples - ([5eb6ecb](https://github.com/yoctoyotta1024/CLEO/commit/5eb6ecb19ea10831ee72f71a31958470dfa0f9d7)) - clara.bayley
#### Refactoring
- move is_null_supers function content into collisions and delete redundant file - ([553cab0](https://github.com/yoctoyotta1024/CLEO/commit/553cab03ba4db8df44ba0bea785b2cf2cb23721a)) - clara.bayley
- move is_null_superdrop function to coalescence - ([ce99402](https://github.com/yoctoyotta1024/CLEO/commit/ce994023e9eb5e4ea257e39c3facf62ef50eb4de)) - clara.bayley
- minor doc fix and more explicit variable naming - ([1c89e09](https://github.com/yoctoyotta1024/CLEO/commit/1c89e0948d9bd4e39fcd928471c9413b0414bdd7)) - clara.bayley
- reduce minsubstep in speed test example - ([edb4dd3](https://github.com/yoctoyotta1024/CLEO/commit/edb4dd3654440336ad52ab07f309532509014326)) - clara.bayley

- - -

## [v0.17.0](https://github.com/yoctoyotta1024/CLEO/compare/4e9c3712c9acb976c71612cfe3fc59d40aae6d25..v0.17.0) - 2024-06-18
#### Bug Fixes
- fixed bug in substepping routine where incorrect rprev was used - ([9a9bf17](https://github.com/yoctoyotta1024/CLEO/commit/9a9bf174ab30a761fc937d9d0c107b9c21a5ee6c)) - clara.bayley
#### Continuous Integration
- added more restrictive compiler flags to treat all warnings as errors - ([9f6e01a](https://github.com/yoctoyotta1024/CLEO/commit/9f6e01ad633114969a5ceb5412348aa95de02a2a)) - wiltonloch
#### Documentation
- fix docstring typos - ([64b2daf](https://github.com/yoctoyotta1024/CLEO/commit/64b2daf0c0f59e69d3c3c79cd55edb1df36cd430)) - clara.bayley
#### Features
- new condensation method complete. removed unnecessary initial guess in substepping routine - ([f8034ef](https://github.com/yoctoyotta1024/CLEO/commit/f8034ef5b6f77708553fd1edb693df4365a2882d)) - clara.bayley
- adaptive sub-timestepping routine for solving non-unique g(Z) in implicit method - ([4cb6f2d](https://github.com/yoctoyotta1024/CLEO/commit/4cb6f2d4ae5d678b629f140868631f8e1a000ed1)) - clara.bayley
- adaptive sub-timestepping routine for solving non-unique g(Z) in implicit method - ([67fcf2b](https://github.com/yoctoyotta1024/CLEO/commit/67fcf2b1578b38111d264d18178ae75c52675069)) - clara.bayley
- add in tests of uniqueness to condensation ODE solving - ([153677e](https://github.com/yoctoyotta1024/CLEO/commit/153677e5f1f5541419ee3cfaa36c8f104676eb78)) - clara.bayley
#### Miscellaneous Chores
- **(yac_coupling)** added correct unsigned type to sizes and iterators - ([f5880ab](https://github.com/yoctoyotta1024/CLEO/commit/f5880abcf82ba094769d2af8972614d5c6fa6885)) - wiltonloch
- **(yac_coupling)** removing double declaration of coordinate bounds variables - ([63827e8](https://github.com/yoctoyotta1024/CLEO/commit/63827e8be0b126fc1bcbe3125911e0252735bfa0)) - wiltonloch
- formatting - ([f6d2c03](https://github.com/yoctoyotta1024/CLEO/commit/f6d2c03a6ad767602ba693c9ac151346883b184b)) - clara.bayley
- comment formatting - ([a94c0c4](https://github.com/yoctoyotta1024/CLEO/commit/a94c0c40d0aff901a5db4e273051c3c4180d0a81)) - clara.bayley
#### Refactoring
- nsupers correct for condensation testing setup - ([2df742f](https://github.com/yoctoyotta1024/CLEO/commit/2df742fef1e1f40cded9a5a8eec669f9973dd4c1)) - clara.bayley
- standard config for condensation - ([9f08cd4](https://github.com/yoctoyotta1024/CLEO/commit/9f08cd4093863bc15c4a6dc75a1e8c4901036e07)) - clara.bayley
- update config params for condensation's implicit method - ([d79a3c0](https://github.com/yoctoyotta1024/CLEO/commit/d79a3c07aef93aa9a14f3cdca562d252801e3a2f)) - clara.bayley
- reorganise functions for implicit euler method, work in progress - ([5a0e2e0](https://github.com/yoctoyotta1024/CLEO/commit/5a0e2e02e4c17b6184a293f864220ee92208f88d)) - clara.bayley
- using adia0D 0-D model setup for testing - ([cfdaa47](https://github.com/yoctoyotta1024/CLEO/commit/cfdaa47bbfde540e2e73a90adb5b8ad48927ede5)) - clara.bayley
- using adia0D 0-D model setup for testing - ([4e9c371](https://github.com/yoctoyotta1024/CLEO/commit/4e9c3712c9acb976c71612cfe3fc59d40aae6d25)) - clara.bayley

- - -

## [v0.16.1](https://github.com/yoctoyotta1024/CLEO/compare/a021794b0cd03474220ceccdc3d5eaab859a48d5..v0.16.1) - 2024-06-17
#### Bug Fixes
- fix missing re-scaling factor in phi calculation - ([a021794](https://github.com/yoctoyotta1024/CLEO/commit/a021794b0cd03474220ceccdc3d5eaab859a48d5)) - clara.bayley
#### Miscellaneous Chores
- docstring - ([89b52b4](https://github.com/yoctoyotta1024/CLEO/commit/89b52b455699bd6850a45c28c75e672b69dd3933)) - clara.bayley
- kokkos namespace explicit - ([a452daf](https://github.com/yoctoyotta1024/CLEO/commit/a452dafd2a4a8ee4bf8e2938f71773dfe25abb7f)) - clara.bayley

- - -

## [v0.16.0](https://github.com/yoctoyotta1024/CLEO/compare/aea9fd925dd71f85beede067e3a8992847d41ed4..v0.16.0) - 2024-06-17
#### Bug Fixes
- typos in executables - ([18f6072](https://github.com/yoctoyotta1024/CLEO/commit/18f60721d03160917e1091fc47a5933d5bbe38be)) - clara.bayley
- typo in build for CI - ([5ffc281](https://github.com/yoctoyotta1024/CLEO/commit/5ffc281532e1e4d5870e6fa1d7fd8219de9d8ded)) - clara.bayley
- set brekaup params in config construction (also minor formatting) - ([51559cd](https://github.com/yoctoyotta1024/CLEO/commit/51559cdc71bd1a838f9c11f478c43af44257c5ca)) - clara.bayley
#### Features
- add long kernel to breakup example - ([9b24c0c](https://github.com/yoctoyotta1024/CLEO/commit/9b24c0c9fa71ca19d6c1edd0b73e0d3ef814e2f5)) - clara.bayley
- more plots for breakup example - ([6471a14](https://github.com/yoctoyotta1024/CLEO/commit/6471a14e88597b4b1c2e480098336fa16677c5be)) - clara.bayley
- more plots for breakup example - ([9ac3f98](https://github.com/yoctoyotta1024/CLEO/commit/9ac3f98c36e62be411d1d83ebba2949b5ccb0473)) - clara.bayley
- include szakallurbich and testikstraub executables in breakup example - ([3999e55](https://github.com/yoctoyotta1024/CLEO/commit/3999e55948cae12bf0a28b8eebc629f3447f8dba)) - clara.bayley
- seperate cmake for boxmodelcollisions executable - ([b25719c](https://github.com/yoctoyotta1024/CLEO/commit/b25719cc8ff618d54f4bd0842aea24cc9bad529b)) - clara.bayley
- allow optional constnfrags nfrags a config parameter - ([0ad3329](https://github.com/yoctoyotta1024/CLEO/commit/0ad33298a0432f00ec05fbf608109c8c82286002)) - clara.bayley
- add new examples to CI build - ([3a48037](https://github.com/yoctoyotta1024/CLEO/commit/3a480377970fa76352afcbbc49001ecb0e38088a)) - clara.bayley
- include breakup in lowlist example - ([ab28c5e](https://github.com/yoctoyotta1024/CLEO/commit/ab28c5effb08dfcc5de3058d9df20c99c59bfec1)) - clara.bayley
- include breakup in lowlist example - ([c5a5dab](https://github.com/yoctoyotta1024/CLEO/commit/c5a5dab7d40db69eb4639deeced3129c11dd1dd4)) - clara.bayley
- new files for breakup executables - ([aea9fd9](https://github.com/yoctoyotta1024/CLEO/commit/aea9fd925dd71f85beede067e3a8992847d41ed4)) - clara.bayley
#### Miscellaneous Chores
- format - ([73f765f](https://github.com/yoctoyotta1024/CLEO/commit/73f765fcf13b0228e476e29bf6357761a7f763ba)) - clara.bayley
#### Performance Improvements
- beautify figures - ([54586f7](https://github.com/yoctoyotta1024/CLEO/commit/54586f7974d957b5ccfb1972a1f904356cf45a93)) - clara.bayley
#### Refactoring
- minor reordering of line styles - ([6b5113d](https://github.com/yoctoyotta1024/CLEO/commit/6b5113d1b58c1be15be23d251b9dc437b0b619e7)) - clara.bayley
- better plotting funcs - ([e8be503](https://github.com/yoctoyotta1024/CLEO/commit/e8be5030d599e6867d981529f74a1735974a5098)) - clara.bayley
- configure microphys for new breakup examples - ([6f9a436](https://github.com/yoctoyotta1024/CLEO/commit/6f9a4361c237075577eef57a48b873acf093409e)) - clara.bayley
- change nsupers in shima 2nd example - ([dc3fe62](https://github.com/yoctoyotta1024/CLEO/commit/dc3fe628b50632f06134868b51e3a1aae3873c74)) - clara.bayley

- - -

## [v0.15.0](https://github.com/yoctoyotta1024/CLEO/compare/f9fabde881fafaf459dbaaad846e72a3d38dd5f0..v0.15.0) - 2024-06-16
#### Documentation
- fixes to minor typos and examples docs - ([8422a27](https://github.com/yoctoyotta1024/CLEO/commit/8422a278c649b88828d5988d1449688433ad4abd)) - clara.bayley
#### Features
- new method for initial SD conditions for shima 2009 example - ([1dd7769](https://github.com/yoctoyotta1024/CLEO/commit/1dd7769f4893767ed516db0156d27a3bc69b5e0c)) - clara.bayley
#### Miscellaneous Chores
- fix formatting - ([9ab82ad](https://github.com/yoctoyotta1024/CLEO/commit/9ab82adbc02ec5feab79b3fa79b8c2009ab54522)) - clara.bayley
#### Performance Improvements
- configuration of shima 2009 example altered slightly - ([15fa197](https://github.com/yoctoyotta1024/CLEO/commit/15fa197594b6094ca50728cb47b9ea4e9dcd6d3b)) - clara.bayley
#### Refactoring
- split shima2009 examples from breakup example - ([f9fabde](https://github.com/yoctoyotta1024/CLEO/commit/f9fabde881fafaf459dbaaad846e72a3d38dd5f0)) - clara.bayley

- - -

## [v0.14.0](https://github.com/yoctoyotta1024/CLEO/compare/98566bb40ae938dbfd6065bdeb0efdfa46b68385..v0.14.0) - 2024-06-16
#### Features
- created subroutines to receive multiple horizontal levels from yac at once using yac collections - ([70cfa84](https://github.com/yoctoyotta1024/CLEO/commit/70cfa8406b964854b8df5f86f3525ee68b684e7f)) - wiltonloch
- changed cleo coupling to receive data from ICON's bubble test data reader - ([2bbf2bd](https://github.com/yoctoyotta1024/CLEO/commit/2bbf2bd9872ba789dc07211d51c4cff3a76251ad)) - wiltonloch
- added new python script to read data from ICON's bubble test - ([98566bb](https://github.com/yoctoyotta1024/CLEO/commit/98566bb40ae938dbfd6065bdeb0efdfa46b68385)) - wiltonloch
#### Miscellaneous Chores
- removed vertical slice-based subroutines to receive fields from yac - ([cc7ce27](https://github.com/yoctoyotta1024/CLEO/commit/cc7ce273b0200b0015358e218185a4219651f79f)) - wiltonloch
#### Performance Improvements
- added yac data containers as members of CartesianDynamics to have only one allocation and deallocation - ([6bed606](https://github.com/yoctoyotta1024/CLEO/commit/6bed6064a5f0146763fa5d7f0bc40bf1669724f0)) - wiltonloch
#### Refactoring
- redefined fields to receive all vertical levels at once - ([dbb572a](https://github.com/yoctoyotta1024/CLEO/commit/dbb572a555533f3a8c7e327f2e41ecda7df34a77)) - wiltonloch

- - -

## [v0.13.0](https://github.com/yoctoyotta1024/CLEO/compare/b8cdcab0aedab3e2f0f2e0fc9086a06f0fe566d6..v0.13.0) - 2024-06-11
#### Features
- optional lat lon bound parameters applied to vertex coordinates creation - ([cb88b57](https://github.com/yoctoyotta1024/CLEO/commit/cb88b576856d577c621e20aa4bb4d618efd0d50f)) - wiltonloch
- added lat and lon bounds as optional parameters to yac dynamics - ([47f5b77](https://github.com/yoctoyotta1024/CLEO/commit/47f5b77391a90f499e50108240b469be9cc29d88)) - wiltonloch
#### Miscellaneous Chores
- renamed python data reader specifying target cleo data - ([05fef44](https://github.com/yoctoyotta1024/CLEO/commit/05fef44fb967d8cb0984bd6630c240a7e4240b88)) - wiltonloch
#### Refactoring
- added explit lat and lon bounds for vertex coordinates calculations - ([869854a](https://github.com/yoctoyotta1024/CLEO/commit/869854a5aa6523dd2f2355a302f8712ba87a7e4e)) - wiltonloch
- encapsulated vertex coordinates calculation - ([751e426](https://github.com/yoctoyotta1024/CLEO/commit/751e426093b0bd329d0836888fd55ed1335fb651)) - wiltonloch
- made cell center lat and lon calculations dependent only on vertex lat and lon - ([5364e6a](https://github.com/yoctoyotta1024/CLEO/commit/5364e6a6e21d2467b06fe6dee6eced3a78332909)) - wiltonloch
- encapsulated grid and points definition and removed vertex lat and lon arrays from CartesianDynamics - ([4c9d488](https://github.com/yoctoyotta1024/CLEO/commit/4c9d488fadc8200019ca7449fbc5f0587d92eabe)) - wiltonloch
- grouped yac id declarations and replaced total cells and edges by yac calls for target arrays creation - ([b8cdcab](https://github.com/yoctoyotta1024/CLEO/commit/b8cdcab0aedab3e2f0f2e0fc9086a06f0fe566d6)) - wiltonloch

- - -

## [v0.12.0](https://github.com/yoctoyotta1024/CLEO/compare/4a7710eb552ff14fc2caa21baf712b2d86ecf663..v0.12.0) - 2024-06-06
#### Features
- new bash script to run yac divfree2d example - ([4a7710e](https://github.com/yoctoyotta1024/CLEO/commit/4a7710eb552ff14fc2caa21baf712b2d86ecf663)) - clara.bayley
#### Miscellaneous Chores
- add notes - ([84160fd](https://github.com/yoctoyotta1024/CLEO/commit/84160fdbc191108755d1d60904b664454e8ab41d)) - clara.bayley

- - -

## [v0.11.0](https://github.com/yoctoyotta1024/CLEO/compare/5ddd84535e29462079c6d61a60fcdd3c4bfcd3e3..v0.11.0) - 2024-06-06
#### Bug Fixes
- corrected args passed to run speedtest example - ([fa5e4c5](https://github.com/yoctoyotta1024/CLEO/commit/fa5e4c5ba6583eaeb2cc62a451528b31e0c47121)) - clara.bayley
- remove unwanted single thread commands - ([648045a](https://github.com/yoctoyotta1024/CLEO/commit/648045ab2add330f3770d589aa7d75cfcad085d5)) - clara.bayley
- missing pass by reference for xzarr - ([53a72fc](https://github.com/yoctoyotta1024/CLEO/commit/53a72fc0e4ab98ba51cf75681fa1001c89db3539)) - clara.bayley
- minor bug fixes - ([2e956f6](https://github.com/yoctoyotta1024/CLEO/commit/2e956f6b53773d7822826bde467cb79181b7817c)) - clara.bayley
- sdmmonitor concept cannot take d_gbxs in constraints - ([51cbb09](https://github.com/yoctoyotta1024/CLEO/commit/51cbb09a87f39cfc71800ef70dd186dbecefb861)) - clara.bayley
- minor bug fixes e.g. capture pointer to class instance in lambdas - ([30567a7](https://github.com/yoctoyotta1024/CLEO/commit/30567a7eebda686d81f457bea9b25fbd52434d7a)) - clara.bayley
- single thread barrier to monitor condensation - ([5fd86bb](https://github.com/yoctoyotta1024/CLEO/commit/5fd86bb33d530985f6a534efac1f8dd3d2e88df4)) - clara.bayley
- count is modifyable in view - ([b95b6f2](https://github.com/yoctoyotta1024/CLEO/commit/b95b6f25917a7ba661bb56154be5a39dba319388)) - clara.bayley
#### Documentation
- note on missing constraint on SDMMonitor - ([020658b](https://github.com/yoctoyotta1024/CLEO/commit/020658b3cf4f9d030f32515e4695c7dc618f4e27)) - clara.bayley
#### Features
- new files for monitoring mass moments during SDM - ([5919ca9](https://github.com/yoctoyotta1024/CLEO/commit/5919ca9ac8dcc429978f16eaea9e33c7adacb3cc)) - clara.bayley
- new files for monitoring mass moments during SDM - ([5ddd845](https://github.com/yoctoyotta1024/CLEO/commit/5ddd84535e29462079c6d61a60fcdd3c4bfcd3e3)) - clara.bayley
#### Miscellaneous Chores
- renaming and remove comments - ([e5ea219](https://github.com/yoctoyotta1024/CLEO/commit/e5ea2191ed23662a3222330ac3ec1ec0a28f28c7)) - clara.bayley
#### Refactoring
- extend time for SLURM jobs - ([a8b9494](https://github.com/yoctoyotta1024/CLEO/commit/a8b94948ce858a1331996049ad05a49376f0d77b)) - clara.bayley
- flag in bash to check valid buildtype - ([57e137b](https://github.com/yoctoyotta1024/CLEO/commit/57e137b53eea998587b87826bddbf5491ce96944)) - clara.bayley
- delete attempt to set LAPACK flags in sundials - ([c61e489](https://github.com/yoctoyotta1024/CLEO/commit/c61e4891158698d00f2298f7419cdc3401d92cf1)) - clara.bayley
- rename and use actual calc massmoms function - ([511f767](https://github.com/yoctoyotta1024/CLEO/commit/511f7672dd3adf7f5f00a9b9716dfd4a13d90d85)) - clara.bayley
- move rainmassmoms calc out of functor into seperate function - ([53a7f39](https://github.com/yoctoyotta1024/CLEO/commit/53a7f393b5ac06f438f8150b62feb29ee4f49c28)) - clara.bayley
- include func concept in type - ([460c1c6](https://github.com/yoctoyotta1024/CLEO/commit/460c1c66e3825e1a28e3bbcb90e4621274338dcb)) - clara.bayley
- include condensation monitor in eurec4a example - ([59b61b2](https://github.com/yoctoyotta1024/CLEO/commit/59b61b2d9c2a8e56016e349ddfa3fa33cfbe03a9)) - clara.bayley
- single thread for calc massmoments call in monitoring motion - ([2087fde](https://github.com/yoctoyotta1024/CLEO/commit/2087fdeebb77265a7d40e813c90c509040cb01e2)) - clara.bayley
- place plugs for monitoring condensation, microphysics and motion - ([d3e7f02](https://github.com/yoctoyotta1024/CLEO/commit/d3e7f0238b82657caab1969ea71bf899b818c787)) - clara.bayley
- place plugs for monitoring condensation, microphysics and motion - ([09e24a0](https://github.com/yoctoyotta1024/CLEO/commit/09e24a0e429290314afd4c46e1e41f6dca31b7e3)) - clara.bayley
- move function for mass moments calc out of functor - ([cff8c3a](https://github.com/yoctoyotta1024/CLEO/commit/cff8c3af818d00a4a28e6bc4a6eb3abaa2ca3188)) - clara.bayley
- extend mass moments monitors to all 3 mass moments for microphys and motion - ([865c8cf](https://github.com/yoctoyotta1024/CLEO/commit/865c8cf130a8e21c57dbe0753534842850158f93)) - clara.bayley
- move observers array creation to seperate file - ([6dc11a9](https://github.com/yoctoyotta1024/CLEO/commit/6dc11a9265d7e17ce071deaa771e77ad2a9fa76b)) - clara.bayley
- rename and move mass moments observer to seperate file - ([e532a0c](https://github.com/yoctoyotta1024/CLEO/commit/e532a0c58fa8cd288d6f87e8c28ad5c9e2ea0b8e)) - clara.bayley
- rename and move mass moments observer to seperate file - ([5486919](https://github.com/yoctoyotta1024/CLEO/commit/5486919a0b2e9e254c8a077b27236b4825014b40)) - clara.bayley
- rename and move mass moments observer to seperate file - ([9e6f8bf](https://github.com/yoctoyotta1024/CLEO/commit/9e6f8bf566f642df1201c1b134708bf81d1c53bc)) - clara.bayley
- include mass moments monitoring observer - ([ee74de9](https://github.com/yoctoyotta1024/CLEO/commit/ee74de9b5e1ff02aae9e3f876692a3369f42341f)) - clara.bayley
- extend SDMMonitor concept for mass moments monitoring - ([f172672](https://github.com/yoctoyotta1024/CLEO/commit/f17267215c0440330c32f754344bf288cb22ec27)) - clara.bayley

- - -

## [v0.10.1](https://github.com/yoctoyotta1024/CLEO/compare/9d74ef1f02a0c325e895399a3ea02d8851cc69a1..v0.10.1) - 2024-06-06
#### Bug Fixes
- update yaxt version in CI - ([0e31ed3](https://github.com/yoctoyotta1024/CLEO/commit/0e31ed3ca9e7ef8561b1c266c9ab8681c09527b2)) - clara.bayley
- update yac version in CI - ([0b1a4bd](https://github.com/yoctoyotta1024/CLEO/commit/0b1a4bdd7773066ac4827bdf8acce37417d7f333)) - clara.bayley
#### Refactoring
- update flags and compilers used to install yac - ([24302fc](https://github.com/yoctoyotta1024/CLEO/commit/24302fcc97bd9bf7ea20e02eeca43811eb8609d4)) - clara.bayley
- update yaxt version - ([9d74ef1](https://github.com/yoctoyotta1024/CLEO/commit/9d74ef1f02a0c325e895399a3ea02d8851cc69a1)) - clara.bayley

- - -

## [v0.10.0](https://github.com/yoctoyotta1024/CLEO/compare/7423cef79d566206c38bf00eec41ae2c42f4aeb0..v0.10.0) - 2024-06-06
#### Bug Fixes
- fix LAPACK FLAGS to off for cvode sundials options - ([a1c9a31](https://github.com/yoctoyotta1024/CLEO/commit/a1c9a3144b59504bf1d06e1a3bdfc113e292c503)) - clara.bayley
- more messages for YAC install directory and fix to LAPACK dependency with SUNDIALS - ([09fce52](https://github.com/yoctoyotta1024/CLEO/commit/09fce5277d3e4a856036d69eda4a1f99fce1eee2)) - clara.bayley
- add packages to load if building with YAC - ([87da022](https://github.com/yoctoyotta1024/CLEO/commit/87da022e011fbd773737b3c674c42b12f28138ec)) - clara.bayley
- missing set of enableyac in examples bash scripts - ([bb25192](https://github.com/yoctoyotta1024/CLEO/commit/bb25192c9d0565036e435051421383eef19ebf53)) - clara.bayley
- typo in cmake flag for setting C compiler - ([7c4298a](https://github.com/yoctoyotta1024/CLEO/commit/7c4298a1ba73134edcf9d636f6d3f31c253da125)) - clara.bayley
#### Build system
- added the ENABLE_YAC_COUPLING flag to guard the coupldyn_yac build - ([00792a6](https://github.com/yoctoyotta1024/CLEO/commit/00792a67e66408a15f016c9e42f369cffe6bcdb2)) - wiltonloch
#### Continuous Integration
- updated yac version to v3.2.0_a_p2 - ([b512d28](https://github.com/yoctoyotta1024/CLEO/commit/b512d287466b23690732bc7b3a325b6e3ba3acff)) - wiltonloch
- added divfree2D_yac example as a build workflow step - ([7150405](https://github.com/yoctoyotta1024/CLEO/commit/715040531cc4d532aaca469ef658e745c7c1c04d)) - wiltonloch
#### Documentation
- corrected instruction for requirements to run CLEO with YAC - ([30bef82](https://github.com/yoctoyotta1024/CLEO/commit/30bef824a5ac50841c81743599b7b891db8ed49b)) - clara.bayley
- note on configuring examples to run with yac or not - ([0abb9bf](https://github.com/yoctoyotta1024/CLEO/commit/0abb9bf04100820cbc5ec3e7fbd193a7af6b7f3c)) - clara.bayley
- updated info in packages required for YAC, plus modify changelog to remove annoying message - ([282062c](https://github.com/yoctoyotta1024/CLEO/commit/282062c53b1197dc19c976432f755d8ab02541a5)) - clara.bayley
- how to install YAC info - ([f3703ff](https://github.com/yoctoyotta1024/CLEO/commit/f3703ff16e61870ee1ec5583009e9180fa97aaa8)) - clara.bayley
- how to install YAC info - ([ffffda3](https://github.com/yoctoyotta1024/CLEO/commit/ffffda31972a006798cfcc46d77dfb22378e6350)) - clara.bayley
#### Features
- new files created for easily running yac_3d example - ([94456b1](https://github.com/yoctoyotta1024/CLEO/commit/94456b19c21fbc559a9d5b3d875d377d80a27f46)) - clara.bayley
- option to build YAC added to build CLEO helper scripts - ([2b4a79b](https://github.com/yoctoyotta1024/CLEO/commit/2b4a79b0349a468e454effd5944e2db9dc175c74)) - clara.bayley
- option to build YAC added to build CLEO helper scripts - ([de5e7ec](https://github.com/yoctoyotta1024/CLEO/commit/de5e7ec45880c47a0d279863ae01af0633a6b56d)) - clara.bayley
- new bash script for installing YAC and YAXT on levante - ([af94452](https://github.com/yoctoyotta1024/CLEO/commit/af94452980b76808911154aeb0b0d3f9fa509d65)) - clara.bayley
- new bash script for installing YAC and YAXT on levante - ([dbb9f4d](https://github.com/yoctoyotta1024/CLEO/commit/dbb9f4dfca7797967bfa2b3c1cb68e457f877228)) - clara.bayley
#### Miscellaneous Chores
- renaming - ([54c42d9](https://github.com/yoctoyotta1024/CLEO/commit/54c42d91c14c68decbf0000454de438c0a6a46d6)) - clara.bayley
- rename files - ([7423cef](https://github.com/yoctoyotta1024/CLEO/commit/7423cef79d566206c38bf00eec41ae2c42f4aeb0)) - clara.bayley
#### Refactoring
- add required to find packages for YAC build - ([b552086](https://github.com/yoctoyotta1024/CLEO/commit/b5520860b9422044bf4c337a9986d059044890af)) - clara.bayley
- delete work-in-progress scripts - ([30ff4f5](https://github.com/yoctoyotta1024/CLEO/commit/30ff4f5443b4f84130c987c63e3773225d27465f)) - clara.bayley
- update yac version in installation and minor rename to bash - ([73e2aae](https://github.com/yoctoyotta1024/CLEO/commit/73e2aaea7b4ef17a600fc1405b48a5386a970403)) - clara.bayley
- copy inputfiles python script from fromfile example - ([bac06ab](https://github.com/yoctoyotta1024/CLEO/commit/bac06abb841ac2413bbe0918ced9db5622e6674e)) - clara.bayley
- amend comment - ([77acf3b](https://github.com/yoctoyotta1024/CLEO/commit/77acf3b715eee6f8906982cfd60d2afb61dff975)) - clara.bayley
- update bash scripts to pass in enableyac flag to CLEO build script - ([8f23fb2](https://github.com/yoctoyotta1024/CLEO/commit/8f23fb29ac2e3eb505397867c3d921fc608175c1)) - clara.bayley
- edits to building with YAC scripts to pass enable/disable flag to cmake with/without yac and yaxt root directory - ([b53936b](https://github.com/yoctoyotta1024/CLEO/commit/b53936bef609b5015e7b8a1c57ec5277acdf6942)) - clara.bayley

- - -

## [v0.9.0](https://github.com/yoctoyotta1024/CLEO/compare/46c7b2af9c3ad3d4b1b5ecd451c574f05f5bdbe7..v0.9.0) - 2024-05-26
#### Bug Fixes
- way to include sdmmonitor in microphysics concept - ([4e3c21d](https://github.com/yoctoyotta1024/CLEO/commit/4e3c21d1db98af04b9c4ae427ad9c3ae3b5b2c9f)) - clara.bayley
- way to include sdmmonitor in microphysics concept - ([47891b8](https://github.com/yoctoyotta1024/CLEO/commit/47891b8291b348dea02c97c75bd5ad44464b2830)) - clara.bayley
- add SDMMo template parameter to microphysics concept - ([eb4b868](https://github.com/yoctoyotta1024/CLEO/commit/eb4b868de471f2de7f82d7bfd4a91b0954babb34)) - clara.bayley
#### Build system
- added more general MPI support to use YAC on CXX - ([46c7b2a](https://github.com/yoctoyotta1024/CLEO/commit/46c7b2af9c3ad3d4b1b5ecd451c574f05f5bdbe7)) - wiltonloch
#### Continuous Integration
- added the yac_3d example as a build workflow step - ([1da2dea](https://github.com/yoctoyotta1024/CLEO/commit/1da2dea94f62ab8e50e4cc2471f1d2c19d7f94d0)) - wiltonloch
#### Documentation
- class not struct fix typo - ([80a0e5d](https://github.com/yoctoyotta1024/CLEO/commit/80a0e5de64d6a3e5871eb438526cd4b04c62b693)) - clara.bayley
- better title to page - ([12cdb86](https://github.com/yoctoyotta1024/CLEO/commit/12cdb861b572018bf8ca73dd8e77a02b1aabf964)) - clara.bayley
#### Features
- monitor for condensed mass outputs mass condensed per gbx for each output timestep - ([7b0e644](https://github.com/yoctoyotta1024/CLEO/commit/7b0e64403f8aef31c646008894490ca09b6c6cd4)) - clara.bayley
- use C++ traits and templated functions to determine dtype string for zarr metadata and required xarray metadata given data type - ([ae017fa](https://github.com/yoctoyotta1024/CLEO/commit/ae017fa66dfad677fe96b2c18d3988765c4c166e)) - clara.bayley
- option to use monitor observer in main - ([4cf90a8](https://github.com/yoctoyotta1024/CLEO/commit/4cf90a834a238915c497410291e60acccb9adf29)) - clara.bayley
- placeholder struct for monitoring condensation - ([41a1fda](https://github.com/yoctoyotta1024/CLEO/commit/41a1fda47784034bf401eec0319e93f8ab5af7b3)) - clara.bayley
- struct for combining sdmmonitors - ([69172f3](https://github.com/yoctoyotta1024/CLEO/commit/69172f31a93a4607a9937afab3c2bbe8e0105b21)) - clara.bayley
- new struct for detecting variables within sdm subtimestepped processes - ([152fa89](https://github.com/yoctoyotta1024/CLEO/commit/152fa895d3c21c77183a4a229af265f223329537)) - clara.bayley
- new function constraint on observers concept - ([62a1a3c](https://github.com/yoctoyotta1024/CLEO/commit/62a1a3c3543418a6e0d744ce3666e57904095012)) - clara.bayley
#### Miscellaneous Chores
- correct typo in comment - ([85f8072](https://github.com/yoctoyotta1024/CLEO/commit/85f8072041452b12087686dd1d13b7e4939bf79e)) - clara.bayley
- correct comment and formatting - ([b46a0fc](https://github.com/yoctoyotta1024/CLEO/commit/b46a0fc137d3a975a4af21c925d3eec6a5aa09f8)) - clara.bayley
- delete excess notes - ([03cfd09](https://github.com/yoctoyotta1024/CLEO/commit/03cfd099097f8e8aff153868eb101ca0f8af58b9)) - clara.bayley
- rename const tstep observer - ([b40e55b](https://github.com/yoctoyotta1024/CLEO/commit/b40e55b7f0e3d65ddb0956495936234c81666d28)) - clara.bayley
- rename - ([4c289ee](https://github.com/yoctoyotta1024/CLEO/commit/4c289eefab5b2b2d994399c615b0867abecdae52)) - clara.bayley
- rename - ([a0a21d1](https://github.com/yoctoyotta1024/CLEO/commit/a0a21d14978987a3dfbaf4fd71587e5bd6e09af3)) - clara.bayley
- rename file - ([d159b90](https://github.com/yoctoyotta1024/CLEO/commit/d159b90888d56a80fbce53a52215d8eb429e9d41)) - clara.bayley
#### Refactoring
- work to test monitor microphysics in condensation - ([b65bacd](https://github.com/yoctoyotta1024/CLEO/commit/b65bacdce397e7a9436d3c4b9fbe0f4b51a6879e)) - clara.bayley
- revert to commit e3041238475c3d4ac848ce8bb34b6f9f95ddbf07 and then move sdmmonitor to superdrops library - ([9336266](https://github.com/yoctoyotta1024/CLEO/commit/933626698b94d875b3bdd8bfeade888e7d3770f4)) - clara.bayley
- Revert "refactor: attempt to include monitor in condensation" - ([147cc9d](https://github.com/yoctoyotta1024/CLEO/commit/147cc9d5bc1a78a28d31876737c447933db39266)) - clara.bayley
- attempt to include monitor in condensation - ([7ac5712](https://github.com/yoctoyotta1024/CLEO/commit/7ac5712e3a70fc8184fd1e54b73a110b62eb69a6)) - clara.bayley
- sdm microphysics concept requires sdm monitor - ([02af1d2](https://github.com/yoctoyotta1024/CLEO/commit/02af1d2581fa7a3710f5b9343e121aafcd43d4e7)) - clara.bayley
- use explicit template to aid cuda compilation - ([8dde10e](https://github.com/yoctoyotta1024/CLEO/commit/8dde10ee7485f81e78993b258a61d42e4059e5ae)) - clara.bayley
- make sdm monitor observer generic - ([5d0b1a0](https://github.com/yoctoyotta1024/CLEO/commit/5d0b1a01b1ed28d88acbffd80eda084705354a32)) - clara.bayley
- use buffer view type in monitor - ([bf61b09](https://github.com/yoctoyotta1024/CLEO/commit/bf61b091722c554a3fe6ec8266393286723c2a46)) - clara.bayley
- sketch for outline of condensation observer - ([824a501](https://github.com/yoctoyotta1024/CLEO/commit/824a50133bec3568008ac9778ec0683c27b42594)) - clara.bayley
- move sdmmonitors into subdirectory - ([b570d21](https://github.com/yoctoyotta1024/CLEO/commit/b570d217827d370a0337b44bbef7863d57192de1)) - clara.bayley
- convert SDMMonitor into concept - ([e54c75f](https://github.com/yoctoyotta1024/CLEO/commit/e54c75fac2196f0ce5d2788be4ef04c3264797e3)) - clara.bayley
- convert SDMMonitor into concept - ([83decb3](https://github.com/yoctoyotta1024/CLEO/commit/83decb3106f18ee4d649cdb88406bbda90a26011)) - clara.bayley
- convert SDMMonitor into concept - ([32d146d](https://github.com/yoctoyotta1024/CLEO/commit/32d146d65ed6cdc2f6945582a2dda8d5881b69bd)) - clara.bayley
- delete redundant files - ([d2ab7f0](https://github.com/yoctoyotta1024/CLEO/commit/d2ab7f06a9ecf050ed15606b0e9f95b0a11f1674)) - clara.bayley
- add empty func to satisfy new const step observer - ([85cc173](https://github.com/yoctoyotta1024/CLEO/commit/85cc1734caf24d81be5ff9b517f52f6cea1e3c79)) - clara.bayley
- const step observer also calls sdm_step func - ([21dbebc](https://github.com/yoctoyotta1024/CLEO/commit/21dbebcda7089edf0f6894fc81ffe5e913f6e9f3)) - clara.bayley
- seperate files for const tstep observer and rename struct - ([ebfe99e](https://github.com/yoctoyotta1024/CLEO/commit/ebfe99e083f57bbe7b551949203810ce0cfb35e6)) - clara.bayley

- - -

## [v0.8.2](https://github.com/yoctoyotta1024/CLEO/compare/afa7b400d9b4e214239df293784e1695824a5378..v0.8.2) - 2024-05-24
#### Bug Fixes
- corrected build and execution for yac_3d example - ([5d3d147](https://github.com/yoctoyotta1024/CLEO/commit/5d3d14733ed4f37665425c17c57a4be194b33114)) - wiltonloch
#### Build system
- moved mpi and fyaml requirements from coupldyn_yac to findyac - ([60239f3](https://github.com/yoctoyotta1024/CLEO/commit/60239f3273a0dd5e1ab8d3b6d2153915c81274d3)) - wiltonloch
#### Refactoring
- move random number generator into collisions - ([afa7b40](https://github.com/yoctoyotta1024/CLEO/commit/afa7b400d9b4e214239df293784e1695824a5378)) - clara.bayley

- - -

## [v0.8.1](https://github.com/yoctoyotta1024/CLEO/compare/a4c22eb26a906faef8d91f140fc229d7025fd537..v0.8.1) - 2024-05-08
#### Bug Fixes
- docs corrected message abotu ruff settings - ([3e55894](https://github.com/yoctoyotta1024/CLEO/commit/3e558940718e085da1dfa849785dce1e250ed2ff)) - clara.bayley
- value error is index error - ([cf9a8da](https://github.com/yoctoyotta1024/CLEO/commit/cf9a8da63a2fd06904255a0685071309c07cb4b6)) - clara.bayley
- add Wextra to debugging compiler flags - ([3d1eacb](https://github.com/yoctoyotta1024/CLEO/commit/3d1eacbd9f49a4128b26ad041261d6b5959b950a)) - clara.bayley
- wrong type of error except - ([fa353c3](https://github.com/yoctoyotta1024/CLEO/commit/fa353c319b3cb93a024b1f2d7872b5556af069da)) - clara.bayley
- Key not Value Errors for dicts and datasets - ([4f0e2e4](https://github.com/yoctoyotta1024/CLEO/commit/4f0e2e49805d6eb883afa1b14cbbbe0a4735da70)) - clara.bayley
- Key not Value Errors for dicts and datasets - ([274be91](https://github.com/yoctoyotta1024/CLEO/commit/274be913378060604d1e750fd0c3900e3d925ffd)) - clara.bayley
- ignore Module level import not at top of file error in ruff linting - ([440f8d9](https://github.com/yoctoyotta1024/CLEO/commit/440f8d996779a042cdce49e39d652c30df2ece41)) - clara.bayley
#### Documentation
- include info about ruff in docs - ([a4c22eb](https://github.com/yoctoyotta1024/CLEO/commit/a4c22eb26a906faef8d91f140fc229d7025fd537)) - clara.bayley
#### Miscellaneous Chores
- format and linting Python with ruff - ([5b09491](https://github.com/yoctoyotta1024/CLEO/commit/5b09491d04ce0bc5b4820d1aac8732cf9c6e1f0c)) - clara.bayley
- format and linting Python with ruff - ([dc4233d](https://github.com/yoctoyotta1024/CLEO/commit/dc4233db06602f7f7315009b7627785ba0c7a957)) - clara.bayley
- format and linting Python with ruff - ([4ddb02f](https://github.com/yoctoyotta1024/CLEO/commit/4ddb02f8ef70896dcb4d6828ae7ea19d14eb647b)) - clara.bayley

- - -

## [v0.8.0](https://github.com/yoctoyotta1024/CLEO/compare/cb5447f387e109abffbf5b21b4522423bd6e0540..v0.8.0) - 2024-05-07
#### Features
- use ruff in pre-commit for python linting and formatting - ([cb5447f](https://github.com/yoctoyotta1024/CLEO/commit/cb5447f387e109abffbf5b21b4522423bd6e0540)) - clara.bayley

- - -

## [v0.7.0](https://github.com/yoctoyotta1024/CLEO/compare/f765ebb289fe4a4359f6e67c1c070dca0432733a..v0.7.0) - 2024-05-06
#### Bug Fixes
- exclude top value in interval - ([ef288a7](https://github.com/yoctoyotta1024/CLEO/commit/ef288a72b5ad7e64f9048a8175d8f245ca99ad55)) - clara.bayley
#### Features
- add supers bc is gpu compatible but has strange warning... - ([796e8a0](https://github.com/yoctoyotta1024/CLEO/commit/796e8a063769b8ca154829d3a417da1318741785)) - clara.bayley
#### Miscellaneous Chores
- testing with longer run works on cpus and gpus - ([ceb3220](https://github.com/yoctoyotta1024/CLEO/commit/ceb322076c314cbaca1fc2ecfaaba500627f4696)) - clara.bayley
- correct includes - ([597c4b0](https://github.com/yoctoyotta1024/CLEO/commit/597c4b0bc14244dd49adf684bd048f5473ae5f7c)) - clara.bayley
#### Refactoring
- setup eurec4a1D example with different boundary conditions - ([48ed274](https://github.com/yoctoyotta1024/CLEO/commit/48ed27471e79c7ff7db7ffb71dc049809ce98392)) - clara.bayley
- better comments explaining encapsulation - ([fe761db](https://github.com/yoctoyotta1024/CLEO/commit/fe761dbe1718218a3957a6c388e56ec5363bbdef)) - clara.bayley
- encapsulate motion functions into struct within movement - ([74ccef7](https://github.com/yoctoyotta1024/CLEO/commit/74ccef7dee104f3a3dad055bbe22d3467e08d48d)) - clara.bayley
- move constructor to cpp - ([0bc5863](https://github.com/yoctoyotta1024/CLEO/commit/0bc5863885612c14616b2d20a4556090d11d67d3)) - clara.bayley
- use std rand gen not kokkos - ([a15494f](https://github.com/yoctoyotta1024/CLEO/commit/a15494f39f58e0be0f4649ddc39947e7c67c2fde)) - clara.bayley
- remove supers returns gbxindexes view for adding supers - ([ab21b49](https://github.com/yoctoyotta1024/CLEO/commit/ab21b49be8dedace691bac25a75f85779c36b9ed)) - clara.bayley
- parallel verison of removing supers - ([d7c3afa](https://github.com/yoctoyotta1024/CLEO/commit/d7c3afa577eb80769b869a925b3b72d6030cc1a7)) - clara.bayley
- move funcs out of class - ([3d3fa6e](https://github.com/yoctoyotta1024/CLEO/commit/3d3fa6e48c5cf45b59196e76dd014786319f0fbf)) - clara.bayley
- use add supers bcs - ([f765ebb](https://github.com/yoctoyotta1024/CLEO/commit/f765ebb289fe4a4359f6e67c1c070dca0432733a)) - clara.bayley

- - -

## [v0.6.1](https://github.com/yoctoyotta1024/CLEO/compare/84e58e0b90123b3f15cf31233d5a9509ea2cfb64..v0.6.1) - 2024-05-03
#### Bug Fixes
- typo falsely renaming function reverted - ([418b387](https://github.com/yoctoyotta1024/CLEO/commit/418b387c9c728ee9d1f7e3aad2bf08579bf85509)) - clara.bayley
- move gbxvol and gbxarea maps to host from device - ([3d5959a](https://github.com/yoctoyotta1024/CLEO/commit/3d5959ab0305b8838d93c6e5f10e9d766808768c)) - clara.bayley
- move gbxvol and gbxarea maps to host from device - ([84e58e0](https://github.com/yoctoyotta1024/CLEO/commit/84e58e0b90123b3f15cf31233d5a9509ea2cfb64)) - clara.bayley

- - -

## [v0.6.0](https://github.com/yoctoyotta1024/CLEO/compare/e2dfb97594856e94a6aad8d9d47fb322835c46dd..v0.6.0) - 2024-05-03
#### Bug Fixes
- update examples with renamed config var - ([3346d33](https://github.com/yoctoyotta1024/CLEO/commit/3346d339d2995e2120216572bbf595b64f3cf585)) - clara.bayley
- update examples with renamed config var - ([e01fb44](https://github.com/yoctoyotta1024/CLEO/commit/e01fb4481db828ba43222e6200518b781f022ffd)) - clara.bayley
#### Features
- seperate script for making yac1 input files - ([f49cd97](https://github.com/yoctoyotta1024/CLEO/commit/f49cd9742dd9febf0cd30aef23ee4086fc972c74)) - clara.bayley
- seperate script for making yac1 input files - ([e2dfb97](https://github.com/yoctoyotta1024/CLEO/commit/e2dfb97594856e94a6aad8d9d47fb322835c46dd)) - clara.bayley
#### Refactoring
- split initial conditions generation from divfree2d run and plotting - ([b02c3aa](https://github.com/yoctoyotta1024/CLEO/commit/b02c3aaeb1b82c53543bdeed67f78bf0f9478b61)) - clara.bayley
- seperate input file generation from running fromfile model and plotting of model output - ([d25323b](https://github.com/yoctoyotta1024/CLEO/commit/d25323b5bc21d070edc19f290df258c7ecab1e23)) - clara.bayley

- - -

## [v0.5.1](https://github.com/yoctoyotta1024/CLEO/compare/82b968815ee53a229fd869315bcf3076b56cc30e..v0.5.1) - 2024-05-03
#### Bug Fixes
- missing macros for GPU compilation added - ([82b9688](https://github.com/yoctoyotta1024/CLEO/commit/82b968815ee53a229fd869315bcf3076b56cc30e)) - clara.bayley

- - -

## [v0.5.0](https://github.com/yoctoyotta1024/CLEO/compare/e59ea81a340ac66c6e9e121dab03b02a22d76ff1..v0.5.0) - 2024-05-02
#### Bug Fixes
- restore changelog since v0.1.0 - ([7281aa1](https://github.com/yoctoyotta1024/CLEO/commit/7281aa15085968fd22d4915a344453e53d2bd29c)) - clara.bayley
#### Features
- corrected cocogitto workflow wtith git push to add changelog changes after bump - ([e59ea81](https://github.com/yoctoyotta1024/CLEO/commit/e59ea81a340ac66c6e9e121dab03b02a22d76ff1)) - clara.bayley
#### Refactoring
- formating of commands in post bump hooks - ([59a0357](https://github.com/yoctoyotta1024/CLEO/commit/59a035753cfe91395b98a4807b4b61d061cb2068)) - clara.bayley

- - -

## [v0.4.0](https://github.com/yoctoyotta1024/CLEO/compare/v0.3.2..v0.4.0) - 2024-05-02
#### Features
- specify repo for release - ([8f215d2](https://github.com/yoctoyotta1024/CLEO/commit/8f215d2ee7fac864cd3435bcc52bbafe65b7a59b)) - clara.bayley

- - -

## [v0.3.2](https://github.com/yoctoyotta1024/CLEO/compare/v0.3.1..v0.3.2) - 2024-05-02
#### Bug Fixes
- bad token - ([1d8e3a5](https://github.com/yoctoyotta1024/CLEO/commit/1d8e3a5d9ddac61719a792576e16efc785ef3131)) - clara.bayley
- minor changes to CI to try to make changelog release work - ([c48e2c0](https://github.com/yoctoyotta1024/CLEO/commit/c48e2c0169a36ba26e377a0c158155dcfd88ee1f)) - clara.bayley

- - -

## [v0.3.1](https://github.com/yoctoyotta1024/CLEO/compare/v0.3.0..v0.3.1) - 2024-05-02
#### Bug Fixes
- test cocogitto working with changelog updates on version bump - ([bfa66d8](https://github.com/yoctoyotta1024/CLEO/commit/bfa66d85becf4725416edf73826d9c56f911ec8d)) - clara.bayley
#### Refactoring
- don't specify github token - ([9f69343](https://github.com/yoctoyotta1024/CLEO/commit/9f69343c6e0bb5056d567384b909c86b4431cc48)) - clara.bayley
- delete explicity repo and add explicit token - ([a4753b8](https://github.com/yoctoyotta1024/CLEO/commit/a4753b84492ea396126bd25b5be0d8667fea9c54)) - clara.bayley
- change repo name - ([a4aafb5](https://github.com/yoctoyotta1024/CLEO/commit/a4aafb56dd700940c1c4cb099e448f73cee2c9d8)) - clara.bayley
- attempt to fix changelog publication with repository spec - ([7695d91](https://github.com/yoctoyotta1024/CLEO/commit/7695d91ae3d9b89aca4cee6c354e2ee05c3b481f)) - clara.bayley
- correct changelog since v0.1.0 - ([5e0f721](https://github.com/yoctoyotta1024/CLEO/commit/5e0f721544d6a5c960dbc340b3b9af4b2e93e573)) - clara.bayley
- correct changelog since v0.1.0 - ([0aae8e9](https://github.com/yoctoyotta1024/CLEO/commit/0aae8e93723098b8d6e03637d2bfebb0e74c350f)) - clara.bayley

- - -

## [v0.3.0](https://github.com/yoctoyotta1024/CLEO/compare/v0.2.1..v0.3.0) - 2024-05-02
#### Bug Fixes
- use remote template instead of full_hash to match cog.toml - ([8529c75](https://github.com/yoctoyotta1024/CLEO/commit/8529c750462fd50fdce2874b9e2fc601fb70f073)) - clara.bayley
#### Features
- pre and post bump messages in cocogitto CI - ([71594cc](https://github.com/yoctoyotta1024/CLEO/commit/71594cccea48b7748a0351d1a860ca6d71b31ec1)) - clara.bayley

- - -

## [v0.2.1](https://github.com/yoctoyotta1024/CLEO/compare/v0.2.0..v0.2.1) - 2024-05-02
#### Bug Fixes
- changelog from v0.1.0 to v0.2.0 manually updated - ([d9052b8](https://github.com/yoctoyotta1024/CLEO/commit/d9052b8e9a08fef017accd357f567c3ef00c3dc0)) - clara.bayley

- - -

## [v0.2.0](https://github.com/yoctoyotta1024/CLEO/compare/c358c9069e701b42f1d33f5cdf6ad672e6aa03a5..v0.2.0) - 2024-05-02
#### Features
- changelog file added and release of new version included to github CI - ([6fdc113](https://github.com/yoctoyotta1024/CLEO/commit/6fdc1130cc5e1b79f602e5fe4f30e67f2fff5fe5)) - clara.bayley
- cocogitto configuration file - ([2990d63](https://github.com/yoctoyotta1024/CLEO/commit/2990d6321dd84895dfa57cc06653eb3996a53a35)) - clara.bayley
- new file for cocogitto in CI on pushes - ([c358c90](https://github.com/yoctoyotta1024/CLEO/commit/c358c9069e701b42f1d33f5cdf6ad672e6aa03a5)) - clara.bayley

- - -

This changelog was generated by [cocogitto](https://github.com/oknozor/cocogitto).
