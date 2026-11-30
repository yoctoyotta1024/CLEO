CLEO Variables Metadata
=======================

Header file: ``<libs/observers/cleo_variables_metadata.hpp>``
`[source] <https://github.com/yoctoyotta1024/CLEO/blob/main/libs/observers/cleo_variables_metadata.hpp>`_

Single, centralised definition of the metadata (name, units, scale_factor, long_name,
standard_name, description) of every variable CLEO's observers can write to a Zarr dataset.
Each entry is a :doc:`../zarr/variable_metadata` instance.

.. literalinclude:: ../../../../libs/observers/cleo_variables_metadata.hpp
   :language: cpp
   :start-after: namespace cleo_metadata {
   :end-before: }  // namespace cleo_metadata
