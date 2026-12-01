Dataset Attributes
==================

Header file: ``<libs/zarr/dataset_attrs.hpp>``
`[source] <https://github.com/yoctoyotta1024/CLEO/blob/main/libs/zarr/dataset_attrs.hpp>`_

Global attributes (``.zattrs``) written by ``SimpleDataset`` and ``CollectiveDataset`` when
they are created: the creator and title, the creation time (UTC, ISO 8601), the path to and
every entry of the YAML configuration file (flattened to ``config.<key>.<subkey>...``), and
the value of every constant in ``cleoconstants.hpp`` (``<namespace>.<name>``). Booleans are
written as the strings ``"true"``/``"false"`` and YAML nulls as ``"null"`` so the dataset
stays writable to NetCDF.

.. doxygenfunction:: dataset_attributes_json
   :project: zarr
