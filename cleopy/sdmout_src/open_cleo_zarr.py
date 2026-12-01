"""
Copyright (c) 2026 MPI-M, Clara Bayley


----- CLEO -----
File: open_cleo_zarr.py
Project: sdmout_src
Created Date: Wednesday 2nd December 2026
Author: Clara Bayley (CB)
Additional Contributors:
-----
License: BSD 3-Clause "New" or "Revised" License
https://opensource.org/licenses/BSD-3-Clause
-----
File Description:
Workaround for bug in xarray's open_zarr() function which ignores the
use_zarr_fill_value_as_mask argument (always passed as None).
Bug causes uint32 variables to be promoted to float64 even when
use_zarr_fill_value_as_mask=False, which we don't want. Therefore need to open
store first with use_zarr_fill_value_as_mask correctly passed, and then
afterwards open the dataset.
"""

from pathlib import Path

import xarray as xr


def open_cleo_zarr(
    dataset: str | Path,
    use_zarr_fill_value_as_mask: bool = False,
    consolidated: bool = False,
    **kwargs,
) -> xr.Dataset:
    """Open a CLEO zarr dataset lazily (dask-backed), like ``xr.open_zarr``.

    Opens the ZarrStore directly because xarray (<= v2026.9.0) ignores
    ``use_zarr_fill_value_as_mask`` when it is passed to ``xr.open_zarr`` or
    ``xr.open_dataset`` (the zarr backend always uses the default, True for zarr v2).

    Parameters
    ----------
    dataset : str or pathlib.Path
        Path to the zarr store of the dataset.
    use_zarr_fill_value_as_mask : bool, optional
        If False (default), the zarr fill_value is not used as a mask, so integer
        variables keep their integer dtype and un-written entries show the raw fill
        value. If True, fill values are masked as NaN (and integers become floats).
    consolidated : bool, optional
        Whether to read consolidated metadata (.zmetadata). Default False, because
        CLEO does not write consolidated metadata.
    **kwargs
        Further keyword arguments passed to ``xr.open_dataset``, e.g. ``chunks``,
        ``decode_times``, ``mask_and_scale`` or ``drop_variables``. ``chunks``
        defaults to ``{}`` (lazy, dask-backed with the on-disk chunks, as for
        ``xr.open_zarr``).

    Returns
    -------
    xarray.Dataset
        The dataset.
    """
    store = xr.backends.zarr.ZarrStore.open_group(
        str(Path(dataset)),
        mode="r",
        consolidated=consolidated,
        use_zarr_fill_value_as_mask=use_zarr_fill_value_as_mask,
    )
    kwargs.setdefault("chunks", {})
    return xr.open_dataset(store, **kwargs)
