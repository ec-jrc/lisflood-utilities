"""Regression coverage for stored NetCDF values, packing and compression."""

import numpy as np
import pytest
from netCDF4 import Dataset

from lisfloodutilities.cutmaps.cutlib import cutmap, SMALL_MASK_FILENAME
from lisfloodutilities.cutmaps.main import _process_single_file


def write_raster(path, dtype="i2", timesteps=None, missing_attr="_FillValue"):
    """Write raw values directly so that fixture creation cannot repack them."""
    shape = (6, 8) if timesteps is None else (timesteps, 6, 8)
    values = np.arange(np.prod(shape), dtype=dtype).reshape(shape)
    fill = np.array(-32768 if dtype == "i2" else -9999, dtype=dtype)[()]
    values[..., 2, 3] = fill

    with Dataset(path, "w") as nc:
        nc.title = "Synthetic crop regression fixture"
        nc.createDimension("lat", 6)
        nc.createDimension("lon", 8)
        nc.createVariable("lat", "f8", ("lat",))[:] = np.arange(55, 49, -1)
        nc.createVariable("lon", "f8", ("lon",))[:] = np.arange(100, 108)
        dims = ("lat", "lon")
        chunks = (6, 8)  # Deliberately larger than the cropped spatial shape.
        if timesteps is not None:
            nc.createDimension("time", timesteps)
            time = nc.createVariable("time", "i4", ("time",))
            time.units = "days since 2000-01-01"
            time.calendar = "standard"
            time[:] = np.arange(timesteps)
            dims = ("time",) + dims
            chunks = (min(timesteps, 4),) + chunks

        var = nc.createVariable(
            "data", dtype, dims, zlib=True, complevel=4, chunksizes=chunks,
            fill_value=fill if missing_attr in ("_FillValue", "both") else False,
        )
        if missing_attr in ("missing_value", "both"):
            # A distinct secondary sentinel also checks _FillValue precedence.
            var.missing_value = fill if missing_attr == "missing_value" else fill + 1
        if dtype == "i2":
            var.scale_factor = 0.1
            var.add_offset = 10.0
        var.units = "mm"
        var.set_auto_maskandscale(False)
        var[:] = values
    return values, fill


def assert_storage(path, dtype, expected, fill, missing_attr="_FillValue"):
    with Dataset(path) as nc:
        var = nc.variables["data"]
        assert var.dtype == np.dtype(dtype)
        assert var.filters()["zlib"] is True
        assert var.filters()["complevel"] == 4
        assert all(chunk <= size for chunk, size in zip(var.chunking(), var.shape))
        if missing_attr in ("_FillValue", "both"):
            assert var.getncattr("_FillValue") == fill
        if missing_attr in ("missing_value", "both"):
            assert var.missing_value == (fill if missing_attr == "missing_value" else fill + 1)
        if dtype == "i2":
            assert var.scale_factor == 0.1
            assert var.add_offset == 10.0
        assert var.units == "mm"
        var.set_auto_maskandscale(False)
        np.testing.assert_array_equal(var[:], expected)


@pytest.mark.parametrize("dtype", ["i2", "f4", "f8"])
@pytest.mark.parametrize("timesteps", [None, 2, 102])
@pytest.mark.parametrize("use_coords", [False, True])
def test_crop_preserves_storage_and_decoded_values(tmp_path, dtype, timesteps, use_coords):
    source = tmp_path / "source.nc"
    output = tmp_path / "crop.nc"
    values, fill = write_raster(source, dtype=dtype, timesteps=timesteps)
    bounds = (102.0, 105.0, 52.0, 54.0) if use_coords else (2, 5, 1, 3)

    cutmap(str(source), str(output), *bounds, use_coords=use_coords)

    assert_storage(output, dtype, values[..., 1:4, 2:6], fill)
    with Dataset(source) as original, Dataset(output) as cropped:
        expected = original.variables["data"][..., 1:4, 2:6]
        actual = cropped.variables["data"][:]
        np.testing.assert_array_equal(np.ma.getmaskarray(actual), np.ma.getmaskarray(expected))
        np.testing.assert_array_equal(actual.compressed(), expected.compressed())
        np.testing.assert_array_equal(cropped.variables["lat"][:], [54, 53, 52])
        np.testing.assert_array_equal(cropped.variables["lon"][:], [102, 103, 104, 105])
        assert cropped.title == original.title


@pytest.mark.parametrize("timesteps", [None, 2, 102])
@pytest.mark.parametrize("missing_attr", ["_FillValue", "missing_value", "both"])
def test_mask_preserves_packed_fill_and_compression(tmp_path, timesteps, missing_attr):
    source = tmp_path / "source.nc"
    output_dir = tmp_path / "output"
    output_dir.mkdir()
    values, fill = write_raster(source, timesteps=timesteps, missing_attr=missing_attr)
    mask = np.array([[1, 0, 1, 1], [1, 1, 1, 1], [0, 1, 1, 1]], dtype="i1")
    with Dataset(output_dir / SMALL_MASK_FILENAME, "w") as nc:
        nc.createDimension("lat", 3)
        nc.createDimension("lon", 4)
        nc.createVariable("mask", "i1", ("lat", "lon"))[:] = mask

    # The worker consumes the existing catchment mask; LDD generation is separate.
    output = _process_single_file(
        str(source), str(output_dir), None, 2, 5, 1, 3,
        use_coords=False, overwrite=False, ldd="ldd.nc", stations="stations.txt",
    )

    expected_raw = np.where(mask == 1, values[..., 1:4, 2:6], fill)
    assert_storage(output, "i2", expected_raw, fill, missing_attr=missing_attr)
    with Dataset(output) as nc:
        actual = nc.variables["data"][:]
        np.testing.assert_array_equal(np.ma.getmaskarray(actual), expected_raw == fill)
        expected_values = expected_raw[expected_raw != fill] * 0.1 + 10.0
        np.testing.assert_array_equal(actual.compressed(), expected_values)
    assert not (output_dir / "source.nc.tmp").exists()


def test_crop_compresses_a_small_repetitive_raster(tmp_path):
    source = tmp_path / "source.nc"
    output = tmp_path / "crop.nc"
    uncompressed = tmp_path / "uncompressed.nc"
    with Dataset(source, "w") as nc:
        nc.createDimension("lat", 256)
        nc.createDimension("lon", 256)
        nc.createVariable("lat", "f8", ("lat",))[:] = np.arange(256)
        nc.createVariable("lon", "f8", ("lon",))[:] = np.arange(256)
        nc.createVariable("data", "f4", ("lat", "lon"))[:] = 1.25

    cutmap(str(source), str(output), 0, 127, 0, 127, use_coords=False)
    with Dataset(output) as cropped, Dataset(uncompressed, "w") as plain:
        plain.setncatts({attr: cropped.getncattr(attr) for attr in cropped.ncattrs()})
        for name, dim in cropped.dimensions.items():
            plain.createDimension(name, len(dim))
        for name, var in cropped.variables.items():
            var.set_auto_maskandscale(False)
            copied = plain.createVariable(
                name, var.dtype, var.dimensions,
                fill_value=var.getncattr("_FillValue") if "_FillValue" in var.ncattrs() else False,
            )
            copied.setncatts({attr: var.getncattr(attr) for attr in var.ncattrs() if attr != "_FillValue"})
            copied[:] = var[:]

    # A bounded, compressible fixture verifies effective compression, without
    # imposing a size ratio on real-world data with different entropy/metadata.
    assert output.stat().st_size < uncompressed.stat().st_size
