"""Regression tests using small, independently generated NetCDF files."""

import datetime

import numpy as np
import pytest
from netCDF4 import Dataset

from lisfloodutilities.compare.nc import NetCDFComparator


def write_map(path, values):
    values = np.asarray(values, dtype=np.float64)
    with Dataset(path, "w") as dataset:
        dataset.createDimension("y", values.shape[-2])
        dataset.createDimension("x", values.shape[-1])
        dataset.createVariable("y", "f8", ("y",))[:] = np.arange(values.shape[-2])
        dataset.createVariable("x", "f8", ("x",))[:] = np.arange(values.shape[-1])
        dimensions = ("y", "x")
        if values.ndim == 3:
            dataset.createDimension("time", values.shape[0])
            time = dataset.createVariable("time", "f8", ("time",))
            time.units = "days since 2000-01-01"
            time.calendar = "standard"
            time[:] = np.arange(values.shape[0])
            dimensions = ("time", "y", "x")
        dataset.createVariable("field", "f8", dimensions)[:] = values
    return path


@pytest.mark.parametrize("shape", [(2, 2), (2, 2, 2)])
def test_file_atol_override_does_not_change_defaults(tmp_path, shape):
    file_a = write_map(tmp_path / "a.nc", np.ones(shape))
    file_b = write_map(tmp_path / "b.nc", np.full(shape, 1.5))
    comparator = NetCDFComparator(atol=0.1, rtol=0.0)

    with pytest.raises(AssertionError):
        comparator.compare_files(file_a, file_b)
    comparator.compare_files(file_a, file_b, atol=0.6)
    assert (comparator.atol, comparator.rtol, comparator.large_diff_th) == (0.1, 0.0, 1.0)
    with pytest.raises(AssertionError):
        comparator.compare_files(file_a, file_b)


def test_zero_tolerance_override_does_not_leak_after_failure(tmp_path):
    file_a = write_map(tmp_path / "a.nc", np.ones((2, 2)))
    file_b = write_map(tmp_path / "b.nc", np.full((2, 2), 1.5))
    comparator = NetCDFComparator(atol=0.6, rtol=0.0)

    comparator.compare_files(file_a, file_b)
    with pytest.raises(AssertionError):
        comparator.compare_files(file_a, file_b, atol=0.0, rtol=0.0)
    comparator.compare_files(file_a, file_b)
    assert (comparator.atol, comparator.rtol, comparator.large_diff_th) == (0.6, 0.0, 6.0)


def test_tolerances_do_not_leak_after_io_failure(tmp_path):
    file_a = write_map(tmp_path / "a.nc", np.ones((2, 2)))
    comparator = NetCDFComparator(atol=0.1, rtol=0.01)

    with pytest.raises(FileNotFoundError):
        comparator.compare_files(file_a, tmp_path / "missing.nc", atol=3.0, rtol=2.0)
    assert (comparator.atol, comparator.rtol, comparator.large_diff_th) == (0.1, 0.01, 1.0)


def test_timestep_tolerance_override(tmp_path):
    file_a = write_map(tmp_path / "a.nc", np.ones((2, 2, 2)))
    file_b = write_map(tmp_path / "b.nc", np.full((2, 2, 2), 1.5))
    comparator = NetCDFComparator(atol=0.1, rtol=0.0)
    timestep = datetime.datetime(2000, 1, 2)

    comparator.compare_files(file_a, file_b, timestep=timestep, atol=0.6)
    with pytest.raises(AssertionError):
        comparator.compare_files(file_a, file_b, timestep=timestep)


def test_large_difference_threshold_uses_file_atol(tmp_path):
    values_a = np.ones((2, 2))
    values_b = values_a.copy()
    values_b[0, 0] += 0.5
    file_a = write_map(tmp_path / "a.nc", values_a)
    file_b = write_map(tmp_path / "b.nc", values_b)
    comparator = NetCDFComparator(atol=0.01, rtol=0.0,
                                  max_perc_diff=100.0, max_perc_large_diff=0.0)

    comparator.compare_files(file_a, file_b, atol=0.1)
    assert comparator.large_diff_th == 0.1
    with pytest.raises(AssertionError):
        comparator.compare_files(file_a, file_b)


def test_file_tolerances_in_reporting_mode(tmp_path):
    file_a = write_map(tmp_path / "a.nc", np.ones((2, 2)))
    file_b = write_map(tmp_path / "b.nc", np.full((2, 2), 1.5))
    comparator = NetCDFComparator(atol=0.1, rtol=0.0, for_testing=False)

    comparator.compare_files(file_a, file_b, atol=0.6)
    assert not comparator.errors
    comparator.compare_files(file_a, file_b)
    assert len(comparator.errors) == 1


def test_exact_comparisons_ignore_tolerance_overrides(tmp_path):
    file_a = write_map(tmp_path / "a.nc", np.ones((2, 2)))
    file_b = write_map(tmp_path / "b.nc", np.full((2, 2), 1.5))
    comparator = NetCDFComparator(array_equal=True)

    with pytest.raises(AssertionError):
        comparator.compare_files(file_a, file_b, atol=10.0, rtol=10.0)


@pytest.mark.parametrize("shape", [(2, 2), (2, 2, 2)])
def test_file_rtol_override_uses_reference_values(tmp_path, shape):
    file_a = write_map(tmp_path / "a.nc", np.full(shape, 100.0))
    file_b = write_map(tmp_path / "b.nc", np.full(shape, 100.5))
    comparator = NetCDFComparator(atol=0.0, rtol=0.0)

    comparator.compare_files(file_a, file_b, rtol=0.01)
    assert (comparator.atol, comparator.rtol) == (0.0, 0.0)
    with pytest.raises(AssertionError):
        comparator.compare_files(file_a, file_b)


def test_default_rtol_and_explicit_zero_override(tmp_path):
    file_a = write_map(tmp_path / "a.nc", np.full((2, 2), 100.0))
    file_b = write_map(tmp_path / "b.nc", np.full((2, 2), 100.5))
    comparator = NetCDFComparator(atol=0.0, rtol=0.01)

    comparator.compare_files(file_a, file_b)
    comparator.compare_files(file_a, file_b, atol=0.0)
    comparator.compare_files(file_a, file_b, atol=None, rtol=None)
    with pytest.raises(AssertionError):
        comparator.compare_files(file_a, file_b, rtol=0.0)
    comparator.compare_files(file_a, file_b)


def test_rtol_override_at_selected_timestep(tmp_path):
    file_a = write_map(tmp_path / "a.nc", np.full((2, 2, 2), 100.0))
    file_b = write_map(tmp_path / "b.nc", np.full((2, 2, 2), 100.5))
    comparator = NetCDFComparator(atol=0.0, rtol=0.0)

    comparator.compare_files(file_a, file_b, timestep=datetime.datetime(2000, 1, 2), rtol=0.01)


def test_relative_tolerance_uses_file_b_as_reference(tmp_path):
    file_a = write_map(tmp_path / "a.nc", np.full((2, 2), 90.0))
    file_b = write_map(tmp_path / "b.nc", np.full((2, 2), 100.0))
    comparator = NetCDFComparator(atol=0.0, rtol=0.0)

    comparator.compare_files(file_a, file_b, rtol=0.1)
    with pytest.raises(AssertionError):
        comparator.compare_files(file_b, file_a, rtol=0.1)


def test_relative_tolerance_with_mask(tmp_path):
    values_a = np.full((2, 2), 100.0)
    values_b = np.full((2, 2), 100.5)
    values_b[0, 1] = 10000.0
    file_a = write_map(tmp_path / "a.nc", values_a)
    file_b = write_map(tmp_path / "b.nc", values_b)
    mask = write_map(tmp_path / "mask.nc", [[1, 0], [1, 1]])
    comparator = NetCDFComparator(mask=str(mask), atol=0.0, rtol=0.0)

    comparator.compare_files(file_a, file_b, rtol=0.01)
    with pytest.raises(AssertionError):
        comparator.compare_files(file_a, file_b)


def test_relative_tolerance_counts_only_differences_outside_tolerance(tmp_path):
    file_a = write_map(tmp_path / "a.nc", np.full((2, 2), 100.0))
    file_b = write_map(tmp_path / "b.nc", [[100.5, 100.5], [100.5, 102.0]])
    comparator = NetCDFComparator(atol=0.0, rtol=0.0,
                                  max_perc_diff=50.0, max_perc_large_diff=100.0)

    comparator.compare_files(file_a, file_b, rtol=0.01)
    with pytest.raises(AssertionError, match="100.00%"):
        comparator.compare_files(file_a, file_b)


@pytest.mark.parametrize("use_override", [False, True])
@pytest.mark.parametrize("outlier", [0.5, 1.5])
def test_large_difference_threshold_excludes_values_within_rtol(tmp_path, use_override, outlier):
    file_a = write_map(tmp_path / "a.nc", [[1000.0, 0.0], [0.0, 0.0]])
    file_b = write_map(tmp_path / "b.nc", [[1009.0, outlier], [0.0, 0.0]])
    tolerances = {"atol": 0.1, "rtol": 0.01}
    comparator = NetCDFComparator(
        max_perc_diff=100.0, max_perc_large_diff=0.0,
        **({"atol": 0.01, "rtol": 0.0} if use_override else tolerances),
    )
    overrides = tolerances if use_override else {}

    # The difference of 9 is accepted by rtol and must not trigger the large-
    # difference threshold of 1. Only the outlier is outside the tolerances.
    if outlier < 1.0:
        comparator.compare_files(file_a, file_b, **overrides)
    else:
        with pytest.raises(AssertionError, match="max diff: 1.500000"):
            comparator.compare_files(file_a, file_b, **overrides)
