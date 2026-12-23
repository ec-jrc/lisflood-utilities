"""
Tests for the local staging used by the gridding writers when the output folder
does not support random writes (e.g. a gvfs smb mount).
"""
import logging
import os
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from netCDF4 import Dataset
from osgeo import gdal

import lisfloodutilities.gridding.lib.writers as writers
from lisfloodutilities.gridding.lib.writers import GDALWriter, NetCDFWriter, supports_random_write


def _no_random_write(monkeypatch):
    monkeypatch.setattr(writers, 'supports_random_write', lambda folder: False)


def _gdal_writer(filepath: Path) -> GDALWriter:
    """GDALWriter without running the Config dependent constructor."""
    w = object.__new__(GDALWriter)
    w._logger = logging.getLogger()
    w.quiet_mode = True
    w.overwrite_file = True
    w.current_timestamp = None
    w.filepath = filepath
    w.time_created = 'now'
    w.driver_gtiff = gdal.GetDriverByName('GTiff')
    for attr in ('Source_Software', 'reference', 'title', 'keywords', 'source', 'institution', 'comment',
                 'var_code', 'var_standard_name', 'var_long_name', 'cell_methods', 'units'):
        setattr(w, attr, attr)
    w.conf = SimpleNamespace(COORDINATE_MIN_X=0.0, CELL_SIZE_X=1.0, COORDINATE_MAX_Y=10.0, CELL_SIZE_Y=-1.0,
                             VALUE_NAN=-9999, scale_factor=0.1, add_offset=0.0)
    return w


def _netcdf_writer(filepath: Path, overwrite: bool) -> NetCDFWriter:
    w = object.__new__(NetCDFWriter)
    w._logger = logging.getLogger()
    w.quiet_mode = True
    w.overwrite_file = overwrite
    w.filepath = filepath
    w.nf = None
    w.staging_dir = None
    w.target_filepath = None
    return w


def test_probe_supported_on_local_folder(tmp_path):
    writers._RANDOM_WRITE_SUPPORT.clear()
    assert supports_random_write(tmp_path) is True
    # The probe file is removed
    assert list(tmp_path.iterdir()) == []


def test_probe_detects_unsupported_reopen(tmp_path, monkeypatch):
    writers._RANDOM_WRITE_SUPPORT.clear()
    real_open = open

    def fake_open(file, mode='r', *args, **kwargs):
        if 'r+' in mode:
            raise OSError(95, 'Operation not supported')
        return real_open(file, mode, *args, **kwargs)

    monkeypatch.setattr('builtins.open', fake_open)
    assert supports_random_write(tmp_path) is False
    monkeypatch.undo()
    assert list(tmp_path.iterdir()) == []
    writers._RANDOM_WRITE_SUPPORT.clear()


@pytest.mark.parametrize('staged', [False, True])
def test_gdal_writer_output_same_with_and_without_staging(tmp_path, monkeypatch, staged):
    if staged:
        _no_random_write(monkeypatch)
    target = tmp_path / 'out.tiff'
    grid = np.arange(50, dtype=np.int16).reshape(5, 10)
    w = _gdal_writer(target)
    w.write_timestep(grid)
    assert target.is_file()
    ds = gdal.Open(str(target))
    assert np.array_equal(ds.GetRasterBand(1).ReadAsArray(), grid)
    ds = None
    # Only the target file is in the output folder, and the staging folder is removed
    assert [p.name for p in tmp_path.iterdir()] == ['out.tiff']


def test_netcdf_writer_new_file_staged(tmp_path, monkeypatch):
    _no_random_write(monkeypatch)
    target = tmp_path / 'out.nc'
    w = _netcdf_writer(target, overwrite=False)
    working = w._NetCDFWriter__get_working_filepath(copy_existing=False)
    assert working != target
    w.nf = Dataset(working, 'w', format=NetCDFWriter.NETCDF_DATASET_FORMAT)
    w.nf.createDimension('x', 3)
    v = w.nf.createVariable('v', 'f8', ('x',))
    v[:] = [1.0, 2.0, 3.0]
    staging_dir = w.staging_dir
    w.close()
    assert not os.path.exists(staging_dir)
    with Dataset(target) as nc:
        assert list(nc.variables['v'][:]) == [1.0, 2.0, 3.0]


def test_netcdf_writer_append_staged_copies_existing(tmp_path, monkeypatch):
    target = tmp_path / 'out.nc'
    with Dataset(target, 'w', format=NetCDFWriter.NETCDF_DATASET_FORMAT) as nc:
        nc.createDimension('x', 3)
        nc.createVariable('v', 'f8', ('x',))[:] = [1.0, 2.0, 3.0]
    _no_random_write(monkeypatch)
    w = _netcdf_writer(target, overwrite=True)
    working = w._NetCDFWriter__get_working_filepath(copy_existing=True)
    w.nf = Dataset(working, 'r+')
    w.nf.variables['v'][1] = 20.0
    w.close()
    with Dataset(target) as nc:
        assert list(nc.variables['v'][:]) == [1.0, 20.0, 3.0]


def test_netcdf_writer_not_staged_on_local_folder(tmp_path):
    writers._RANDOM_WRITE_SUPPORT.clear()
    target = tmp_path / 'out.nc'
    w = _netcdf_writer(target, overwrite=False)
    assert w._NetCDFWriter__get_working_filepath(copy_existing=False) == target
    assert w.staging_dir is None


# --- Cleanup of the partial local files when a run fails -------------------------------------------

def _capture_staging_dirs(monkeypatch):
    created = []
    real = writers.make_staging_dir

    def spy(prefix):
        d = real(prefix)
        created.append(d)
        return d

    monkeypatch.setattr(writers, 'make_staging_dir', spy)
    return created


def test_gdal_writer_failure_deletes_local_file(tmp_path, monkeypatch):
    _no_random_write(monkeypatch)
    created = _capture_staging_dirs(monkeypatch)
    w = _gdal_writer(tmp_path / 'out.tiff')

    class FailingDriver:
        def Create(self, path, *args, **kwargs):
            Path(path).write_bytes(b'partial')
            raise RuntimeError('disk full')

    w.driver_gtiff = FailingDriver()
    with pytest.raises(RuntimeError):
        w.write_timestep(np.zeros((2, 2), dtype=np.int16))
    assert len(created) == 1 and not os.path.exists(created[0])
    assert created[0] not in writers._STAGING_DIRS
    assert list(tmp_path.iterdir()) == []


def test_netcdf_writer_discard_deletes_partial_file(tmp_path, monkeypatch):
    _no_random_write(monkeypatch)
    target = tmp_path / 'out.nc'
    w = _netcdf_writer(target, overwrite=False)
    working = w._NetCDFWriter__get_working_filepath(copy_existing=False)
    w.nf = Dataset(working, 'w', format=NetCDFWriter.NETCDF_DATASET_FORMAT)
    staging_dir = w.staging_dir
    w.discard()
    assert not os.path.exists(staging_dir)
    assert staging_dir not in writers._STAGING_DIRS
    # Nothing is copied to the output
    assert not target.exists()


def test_netcdf_writer_discard_keeps_existing_output_unchanged(tmp_path, monkeypatch):
    target = tmp_path / 'out.nc'
    with Dataset(target, 'w', format=NetCDFWriter.NETCDF_DATASET_FORMAT) as nc:
        nc.createDimension('x', 1)
        nc.createVariable('v', 'f8', ('x',))[:] = [1.0]
    before = target.read_bytes()
    _no_random_write(monkeypatch)
    w = _netcdf_writer(target, overwrite=True)
    w.nf = Dataset(w._NetCDFWriter__get_working_filepath(copy_existing=True), 'r+')
    w.nf.variables['v'][0] = 99.0
    w.discard()
    assert target.read_bytes() == before


def test_netcdf_writer_copy_failure_keeps_complete_local_file(tmp_path, monkeypatch):
    _no_random_write(monkeypatch)
    w = _netcdf_writer(tmp_path / 'out.nc', overwrite=False)
    working = w._NetCDFWriter__get_working_filepath(copy_existing=False)
    w.nf = Dataset(working, 'w', format=NetCDFWriter.NETCDF_DATASET_FORMAT)
    staging_dir = w.staging_dir

    def failing_copy(src, dst):
        raise OSError(5, 'Input/output error')

    monkeypatch.setattr(writers.shutil, 'copyfile', failing_copy)
    with pytest.raises(OSError):
        w.close()
    try:
        assert working.is_file()
        # Not deleted by discard() or by the atexit cleanup
        w.discard()
        writers.cleanup_staging_dirs()
        assert working.is_file()
    finally:
        monkeypatch.undo()
        writers.shutil.rmtree(staging_dir, ignore_errors=True)


def test_atexit_cleanup_deletes_unclosed_staging_dirs(tmp_path, monkeypatch):
    _no_random_write(monkeypatch)
    w = _netcdf_writer(tmp_path / 'out.nc', overwrite=False)
    working = w._NetCDFWriter__get_working_filepath(copy_existing=False)
    working.write_bytes(b'partial')
    writers.cleanup_staging_dirs()
    assert not working.parent.exists()
    assert writers._STAGING_DIRS == set()


SIGTERM_SCRIPT = '''
import signal, sys, time
from pathlib import Path
import lisfloodutilities.gridding.lib.writers as writers
from lisfloodutilities.gridding import generate_grids
signal.signal(signal.SIGTERM, generate_grids._exit_on_sigterm)
d = writers.make_staging_dir('lisflood_netcdf_')
Path(d, 'partial.nc').write_bytes(b'partial')
print(d, flush=True)
time.sleep(60)
'''


def test_sigterm_deletes_staging_dir():
    import signal
    import subprocess
    import sys
    env = dict(os.environ)
    env['PYTHONPATH'] = os.pathsep.join([str(Path(__file__).resolve().parents[1] / 'src'), env.get('PYTHONPATH', '')])
    proc = subprocess.Popen([sys.executable, '-c', SIGTERM_SCRIPT], stdout=subprocess.PIPE, text=True, env=env)
    try:
        staging_dir = proc.stdout.readline().strip()
        assert os.path.isdir(staging_dir)
        proc.send_signal(signal.SIGTERM)
        assert proc.wait(timeout=30) == 128 + signal.SIGTERM
        assert not os.path.exists(staging_dir)
    finally:
        if proc.poll() is None:
            proc.kill()
