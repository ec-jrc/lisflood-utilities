"""
Copyright 2019-2026 European Union

Licensed under the EUPL, Version 1.2 or as soon they will be approved by the European Commission  subsequent versions of the EUPL (the "Licence");

You may not use this work except in compliance with the Licence.
You may obtain a copy of the Licence at:

https://joinup.ec.europa.eu/sites/default/files/inline-files/EUPL%20v1_2%20EN(1).txt

Unless required by applicable law or agreed to in writing, software distributed under the Licence is distributed on an "AS IS" basis,
WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
See the Licence for the specific language governing permissions and limitations under the Licence.

"""

import atexit
import os
import sys
import shutil
import tempfile
import uuid
import time as timex
import warnings
import numpy as np
import copy
from argparse import ArgumentTypeError
from pathlib import Path
from datetime import datetime, timedelta
from typing import Optional, Callable, Any
from netCDF4 import Dataset, default_fillvals, date2num, num2date
from netCDF4._netCDF4 import Variable as NetCDF4Variable
from osgeo import osr, gdal
from lisfloodutilities.gridding.lib.utils import Printable, FileUtils, Config
from lisfloodutilities import version



# Cache of the random write support per filesystem device (st_dev)
_RANDOM_WRITE_SUPPORT = {}

# Local staging folders still in use. Removed on normal close, and by the atexit hook
# when the run ends early (exception, Ctrl+C or SIGTERM converted to SystemExit).
_STAGING_DIRS = set()


def make_staging_dir(prefix: str) -> str:
    staging_dir = tempfile.mkdtemp(prefix=prefix)
    _STAGING_DIRS.add(staging_dir)
    return staging_dir


def remove_staging_dir(staging_dir: Optional[str]):
    if staging_dir is None:
        return
    shutil.rmtree(staging_dir, ignore_errors=True)
    _STAGING_DIRS.discard(staging_dir)


def cleanup_staging_dirs():
    """Deletes the partial files of all the staging folders that were not closed."""
    for staging_dir in list(_STAGING_DIRS):
        remove_staging_dir(staging_dir)


atexit.register(cleanup_staging_dirs)


def supports_random_write(folder: Path) -> bool:
    """
    Checks if files in folder can be reopened for update (r+). Some network mounts,
    e.g. gvfs (smb-share via gvfsd-fuse), only support writing a file in one session and
    fail with 'Operation not supported', which breaks GDAL (GeoTIFF) and netCDF/HDF5 writes.
    The result is cached per filesystem device.
    """
    folder = Path(folder)
    try:
        key = os.stat(folder).st_dev
    except OSError:
        # Folder not accessible, let the writer raise its own error
        return True
    if key in _RANDOM_WRITE_SUPPORT:
        return _RANDOM_WRITE_SUPPORT[key]
    probe = folder.joinpath(f'.lisflood_write_probe_{os.getpid()}_{uuid.uuid4().hex}')
    supported = True
    try:
        with open(probe, 'wb') as f:
            f.write(b'\0' * 16)
        with open(probe, 'r+b') as f:
            f.seek(8)
            f.write(b'\1')
    except OSError:
        supported = False
    finally:
        try:
            os.remove(probe)
        except OSError:
            pass
    _RANDOM_WRITE_SUPPORT[key] = supported
    return supported


class OutputWriter(Printable):

    def __init__(self, conf: Config, overwrite_file: bool = False, quiet_mode: bool = False):
        super().__init__(quiet_mode)
        self.filepath = None
        self.overwrite_file = overwrite_file
        self.current_timestamp = None
        self.conf = conf
        self.__setup_metadata()

    def __setup_metadata(self):
        # General Attributes
        self.Source_Software = f'lisflood-utilities.gridding v{version} (interpolation: {self.conf.interpolation_mode})'
        self.reference = self.conf.get_config_field('GENERIC','NETCDF_REFERENCE')
        self.title = self.conf.get_config_field('GENERIC','NETCDF_TITLE')
        self.keywords = self.conf.get_config_field('GENERIC','NETCDF_KEYWORDS')
        self.source = self.conf.get_config_field('GENERIC','NETCDF_SOURCE')
        self.institution = self.conf.get_config_field('GENERIC','NETCDF_INSTITUTION')
        self.comment = self.conf.get_config_field('GENERIC','NETCDF_COMMENT')
        self.var_code = self.conf.get_config_field('PROPERTIES', 'VAR_CODE')
        self.var_standard_name = self.conf.get_config_field('PROPERTIES', 'STANDARD_NAME')
        self.var_long_name = self.conf.get_config_field('PROPERTIES', 'LONG_NAME')
        self.cell_methods = self.conf.get_config_field('PROPERTIES', 'CELL_METHODS')
        self.units = self.conf.get_config_field('PROPERTIES', 'UNIT')

    def setNaN(self, value, defaultNaN=np.nan):
        try:
            value[value==1e31] = defaultNaN
        except Exception as e:
            self.print_msg(f"value==1e31 : {str(e)}")
        try:
            value[value==self.conf.VALUE_NAN] = defaultNaN
        except Exception as e:
            self.print_msg(f"value=={self.conf.VALUE_NAN} : {str(e)}")
        try:
            value[value==-32768.0] = defaultNaN
        except Exception as e:
            self.print_msg(f"value==-32768.0 : {str(e)}")
        try:
            value[value==31082] = defaultNaN
        except Exception as e:
            self.print_msg(f"value==31082 : {str(e)}")
        value[value < self.conf.value_min_packed] = defaultNaN
        value[value > self.conf.value_max_packed] = defaultNaN
        return value

    def open(self, out_filename: Path):
        self.filepath = out_filename
        self.time_created = timex.ctime(timex.time())

    def print_grid_statistics(self, grid: np.ndarray):
        grid_min = np.nanmin(grid)
        grid_max = np.nanmax(grid)
        grid_mean = np.nanmean(grid)
        grid_percentile_10 = np.nanpercentile(grid, 10)
        grid_percentile_90 = np.nanpercentile(grid, 90)
        stats_string = (
            f'#APP_STATS: {{"TIMESTAMP": "{self.current_timestamp}", "VAR_CODE": "{self.conf.var_code}", '
            f'"MINIMUM_VALUE": {grid_min:.2f}, "MAXIMUM_VALUE": {grid_max:.2f}, '
            f'"MEAN_VALUE": {grid_mean:.2f}, "PERCENTILE_10": {grid_percentile_10:.2f}, '
            f'"PERCENTILE_90": {grid_percentile_90:.2f}}}'
        )
        self.print_msg(stats_string)
    
    def setup_grid(self, grid: np.ndarray) -> np.ndarray:
        raise NotImplementedError

    def write(self, grid: np.ndarray, timestamp: Optional[datetime] = None, print_stats: bool = True):
        raise NotImplementedError

    def write_timestep(self, grid: np.ndarray, timestep: int = -1):
        raise NotImplementedError

    def opened(self) -> bool:
        return not self.filepath is None

    def close(self):
        self.filepath = None


class NetCDFWriter(OutputWriter):
    NETCDF_DATASET_FORMAT = 'NETCDF4_CLASSIC'
    NETCDF_CONVENTIONS = 'CF-1.6'
    NETCDF_VAR_DATA_TYPE = 'f8' # np.float64
    NETCDF_COORDINATES_DATA_TYPE = 'i4' # np.int32
    NETCDF_VAR_TIME_CALENDAR_TYPE = 'proleptic_gregorian'
    COMPRESSION_LEVEL = 4

    def __init__(self, conf: Config, overwrite_file: bool = False, quiet_mode: bool = False):
        super().__init__(conf, overwrite_file, quiet_mode)
        self.nf = None
        self.netcdf_var_time_unit_pattern = self.conf.get_config_field('VAR_TIME','UNIT_PATTERN')
        self.netcdf_var_time = self.conf.get_config_field('VAR_TIME','NAME')
        self.time_frequency = int(self.conf.get_config_field('VAR_TIME','FREQUENCY'))
        self.calendar_type = self.NETCDF_VAR_TIME_CALENDAR_TYPE
        self.calendar_time_unit = self.conf.start_date.strftime(self.netcdf_var_time_unit_pattern)
        # Write index not set yet
        self.write_idx = -1
        self.is_new_file = False
        # Local staging copy, used when the output folder does not support random writes
        self.staging_dir = None
        self.target_filepath = None

    def open(self, out_filename: Path):
        super().open(out_filename)
        if self.filepath is not None and not os.path.isfile(self.filepath):
            self.nf = Dataset(self.__get_working_filepath(copy_existing=False), 'w', format=self.NETCDF_DATASET_FORMAT)
            self.__setup_netcdf_metadata()
            self.is_new_file = True
        elif self.filepath is not None and self.overwrite_file:
            self.nf = Dataset(self.__get_working_filepath(copy_existing=True), 'r+', clobber=True, format=self.NETCDF_DATASET_FORMAT)
        else:
            raise ArgumentTypeError(f'File {self.filepath} already exists. Use --force flag to append.')

    def __get_working_filepath(self, copy_existing: bool) -> Path:
        """
        Returns the path where the netCDF is written. If the output folder does not support random writes
        (e.g. gvfs mount) the file is written into a local temporary folder and copied to the output on close.
        """
        target = Path(self.filepath)
        if supports_random_write(target.parent):
            return target
        self.staging_dir = make_staging_dir('lisflood_netcdf_')
        self.target_filepath = target
        working = Path(self.staging_dir, target.name)
        if copy_existing:
            self.print_msg(f'Output folder does not support random writes, copying {target} to {working}')
            shutil.copyfile(target, working)
        else:
            self.print_msg(f'Output folder does not support random writes, writing to {working} and copying on close')
        return working

    def setup_grid(self, grid: np.ndarray, print_stats: bool = True) -> np.ndarray:
        values = self.setNaN(copy.deepcopy(grid))
        values = np.trunc(values)
        values[~np.isnan(values)] *= self.conf.scale_factor
        values[~np.isnan(values)] += self.conf.add_offset
        if print_stats:
            self.print_grid_statistics(values)
        values[np.isnan(values)] = self.conf.VALUE_NAN * self.conf.scale_factor + self.conf.add_offset
        return values

    def write(self, grid: np.ndarray, timestamp: Optional[datetime] = None, print_stats: bool = True):
        timestep = -1
        if timestamp is not None:
            self.current_timestamp = timestamp.strftime(FileUtils.DATE_PATTERN_SEPARATED)
            timestep = int(date2num(timestamp, self.calendar_time_unit, self.calendar_type))
        else:
            self.current_timestamp = None
        cur_grid = self.setup_grid(grid, print_stats)
        self.write_timestep(cur_grid, timestep)

    def write_timestep(self, grid: np.ndarray, timestep: int = -1):
        if timestep >= 0:
            if not self.opened():
                raise Exception("netCDF Dataset was not initialized. If file already exists, use --force flag to append.")
            self.__set_write_index(timestep)
            if self.nf is not None:
                self.nf.variables[self.netcdf_var_time][self.write_idx] = timestep
                self.nf.variables[self.var_code][self.write_idx, :, :] = grid

    def __set_write_index(self, timestep: int):
        if not self.is_new_file:
            # Writing into an existing file need to calculate write index
            if self.nf is not None:
                time_array = self.nf.variables[self.netcdf_var_time][:].tolist()
                self.write_idx = time_array.index(timestep)
        elif self.write_idx >= 0:
            self.write_idx += 1
        else:
            self.write_idx = 0

    def opened(self) -> bool:
        return not self.nf is None

    def close(self):
        super().close()
        if self.nf is not None:
            self.nf.close()
        self.nf = None
        if self.staging_dir is not None:
            working = Path(self.staging_dir, self.target_filepath.name)
            staging_dir, target = self.staging_dir, self.target_filepath
            self.staging_dir = None
            self.target_filepath = None
            try:
                self.print_msg(f'Copying {working} to {target}')
                shutil.copyfile(working, target)
            except BaseException:
                # The local file is complete, keep it so the run is not lost
                _STAGING_DIRS.discard(staging_dir)
                sys.stderr.write(f'Could not copy {working} to {target}. The complete file was kept in {working}\n')
                raise
            remove_staging_dir(staging_dir)

    def discard(self):
        """
        Closes the dataset after a failed run. A local staging copy is deleted without being copied
        to the output, so the output keeps its state from before the run.
        """
        try:
            if self.nf is not None:
                self.nf.close()
        except Exception:
            pass
        self.nf = None
        self.filepath = None
        if self.staging_dir is not None:
            self.print_msg(f'Run failed, deleting the partial file {Path(self.staging_dir, self.target_filepath.name)}')
            remove_staging_dir(self.staging_dir)
            self.staging_dir = None
            self.target_filepath = None

    def __set_property(
        self,
        netcdf_var: NetCDF4Variable,
        attr_name: str,
        section: str,
        option: str,
        conversion_function: Callable[[str], Any] = str,
    ) -> bool:
        """
        Set a property on a NetCDF variable with optional type conversion.
        
        Args:
            netcdf_var: The NetCDF variable to set the property on.
            attr_name: The name of the attribute to set on the variable.
            section: The configuration section to read from.
            option: The configuration option to read.
            conversion_function: A callable to convert the config value (default: str).
        
        Returns:
            True if the property was set successfully, False otherwise.
        
        Raises:
            ValueError: If the conversion function fails to convert the value.
            TypeError: If conversion_function is not callable.
        """
        # Ensure conversion_function is callable
        if not callable(conversion_function):
            raise TypeError(
                f"conversion_function must be callable, got {type(conversion_function).__name__}"
            )
        
        try:
            raw_value = self.conf.get_config_field(section, option)
        except (KeyError, AttributeError, ValueError) as e:
            self.print_msg(f"Config field not found: {section}/{option} - {e}")
            return False
        
        if raw_value is None:
            return False
        
        value = raw_value.strip()
        if not value:
            return False
        
        try:
            converted_value = conversion_function(value)
        except (ValueError, TypeError) as e:
            func_name = getattr(conversion_function, '__name__', repr(conversion_function))
            self.print_msg(
                f"Conversion failed for {section}/{option}: "
                f"'{value}' -> {func_name} - {e}"
            )
            raise ValueError(
                f"Failed to convert config value '{value}' for {attr_name} "
                f"using {func_name}"
            ) from e
        
        setattr(netcdf_var, attr_name, converted_value)
        return True

    def __setup_netcdf_metadata(self, start_date: Optional[datetime] = None):
        # General Attributes
        if self.nf is None:
            return
        self.nf.history = f'Created {self.time_created}'
        self.nf.Conventions = self.NETCDF_CONVENTIONS
        self.nf.Source_Software = self.Source_Software
        self.nf.reference = self.reference
        self.nf.title = self.title
        self.nf.keywords = self.keywords
        self.nf.source = self.source
        self.nf.institution = self.institution
        self.nf.comment = self.comment

        netcdf_var_x = self.conf.get_config_field('VAR_X','NAME')
        netcdf_var_y = self.conf.get_config_field('VAR_Y','NAME')
        # netcdf_var_time = self.conf.get_config_field('VAR_TIME','NAME')

#         ncols = int(self.conf.get_config_field('DIMENSION','COLUMNS'))
#         nrows = int(self.conf.get_config_field('DIMENSION','ROWS'))

        #Dimensions
        self.nf.createDimension(netcdf_var_x, self.conf.dem_ncols)
        self.nf.createDimension(netcdf_var_y, self.conf.dem_nrows)
        self.nf.createDimension(self.netcdf_var_time, None)

        #Variables
        longitude = self.nf.createVariable(netcdf_var_x, self.NETCDF_VAR_DATA_TYPE, (netcdf_var_x, ))
        longitude.standard_name= self.conf.get_config_field('VAR_X','STANDARD_NAME')
        longitude.long_name= self.conf.get_config_field('VAR_X','LONG_NAME')
        longitude.units = self.conf.get_config_field('VAR_X','UNIT')

        latitude = self.nf.createVariable(netcdf_var_y, self.NETCDF_VAR_DATA_TYPE, (netcdf_var_y, ))
        latitude.standard_name= self.conf.get_config_field('VAR_Y','STANDARD_NAME')
        latitude.long_name= self.conf.get_config_field('VAR_Y','LONG_NAME')
        latitude.units = self.conf.get_config_field('VAR_Y','UNIT')

        time = self.nf.createVariable(self.netcdf_var_time, self.NETCDF_VAR_DATA_TYPE, (self.netcdf_var_time, ))
        time.standard_name = self.conf.get_config_field('VAR_TIME','STANDARD_NAME')
        time.frequency = self.time_frequency
        time.calendar = self.calendar_type
        time.units = self.calendar_time_unit

        proj = self.nf.createVariable(self.conf.get_config_field('PROJECTION','GRID_MAPPING'), self.NETCDF_COORDINATES_DATA_TYPE)
        self.__set_property(proj, 'grid_mapping_name', 'PROJECTION', 'GRID_MAPPING')
        self.__set_property(proj, 'false_easting', 'PROJECTION', 'FALSE_EASTING', np.float32)
        self.__set_property(proj, 'false_northing', 'PROJECTION', 'FALSE_NORTHING', np.float32)
        self.__set_property(proj, 'longitude_of_projection_origin', 'PROJECTION', 'ORIGIN_LONGITUDE', np.float32)
        self.__set_property(proj, 'latitude_of_projection_origin', 'PROJECTION', 'ORIGIN_LATITUDE', np.float32)
        self.__set_property(proj, 'semi_major_axis', 'PROJECTION', 'SEMI_MAJOR_AXIS', np.float32)
        self.__set_property(proj, 'inverse_flattening', 'PROJECTION', 'INVERSE_FLATTENING', np.float32)
        self.__set_property(proj, 'proj4_params', 'PROJECTION', 'PARAMS')
        self.__set_property(proj, 'EPSG_code', 'PROJECTION', 'EPSG_CODE')
        self.__set_property(proj, 'spatial_ref', 'PROJECTION', 'STRING')
        # self.__set_property(proj, 'longitude_of_prime_meridian', 'PROJECTION', 'LONGITUDE_PRIME_MERIDIAN', np.float32)
        # self.__set_property(proj, 'GeoTransform', 'PROJECTION', 'GEO_TRANSFORM', self.__get_tuple)

        var_data_type_packed = self.conf.get_config_field('PROPERTIES', 'DATA_TYPE_PACKED')

        value = self.nf.createVariable(self.var_code, var_data_type_packed, (self.netcdf_var_time, netcdf_var_y, netcdf_var_x),
                                       zlib=True, complevel=self.COMPRESSION_LEVEL, fill_value=self.conf.VALUE_NAN) # , least_significant_digit=2)
        value.missing_value=self.conf.VALUE_NAN
        value.standard_name = self.var_standard_name
        value.long_name = self.var_long_name
        value.cell_methods = self.cell_methods
        value.units = self.units
        value.valid_min = self.conf.value_min_packed
        if self.conf.value_max != self.conf.VALUE_NAN:
            value.valid_max = self.conf.value_max_packed
        value.scale_factor = self.conf.scale_factor
        value.add_offset = self.conf.add_offset
        value.set_auto_maskandscale(True)
        self.__set_property(value, 'grid_mapping', 'PROJECTION', 'GRID_MAPPING')
        self.__set_property(value, 'esri_pe_string', 'PROJECTION', 'STRING')
        # self.__set_property(value, 'longitude_of_prime_meridian', 'PROJECTION', 'LONGITUDE_PRIME_MERIDIAN')
        # self.__set_property(value, 'GeoTransform', 'PROJECTION', 'GEO_TRANSFORM')

        latitude[:] = self.conf.dem.lat_values
        longitude[:] = self.conf.dem.lon_values

        self.print_msg(f'var-name: {self.var_standard_name}')
        self.print_msg(f'data-type-packed: {var_data_type_packed}')
        self.print_msg(f'scale: {value.scale}')
        self.print_msg(f'scale-factor: {value.scale_factor}')
        self.print_msg(f'offset: {value.add_offset}')
        self.print_msg(f'valid-min: {value.valid_min}')
        if self.conf.value_max != self.conf.VALUE_NAN:
            self.print_msg(f'valid-max: {value.valid_max}')
        else:
            self.print_msg('valid-max: N/A')


class GDALWriter(OutputWriter):

    def __init__(self, conf: Config, overwrite_file: bool = False, quiet_mode: bool = False):
        super().__init__(conf, overwrite_file, quiet_mode)
        self.driver_gtiff = gdal.GetDriverByName("GTiff")

    def setup_dataset_metadata(self, ds: gdal.Dataset) -> gdal.Dataset:
        ds.SetMetadataItem('SCALE', f'{self.conf.scale_factor}')
        ds.SetMetadataItem('OFFSET', f'{self.conf.add_offset}')
        ds.SetMetadataItem('NODATA', f'{self.conf.VALUE_NAN}')
        ds.SetMetadataItem('Source_Software', self.Source_Software)
        ds.SetMetadataItem('Created', f'{self.time_created}')
        ds.SetMetadataItem('reference', f'{self.reference}')
        ds.SetMetadataItem('title', f'{self.title}')
        ds.SetMetadataItem('keywords', f'{self.keywords}')
        ds.SetMetadataItem('source', f'{self.source}')
        ds.SetMetadataItem('institution', f'{self.institution}')
        ds.SetMetadataItem('comment', f'{self.comment}')
        ds.SetMetadataItem('var_code', f'{self.var_code}')
        ds.SetMetadataItem('var_standard_name', f'{self.var_standard_name}')
        ds.SetMetadataItem('var_long_name', f'{self.var_long_name}')
        ds.SetMetadataItem('cell_methods', f'{self.cell_methods}')
        ds.SetMetadataItem('units', f'{self.units}')
        if self.current_timestamp is not None:
            ds.SetMetadataItem('Timestamp', f'{self.current_timestamp}')
        return ds
    
    def setup_grid(self, grid: np.ndarray, print_stats: bool = True) -> np.ndarray:
        if print_stats:
            values = self.setNaN(copy.deepcopy(grid))
            values = values * self.conf.scale_factor + self.conf.add_offset
            self.print_grid_statistics(values)
        return grid

    def write(self, grid: np.ndarray, timestamp: Optional[datetime] = None, print_stats: bool = True):
        if timestamp is not None:
            self.current_timestamp = timestamp.strftime(FileUtils.DATE_PATTERN_SEPARATED)
        else:
            self.current_timestamp = None
        cur_grid = self.setup_grid(grid, print_stats)
        self.write_timestep(cur_grid)
        self.current_timestamp = None

    def write_timestep(self, grid: np.ndarray, timestep: int = -1):
        if not self.opened():
            raise Exception("Dataset was not initialized.")
        if self.overwrite_file or (self.filepath is not None and not self.filepath.is_file()):
            self.print_msg(f'Generating file: {self.filepath}')
            size_lats, size_lons = grid.shape
            # Some network mounts (e.g. gvfs) do not support the random writes GDAL needs.
            # In that case the file is created in a local temporary folder and copied in one sequential write.
            staging_dir = None
            working_filepath = Path(self.filepath)
            if not supports_random_write(working_filepath.parent):
                staging_dir = make_staging_dir('lisflood_tiff_')
                working_filepath = Path(staging_dir, working_filepath.name)
            try:
                ds = self.driver_gtiff.Create(str(working_filepath), size_lons, size_lats, 1, gdal.GDT_Int16, options=['COMPRESS=LZW'])
                # Upper Left x, East-West px resolution, rotation, Upper Left y, rotation, North-South px resolution
                ds.SetGeoTransform( [self.conf.COORDINATE_MIN_X, self.conf.CELL_SIZE_X, 0, self.conf.COORDINATE_MAX_Y, 0, self.conf.CELL_SIZE_Y ] )
                # Set CRS
                srs = osr.SpatialReference()
                srs.SetWellKnownGeogCS("WGS84")
                ds.SetProjection( srs.ExportToWkt() )
                # Write the band
                ds.GetRasterBand(1).SetNoDataValue(self.conf.VALUE_NAN)
                ds.GetRasterBand(1).SetScale(self.conf.scale_factor)
                ds.GetRasterBand(1).SetOffset(self.conf.add_offset)
                ds = self.setup_dataset_metadata(ds)
                ds.GetRasterBand(1).WriteArray(grid.astype(np.int16))
                ds.FlushCache()
                ds = None
                if staging_dir is not None:
                    shutil.copyfile(working_filepath, self.filepath)
            finally:
                # Deletes the local file, also when the creation or the copy fails
                remove_staging_dir(staging_dir)
            self.print_msg(f'Wrote file: {self.filepath}')
        else:
            self.print_msg(f'File already exists: {self.filepath}')
        self.close()

