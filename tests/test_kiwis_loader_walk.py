from datetime import datetime, timedelta
from pathlib import Path
from types import SimpleNamespace

from lisfloodutilities.gridding.lib.utils import KiwisLoader, FileUtils


def _make_loader(folder: Path, start, end, offset: int, force_time=None):
    """Build a KiwisLoader without running its constructor (no DEM or config files needed)."""
    conf = SimpleNamespace(
        start_date=start, end_date=end, force_time=force_time,
        input_timestamp_pattern='pr%Y%m%d%H%M_all.kiwis', points_timestamp_pattern='%Y%m%d%H%M',
        get_config_field=lambda group, prop: str(offset))
    loader = object.__new__(KiwisLoader)
    loader.conf = conf
    loader.infolder = folder
    loader.inwildcard = 'pr????????????_all.kiwis'
    loader.dates_to_process = {}
    loader.use_existing_file = False
    loader.var_code = 'pr'
    loader.files_list_dic = {}
    return loader


def _reference_keys(folder, start, end, offset, loader):
    keys = []
    for p in sorted(folder.rglob(loader.inwildcard)):
        ts = datetime.strptime(p.name, loader.conf.input_timestamp_pattern)
        if start <= ts + timedelta(days=offset) <= end:
            keys.append(ts.strftime(FileUtils.DATE_PATTERN_CONDENSED_SHORT))
    return keys


def test_pruned_walk_matches_rglob(tmp_path):
    day = datetime(2005, 12, 20)
    for i in range(0, 40 * 4):
        ts = day + timedelta(hours=6 * i)
        d = tmp_path / ts.strftime('%Y/%m/%d')
        d.mkdir(parents=True, exist_ok=True)
        (d / ts.strftime('pr%Y%m%d%H%M_all.kiwis')).write_text('x')
    # file in a non date folder must still be found
    (tmp_path / 'misc').mkdir()
    (tmp_path / 'misc' / 'pr200512250600_all.kiwis').write_text('x')
    for offset in (0, 1, -1):
        start, end = datetime(2005, 12, 26, 0), datetime(2005, 12, 27, 6)
        loader = _make_loader(tmp_path, start, end, offset)
        loader._KiwisLoader__load_kiwis_paths()
        assert list(loader.files_list_dic) == list(dict.fromkeys(_reference_keys(tmp_path, start, end, offset, loader)))
        assert len(loader.files_list_dic) > 0
