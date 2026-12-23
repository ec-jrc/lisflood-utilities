import os
import random
from datetime import datetime, timedelta
from pathlib import Path
from types import SimpleNamespace

import pytest

from lisfloodutilities.gridding.decumulate_daily_grids import (
    get_24h_kiwis_paths, get_timestamp_from_filename, processable_file)

PATTERN = '%Y%m%d%H%M.kiwis'


def make_conf(start=None, end=None):
    return SimpleNamespace(input_wildcard='*.kiwis', input_timestamp_pattern=PATTERN,
                           force_time=None, start_date=start, end_date=end)


def reference_paths(conf, infolder):
    """Original implementation: sorted(rglob) + processable_file."""
    result = []
    for filename in sorted(infolder.rglob(conf.input_wildcard)):
        ts = get_timestamp_from_filename(conf, filename)
        if processable_file(ts, conf.start_date, conf.end_date):
            result.append((filename, ts))
    return result


def touch(folder: Path, ts: datetime):
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / ts.strftime(PATTERN)
    path.write_text('x')
    return path


def dated_file(root: Path, ts: datetime, layout='%Y/%m/%d'):
    return touch(root / ts.strftime(layout), ts)


def check(root, start, end):
    conf = make_conf(start, end)
    actual = get_24h_kiwis_paths(conf, root, start, end)
    assert actual == reference_paths(conf, root)
    return actual


D0 = datetime(2023, 1, 2, 6, 0)
D1 = datetime(2023, 1, 3, 6, 0)


def test_standard_tree_and_neighbor_day(tmp_path):
    for day in range(28, 32):
        dated_file(tmp_path, datetime(2022, 12, day, 6))
    for day in range(1, 7):
        dated_file(tmp_path, datetime(2023, 1, day, 6))
    # file in neighboring day folder whose timestamp falls in range
    touch(tmp_path / '2023' / '01' / '01', D0)
    touch(tmp_path / '2023' / '01' / '04', D1)
    res = check(tmp_path, D0, D1)
    assert len(res) >= 4


def test_none_dates_do_not_prune(tmp_path):
    for day in range(1, 4):
        dated_file(tmp_path, datetime(2023, 1, day, 6))
    assert check(tmp_path, None, None) == []
    check(tmp_path, D0, None)
    check(tmp_path, None, D1)


def test_non_date_folders_are_descended(tmp_path):
    touch(tmp_path / 'backup' / 'old', D0)
    touch(tmp_path / '2023' / 'extra' / '99', D0)
    touch(tmp_path / '2023' / 'misc', D1)
    touch(tmp_path / 'nested' / '2023' / '01' / '03', D1)  # date tree below a non-date folder
    touch(tmp_path / '2023' / '01' / '01' / 'sub', D0)
    res = check(tmp_path, D0, D1)
    assert len(res) == 5


@pytest.mark.parametrize('bad', ['13', '00', '1', '001', 'ab', '2x', '١٢'])
def test_invalid_month_names(tmp_path, bad):
    touch(tmp_path / '2023' / bad, D0)
    touch(tmp_path / '2023' / bad / '02', D1)
    dated_file(tmp_path, D0)
    check(tmp_path, D0, D1)


@pytest.mark.parametrize('bad', ['00', '32', '31', '30', '29', '1', '2a'])
def test_invalid_day_names(tmp_path, bad):
    # February 2023 has 28 days, so 29-31 are invalid
    touch(tmp_path / '2023' / '02' / bad, datetime(2023, 2, 15, 6))
    touch(tmp_path / '2023' / '02' / bad / 'deeper', datetime(2023, 2, 15, 6))
    dated_file(tmp_path, datetime(2023, 2, 14, 6))
    check(tmp_path, datetime(2023, 2, 15, 0), datetime(2023, 2, 16, 0))


def test_out_of_range_folders_with_consistent_files(tmp_path):
    touch(tmp_path / '2020' / '05' / '05', datetime(2020, 5, 5, 6))
    touch(tmp_path / '2023' / '01' / '20', datetime(2023, 1, 20, 6))
    touch(tmp_path / '2023' / '01' / '02', D0)
    touch(tmp_path / '2023' / '01' / '03', D1)
    res = check(tmp_path, D0, D1)
    assert [ts for _, ts in res] == [D0, D1]


def test_hidden_directories(tmp_path):
    touch(tmp_path / '.hidden', D0)
    touch(tmp_path / '.2023' / '01' / '02', D0)
    touch(tmp_path / '2023' / '.cache', D1)
    touch(tmp_path / '2023' / '01' / '.02', D0)
    dated_file(tmp_path, D0)
    check(tmp_path, D0, D1)


def test_symlinked_directories(tmp_path):
    root = tmp_path / 'root'
    outside = tmp_path / 'outside'
    touch(outside / 'data', D0)
    touch(outside / '2023' / '01' / '02', D0)
    dated_file(root, D0)
    root.mkdir(exist_ok=True)
    try:
        os.symlink(outside / 'data', root / 'link_data', target_is_directory=True)
        os.symlink(outside / '2023', root / '2024', target_is_directory=True)
        os.symlink(root / '2023' / '01', root / '2023' / '02', target_is_directory=True)
    except OSError:
        pytest.skip('symlinks not supported')
    check(root, D0, D1)
    check(root, None, None)


def test_random_trees(tmp_path):
    rnd = random.Random(1234)
    base = datetime(2022, 12, 20)
    for i in range(6):
        root = tmp_path / f'tree{i}'
        for _ in range(60):
            ts = base + timedelta(days=rnd.randint(0, 40), hours=rnd.choice([0, 6, 12, 18]))
            layout = rnd.choice(['%Y/%m/%d', '%Y/%m', '%Y', '', 'misc/%Y/%m/%d', '%Y/%m/%d/x'])
            dated_file(root, ts, layout)
        start = base + timedelta(days=rnd.randint(0, 30), hours=6)
        end = start + timedelta(days=rnd.randint(0, 5))
        check(root, start, end)
        check(root, start, None)
        check(root, None, end)
