"""Unit tests for the 6-hourly name index and lookup in decumulate_daily_grids (Requirements 8.1-8.6)."""
from argparse import ArgumentParser
from datetime import datetime, timedelta
from pathlib import Path
from types import SimpleNamespace

import pytest

from lisfloodutilities.gridding import decumulate_daily_grids as dd
from lisfloodutilities.gridding.lib.utils import FileUtils

PATTERN = 'pr6_%Y%m%d%H%M.kiwis'
WILDCARD = 'pr6_*.kiwis'
CONF = SimpleNamespace(input_timestamp_pattern=PATTERN, input_wildcard=WILDCARD)


def _touch(path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text('x')
    return path


def test_index_duplicate_names_smallest_path_wins(tmp_path):
    _touch(tmp_path / 'b' / 'pr6_202001010600.kiwis')
    expected = _touch(tmp_path / 'a' / 'pr6_202001010600.kiwis')
    _touch(tmp_path / 'c' / 'sub' / 'pr6_202001010600.kiwis')
    _touch(tmp_path / 'b' / 'other.txt')
    index = dd.build_kiwis_name_index(tmp_path, WILDCARD)
    assert index == {'pr6_202001010600.kiwis': expected}


def test_lazy_index_builds_once_on_first_get(tmp_path, monkeypatch):
    f = _touch(tmp_path / 'pr6_202001010600.kiwis')
    calls = []
    real = dd.build_kiwis_name_index
    monkeypatch.setattr(dd, 'build_kiwis_name_index', lambda *a: calls.append(a) or real(*a))
    lazy = dd.LazyKiwisNameIndex(tmp_path, WILDCARD)
    assert calls == []
    assert lazy.get(f.name) == f
    assert lazy.get('missing.kiwis') is None
    assert lazy.get(f.name) == f
    assert len(calls) == 1


def test_get_6hourly_filepath_uses_index(tmp_path):
    f = _touch(tmp_path / 'x' / 'pr6_202001010600.kiwis')
    idx = dd.LazyKiwisNameIndex(tmp_path, WILDCARD)
    got = dd.get_6hourly_filepath(ArgumentParser(), CONF, tmp_path, datetime(2020, 1, 1, 6), idx)
    assert got == f


def test_get_6hourly_filepath_fallback_when_index_lacks_name(tmp_path):
    # Index is built before the file exists, so it lacks the name; fallback rglob finds it.
    idx = dd.LazyKiwisNameIndex(tmp_path, WILDCARD)
    assert idx.get('anything') is None
    late = _touch(tmp_path / 'z' / 'pr6_202001010600.kiwis')
    got = dd.get_6hourly_filepath(ArgumentParser(), CONF, tmp_path, datetime(2020, 1, 1, 6), idx)
    assert got == late


def test_get_6hourly_filepath_without_index_smallest_wins(tmp_path):
    expected = _touch(tmp_path / 'a' / 'pr6_202001010600.kiwis')
    _touch(tmp_path / 'b' / 'pr6_202001010600.kiwis')
    got = dd.get_6hourly_filepath(ArgumentParser(), CONF, tmp_path, datetime(2020, 1, 1, 6))
    assert got == expected


@pytest.mark.parametrize('use_index', [False, True])
def test_get_6hourly_filepath_missing_error(tmp_path, capsys, use_index):
    idx = dd.LazyKiwisNameIndex(tmp_path, WILDCARD) if use_index else None
    with pytest.raises(SystemExit) as exc:
        dd.get_6hourly_filepath(ArgumentParser(), CONF, tmp_path, datetime(2020, 1, 1, 6), idx)
    assert exc.value.code == 2
    err = capsys.readouterr().err
    assert f'Input file pr6_202001010600.kiwis does not exist in folder {tmp_path}.' in err


# ---- main() flow: tree walked once across slots, never when nothing to process ----

def _run_main(tmp_path, monkeypatch, timestamps):
    d24 = tmp_path / 'd24'
    d6 = tmp_path / 'd6'
    d24.mkdir()
    d6.mkdir()
    paths = [(d24 / f'pr_{i}.kiwis', ts) for i, ts in enumerate(timestamps)]
    for p, ts in paths:
        _touch(p)
        for h in (0, 6, 12, 18, 24):
            _touch(d6 / 'sub' / (ts - timedelta(hours=h)).strftime(PATTERN))

    builds = []
    real = dd.build_kiwis_name_index
    monkeypatch.setattr(dd, 'build_kiwis_name_index', lambda *a: builds.append(a) or real(*a))
    runs = []
    monkeypatch.setattr(dd, 'run', lambda *a, **k: runs.append(a))
    monkeypatch.setattr(dd, 'Config', lambda *a, **k: CONF)
    monkeypatch.setattr(dd, 'get_24h_kiwis_paths', lambda *a, **k: paths)
    monkeypatch.setattr(FileUtils, 'get_config_type_path', lambda self, *a: str(tmp_path))
    monkeypatch.setattr(FileUtils, 'get_config_file', lambda self, *a: 'conf.txt')

    rc = dd.main(['-d', str(d24), '-g', str(d6), '-c', '5x5km', '-v', 'pr', '-6', 'pr6',
                  '-s', '20200101000000', '-e', '20200110000000', '-q'])
    return rc, builds, runs


def test_main_walks_6h_tree_once_for_several_daily_slots(tmp_path, monkeypatch):
    stamps = [datetime(2020, 1, d, 6) for d in (2, 3, 4)]
    rc, builds, runs = _run_main(tmp_path, monkeypatch, stamps)
    assert rc == 0
    assert len(runs) == 3
    assert len(builds) == 1


def test_main_does_not_walk_6h_tree_without_daily_files(tmp_path, monkeypatch):
    rc, builds, runs = _run_main(tmp_path, monkeypatch, [])
    assert rc == 0
    assert runs == []
    assert builds == []


def test_main_missing_6h_file_exits_with_status_2(tmp_path, monkeypatch, capsys):
    stamps = [datetime(2020, 1, 2, 6)]
    d6 = tmp_path / 'd6'
    # build everything, then remove one required 6h file
    orig = _run_main
    rc, _, _ = orig(tmp_path, monkeypatch, stamps)
    assert rc == 0
    (d6 / 'sub' / stamps[0].strftime(PATTERN)).unlink()
    with pytest.raises(SystemExit) as exc:
        dd.main(['-d', str(tmp_path / 'd24'), '-g', str(d6), '-c', '5x5km', '-v', 'pr', '-6', 'pr6',
                 '-s', '20200101000000', '-e', '20200110000000', '-q'])
    assert exc.value.code == 2
    assert 'does not exist in folder' in capsys.readouterr().err
