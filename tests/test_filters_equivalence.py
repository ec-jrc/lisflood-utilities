"""
Equivalence tests between the vectorized filter helpers and the original row-wise implementations.
"""
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from hypothesis import HealthCheck, given, settings, strategies as st
from scipy.spatial import cKDTree

from lisfloodutilities.gridding.decumulate_daily_grids import main as decumulate_main
from lisfloodutilities.gridding.lib import filters as filters_module
from lisfloodutilities.gridding.lib.filters import (DowgradedDailyTo6HourlyObservationsKiwisFilter,
                                                    ObservationsKiwisFilter)

PROVIDERS = [1, 2, 3]
RADII_KM = {1: 5.0, 2: 1.287, 3: 20.0}

lon_st = st.floats(min_value=-30.0, max_value=45.0, allow_nan=False, allow_infinity=False)
lat_st = st.floats(min_value=-60.0, max_value=70.0, allow_nan=False, allow_infinity=False)


@st.composite
def station_sets(draw):
    """Generate daily and 6-hourly stations (0 to 500 each). Some 6-hourly stations are placed
    close to a daily station, around the radius boundary, to exercise the inclusive limit."""
    n_daily = draw(st.integers(min_value=0, max_value=500))
    daily = [(draw(lon_st), draw(lat_st), draw(st.sampled_from(PROVIDERS))) for _ in range(n_daily)]
    n_6h = draw(st.integers(min_value=0, max_value=500))
    stations_6h = []
    for _ in range(n_6h):
        if daily and draw(st.booleans()):
            lon, lat, prov = draw(st.sampled_from(daily))
            radius_km = RADII_KM[prov]
            _, lon_deg = ObservationsKiwisFilter.calculate_radius(np.float32(lat), np.float32(lon), radius_km)
            factor = draw(st.sampled_from([0.0, 0.5, 0.999999, 1.0, 1.000001, 1.5, 3.0]))
            sign = draw(st.sampled_from([-1.0, 1.0]))
            stations_6h.append((lon + sign * float(lon_deg) * factor, lat, draw(st.sampled_from(PROVIDERS))))
        else:
            stations_6h.append((draw(lon_st), draw(lat_st), draw(st.sampled_from(PROVIDERS))))
    return daily, stations_6h


def _make_filter() -> DowgradedDailyTo6HourlyObservationsKiwisFilter:
    return DowgradedDailyTo6HourlyObservationsKiwisFilter(filter_args=dict(RADII_KM), quiet_mode=True)


# Feature: decumulate-performance, Property 1: For all generated sets of daily and 6-hourly stations,
# the vectorized neighbor check returns the same boolean as the row-wise check
@settings(max_examples=100, deadline=None)
@given(data=station_sets())
def test_neighbor_mask_matches_row_wise(data):
    """**Validates: Requirements 2.3, 6.1, 6.6**"""
    daily, stations_6h = data
    flt = _make_filter()
    df = pd.DataFrame(daily, columns=[flt.COL_LON, flt.COL_LAT, flt.COL_PROVIDER_ID])
    df6 = pd.DataFrame(stations_6h, columns=[flt.COL_LON, flt.COL_LAT, flt.COL_PROVIDER_ID])
    tree = cKDTree(df6[[flt.COL_LON, flt.COL_LAT]].to_numpy(dtype=np.float64).reshape(-1, 2))

    for provider_id, radius in RADII_KM.items():
        expected = df.apply(flt.has_neighbor_within_radius_from_other_providers, axis=1,
                            tree=tree, provider_id=provider_id, radius=radius) if len(df) > 0 \
            else pd.Series([], dtype=bool)
        actual = flt.get_neighbor_within_radius_mask(df, tree, provider_id, radius)
        assert len(actual) == len(df)
        assert actual.dtype == bool
        assert actual.tolist() == expected.astype(bool).tolist(), (
            f'Mismatch for provider {provider_id}, radius {radius}\n'
            f'daily={daily}\n6h={stations_6h}')


NUM_6H_SLOTS = 4
DAILY_VALUES = [-2.0, 0.0, 0.5, 1.0, 2.0, 3.0, 5.0, 8.0, 10.0, 12.5]
SUM_6H_VALUES = [0.0, 0.5, 1.0, 2.0, 3.0, 5.0, 8.0, 12.0]


@st.composite
def decumulation_sets(draw):
    """Generate daily stations (lon, lat, provider, value) and 6-hourly aggregate stations
    (lon, lat, provider, sum_6h_values, count_6h_slots). Values and counts come from small pools so
    that ties on slot count and difference, negative differences and all-negative candidate sets are
    frequent. Many 6-hourly stations are placed at, or around the radius boundary of, a daily station,
    often at identical coordinates (several candidates for one daily station)."""
    n_daily = draw(st.integers(min_value=0, max_value=500))
    daily = [(draw(lon_st), draw(lat_st), draw(st.sampled_from(PROVIDERS)), draw(st.sampled_from(DAILY_VALUES)))
             for _ in range(n_daily)]
    n_6h = draw(st.integers(min_value=0, max_value=500))
    stations_6h = []
    for _ in range(n_6h):
        sum_6h = draw(st.sampled_from(SUM_6H_VALUES))
        count_6h = draw(st.integers(min_value=0, max_value=NUM_6H_SLOTS))
        if daily and draw(st.booleans()):
            lon, lat, prov, _value = draw(st.sampled_from(daily))
            _, lon_deg = ObservationsKiwisFilter.calculate_radius(np.float32(lat), np.float32(lon), RADII_KM[prov])
            factor = draw(st.sampled_from([0.0, 0.0, 0.5, 0.999999, 1.0, 1.000001, 1.5, 3.0]))
            sign = draw(st.sampled_from([-1.0, 1.0]))
            stations_6h.append((lon + sign * float(lon_deg) * factor, lat, draw(st.sampled_from(PROVIDERS)),
                                sum_6h, count_6h))
        else:
            stations_6h.append((draw(lon_st), draw(lat_st), draw(st.sampled_from(PROVIDERS)), sum_6h, count_6h))
    return daily, stations_6h


def _build_frames(flt, daily, stations_6h):
    df = pd.DataFrame(daily, columns=[flt.COL_LON, flt.COL_LAT, flt.COL_PROVIDER_ID, flt.COL_VALUE])
    df6 = pd.DataFrame(stations_6h, columns=[flt.COL_LON, flt.COL_LAT, flt.COL_PROVIDER_ID,
                                             'sum_6h_values', 'count_6h_slots'])
    df6 = df6.reset_index(drop=True)
    tree = cKDTree(df6[[flt.COL_LON, flt.COL_LAT]].to_numpy(dtype=np.float64).reshape(-1, 2))
    return df, df6, tree


def _row_wise_values(flt, df, df6, tree, provider_id, radius) -> np.ndarray:
    if len(df) == 0:
        return np.array([], dtype=np.float64)
    expected = df.apply(flt.get_decumulated_24h_value_for_missing_6h_values, axis=1, tree=tree,
                        stations_6h_df=df6, provider_id=provider_id, radius=radius)
    return expected.to_numpy(dtype=np.float64)


# Feature: decumulate-performance, Property 2: For all generated sets of daily and 6-hourly aggregate stations,
# the vectorized decumulated value equals the row-wise value (abs diff <= 1e-9, NaN in the same positions)
@settings(max_examples=100, deadline=None,
          suppress_health_check=[HealthCheck.too_slow, HealthCheck.data_too_large, HealthCheck.large_base_example])
@given(data=decumulation_sets())
def test_decumulated_values_match_row_wise(data):
    """**Validates: Requirements 2.4, 3.6, 6.2, 6.6**"""
    daily, stations_6h = data
    flt = _make_filter()
    flt.num_6h_slots = NUM_6H_SLOTS
    df, df6, tree = _build_frames(flt, daily, stations_6h)

    for provider_id, radius in RADII_KM.items():
        expected = _row_wise_values(flt, df, df6, tree, provider_id, radius)
        actual = flt.get_decumulated_24h_values(df, tree, df6, provider_id, radius)
        assert len(actual) == len(df)
        assert actual.index.equals(df.index)
        try:
            np.testing.assert_allclose(actual.to_numpy(dtype=np.float64), expected, rtol=0.0, atol=1e-9,
                                       equal_nan=True)
        except AssertionError as e:
            raise AssertionError(f'Mismatch for provider {provider_id}, radius {radius}\n'
                                 f'daily={daily}\n6h={stations_6h}\n{e}') from None


def _example_values(daily, stations_6h, provider_id=1):
    flt = _make_filter()
    flt.num_6h_slots = NUM_6H_SLOTS
    df, df6, tree = _build_frames(flt, daily, stations_6h)
    return flt.get_decumulated_24h_values(df, tree, df6, provider_id, RADII_KM[provider_id]).tolist()


def test_decumulated_value_exactly_zero_is_kept():
    """**Validates: Requirements 3.6**"""
    # daily 3.0, 6h sum 3.0 with 3 slots -> (3.0 - 3.0) / 1 = 0.0, which the filter keeps (>= 0.0)
    values = _example_values([(10.0, 45.0, 1, 3.0)], [(10.0, 45.0, 2, 3.0, 3)])
    assert values == [0.0]
    kept = pd.Series(values)[pd.Series(values) >= 0.0]
    assert len(kept) == 1


def test_decumulated_value_negative_is_excluded():
    """**Validates: Requirements 3.6**"""
    # a single candidate is used even when daily - sum is negative; the filter then excludes the station
    values = _example_values([(10.0, 45.0, 1, 1.0)], [(10.0, 45.0, 2, 3.0, 3)])
    assert values == [-2.0]
    kept = pd.Series(values)[pd.Series(values) >= 0.0]
    assert len(kept) == 0


# ---------------------------------------------------------------------------------------------
# Property 4: empty providers / empty datasets
# The expected results below were checked against the original (HEAD) implementation, which on these
# inputs does not raise and keeps the column dtypes when the input frames are typed.
# ---------------------------------------------------------------------------------------------
CONFIGURED_PROVIDERS = [1, 2]
OTHER_PROVIDER = 3
SLOT_TIMESTAMPS = ['202001020000', '202001010600', '202001011200', '202001011800', '202001020000']
KIWIS_COLUMNS = ['station_longitude', 'station_latitude', 'site_no', 'station_no', 'station_id', 'ts_value', 'q_code']
KIWIS_DTYPES = {'station_longitude': 'float64', 'station_latitude': 'float64', 'site_no': 'int64',
                'station_no': 'object', 'station_id': 'int64', 'ts_value': 'float64', 'q_code': 'object'}


def _kiwis_df(rows) -> pd.DataFrame:
    """Typed KiWIS-like dataframe (also when rows is empty)."""
    return pd.DataFrame(rows, columns=KIWIS_COLUMNS).astype(KIWIS_DTYPES)


@st.composite
def kiwis_rows(draw, providers, max_rows=30):
    n = draw(st.integers(min_value=0, max_value=max_rows))
    return [(draw(lon_st), draw(lat_st), draw(st.sampled_from(providers)), f'n{i}', i,
             draw(st.sampled_from(DAILY_VALUES)), draw(st.sampled_from(['40', '120', '160'])))
            for i in range(n)]


def _run_filter(daily_rows, slot_rows_list):
    flt = DowgradedDailyTo6HourlyObservationsKiwisFilter(
        filter_args={p: RADII_KM[p] for p in CONFIGURED_PROVIDERS}, quiet_mode=True)
    daily = _kiwis_df(daily_rows)
    slots = [_kiwis_df(rows) for rows in slot_rows_list]
    daily_before = daily.copy(deep=True)
    slots_before = [s.copy(deep=True) for s in slots]
    result = flt.filter([None] * 5, SLOT_TIMESTAMPS, [daily] + slots)
    return result, slots_before, daily_before


# Feature: decumulate-performance, Property 4: No-op on providers/datasets with zero daily or zero 6-hourly stations
@settings(max_examples=100, deadline=None, suppress_health_check=[HealthCheck.too_slow, HealthCheck.data_too_large])
@given(daily_rows=kiwis_rows(providers=[OTHER_PROVIDER]),
       slot_rows_list=st.lists(kiwis_rows(providers=[1, 2, OTHER_PROVIDER]), min_size=4, max_size=4))
def test_daily_without_configured_providers_leaves_slots_unchanged(daily_rows, slot_rows_list):
    """**Validates: Requirements 2.7, 6.4**"""
    result, slots_before, _ = _run_filter(daily_rows, slot_rows_list)
    assert len(result) == 5
    for out, before in zip(result[1:], slots_before):
        # same columns, index, row order, dtypes and values as the input slot dataframe
        pd.testing.assert_frame_equal(out, before, check_dtype=True, check_exact=True)


# Feature: decumulate-performance, Property 4: No-op on providers/datasets with zero daily or zero 6-hourly stations
@settings(max_examples=100, deadline=None, suppress_health_check=[HealthCheck.too_slow, HealthCheck.data_too_large])
@given(daily_rows=kiwis_rows(providers=[1, 2, OTHER_PROVIDER]))
def test_zero_6hourly_stations_adds_no_decumulated_rows(daily_rows):
    """**Validates: Requirements 2.7, 6.5**"""
    result, _, _ = _run_filter(daily_rows, [[], [], [], []])
    assert len(result) == 5
    # With no 6-hourly station nothing has a neighbor: the only rows added are the daily stations of the
    # configured providers divided by the 4 slots (no decumulated rows), in the daily order.
    expected = _kiwis_df(daily_rows)
    expected = expected[expected['site_no'].isin(CONFIGURED_PROVIDERS)].reset_index(drop=True)
    expected['ts_value'] = expected['ts_value'] / 4
    for out in result[1:]:
        pd.testing.assert_frame_equal(out, expected, check_dtype=True, check_exact=True)


# Feature: decumulate-performance, Property 4: No-op on providers/datasets with zero daily or zero 6-hourly stations
def test_zero_daily_and_zero_6hourly_stations_returns_empty_typed_frames():
    """**Validates: Requirements 2.7, 6.4, 6.5**"""
    result, slots_before, daily_before = _run_filter([], [[], [], [], []])
    assert len(result) == 5
    assert len(result[0]) == 0
    for out, before in zip(result[1:], slots_before):
        pd.testing.assert_frame_equal(out, before, check_dtype=True, check_exact=True)


# ---------------------------------------------------------------------------------------------
# Call-count and public-API tests (requirements 2.3, 2.5, 2.6, 2.7)
# cKDTree is a C type, so its methods cannot be patched. The filters module name `cKDTree` is replaced
# by a counting subclass instead. Every tree built by the filter is recorded with its query calls.
# ---------------------------------------------------------------------------------------------
class _RecordingKDTree(cKDTree):
    instances = []

    def __init__(self, data, *args, **kwargs):
        super().__init__(data, *args, **kwargs)
        self.query_calls = []
        _RecordingKDTree.instances.append(self)

    def query_ball_point(self, x, r, *args, **kwargs):
        self.query_calls.append(np.asarray(x).shape)
        return super().query_ball_point(x, r, *args, **kwargs)


@pytest.fixture
def recording_trees(monkeypatch):
    _RecordingKDTree.instances = []
    monkeypatch.setattr(filters_module, 'cKDTree', _RecordingKDTree)
    yield _RecordingKDTree.instances
    _RecordingKDTree.instances = []


def _row(lon, lat, provider, num, station_id, value):
    return (lon, lat, provider, num, station_id, value, '40')


def test_one_tree_per_dataset_and_one_batched_query_per_provider(recording_trees):
    """**Validates: Requirements 2.3, 2.5**"""
    # two daily stations per configured provider (at the same coordinates as a 6-hourly station of provider 3)
    daily = [_row(10.0, 45.0, 1, 'a1', 1, 8.0), _row(10.0, 45.0, 1, 'a2', 2, 8.0),
             _row(20.0, 45.0, 2, 'b1', 3, 8.0), _row(20.0, 45.0, 2, 'b2', 4, 8.0)]
    c = lambda v: _row(10.0, 45.0, 3, 'c', 10, v)  # incomplete: slots 0 and 1 only
    d = lambda v: _row(20.0, 45.0, 3, 'd', 11, v)  # incomplete: slots 0, 1 and 2
    e = lambda v: _row(0.0, 0.0, 3, 'e', 12, v)    # complete (all 4 slots), far from the daily stations
    slots = [[c(1.0), d(1.0), e(1.0)], [c(1.0), d(1.0), e(1.0)], [d(1.0), e(1.0)], [e(1.0)]]

    result, _, _ = _run_filter(daily, slots)

    trees = list(recording_trees)
    # tree_all_6h, tree_complete_6h, tree_missing_6h and one tree per 6-hourly slot: built once each
    assert len(trees) == 7
    assert [t.n for t in trees] == [3, 1, 2, 3, 3, 2, 1]
    for tree in trees:
        # one batched call per configured provider, each covering both stations of that provider
        assert tree.query_calls == [(2, 2), (2, 2)], tree.query_calls
    # sanity: the decumulation happened (daily stations of providers 1 and 2 are neighbors of C and D)
    assert len(result) == 5


def test_provider_without_daily_rows_issues_no_query_and_adds_no_rows(recording_trees):
    """**Validates: Requirements 2.3, 2.7**"""
    # configured providers are 1 and 2, but all daily stations belong to provider 1
    daily = [_row(10.0, 45.0, 1, 'a1', 1, 8.0), _row(10.0, 45.0, 1, 'a2', 2, 8.0)]
    c = lambda v: _row(10.0, 45.0, 3, 'c', 10, v)
    e = lambda v: _row(0.0, 0.0, 3, 'e', 12, v)
    slots = [[c(1.0), e(1.0)], [c(1.0), e(1.0)], [e(1.0)], [e(1.0)]]

    result, slots_before, _ = _run_filter(daily, slots)

    assert len(recording_trees) == 7
    for tree in recording_trees:
        assert tree.query_calls == [(2, 2)], tree.query_calls  # only provider 1, once
    # no output row for provider 2 and no error
    for out in result[1:]:
        assert 2 not in set(out['site_no'])
    # slots 2 and 3 have no neighbor C: both daily stations (value 8 -> decumulated) are added there
    assert len(result[3]) == len(slots_before[2]) + 2
    assert len(result[4]) == len(slots_before[3]) + 2


def test_each_input_kiwis_file_is_read_once(monkeypatch, tmp_path):
    """**Validates: Requirements 2.6**"""
    cur_folder = os.path.dirname(os.path.realpath(__file__))
    configuration_base_folder = Path(cur_folder) / '../src/lisfloodutilities/gridding/configuration'
    input_folder = Path(cur_folder) / 'data/decumulate/meteo_in'
    reads = []
    original_read_csv = pd.read_csv

    def spy_read_csv(filepath_or_buffer, *args, **kwargs):
        reads.append(str(filepath_or_buffer))
        return original_read_csv(filepath_or_buffer, *args, **kwargs)

    monkeypatch.setattr(pd, 'read_csv', spy_read_csv)
    argv = ['--conf', '1arcmin', '--pathconf', f'{configuration_base_folder}',
            '--var24h', 'pr', '--var6h', 'pr6', '--out', f'{tmp_path}',
            '--pr24h', f'{input_folder}/pr/', '-s', '20051226000000', '-e', '20051226060001',
            '--pr6h', f'{input_folder}/pr6/', '--quiet']

    assert decumulate_main(argv) == 0

    kiwis_reads = [r for r in reads if r.endswith('.kiwis')]
    assert len(kiwis_reads) == 5, kiwis_reads  # 1 daily + 4 six-hourly files
    assert len(set(kiwis_reads)) == len(kiwis_reads), f'A file was read more than once: {kiwis_reads}'


# ---------------------------------------------------------------------------------------------
# Property 3: status translation
# ---------------------------------------------------------------------------------------------
from datetime import datetime as _dt, timedelta as _td
from lisfloodutilities.gridding.lib.filters import KiwisFilter

_BASE_TS = _dt(2020, 1, 1, 0, 0, 0)
_STATUS_WORDS = ['Active', 'Inactive', 'yes', 'no', 'Closed', 'Under construction', 'Unknown', 'maybe', '']
_ts_offsets = st.integers(min_value=-5, max_value=5)  # days around the evaluation timestamp


@st.composite
def status_cells(draw):
    """A status cell: empty, unparsable text, or 1-4 '<br>' separated 'timestamp: status' entries
    (not necessarily sorted, possibly mixed with unparsable pieces)."""
    kind = draw(st.sampled_from(['empty', 'garbage', 'entries', 'entries', 'entries']))
    if kind == 'empty':
        return ''
    if kind == 'garbage':
        return draw(st.sampled_from(['garbage', '2020-01-01: Active', 'Active', '2020-01-01 00:00:00 Active',
                                     '<br>', 'nan']))
    parts = []
    for _ in range(draw(st.integers(min_value=1, max_value=4))):
        if draw(st.integers(min_value=0, max_value=5)) == 0:
            parts.append(draw(st.sampled_from(['garbage', '', '2020-01-01: Active'])))
        else:
            ts = _BASE_TS + _td(days=draw(_ts_offsets), hours=draw(st.sampled_from([0, 0, 6, 12])))
            parts.append(f'{ts.strftime("%Y-%m-%d %H:%M:%S")}: {draw(st.sampled_from(_STATUS_WORDS))}')
    return '<br>'.join(parts)


# Feature: decumulate-performance, Property 3: For all generated status columns, the vectorized status
# translation returns the same integer code as the row-wise translation
@settings(max_examples=100, deadline=None)
@given(cells=st.lists(status_cells(), min_size=0, max_size=500),
       hours=st.sampled_from([0, 6, 12, 18]), day_shift=st.integers(min_value=-3, max_value=3))
def test_status_codes_match_row_wise(cells, hours, day_shift):
    """**Validates: Requirements 4.1, 4.2, 6.3, 6.6**"""
    flt = KiwisFilter(quiet_mode=True)
    flt.cur_timestamp = _BASE_TS + _td(days=day_shift, hours=hours)
    column = pd.Series(cells, dtype=object)

    expected = column.apply(flt._KiwisFilter__rewrite_column)
    actual = flt.get_status_codes(column)

    assert len(actual) == len(column)
    assert actual.index.equals(column.index)
    assert actual.tolist() == expected.tolist(), f'cells={cells}, timestamp={flt.cur_timestamp}'


# ---------------------------------------------------------------------------------------------
# KIWIS_STATS output (print_statistics)
# ---------------------------------------------------------------------------------------------
def _reference_get_totals_by_quality_code(row: pd.Series, column_quality_code: str, quality_code: str) -> int:
    """Copy of the original KiwisFilter.get_totals_by_quality_code (git HEAD)."""
    cur_quality_code = row[column_quality_code]
    if cur_quality_code == quality_code:
        return row['count']
    return 0


def _reference_print_statistics(flt: KiwisFilter, df: pd.DataFrame, stats_tag: str = 'KIWIS_STATS',
                                force_print: bool = True):
    """Copy of the original (row-wise) KiwisFilter.print_statistics from git HEAD, used as reference."""
    if force_print and flt.cur_timestamp is not None:
        timestamp = flt.cur_timestamp.strftime('%Y-%m-%d %H:%M:%S')
        new_df = df.groupby([flt.COL_PROVIDER_ID, flt.COL_QUALITY_CODE]).size().reset_index(name='count')
        new_df[flt.QUALITY_CODE_VALID] = new_df.apply(_reference_get_totals_by_quality_code, axis=1,
                                                      column_quality_code=flt.COL_QUALITY_CODE,
                                                      quality_code=flt.QUALITY_CODE_VALID)
        new_df[flt.QUALITY_CODE_SUSPICIOUS] = new_df.apply(_reference_get_totals_by_quality_code, axis=1,
                                                           column_quality_code=flt.COL_QUALITY_CODE,
                                                           quality_code=flt.QUALITY_CODE_SUSPICIOUS)
        new_df[flt.QUALITY_CODE_WRONG] = new_df.apply(_reference_get_totals_by_quality_code, axis=1,
                                                      column_quality_code=flt.COL_QUALITY_CODE,
                                                      quality_code=flt.QUALITY_CODE_WRONG)
        new_df.drop(columns=[flt.COL_QUALITY_CODE, 'count'], inplace=True)
        new_df = new_df.groupby(flt.COL_PROVIDER_ID)[[flt.QUALITY_CODE_VALID,
                                                      flt.QUALITY_CODE_SUSPICIOUS,
                                                      flt.QUALITY_CODE_WRONG]].sum()
        new_df.reset_index(inplace=True)
        for index, row in new_df.iterrows():
            provider_id = row[flt.COL_PROVIDER_ID]
            quality_code_valid = row[flt.QUALITY_CODE_VALID]
            quality_code_suspicious = row[flt.QUALITY_CODE_SUSPICIOUS]
            quality_code_wrong = row[flt.QUALITY_CODE_WRONG]
            total = quality_code_valid + quality_code_suspicious + quality_code_wrong
            stats_string = (
                f'#KIWIS_STATS: {{"TIMESTAMP": "{timestamp}", "VAR_CODE": "{flt.var_code}", '
                f'"PROVIDER_ID": {provider_id}, "QUALITY_CODE_VALID": {quality_code_valid}, '
                f'"QUALITY_CODE_SUSPICIOUS": {quality_code_suspicious}, "QUALITY_CODE_WRONG": {quality_code_wrong}, '
                f'"TOTAL_OBSERVATIONS": {total}}}'
            )
            flt.print_msg(stats_string)


def _stats_filter() -> KiwisFilter:
    flt = KiwisFilter(var_code='pr', quiet_mode=False)
    flt.cur_timestamp = _dt(2005, 12, 26, 6, 0, 0)
    return flt


def _stats_df(rows) -> pd.DataFrame:
    """rows: list of (provider, quality code)."""
    flt = KiwisFilter()
    return pd.DataFrame({flt.COL_PROVIDER_ID: [r[0] for r in rows],
                         flt.COL_QUALITY_CODE: [r[1] for r in rows]})


def _stats_lines(capsys, func, df) -> list:
    capsys.readouterr()
    func(df)
    return [ln for ln in capsys.readouterr().out.splitlines() if ln.startswith('#KIWIS_STATS')]


def _assert_stats_match_reference(capsys, df) -> list:
    flt = _stats_filter()
    actual = _stats_lines(capsys, flt.print_statistics, df)
    expected = _stats_lines(capsys, lambda d: _reference_print_statistics(flt, d), df)
    assert actual == expected
    return actual


def test_statistics_provider_with_only_wrong_codes(capsys):
    """**Validates: Requirements 4.3, 1.5**"""
    df = _stats_df([(5, '160'), (5, '160'), (5, '160')])
    lines = _assert_stats_match_reference(capsys, df)
    assert len(lines) == 1
    assert ('"PROVIDER_ID": 5, "QUALITY_CODE_VALID": 0, "QUALITY_CODE_SUSPICIOUS": 0, '
            '"QUALITY_CODE_WRONG": 3, "TOTAL_OBSERVATIONS": 3}') in lines[0]


def test_statistics_provider_with_all_three_codes(capsys):
    """**Validates: Requirements 4.3, 1.5**"""
    df = _stats_df([(1, '40'), (1, '40'), (1, '120'), (1, '160'), (1, '160'), (1, '160')])
    lines = _assert_stats_match_reference(capsys, df)
    assert len(lines) == 1
    assert ('"PROVIDER_ID": 1, "QUALITY_CODE_VALID": 2, "QUALITY_CODE_SUSPICIOUS": 1, '
            '"QUALITY_CODE_WRONG": 3, "TOTAL_OBSERVATIONS": 6}') in lines[0]


def test_statistics_several_providers_keep_provider_order(capsys):
    """**Validates: Requirements 4.3, 1.5**"""
    df = _stats_df([(30, '40'), (2, '160'), (30, '120'), (11, '40'), (2, '40'), (11, '40'), (30, '40')])
    lines = _assert_stats_match_reference(capsys, df)
    assert len(lines) == 3
    provider_ids = [int(ln.split('"PROVIDER_ID": ')[1].split(',')[0]) for ln in lines]
    assert provider_ids == [2, 11, 30]


def test_statistics_zero_rows_prints_nothing(capsys):
    """**Validates: Requirements 4.4**"""
    flt = _stats_filter()
    df = _stats_df([(1, '40')]).iloc[0:0]
    assert _stats_lines(capsys, flt.print_statistics, df) == []


def test_statistics_not_printed_when_force_print_is_false(capsys):
    """**Validates: Requirements 1.5**"""
    flt = _stats_filter()
    df = _stats_df([(1, '40')])
    capsys.readouterr()
    flt.print_statistics(df, force_print=False)
    assert capsys.readouterr().out == ''


def _run_decumulate(tmp_path, quiet: bool) -> int:
    cur_folder = os.path.dirname(os.path.realpath(__file__))
    configuration_base_folder = Path(cur_folder) / '../src/lisfloodutilities/gridding/configuration'
    input_folder = Path(cur_folder) / 'data/decumulate/meteo_in'
    argv = ['--conf', '1arcmin', '--pathconf', f'{configuration_base_folder}',
            '--var24h', 'pr', '--var6h', 'pr6', '--out', f'{tmp_path}',
            '--pr24h', f'{input_folder}/pr/', '-s', '20051226000000', '-e', '20051226060001',
            '--pr6h', f'{input_folder}/pr6/']
    if quiet:
        argv.append('--quiet')
    return decumulate_main(argv)


def test_quiet_prints_no_kiwis_or_app_stats(capsys, tmp_path):
    """**Validates: Requirements 1.6**"""
    assert _run_decumulate(tmp_path, quiet=True) == 0
    out = capsys.readouterr().out
    assert '#KIWIS_STATS' not in out
    assert '#APP_STATS' not in out


def test_not_quiet_prints_kiwis_and_app_stats(capsys, tmp_path):
    """**Validates: Requirements 1.5**"""
    assert _run_decumulate(tmp_path, quiet=False) == 0
    out = capsys.readouterr().out
    assert '#KIWIS_STATS' in out
    assert '#APP_STATS' in out
