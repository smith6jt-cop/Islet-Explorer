"""Contract tests for geometry QC (redsea_cells.geometry_qc) -- added with the 2026-11-06 ruling.

Owner rulings under test: a nucleus raster equal to its cell raster is no distinct nucleus -- excluded like a
missing nucleus and out of the spillover map (`nucleus_fills_cell`, SPILLOVER_KEEPS_DEGENERATE_NUCLEUS=False);
the 20 um^2 floor excludes from analysis but never from the spillover map; every computed flag must reach
qc_flags and the per-image summary, and every flag is classified excluding (QC_EXCLUDES) or measured
(QC_MEASURED), so no geometry-QC class can pass invisibly again.
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pytest

TYPING = Path(__file__).resolve().parents[1] / 'uniform' / 'typing'
sys.path.insert(0, str(TYPING))
import codex_typing as CT  # noqa: E402
import redsea_cells as RS  # noqa: E402

PX = CT.PIXEL_UM ** 2


def px(area_um2):
    return float(round(area_um2 / PX))


def run_qc(rows):
    """rows: dicts with oid, and optional has_nucleus, x, y, area, solidity, size_px, nuc_px."""
    oids = np.array([r['oid'] for r in rows])
    has_nucleus = np.array([r.get('has_nucleus', True) for r in rows])
    cells = pd.DataFrame({'Object ID': oids,
                          'Centroid X µm': [r.get('x', 100.0 * (i + 1)) for i, r in enumerate(rows)],
                          'Centroid Y µm': [r.get('y', 100.0 * (i + 1)) for i, r in enumerate(rows)],
                          'Cell: Area µm^2': [r.get('area', 50.0) for r in rows],
                          'Cell: Solidity': [r.get('solidity', 0.9) for r in rows]})
    def size_of(r):
        return r['size_px'] if 'size_px' in r else px(r.get('area', 50.0))
    sizes = np.array([size_of(r) for r in rows], float)
    nuc = np.array([r['nuc_px'] if 'nuc_px' in r else round(0.4 * size_of(r)) for r in rows], float)
    frame, summary = RS.geometry_qc(oids, has_nucleus, cells, sizes, nuc)
    return frame.set_index('object_id'), summary


def normals(n=5, start=0):
    return [{'oid': f'normal{start + i}'} for i in range(n)]


def test_nucleus_fills_cell_excluded_with_flag():
    frame, summary = run_qc([{'oid': 'deg', 'area': 30.0, 'size_px': px(30), 'nuc_px': px(30)}] + normals())
    row = frame.loc['deg']
    assert not row.qc_analysis_eligible and not row.qc_estimation_eligible
    assert not row.qc_spillover_context_eligible          # full equivalence: out of the cell map too
    assert row.qc_reasons == 'nucleus_fills_cell' and row.qc_flags == 'nucleus_fills_cell'
    assert summary['reasons']['nucleus_fills_cell'] == 1
    assert 'nucleus_fills_cell' in summary['excluding']


def test_area_floor_excludes_analysis_only():
    frame, _ = run_qc([{'oid': 'small', 'area': 15.0, 'size_px': px(15), 'nuc_px': px(8)}] + normals())
    row = frame.loc['small']
    assert not row.qc_analysis_eligible
    assert row.qc_reasons == 'cell_area_below_min'
    assert row.qc_spillover_context_eligible              # an ordinary-nucleus small cell stays in the map


def test_missing_nucleus_unchanged():
    frame, _ = run_qc([{'oid': 'nonuc', 'has_nucleus': False, 'nuc_px': 0.0}] + normals())
    row = frame.loc['nonuc']
    assert not row.qc_analysis_eligible and not row.qc_spillover_context_eligible
    assert row.qc_reasons == 'missing_nucleus_geometry'


def test_ordinary_cell_passes():
    frame, _ = run_qc(normals())
    assert frame.qc_analysis_eligible.all() and frame.qc_estimation_eligible.all()
    assert frame.qc_spillover_context_eligible.all()
    assert (frame.qc_reasons == '').all() and (frame.qc_flags == '').all()


@pytest.mark.parametrize('row', [
    {'oid': 'c', 'nuc_px': 0.0},                                           # nucleus raster empty
    {'oid': 'c', 'area': 30.0, 'size_px': px(30), 'nuc_px': px(30)},       # nucleus fills cell
    {'oid': 'c', 'area': float('nan'), 'size_px': 350.0, 'nuc_px': 140.0},  # invalid area
    {'oid': 'c', 'x': float('nan')},                                       # invalid centroid
    {'oid': 'c', 'size_px': 0.0, 'nuc_px': 0.0},                           # raster empty
    {'oid': 'c', 'area': 10.0, 'size_px': px(10), 'nuc_px': px(10)},       # floor + fills
    {'oid': 'c', 'solidity': 0.2},                                         # low solidity (measured only)
])
def test_estimation_within_analysis(row):
    frame, _ = run_qc([row] + normals())
    assert not (frame.qc_estimation_eligible & ~frame.qc_analysis_eligible).any()


def test_every_flag_reaches_qc_flags_and_summary():
    rows = [
        {'oid': 'f_missing_nucleus_geometry', 'has_nucleus': False, 'nuc_px': 0.0},
        {'oid': 'f_invalid_centroid', 'x': float('nan')},
        {'oid': 'f_invalid_cell_area', 'area': float('nan'), 'size_px': 350.0, 'nuc_px': 140.0},
        {'oid': 'f_cell_area_below_min', 'area': 10.0, 'size_px': px(10)},
        {'oid': 'f_cell_area_above_max', 'area': 500.0, 'size_px': px(500)},
        {'oid': 'f_invalid_solidity', 'solidity': 1.5},
        {'oid': 'f_low_solidity', 'solidity': 0.5},
        {'oid': 'f_raster_empty', 'size_px': 0.0, 'nuc_px': 0.0},
        {'oid': 'f_raster_area_mismatch', 'area': 50.0, 'size_px': 30.0, 'nuc_px': 10.0},
        {'oid': 'f_nucleus_raster_empty', 'nuc_px': 0.0},
        {'oid': 'f_nucleus_fills_cell', 'area': 30.0, 'size_px': px(30), 'nuc_px': px(30)},
        {'oid': 'f_duplicate_detection', 'x': 7.0, 'y': 7.0, 'area': 50.0, 'size_px': px(50)},
        {'oid': 'f_duplicate_winner', 'x': 7.4, 'y': 7.0, 'area': 51.0, 'size_px': px(51)},
    ] + normals()
    frame, summary = run_qc(rows)
    for name in ('missing_nucleus_geometry', 'invalid_centroid', 'invalid_cell_area', 'cell_area_below_min',
                 'cell_area_above_max', 'invalid_solidity', 'low_solidity', 'raster_empty',
                 'raster_area_mismatch', 'nucleus_raster_empty', 'nucleus_fills_cell', 'duplicate_detection'):
        assert name in frame.loc[f'f_{name}'].qc_flags.split(';'), name
        assert summary['reasons'][name] >= 1, name
    assert set(summary['reasons']) == set(CT.QC_EXCLUDES) | set(CT.QC_MEASURED)


def test_qc_excludes_and_measured_classify_every_flag():
    _, summary = run_qc(normals())
    assert set(CT.QC_EXCLUDES) <= set(summary['reasons'])
    assert set(CT.QC_MEASURED) <= set(summary['reasons'])
    assert set(CT.QC_EXCLUDES) & set(CT.QC_MEASURED) == set()
    assert set(summary['reasons']) == set(CT.QC_EXCLUDES) | set(CT.QC_MEASURED)
    assert summary['excluding'] == list(CT.QC_EXCLUDES)


@pytest.mark.parametrize('keep', [False, True])
def test_spillover_constant_both_ways(keep, monkeypatch):
    monkeypatch.setattr(RS, 'SPILLOVER_KEEPS_DEGENERATE_NUCLEUS', keep)
    frame, _ = run_qc([{'oid': 'deg', 'area': 30.0, 'size_px': px(30), 'nuc_px': px(30)},
                       {'oid': 'small', 'area': 15.0, 'size_px': px(15), 'nuc_px': px(8)}] + normals())
    assert not frame.loc['deg'].qc_analysis_eligible                 # excluded from analysis either way
    assert frame.loc['deg'].qc_spillover_context_eligible == keep    # map membership follows the constant
    assert frame.loc['small'].qc_spillover_context_eligible          # the floor never gates the map


def test_duplicate_survivor_ordinary_pair_unchanged():
    frame, _ = run_qc([{'oid': 'dup_a', 'x': 7.0, 'y': 7.0, 'area': 50.0, 'size_px': px(50)},
                       {'oid': 'dup_b', 'x': 7.4, 'y': 7.0, 'area': 51.0, 'size_px': px(51)}] + normals())
    assert 'duplicate_detection' in frame.loc['dup_a'].qc_flags      # fewer raster pixels loses
    assert frame.loc['dup_b'].qc_analysis_eligible


def test_duplicate_survivor_prefers_distinct_nucleus():
    frame, _ = run_qc([{'oid': 'dup_ok', 'x': 7.0, 'y': 7.0, 'area': 50.0, 'size_px': px(50), 'nuc_px': px(20)},
                       {'oid': 'dup_deg', 'x': 7.4, 'y': 7.0, 'area': 51.0, 'size_px': px(51), 'nuc_px': px(51)}]
                      + normals())
    assert frame.loc['dup_ok'].qc_analysis_eligible                  # survives despite fewer raster pixels
    assert 'duplicate_detection' in frame.loc['dup_deg'].qc_flags


def test_acceptance_qc_census_assertions(tmp_path):
    """qc_census recounts the parquet against the per-image record and classifies every flag; each tamper
    direction must raise its assertion above zero (the no-invisible-class guard)."""
    import json
    import acceptance_checks as AC
    frame, summary = run_qc([{'oid': 'deg', 'area': 30.0, 'size_px': px(30), 'nuc_px': px(30)},
                             {'oid': 'small', 'area': 15.0, 'size_px': px(15), 'nuc_px': px(8)},
                             {'oid': 'nonuc', 'has_nucleus': False, 'nuc_px': 0.0}] + normals())
    dest = tmp_path / 'typing' / 'redsea'
    dest.mkdir(parents=True)
    frame.reset_index().to_parquet(dest / 'X.parquet', index=False)
    dest.joinpath('X.json').write_text(json.dumps({'geometry_qc': summary}))
    row, asserts = AC.qc_census(tmp_path, 'X')
    assert all(v == 0 for v in asserts.values()), asserts
    assert row['analysis_eligible'] == int(frame.qc_analysis_eligible.sum())
    assert row['nucleus_fills_cell'] == 1 and row['cell_area_below_min'] == 1
    assert 0 < row['nucleus_fills_cell_proportion'] < 1

    bad = dict(summary)
    bad['reasons'] = {**summary['reasons'], 'an_unclassified_flag': 3, 'nucleus_fills_cell': 7}
    dest.joinpath('X.json').write_text(json.dumps({'geometry_qc': bad}))
    _, asserts = AC.qc_census(tmp_path, 'X')
    assert asserts['qc_flag_not_classified'] == 1        # a flag outside QC_EXCLUDES and QC_MEASURED
    assert asserts['qc_summary_recount_mismatch'] >= 2   # the invented flag and the altered count both recount wrong

    gone = dict(summary)
    gone['reasons'] = {k: v for k, v in summary['reasons'].items() if k != 'nucleus_fills_cell'}
    dest.joinpath('X.json').write_text(json.dumps({'geometry_qc': gone}))
    _, asserts = AC.qc_census(tmp_path, 'X')
    assert asserts['qc_exclude_name_never_a_flag'] == 1  # a classified name the record no longer counts

    dest.joinpath('X.json').write_text(json.dumps({'geometry_qc': summary}))
    tampered = frame.reset_index()
    tampered.loc[tampered.object_id == 'deg', 'qc_analysis_eligible'] = True
    tampered.to_parquet(dest / 'X.parquet', index=False)
    _, asserts = AC.qc_census(tmp_path, 'X')
    assert asserts['qc_analysis_vs_reasons_mismatch'] == 1


def test_summary_counts_match_frame():
    frame, summary = run_qc([{'oid': 'deg', 'area': 30.0, 'size_px': px(30), 'nuc_px': px(30)},
                             {'oid': 'small', 'area': 15.0, 'size_px': px(15), 'nuc_px': px(8)},
                             {'oid': 'nonuc', 'has_nucleus': False, 'nuc_px': 0.0}] + normals())
    assert summary['n'] == len(frame)
    assert summary['analysis_eligible'] == int(frame.qc_analysis_eligible.sum())
    assert summary['estimation_eligible'] == int(frame.qc_estimation_eligible.sum())
    assert summary['spillover_context_eligible'] == int(frame.qc_spillover_context_eligible.sum())
    for name, count in summary['reasons'].items():
        assert count == int(frame.qc_flags.str.split(';').map(lambda t: name in t).sum()), name
