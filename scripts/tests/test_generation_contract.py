"""Contract tests for the full-recalibration generation record (structure_update.py, 2026-11-06).

A full-generation contract lets the unbound stage map run on a run that carries a selected structure
generation (the 2026-11-06 geometry-QC ruling changes REDSEA itself, so no structure-update binding can
exist). The contract pins the method it was opened under; any drift -- edited QC classification, changed
protected code, a structure generation appearing afterward -- must refuse, never pass silently.
"""
from pathlib import Path
import json
import sys

import pandas as pd
import pytest

TYPING = Path(__file__).resolve().parents[1] / 'uniform' / 'typing'
sys.path.insert(0, str(TYPING))
import structure_update as SU  # noqa: E402


def fresh_run(tmp_path, name='run'):
    run = tmp_path / name
    (run / 'typing').mkdir(parents=True)
    return run


def test_round_trip(tmp_path):
    run = fresh_run(tmp_path)
    record = SU.write_generation_contract(run, 'test ruling')
    assert record['scope'] == 'full_recalibration' and record['reason'] == 'test ruling'
    assert 'nucleus_fills_cell' in record['qc_excludes'] and 'cell_area_below_min' in record['qc_excludes']
    assert record['spillover_keeps_degenerate_nucleus'] is False
    assert set(record['protected_code']) == {'redsea_cells.py', 'codex_typing.py'}
    validated = SU.generation_contract(run)
    assert validated == record


def test_second_write_refused(tmp_path):
    run = fresh_run(tmp_path)
    SU.write_generation_contract(run, 'test')
    with pytest.raises(ValueError, match='no existing contract'):
        SU.write_generation_contract(run, 'again')


def test_refused_with_structure_update_binding(tmp_path):
    run = fresh_run(tmp_path)
    (run / SU.BINDING).write_text('{}')
    with pytest.raises(ValueError, match='no existing contract or binding'):
        SU.write_generation_contract(run, 'test')
    # and a contract placed beside a binding refuses to validate
    run2 = fresh_run(tmp_path, 'run2')
    SU.write_generation_contract(run2, 'test')
    (run2 / SU.BINDING).write_text('{}')
    with pytest.raises(ValueError, match='both'):
        SU.generation_contract(run2)


def test_refused_with_existing_identities(tmp_path):
    run = fresh_run(tmp_path)
    (run / 'typing' / 'identity').mkdir()
    (run / 'typing' / 'identity' / 'X.parquet').write_bytes(b'x')
    with pytest.raises(ValueError, match='existing identities'):
        SU.write_generation_contract(run, 'test')


def test_structure_generation_drift_refused(tmp_path):
    run = fresh_run(tmp_path)
    SU.write_generation_contract(run, 'test')
    (run / 'structure_generation.json').write_text('{}')
    with pytest.raises(ValueError, match='structure_generation_sha256'):
        SU.generation_contract(run)


def test_tampered_method_refused(tmp_path):
    run = fresh_run(tmp_path)
    SU.write_generation_contract(run, 'test')
    path = run / SU.CONTRACT
    record = json.loads(path.read_text())
    record['qc_excludes'] = ['missing_nucleus_geometry']
    path.write_text(json.dumps(record))
    with pytest.raises(ValueError, match='qc_excludes'):
        SU.generation_contract(run)


def test_contract_of_another_run_refused(tmp_path):
    run = fresh_run(tmp_path)
    SU.write_generation_contract(run, 'test')
    moved = tmp_path / 'moved'
    run.rename(moved)
    with pytest.raises(ValueError, match='another run'):
        SU.generation_contract(moved)


def test_baseline_identity_relaxed_only_under_contract(tmp_path):
    ids = pd.Series(['a'])
    # a selected structure generation without binding or contract still refuses
    bare = fresh_run(tmp_path, 'bare')
    (bare / 'structure_generation.json').write_text('{}')
    with pytest.raises(ValueError, match='structure-update baseline'):
        SU.baseline_identity(bare, 'X', ids)
    # the same run with a contract written over the generation proceeds unbound
    ok = fresh_run(tmp_path, 'ok')
    (ok / 'structure_generation.json').write_text('{}')
    SU.write_generation_contract(ok, 'test')
    assert SU.baseline_identity(ok, 'X', ids) is None
    # no generation, no binding: unbound as before
    plain = fresh_run(tmp_path, 'plain')
    assert SU.baseline_identity(plain, 'X', ids) is None
