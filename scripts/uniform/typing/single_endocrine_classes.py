#!/usr/bin/env python3
"""Give every analysed EndocrineSingle cell an endocrine class (owner, 2026-11-24).

"There should not be another cell type since these singles were detected with a classifier, they need a class from
one of the three endocrine hormones or the CHGA+ hormone-negative." The owner chose, for the two kinds of Single cell
the reviewed typing left without one of those four classes:

* a Single cell typed as a non-endocrine class (all four of its REDSEA-corrected INS/GCG/SST/CHGA means below the
  image's level): its class comes from the original endocrine pixel classifier that detected the Single. On the
  classifier's own grid, smoothed planes and fitted per-image thresholds (islet_classifier_fit.py), the cell's pixels
  above each channel's threshold are counted inside its outline. The hormone with the most such pixels names it
  (Beta INS, Alpha GCG, Delta SST); with no hormone pixel but CHGA pixels it is CHGA+ hormone-negative. Ties between
  hormones go to the higher mean of plane / threshold over the cell. A cell with no pixel above any threshold is
  named by the highest mean plane / threshold among the three hormones and CHGA (recorded as rule
  `classifier_mean_ratio`); the count of such cells is reported.
* an Excluded Single cell (strongest hormone under twice the next): the strongest hormone of the typing's own
  measurement (`fold__` relative to the image level), without the 2x rule.

Only cells whose start_class is EndocrineSingle are changed; Islet and EndocrineCluster cells keep their identities.
Writes, for each image, an identity table with those labels replaced (same columns), and an audit table of every
changed cell with its pixel counts, ratios and rule.
"""
import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from skimage.draw import polygon

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import islet_classifier_fit as fit  # noqa: E402

ENDOCRINE = {'Beta cell', 'Alpha cell', 'Delta cell', 'CHGA+ hormone-negative'}
HORMONE_LABEL = {'INS': 'Beta cell', 'GCG': 'Alpha cell', 'SST': 'Delta cell', 'CHGA': 'CHGA+ hormone-negative'}
HORMONES = ('INS', 'GCG', 'SST')
SINGLE = 'EndocrineSingle'
FULL_RES_PER_CLASSIFIER_PX = 2          # cell outlines are on the 0.3774 um grid, the classifier on 0.7548 um


def sha(path: Path) -> str:
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(4 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def cell_mask(geometry: dict, grid_shape) -> tuple:
    """Classifier pixels whose centers lie inside the cell outline (holes removed)."""
    parts = geometry['coordinates'] if geometry['type'] == 'MultiPolygon' else [geometry['coordinates']]
    scale = FULL_RES_PER_CLASSIFIER_PX
    verts = np.concatenate([np.asarray(p[0], float) / scale - .5 for p in parts])
    x0, y0 = np.maximum(np.floor(verts.min(axis=0)).astype(int), 0)
    x1, y1 = np.minimum(np.ceil(verts.max(axis=0)).astype(int) + 1, np.asarray(grid_shape[::-1]))
    if x1 <= x0 or y1 <= y0:
        raise ValueError('cell lies outside the classifier plane')
    mask = np.zeros((y1 - y0, x1 - x0), bool)
    for part in parts:
        local = np.zeros_like(mask)
        for i, ring in enumerate(part):
            r = np.asarray(ring, float) / scale - .5 - (x0, y0)
            rr, cc = polygon(r[:, 1], r[:, 0], shape=mask.shape)
            local[rr, cc] = i == 0
        mask |= local
    if not mask.any():                    # a cell smaller than one classifier pixel: its centroid's pixel
        cx, cy = verts.mean(axis=0)
        mask[min(max(int(round(cy)) - y0, 0), mask.shape[0] - 1), min(max(int(round(cx)) - x0, 0), mask.shape[1] - 1)] = True
    return (slice(y0, y1), slice(x0, x1)), mask


def classifier_class(counts: dict, ratios: dict) -> tuple:
    hormone_px = {m: counts[m] for m in HORMONES if counts.get(m) is not None}
    if hormone_px and max(hormone_px.values()) > 0:
        best = max(hormone_px.values())
        tied = [m for m, v in hormone_px.items() if v == best]
        m = max(tied, key=lambda k: ratios[k])
        return HORMONE_LABEL[m], 'classifier_hormone_pixels'
    if counts.get('CHGA') and counts['CHGA'] > 0:
        return HORMONE_LABEL['CHGA'], 'classifier_chga_pixels'
    m = max((k for k in ratios if ratios[k] is not None), key=lambda k: ratios[k])
    return HORMONE_LABEL[m], 'classifier_mean_ratio'


def one(tag: str, identity: Path, cells_run: Path, classifier_run: Path, out: Path) -> tuple:
    ident = pd.read_parquet(identity / f'{tag}.parquet')
    single = ident['start_class'].eq(SINGLE)
    other = single & ~ident['label'].isin(ENDOCRINE | {'Excluded'})
    excluded = single & ident['label'].eq('Excluded')
    rows = []
    if excluded.any():
        folds = ident.loc[excluded, ['fold__' + m for m in HORMONES]].to_numpy(float)
        pick = np.nanargmax(folds, axis=1)
        for oid, old, k, f in zip(ident.loc[excluded, 'object_id'], ident.loc[excluded, 'label'], pick, folds):
            rows.append({'object_id': oid, 'old_label': old, 'label': HORMONE_LABEL[HORMONES[k]],
                         'rule': 'strongest_hormone_without_2x', **{'fold__' + m: v for m, v in zip(HORMONES, f)}})
    inputs = {}
    if other.any():
        params_path = classifier_run / 'fit' / f'{tag}.json'
        plane_path = classifier_run / 'planes' / f'{tag}.planes.tif'
        geo_path = cells_run / 'cell_geojson' / f'{tag}.geojson'
        inputs = {str(p): sha(p) for p in (params_path, plane_path, geo_path)}
        params = json.loads(params_path.read_text())
        if params['resolution_um'] != fit.CLASSIFIER_UM:
            raise ValueError(f'{tag}: unexpected classifier grid {params["resolution_um"]}')
        planes = fit.read_planes(plane_path)
        smoothed = {m: fit.smooth(a, params['sigma_um'] / params['resolution_um']) for m, a in planes.items()}
        del planes
        thr = params['thresholds']
        raw = json.loads(geo_path.read_text())
        feats = raw['features'] if isinstance(raw, dict) else raw
        want = set(ident.loc[other, 'object_id'])
        geoms = {f['id']: f['geometry'] for f in feats if f.get('id') in want}
        missing = want - set(geoms)
        if missing:
            raise ValueError(f'{tag}: {len(missing)} Single cells have no outline in {geo_path}')
        shape = next(iter(smoothed.values())).shape
        for oid, old in zip(ident.loc[other, 'object_id'], ident.loc[other, 'label']):
            sl, m = cell_mask(geoms[oid], shape)
            counts, ratios = {}, {}
            for ch in ('INS', 'GCG', 'SST', 'CHGA'):
                if thr.get(ch) is None:            # T1D_6563 has no INS threshold: that channel cannot name a cell
                    counts[ch] = ratios[ch] = None
                    continue
                r = smoothed[ch][sl][m] / np.float32(thr[ch])
                counts[ch] = int((r > 1).sum())
                ratios[ch] = float(r.mean())
            label, rule = classifier_class(counts, ratios)
            rows.append({'object_id': oid, 'old_label': old, 'label': label, 'rule': rule,
                         'n_classifier_px': int(m.sum()),
                         **{'px_above__' + k: v for k, v in counts.items()},
                         **{'mean_ratio__' + k: v for k, v in ratios.items()}})
    audit = pd.DataFrame(rows)
    audit.insert(0, 'image', tag)
    new = ident.copy()
    if len(audit):
        lab = audit.set_index('object_id')['label']
        rule = audit.set_index('object_id')['rule']
        k = new['object_id'].isin(lab.index)
        new.loc[k, 'label'] = new.loc[k, 'object_id'].map(lab)
        new.loc[k, 'named_by'] = new.loc[k, 'object_id'].map(rule)
        new.loc[k, 'excluded_reason'] = ''
        new.loc[k, 'compartment'] = 'Endocrine'
        new.loc[k, 'lineage'] = 'Endocrine:' + new.loc[k, 'label'].astype(str)
    lineage_ref = ident.loc[ident['label'].isin(ENDOCRINE), ['label', 'compartment', 'lineage']].drop_duplicates('label')
    for lbl, comp, lin in lineage_ref.itertuples(index=False):   # copy the typing's own lineage strings
        k = new['object_id'].isin(audit.get('object_id', [])) & new['label'].eq(lbl)
        new.loc[k, 'compartment'], new.loc[k, 'lineage'] = comp, lin
    new.to_parquet(out / 'identity' / f'{tag}.parquet', index=False)
    return audit, inputs


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--identity-dir', type=Path, required=True, help='reviewed identity tables (one parquet per image)')
    ap.add_argument('--cells-run', type=Path, required=True, help='run whose cell_geojson holds the cell outlines')
    ap.add_argument('--classifier-run', type=Path, required=True, help='run holding fit/<image>.json and planes/')
    ap.add_argument('--out', type=Path, required=True)
    a = ap.parse_args()
    if a.out.exists():
        raise SystemExit(f'{a.out} exists; choose a new output directory')
    (a.out / 'identity').mkdir(parents=True)
    audits, inputs = [], {}
    for p in sorted(a.identity_dir.glob('*.parquet')):
        audit, used = one(p.stem, a.identity_dir, a.cells_run, a.classifier_run, a.out)
        audits.append(audit)
        inputs.update(used)
        print(p.stem, len(audit), audit['rule'].value_counts().to_dict() if len(audit) else {}, flush=True)
    audit = pd.concat(audits, ignore_index=True)
    audit.to_csv(a.out / 'single_class_changes.csv', index=False)
    summary = {'changed_cells': int(len(audit)),
               'by_rule': audit['rule'].value_counts().to_dict(),
               'by_new_label': audit['label'].value_counts().to_dict(),
               'by_old_label': audit['old_label'].value_counts().to_dict(),
               'identity_source': str(a.identity_dir.resolve()),
               'identity_sha256': {p.name: sha(p) for p in sorted(a.identity_dir.glob('*.parquet'))},
               'classifier_inputs_sha256': inputs,
               'owner_direction': '2026-11-24: Singles need one of the three hormone classes or CHGA+ '
                                  'hormone-negative; non-endocrine Singles from the original classifier pixels, '
                                  'Excluded Singles by strongest hormone'}
    (a.out / 'summary.json').write_text(json.dumps(summary, indent=1))
    print(json.dumps({k: summary[k] for k in ('changed_cells', 'by_rule', 'by_new_label')}, indent=1))
    return 0


if __name__ == '__main__':
    sys.exit(main())
