"""Read H1 subtype measurements using the two Gal3 macrophage phenotypes."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'uniform' / 'typing'))
from codex_typing import LEGACY_MACROPHAGE_LABELS, macrophage_labels


def current_subtypes(mapping):
    """Map old and current raw labels onto the same two mutually exclusive Gal3 types."""
    profiles = mapping[mapping.subtype_family.eq('macrophage_profile')]
    result = mapping[~mapping.subtype_family.eq('macrophage_profile')].copy()
    ids = {}
    raw_labels = {label: [] for label in macrophage_labels()}
    canonical_ids = {}
    for entry in profiles.itertuples():
        raw = json.loads(entry.raw_labels)
        canonical = {LEGACY_MACROPHAGE_LABELS.get(label, label) for label in raw}
        if len(canonical) != 1 or not canonical.issubset(raw_labels):
            raise ValueError(f'Unknown or mixed macrophage phenotype in {entry.subtype_id}: {raw}')
        label = canonical.pop()
        raw_labels[label].extend(raw)
        ids[entry.subtype_id] = label

    records = []
    for i, (label, raw) in enumerate(raw_labels.items()):
        if not raw or len(raw) != len(set(raw)):
            raise ValueError(f'Missing or duplicated measurement labels for {label}: {raw}')
        positive = label == 'Macrophage_LGALS3+'
        key = 'mac_lgals3pos' if positive else 'mac_lgals3neg'
        canonical_ids[label] = key
        records.append(dict(subtype_id=key, subtype_label='Macrophage Gal3⁺' if positive else 'Macrophage Gal3⁻',
                            subtype_family='macrophage_profile', raw_labels=json.dumps(raw),
                            plot_order=profiles.plot_order.min() + i, mutually_exclusive_leaf=True))
    result.loc[result.subtype_family.eq('macrophage_aggregate'), 'subtype_label'] = 'Macrophage (all profiles)'
    result = pd.concat([result, pd.DataFrame(records)], ignore_index=True).sort_values('plot_order')
    return result, {old: canonical_ids[label] for old, label in ids.items()}


def pool_subtype_objects(data, source_mapping):
    """Sum accepted cells in each region, then recompute localization and densities per islet."""
    mapping, ids = current_subtypes(source_mapping)
    counts = ['n_immune_core', 'n_immune_peri', 'n_immune_field20_100']
    mac = data.loc[data.subtype_family.eq('macrophage_profile')].copy()
    if mac.duplicated(['islet_id', 'subtype_id']).any() or set(mac.subtype_id) != set(ids):
        raise ValueError('Macrophage object measurements and the subtype mapping disagree')
    sizes = mac.groupby('islet_id').size()
    if not sizes.eq(len(ids)).all():
        raise ValueError('An islet is missing one or more macrophage profile counts')
    mac['subtype_id'] = mac.subtype_id.map(ids)
    keys = ['islet_id', 'subtype_id']
    summed = mac.groupby(keys, sort=False)[counts].sum()
    pooled = mac.drop_duplicates(keys).set_index(keys).copy()
    pooled[counts] = summed
    pooled = pooled.reset_index()
    pooled['n_immune_nearby'] = pooled.n_immune_core + pooled.n_immune_peri
    pooled['subtype_present_nearby'] = pooled.n_immune_nearby.gt(0)
    pooled['immune_localization_fraction'] = pooled.n_immune_core / pooled.n_immune_nearby.where(pooled.subtype_present_nearby)
    for region in ('core', 'peri', 'field20_100'):
        pooled[f'immune_density_{region}_mm2'] = pooled[f'n_immune_{region}'] * 1e6 / pooled[f'{region}_area_um2']
    pooled['log_field'] = np.log1p(pooled.immune_density_field20_100_mm2)
    pooled['log_nearby'] = np.log1p(pooled.n_immune_nearby)
    reference = data[data.subtype_id.eq('macrophage_all')].set_index('islet_id')[counts]
    np.testing.assert_array_equal(pooled.groupby('islet_id')[counts].sum().loc[reference.index], reference)
    result = pd.concat([data[~data.subtype_family.eq('macrophage_profile')], pooled], ignore_index=True)
    result['subtype_label'] = result.subtype_id.map(mapping.set_index('subtype_id').subtype_label)
    if result.subtype_label.isna().any():
        raise ValueError('Missing subtype labels after pooling macrophage counts')
    return result, mapping
