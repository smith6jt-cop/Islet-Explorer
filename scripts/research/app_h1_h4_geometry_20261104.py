#!/usr/bin/env python3
"""Measure current production ColIV coverage and capillary crossing compartments."""
import argparse
import concurrent.futures
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import shapely
from affine import Affine
from rasterio.features import rasterize
from shapely.geometry import shape


ROOT = Path(__file__).resolve().parents[2]
APP = ROOT / 'data/development/uniform-20donor-20261102-component-app-v2'
OUT = ROOT / 'output/app_hypotheses_20261104/h1_h4/geometry'
PIXEL = 0.3774


def immune_labels(phenotype):
    labels=json.loads((APP/'uniform_release.json').read_text())['label_groups']['immune']
    return phenotype.isin(labels)


def mask(shapes, bounds):
    x0, y0, x1, y1 = bounds
    if not len(shapes):
        return np.zeros((y1-y0, x1-x0), dtype=np.uint8)
    return rasterize(shapes, out_shape=(y1-y0, x1-x0), transform=Affine.translation(x0,y0), dtype='uint8')


def local_coverage(core, tissue_mask, coliv_mask, capillary_mask):
    margin = 5/PIXEL + 2
    left, top, right, bottom = core.bounds
    x0, y0 = max(0, int(np.floor(left-margin))), max(0,int(np.floor(top-margin)))
    x1, y1 = min(tissue_mask.shape[1],int(np.ceil(right+margin))), min(tissue_mask.shape[0],int(np.ceil(bottom+margin)))
    roi = np.s_[y0:y1,x0:x1]
    usable = tissue_mask[roi].astype(bool) & ~capillary_mask[roi].astype(bool)
    local_coliv = coliv_mask[roi].astype(bool)
    record = {}
    for width in (2,5):
        band = mask([core.boundary.buffer(width/PIXEL)], (x0,y0,x1,y1)).astype(bool) & usable
        denominator = int(band.sum())
        numerator = int((band & local_coliv).sum())
        record.update({f'nonvascular_band_area_{width}um_um2':denominator*PIXEL**2,
                       f'coliv_area_{width}um_um2':numerator*PIXEL**2,
                       f'coliv_coverage_{width}um':numerator/denominator if denominator else np.nan})
    return record


def crossing_geometry(core, vessels, tree):
    # Same crossing rule as h3_boundary_compartments_20261025.crossing_geometry.
    crossings = []
    for index in tree.query(core, predicate='intersects'):
        vessel = vessels[index]
        if vessel.intersection(core).area > 1e-9 and vessel.difference(core).area > 1e-9:
            crossing = vessel.intersection(core.boundary)
            if not crossing.is_empty:
                crossings.append(crossing)
    return shapely.union_all(crossings), len(crossings)


def compartments(core, crossing, xy, width):
    band = core.intersection(core.boundary.buffer(width))
    near = core.intersection(crossing.buffer(width)).intersection(band)
    reference = band.difference(near)
    if min(near.area, reference.area) <= 1e-9:
        return None
    in_near = shapely.covers(near, xy)
    in_ref = shapely.covers(reference, xy) & ~in_near
    return near.area, reference.area, in_near, in_ref


def process(case):
    filename = APP / 'gson' / f'{case:04d}.geojson.gz'
    raw = json.loads(gzip.decompress(filename.read_bytes()))['features']
    shapes = {'Collagen IV':[], 'Capillary':[], 'Tissue':[]}
    cores = {}
    for feat in raw:
        props = feat['properties']; cls = props['classification']['name']
        if cls in shapes:
            shapes[cls].append(feat['geometry'])
        elif cls=='Islet':
            cores[props['name']] = shapely.make_valid(shape(feat['geometry']))
    tissue = shapely.union_all([shapely.make_valid(shape(g)) for g in shapes['Tissue']]); bounds = (0,0,int(np.ceil(tissue.bounds[2]))+2,int(np.ceil(tissue.bounds[3]))+2)
    tissue_mask = mask([tissue],bounds)
    capillary_mask = mask(shapes['Capillary'],bounds)
    coliv_mask = mask(shapes['Collagen IV'],bounds)
    features = np.asarray([shapely.make_valid(shape(g)) for g in shapes['Capillary']], dtype=object)
    vessels = []
    for g in shapely.transform(features, lambda p:p*PIXEL):
        if g.geom_type=='Polygon': vessels.append(g)
        else: vessels.extend([p for p in shapely.get_parts(g) if p.geom_type=='Polygon'])
    tree = shapely.STRtree(vessels)
    cells = pd.read_parquet(APP/'cell_types'/f'{case}.parquet')
    immune = cells[cells.cell_region.eq('core') & immune_labels(cells.phenotype)]
    groups = {name: part for name,part in immune.groupby('islet_name')}
    lookup = pd.read_csv(APP/'islet_spatial_lookup.csv'); lookup = lookup[lookup.case_id.eq(case)]
    result, regions, memberships = [], [], []
    for record in lookup.itertuples():
        name, key = record.islet_key, record.combined_islet_id
        core = cores[name]
        core_um = shapely.transform(core, lambda p:p*PIXEL)
        intersect = tree.query(core_um,predicate='intersects')
        covered = shapely.union_all([vessels[k].intersection(core_um) for k in intersect]).area if len(intersect) else 0.
        result.append(dict(case_id=case,islet_id=key,core_perimeter_um=core_um.length,capillary_core_area_fraction=covered/core_um.area,
                           **local_coverage(core,tissue_mask,coliv_mask,capillary_mask)))
        part = groups.get(name,immune.iloc[:0]); pts=shapely.points(part[['x_um','y_um']].to_numpy()); ids=part.object_id.to_numpy()
        crossing, n_cross = crossing_geometry(core_um,vessels,tree)
        for width in (5,10,20):
            row = dict(case_id=case,islet_id=key,width_um=width,crossing_components=n_cross)
            measurements = compartments(core_um,crossing,pts,width) if n_cross else None
            if measurements is None:
                regions.append(dict(row,status='no_crossing' if not n_cross else 'empty_compartment'));continue
            near_area, reference_area, near, ref = measurements
            regions.append(dict(row,status='measured',near_area_um2=near_area,reference_area_um2=reference_area))
            for k,selection in [('near',near),('reference',ref)]:
                memberships.extend(dict(row,object_id=str(identifier),compartment=k) for identifier in ids[selection])
    pd.DataFrame(result).to_parquet(OUT/f'{case}_coverage.parquet',index=False)
    pd.DataFrame(regions).to_parquet(OUT/f'{case}_regions.parquet',index=False)
    pd.DataFrame(memberships,columns=['case_id','islet_id','width_um','crossing_components','object_id','compartment']).to_parquet(OUT/f'{case}_memberships.parquet',index=False)
    source = dict(case_id=case,geometry_file=str(filename.relative_to(ROOT)),geometry_sha256=hashlib.sha256(filename.read_bytes()).hexdigest(),
                  lookup_objects=len(result),coliv_polygons=len(shapes['Collagen IV']),capillary_polygons=len(shapes['Capillary']),
                  tissue_pixels=int(tissue_mask.sum()),coliv_pixels_inside_tissue=int(np.count_nonzero(coliv_mask & tissue_mask)))
    (OUT/f'{case}_binding.json').write_text(json.dumps(source,indent=2)+'\n')
    return source


if __name__=='__main__':
    cli=argparse.ArgumentParser();cli.add_argument('--case',type=int,nargs='*');cli.add_argument('--workers',type=int,default=3);args=cli.parse_args()
    OUT.mkdir(parents=True,exist_ok=True)
    cases=args.case or sorted(pd.read_csv(APP/'islet_spatial_lookup.csv').case_id.unique())
    cases=[int(case) for case in cases if not (OUT/f'{case}_binding.json').exists()]
    with concurrent.futures.ProcessPoolExecutor(args.workers) as pool:
        for record in pool.map(process,cases):print(record['case_id'],record['paired_objects'],flush=True)
