"""Reconstruct the two Antarctic footprints used in the rotation test.

Gerrish et al. (2026), SCAR Antarctic Digital Database v7.13, CC BY 4.0
https://doi.org/10.5285/1c81cf24-576f-43df-be72-a5c7dbb51ffb
"""
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pyogrio
import shapely as sh

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / 'source'
WORK = ROOT / 'work'


def read_data():
    # reproduce.py verifies the original SCAR archive against data/external.csv.
    WORK.mkdir(exist_ok=True)
    archive = SOURCE / 'scar.zip'
    with ZipFile(archive) as z:
        for name in z.namelist():
            if Path(name).suffix in {'.shp','.shx','.prj','.dbf','.cpg'}:
                (SOURCE / Path(name).name).write_bytes(z.read(name))
    meta,_,wkb,values = pyogrio.raw.read(SOURCE / 'add_coastline_high_res_polygon_v7_13.shp')
    assert meta['crs'] == 'EPSG:3031' and meta['fields'][0] == 'surface'
    g=sh.from_wkb(wkb)
    assert sh.is_valid(g).all()
    return g, values[0]


def save(g, name):
    g=sh.orient_polygons(g, exterior_cw=True)
    print(name, 'valid', sh.is_valid_reason(g), 'points', sh.get_num_coordinates(g),
          'polygons',sh.get_num_geometries(g), 'projected area km²', g.area/1e6)
    pyogrio.raw.write(WORK/(name+'.shp'), np.array([sh.to_wkb(g)],dtype=object),
                      [np.array([name])], ['extent'], crs='EPSG:3031',
                      geometry_type='MultiPolygon', driver='ESRI Shapefile')


def load(name):
    return sh.from_wkb(pyogrio.raw.read(WORK/(name+'.shp'))[2][0])


if __name__ == '__main__':
    g,s=read_data()
    print('SCAR ADD 7.13',len(g),'features',np.unique(s,return_counts=True))
    for label,subset in [('land',g[s=='land']),('all',g)]:
        print('Checking',label,flush=True)
        a=sh.coverage_union_all(subset)
        print('area change',a.area-sh.area(subset).sum())
        save(a,label)
