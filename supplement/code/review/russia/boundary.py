"""Extract and orient the Russia polygon for both calculations.

World Bank Official Boundaries, catalogue 0038272, CC BY 4.0.
"""
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pyogrio
import shapely as sh

ROOT = Path(__file__).resolve().parent
SOURCE, WORK = ROOT/'source', ROOT/'work'
# reproduce.py verifies both World Bank files against data/external.csv.
FILES = {'2026': 'WB_GAD_ADM0.gpkg', '2020': 'wbcountries.zip'}


def get_source(year):
    file = SOURCE / FILES[year]
    if year == '2020':
        with ZipFile(file) as z:
            for x in z.namelist():
                if Path(x).suffix in {'.shp','.prj','.dbf','.shx','.cpg'}:
                    (SOURCE / Path(x).name).write_bytes(z.read(x))
        file = SOURCE / 'WB_countries_Admin0_10m.shp'
    meta,_,wkb,values = pyogrio.raw.read(file)
    assert meta['crs'] == 'EPSG:4326'
    fields=[key.lstrip('\ufeff') for key in meta['fields']]
    country=[x and x.lstrip('\ufeff') for x in values[fields.index('ISO_A3')]]
    assert country.count('RUS') == 1
    geom=sh.from_wkb(wkb[country.index('RUS')])
    assert sh.is_valid(geom)
    xy=sh.get_coordinates(geom)
    # Some meridians are stored a fraction of a nanodegree outside the interval.
    seam=(abs(180-abs(xy[:,0])) < 2e-10)
    xy[seam,0]=np.sign(xy[seam,0])*180
    geom=sh.set_coordinates(geom,xy)
    assert np.max(abs(xy[:,0]))<=180 and sh.is_valid(geom)
    return sh.orient_polygons(geom,exterior_cw=True)


def load(year):
    p=WORK / (year+'.shp')
    g=sh.from_wkb(pyogrio.raw.read(p)[2][0])
    assert sh.is_valid(g)
    return sh.orient_polygons(g,exterior_cw=True)


if __name__ == '__main__':
    WORK.mkdir(exist_ok=True)
    for yr in FILES:
        g=get_source(yr)
        out=WORK/(yr+'.shp')
        pyogrio.raw.write(out,np.array([sh.to_wkb(g)],dtype=object),[np.array(['RUS'])],
                          ['ISO_A3'],driver='ESRI Shapefile',crs='EPSG:4326',
                          geometry_type='MultiPolygon')
        assert sh.equals_exact(g,load(yr),tolerance=0.,normalize=True)
        print(yr, 'parts',len(g.geoms),'holes',sh.get_num_interior_rings(sh.get_parts(g)).sum(),
              'vertices incl. closures',sh.get_num_coordinates(g),
              'seam points',np.sum(abs(sh.get_coordinates(g)[:,0])==180))
        for label,lon,lat in [('Kaliningrad',20.5,54.7),('Chukotka',-174.6,66),
                             ('Lake Baikal',108,53),('Crimea',34,45),('Donetsk',37.81,48)]:
            print(label,lon,lat,sh.contains_xy(g,lon,lat))
