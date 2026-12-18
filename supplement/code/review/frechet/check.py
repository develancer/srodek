"""Check stationarity using meridian strips and direct distances at interior nodes.

No geodesic polar coordinates, reduced lengths, scales, Newton steps or C++
boundary samples are used here. Both PROJ and GeographicLib use Karney geodesics.
"""
from concurrent.futures import ThreadPoolExecutor
import csv
from functools import partial
from math import hypot
import sys

import numpy as np
from numpy.polynomial.legendre import leggauss
import pyogrio
from pyproj import Proj
import shapely as sh

from compare import HERE, ROOT, EARTH

A = EARTH.a
E2 = EARTH.f*(2-EARTH.f)


def rule(n):
    x, w = leggauss(n)
    return list(zip((1+x)/2, w/2))


def integrals(chunk, lat0, foot, centre, outer, inner):
    ll, idx = chunk
    ok = idx[1:] == idx[:-1]
    a, b = ll[:-1][ok], ll[1:][ok]
    az, _, length = EARTH.inv(*a.T, *b.T)
    dl = b[:, 0] - a[:, 0]
    dl -= 360*np.rint(dl/360)
    assert np.abs(dl).max() < 1

    # Along each edge, Clairaut's relation gives dλ/ds proportional to
    # 1/(N cos φ)^2. Normalise by the known total change of longitude.
    samples, norm = [], 0.
    for u, w in outer:
        lon, lat, _ = EARTH.fwd(*a.T, az, u*length)
        lat = np.radians(lat)
        weight = w*(1-E2*np.sin(lat)**2)/np.cos(lat)**2
        norm += weight
        samples.append((lon, lat, weight))

    # Clockwise Green integral. The primitive starts at the South Pole
    # for the polar footprint and a local parallel for the other two.
    totals = np.zeros(7)
    for lon, lat, weight in samples:
        width = np.radians(dl)*weight/norm
        for v, w in inner:
            phi = lat0 + v*(lat-lat0)
            jac = A*A*(1-E2)*np.cos(phi)/(1-E2*np.sin(phi)**2)**2
            mass = width*(lat-lat0)*w*jac
            values = [np.sum(mass)]
            for p in (foot, centre):
                angle, _, s = EARTH.inv(np.full_like(lon, p[0]), np.full_like(lon, p[1]),
                                        lon, np.degrees(phi))
                z = mass*s
                values.extend([np.sum(z*s), np.sum(z*np.sin(np.radians(angle))),
                               np.sum(z*np.cos(np.radians(angle)))])
            totals += values
    return totals


def check(row, workers):
    name = row['name']
    path = ROOT / row['filename']
    wkb = pyogrio.raw.read(path, columns=[])[2]
    g = sh.orient_polygons(sh.from_wkb(wkb[0]), exterior_cw=True)
    rings = sh.get_rings(sh.get_parts(g))
    del g, wkb
    coords, ids = sh.get_coordinates(rings, return_index=True)
    del rings
    p = Proj(path.with_suffix('.prj').read_text())
    if p.crs.is_projected:
        coords[:, 0], coords[:, 1] = p(*coords.T, inverse=True, errcheck=True)
    lat0, order, k = {'Poland': (52, 4, 7), 'Antarctica': (-90, 2, 8),
                      'Russia': (60, 3, 10)}[name.split()[0]]
    foot = [float(row['mass_lon']), float(row['mass_lat'])]
    centre = [float(row['frechet_lon']), float(row['frechet_lat'])]
    block = 32000
    chunks = [(coords[i:i+block+1], ids[i:i+block+1]) for i in range(0, len(ids)-1, block)]
    evaluate = partial(integrals, lat0=np.radians(lat0), outer=rule(order), inner=rule(k),
                       foot=foot, centre=centre)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        totals = np.sum(list(pool.map(evaluate, chunks)), axis=0)
    area = totals[0]
    f0, e0, n0, f, e, n = totals[1:]/area
    # Published CLI coordinates are rounded to 10 decimal places.
    print(name, flush=True)
    print(f'  area {area/1e6:.8f} km², edge and meridian orders {order}, {k}')
    print(f'  mean log vector at mass projection (m) E {e0:.9f} N {n0:.9f}')
    print(f'  mean log vector at Fréchet point (m) E {e:.9f} N {n:.9f}, norm {hypot(e,n):.9f}')
    print(f'  MSE (m²) {f0:.6f} -> {f:.6f}, reduction {f0-f:.6f}', flush=True)
    assert abs(area/1e6-float(row['area_km2'])) < .000501
    assert hypot(e,n) < 1e-4
    for value, key in [(f0,'initial_mse_m2'), (f,'final_mse_m2')]:
        assert abs(value/float(row[key])-1) < 1e-10
    assert f < f0


if __name__ == '__main__':
    with (HERE/'results.csv').open() as stream:
        rows = list(csv.DictReader(stream))
    with (HERE/'refined.csv').open() as stream:
        refined = list(csv.DictReader(stream))
    assert len(refined) == 3
    for row, fine in zip(rows, refined):
        assert row['name'] == fine['name'] and row['sha256'] == fine['sha256']
        lon1, lat1 = float(row['frechet_lon']), float(row['frechet_lat'])
        lon2, lat2 = float(fine['frechet_lon']), float(fine['frechet_lat'])
        delta = EARTH.inv(lon1, lat1, lon2, lat2)[2]
        assert delta < 1e-4
        print(f"{row['name']} change on refinement at printed coordinates {delta:.8f} m")
    for i in [0, 2, 1]:
        check(rows[i], int(sys.argv[1]) if len(sys.argv)>1 else 4)
