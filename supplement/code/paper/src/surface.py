"""GRS80 sheet geometry and authenticated inputs for the article.
Coordinates are (east longitude, north latitude) in degrees outside formulae.
"""

import csv
from hashlib import sha256
from math import hypot
from pathlib import Path

import numpy as np
from pyproj import Geod, Proj

PAPER = Path(__file__).resolve().parents[1]
ROOT = PAPER.parent
DATA = PAPER / "data"
BUILD = PAPER / "build"
for p in (DATA, BUILD):
    p.mkdir(exist_ok=True)
A = 6378137.0
F = 1 / 298.257222101
B = A * (1 - F)
E2 = F * (2 - F)
EARTH = Geod(a=A, f=F)
AREAS = ["Poland", "Antarctica", "Russia"]
with (DATA / "geometric.csv").open() as f:
    ROWS = {r["name"]: r for r in csv.DictReader(f)}
    for label, record in zip(AREAS, ("Poland 2018", "Antarctica all", "Russia 2026")):
        ROWS[label] = ROWS[record]


def point(name, field="mass"):
    return np.array([float(ROWS[name][field + "_" + c]) for c in ("lon", "lat")])


def distance(p, q):
    return EARTH.inv(*p[:2], *q[:2])[2]


def offsets(p, q):
    az, _, r = EARTH.inv(*p[:2], *q[:2])
    return np.array([r * np.sin(np.radians(az)), r * np.cos(np.radians(az)), r])


def source(name):
    import pyogrio
    import shapely as sh

    row = ROWS[name]
    file = ROOT / row["filename"]
    assert sha256(file.read_bytes()).hexdigest() == row["sha256"]
    proj = Proj(file.with_suffix(".prj").read_text())
    wkb = pyogrio.raw.read(file, columns=[])[2]
    assert len(wkb) == 1
    g = sh.orient_polygons(sh.from_wkb(wkb[0]), exterior_cw=True)
    return g, proj


def vertices(name):
    import shapely as sh

    g, p = source(name)
    rings = sh.get_rings(sh.get_parts(g))
    ll, idx = sh.get_coordinates(rings, return_index=True)
    if p.crs.is_projected:
        ll[:, 0], ll[:, 1] = p(*ll.T, inverse=True, errcheck=True)
    return ll, idx


def frame(lon, lat):
    """East, north and outward unit normal, stacked along the last axis."""
    l, t = np.radians(lon), np.radians(lat)
    sl, cl, st, ct = np.sin(l), np.cos(l), np.sin(t), np.cos(t)
    return (
        np.stack((-sl, cl, np.zeros_like(l)), axis=-1),
        np.stack((-st * cl, -st * sl, ct), axis=-1),
        np.stack((ct * cl, ct * sl, st), axis=-1),
    )


def angles(n):
    x, y, z = n
    return np.degrees([np.arctan2(y, x), np.arctan2(z, np.hypot(x, y))])


def xyz_normal(n):
    """Inverse Gauss map on the original oblate ellipsoid."""
    t = A / np.sqrt(1 - E2 * n[..., 2] ** 2)
    return (t[..., None] * n) * [1.0, 1.0, 1 - E2]


def to_geodetic(xyz):
    x, y, z = xyz
    r = hypot(x, y)
    phi = np.arctan2(z, r * (1 - E2))
    for _ in range(10):
        s = np.sin(phi)
        phi = np.arctan2(z + A * E2 * s / np.sqrt(1 - E2 * s * s), r)
    h = r * np.cos(phi) + z * np.sin(phi) - A * np.sqrt(1 - E2 * np.sin(phi) ** 2)
    return np.array([np.degrees(np.arctan2(y, x)), np.degrees(phi), h])


def rule(order):
    x, w = np.polynomial.legendre.leggauss(order)
    return list(zip((1 + x) * 0.5, w * 0.5))


def write_rows(filename, rows):
    with (DATA / filename).open("w", newline="", encoding="utf-8") as out:
        f = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
        f.writeheader()
        f.writerows(rows)
