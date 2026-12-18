"""Lambert equal-area polar projection after rotating the authalic sphere.
Map pole is the displayed normal foot. Axes are east and north at that point.
The map differs from rescaled oblique EPSG:9820 by a constant area-preserving
stretch, so circles about the pole here are circles on the authalic sphere.
"""

import math

import numpy as np

from surface import E2, EARTH, A, point

E = math.sqrt(E2)


def q(s):
    return (1 - E2) * (s / (1 - E2 * s * s) + np.arctanh(E * s) / E)


QP = q(1.0)
RQ = A * np.sqrt(QP / 2.0)


class Lambert:
    def __init__(self, origin):
        self.origin = np.array(origin)
        self.l = np.radians(origin[0])
        self.s = q(np.sin(np.radians(origin[1]))) / QP
        self.c = np.sqrt(np.clip(1.0 - self.s * self.s, 0, 1))

    def __call__(self, lon, lat):
        dl = np.radians(lon) - self.l
        s = q(np.sin(np.radians(lat))) / QP
        c = np.sqrt(np.maximum(0, (1 + s) * (1 - s)))
        sx = c * np.cos(dl)
        k = RQ * np.sqrt(2 / (1 + self.s * s + self.c * sx))
        return k * c * np.sin(dl), k * (self.c * s - self.s * sx)

    def ll(self, x, y):
        x, y = np.asarray(x) / RQ, np.asarray(y) / RQ
        rr = x * x + y * y
        z = 1 - rr / 2
        k = np.sqrt(1 - rr / 4)
        l = self.l + np.arctan2(k * x, self.c * z - self.s * k * y)
        sb = self.s * z + self.c * k * y
        s = sb.copy()
        for _ in range(4):
            s += (QP * sb - q(s)) * (1 - E2 * s * s) ** 2 / (2 * (1 - E2))
        return (np.degrees(l) + 180) % 360 - 180, np.degrees(np.arcsin(np.clip(s, -1, 1)))


def subdivide(ll, idx, limit):
    """Insert points on the original shortest geodesics before projecting."""
    s = EARTH.inv(*ll[:-1].T, *ll[1:].T)[2]
    s[idx[:-1] != idx[1:]] = 0
    long = np.flatnonzero(s > limit)
    if not len(long):
        return ll, idx
    az, _, _ = EARTH.inv(*ll[long].T, *ll[long + 1].T)
    counts = np.ceil(s[long] / limit).astype(int) - 1
    repeat = np.repeat(np.arange(len(counts)), counts)
    pos = np.arange(len(repeat))
    fraction = (1 + pos - (np.cumsum(counts) - counts)[repeat]) / (counts[repeat] + 1)
    start = long[repeat]
    l, p, _ = EARTH.fwd(*ll[start].T, az[repeat], s[start] * fraction)
    inserted = np.zeros(len(ll) + len(pos), bool)
    inserted[start + 1 + pos] = True
    out = np.empty((len(inserted), 2))
    seq = np.empty(len(inserted), np.int64)
    out[inserted] = np.c_[l, p]
    out[~inserted] = ll
    seq[inserted] = idx[start]
    seq[~inserted] = idx
    return out, seq


def projected(name, limit=500.0, origin=None):
    """Return constituent polygons. Avoid rejoining the Russian seam in analysis."""
    import shapely as sh

    from surface import source

    g, proj = source(name)
    rings, parts = sh.get_rings(sh.get_parts(g), return_index=True)
    ll, idx = sh.get_coordinates(rings, return_index=True)
    del g, rings
    if proj.crs.is_projected:
        ll[:, 0], ll[:, 1] = proj(*ll.T, inverse=True, errcheck=True)
    ll, idx = subdivide(ll, idx, limit)
    map_ = Lambert(point(name) if origin is None else origin)
    xy = np.stack(map_(*ll.T), axis=-1)
    # The east and west copies of the antimeridian have exactly the same image.
    rings = sh.linearrings(xy, indices=idx)
    polys = sh.polygons(rings, indices=parts)
    return polys, map_
