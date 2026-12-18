"""Build display-only paths. All calculations use the original unsimplified shapes."""

import numpy as np
import shapely as sh
from lambert import projected
from surface import AREAS, DATA, ROWS, point


def land(map_):
    """Project the author's generalised 2018 land outline for shading in Figure 2."""
    ring, lon, lat = np.loadtxt(
        DATA / "poland_land_2018.csv", delimiter=",", skiprows=1, unpack=True
    )
    xy = np.stack(map_(lon, lat), axis=-1)
    assert len(xy) == 3337 and ring[-1] == 45
    return drawing("Land", xy, ring)


def drawing(key, xy, idx):
    codes = np.full(len(xy), 2, np.uint8)
    codes[np.r_[True, idx[:-1] != idx[1:]]] = 1
    codes[np.r_[idx[:-1] != idx[1:], True]] = 79
    assert np.array_equal(xy[codes == 1], xy[codes == 79])
    return {key: np.round(xy * 1e-3, 4), key + "_codes": codes}


def paths(key, g, tol):
    # Tolerance is about 0.03 mm at final scale. Drop only tiny, sub-symbol
    # polygons from the drawing.
    g = g[sh.area(g) > tol**2 / 4]
    simple = sh.simplify(g, tol, preserve_topology=True)
    rings = sh.get_rings(sh.orient_polygons(simple))
    xy, idx = sh.get_coordinates(rings, return_index=True)
    print(key, len(g), len(xy), sh.area(g).sum() / 1e6, sh.area(simple).sum() / 1e6, flush=True)
    return drawing(key, xy, idx)


def join_tiles(polys, m):
    """Suppress internal strokes where two World Bank tiles abut.

    At this figure scale a 10 m overlap is less than 0.00015 mm. Fill
    only the gap between each of the three adjacent pairs, leaving the
    coastline elsewhere alone. This is solely a display operation.
    """
    west = m.ll(*sh.get_coordinates(sh.point_on_surface(polys)).T)[0] < 0
    lhs, rhs = polys[west], polys[~west]
    pairs = sh.STRtree(rhs).query(lhs, predicate="dwithin", distance=1.0)
    assert pairs.shape == (2, 3)
    for i, j in zip(*pairs):
        # Work locally even if the adjacent polygon covers a continent.
        a = lhs[i]
        window = sh.buffer(sh.envelope(a), 30.0)
        overlap = sh.intersection(
            sh.buffer(a, 10.0, quad_segs=1),
            sh.buffer(sh.intersection(rhs[j], window), 10.0, quad_segs=1),
        )
        assert sh.length(overlap) > 50000
        rhs[j] = sh.union_all([a, rhs[j], overlap])
    pieces = sh.get_parts(np.r_[rhs, np.delete(lhs, pairs[0])])
    assert np.all(sh.is_valid(pieces)) and np.all(sh.get_type_id(pieces) == 3)
    assert 0 < (sh.area(pieces).sum() - sh.area(polys).sum()) < 2e6
    return pieces


def main():
    out = {}
    for name in AREAS:
        polys, m = projected(name, 1000.0)
        assert np.all(sh.is_valid(polys))
        area = sh.area(polys).sum() / 1e6
        expected = float(ROWS[name]["area_km2"])
        assert abs(area / expected - 1) < 1.0e-7
        out[name + "_origin"] = point(name)
        tol = {"Poland": 180.0, "Antarctica": 1400.0, "Russia": 1800.0}[name]
        if name == "Russia":
            polys = join_tiles(polys, m)
        out.update(paths(name, polys, tol))
        if name == "Poland":
            out.update(land(m))
        if name == "Antarctica":
            ice, m = projected("Antarctica land", 1000.0, origin=point(name))
            out.update(paths("Grounded", ice, tol))
            del ice
    np.savez_compressed(DATA / "outlines.npz", **out)


if __name__ == "__main__":
    main()
