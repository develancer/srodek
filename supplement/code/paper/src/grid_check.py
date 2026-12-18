"""Independent implementation of the published clipped-grid quadrature.

For all three regions use a local Lambert equal-area plane, with geodesic
edges densified to the stated maximum chord spacing. The unmodified original
program has its Albers parameters fixed for Poland. This script transfers
the integration rule, not the projection seam, to the other two regions.
"""

import argparse

import numpy as np
import shapely as sh

from lambert import projected
from surface import ROWS, distance, frame, point, to_geodetic, write_rows, xyz_normal


def cells(polys, low, high):
    # Clip each constituent polygon recursively. Full subtrees use exact
    # rectangle centres. Each connected piece in a cut cell contributes an
    # area and a centroid. Shells and holes retain their planar topology.
    x0, y0, x1, y1 = sh.total_bounds(polys)
    xx = np.linspace(x0, x1, (1 << high) + 1)
    yy = np.linspace(y0, y1, (1 << high) + 1)
    full = [np.zeros((1 << level, 1 << level), bool) for level in range(high + 1)]
    parts = [[] for level in range(high + 1)]

    def visit(g, i, j, level):
        step = 1 << (high - level)
        l, r, b, t = xx[i], xx[i + step], yy[j], yy[j + step]
        bounds = sh.bounds(g)
        u, v, w, z = bounds
        if (
            u == l
            and w == r
            and b == v
            and t == z
            and abs(sh.area(g) - (r - l) * (t - b)) < 1e-13 * (r - l) * (t - b)
        ):
            full[level][j // step, i // step] = True
            return
        if level >= low:
            parts[level].append(g)
        if level == high:
            return
        h = step // 2
        for ii in (i, i + h):
            a, c = xx[ii], xx[ii + h]
            if u >= c or w <= a:
                continue
            for jj in (j, j + h):
                d, e = yy[jj], yy[jj + h]
                if v >= e or z <= d:
                    continue
                if u >= a and w <= c and v >= d and z <= e:
                    visit(g, ii, jj, level + 1)
                    continue
                clip = sh.clip_by_rect(g, a, d, c, e)
                if clip.is_empty:
                    continue
                if clip.geom_type == "Polygon":
                    visit(clip, ii, jj, level + 1)
                else:
                    for part in sh.get_parts(clip):
                        if part.geom_type == "Polygon":
                            visit(part, ii, jj, level + 1)

    for p in polys:
        visit(p, 0, 0, 0)
    for lev in range(1, high + 1):
        full[lev] |= np.repeat(np.repeat(full[lev - 1], 2, axis=0), 2, axis=1)
        if lev < low:
            continue
        n = 1 << lev
        j, i = np.nonzero(full[lev])
        xy = sh.get_coordinates(sh.centroid(parts[lev]))
        xy = np.vstack(
            [np.column_stack([x0 + (x1 - x0) * (i + 0.5) / n, y0 + (y1 - y0) * (j + 0.5) / n]), xy]
        )
        area = np.r_[np.full(len(i), (x1 - x0) * (y1 - y0) / (n * n)), sh.area(parts[lev])]
        assert len(xy) == len(area)
        yield n, area, xy


def compute(name, limit, low=7, high=10):
    polygons, plane = projected(name, limit)
    assert np.all(sh.is_valid(polygons))
    projected_area = sh.area(polygons).sum()
    print(name, "projected", projected_area / 1e6, "km2", flush=True)
    rows = []
    for n, area, xy in cells(polygons, low, high):
        diff = area.sum() - projected_area
        assert abs(diff) < max(0.002, 1e-12 * projected_area), diff
        coord = plane.ll(*xy.T)
        xyz = xyz_normal(frame(*coord)[2])
        centre = to_geodetic(area @ xyz / area.sum())
        err = distance(centre, point(name))
        height = centre[2] - float(ROWS[name]["mass_h_m"])
        print(name, n, len(area), centre, "d", err, "dh", height, "area diff", diff, flush=True)
        rows.append(
            {
                "region": name,
                "max_segment_m": limit,
                "N": n,
                "count": len(area),
                "area_km2": area.sum() / 1e6,
                "lon": centre[0],
                "lat": centre[1],
                "height_m": centre[2],
                "from_C_m": err,
                "from_F_m": distance(centre, point(name, "frechet")),
                "dh_from_printed_m": height,
                "clipping_residual_m2": diff,
            }
        )
    write_rows(f"{name.lower()}_grid_{limit}.csv", rows)
    return rows


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("region", choices=tuple(ROWS))
    p.add_argument("limit", nargs="?", type=int, default=250)
    args = p.parse_args()
    compute(args.region, args.limit)
