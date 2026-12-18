"""Reproduce Table 1 with guarded summation and an extra projection check."""

import sys

import numpy as np

from surface import ROOT, distance, frame, to_geodetic, write_rows, xyz_normal

sys.path.insert(0, str(ROOT / "review"))
import compare as pl
from grid import LAEA, LOCAL, P26, cells, partial, polygons, squares


def average(x, w):
    # Sum translated offsets column by column. Long double protects the last
    # digit of the sub-millimetre change at the finest spacing.
    ref = np.array(x[0], np.longdouble)
    a = np.asarray(w, np.longdouble)
    return np.array(
        [c + np.sum((v.astype(np.longdouble) - c) * a) / a.sum() for v, c in zip(x.T, ref)], float
    )


def results():
    poly = pl.data(2025, "B")[0]
    C, Q, h, m = pl.continuous(poly)

    def row(method, k, n, j, c, q, hh, area):
        return {
            "projection": method,
            "step_degree": 1 / k if k else 0,
            "full_cells": n,
            "border_pieces": j,
            "area_m2": area,
            "lon_C": c[0],
            "lat_C": c[1],
            "lon_Q": q[0],
            "lat_Q": q[1],
            "height_m": hh,
            "error_h_mm": (hh - h) * 1000,
            "error_C_mm": 1000 * distance(C, c),
            "error_Q_mm": 1000 * distance(Q, q),
            "separation_m": distance(c, q),
            "from_publication_mm": distance(q, P26["B"]) * 1000,
        }

    for k in (50, 100, 200):
        full, parts = cells(poly, k)
        for proj in (LOCAL, LAEA) if k == 100 else (LOCAL,):
            chunks = [
                polygons(squares(group, 1 / k), proj)[:2]
                for group in np.array_split(full, 1 + len(full) // 100000)
            ]
            chunks.append(partial(parts, proj))
            a, x = map(np.concatenate, zip(*chunks))
            assert np.all(a > 0)
            q = average(x, a)
            xyz = xyz_normal(frame(*x.T)[2])
            c = to_geodetic(average(xyz, a))
            yield row(
                ("Local-GK" if proj is LOCAL else "PL-LAEA"),
                k,
                len(full),
                len(parts),
                c,
                q,
                c[2],
                a.sum(),
            )
    yield row("Integral", 0, 0, 0, C, Q, h, m[0])


if __name__ == "__main__":
    data = list(results())
    for item in data:
        print(
            item["projection"],
            item["step_degree"],
            item["error_Q_mm"],
            item["error_C_mm"],
            item["separation_m"],
            item["from_publication_mm"],
        )
    local, laea = data[1:3]
    assert abs(local["separation_m"] - data[-1]["separation_m"]) < 0.01
    # Distinguish the difference of the lengths from either endpoint residual.
    published = distance(pl.OLD, P26["B"])
    residual = local["separation_m"] - published
    c_offset = distance(pl.OLD, [local["lon_C"], local["lat_C"]])
    assert round(published, 3) == 3264.836 and round(residual, 3) == 0.163
    assert round(local["from_publication_mm"], 1) == 7.8 and round(c_offset, 3) == 0.272
    print(f"Published {published:.6f} m, difference of lengths {residual:.6f} m")
    print(
        f"Q and C to respective published positions {local['from_publication_mm'] / 1000:.6f} m "
        f"and {c_offset:.6f} m"
    )
    # National areas in Banasik et al. (2026, p. 20), case B.
    assert round(322720452475 - local["area_m2"]) == 5902
    assert round(322720452823 - laea["area_m2"]) == 5901
    write_rows("grid_values.csv", data)
