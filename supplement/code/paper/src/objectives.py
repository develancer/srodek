"""Distance checks on interior nodes and the cubic approximation from C to F.

Use a unit sphere obtained by dividing Cartesian coordinates by a,a,b, and
integrate over signed triangles in a Lambert chart with the correct Jacobian
back to GRS80. Independent of the geodesic polar quadrature in C++.
"""

import csv
import sys
from concurrent.futures import ThreadPoolExecutor
from functools import partial

import numpy as np
from surface import (
    DATA,
    E2,
    EARTH,
    ROWS,
    A,
    B,
    offsets,
    rule,
    vertices,
    write_rows,
)

K = B / A


def signed_nodes(lon, lat, heading, ds, origin, inside):
    lon0, lat0 = origin
    f0 = np.radians(lat0)
    beta = np.arctan2(K * np.sin(f0), np.cos(f0))
    c, s = np.cos(beta), np.sin(beta)
    l, p = np.radians(lon - lon0), np.radians(lat)
    sl, cl, sp, cp = np.sin(l), np.cos(l), np.sin(p), np.cos(p)
    den = np.hypot(cp, K * sp)
    cb, sb = cp / den, K * sp / den
    x = cb * sl
    y = c * sb - s * cb * cl
    k2 = 2 / (1 + s * sb + c * cb * cl)
    se, sn = np.sin(np.radians(heading)) * ds, np.cos(np.radians(heading)) * ds
    dx = (cl * se - sp * sl * sn) / A
    dy = c * cp * sn / B + s * (sl * se + sp * cl * sn) / A
    det = k2 * (y * dx - x * dy)
    X, Y = x * np.sqrt(k2), y * np.sqrt(k2)
    rr = X * X + Y * Y
    for t, w in inside:
        z = 1 - t * t * rr / 2
        k = t * np.sqrt(1 - t * t * rr / 4)
        ux, uy, uz = z * c - k * Y * s, k * X, z * s + k * Y * c
        lon = lon0 + np.degrees(np.arctan2(uy, ux))
        lat = np.degrees(np.arctan2(uz, K * np.hypot(ux, uy)))
        mass = det * t * w * A * A * np.sqrt(K * K + (1 - K * K) * uz * uz)
        yield lon, lat, mass


def chunk_integral(item, points, along, inside):
    ll, idx = item
    valid = idx[1:] == idx[:-1]
    aa, bb = ll[:-1][valid], ll[1:][valid]
    az, _, s = EARTH.inv(*aa.T, *bb.T)
    out = np.zeros(6 + len(points))
    D = 1 - E2 * np.sin(np.radians(points[0][1])) ** 2
    ie, inn = np.sqrt(D) / A, D**1.5 / (A * (1 - E2))
    for u, w in along:
        l, p, a = EARTH.fwd(*aa.T, az, s * u, return_back_azimuth=False)
        for x, y, dA in signed_nodes(l, p, a, w * s, points[0], inside):
            for i, (l0, p0) in enumerate(points):
                bearing, _, d = EARTH.inv(np.full_like(x, l0), np.full_like(y, p0), x, y)
                if i == 0:
                    east, north = np.sin(np.radians(bearing)), np.cos(np.radians(bearing))
                    normal_curvature = ie * east**2 + inn * north**2
                    cubic = dA * d**3 * normal_curvature / 6
                    out[:6] += [
                        dA.sum(),
                        dA @ (d**3),
                        (dA * d) @ east,
                        (dA * d) @ north,
                        ie * (cubic @ east),
                        inn * (cubic @ north),
                    ]
                out[6 + i] += dA @ (d * d)
    return out


def compute(name, k, n, workers):
    ll, idx = vertices(name)
    labels = ["C", "F"] + ([] if name == "Antarctica" else ["Q"]) + ["T"]
    with (DATA / "centres.csv").open() as f:
        choices = {
            row["method"]: (float(row["lon"]), float(row["lat"]))
            for row in csv.DictReader(f)
            if row["region"] == name and row["lon"]
        }
    trial = [choices[i] for i in labels]
    chunk = 20000
    jobs = [(ll[j : j + chunk + 1], idx[j : j + chunk + 1]) for j in range(0, len(idx) - 1, chunk)]
    task = partial(chunk_integral, points=trial, along=rule(k), inside=rule(n))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        value = np.asarray(
            np.sum(list(pool.map(task, jobs)), axis=0, dtype=np.longdouble), dtype=float
        )
    area = value[0]
    assert abs(area / 1e6 - float(ROWS[name]["area_km2"])) < 0.00051
    cv = value[1:6] / area
    rms = np.sqrt(value[6:] / area)
    assert abs(rms[0] - float(ROWS[name]["rms_before_m"])) < 1e-4
    assert abs(rms[1] - float(ROWS[name]["rms_after_m"])) < 1e-4
    east, north, ds = offsets(*trial[:2])
    print(
        name,
        "third-order prediction",
        cv[3:],
        np.linalg.norm(cv[3:]),
        "actual",
        east,
        north,
        ds,
        "\nRMS (m)",
        labels,
        rms,
        "\nexcess over F",
        rms - rms[1],
        flush=True,
    )
    return dict(
        region=name,
        boundary_order=k,
        inner_order=n,
        third_moment_m3=cv[0],
        mean_log_east_m=cv[1],
        mean_log_north_m=cv[2],
        cubic_east_m=cv[3],
        cubic_north_m=cv[4],
        cubic_length_m=np.linalg.norm(cv[3:]),
        actual_east_m=east,
        actual_north_m=north,
        actual_length_m=ds,
        **{f"rms_{label}_m": v for label, v in zip(labels, rms)},
    )


if __name__ == "__main__":
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    for label in ("Poland", "Russia", "Antarctica"):
        orders = [(2, 7), (3, 10)] if label == "Antarctica" else [(3, 9), (5, 13)]
        rows = [compute(label, k, n, workers) for k, n in orders]
        for col in rows[0]:
            if col.endswith("_m"):
                assert abs(rows[0][col] - rows[1][col]) < 1e-4, (col, rows)
        write_rows(label.lower() + "_objective.csv", rows)
