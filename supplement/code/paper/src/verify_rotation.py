"""Independent check of the meridian and geodesic polar integrations.

Use a signed fan of great circles on the unit normal sphere. At its interior
nodes evaluate both geodetic means, both Cartesian first moments and the
mean initial velocity towards the relocated sheet at its reported F. The
curvature factor converts solid angle to GRS80 area for each calculation.
The same interior nodes with constant weight per solid angle provide a
separate check of all three means on the sphere of radius 6371 km.
"""

import csv
import sys
from concurrent.futures import ThreadPoolExecutor
from functools import partial

import numpy as np
from rotate import NATIVE, POLES, K, back, rotation
from sphere import RADIUS
from sphere import distance as spherical_distance
from surface import (
    DATA,
    E2,
    EARTH,
    A,
    angles,
    distance,
    frame,
    point,
    rule,
    to_geodetic,
    vertices,
    write_rows,
    xyz_normal,
)


def chunk_integral(item, origin, states, along, inside):
    ll, idx = item
    same = idx[1:] == idx[:-1]
    aa, bb = ll[:-1][same], ll[1:][same]
    az, _, s = EARTH.inv(*aa.T, *bb.T)
    e, n, c = origin
    result = np.zeros((len(states), 22))
    for u, w in along:
        l, p, a = EARTH.fwd(*aa.T, az, s * u, return_back_azimuth=False)
        east, north, h = frame(l, p)
        D = 1 - E2 * h[:, 2] ** 2
        scale = np.sqrt(D) * s * w / A
        # The radial weight is sin(r) dr d(bearing). The sine in the
        # denominator of d(bearing) is the distance from the fan axis.
        X, Y, Z = h @ e, h @ n, h @ c
        assert Z.min() > 0
        norm = np.hypot(X, Y)
        tangent = (Y[:, None] * e - X[:, None] * n) / (norm * norm)[:, None]
        angle = scale * (
            np.sin(np.radians(a)) * np.sum(east * tangent, axis=1)
            + np.cos(np.radians(a)) * D / (1 - E2) * np.sum(north * tangent, axis=1)
        )
        direction = (X[:, None] * e + Y[:, None] * n) / norm[:, None]
        length = np.arctan2(norm, Z)
        for t, wt in inside:
            r = t * length
            normals = np.cos(r)[:, None] * c + np.sin(r)[:, None] * direction
            factor = K * wt * angle * length * np.sin(r)
            old = factor / (1 - E2 * normals[:, 2] ** 2) ** 2
            xyz = xyz_normal(normals)
            solid = factor / K
            for i, (U, polar, F, sphere_frame) in enumerate(states):
                nh = normals @ U.T
                new = factor / (1 - E2 * nh[:, 2] ** 2) ** 2
                lon, lat = angles(nh.T)
                bearing, _, length_m = EARTH.inv(
                    np.full_like(lon, F[0]), np.full_like(lat, F[1]), lon, lat
                )
                dir_m = np.radians(bearing)
                row = result[i]
                row[0] += old.sum()
                row[1:4] += old @ (xyz @ U.T)
                row[4] += new.sum()
                row[5:8] += new @ xyz_normal(nh)
                row[8] += old @ lat
                row[9] += new @ lat
                if not polar:
                    row[10] += old @ lon
                    row[11] += new @ lon
                row[12] += (new * length_m) @ np.sin(dir_m)
                row[13] += (new * length_m) @ np.cos(dir_m)
                row[14] += solid.sum()
                row[15:18] += solid @ nh
                row[18] += solid @ lat
                if not polar:
                    row[19] += solid @ lon
                # Integrate the spherical logarithm at the computed F.
                xe, xn, zf = (nh @ sphere_frame.T).T
                arc = np.arctan2(np.hypot(xe, xn), zf)
                w = solid / np.sinc(arc / np.pi)
                row[20] += w @ xe
                row[21] += w @ xn
    return result


def compare(name, threads):
    with (DATA / "poles.csv").open() as f:
        rows = [r for r in csv.DictReader(f) if r["region"] == name]
    with (DATA / "sphere.csv").open() as f:
        sphere = {r["pole"]: r for r in csv.DictReader(f) if r["region"] == name}
    assert len(rows) == len(POLES) and {r["pole"] for r in rows} == set(sphere) == set(POLES)
    states = []
    for row in rows:
        U = rotation(name, row["pole"])
        polar = name == "Antarctica" and row["pole"] == NATIVE
        F = angles(U @ frame(float(row["moved_F_lon"]), float(row["moved_F_lat"]))[2])
        sp = sphere[row["pole"]]
        sf = U @ frame(float(sp["F_lon"]), float(sp["F_lat"]))[2]
        states.append((U, polar, F, np.array(frame(*angles(sf)))))
    # Centring the southern fan on the geographic pole makes the ordinary
    # geodetic latitude linear in the fan angle, even at the origin.
    place = (0, -90) if name == "Antarctica" else point(name)
    k, m = {"Poland": (4, 9), "Russia": (9, 36), "Antarctica": (2, 10)}[name]
    task = partial(
        chunk_integral, origin=frame(*place), states=states, along=rule(k), inside=rule(m)
    )
    ll, idx = vertices(name)
    step = 20000
    jobs = [(ll[j : j + step + 1], idx[j : j + step + 1]) for j in range(0, len(ll) - 1, step)]
    with ThreadPoolExecutor(max_workers=threads) as pool:
        result = np.sum(list(pool.map(task, jobs)), axis=0, dtype=np.longdouble).astype(float)

    def error(q, row, field):
        # The two mean latitudes are compared on the same meridian in the polar case.
        return distance(q, [float(row[field + "_lon"] or 0), float(row[field + "_lat"])])

    checks = []
    for I, row, (U, polar, F, _) in zip(result, rows, states, strict=True):
        a0, a1 = I[0], I[4]
        C0 = to_geodetic(U.T @ I[1:4] / a0)
        C1 = back(U, to_geodetic(I[5:8] / a1))
        sp = sphere[row["pole"]]
        spherical_c = angles(U.T @ I[15:18])
        spherical_q = [None, I[18] / I[14]] if polar else back(U, [I[19] / I[14], I[18] / I[14]])
        if polar:
            # Compare parallel positions by their meridian separation.
            Q0, Q1 = [0, I[8] / a0], [0, I[9] / a1]
        else:
            Q0 = back(U, [I[10] / a0, I[8] / a0])
            Q1 = back(U, [I[11] / a1, I[9] / a1])

        delta = {
            "chart_Q_check_m": error(Q0, row, "chart"),
            "moved_Q_check_m": error(Q1, row, "moved_Q"),
            "chart_C_check_m": distance(C0, point(name)),
            "moved_C_check_m": error(C1, row, "moved_C"),
            "F_residual_m": np.hypot(I[12], I[13]) / a1,
            "sphere_Q_check_m": spherical_distance(
                spherical_q, [float(sp["Q_lon"] or 0), float(sp["Q_lat"])]
            ),
            "sphere_C_check_m": spherical_distance(
                spherical_c, [float(sp["C_lon"]), float(sp["C_lat"])]
            ),
            "sphere_F_residual_m": RADIUS * np.hypot(I[20], I[21]) / I[14],
        }
        relative = max(
            abs(a0 / float(row["area_m2"]) - 1),
            abs(a1 / float(row["moved_area_m2"]) - 1),
            abs(I[14] * RADIUS**2 / float(sp["area_m2"]) - 1),
        )
        print(name, row["pole"], "relative area discrepancy", relative, delta, flush=True)
        assert relative < 1e-10 and max(delta.values()) < 1e-4
        checks.append(
            dict(
                region=name,
                pole=row["pole"],
                boundary_order=k,
                radial_order=m,
                relative_area_error=relative,
                **delta,
            )
        )
    return checks


if __name__ == "__main__":
    poolsize = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    items = []
    for label in ("Poland", "Russia", "Antarctica"):
        items.extend(compare(label, poolsize))
    write_rows("poles_check.csv", items)
