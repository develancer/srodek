"""Geodetic means under a change of axes and under a change of region.

Run after building transport.cpp, as described in the numerical supplement.
All integrations follow the original GRS80 geodesics *continuously*. For a
change of axes the physical area element is left intact. For relocation it
is evaluated on the fixed GRS80 surface at the transformed normal.
"""

import argparse
import os
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from functools import partial

import numpy as np
from surface import (
    AREAS,
    BUILD,
    E2,
    EARTH,
    ROWS,
    A,
    angles,
    distance,
    frame,
    point,
    rule,
    to_geodetic,
    vertices,
    write_rows,
)

# Geodetic longitude east and latitude north of the illustrative pole.
JERUSALEM = (35.22, 31.78)
NATIVE, OBLIQUE = "Geographic", "Jerusalem"
POLES = {NATIVE: (None, 90), OBLIQUE: JERUSALEM}
K = A * A * (1 - E2)


def rotation(name, pole):
    """Rows are the rotated axes, in the coordinates of the original body."""
    if pole == NATIVE:
        theta = np.radians(105.0 if name == "Russia" else 0.0)
        x, y = np.cos(theta), np.sin(theta)
        U = np.array([[x, y, 0], [-y, x, 0], [0, 0, 1]])
    else:
        U = np.array(frame(*POLES[pole]))  # east, north, normal
    assert np.max(np.abs(U @ U.T - np.eye(3))) < 1e-14 and np.linalg.det(U) > 0
    return U


def back(U, p):
    """Return the original geodetic labels of a surface point. Ignore height."""
    return angles(U.T @ frame(*p[:2])[2])


def geometry(ll, idx, name):
    """Cover every boundary arc by samples within 5 km.

    The Gauss map changes at a rate <= 1/[a(1-e²)] per metre. Bound one
    component away from zero to exclude the longitude discontinuity and
    both poles. The margin also applies to the signed normal-sphere fan
    from the reported C used for independent verification.
    """
    C = point(name)
    centre = frame(*C)[2]
    states = {}
    for pole in POLES:
        if name == "Antarctica" and pole == NATIVE:
            continue  # no single longitude assigned here
        U = rotation(name, pole)
        direction = U[0] if pole == NATIVE else U[1] * (-1 if name == "Antarctica" else 1)
        states[pole] = [direction, direction @ centre]
    longest, radius, mindot = 0, 0, 1
    step = 100000
    for i in range(0, len(ll) - 1, step):
        pts, ids = ll[i : i + step + 1], idx[i : i + step + 1]
        valid = ids[1:] == ids[:-1]
        a, b = pts[:-1][valid], pts[1:][valid]
        az, _, s = EARTH.inv(*a.T, *b.T)
        longest = max(longest, s.max())
        extra = []
        for j in np.flatnonzero(s > 10000.0):
            extra.extend(EARTH.fwd(*a[j], az[j], d)[:2] for d in np.arange(10000.0, s[j], 10000.0))
        if extra:
            pts = np.vstack([pts, extra])
        h = frame(*pts.T)[2]
        mindot = min(mindot, (h @ centre).min())
        radius = max(
            radius, EARTH.inv(np.full(len(pts), C[0]), np.full(len(pts), C[1]), *pts.T)[2].max()
        )
        for data in states.values():
            data[1] = min(data[1], (h @ data[0]).min())
    loss = 5000 / (A * (1 - E2))
    assert mindot > loss
    margins = {pole: data[1] - loss for pole, data in states.items()}
    assert min(margins.values()) > 0
    return margins, {
        "n_vertices": len(ll),
        "longest_m": longest,
        "max_sample_radius_m": radius,
        "fan_margin": mindot - loss,
    }


def boundary(ll, idx, along, spacing):
    """Unit normal and its weighted differential along each original edge."""
    valid = idx[1:] == idx[:-1]
    aa, bb = ll[:-1][valid], ll[1:][valid]
    az, _, s = EARTH.inv(*aa.T, *bb.T)
    j = np.maximum(1, np.ceil(s / spacing).astype(int))
    ix = np.repeat(np.arange(len(s)), j)
    panel = (s / j)[ix]
    offset = np.arange(len(ix)) - (np.cumsum(j) - j)[ix]
    for u, w in along:
        l, p, heading = EARTH.fwd(
            *aa[ix].T, az[ix], (offset + u) * panel, return_back_azimuth=False
        )
        east, north, h = frame(l, p)
        D = 1 - E2 * h[:, 2] ** 2
        scale = np.sqrt(D) * panel * w / A
        dh = (scale * np.sin(np.radians(heading)))[:, None] * east
        dh += (scale * D / (1 - E2) * np.cos(np.radians(heading)))[:, None] * north
        yield h, dh


def strips(job, U, base, along, inside, spacing, native, polar):
    """Green's theorem in the new longitude chart, with clockwise exteriors.

    At fixed longitude integrate along the meridian from a nearby parallel
    to the boundary. For the unrotated polar domain the lower limit is the
    South Pole. The latitude primitive vanishes there. No longitude moment
    of Antarctica is formed in that chart.
    """
    totals = np.zeros(9, np.longdouble)
    nodes = []
    for h, dh in boundary(*job, along, spacing):
        x, y, z = (h @ U.T).T
        dx, dy, dz = (dh @ U.T).T
        cp = np.hypot(x, y)
        cl, sl = x / cp, y / cp
        dl = (cl * dy - sl * dx) / cp
        lon, lat = np.arctan2(y, x), np.arctan2(z, cp)
        if not native:
            # Original height of an arbitrary normal in the rotated strip.
            horiz = U[0, 2] * cl + U[1, 2] * sl
            # Map the boundary tangent with dX at its new position. No
            # geodesic joins are introduced between transformed vertices.
            N = A / np.sqrt(1 - E2 * z**2)
            M = (1 - E2) * N**3 / A**2
            de = N * cp * dl
            dn = M * (cp * dz - z * (cl * dx + sl * dy))
            nodes.append(np.column_stack((np.degrees(lon), np.degrees(lat), de, dn)))
        width = lat - base
        old0 = old1 = new0 = new1 = horizontal = vertical = 0.0
        for t, w in inside:
            v = base + t * width
            cv, sv = np.cos(v), np.sin(v)
            D = 1 - E2 * sv**2
            wt = w * cv / D**2
            new0 += wt
            new1 += wt * v
            scale = wt / np.sqrt(D)
            horizontal += scale * cv
            vertical += scale * sv
            if not native:
                nz = horiz * cv + U[2, 2] * sv
                orig = w * cv / (1 - E2 * nz**2) ** 2
                old0 += orig
                old1 += orig * v
        if native:
            old0, old1 = new0, new1
        bd = width * dl
        # Integrate the area and two angular moments in each experiment,
        # then the three moments of the newly embedded sheet, in units of a.
        for j, v in enumerate(
            (
                old0,
                None if polar else old0 * lon,
                old1,
                new0,
                None if polar else new0 * lon,
                new1,
                horizontal * cl,
                horizontal * sl,
                vertical * (1 - E2),
            )
        ):
            if v is not None:
                totals[j] += np.sum(bd * v, dtype=np.longdouble)
    return totals, nodes


def read_solution(stream, area, start, refine):
    count, leftover = divmod(stream.tell(), 32)
    assert count and not leftover
    stream.seek(0)
    args = [BUILD / "transport", str(count), str(area), *map(str, start[:2]), str(int(refine))]
    output = subprocess.check_output(args, stdin=stream, text=True)
    lo, la, shift, discrepancy, residual, radius, steps = map(float, output.split())
    assert discrepancy < 1e-10 * area and residual < 1e-6
    return [lo, la], {
        "nodes": count,
        "move_CF_m": shift,
        "area_check_m2": discrepancy,
        "residual_m": residual,
        "max_radius_m": radius,
        "steps": int(steps),
    }


def trial(name, pole, jobs, pool, order, inside, spacing, refine):
    U = rotation(name, pole)
    native = pole == NATIVE
    polar = native and name == "Antarctica"
    base = -np.pi / 2 if polar else np.radians(angles(U @ frame(*point(name))[2])[1])
    task = partial(
        strips,
        U=U,
        base=base,
        along=rule(order),
        inside=rule(inside),
        spacing=spacing,
        native=native,
        polar=polar,
    )
    totals = np.zeros(9, np.longdouble)
    diag = {}
    with tempfile.TemporaryFile(dir=BUILD) as stream:
        for value, nodes in pool.map(task, jobs):
            totals += value
            for node in nodes:
                node.tofile(stream)
        area0, area = float(K * totals[0]), float(K * totals[3])
        assert abs(area0 / 1e6 - float(ROWS[name]["area_km2"])) < 0.00051, (name, pole, area0)
        mass = to_geodetic(np.array(A * totals[6:] / totals[3], dtype=float))
        C = back(U, mass)
        if native:
            assert (
                distance(C, point(name)) < 1e-5
                and abs(mass[2] - float(ROWS[name]["mass_h_m"])) < 0.00051
            )
            F = point(name, "frechet")
        else:
            solution, diag = read_solution(stream, area, mass, refine)
            F = back(U, solution)
    q0 = np.degrees(np.array(totals[1:3] / totals[0], float))
    q1 = np.degrees(np.array(totals[4:6] / totals[3], float))
    Q = back(U, q0) if not polar else [None, q0[1]]
    T = back(U, q1) if not polar else [None, q1[1]]
    return dict(
        region=name,
        pole=pole,
        pole_lon=POLES[pole][0],
        pole_lat=POLES[pole][1],
        area_m2=area0,
        moved_area_m2=area,
        change_percent=100 * (area / area0 - 1),
        chart_lon=Q[0],
        chart_lat=Q[1],
        moved_Q_lon=T[0],
        moved_Q_lat=T[1],
        moved_C_lon=C[0],
        moved_C_lat=C[1],
        moved_F_lon=F[0],
        moved_F_lat=F[1],
        chart_from_C_m=None if polar else distance(point(name), Q),
        moved_C_m=distance(point(name), C),
        moved_F_m=distance(point(name, "frechet"), F),
        boundary_order=order,
        inner_order=inside,
        panel_m=spacing,
        **diag,
    )


def pair(row, prefix):
    return [row[prefix + "_lon"], row[prefix + "_lat"]]


def displacement(p, q):
    if p[0] is None or q[0] is None:
        return None
    return distance(p, q)


def analyse(name, threads):
    ll, idx = vertices(name)
    margins, info = geometry(ll, idx, name)
    chunk = 25000
    jobs = [(ll[j : j + chunk + 1], idx[j : j + chunk + 1]) for j in range(0, len(idx) - 1, chunk)]
    low, high = (2, 3) if name == "Antarctica" else (3, 5)
    results = []
    with ThreadPoolExecutor(max_workers=threads) as pool:
        for pole in POLES:
            coarse = trial(name, pole, jobs, pool, low, 10, 5000, False)
            fine = trial(name, pole, jobs, pool, high, 16, 2500, True)
            if pole == NATIVE:
                Q = pair(fine, "chart")
            fine.update(
                info,
                halfspace_margin=margins.get(pole),
                chart_Q_m=displacement(Q, pair(fine, "chart")),
                moved_Q_m=displacement(Q, pair(fine, "moved_Q")),
                coarse_order=low,
            )
            changes = []
            for prefix in ("chart", "moved_Q", "moved_C", "moved_F"):
                p, q = pair(coarse, prefix), pair(fine, prefix)
                if p[0] is None:
                    p[0] = q[0] = 0.0  # compare latitudes along a meridian only
                error = distance(p, q)
                fine[prefix + "_refinement_m"] = error
                changes.append(error)
            print(
                name,
                pole,
                "change %",
                fine["change_percent"],
                "chart Q, moved Q, C, F (m)",
                fine["chart_Q_m"],
                fine["moved_Q_m"],
                fine["moved_C_m"],
                fine["moved_F_m"],
                "refinement (m)",
                max(changes),
                flush=True,
            )
            assert max(changes) < 0.0001, (name, pole, changes)
            results.append(fine)
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("threads", type=int, nargs="?", default=6)
    parser.add_argument(
        "--region", choices=AREAS, help="run one region and store a partial result in build/"
    )
    args = parser.parse_args()
    os.environ["OMP_NUM_THREADS"] = str(args.threads)
    rows = []
    for label in [args.region] if args.region else AREAS:
        rows.extend(analyse(label, args.threads))
    target = "poles.csv" if not args.region else BUILD / (args.region.lower() + "_poles.csv")
    keys = dict.fromkeys(k for row in rows for k in row)
    write_rows(target, [dict(keys, **row) for row in rows])


if __name__ == "__main__":
    main()
