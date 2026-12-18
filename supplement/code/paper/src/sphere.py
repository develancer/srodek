"""Read the GRS80 latitudes and longitudes on a sphere of radius 6371 km.

The continuous image of every original edge is traced by the outward normal.
Use spherical area throughout. Recompute C, F and Q in each frame, returning
points in the original coordinates and surface distances on this sphere.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
from functools import partial

import numpy as np
from rotate import NATIVE, POLES, back, boundary, rotation
from surface import AREAS, BUILD, angles, frame, point, rule, vertices, write_rows

RADIUS = 6371000.0


def distance(p, q):
    """Great-circle arc length, with a meridian minimum for a parallel."""
    if p[0] is None or q[0] is None:
        return RADIUS * abs(np.radians(q[1] - p[1]))
    a, b = frame(*p)[2], frame(*q)[2]
    return RADIUS * np.arctan2(np.linalg.norm(np.cross(a, b)), a @ b)


def trace(job, along, spacing):
    # Store each point with its tangent times the boundary quadrature weight.
    return tuple(np.vstack(batch) for batch in zip(*boundary(*job, along, spacing), strict=True))


def moments(chunk, U, origin, base, polar):
    """Clockwise contour integrals on the unit sphere."""
    n, dn = chunk
    p, dp = n @ U.T, dn @ U.T
    x, y, z = p.T
    dx, dy = dp[:, :2].T
    c = np.hypot(x, y)
    lat = np.arctan2(z, c)
    dl = (x * dy - y * dx) / c**2
    # Primitives of cos(phi) and phi cos(phi), measured from base.
    band = z - np.sin(base)
    area = np.sum(dl * band)
    phi = np.sum(dl * (lat * z + c - base * np.sin(base) - np.cos(base)))
    lam = 0.0 if polar else np.sum(dl * band * np.arctan2(y, x))
    # Translating the origin of the vector area integral by a constant is
    # exact on closed contours and reduces cancellation for a small region.
    mass = -0.5 * np.cross(p - origin, dp).sum(axis=0, dtype=np.longdouble)
    return np.array([area, lam, phi, *mass])


def sectors(chunk, U, tangent):
    """Signed area, first geodesic moment and Hessian about a trial point.

    At arc distance r the transverse geodesic scale is cos r and the
    reduced length is sin r, in units of the radius. All radial integrals
    for the intrinsic mean are then elementary.
    """
    n, dn = chunk
    east, north, centre = tangent
    axes = np.stack((east, north, centre)) @ U
    x, y, z = (n @ axes.T).T
    dx, dy = (dn @ axes[:2].T).T
    assert np.min(z) > 0.0
    s = np.hypot(x, y)
    r = np.arctan2(s, z)
    inv = np.divide(1, s, out=np.zeros_like(s), where=s > 0)
    u, v = x * inv, y * inv
    da = (v * dx - u * dy) * inv
    area = s * s / (1 + z)  # 1 - cos r
    first = (s - r * z) * da
    transverse = r * s - area
    base = transverse @ da
    delta = (area - transverse) * da
    return np.array(
        [
            area @ da,
            first @ u,
            first @ v,
            base + delta @ (u * u),
            delta @ (u * v),
            base + delta @ (v * v),
        ]
    )


def total(pool, fn, chunks):
    return np.sum(list(pool.map(fn, chunks)), axis=0, dtype=np.longdouble).astype(float)


def compute(name, pole, chunks, pool):
    U = rotation(name, pole)
    polar = pole == NATIVE and name == "Antarctica"
    origin = U @ frame(*point(name))[2]
    base = -np.pi / 2 if polar else np.radians(angles(origin)[1])
    summary = total(pool, partial(moments, U=U, origin=origin, base=base, polar=polar), chunks)
    area = summary[0]
    assert 0 < area < 2 * np.pi
    q = np.degrees(summary[1:3] / area)
    Q = [None, q[1]] if polar else back(U, q)
    C = angles(summary[3:])
    F = C.copy()
    for iteration in range(10):
        tangent = frame(*F)
        a, x, y, xx, xy, yy = total(pool, partial(sectors, U=U, tangent=tangent), chunks)
        assert abs(a / area - 1) < 1e-10
        assert xx > 0 and xx * yy > xy**2
        step = np.linalg.solve([[xx, xy], [xy, yy]], [x, y])
        length = np.linalg.norm(step)
        residual = RADIUS * np.hypot(x, y) / area
        if RADIUS * length < 1e-8:
            break
        east, north, normal = tangent
        direction = (step[0] * east + step[1] * north) / length
        F = angles(np.cos(length) * normal + np.sin(length) * direction)
    else:
        raise ArithmeticError("Spherical mean failed to converge")
    return dict(
        region=name,
        pole=pole,
        radius_m=RADIUS,
        area_m2=area * RADIUS**2,
        **{
            f"{code}_{component}": value
            for code, p in (("C", back(U, C)), ("F", back(U, F)), ("Q", Q))
            for component, value in zip(("lon", "lat"), p, strict=True)
        },
        steps=iteration,
        residual_m=residual,
        area_rel_error=abs(a / area - 1),
    )


def pair(row, which):
    return row[which + "_lon"], row[which + "_lat"]


def analyse(name, threads):
    ll, idx = vertices(name)
    chunk = 25000
    jobs = [(ll[j : j + chunk + 1], idx[j : j + chunk + 1]) for j in range(0, len(idx) - 1, chunk)]
    low, high = (2, 3) if name == "Antarctica" else (3, 5)
    results = []
    with ThreadPoolExecutor(max_workers=threads) as pool:
        for order, spacing in [(low, 5000), (high, 2500)]:
            tracer = partial(trace, along=rule(order), spacing=spacing)
            chunks = list(pool.map(tracer, jobs))
            results.append({pole: compute(name, pole, chunks, pool) for pole in POLES})
            del chunks
    coarse, fine = results
    native = fine[NATIVE]
    for pole, row in fine.items():
        assert abs(row["area_m2"] / native["area_m2"] - 1) < 1e-10
        row.update(boundary_order=high, panel_m=2500, coarse_order=low)
        for key in "CFQ":
            change = distance(pair(row, key), pair(coarse[pole], key))
            shift = distance(pair(native, key), pair(row, key))
            assert change < 1e-5 and (key == "Q" or shift < 1e-5)
            row[key + "_refinement_m"] = change
            row[key + "_shift_m"] = (
                shift if not (pole == NATIVE and key == "Q" and name == "Antarctica") else None
            )
        print(
            name,
            pole,
            "sphere shifts C F Q (m)",
            *(row[k + "_shift_m"] for k in "CFQ"),
            "residual (m)",
            row["residual_m"],
            flush=True,
        )
    return list(fine.values())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("threads", type=int, nargs="?", default=6)
    parser.add_argument("--region", choices=AREAS)
    args = parser.parse_args()
    rows = []
    for label in [args.region] if args.region else AREAS:
        rows.extend(analyse(label, args.threads))
    target = "sphere.csv" if not args.region else BUILD / (args.region.lower() + "_sphere.csv")
    write_rows(target, rows)
