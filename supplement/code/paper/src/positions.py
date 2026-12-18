"""Assemble the coordinates in the article, preserving undefined longitude."""

import csv
import sys

import numpy as np
from rotate import NATIVE, OBLIQUE
from surface import AREAS, DATA, ROOT, distance, offsets, point, write_rows

sys.path.insert(0, str(ROOT / "review"))
import compare as pl


def poland():
    g = pl.data(2018)[0]
    C, Q, _h, m = pl.continuous(g, "geodesic")
    assert distance(C, point("Poland")) < 1.0e-5
    print(
        "2018 published to C, F (m)",
        distance(pl.OLD, C),
        distance(pl.OLD, point("Poland", "frechet")),
    )
    print("Second-order east,north (m)", pl.taylor(m), "direct", pl.en(Q, C))
    print("Minimum latitude gap, m", distance(C, [C[0], Q[1]]))
    print("Historical Albers projection")
    ref = pl.continuous(g, pl.ALBERS)[0]
    print("Albers limit", ref, distance(ref, C))
    saved = (DATA / "legacy_1000.txt").read_text().split()
    assert len(saved) == 7 and int(saved[0]) == 1000
    old = np.array(saved[2:4][::-1], float)
    print(
        "grid -> C, F, limit",
        distance(old, C),
        distance(old, point("Poland", "frechet")),
        distance(old, ref),
    )
    print(
        "old published -> C, Q25, Q26 (m)",
        distance(pl.OLD, C),
        distance(pl.OLD, pl.P25["B"]),
        distance(pl.OLD, pl.P26["B"]),
    )
    print("older and continuous angular", distance(Q, pl.P25["B"]), distance(Q, pl.P26["B"]))
    p = pl.data(2024, "B")[0]
    b = pl.planar(p, pl.MAPPINGS[2180])
    a = pl.planar(pl.data(2024, "A")[0], pl.MAPPINGS[2180])
    print(
        "PL-1992 24A,24B",
        a,
        b,
        distance(a, b),
        distance(b, [19 + 25 / 60 + 17.4 / 3600, 52 + 7 / 60 + 26 / 3600]),
    )
    return Q, {"G1000": old, "Limit": ref, "N18": pl.OLD, "P25": pl.P25["B"], "B26": pl.P26["B"]}


def location(row, key):
    x = row[key + "_lon"]
    return [float(x) if x else None, float(row[key + "_lat"])]


def assemble(name, records):
    C, F = point(name), point(name, "frechet")
    Q = location(records[NATIVE], "chart")
    test = records[OBLIQUE]
    T = location(test, "chart")
    series = {"C": C, "F": F, "Q": Q, "T": T}
    for key in ("Q", "C", "F"):
        series[key + "_relocated"] = location(test, "moved_" + key)
    if name == "Poland":
        ref, extra = poland()
        assert distance(ref, Q) < 1e-5
        series.update(extra)
    print(name, "C to Q parallel (m)", distance(C, [C[0], Q[1]]))
    for i in [100, 250]:
        with (DATA / f"{name.lower()}_grid_{i}.csv").open() as f:
            a = list(csv.DictReader(f))[-1]
        series[f"grid_{i}"] = [float(a["lon"]), float(a["lat"])]
    print(name, "difference of grid limits", distance(series["grid_250"], series["grid_100"]))
    for label, q in series.items():
        valid = q[0] is not None
        east, north, dist = offsets(C, q) if valid else (None, None, None)
        yield {
            "region": name,
            "method": label,
            "lat": q[1],
            "lon": q[0],
            "east_C_m": east,
            "north_C_m": north,
            "from_C_m": dist,
            "from_F_m": distance(F, q) if valid else None,
            "from_Q_m": distance(Q, q) if valid and Q[0] is not None else None,
            "from_Q_parallel_m": distance([q[0], Q[1]], q) if valid else None,
        }


def pole_summary(name, records, sphere):
    Q = location(records[NATIVE], "chart")

    def shift(q):
        if Q[0] is None:  # nearest point of the original parallel
            return distance([q[0], Q[1]], q)
        return distance(Q, q)

    r = records[OBLIQUE]
    return {
        "region": name,
        "pole": OBLIQUE,
        "change_percent": r["change_percent"],
        "comparison": "minimum to parallel" if Q[0] is None else "point to point",
        "chart_Q_m": shift(location(r, "chart")),
        "moved_Q_m": shift(location(r, "moved_Q")),
        "moved_C_m": r["moved_C_m"],
        "moved_F_m": r["moved_F_m"],
        "sphere_Q_m": sphere["Q_shift_m"],
    }


if __name__ == "__main__":
    with (DATA / "poles.csv").open() as f:
        data = list(csv.DictReader(f))
    with (DATA / "sphere.csv").open() as f:
        sphere = {r["region"]: r for r in csv.DictReader(f) if r["pole"] == OBLIQUE}
    rows, shifts = [], []
    for name in AREAS:
        records = {r["pole"]: r for r in data if r["region"] == name}
        rows.extend(assemble(name, records))
        shifts.append(pole_summary(name, records, sphere[name]))
    write_rows("centres.csv", rows)
    write_rows("shifts.csv", shifts)
