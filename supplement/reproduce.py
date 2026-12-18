#!/usr/bin/env python3
"""Reproduce the article tables, figures, pole experiments and numerical checks.
Run from the repository or the portable supplement. See README.md for requirements.
"""

import argparse
import csv
import math
import os
import shlex
import shutil
import subprocess
import sys
import tempfile
from hashlib import sha256
from pathlib import Path
from urllib.error import URLError
from urllib.request import urlopen

PACKAGE = Path(__file__).resolve().parent
SOURCES = PACKAGE / "data"
REFERENCE = PACKAGE / "records"
ENGINE = PACKAGE.parent if (PACKAGE.parent / "srodek.cpp").is_file() else PACKAGE / "upstream"
ROOT = PACKAGE / "work"
DATA = ROOT / "paper/data"
REVIEW = ROOT / "review"
PYTHON = sys.executable


def run(*cmd, save=None, cwd=None):
    cmd = list(map(str, cmd))
    print(" ".join(cmd), flush=True)
    if save:
        dest = Path(save)
        dest.parent.mkdir(parents=True, exist_ok=True)
        with dest.open("w") as stream:
            subprocess.run(cmd, check=True, stdout=stream, cwd=cwd)
    else:
        subprocess.run(cmd, check=True, cwd=cwd)


def python(name, *args, **kwargs):
    run(PYTHON, name, *args, **kwargs)


def hashes(manifest, directory, *, poland_only=False):
    for line in manifest.read_text(encoding="utf-8").splitlines():
        target, rel = line.split("  ", 1)
        if poland_only and rel.startswith(("review/antarctica/", "review/russia/")):
            continue
        file = directory / rel
        if not file.is_file() or sha256(file.read_bytes()).hexdigest() != target:
            raise ValueError(f"Check version or processing of {file}")
    suffix = " (Poland only)" if poland_only else ""
    print(f"Verified {manifest.name}{suffix}", flush=True)


def read(file):
    with open(file, encoding="utf-8") as f:
        return list(csv.DictReader(f))


def distance_bounds(source, destination, prefix="", *, parallel=False, sphere=False):
    """Bound ellipsoidal distance using only normal directions and S2's curvature bounds."""
    a, f = 6378137.0, 1 / 298.257222101
    p = math.radians(float(source["lat"]))
    q = math.radians(float(destination[prefix + "lat"]))
    # The minimum from the target to a parallel occurs on the target's meridian.
    dl = (
        0.0 if parallel else math.radians(float(destination[prefix + "lon"]) - float(source["lon"]))
    )
    h = math.sin((q - p) / 2) ** 2 + math.cos(p) * math.cos(q) * math.sin(dl / 2) ** 2
    angle = 2 * math.asin(math.sqrt(h))
    if sphere:
        return angle * 6371000.0, angle * 6371000.0
    return angle * a * (1 - f) ** 2, angle * a / (1 - f)


def check_table_one(folder):
    """Test the actual printed columns, including the near-half-millimetre case."""
    rows = read(folder / "grid_values.csv")
    shown = [
        (
            r["projection"],
            float(r["step_degree"]),
            f"{float(r['error_Q_mm']):.1f}",
            f"{float(r['error_C_mm']):.1f}",
            f"{float(r['separation_m']):.3f}",
        )
        for r in rows
        if r["projection"] != "PL-LAEA"
    ]
    assert shown == [
        ("Local-GK", 0.020, "22.4", "6.6", "3264.988"),
        ("Local-GK", 0.010, "6.5", "2.5", "3264.999"),
        ("Local-GK", 0.005, "2.0", "1.0", "3265.001"),
        ("Integral", 0, "0.0", "0.0", "3265.002"),
    ], ("Article Table 1", shown)


def check_records(folder):
    """Check central claims directly from the CSVs, without additional libraries."""
    check_table_one(folder)
    sites = {(r["region"], r["method"]): r for r in read(folder / "centres.csv")}
    published = sites["Poland", "N18"]
    gap = next(r for r in read(folder / "geometric.csv") if r["name"] == "Poland 2018")
    distances = [float(gap["shift_m"]), float(published["from_C_m"]), float(published["from_F_m"])]
    c0, f0 = sites["Poland", "C"], sites["Poland", "F"]
    for (p, q), metres in zip(((c0, f0), (c0, published), (f0, published)), distances, strict=True):
        low, high = distance_bounds(p, q)
        # Allow 20 micrometres for rounding of printed coordinates.
        assert low - 2e-5 <= metres <= high + 2e-5 < 0.5
    assert abs(float(sites["Poland", "F"]["from_C_m"]) - distances[0]) < 1e-5
    assert [round(x, 3) for x in distances] == [0.358, 0.121, 0.239]
    # Each coordinate of each solution is within one unit of the last
    # published place. That statement does not require identical rounding.
    for coord, dms in (("lat", (52, 11, 27.95)), ("lon", (19, 21, 19.46))):
        deg, minute, second = dms
        baseline = deg + minute / 60 + second / 3600
        assert abs(float(published[coord]) - baseline) < 1e-12
        for site in (c0, f0):
            assert abs(float(site[coord]) - baseline) * 3600 < 0.01
    assert round((float(c0["lat"]) - float(f0["lat"])) * 3600, 5) == 0.01148
    for site, latitude_seconds in ((c0, 27.95), (f0, 27.94)):
        assert round(float(site["lat"]) * 3600 % 60, 2) == latitude_seconds
        assert round(float(site["lon"]) * 3600 % 60, 2) == 19.46
    grid = (folder / "legacy_1000.txt").read_text().split()
    assert len(grid) == 7 and grid[0] == "1000"
    assert [float(v) for v in grid[2:4]] == [
        float(sites["Poland", "G1000"][k]) for k in ("lat", "lon")
    ]
    # Bound the grid-to-integral distance even in the standard-library-only run.
    low, high = distance_bounds(sites["Poland", "G1000"], sites["Poland", "Limit"])
    assert 0 < low <= high < 0.00002, ("Albers grid to limit (m)", low, high)
    if folder == REFERENCE:
        assert round(1000 * low, 3) == round(1000 * high, 3) == 0.016
    print(
        "Poland, C to F and the published position to C and F (m):",
        " ".join(f"{d:.3f}" for d in distances),
    )

    # The shortest path from C to the Antarctic Q parallel follows a
    # meridian. Integrate M dφ directly as a check on the inverse geodesic.
    c, q = (sites["Antarctica", key] for key in "CQ")
    p0, p1 = (math.radians(float(site["lat"])) for site in (c, q))
    f = 1 / 298.257222101
    e2 = f * (2 - f)

    def meridional_radius(lat):
        return 6378137.0 * (1 - e2) / (1 - e2 * math.sin(lat) ** 2) ** 1.5

    n = 64
    step = (p1 - p0) / n
    interior = math.fsum(
        (4 if i % 2 else 2) * meridional_radius(p0 + i * step) for i in range(1, n)
    )
    arc = step * (meridional_radius(p0) + interior + meridional_radius(p1)) / 3
    assert abs(arc - float(c["from_Q_parallel_m"])) < 2e-5
    assert math.floor(arc) == 1040752 and round(arc, 3) == 1040752.882

    trials = read(folder / "shifts.csv")
    poles = {(r["region"], r["pole"]): r for r in read(folder / "poles.csv")}
    names = {"Poland", "Russia", "Antarctica"}
    keys = {(m, "Jerusalem") for m in names}
    assert len(trials) == 3 and {(r["region"], r["pole"]) for r in trials} == keys
    sphere = {(r["region"], r["pole"]): r for r in read(folder / "sphere.csv")}
    assert set(poles) == set(sphere) == keys | {(m, "Geographic") for m in names}
    # S7 refines the boundary on both surfaces. Only the ellipsoidal
    # calculation uses numerical quadrature along a meridian.
    for key, ellipsoid in poles.items():
        orders = (2, 3) if key[0] == "Antarctica" else (3, 5)
        assert int(ellipsoid["inner_order"]) == 16
        for record in (ellipsoid, sphere[key]):
            assert (int(record["coarse_order"]), int(record["boundary_order"])) == orders
            assert int(record["panel_m"]) == 2500
            assert max(float(v) for k, v in record.items() if k.endswith("_refinement_m")) < 1e-6
    for name in names:
        q = sites[name, "Q"]
        assert bool(q["lon"]) == bool(q["from_C_m"]) == (name != "Antarctica")
    for row in trials:
        name, city = row["region"], row["pole"]
        result = poles[name, city]
        assert float(result["halfspace_margin"]) > 0.172
        assert (float(result["pole_lat"]), float(result["pole_lon"])) == (31.78, 35.22)
        delta = 100 * (float(result["moved_area_m2"]) / float(result["area_m2"]) - 1)
        assert abs(delta - float(row["change_percent"])) < 1e-10
        for key in ("chart_Q", "moved_Q", "moved_C", "moved_F"):
            kind = key[-1]
            prefix = "chart_" if key == "chart_Q" else key + "_"
            low, high = distance_bounds(
                sites[name, kind], result, prefix, parallel=name == "Antarctica" and kind == "Q"
            )
            assert low <= float(row[key + "_m"]) <= high
        if name == "Antarctica":
            assert row["comparison"] == "minimum to parallel"
            assert not result["chart_Q_m"] and not result["moved_Q_m"]
        else:
            assert row["comparison"] == "point to point"
            for key in ("chart_Q_m", "moved_Q_m"):
                assert math.isclose(float(row[key]), float(result[key]))

        original = sphere[name, "Geographic"]
        returned = sphere[name, city]
        assert float(returned["radius_m"]) == float(original["radius_m"]) == 6371000
        assert abs(float(returned["area_m2"]) / float(original["area_m2"]) - 1) < 1e-10
        for label in "CFQ":
            prefix = label + "_"
            origin = {k: original[prefix + k] for k in ("lat", "lon")}
            bound = name == "Antarctica" and label == "Q"
            assert bool(origin["lon"]) != bound
            arc, _ = distance_bounds(origin, returned, prefix, parallel=bound, sphere=True)
            assert abs(arc - float(returned[prefix + "shift_m"])) < 1e-6
            if label == "Q":
                assert abs(arc - float(row["sphere_Q_m"])) < 1e-6
            else:
                assert arc < 1e-6
            for record in (original, returned):
                assert float(record["residual_m"]) < 1e-7
    checks = read(folder / "poles_check.csv")
    assert len(checks) == 6 and {(r["region"], r["pole"]) for r in checks} == set(poles)
    for check in checks:
        assert abs(float(check["relative_area_error"])) < 2e-13
        for k, v in check.items():
            if k.endswith("_m"):
                # The C++ reference positions include rounding to ten decimal places.
                tolerance = 1e-6 if k.endswith("Q_check_m") else 5e-6
                assert abs(float(v)) < tolerance, (check["region"], k, v)
    print(
        "Confirmed the Jerusalem example on GRS80 and the sphere, including the Antarctic bounds."
    )


def check_poland(folder):
    """Check Table 4, the signed offsets in S8 and the comparisons in S9."""
    records = read(folder / "poland_centres.csv")
    sites = {(r["year"], r["extent"], r["method"]): r for r in records}
    assert len(sites) == len(records) == 12

    def check(a, b, field):
        def ll(row):
            return {"lat": row["latitude_deg"], "lon": row["longitude_deg"]}

        low, high = distance_bounds(ll(a), ll(b))
        assert low - 2e-5 <= float(b[field]) <= high + 2e-5

    for extent, gap, movement in [
        ("Full", 0.358, 0.09),
        ("Administrative", 0.386, 1065),
        ("Land", 0.279, 6.56),
    ]:
        for year in ("2018", "2026"):
            c, f = (sites[year, extent, method] for method in "CF")
            check(c, f, "CF_m")
            assert c["CF_m"] == f["CF_m"] and c["district_id"] == f["district_id"]
            assert c["area_km2"] == f["area_km2"]
            for row in (c, f):
                method = row["method"]
                check(sites["2018", extent, method], row, "from_2018_m")
                check(sites[year, "Full", method], row, "from_full_m")
                if year == "2026":
                    assert round(float(row["CF_m"]), 3) == gap
                    assert round(float(row["from_2018_m"]), 0 if movement > 100 else 2) == movement
    # The independent S9 command does not run the three-region comparison.
    main = {r["method"]: r for r in read(REFERENCE / "centres.csv") if r["region"] == "Poland"}
    for method in "CF":
        r = sites["2018", "Full", method]
        for k, field in (("lat", "latitude_deg"), ("lon", "longitude_deg")):
            assert abs(float(main[method][k]) - float(r[field])) < 1e-8
    # Compare each result with the printed Nowa Wieś pair before rounding.
    # The last two columns check separately what a reader would see in DMS.
    for year, method, offsets, seconds in [
        ("2018", "C", (+0.00377, -0.00175), (27.95, 19.46)),
        ("2018", "F", (-0.00771, +0.00083), (27.94, 19.46)),
        ("2026", "C", (+0.00391, -0.00648), (27.95, 19.45)),
        ("2026", "F", (-0.00757, -0.00390), (27.94, 19.46)),
    ]:
        site = sites[year, "Full", method]
        for i, (k, field) in enumerate((("lat", "latitude_deg"), ("lon", "longitude_deg"))):
            angle = float(site[field])
            delta = (angle - float(main["N18"][k])) * 3600
            assert abs(delta) < 0.01 and round(delta, 5) == offsets[i], (year, method, k, delta)
            assert round(angle * 3600 % 60, 2) == seconds[i]
    tests = read(folder / "poland_controls.csv")
    assert len(tests) == 4
    for row in tests:
        check(sites["2026", "Land", row["method"]], row, "from_land_m")
        delta = float(row["from_land_m"])
        if row["variant"] == "national base":
            assert delta < 0.001
        else:
            assert row["variant"] == "older water polygons" and round(delta, 2) == 6.42
    print("Verified the 12 Polish positions in S9 and both checks on the marine boundaries.")


def poland():
    """Recompute S9 from the two shapefiles prepared from the dated layers."""
    from pyproj import Geod

    python("review/poland.py", "upstream/srodek", "poland", DATA)
    earth = Geod(ellps="GRS80")
    for name in ("poland_centres.csv", "poland_controls.csv"):
        for t, r in zip(read(REFERENCE / name), read(DATA / name), strict=True):
            for field in t:
                if field.endswith("_deg"):
                    continue
                if field.endswith(("_m", "_km2")):
                    tol = 0.000002 if field == "area_km2" else 0.0001
                    assert abs(float(t[field]) - float(r[field])) < tol, (field, t, r)
                else:
                    assert t[field] == r[field]
            coords = [float(p[k]) for p in (t, r) for k in ("longitude_deg", "latitude_deg")]
            assert earth.inv(*coords)[2] < 0.0001, (name, t, r)
    check_poland(DATA)

    # S9 uses the same cadastral map for both dates. Keep the change of
    # boundary convention separate from the distance between editions.
    def coords_of(row):
        return float(row["longitude_deg"]), float(row["latitude_deg"])

    sites = {
        (r["year"], r["extent"], r["method"]): coords_of(r)
        for r in read(DATA / "poland_centres.csv")
    }
    # The January article in Delta (2018, p. 16) predates the August PRG baseline.
    delta = (19.4236714, 52.1143385)
    gap = earth.inv(*delta, *sites["2018", "Administrative", "C"])[2]
    assert round(gap, 2) == 19.84
    print(f"Delta to the August 2018 administrative C {gap:.6f} m")
    nowa = next(r for r in read(REFERENCE / "centres.csv") if r["method"] == "N18")
    for method, expected in (("C", 0.173), ("F", 0.245)):
        base = (float(nowa["lon"]), float(nowa["lat"]))
        offset = earth.inv(*base, *sites["2026", "Full", method])[2]
        assert round(offset, 3) == expected
        start, end = (sites[y, "Administrative", method] for y in ("2018", "2026"))
        azimuth, _, length = earth.inv(*start, *end)
        assert round(azimuth, 1) == -9.2
        print(
            f"{method}, 2026 full to published Nowa Wieś {offset:.6f} m, "
            f"administrative change {length:.3f} m at {azimuth:.3f}°"
        )
    for row in read(DATA / "poland_controls.csv"):
        if row["variant"] == "older water polygons":
            earlier = sites["2018", "Land", row["method"]]
            remaining = earth.inv(*earlier, *coords_of(row))[2]
            assert round(remaining, 3) == 0.151
            print(f"{row['method']}, older water polygons to 2018 land {remaining:.6f} m")
    python("review/poland_gis.py", DATA)


def external_pack(row):
    """Verify both cached and newly retrieved originals before processing."""
    dest = ROOT / row["path"]

    def verify(path):
        if (
            path.stat().st_size != int(row["bytes"])
            or sha256(path.read_bytes()).hexdigest() != row["sha256"]
        ):
            raise ValueError(
                f"Unexpected {row['dataset']} file. Place the version with SHA-256 "
                f"{row['sha256']} at {dest}."
            )

    if dest.exists():
        verify(dest)
    else:
        dest.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=dest.parent) as temp:
            path = Path(temp) / dest.name
            try:
                with urlopen(row["url"], timeout=180) as src, path.open("wb") as out:
                    shutil.copyfileobj(src, out)
            except URLError as exc:
                raise RuntimeError(
                    f"Cannot download {row['dataset']} from {row['url']}. "
                    f"See data/README.md and place the file with SHA-256 "
                    f"{row['sha256']} at {dest}."
                ) from exc
            verify(path)
            path.replace(dest)
    print("Verified", row["dataset"], flush=True)


def inputs(poland_only):
    # Keep the original paths expected by the reconstruction scripts.
    poland = SOURCES / "poland"
    original = ROOT / "audit/data"
    original.mkdir(parents=True, exist_ok=True)
    for ext in (".shp", ".shx", ".prj", ".dbf"):
        shutil.copy(poland / "2018" / ("Państwo" + ext), original)
    for year in ("2024", "2025"):
        shutil.copytree(poland / year, REVIEW / "sources" / year, dirs_exist_ok=True)
    python("review/poland_inputs.py", poland, "poland")
    if poland_only:
        hashes(REFERENCE / "inputs.sha256", ROOT, poland_only=True)
        return

    for row in read(SOURCES / "external.csv"):
        external_pack(row)
    for folder, files, code in [
        ("antarctica", ("all", "land"), "coast"),
        ("russia", ("2026", "2020"), "boundary"),
    ]:
        if not all(
            (REVIEW / folder / "work" / (f + ext)).is_file()
            for f in files
            for ext in (".shp", ".shx", ".dbf", ".prj")
        ):
            python(f"review/{folder}/{code}.py")
    hashes(REFERENCE / "inputs.sha256", ROOT)


def check_albers_limit(point, limit):
    from pyproj import Geod

    def ll(p):
        return float(p["lon"]), float(p["lat"])

    gap_mm = 1000 * Geod(ellps="GRS80").inv(*ll(point), *ll(limit))[2]
    if not 0 < gap_mm < 0.02:
        raise ValueError(f"Albers grid to continuous Albers result: {gap_mm:.6f} mm")
    print(f"Albers grid to continuous Albers result: {gap_mm:.6f} mm")


def legacy(exe):
    # Release 2018.1 opens data/Państwo.shp in PL-1992 relative to its working
    # directory. inputs() has already put the original files in work/audit/data.
    dest = DATA / "legacy_1000.txt"
    run(exe, "1000", cwd=ROOT / "audit", save=dest)
    before = (REFERENCE / dest.name).read_text(encoding="utf-8").split()
    after = dest.read_text(encoding="utf-8").split()
    if len(after) != 7 or after[:2] != before[:2] or after[4:] != before[4:]:
        raise ValueError("Check the seven columns from release 2018.1.")
    limit = next(r for r in read(REFERENCE / "centres.csv") if r["method"] == "Limit")
    check_albers_limit({"lat": after[2], "lon": after[3]}, limit)


def grids():
    for name, file in (("compare", "results"), ("checks", "checks"), ("grid", "grids")):
        python("review/" + name + ".py", save=REVIEW / (file + ".txt"))
    python("paper/src/grid_values.py")
    for r, v in zip(
        read(DATA / "grid_values.csv"), read(REFERENCE / "grid_values.csv"), strict=True
    ):
        for field in ("projection", "step_degree", "full_cells", "border_pieces"):
            assert r[field] == v[field], (field, r, v)
        for field in ("error_C_mm", "error_Q_mm", "from_publication_mm", "separation_m"):
            tol = 0.00001 if field == "separation_m" else 0.01  # 0.01 mm
            assert abs(float(r[field]) - float(v[field])) < tol, (field, r, v)
    check_table_one(DATA)


def prepare():
    # Keep data acquisition, binaries and fresh results in one scratch tree.
    # Work in a copy to leave the installed calculator alone.
    ROOT.mkdir(exist_ok=True)
    for f in (PACKAGE / "code").rglob("*"):
        if f.is_file() and f.suffix in (".py", ".cpp"):
            dest = ROOT / f.relative_to(PACKAGE / "code")
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(f, dest)
    dest = ROOT / "upstream"
    dest.mkdir(exist_ok=True)
    for line in (REFERENCE / "engine.sha256").read_text().splitlines():
        target, rel = line.split("  ", 1)
        file = ENGINE / rel
        if sha256(file.read_bytes()).hexdigest() != target:
            print("Using a different revision of", file, flush=True)
        shutil.copyfile(file, dest / rel)
    os.chdir(ROOT)


def compile_transport(serial):
    # transport.cpp includes the calculator's solver without its shapefile CLI.
    (ROOT / "paper/build").mkdir(parents=True, exist_ok=True)
    flags = [] if serial else ["-fopenmp"]
    run(
        *shlex.split(os.environ.get("CXX", "c++")),
        "-std=c++11",
        "-O3",
        *flags,
        "-Iupstream",
        "paper/src/transport.cpp",
        "-lGeographicLib",
        "-o",
        "paper/build/transport",
    )


def compare_centres():
    from pyproj import Geod

    earth = Geod(ellps="GRS80")
    old = read(REFERENCE / "centres.csv")
    actual = read(DATA / "centres.csv")
    poland_sites = {r["method"]: r for r in actual if r["region"] == "Poland"}
    check_albers_limit(poland_sites["G1000"], poland_sites["Limit"])

    def polish_distance(first, second):
        x, y = poland_sites[first], poland_sites[second]
        return earth.inv(float(x["lon"]), float(x["lat"]), float(y["lon"]), float(y["lat"]))[2]

    assert round(polish_distance("P25", "B26"), 3) == 149.611
    assert round(polish_distance("P25", "N18"), 3) == 3387.261
    assert round(polish_distance("B26", "N18"), 3) == 3264.836
    # S7 compares lengths from Q separately from the distance between endpoints.
    via_axes = polish_distance("Q", "T")
    via_relocation = polish_distance("Q", "Q_relocated")
    assert round(via_axes - via_relocation, 2) == 86.80
    assert round(polish_distance("T", "Q_relocated"), 2) == 99.85
    differences = []
    for a, b in zip(old, actual, strict=True):
        assert (a["region"], a["method"]) == (b["region"], b["method"])
        if not a["lon"]:
            assert a["region"] == "Antarctica" and a["method"] == "Q"
            assert not b["lon"] and not b["from_C_m"]
        residual = earth.inv(
            float(a["lon"] or 0), float(a["lat"]), float(b["lon"] or 0), float(b["lat"])
        )[2]
        differences.append(residual)
        assert residual < 0.002, (b["region"], b["method"], residual)
    print(
        f"Maximum difference for {len(actual)} centres and comparison positions "
        f"{max(differences):.8f} m (latitude only for the Antarctic angular mean)."
    )
    for key in ("poland", "antarctica", "russia"):
        row = read(DATA / (key + "_objective.csv"))[-1]
        target = read(REFERENCE / (key + "_objective.csv"))[-1]
        for field in ("cubic_length_m", "rms_C_m", "rms_F_m", "rms_Q_m", "rms_T_m"):
            if key == "antarctica" and field == "rms_Q_m":
                assert field not in row
                continue
            assert abs(float(target[field]) - float(row[field])) < 0.001, (key, field)
    for t, r in zip(read(REFERENCE / "shifts.csv"), read(DATA / "shifts.csv"), strict=True):
        for key in ("region", "pole", "comparison"):
            assert r[key] == t[key]
        for key in ("chart_Q_m", "moved_Q_m", "moved_C_m", "moved_F_m", "sphere_Q_m"):
            assert abs(float(r[key]) - float(t[key])) < 0.001, (key, t, r)
        if r["region"] == "Poland":
            on_sphere = float(r["sphere_Q_m"])
            assert round(via_axes - on_sphere) == 5 and round(on_sphere - via_relocation) == 82
        assert abs(float(r["change_percent"]) - float(t["change_percent"])) < 1e-8

    def pair(row, prefix):
        return float(row[prefix + "_lon"] or 0), float(row[prefix + "_lat"])

    for t, r in zip(read(REFERENCE / "poles.csv"), read(DATA / "poles.csv"), strict=True):
        assert (r["region"], r["pole"]) == (t["region"], t["pole"])
        for prefix in ("chart", "moved_Q", "moved_C", "moved_F"):
            assert bool(t[prefix + "_lon"]) == bool(r[prefix + "_lon"])
            assert earth.inv(*pair(t, prefix), *pair(r, prefix))[2] < 0.001
    sphere = Geod(a=6371000, f=0)
    for t, r in zip(read(REFERENCE / "sphere.csv"), read(DATA / "sphere.csv"), strict=True):
        assert (r["region"], r["pole"]) == (t["region"], t["pole"])
        assert abs(float(t["area_m2"]) / float(r["area_m2"]) - 1) < 1e-10
        for key in "CFQ":
            assert bool(t[key + "_lon"]) == bool(r[key + "_lon"])
            assert sphere.inv(*pair(t, key), *pair(r, key))[2] < 0.001
    check_records(DATA)
    print("All four article tables, both reference surfaces and all Jerusalem results passed.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--threads", type=int, default=6)
    p.add_argument(
        "--poland-only",
        action="store_true",
        help="Repeat S9 offline. Combine with --inputs-only to just prepare the Polish polygons.",
    )
    mode = p.add_mutually_exclusive_group()
    mode.add_argument(
        "--check-records",
        action="store_true",
        help="Verify saved records and central comparisons offline with the Python standard library.",
    )
    mode.add_argument(
        "--inputs-only", action="store_true", help="Prepare and verify the boundary files only."
    )
    mode.add_argument(
        "--legacy-exe",
        type=Path,
        help="Run the MPI program from release 2018.1, also usable with --poland-only.",
    )
    p.add_argument(
        "--serial", action="store_true", help="Compile the modern C++ program without OpenMP."
    )
    a = p.parse_args()
    if not __debug__:
        raise SystemExit("Run without -O so numerical checks are active.")
    hashes(REFERENCE / "snapshot.sha256", PACKAGE)
    hashes(SOURCES / "poland.sha256", SOURCES)
    if a.check_records:
        check_records(REFERENCE)
        check_poland(REFERENCE)
        return
    if a.threads < 1:
        raise SystemExit("Use a positive thread count.")
    os.environ.update(
        OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS=str(a.threads), PYTHONDONTWRITEBYTECODE="1"
    )
    original = a.legacy_exe.resolve() if a.legacy_exe else None
    prepare()
    DATA.mkdir(parents=True, exist_ok=True)
    inputs(a.poland_only)
    if a.inputs_only:
        return
    run("make", "-C", "upstream", "-B", "OPENMP=" + ("0" if a.serial else "1"), "srodek")
    python("upstream/test_srodek.py")
    poland()
    if original:
        legacy(original)
    if a.poland_only:
        return
    compile_transport(a.serial)
    if not original:
        print("Reading the saved 1000 by 1000 calculation. See --legacy-exe for a fresh run.")
        shutil.copyfile(REFERENCE / "legacy_1000.txt", DATA / "legacy_1000.txt")
    for opt in ([], ["--straight"], ["--refine"]):
        python("review/frechet/compare.py", *opt)
    shutil.copyfile("review/frechet/results.csv", DATA / "geometric.csv")
    python("review/frechet/check.py", a.threads, save="review/frechet/checks.txt")
    grids()
    python("paper/src/rotate.py", a.threads)
    python("paper/src/sphere.py", a.threads)
    python("paper/src/verify_rotation.py", a.threads)
    for region in ("Poland", "Antarctica", "Russia"):
        for spacing in (250, 100):
            python("paper/src/grid_check.py", region, spacing)
    python("paper/src/positions.py", save=DATA / "diagnostics.txt")
    python("paper/src/objectives.py", a.threads)
    compare_centres()
    # Regenerate the land tint in Figure 2 from the full-resolution 2018 outline.
    python("paper/src/prepare_land.py", SOURCES / "poland/2018/land.shp")
    if read(DATA / "poland_land_2018.csv") != read(REFERENCE / "poland_land_2018.csv"):
        raise ValueError("Figure 2 land shading differs from the reference.")
    python("paper/src/outlines.py")
    python("paper/src/figures.py")


if __name__ == "__main__":
    main()
