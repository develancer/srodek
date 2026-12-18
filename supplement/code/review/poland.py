"""Recompute the dated comparison in S9, including the two marine-layer checks.

Usage: python poland.py EXECUTABLE OUTLINES_DIRECTORY OUTPUT_DIRECTORY
"""

import csv
import json
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import pyproj
import shapefile
import shapely as sh
from shapely.geometry import shape

GEOD = pyproj.Geod(ellps="GRS80")
EXTENTS = ("Full", "Administrative", "Land")
# GetRegionByXY in GUGiK's ULDK, queried for each of the 12 positions
# on 16 December 2026. All names refer to the same cadastral map.
LOCALITIES = {
    "Full": ("Nowa Wieś", "Kutno", "100206_2.0019"),
    "Administrative": ("Siemieniczki", "Krzyżanów", "100205_2.0027"),
    "Land": ("Goślub", "Piątek", "100406_5.0006"),
    "Administrative 2018": ("Balków", "Piątek", "100406_5.0001"),
}


def distance(a, b):
    return GEOD.inv(*a, *b)[2]


def calculate(exe, shp, i):
    def run(*options):
        proc = subprocess.run(
            [exe, *options, shp, str(i)], check=True, capture_output=True, text=True
        )
        _, area, lat, lon, *_ = proc.stdout.split()
        return (float(lon), float(lat)), float(area), json.loads(proc.stderr or "{}")

    c, area, _ = run()
    coarse, _, _ = run("--frechet")
    f, area2, stats = run("--frechet", "--refine", "--stats")
    assert area == area2 and distance(coarse, f) < 0.00002
    assert stats["area_error_m2"] < 0.1 and stats["residual_m"] < 1e-7
    assert abs(distance(c, f) - stats["shift_m"]) < 0.00002
    with shapefile.Reader(str(shp)) as source:
        g = shape(source.shape(i).__geo_interface__)
    xy_to_ll = pyproj.Transformer.from_crs(
        shp.with_suffix(".prj").read_text(), 4258, always_xy=True
    ).transform
    ll = sh.transform(g, xy_to_ll, interleaved=False)
    assert ll.is_valid
    km2 = GEOD.geometry_area_perimeter(sh.orient_polygons(ll))[0] / 1e6
    assert abs(km2 - area) <= 0.000501
    return {"C": c, "F": f}, km2, stats["shift_m"]


def save(path, rows):
    with path.open("w", encoding="utf-8", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def sensitivity(exe, shp, reference, folder):
    with shapefile.Reader(str(shp)) as f:
        state, admin, land, sea, water, older = (shape(g.__geo_interface__) for g in f.iterShapes())
    assert land.equals(admin - (sea | water))
    file = folder / "controls.shp"
    with shapefile.Writer(str(file), shapeType=shapefile.POLYGON) as out:
        out.field("variant", "C", size=24)
        for label, polygon in (
            ("national base", state - (sea | water)),
            ("older water polygons", admin - (sea | older)),
        ):
            out.shape(sh.orient_polygons(polygon, exterior_cw=True).__geo_interface__)
            out.record(label)
    file.with_suffix(".prj").write_bytes(shp.with_suffix(".prj").read_bytes())
    rows = []
    for i, label in enumerate(("national base", "older water polygons")):
        points, km2, gap = calculate(exe, file, i)
        for method, (lon, lat) in points.items():
            delta = distance(reference[method], (lon, lat))
            print(f"{label}, {method} relative to the main land result: {delta:.6f} m")
            rows.append(
                {
                    "variant": label,
                    "method": method,
                    "area_km2": f"{km2:.6f}",
                    "latitude_deg": f"{lat:.10f}",
                    "longitude_deg": f"{lon:.10f}",
                    "from_land_m": f"{delta:.6f}",
                    "CF_m": f"{gap:.6f}",
                }
            )
    return rows


def compute(exe, outlines, dest):
    dest.mkdir(exist_ok=True, parents=True)
    records, positions = [], {}
    for year in (2018, 2026):
        shp = outlines / f"poland_{year}.shp"
        for i, name in enumerate(EXTENTS):
            points, km2, gap = calculate(exe, shp, i)
            positions[year, name] = points
            district, commune, code = LOCALITIES.get(f"{name} {year}", LOCALITIES[name])
            print(f"{year} {name}  {district}  {km2:.3f} km²  C to F {gap:.6f} m", flush=True)
            for method, (lon, lat) in points.items():
                old = positions[2018, name][method]
                records.append(
                    {
                        "year": year,
                        "extent": name,
                        "method": method,
                        "latitude_deg": f"{lat:.10f}",
                        "longitude_deg": f"{lon:.10f}",
                        "district": district,
                        "commune": commune,
                        "district_id": code,
                        "area_km2": f"{km2:.6f}",
                        "CF_m": f"{gap:.6f}",
                        "from_2018_m": f"{distance(old, (lon, lat)):.6f}",
                        "from_full_m": f"{distance(positions[year, 'Full'][method], (lon, lat)):.6f}",
                    }
                )
    with TemporaryDirectory() as temp:
        checks = sensitivity(exe, outlines / "poland_2026.shp", positions[2026, "Land"], Path(temp))
    save(dest / "poland_centres.csv", records)
    save(dest / "poland_controls.csv", checks)


if __name__ == "__main__":
    compute(*(Path(x).resolve() for x in sys.argv[1:]))
