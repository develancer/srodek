"""Export the positions in S9 using the working CRS of both calculations.

EPSG 4258 on the 2026 layer records the assumption in poland_inputs.py.
The API advertises CRS84. The supplied angles enter the overlay with W03
unchanged and this export applies no datum transformation.
"""

import csv
import os
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pyogrio
import shapely as sh


def export(folder, temp):
    with (folder / "poland_centres.csv").open(encoding="utf-8") as source:
        rows = list(csv.DictReader(source))
    dest = temp / "poland_centres.gpkg"
    # Stable timestamps for the archived comparison.
    os.environ["OGR_CURRENT_DATE"] = "2026-12-16T00:00:00.000Z"
    for year in ("2026", "2018"):
        subset = [r for r in rows if r["year"] == year]
        assert len(subset) == 6
        layer = "centres_" + year
        values = {}
        for field in subset[0]:
            dtype = float if field.endswith(("_deg", "_km2", "_m")) else str
            values[field] = np.array([r[field] for r in subset], dtype=dtype)
        points = sh.points(values["longitude_deg"], values["latitude_deg"])
        pyogrio.raw.write(
            dest,
            sh.to_wkb(points),
            list(values.values()),
            list(values),
            layer=layer,
            driver="GPKG",
            geometry_type="Point",
            crs="EPSG:4258",
            layer_options={
                "IDENTIFIER": f"Poland, geographical centres in {year}",
                "DESCRIPTION": "C = normal projection of the centre of mass. "
                "F = intrinsic mean. GRS80, geodesic edges. See supplement S9.",
            },
        )
    for year in ("2018", "2026"):
        info, _, geometry, data = pyogrio.raw.read(dest, layer="centres_" + year)
        assert info["crs"] == "EPSG:4258"
        expected = [r for r in rows if r["year"] == year]
        assert len(geometry) == len(expected)
        for i, (xy, row) in enumerate(
            zip(sh.get_coordinates(sh.from_wkb(geometry)), expected, strict=True)
        ):
            assert tuple(xy) == (float(row["longitude_deg"]), float(row["latitude_deg"]))
            for name, field in zip(info["fields"], data, strict=True):
                value = float(row[name]) if field.dtype.kind == "f" else row[name]
                assert field[i] == value
    dest.replace(folder / dest.name)
    print("Verified both point layers and their attributes against the Polish coordinate file.")


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    with TemporaryDirectory(dir=folder) as temp:
        export(folder, Path(temp))
