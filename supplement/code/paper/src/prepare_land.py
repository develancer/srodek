"""Prepare the display-only land polygons for Figure 2 from the author's 2018 SHP.

No centre estimate uses the generalised polygons. From the paper directory
run python src/prepare_land.py ../upstream/supplement/data/poland/2018/land.shp.
"""

import argparse
from hashlib import sha256
from pathlib import Path

import numpy as np
import pyogrio
import shapely as sh
from lambert import Lambert, subdivide
from pyproj import Proj
from surface import DATA, point


def prepare(source, output):
    if sha256(source.read_bytes()).hexdigest() != (
        "c3af9faecffb5edec30d80855fc4fed7935b71da960c1b0eedd8c921977bde95"
    ):
        raise ValueError("Expected the separate 2018 land outline for Figure 2.")
    g = sh.from_wkb(pyogrio.raw.read(source, columns=[])[2])
    proj = Proj(source.with_suffix(".prj").read_text())
    rings, parts = sh.get_rings(sh.get_parts(g), return_index=True)
    ll, idx = sh.get_coordinates(rings, return_index=True)
    assert len(ll) == 100745 and len(rings) == 59
    ll[:, 0], ll[:, 1] = proj(*ll.T, inverse=True, errcheck=True)
    ll, idx = subdivide(ll, idx, 1000.0)
    m = Lambert(point("Poland"))
    xy = np.stack(m(*ll.T), axis=-1)
    g = sh.polygons(sh.linearrings(xy, indices=idx), indices=parts)
    assert abs(sh.area(g).sum() / 1e6 - 311896.6) < 0.5
    # Match the drawing tolerance and minimum part area for the main outline.
    g = sh.simplify(g[sh.area(g) > 180.0**2 / 4], 180.0, preserve_topology=True)
    assert not np.any(sh.get_num_interior_rings(g))
    xy, ring = sh.get_coordinates(sh.orient_polygons(g), return_index=True)
    lon, lat = m.ll(*xy.T)
    np.savetxt(
        output,
        np.column_stack((ring + 1, lon, lat)),
        fmt="%d,%.10f,%.10f",
        header="ring,longitude_deg,latitude_deg",
        comments="",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("--output", type=Path, default=DATA / "poland_land_2018.csv")
    args = parser.parse_args()
    prepare(args.source, args.output)
