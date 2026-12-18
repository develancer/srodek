"""Build the two S9 shapefiles from the dated layers in data/poland.

Each file contains full, administrative and land outlines at indices 0, 1
and 2. The 2026 file also carries the three marine records used in S9.
"""

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import shapefile
import shapely as sh
from pyproj import Proj
from shapely.geometry import shape


def combine(polygons, count):
    assert len(polygons) == count
    # In the archived 2018 layer one voivodeship has a self-touching
    # ring. Its repair leaves a polygon and a line with no area.
    parts = [piece for p in polygons for piece in sh.get_parts(sh.make_valid(p)) if piece.area]
    g = sh.union_all(parts) if len(parts) > 1 else parts[0]
    assert g.is_valid and g.geom_type in ("Polygon", "MultiPolygon")
    return g


def write(folder, year, shapes, projection):
    target = folder / f"poland_{year}"
    target.with_suffix(".prj").write_bytes(projection.read_bytes())
    with shapefile.Writer(str(target), shapeType=shapefile.POLYGON) as out:
        out.field("Outline", "C", size=24)
        for label, geom in shapes.items():
            assert geom.is_valid
            out.shape(sh.orient_polygons(geom, exterior_cw=True).__geo_interface__)
            out.record(label)
    # The DBF file creation date is otherwise set from the system clock.
    with target.with_suffix(".dbf").open("r+b") as f:
        f.seek(1)
        f.write(bytes([126, 12, 16]))


def layer(file, count, epsg):
    # Shapefiles store x before y even if the CRS specifies the opposite order.
    assert Proj(file.with_suffix(".prj").read_text()).srs == Proj(epsg).srs
    with shapefile.Reader(str(file)) as r:
        return combine([shape(p.__geo_interface__) for p in r.iterShapes()], count)


def collection(folder, name, count):
    # The API advertises CRS84. For the overlay with W03 we treat the
    # delivered longitude and latitude as ETRS89 without a datum shift.
    metadata = json.loads((folder / "metadata" / (name + ".json")).read_bytes())
    assert metadata["id"] == name
    assert metadata["crs"] == ["http://www.opengis.net/def/crs/OGC/1.3/CRS84"]
    data = json.loads((folder / (name + ".json")).read_bytes())
    assert "crs" not in data
    assert data["numberMatched"] == count == len(data["features"])
    return combine([shape(x["geometry"]) for x in data["features"]], count)


def prepare(root, output):
    old_prg = root / "2018"
    new_prg = root / "2026"
    historic = {
        "Full": layer(old_prg / "Państwo.shp", 1, 2180),
        "Administrative": layer(old_prg / "województwa.shp", 16, 2180),
        "Land": layer(old_prg / "land.shp", 1, 2180),
    }
    assert [sh.get_num_coordinates(g) for g in historic.values()] == [68321, 83791, 100745]
    # Retain the outer administrative boundary. The 1064 interior gaps at
    # provincial joins total 0.102 m² and can collapse on reprojection.
    union = historic["Administrative"]
    assert union.geom_type == "Polygon" and len(union.interiors) == 1064
    assert sum(sh.Polygon(r).area for r in union.interiors) < 0.103
    historic["Administrative"] = sh.Polygon(union.exterior)
    full = collection(new_prg, "GranicaPanstwa", 1)
    admin = collection(new_prg, "GranicaWojewodztwa", 16)
    sea = collection(new_prg, "MorzeTerytorialneRP", 1)
    waterfile = new_prg / "W03_Morskie_wody_wewnetrzne.shp"
    water = layer(waterfile, 1, 4258)
    old = collection(new_prg, "MorskieWodyWewnetrzne", 9)
    assert [sh.get_num_coordinates(g) for g in (full, admin, sea, water, old)] == [
        72997,
        73063,
        1066,
        42940,
        33559,
    ]
    current = {
        "Full": full,
        "Administrative": admin,
        "Land": admin - (sea | water),
        "Territorial sea": sea,
        "Internal waters": water,
        "Earlier internal waters": old,
    }

    output.mkdir(parents=True, exist_ok=True)
    # PyShp opens existing files for appending. Always start with empty layers.
    with TemporaryDirectory(dir=output) as temp:
        folder = Path(temp)
        write(folder, 2018, historic, old_prg / "Państwo.prj")
        # W03 supplies the working CRS for the entire 2026 output.
        write(folder, 2026, current, waterfile.with_suffix(".prj"))
        for component in folder.iterdir():
            component.replace(output / component.name)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    prepare(args.inputs, args.output)
