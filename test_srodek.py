"""CLI regression tests. Run with make test (Python 3 and pyshp)."""

import json
import subprocess
import tempfile
import unittest
from pathlib import Path

import shapefile


PROGRAM = Path(__file__).resolve().with_name("srodek")
CS92 = """PROJCS["ETRS89_Poland_CS92",
GEOGCS["GCS_ETRS_1989",DATUM["D_ETRS_1989",SPHEROID["GRS_1980",6378137,298.257222101]],
PRIMEM["Greenwich",0],UNIT["Degree",0.017453292519943295]],
PROJECTION["Transverse_Mercator"],PARAMETER["latitude_of_origin",0],
PARAMETER["central_meridian",19],PARAMETER["scale_factor",0.9993],
PARAMETER["false_easting",500000],PARAMETER["false_northing",-5300000],UNIT["Meter",1]]"""


def box(west, east, south, north):
    return [(west, south), (west, north), (east, north), (east, south), (west, south)]


class CentreTest(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.path = Path(folder.name) / "region.shp"

    def write(self, *records):
        with shapefile.Writer(str(self.path), shapeType=shapefile.POLYGON) as out:
            out.field("ID", "N")
            for index, rings in enumerate(records):
                out.poly(rings)
                out.record(index)

    def result(self, *args):
        line = subprocess.check_output([PROGRAM, *args], encoding="utf-8")
        fields = line.split()
        self.assertEqual(len(fields), 7)
        self.assertEqual(fields[0], "0")
        return fields[1:]

    def statistics(self, *args):
        run = subprocess.run([PROGRAM, "--stats", *args], check=True,
                             capture_output=True, text=True)
        fields = run.stdout.split()
        self.assertEqual(len(fields), 7)
        self.assertEqual(fields[0], "0")
        self.assertEqual(fields[4], "0.000")
        return list(map(float, fields[1:4])), json.loads(run.stderr)

    def test_geographic_modes_and_record_index(self):
        self.write([box(14, 24, 49, 55)], [box(14, 24, -55, -49)])
        # Reference values from independent integration on GRS80. The
        # straight rectangle is bounded by two parallels and two meridians.
        self.assertEqual(self.result(self.path.with_suffix("")), [
            "457278.794", "52.0396399929", "19.0000000000", "-5979.632",
            "52°02′22.70″", "19°00′00.00″"])
        self.assertEqual(self.result("--straight", self.path, "1"), [
            "458279.500", "-51.9692900588", "19.0000000000", "-5987.324",
            "-51°58′09.44″", "19°00′00.00″"])

    def test_projected_edges(self):
        self.write([box(300000, 600000, 300000, 500000)])
        self.path.with_suffix(".prj").write_text(CS92)
        self.assertEqual(self.result(self.path)[:4],
                         ["60074.244", "51.4643601029", "18.2802554462", "-849.226"])
        self.assertEqual(self.result("--straight", self.path)[:4],
                         ["60069.325", "51.4643604773", "18.2803143238", "-849.138"])
        for args in ([], ["--straight"]):
            reference = self.result(*args, self.path)
            mean = self.result("--frechet", *args, self.path)
            self.assertEqual(mean[0], reference[0])
            self.assertEqual(mean[3], "0.000")
            for i in (1, 2):
                self.assertAlmostEqual(float(mean[i]), float(reference[i]), delta=1e-8)
            median, stats = self.statistics("--median", *args, self.path)
            self.assertEqual(median[0], float(reference[0]))
            self.assertLess(stats["mean_m"], stats["initial_mean_m"])

    def test_frechet_surface_integral(self):
        # Reference from direct 32 x 32 Gauss-Legendre integration in
        # longitude and latitude, including the GRS80 surface Jacobian.
        self.write([box(14, 24, 49, 55)], [box(-50, 50, 20, 70)])
        for index, expected_lat, expected_mse in [
                ("0", 51.96928515581443, 76456864963.80737),
                ("1", 45.03795695052796, 7808026687309.837)]:
            args = ["--straight", "--frechet", self.path, index]
            fields = self.result(*args)
            self.assertAlmostEqual(float(fields[1]), expected_lat, delta=1e-9)
            self.assertEqual(fields[3], "0.000")
            refined = subprocess.run([PROGRAM, "--stats", "--refine", *args],
                                     capture_output=True, check=True, text=True)
            stats = json.loads(refined.stderr)
            for value, reference in zip(refined.stdout.split()[1:5], fields[:4]):
                self.assertAlmostEqual(float(value), float(reference), delta=1e-9)
            self.assertLess(stats["mse_m2"], stats["initial_mse_m2"])
            self.assertAlmostEqual(stats["mse_m2"]/expected_mse, 1, delta=1e-12)
            self.assertLess(stats["residual_m"], 1e-6)

    def test_frechet_pole_and_equator(self):
        cap = [(0, -80), (90, -80), (180, -80), (-90, -80), (0, -80)]
        self.write([cap], [box(-9, 9, -2, 2)])
        self.assertAlmostEqual(float(self.result("--frechet", self.path)[1]), -90)
        equator = self.result("--frechet", self.path, "1")
        self.assertEqual(list(map(float, equator[1:4])), [0, 0, 0])
        self.assertAlmostEqual(float(self.result("--median", self.path)[1]), -90)
        self.assertEqual(list(map(float, self.result("--median", self.path, "1")[1:4])),
                         [0, 0, 0])

    def test_geodesic_median(self):
        # Direct 64 x 64 Gauss integration on each of four triangles in
        # longitude/latitude, with a common vertex at the proposed median.
        self.write([box(14, 24, 49, 55)], [box(-50, 50, 20, 70)],
                   [box(-.01, .01, -.01, .01)])
        for index, lat, lon, mean in [
                ("0", 51.9728544560, 19, 259107.724688725),
                ("1", 45.2739203115, 0, 2590966.486291966),
                ("2", 0, 0, 848.963704716)]:
            args = ["--straight", self.path, index]
            _, l2 = self.statistics("--frechet", *args)
            for mode in ([], ["--refine"]):
                point, l1 = self.statistics("--median", *mode, *args)
                self.assertAlmostEqual(point[1], lat, delta=1e-9)
                self.assertAlmostEqual(point[2], lon, delta=1e-9)
                self.assertAlmostEqual(l1["mean_m"], mean, delta=1e-5)
                self.assertLess(l1["unit_vector_residual"], 1e-9)
                self.assertLess(l1["step_m"], 1e-6)
                if index != "2":
                    self.assertLess(l1["mean_m"], l1["initial_mean_m"])
                    self.assertLess(l1["mean_m"], l2["mean_m"])
                    self.assertLess(l2["mse_m2"], l1["mse_m2"])
                else:
                    self.assertEqual(l1["iterations"], 0)

    def test_median_between_islands_and_near_boundary(self):
        # A symmetric pair gives a median in the gap. A distant small
        # island can put the initial point far from the final median.
        self.write([box(-3, -1, -1, 1), box(1, 3, -1, 1)],
                   [box(-.01, .01, -.01, .01), box(1, 1.01, 0, .01)],
                   [box(-1, 1, 0, 1), box(-1, 1, -1, 0)])
        for index in ("0", "2"):
            point, _ = self.statistics("--median", self.path, index)
            self.assertAlmostEqual(point[1], 0)
            self.assertAlmostEqual(point[2], 0)
        args = ["--median", "--straight", self.path, "1"]
        point, stats = self.statistics(*args)
        fine, _ = self.statistics("--refine", *args)
        self.assertGreater(stats["initial_lon"], .1)
        self.assertLess(abs(point[2]), .01)
        self.assertLess(stats["mean_m"], stats["initial_mean_m"])
        for i in (1, 2):
            self.assertAlmostEqual(point[i], fine[i], delta=1e-9)

    def test_frechet_large_extent(self):
        self.write([box(-141, -139, -1, 1), box(-3, 3, -4, 4)])
        for method in ("--frechet", "--median"):
            result = subprocess.run([PROGRAM, method, self.path], capture_output=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn(b"polar chart", result.stderr)
            self.assertFalse(result.stdout)

    def test_nested_rings_in_either_order(self):
        mainland = box(14, 24, 49, 55)
        lake = box(15, 22, 50, 54)[::-1]
        island = box(17, 21, 51, 53)
        pond = box(18, 20, 51.25, 52.75)[::-1]
        self.write([mainland, lake, island, pond], [mainland, pond, island, lake])
        self.assertEqual(self.result(self.path), self.result(self.path, "1"))
        self.assertEqual(self.result(self.path)[:4],
                         ["281773.912", "52.0479022794", "19.3796872938", "-7609.962"])
        self.assertEqual(self.result("--frechet", self.path),
                         self.result("--frechet", self.path, "1"))
        self.assertAlmostEqual(float(self.result("--frechet", self.path)[1]),
                               52.0478853985, delta=1e-9)
        median = self.result("--median", self.path)
        self.assertEqual(median, self.result("--median", self.path, "1"))
        self.assertEqual(median, self.result("--median", "--refine", self.path))

    def test_antimeridian(self):
        self.write([box(18, 20, 49, 55)], [box(179, -179, 49, 55)])
        original = self.result(self.path)
        shifted = self.result(self.path, "1")
        self.assertEqual(original[:2], shifted[:2])
        self.assertEqual(original[3], shifted[3])
        self.assertEqual(abs(float(shifted[2])), 180)
        for method in ("--frechet", "--median"):
            original = self.result(method, self.path)
            shifted = self.result(method, self.path, "1")
            self.assertEqual(original[:2], shifted[:2])
            self.assertEqual(abs(float(shifted[2])), 180)

    def test_meridian_through_pole(self):
        ring = [(0, 84), (180, 85), (90, 85), (0, 84)]
        self.write([ring], [[ring[0], (0, 90), *ring[1:]]])
        self.assertEqual(self.result(self.path), self.result(self.path, "1"))
        self.assertEqual(self.result(self.path)[0], "343545.552")
        self.assertEqual(self.result("--frechet", self.path),
                         self.result("--frechet", self.path, "1"))
        self.assertEqual(self.result("--median", self.path),
                         self.result("--median", self.path, "1"))

    def test_ring_around_pole(self):
        vertices = [(0, -10), (-90, 70), (-180, 80), (90, 70)]
        self.write([vertices + vertices[:1]], [vertices[1:] + vertices[:2]])
        for index in ("0", "1"):
            area, lat, lon, height = self.result(self.path, index)[:4]
            self.assertEqual((area, lat, height), ("36202713.335", "55.6279948232", "-694058.465"))
            self.assertEqual(float(lon), 0)

    def test_invalid_inputs(self):
        self.write([box(14, 24, 49, 55)], [box(300000, 600000, 300000, 500000)],
                   [box(10, 10, 20, 21)])
        # Missing .prj for projected data, invalid indices and empty area.
        for args in ([], ["--straight"], [self.path, "1"], [self.path, "2"],
                     [self.path, "-1"], [self.path, "not-an-index"], [self.path, "3"],
                     ["--stats", self.path], ["--refine", self.path],
                     ["--frechet", self.path, "2"], ["--median", self.path, "2"],
                     ["--median", "--frechet", self.path]):
            result = subprocess.run([PROGRAM, *args], capture_output=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertFalse(result.stdout)


if __name__ == "__main__":
    unittest.main()
