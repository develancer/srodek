# Wyznaczamy środek Polski

This program calculates three centres of a region on the GRS80 ellipsoid,
modelled as a thin sheet of uniform surface density.

| Option | Centre | Criterion |
|---|---|---|
| Default | Three-dimensional centre of mass | Mean of the Earth-centred Cartesian position vectors |
| `--frechet` | Intrinsic Fréchet mean (L2) | Minimum mean squared geodesic distance |
| `--median` | Geodesic geometric median (L1) | Minimum mean geodesic distance |

The original grid method was described in
[„Wyznaczamy środek Polski”](https://www.deltami.edu.pl/2018/01/wyznaczamy-srodek-polski/)
(*Delta*, January 2018, p. 15). The 2018.1 release and the corresponding tag identify this method.

## Building

Use a C++11 compiler, Make and the development libraries for
[GeographicLib](https://geographiclib.sourceforge.io/), [PROJ](https://proj.org/)
(6.1 or later) and [Shapelib](https://shapelib.maptools.org/).
On Ubuntu 24.04 these are available as `libgeographiclib-dev`, `libproj-dev`
and `libshp-dev`. The Makefile uses `pkg-config` when available.

```sh
make
```

The optional regression tests require Python 3 and the `pyshp` package.
Run them with `make test`. For large coastlines, `make -B OPENMP=1` enables
parallel evaluation of the geodesic integrals with an OpenMP compiler. Set
`OMP_NUM_THREADS` to control the number of threads.

## Running

```
./srodek [--straight] [--frechet | --median] [--stats] [--refine] path_to_shapefile [object_index]
```

Give the path to a polygon shapefile with or without the `.shp` extension.
The optional zero-based record index defaults to 0. All parts of that record
are included. Follow the shapefile convention of closed clockwise exterior
rings and counterclockwise holes.

Keep the `.prj` file alongside the shapefile so PROJ can interpret the source
coordinates. Without a `.prj`, the program assumes x is longitude and y is
latitude, both in degrees. Projected data such as Poland's CS92 require the
projection definition.

Choose how to connect adjacent vertices according to the meaning of the data.

- **Default** — transform the vertices to geographic coordinates and follow
  the shortest geodesic on GRS80 between each pair.
- **`--straight`** — interpolate x and y in the original file coordinates
  before transforming each sample. A CS92 segment is straight in metres.
  A geographic segment is linear in longitude and latitude, so a line of
  constant latitude follows a parallel. For this mode, split geographic
  edges at the antimeridian if they should cross it.

Both edge choices work with all three centres. The L1 and L2 objectives
always measure shortest geodesic distances on GRS80, even with `--straight`.
Paths may cross areas outside the polygon. The centre can also lie outside it.

Two additional options are available with either `--frechet` or `--median`.

- `--stats` writes one JSON record to standard error. It includes the
  starting surface point, the shift in metres, mean distance in metres
  (`initial_mean_m`, `mean_m`) and mean squared distance in m²
  (`initial_mse_m2`, `mse_m2`). The residual is the norm of the mean
  unit vector (`unit_vector_residual`, dimensionless) for L1 or the
  mean distance-weighted vector (`residual_m`, in metres) for L2.
- `--refine` uses eight boundary nodes even on short edges and divides
  each radial integral into two panels. This provides a numerical check
  at the cost of increased memory use and run time.

### Example

All modes work on Poland’s full territory, including the territorial sea.
The [2018 source files](supplement/data/poland/2018/) from
[GUGiK’s National Register of Boundaries](https://www.geoportal.gov.pl/pl/dane/panstwowy-rejestr-granic-prg/#dane-archiwalne)
are included in the repository. Run these examples from its root.

```text
./srodek supplement/data/poland/2018/Państwo
     0  322720.426 52.1910982683 19.3554050688 -4268.701 52°11′27.95″ 19°21′19.46″
./srodek --straight supplement/data/poland/2018/Państwo.shp 0
     0  322720.420 52.1910982280 19.3554051480 -4268.700 52°11′27.95″ 19°21′19.46″
./srodek --frechet supplement/data/poland/2018/Państwo.shp
     0  322720.426 52.1910950804 19.3554057864 0.000 52°11′27.94″ 19°21′19.46″
./srodek --median supplement/data/poland/2018/Państwo.shp
     0  322720.426 52.1938761389 19.3548778147 0.000 52°11′37.95″ 19°21′17.56″
```

The seven output columns are unchanged in order.

1. Zero, retained in place of the former grid size
2. Ellipsoidal surface area in km²
3. Geodetic latitude in degrees
4. Longitude in degrees
5. Ellipsoidal height of the centre in metres
6. Latitude in degrees, minutes and seconds
7. Longitude in degrees, minutes and seconds

The centre of mass lies inside the ellipsoid, which accounts for the negative
height. Latitude and longitude locate its projection along the ellipsoid normal.
The Fréchet mean and geometric median lie on the ellipsoid at height zero.

## Method

All three methods are in [srodek.cpp](srodek.cpp). Start with `calculate()`
to follow the two passes over the polygon. The first uses `Moments` to find
the centre of mass. For the Fréchet mean or median, `BoundaryCache` samples
the same edges for `geodesicCentre()` and refreshes the samples as needed
when the trial point moves.

### Cartesian centre of mass

Green's theorem reduces the surface area and the three Cartesian first moments
to integrals around the boundary. The program integrates along longitude
analytically and uses eight-point Gauss–Lobatto quadrature along each edge,
subdividing long edges as needed. Signed contributions from holes subtract
from the totals. Dividing the first moments by the area gives the Earth-centred
Cartesian position, which GeographicLib converts to latitude, longitude and
height. No interior grid or Albers projection is used.

For related formulas based on signed strips, see Jean-François Hangouët's
[description of Jean-Georges Affholder's method](https://arxiv.org/pdf/1910.04252#page=3)
(2019, pp. 3–4).

### Intrinsic Fréchet mean and geometric median

For a trial point P and a point Q in the region, let s be the length of the
shortest geodesic from P to Q and u its initial unit tangent at P. Each
average uses the GRS80 surface area element, including the interiors of
all parts and subtracting holes.

- L2 minimises the average of s². At the solution, the area-weighted
  average of the vectors s u vanishes.
- L1 minimises the average of s. At the solution, the area-weighted
  average of the unit vectors u vanishes. A distant patch therefore has
  the same directional weight as a nearby patch of equal area. The single
  point Q = P has zero area and makes no contribution.

The solver starts at the normal projection of the Cartesian centre.
It differentiates the boundary in Earth-centred 3D coordinates and subdivides
edges near P to resolve rapid changes in bearing. It then uses
geodesic polar coordinates about each trial point to integrate the objective,
gradient and Hessian. The radial area factor is the geodesic reduced length.
This factor cancels the singularity in the L1 Hessian at zero distance.
Signed boundary integrals account for holes and separate islands without
an interior grid. The solver follows each Newton step in the local east
and north basis along a GRS80 geodesic. For L1 it halves the step as needed
to obtain a decrease in mean distance within numerical tolerance. Iteration
stops when the next Newton step is shorter than one micrometre.

The solver is designed for regional footprints. It checks that sampled boundary
distances stay below πb/2 (about 9,985 km, where b is the polar semi-axis),
that both integrations agree on the area and that the Hessian is positive
definite. It reports an error for unsupported extents or failed convergence.
In particular, it does not solve general near-antipodal or global problems.
The stopping tolerance describes the iteration for the specified polygon.
Boundary accuracy and integration error are separate considerations.

See [Afsari (2011), Theorem 2.1 and equation 2.5](https://doi.org/10.1090/S0002-9939-2010-10541-5)
for the intrinsic mean, [Yang (2010), Theorem 1](https://arxiv.org/abs/0911.3474)
for the median and [GeographicLib's geodesic definitions](https://geographiclib.sourceforge.io/html/python/geodesics.html)
for reduced length and geodesic scales.

## Geographical centres of Poland, Antarctica and Russia

The [article supplement](supplement/README.md) gives the mathematical
derivations, boundary sources, comparisons with the two Polish studies
and [numerical results](supplement/records/). It distinguishes changing
coordinates from moving a territory on a fixed ellipsoid.

- [Compare the three regions with Jerusalem as the pole](supplement/README.md#s7-comparing-the-ellipsoid-and-the-sphere)
  under a change of axes, rotation on a sphere and relocation on GRS80.
- [Look up the December 2026 centres of Poland](supplement/README.md#s9-three-outlines-of-poland-in-december-2026)
  for the full territory, administrative area and land area.
- Check the saved measurements offline with the Python standard library
  by running `python3 supplement/reproduce.py --check-records`.
- The [data guide](supplement/data/README.md) covers Poland in 2018, 2024,
  2025 and 2026. The [external file list](supplement/data/external.csv)
  gives download links and SHA-256 checksums for Antarctica and Russia.
  To prepare the Polish shapefiles offline, run
  `python3 supplement/reproduce.py --poland-only --inputs-only` after installing
  the [computation dependencies](supplement/requirements-computation.txt).
- [Repeat the calculations](supplement/README.md#s8-reproducing-the-calculations)
  with the [reproduction script](supplement/reproduce.py), which builds
  a separate copy of the calculator and checks the results.
