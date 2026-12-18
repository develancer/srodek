# Can a change of coordinates move the geographical centre of Poland?

**Online supplement**

Copyright © 2026 Piotr Różański

The national estimates of [Pędzich (2025, Table 4)](https://doi.org/10.2478/pcr-2025-0001) and [Banasik et al. (2026, case B, p. 22)](https://doi.org/10.2478/pcr-2026-0002) are 149.611 m apart on GRS80. Both studies average latitude and longitude. Their distances from the [published position at Nowa Wieś](https://www.fig.net/resources/proceedings/fig_proceedings/fig2022/papers/ts05d/TS05D_meus_11377.pdf#page=5) are 3387.261 and 3264.836 m respectively. The longer line in Figure 2A of the article joins Nowa Wieś to the second estimate, in Strzegocin.

In a controlled reconstruction of case B we use the same 427079 locations and weights to compute the angular mean and the surface projection of the centre of mass. Their separation, 3264.999 m, matches the published Nowa Wieś–Strzegocin distance to the nearest metre. The **0.163 m difference between the two lengths** must be distinguished from the two endpoint offsets. The reconstructed angular mean lies 7.8 mm from the published Strzegocin position and the projected centre of mass 0.272 m from the Nowa Wieś position. S1 examines the [printed angles](records/review/results.txt) and S4 describes the [controlled comparison](records/grid_values.csv).

| Article | Numerical record | What is held fixed |
|:---|:---|:---|
| Table 1 | [Grid convergence](records/grid_values.csv) | The 2025 national boundary and, within each row, all weights and positions |
| Table 2 | [Geographical positions](records/centres.csv) | Three outlines with geodesic edges, including all of Poland in 2018 |
| Table 3 | [Displacements](records/shifts.csv) | Jerusalem as the pole for the same three regions on GRS80 and on a sphere |
| Table 4 | [Centres of Poland](records/poland_centres.csv) | Each of three outlines retrieved on 16 December 2026, with geodesic edges |

Three positions recur throughout. The angular mean $Q$ is obtained by averaging latitude and longitude separately, with each element weighted by its area on GRS80. The surface point $C$ lies nearest to the three-dimensional centre of mass of the same sheet. The intrinsic mean $F$ minimises mean squared geodesic distance over the ellipsoid. In Poland the two geometric centres are 0.358 m apart for the national boundary of 2018.

An experiment with moving the pole to an arbitrary location allows us to ask three related questions. How far does the angular mean move when we change the graticule alone? What changes if we use the new angles to move a territory over the ellipsoid? How much of either effect remains on a sphere, where a region can be moved without deformation? [Section S6](#s6-jerusalem-as-the-pole) gives the construction and [S7](#s7-comparing-the-ellipsoid-and-the-sphere) compares the results.

**Contents**

- [S1. Boundaries and conventions](#s1-boundaries-and-conventions)
- [S2. Computing the geometric centres](#s2-computing-the-geometric-centres)
- [S3. Point sampling in the 2025 study](#s3-point-sampling-in-the-2025-study)
- [S4. Clipped cells in the 2026 study](#s4-clipped-cells-in-the-2026-study)
- [S5. The size and direction of the differences](#s5-the-size-and-direction-of-the-differences)
- [S6. Jerusalem as the pole](#s6-jerusalem-as-the-pole)
- [S7. Comparing the ellipsoid and the sphere](#s7-comparing-the-ellipsoid-and-the-sphere)
- [S8. Reproducing the calculations](#s8-reproducing-the-calculations)
- [S9. Three outlines of Poland in December 2026](#s9-three-outlines-of-poland-in-december-2026)

## S1. Boundaries and conventions

### The reference surface

The object of study is a part $S$ of a reference ellipsoid $E$ at zero height, with uniform mass per unit of ellipsoidal surface area. Write $A$ for the area and $`\langle g\rangle=A^{-1}\int_S g\,dA`$ for the average of a scalar or vector. We measure displacements along shortest geodesics on GRS80, except in the spherical experiment where both positions and distances refer to a sphere. The number of digits retained in a file describes computational precision. A boundary survey, an estimate of relief or an observation at a monument would answer different questions.

For [GRS80](https://doi.org/10.1007/s001900050278) the equatorial radius is $a=6378137$ m and the inverse flattening $1/f=298.257222101$. Put $b=a(1-f)$, $e^2=1-b^2/a^2$ and $D=1-e^2\sin^2\varphi$. At geodetic latitude $\varphi$, the meridian and prime vertical radii of curvature and the radius of the parallel are

```math
M=\frac{a(1-e^2)}{D^{3/2}},\qquad
N=\frac{a}{\sqrt D},\qquad
\rho=N\cos\varphi .
```

Write $J=M\rho$. Angles in expressions for length or area are in radians, with $`dA=J\,d\varphi\,d\lambda`$. In the files longitude $\lambda$ and latitude are in degrees, east and north positive. The outward unit normal and the corresponding Cartesian position are

```math
n=(\cos\varphi\cos\lambda,\cos\varphi\sin\lambda,\sin\varphi)^\mathsf{T},
\qquad
X(n)=\frac{a}{\sqrt{1-e^2 n_z^2}}
\begin{pmatrix} n_x\\ n_y\\ (1-e^2)n_z\end{pmatrix}.
```

The distinction between the two vectors matters. Latitude describes a normal, whereas the first moments of a material sheet involve the position $X$. Averaging unit normals would define another statistic.

### Published angles, rounding and reference frames

Unless otherwise indicated, distances use the coordinates before rounding for display. To compare the published positions we took the angles as printed, 52°11′27.95″ N, 19°21′19.46″ E for Nowa Wieś and 52°09′50.5140″ N, 19°20′13.1125″ E for Strzegocin. The inverse geodesic on GRS80 gives 3264.835946 m. The [calculation](code/review/compare.py) and [results](records/review/results.txt) include two sensitivity tests.

1. **Rounding.** Suppose the Nowa Wieś coordinates were rounded to the nearest 0.01″. Holding Strzegocin fixed and varying each Nowa Wieś ordinate by ±0.005″ gives distances of 3264.657 to 3265.015 m at the four corners of the rounding rectangle. This range describes the resolution of the printed numbers. It has no statistical confidence level. At Strzegocin a half-unit in the last place is 0.00005″. Even the farthest corner lies only 1.81 mm from the printed position, so rounding there alone cannot explain the 7.8 mm discrepancy.
2. **Frame choice.** [Meus (2019)](https://www.academia.edu/38941148/Opis_wyznaczania_geodezyjnego_%C5%9Brodka_Polski) names PL-ETRF89 and [Banasik et al. (2026, p. 22)](https://doi.org/10.2478/pcr-2026-0002) name PL-ETRF2000. If those designations apply to the printed pairs, transforming just the Nowa Wieś pair from PL-ETRF89 to PL-ETRF2000 moves it 19.87 mm west and 0.76 mm north, giving a separation of 3264.829 m. We retained the original angles throughout the main comparison. A ground interpretation at this scale would require confirmation of the frame realisations and independent survey evidence.

For the second test we added the bilinearly interpolated corrections from [GUGiK’s model](https://www.gov.pl/web/gugik/modele-danych), following [§§3.1–3.2 of the instructions](https://www.gov.pl/attachment/fbba9e82-b615-4215-9162-f92376a20581). The [grid file](https://www.gov.pl/attachment/638be511-f541-433e-9753-51fb796e2cd6) has SHA-256 `6ceb4e5a4d02c53435c18e5438600984f4f0f37aca59f31eb09bf4f6b734ff2f`. Only four nodes are needed. At longitudes 19.35° and 19.36° E the corrections in $`(\Delta\varphi,\Delta\lambda)`$, in units of $10^{-9}$ degrees, are $(7, -290)$ and $(7, -291)$ at 52.19° N, and $(5, -289)$ and $(6, -291)$ at 52.20° N. The script stores each pair in longitude–latitude order to match the geodesic routines. This test concerns only the printed Nowa Wieś point. The coordinate convention for the December 2026 files is described in S9.

### Sources and interpretations of the edges

- **Poland.** The `Państwo` layer in [GUGiK’s 2018 PRG archive (ZIP, 397 MB)](https://opendata.geoportal.gov.pl/prg/granice_archiwalne/PRG_jednostki_administracyjne_2018.zip) gives the full national boundary in PL-1992 (EPSG 2180), including the territorial sea. The version date in `IIP_WERSJA` is 9 August 2018. The archive dates the four files to 13 August. They match the original calculation files byte for byte. The national boundary forms a single ring of 68321 coordinate pairs, including the closing vertex. For the 2018 land calculations in S9 we use the author’s [full 100745-point polygon](data/poland/2018/land.shp) described by [Meus (2019)](https://www.academia.edu/38941148/Opis_wyznaczania_geodezyjnego_%C5%9Brodka_Polski). Its file headers and attributes retain values from the state layer. Use the geometry for area and extent ([data guide](data/README.md#the-2018-layers-and-the-historical-calculation)). Only the shading in Figure 2 uses the [simplified CSV](records/poland_land_2018.csv). The dashed parallel at 55° N marks the initial northern limit of the point array in S3. A change in the administrative area can arise through legislation alone. For example, the assignment of waters of Puck Bay and part of the Gulf of Gdańsk to neighbouring units accounted for most of a net increase of 121106 ha in 2023 ([Statistics Poland, p. 50](https://stat.gov.pl/files/gfx/portalinformacyjny/en/defaultaktualnosci/3335/2/5/1/regional_development_of_poland_2024.pdf#page=50)).
- **Reconstructions.** The [National Register of Boundaries](https://www.geoportal.gov.pl/pl/dane/panstwowy-rejestr-granic-prg/#dane-archiwalne) supplies the 2024 and 2025 A00 state polygons and A01 voivodeship polygons. Case A denotes the union of the 16 voivodeships and case B the national polygon including the territorial sea. In S3 we select points strictly inside the polygon and give each its full cell area. In S4 we clip each cell to the polygon in longitude and latitude and weight each resulting piece by its projected area. In both continuous references the edges are straight segments in longitude and latitude. S4 also tests geodesic edges at the same vertices.
- **Antarctica.** We combined the 17689 polygons of [Gerrish et al., SCAR Antarctic Digital Database v7.13](https://doi.org/10.5285/1c81cf24-576f-43df-be72-a5c7dbb51ffb) south of 60° S, including land, ice shelves, ice tongues and ice rumples. For the sensitivity calculation we combined only the 17257 land polygons. The source projection is Antarctic Polar Stereographic (EPSG 3031). Adapted from © SCAR, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
- **Russia.** We used the RUS feature in the December 2026 edition of [World Bank Official Boundaries](https://datacatalog.worldbank.org/search/dataset/0038272/world-bank-official-boundaries), including Kaliningrad and the islands, excluding Crimea. A second calculation uses the 2020 file. The supplied polygons define the area tested. Adapted from the World Bank, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

The regional comparison uses full-resolution geometries. After inverting each projected file's coordinate operation, we interpreted its longitude and latitude on GRS80 with no additional datum shift. Shortest geodesics connect successive vertices. A separate [straight-edge calculation](records/review/frechet/straight.csv) inverts each segment in the original coordinates along its length. The [C++ results](records/geometric.csv) include separate geodesic calculations on the 2024 and 2025 boundaries.

The maps use a polar Lambert equal-area projection on the authalic sphere. We rotate the sphere until the image of $C$ becomes the pole of projection, with north upwards at the origin. Each scale bar represents the length on the map of an east-going geodesic starting there. The enlargements use the same projected coordinates. [Preparation of the outlines](code/paper/src/outlines.py) suppresses internal tile strokes and simplifies linework only for display. Neither operation enters any integral.

## S2. Computing the geometric centres

### A point inside the ellipsoid and a point on it

The Cartesian mean $\mu=\langle X\rangle$ lies inside the strictly convex ellipsoid. Following [Affholder's construction as described by Hangouët](https://arxiv.org/abs/1910.04252), we mark the nearest surface point $`C=\arg\min_{P\in E}\|P-\mu\|^2`$. It also minimises the mean squared chord length, since for every $P\in E$

```math
\langle \|P-X\|^2\rangle
=\langle \|\mu-X\|^2\rangle+\|P-\mu\|^2 .
```

The nearest point is unique for these sheets. Let $`a_1=a_2=a`$ and $a_3=b$. The normal condition at a nearest point gives $`C_i=a_i^2\mu_i/(a_i^2+\nu)`$ for a common multiplier $\nu$. Here $\mu_3$ is non-zero. Reflection in the equator rules out a nearest point in the opposite hemisphere, and the normal equation rules out a nearest point on the equator. Consequently $`\nu>-b^2`$. Over the interval from $-b^2$ to zero the expression

```math
\sum_{i=1}^{3}\frac{a_i^2\mu_i^2}{(a_i^2+\nu)^2}
```

decreases strictly from infinity to a value below unity. Its unique crossing of one determines $C$. The negative ellipsoidal height of $\mu$ must be retained when combining mass centres of subregions.

### From the Albers grid to boundary integration

The method described by [Różański (2018, p. 15)](https://www.deltami.edu.pl/media/articles/2018/01/delta-2018-01-wyznaczamy-srodek-polski.pdf#page=2) in *Delta* uses an ellipsoidal Albers equal-area projection with standard parallel 52° N and central meridian 19° E. For each piece $D_i$ obtained by clipping a cell, compute its area $w_i$ and planar centroid $`p_i=w_i^{-1}\int_{D_i}p\,d^2p`$. If $B$ maps a planar position back to its Cartesian position on the ellipsoid and $h$ is the cell diameter, the estimated mass centre and its surface position are

```math
\mu_h=\frac{\sum_i w_i B(p_i)}{\sum_i w_i},\qquad
C_h=\arg\min_{P\in E}\|P-\mu_h\|^2.
```

Expand $B$ about $p_i$. The integral of the linear term is zero because the integral of $p-p_i$ over the piece vanishes. For bounded second derivatives and cell diameter at most $h$, the remaining contribution is $O(w_i h^2)$, giving $O(h^2)$ in the mean for a fixed projected polygon. The choice of chords between projected vertices persists in the limit.

Fix a parallel. For each interval of the region along it, the difference between the primitive at the eastern and western ends gives the integral over that interval. Let the exterior rings run clockwise in the longitude–latitude plane and the holes counterclockwise. Green's theorem then gives

```math
\int_S g\,dA=-\oint_{\partial S}J(\varphi)
  \left[\int_{\lambda_0}^{\lambda}g(\varphi,t)\,dt\right]\,d\varphi .
```

The inner primitives for area, the two equatorial moments and the axial moment are respectively

```math
\begin{aligned}
 I_0&=\lambda-\lambda_0,\\
 I_x&=\rho(\sin\lambda-\sin\lambda_0),\\
 I_y&=\rho(\cos\lambda_0-\cos\lambda),\\
 I_z&=(1-e^2)N\sin\varphi\,I_0.
\end{aligned}
```

The primitive runs all the way from $\lambda_0$ to each endpoint, even if part of the path lies outside the region. The same extension of $g$ must be used on both paths. Contributions from their common part cancel, leaving only the integral between the endpoints. For a rectangle traversed clockwise, the eastern edge contributes a positive strip, the western edge subtracts the part west of the rectangle, and the two parallels contribute nothing. A hole subtracts its moments by the reverse traversal. For a ring enclosing a pole we close the path in the integration chart along the cut meridian and the polar edge. Dividing the three moments by the area gives $\mu$, to which we apply the same normal projection as for the grid. Trigonometric differences are evaluated with half-angle identities to reduce cancellation. Eight-point Gauss–Lobatto quadrature, with subdivision of rapidly turning arcs, leaves no grid of area elements. The outer integrals are still numerical.

In *Delta* the sequence of calculations for the administrative outline reached 1000 × 1000 cells. The three estimates in Figure 2B use the same vertices of the **full territory in the August 2018 PRG archive**. The square marks our [calculation at that resolution](records/legacy_1000.txt) with straight edges on the Albers map. The two gridless calculations join the vertices by geodesics on GRS80. The grid position, 52.1910980570° N, 19.3554050628° E, lies 23.5 mm from $C$ with geodesic edges and 334.9 mm from $F$. The separation from the continuous result with straight edges in Albers coordinates is only 0.016 mm using the printed coordinates. Retaining straight lines in PL-1992, the source projection, changes $C$ by about 7 mm relative to the geodesic outline.

[Meus (2019)](https://www.academia.edu/38941148/Opis_wyznaczania_geodezyjnego_%C5%9Brodka_Polski) described both the spatial mean projected along the normal (*centroid-1*) and a surface point minimising mean squared distance (*centroid-2*). Note 25 gives the depth of the spatial mean as 4268.1 m. For the August 2018 full territory we obtain 4268.695 m from the grid and 4268.701 m by [boundary integration with geodesic edges](records/geometric.csv). These depths below GRS80 differ by 0.006 m. The discrepancy of about 0.6 m with the earlier account remains unexplained. [Release `2018.1`](https://github.com/develancer/srodek/blob/2018.1/srodek.cpp) implements only the mass calculation. The published description of the second criterion leaves the distance metric and computational procedure open, so the earlier second estimate cannot be identified with the intrinsic mean computed below. S8 compares the angular differences.

The distinction also matters for cell size. Meus (2019, §4) gives a maximum of 32.3 ha. Release `2018.1` divides the rectangle enclosing the projected vertices into 1000 × 1000 cells. For the archived state boundary [the complete cells](records/review/results.txt) measure 690.46 × 663.83 m, or 45.83 ha each. Dividing the national area by one million gives 32.27 ha, the mean covered area per cell when empty cells are counted. The numerical coincidence suggests a possible origin for the earlier figure. It cannot establish the configuration of the original run.

### The intrinsic mean and its uniqueness

Let $d_E$ denote geodesic distance. The intrinsic mean $F$ minimises $\langle d_E(P,X)^2\rangle$ over all $P\in E$. A minimum exists by compactness, but uniqueness requires justification. On a complete sphere with uniform density the objective would be constant by symmetry.

The Gaussian curvature of the ellipsoid is $K=1/(MN)=D^2/b^2$, bounded above by $1/b^2$. The surface is compact, simply connected, positively curved and of even dimension. [Klingenberg's estimate, Theorem 1.5 in Abresch and Meyer](https://library.slmath.org/books/Book30/files/abresch.pdf#page=5), gives an injectivity radius of at least $\pi b$. A geodesic ball of radius 4500 km is strongly convex, and its radius is even smaller than $\pi b/4$. The support condition in [Afsari (2011), Theorem 2.1](https://doi.org/10.1090/S0002-9939-2010-10541-5) therefore guarantees a unique global minimum and a single stationary point in the ball if the ball contains the region.

For a direct containment check we sampled the boundaries at intervals no greater than 10 km. The largest sampled distances from $C$ were 434, 3583 and 4178 km to the nearest kilometre for Poland, Antarctica and Russia. The triangle inequality adds at most 5 km between samples. These balls contain the smaller interiors enclosed by the rings, since the exterior of each ball is connected and belongs to the outside of the region. There is ample margin for the deformations in S6. The derivative of the inverse normal map has singular values $M,N$ between $a(1-e^2)$ and $a/\sqrt{1-e^2}$. Consequently the relocation can stretch a curve by at most $`(1-e^2)^{-3/2}<1.011`$. Even the image of the most extensive region lies within 4500 km of the image of its original $C$. The Newton iterates remain in the ball about $C$. Its strong convexity ensures that each trial point is joined to each point of the region by a unique shortest geodesic.

### Evaluating the objective and solving for its minimum

At a trial point $P$ take $s=d_E(P,X)$ and let $u=(\sin\alpha,\cos\alpha)^\mathsf{T}$ be the initial unit tangent towards $X$ in east–north components. The gradient of $\tfrac12s^2$ is $-s u$. The reduced length $m(r,\alpha)$ along the ray of initial azimuth $\alpha$ and the geodesic scale $M_{12}$ are used in the sense of [Karney (2013)](https://doi.org/10.1007/s00190-012-0578-z). The subscript distinguishes geodesic scale from the meridional radius $M$.

In polar coordinates about $P$, changing the initial azimuth by $d\alpha$ produces a signed transverse displacement $`m(r,\alpha)\,d\alpha`$ at distance $r$. If $\beta$ is the forward azimuth of the arriving geodesic and $(dE,dN)$ is an increment along the boundary, then

```math
m(s,\alpha)\,d\alpha=\cos\beta\,dE-\sin\beta\,dN .
```

We measure azimuth clockwise from north and traverse exterior rings clockwise and holes counterclockwise. The increment $d\alpha$ is signed and can change sign even along a single ring. With these conventions

```math
\int_S g\,dA=\oint_{\partial S}\left[\int_0^s g(r,\alpha)m(r,\alpha)\,dr\right]\,d\alpha .
```

The primitive vanishes at the origin. As in the parallel integral, we evaluate it along the entire path to each crossing. For example, a ray that enters at $s_1$ and leaves at $s_2$ contributes the primitive at $s_2$ less the primitive at $s_1$. The exterior stretch from zero to $s_1$ cancels. Further pairs of crossings account for islands and holes. In what follows we suppress the fixed azimuth in $m(s,\alpha)$.

The Hessian of half the squared distance, taken with respect to the origin, is

```math
H=u u^\mathsf{T}+\frac{s M_{12}}{m(s)}(I-u u^\mathsf{T}).
```

A displacement along the ray changes distance at unit rate. For a lateral displacement $\epsilon$ of the origin with initial direction parallel transported, the endpoint moves sideways by $M_{12}\epsilon$ to first order. To reach the same destination one must turn through $-M_{12}\epsilon/m(s)$. The resulting change of direction of an arrow of length $s$ accounts for the transverse term. At $s=0$ the Hessian is $I$ by continuity.

Starting at $C$, solve $\langle H\rangle\delta=\langle s u\rangle$ and follow the geodesic with initial tangent $\delta$ for unit time. Repeat until the next displacement has length below 1 µm. In evaluating the mean Hessian the factor $m$ in the area element cancels the denominator of its transverse component.

The C++ solver uses eight-point Gauss–Legendre quadrature along the rays and three or eight Gauss–Lobatto nodes per boundary segment after subdivision. Doubling the number of radial panels and using eight boundary nodes throughout left every printed coordinate of $F$ unchanged at ten places after the decimal point. Independent [meridian integration](code/review/frechet/check.py) at the rounded positions gave norms of $\langle s u\rangle$ below 0.005 mm. See the [refinement record](records/review/frechet/refined.csv) and [stationarity checks](records/review/frechet/checks.txt).

### An independent check by subdivision

As a further test we transferred the subdivision rule to local Lambert equal-area planes centred at $C$. Original geodesic edges were sampled every 100 m or less before projection, then the polygon was intersected with successively finer rectangular grids. The reference is the [C++ boundary result](records/geometric.csv), with angles printed to ten decimal places in degrees and ellipsoidal heights to a millimetre. At 1024 × 1024 cells the surface separations from these printed positions were 0.016 mm for [Poland](records/poland_grid_100.csv), 0.109 mm for [Antarctica](records/antarctica_grid_100.csv) and 1.208 mm for [Russia](records/russia_grid_100.csv). The corresponding height differences were 0.006, 0.331 and 0.514 m. Using the extra digits of the independent [geographic baseline](records/poles.csv) for Poland (`Geographic`, `moved_C_lon` and `moved_C_lat`) gives 0.014 mm in place of 0.016 mm. Agreement in surface position can thus be considerably closer than agreement in depth.

## S3. Point sampling in the 2025 study

References to pages and tables in this section concern [Pędzich (2025)](https://doi.org/10.2478/pcr-2025-0001). The study distinguishes the purposes of a marker on a map, acknowledges the treatment of boundary cells and considers alternatives including the pole of inaccessibility. The following comparisons concern the estimation of an area mean.

### Planar centroids

Pędzich mentions Albers when reviewing earlier work (pp. 3 and 5). His own comparison of map projections for Poland uses PL-1992, PL-LCC and PL-LAEA (Table 1). The national angular mean is calculated from a regular array of points on the ellipsoid (Table 4).

In the description on p. 7 the coordinates of the centroid of a polygon are identified with the means of its vertex coordinates. Inserting vertices along a straight side of a rectangle moves the vertex mean towards that side, although the rectangle and its area moments are unchanged. The [QGIS centroid operation](https://api.qgis.org/api/3.40/qgsgeometry_8cpp_source.html#l02632) uses [GEOS](https://libgeos.org/doxygen/classgeos_1_1algorithm_1_1Centroid.html), which calculates area moments for a polygon of positive area.

For the 2024 administrative polygon all three reconstructed centroids round to the coordinates in Table 1. The [published PL-1992 and PL-LAEA pairs](records/review/grids.txt), given to 0.1″, imply a separation of 227.15 m. Before rounding, our [reconstructed centroids](records/review/results.txt) are 226.23 m apart. The PL-1992 entry in Table 4, labelled as including territorial waters, repeats the coordinates of the administrative area in Table 1. Applying the same operation to the national polygon gives 52°11′27.8″ N, 19°21′20.7″ E, 8.72 km from the administrative result. The reason for the repeated entry remains open.

### A controlled extension of the array

The [point-grid reconstruction](code/review/grid.py) places its first point at 14° E, 55° N and advances eastwards and southwards. The nominal spacing of 15″ is $1/240$ of a degree. To allow for entry into software in decimal degrees, we tested both that value and 0.004167° (15.0012″). A point strictly inside the polygon carries the area of its entire quadrilateral. For equal angular increments $h$ in radians, the ellipsoidal weight at latitude $\varphi$ is

```math
w(\varphi)=h\int_{\varphi-h/2}^{\varphi+h/2}J(v)\,dv .
```

Six-point Gauss–Legendre quadrature evaluates the integral. The corresponding spherical weight is proportional to $\cos\varphi$. With the northernmost points at 55° N, their cells still extend half a step beyond that parallel. When adding northern rows we retained every original point with its original weight.

**Table S1.** Reconstruction using GRS80 and the 2024 boundaries. Only the last row adds points north of 55° N.

| Area | Spacing (°) | Points | Latitude N | Longitude E |
|:---|---:|---:|---:|---:|
| A | 1/240 | 2374352 | 52°05′49.5346″ | 19°24′20.6675″ |
| A | 0.004167 | 2373957 | 52°05′49.5720″ | 19°24′20.5987″ |
| B | 1/240 | 2443436 | 52°09′45.7120″ | 19°20′14.9325″ |
| B | 0.004167 | 2443034 | 52°09′45.7668″ | 19°20′14.8753″ |
| B extended | 0.004167 | 2444228 | 52°09′50.4672″ | 19°20′12.9059″ |

For the national latitude an exact 15″ step gives 45.7120″ in the seconds field, rounding to 45.7″. With the decimal step of 0.004167° the result is 45.7668″, rounding to the published 45.8″. Only the latter step with the 55° N limit reproduces both GRS80 pairs to their stated precision in this test.

The national polygon reaches 55.03605° N. Continuing the same array by 12 rows to 55.050004° N introduces 1194 points inside the polygon, displacing the mean by 150.03 m. The [extended mean](records/review/grids.txt) is 4.1846 m from the published 2026 case B position, by direct inverse geodesic. The published national estimates differ by 149.611 m. The change in sampling could therefore explain much of their separation, although the original sampling extent remains unconfirmed. A different comparison, with the continuous angular mean of the same 2024 polygon, gives distances of 149.80 m before extension and 4.19 m afterwards.

One discrepancy remains even for the administrative outline. On switching to spherical weights at the same locations we obtained 52°05′48.0″ N, compared with 52°05′48.9″ N in Tables 2 and 3. Switching between spherical and ellipsoidal weights in our reconstruction moves the point by 49.14 m in case A. The [detailed output](records/review/grids.txt) retains the other spacings, both weight conventions and the east and north components of the discrepancies.

## S4. Clipped cells in the 2026 study

References to equations, figures and tables in this section concern [Banasik, Kozioł and Kudrys (2026)](https://doi.org/10.2478/pcr-2026-0002). The 0.01° spacing follows the [GUGiK spatial reference models](https://www.gov.pl/web/gugik/modele-danych). The authors compare several ways of combining the cells and adopt variant IIIa for the national calculation. We distinguish the five-cell comparison, in which small differences of weights can have long lever arms, from the much larger set of cells covering a continuous territory.

### What the test of five cells measures

Figure 4 shows the arrangement of the five cells. Their midpoint coordinates in Table 1 (p. 21) place them 18″ east and north of their respective south-western corners. These corners are the four combinations of 14° and 24° E with 49° and 55° N and the point 19° E, 52° N. Each cell has angular width and height 0.01°. Variant I averages the coordinates of the five angular midpoints with weights given by the ellipsoidal areas. Variant II combines the planar centroids in a common projection and transfers the resulting point back to the ellipsoid. Variant III transfers the individual centroids back before averaging their geographical coordinates. The suffixes *a* and *b* identify planar and ellipsoidal area weights, respectively.

Reconstruction of variant I yields 51°50′44.3620″ N, 19°00′18.0000″ E. If each midpoint carries a particle with the same weight, the nearest point to the Cartesian centre of mass lies on the same meridian, 9522.935 m farther north. Both constructions work directly on the ellipsoid. The choice of variant I as the reference therefore matters to any ranking of alternatives.

Even for the angular mean there is a small distinction between the midpoint of a cell and the mean of the angles throughout it. Integrating a complete cell between parallels $`\varphi_s,\varphi_n`$ gives the longitude of its midpoint by symmetry, but its mean latitude is

```math
\bar\varphi_{\mathrm{cell}}=
\frac{\int_{\varphi_s}^{\varphi_n}v\,J(v)\,dv}
     {\int_{\varphi_s}^{\varphi_n}J(v)\,dv}.
```

Over the test cells $J$ decreases northwards. The latitude means lie 18.395 mm south of the midpoints in A and B, 22.923 mm south in C and D, and 20.506 mm south in E. The mean for the full five-cell area lies 20.507 mm south of variant I. These differences have a common sign, a consideration when assessing discrepancies of one or two centimetres.

### Lengths, trapezoids and the local Cartesian plane

The following checks concern the reasoning on pp. 16–19. The letters $a,b$ in the trapezoid calculation refer to base lengths, as in the paper.

- **Equation (1).** For a circular arc of length $d$ and radius $r$, the excess over the chord is $d-2r\sin(d/(2r))=d^3/(24r^2)+O(d^5/r^4)$. The leading term is one quarter of the value given by the printed formula. For a meridional increment of 0.01° on a sphere of radius 6371 km the difference is about 1.4 µm.
- **Equation (2).** For a 0.01° increment beginning at 52° N the spherical meridian and parallel lengths are 1111.949 and 684.584 m. The corresponding lengths on GRS80 are 1112.674 and 686.780 m. The arc–chord comparison on a given surface provides no estimate of the effect of replacing that surface by another.
- **Table 1, cell E.** Its northern side follows 52.01° N. Substitution into $\rho(\varphi)\pi/18000$ gives 686.6271 m, or 686.63 m to the nearest centimetre. The printed value is 686.23 m. The southern side agrees at 686.78 m. We have no evidence that the difference in the printed northern length entered the national calculation.
- **Equations (3) and (4).** The distance of a plane trapezoid's centroid from the longer base is $`h(a+2b)/[3(a+b)]`$. Its derivative with respect to $a$ is $`-hb/[3(a+b)^2]`$. The magnitude printed in (4a) omits the factor of three in the denominator, which reappears in the approximate expression (4b).
- **Equation (11).** With scale factors held fixed for a cell, the transformation is affine. It maps the midpoint of a rectangle to the midpoint of its image. Inverting it after taking the planar centroid recovers the original midpoint. The 2 cm displacement attributed to the local Cartesian plane requires some additional operation beyond this transformation.

### A projection and precision test

PL-LAEA preserves area ([Snyder, 1987](https://doi.org/10.3133/pp1395)). The terms *equiangular* and *equidistant* on p. 19 describe different properties. The discussion on p. 20 recognises a decimetre discrepancy for PL-LAEA in variant IIIa, consistent with the latitude difference of 23 cm in Table 2. On p. 23 the same variant appears in a comparison reporting maximum differences of 1–2 cm.

An equal-area projection preserves the area enclosed by the images of the sides. Replacing those images by straight segments joining the four projected corners introduces a small difference. To separate this geometrical effect from rounding, we computed each polygon twice, rounding the projected corners to 0.01 m only on the second occasion.

**Table S2.** Projected quadrilateral area minus ellipsoidal area, in square metres. The last column gives the printed differences for PL-LAEA.

| Cell | Full precision | Corners to 0.01 m | Published |
|:---|---:|---:|---:|
| A | −0.00370 | −5.524 | −6 |
| B | −0.00372 | 0.459 | 0 |
| C | −0.00363 | −0.985 | −1 |
| D | −0.00364 | −6.235 | −6 |
| E | −0.00368 | 3.892 | 4 |

Rounding the projected corners reproduces all five reported integer differences and increases the distance of the PL-LAEA IIIa result from variant I from 8.84 to 245.41 mm. A small change in the mass of one of five widely separated particles can appreciably alter their balance even when its own position hardly changes. The observed agreement indicates a possible numerical explanation, while the actual rounding sequence remains unknown.

A separate check concerns the expression of angular differences in metres. In PL-1992 variant IIb the latitude difference multiplied by 30 m per arcsecond gives the 9204.57 m reported in Table 2. The corresponding inverse geodesic distance is 9482.85 m, with an eastward component of only 0.032 m. The [calculation log](records/review/grids.txt) reports the geodesic components alongside the approximate conversions of 20 and 30 m per second of longitude and latitude.

### Reconstructing the national result

The authors compare PL-1992, PL-LAEA, Local-GK and Local-CTP (pp. 19–21) and report two extents of Poland using PL-LAEA and Local-GK (p. 22). Table S3 compares the angular means for the administrative area (A) and the full territory (B). The controlled comparison of two averaging rules below uses case B.

The [GUGiK model description, §1](https://www.gov.pl/attachment/fbba9e82-b615-4215-9162-f92376a20581) and p. 14 of the paper give 55° N as the nominal northern limit. Starting at 14° E, 49° N, we continued the same 0.01° lattice eastwards and northwards to cover the 2025 national polygon. Its northernmost cells end at 55.04° N. We clipped the cells in longitude and latitude before projection, counting each connected piece of positive area separately. The total consists of 421980 complete cells and 5099 pieces in 4870 boundary cells.

For Local-GK we project each piece with unit scale on the meridian midway between its extreme longitudes. For PL-LAEA all pieces are projected on the same plane. Planar areas provide the weights and planar centroids are transferred back to the ellipsoid.

A [check of the northern limit](code/review/grid.py) finds 183 complete cells and 90 clipped pieces north of 55° N. Omitting them leaves 426806 pieces and moves $Q$ by 161.04 m in Local-GK. The minimum complete cell area rises from 711965.16 to 712493.23 m². Only the extended calculation reproduces both the total count and the minimum printed on pp. 20–21. This supports an extension beyond the nominal limit in case B, independently of the point-sampling experiment in S3.

**Table S3.** Reconstruction of variant IIIa. The distance is from the published point for the corresponding case, measured before rounding the reconstructed coordinates.

| PRG | Case | Projection | Pieces | Area (m²) | Distance (m) |
|:---|:---:|:---|---:|---:|---:|
| 2024 | A | Local-GK | 414818 | 313933232104 | 0.324 |
| 2025 | A | Local-GK | 414819 | 313937282211 | 4.598 |
| 2025 | B | Local-GK | 427079 | 322720446573 | 0.0078 |
| 2025 | B | PL-LAEA | 427079 | 322720446922 | 0.0078 |

In case B the reconstructed Local-GK position is 52°09′50.5137″ N, 19°20′13.1125″ E. The two projections give results less than 1 mm apart. Although the piece count agrees, the areas fall short of the published totals of 322720452475 m² (Local-GK) and 322720452823 m² (PL-LAEA) by 5902 and 5901 m², respectively. The 7.8 mm discrepancy in position exceeds the contribution from rounding the published coordinates alone (S1).

For case A the authors report 414820 pieces and a Local-GK area of 313932947354 m² (pp. 20–21). The 2024 A01 reconstruction matches the 409833 complete cells. Its shortfall of two pieces is entirely at the boundary, with 4985 against 4987. Despite the lower count its total area is 284750 m² larger. The 2025 A01 layer gives 409837 complete cells and 4982 boundary pieces, with an excess area of 4334857 m². Its position differs by 4.598 m from the published one, compared with 0.324 m for 2024.

Of the 16 provincial records in the [2025 archive](data/README.md), 15 have `IIP_WERSJA` dates in November or December, after the paper's acceptance on 29 October 2025 (p. 12). We therefore treat this edition of A01 as a sensitivity test. A version date alone cannot establish that the geometry changed. The single 2025 A00 record used for case B is dated 27 January.

The published points A and B are 8.811 km apart, supporting the importance attached to delineation. Omitting all cells intersected by the boundary moves the published case B result by 294 m. Such an omission systematically removes a strip around the country. Point sampling retains some intersected cells with their full weights. The two experiments quantify different effects.

### Holding the weighted locations fixed

The 0.01° Local-GK reconstruction of case B gives 427079 weighted locations on the 2025 outline. Their angular mean and projected mass centre are 3264.999 m apart. The published Strzegocin and Nowa Wieś pairs are 3264.836 m apart. By comparison, the published angular means for the full territory in the 2025 and 2026 papers are only 149.611 m apart (S3).

Each finite grid in Table 1 of the article uses Local-GK. We kept both locations and weights fixed within each row. Let $q_i$ denote the inverse-projected coordinates of a piece's centroid. The calculations compared are

```math
\bar q_h=\frac{\sum_i w_i q_i}{\sum_i w_i},\qquad
\mu_h=\frac{\sum_i w_i X(q_i)}{\sum_i w_i}.
```

Here $X(q_i)$ is shorthand for the surface position with geodetic coordinates $q_i$. The reported distance is from the point with coordinates $\bar q_h$ to the nearest surface point to $\mu_h$. For [the final table](records/grid_values.csv) we summed translated offsets in extended precision. At 0.005° the separation is 3265.001496987 m, about 0.003 mm below the rounding threshold for 3265.002 m. The driver checks the displayed values for all four rows as well as differences from the stored results. The integral in the last row supplies the two reference positions. Its zeros are distances from each position to itself.

Changing the edge convention while holding the 2025 national vertices fixed provides another check. Replacing straight segments in longitude and latitude by shortest geodesics on GRS80 [moves the continuous means](records/review/results.txt) by 0.26253 m for $Q$ and 0.26038 m for $C$. Both move in nearly the same direction. Their separation decreases from 3265.0024 to 3265.0005 m, a change of only 0.0019 m.

Independent [area and moment checks](records/review/checks.txt) compare Green integrals, direct interior integration and analytic rectangles. The residuals quoted to millimetres describe the chosen numerical model. They cannot establish centimetre accuracy of an observed geographical boundary.

## S5. The size and direction of the differences

### From the angular mean to the mass centre

Let $(\bar\varphi,\bar\lambda)$ be the coordinates of the angular mean $Q$ in a continuous chart. Expand $X$ about this pair and resolve the result in the unit east and north directions at $Q$. The linear terms have zero mean. To second order the displacement of the nearest surface point is the tangent component of $\mu-X(Q)$, since the derivative of nearest-point projection at a surface point is orthogonal projection onto its tangent plane.

For east, only the mixed derivative contributes, through $\rho'=-M\sin\varphi$. For north, the two pure second derivatives contribute $M'$ and $\rho\sin\varphi$, respectively. Primes denote derivatives with respect to latitude. Thus, to second order,

```math
\begin{aligned}
 \Delta E &\simeq -M\sin\bar\varphi\,\mathrm{Cov}(\varphi,\lambda),\\
 \Delta N &\simeq \tfrac12 M'\,\mathrm{Var}(\varphi)
 +\tfrac12\rho\sin\bar\varphi\,\mathrm{Var}(\lambda).
\end{aligned}
```

The coefficients are evaluated at $\bar\varphi$ and the moments use ellipsoidal area. On a sphere $M'$ vanishes. The terms involving the spread in longitude and the covariance of the two angles remain. For Poland in 2018 the prediction in metres is $(1259.95, 3018.61)$, compared with $(1260.17, 3012.00)$ along the initial bearing of the geodesic from $Q$ to $C$. For comparison, the initial components from the published Strzegocin position to Nowa Wieś are 1260.33 m east and 3011.76 m north. The [continuous calculation on the 2018 outline](records/review/results.txt) places $Q$ 0.176 m from the printed Strzegocin position and $C$ 0.121 m from the printed Nowa Wieś position. S4 compares the same published positions with estimates from the clipped grid on the 2025 outline.

### From the mass centre to the intrinsic mean

Follow a unit-speed geodesic from $C$ in direction $u$ and write $W=\mathrm{diag}(1/N,1/M)$ for the derivative of the outward normal in the east and north directions at $C$. The acceleration in space is normal to the surface and at $C$ equals $-\kappa n$, where $\kappa=u^\mathsf{T}Wu$. Differentiating once more gives a tangential component $-\kappa Wu$. If $\Pi$ is orthogonal projection onto the tangent plane at $C$, the chord therefore satisfies

```math
 \Pi(X-C)=s u-\tfrac16 s^3\kappa Wu+O(s^4/a^3).
```

The mean on the left vanishes because $\mu-C$ is normal to the ellipsoid. For a small region of radius $\ell$ around $C$, the mean Hessian in S2 is $I+O(\ell^2/a^2)$. The leading term of the geodesic displacement from $C$ to $F$ is consequently $\langle s^3\kappa Wu\rangle/6$. On a sphere this reduces to $\langle s^3u\rangle/(6a^2)$. Opposite directions at equal distances cancel in this vector average while reinforcing each other in their contribution to depth.

**Table S4.** Cubic prediction and computed displacement from $C$ to $F$, in metres. The components resolve the displacement along its initial bearing. The row links give the numerical integrations at two orders.

| Region | Predicted east | Predicted north | Predicted length | Computed length |
|:---|---:|---:|---:|---:|
| [Poland](records/poland_objective.csv) | 0.046 | −0.345 | 0.348 | 0.358 |
| [Antarctica](records/antarctica_objective.csv) | −93.004 | −1005.519 | 1009.811 | 1002.191 |
| [Russia](records/russia_objective.csv) | −3884.848 | 3914.501 | 5515.012 | 5522.453 |

The close agreement for Antarctica and Russia is empirical and supplies no general bound for a continent. Restricting Antarctica to land increases the separation from 1.002 to 1.723 km. The 2020 outline of Russia gives 5.509 km in place of 5.522 km.

### A distance between centres and a change of objective

For an application concerned with travel, consider the root-mean-square geodesic distance $R(P)=\langle d_E(P,X)^2\rangle^{1/2}$ and its excess over the minimum, $\Delta(P)=R(P)-R(F)$. Moving from $Q$ to $F$ in Poland takes us more than three kilometres, yet the root-mean-square distance decreases by only 22.82 m. Moving from $C$ to $F$ reduces it by less than a micrometre. Near a smooth minimum the change in the objective is second order in displacement.

**Table S5.** Root-mean-square distances and increases in metres for the original territories. $T$ denotes the angular mean using the Jerusalem graticule with the original area weights, expressed back in geographical coordinates (S6). The Antarctic mean parallel supplies no unique $Q$ at which to evaluate the objective.

| Region | $R(F)$ | $\Delta(C)$ | $\Delta(Q)$ | $\Delta(T)$ |
|:---|---:|---:|---:|---:|
| Poland | 233478.49 | 0.00000027 | 22.82 | 37.32 |
| Antarctica | 1556054.63 | 0.32 | — | 1283.62 |
| Russia | 2164146.86 | 6.89 | 93099.58 | 3900.70 |

## S6. Jerusalem as the pole

### The initial graticule

Fixing a half-open interval of length 360° assigns a longitude to every point off the poles and hence gives an arithmetic mean, even if the cut splits the region. The poles have zero area. For Poland we use ordinary latitude and longitude. For Russia we choose the interval [−75°, 285°), which keeps the cut outside all the components, including the islands. Equivalently, we form signed longitudes relative to 105° E and then add 105° to their mean. Any uniform addition to a continuous longitude coordinate commutes with its mean.

For any region, suppose the beginning of a 360° longitude interval advances from −180° to $c$. Write $p(c)$ for the fraction of the area swept over by the cut. With a fixed reference for the numerical labels, that fraction acquires an extra full turn. The unrolled mean changes by

```math
 \bar\lambda_c-\bar\lambda_{-180^\circ}=360^\circ\,p(c).
```

Since every meridian has zero area, $p(c)$ is continuous. It takes every value between zero and one in a full turn, even though it remains constant while the cut crosses an empty sector. If the cut is allowed to pass through the region, every point on the parallel of mean latitude is attainable. If the cut stays within a single empty sector, the mean is unchanged.

Antarctica contains a neighbourhood of the South Pole. There is no empty sector in the geographical graticule and hence no choice of cut that keeps the territory together. For this case we report just the mean latitude, 76.5234881° S, and leave the longitude unspecified.

There is a useful exact lower bound on distance to that parallel. The metric gives $`ds\geq M\,|d\varphi|`$ along any path. Integration shows that a meridian segment attains the minimum over the whole parallel. For $C$ this segment measures 1040752.882 m. Table 2 of the article rounds the lower bound down to 1040752 m, keeping the inequality valid even at the nearest point. The value comes from `from_Q_parallel_m` in the Antarctic $C$ row of [the position file](records/centres.csv). Whenever an oblique graticule supplies a single point for Antarctica we can likewise compare it with the closest possible point of the original parallel. No longitude has to be chosen.

### Orientation of the oblique graticule

The [Hereford *Mappa Mundi*](https://themappamundi.co.uk/), made around 1300, places Jerusalem at the centre of the inhabited world. This medieval map suggested the choice of pole. In the calculation we take the unit normal at 31.78° N, 35.22° E as the new polar axis. The displacement of an angular mean depends on the chosen direction. This example tests whether the displacement can occur for a continuous graticule.

At Jerusalem take the local unit vectors east, north and outward normal, in that order, as the rows of the rotation $U$, common to the three regions. With $`\lambda_p,\varphi_p`$ denoting the coordinates of the point, the first two rows are

```math
\begin{aligned}
e_p&=(-\sin\lambda_p,\cos\lambda_p,0),\\
t_p&=(-\sin\varphi_p\cos\lambda_p,-\sin\varphi_p\sin\lambda_p,\cos\varphi_p).
\end{aligned}
```

Write $n'=Un=(x,y,z)^\mathsf{T}$. The new angles are $\lambda'=\mathrm{atan2}(y,x)$ and $\varphi'=\mathrm{atan2}(z,\sqrt{x^2+y^2})$. The Jerusalem graticule is continuous over all three study regions. In this frame $y$ is strictly positive over Poland and Russia and negative over Antarctica. The smallest certified boundary margin in absolute value exceeds 0.172. The estimate uses the bound $`1/[a(1-e^2)]`$ on the rate of change of the normal per metre and the 5 km maximum distance to a boundary sample. The corresponding hemispheres contain the smaller interiors and the signed fans used in the independent integrations. The [margin record](records/poles.csv) includes the bounds, orders and arc lengths.

### Changing the axes

The same sheet in the rotated frame consists of points $UX(n)$ on $UE$. Its normal directions have components $Un$. We average their two angles with the original area measure and form a normal $n_T$ from those mean angles. The point reported back on the original map is $T=X(U^\mathsf{T}n_T)$.

For Poland the [positions](records/centres.csv) labelled `Q` and `T` are 7035.015 m apart on the August 2018 territory. Querying the December 2026 cadastral map in PL-1992 through GUGiK’s `GetRegionByXY` service places [the original mean in Strzegocin](https://uldk.gugik.gov.pl/?request=GetRegionByXY&xy=523042.092,477601.449,2180&result=region,commune,teryt) (100206_2.0027) and [the returned mean in Śródmieście](https://uldk.gugik.gov.pl/?request=GetRegionByXY&xy=523148.604,484630.779,2180&result=region,commune,teryt) (100201_1.0005), in the city of Kutno. The 6948.216 m displacement to `Q_relocated` belongs to the different experiment below.

This experiment introduces oblique angles on the directions of the normals. Geodetic coordinates referred to the symmetry axis of the ellipsoid itself would stay unchanged if that axis and the origin of longitude moved with the body. Projecting data into a different map and faithfully converting them back before averaging would also recover the original $Q$.

The geometric positions in the rotated frame are exactly $UC$ and $UF$. The first assertion follows from linearity of the integral and preservation of straight-line distances. The second follows because a rotation gives a length-preserving bijection between surface paths, preserving area at the same time. Inverse rotation therefore recovers both original points. This equality is a geometrical identity for the same sheet at every orientation.

### Moving a territory over the reference ellipsoid

The second experiment reads the very same rotated angles as ordinary geodetic coordinates on the original GRS80 ellipsoid. Define the mapping $L_U$ by

```math
L_U(X(n))=X(Un),\qquad L_U^{-1}=L_{U^\mathsf{T}} .
```

On a sphere $X(Un)=UX(n)$. On an oblate ellipsoid that identity generally fails. If the solid angle occupied by a small set of normals is $d\Omega$, the ellipsoidal area is $`MN\,d\Omega`$. With $D'=1-e^2(Un)_z^2$, the ratio of corresponding areas on the two sheets is

```math
j(n)=\frac{dA'}{dA}=\frac{M'N'}{MN}
=\left(\frac{D}{D'}\right)^2 .
```

The relocated region has uniform surface density in its own right. In particular, its Cartesian mean is

```math
 \mu'=\frac{\langle j(n)X(Un)\rangle}{\langle j(n)\rangle}.
```

The same factor $j$ weights the mean of the new angles. For the intrinsic mean the minimisation problem becomes

```math
 F'=\underset{P\in E}{\arg\min}\,
 \frac{\langle j(n)d_E(P,X(Un))^2\rangle}{\langle j(n)\rangle}.
```

Attaching the original mass to each moving element would leave a different density on the new region.

We apply the inverse map to the **surface** positions $Q',C',F'$ before measuring their displacements on the original ellipsoid. In particular, $C'$ is obtained by projecting $\mu'$ onto $E$ before taking its normal. We denote the recovered points by $`Q^*,C^*,F^*`$. Distances in Table 3 of the article and in S7 compare each recovered point with the original centre of the same kind.

### Integration along the transformed curves

[The rotation experiment](code/paper/src/rotate.py) follows each original shortest geodesic continuously. Simply joining the transformed vertices by new geodesics would add a further change of boundary. In a continuous oblique chart we accumulate signed meridian strips from a nearby parallel $\varphi'_0$. For clockwise exteriors the integral has the form

```math
 \oint_{\partial S}\left[\int_{\varphi'_0}^{\varphi'}
 g(v,\lambda')\,w(v,\lambda')\cos v\,dv\right]\,d\lambda'.
```

With $h=(\cos v\cos\lambda',\cos v\sin\lambda',\sin v)^\mathsf{T}$ and $k=a^2(1-e^2)$, the weights for the original sheet and the relocated sheet are respectively

```math
w_{\mathrm{original}}=\frac{k}{[1-e^2(U^\mathsf{T}h)_z^2]^2},
\qquad
w_{\mathrm{moved}}=\frac{k}{[1-e^2 h_z^2]^2}.
```

For the unrotated Antarctic region we take the primitive from the South Pole, where it vanishes. We evaluate its latitude moment without forming a longitude moment.

To calculate the intrinsic mean of the relocated sheet, the tangent must be transformed as well. If the original boundary has forward azimuth $\gamma$, local east and north vectors $e,t$, and length differential $ds$, then

```math
 dn=\left(\frac{\sin\gamma}{N}e+\frac{\cos\gamma}{M}t\right)ds .
```

At the new point its physical displacement in the two local directions $e',t'$ is

```math
 dE'=N'e'\cdot U\,dn,\qquad dN'=M't'\cdot U\,dn .
```

[The C++ adapter](code/paper/src/transport.cpp) passes these weighted components and the transformed positions directly to the same geodesic solver used in S2. There is no need to fit a polygon to the new curves.

### Reading the coordinates on a sphere

For the [spherical calculation](code/paper/src/sphere.py) we identify every point $X(n)$ of the original sheet with $R n$, using $R=6371$ km as in [Pędzich (2025, p. 14)](https://doi.org/10.2478/pcr-2025-0001). Thus latitude and longitude keep their numerical values. A GRS80 edge traces the continuous curve of its normals on the sphere. Joining just the endpoints by a great circle would prescribe a slightly different curve.

This construction differs from the authalic sphere used for the maps. Here each element carries its new spherical area $`R^2\,d\Omega`$, so its relative weight changes on replacing the ellipsoid by the sphere. Once on the sphere, every rotation preserves both the weight and the lengths of curves, since $R(Un)=U(Rn)$. Projecting the Cartesian mean radially and minimising mean squared great-circle distance therefore commute with rotation. The original and the returned positions of $C$ coincide, as do those of $F$. This comparison uses each centre's own spherical starting point.

For the angular moments the meridian primitives are particularly simple. At fixed longitude the area and latitude integrands on the unit sphere have antiderivatives

```math
 \int \cos v\,dv=\sin v,\qquad
 \int v\cos v\,dv=v\sin v+\cos v .
```

The longitude moment follows by multiplying the area primitive by the longitude of the meridian. The radius cancels from the means. We calculate the spherical mass centre independently of these angular moments. With $\Gamma$ the boundary on the unit sphere and clockwise exterior rings, Stokes' theorem gives

```math
 V=\int n\,d\Omega=-\frac12\oint_{\Gamma}(n-n_0)\times dn,
 \qquad C=R\,\frac{V}{\|V\|}.
```

Subtracting a constant vector $n_0$ near the region reduces cancellation and contributes zero around every closed ring.

For the intrinsic mean we work in angular distance on the unit sphere. Let $\theta$ be the arc length to a boundary point along the ray of initial azimuth $\alpha$, with initial unit tangent $u$. In S2 the reduced length and geodesic scale now become $\sin r$ and $\cos r$. The radial integrals for area, the first geodesic moment and the transverse part of the Hessian are

```math
\begin{aligned}
B_0 &= \int_0^\theta\sin r\,dr=1-\cos\theta,\\
B_1 &= \int_0^\theta r\sin r\,dr=\sin\theta-\theta\cos\theta,\\
B_2 &= \int_0^\theta r\cos r\,dr=\theta\sin\theta-B_0 .
\end{aligned}
```

We integrate $B_1u$ and $`B_0uu^\mathsf{T}+B_2(I-uu^\mathsf{T})`$ against $d\alpha$ on the contour and take the Newton step as in S2. All three outlines fit inside spherical balls of angular radius less than $\pi/4$. Indeed, the bound in S2 on variation of the normal gives an angular radius at most $`4183\,\mathrm{km}/[a(1-e^2)]<0.661`$ radians. The intrinsic minimum is unique.

We computed $C$, $F$ and $Q$ independently in the original and the Jerusalem frames. Applying $U^\mathsf{T}$ to the results in the latter frame gives the coordinates for comparison. The radius appears again when converting angles to distances. For two unit vectors $p,q$ the distance is $`R\,\mathrm{atan2}(\|p\times q\|,p\cdot q)`$.

## S7. Comparing the ellipsoid and the sphere

The [summary of displacements](records/shifts.csv) compares each result with the original centre of the same kind on the same surface. All results are expressed back in the original coordinates. For the Antarctic angular mean, parentheses indicate the distance to the nearest point of the original mean parallel. This is a lower bound for any choice of its longitude.

**Table S6.** Changes on GRS80 with Jerusalem as the pole. The first distance is the shift of the angular mean under a change of axes alone. The three starred distances refer to relocation on fixed GRS80. Distances are in kilometres, with area change in per cent.

| Region | Axes only | Area (%) | $`Q^*`$ | $`C^*`$ | $`F^*`$ |
|:---|---:|---:|---:|---:|---:|
| Poland | 7.035015 | +0.292 | 6.948216 | 0.147364 | 0.147349 |
| Antarctica | (1001.125) | −0.938 | (1002.278) | 2.384 | 2.380 |
| Russia | 773.120 | −0.428 | 773.007 | 11.337 | 11.207 |

The [ellipsoidal record](records/poles.csv) includes one baseline and the Jerusalem calculation per region. Its `chart_lon` and `chart_lat` fields give the result of angular averaging with the original area weights. For the oblique graticule this is $T$ in Table S5. Fields beginning with `moved_` refer to relocation. Distances from the Antarctic angular mean are left blank where no unique point exists.

**Table S7.** Angular mean on the sphere of radius 6371 km, before and after the change of pole. Latitudes and longitudes are in degrees, north and east positive. The final column gives great-circle distances in kilometres.

| Region | Initial lat. | Initial lon. | Returned lat. | Returned lon. | Shift of $Q$ |
|:---|---:|---:|---:|---:|---:|
| Poland | 52.1635747 | 19.3371646 | 52.2267846 | 19.3392049 | 7.030004 |
| Antarctica | −76.5204464 | — | −85.4861608 | 73.7082941 | (996.942) |
| Russia | 60.3045463 | 97.8280575 | 67.2174583 | 96.4796380 | 771.488 |

The [spherical record](records/sphere.csv) includes both geometric centres. Their computed displacements on return are below 0.001 mm. The small non-zero values measure numerical error in a comparison whose exact result is zero. The meridians still converge, and Poland's angular mean moves 7030.004 m on the sphere. This is 81.788 m more than for relocation on GRS80 and 5.012 m less than for the change of axes alone on GRS80.

Each length uses the initial mean and the metric of its own surface. Subtracting these lengths does not isolate a contribution from flattening. Even on GRS80 the two shift lengths differ by 86.80 m, whereas the two endpoints are 99.85 m apart. In the [Poland, Jerusalem row](records/poles.csv) the lengths are `chart_Q_m` and `moved_Q_m`. An inverse geodesic between the corresponding `chart` and `moved_Q` positions gives the endpoint distance.

### Numerical checks

For the [ellipsoidal](code/paper/src/rotate.py) and [spherical](code/paper/src/sphere.py) pole experiments we halved the maximum boundary panel length from 5 to 2.5 km. On both surfaces the Gauss–Legendre order along each panel rose from three to five for Poland and Russia and from two to three for Antarctica. On the ellipsoid we also raised the meridian order from ten to sixteen and doubled the number of radial panels for the intrinsic mean of the relocated area. On the sphere both the meridian and radial primitives are analytic. The recorded changes of position under refinement were below 0.001 mm.

An [independent calculation](code/paper/src/verify_rotation.py) uses a signed fan of great circles on the unit sphere of normals, integrating solid angle and multiplying by the appropriate product of curvature radii at each interior node. The fan originates at the original normal to $C$ for Poland and Russia and at the geographic South Pole for Antarctica. The latter choice makes ordinary latitude linear in the fan angle. At each node we calculate angular moments, Cartesian positions and initial geodesic velocities from the candidate intrinsic mean. Weighting solid angle by $MN$, $M'N'$ or $R^2$ tests the original ellipsoid, the relocated territory and the sphere, respectively.

The [independent checks](records/poles_check.csv) give relative area discrepancies below $2\times10^{-13}$, discrepancies in $Q$ below 0.001 mm and residual mean velocities shorter than 0.005 mm. Discrepancies in $C$ are below 0.005 mm. In Poland `chart_C_check_m` corresponds to 0.00388 mm. This comparison includes rounding the baseline C++ coordinates to ten decimal places in degrees (S2). These comparisons test the integrals and transformations. The calculations share boundary files and underlying geodesic algorithms.

For the results in S5, [a separate integration](code/paper/src/objectives.py) divides Cartesian positions by $a,a,b$, projects the resulting unit sphere onto a Lambert equal-area plane and integrates over signed triangles. For auxiliary vertical coordinate $z$, the Jacobian returning unit-sphere area to GRS80 is $`a^2\sqrt{(b/a)^2+[1-(b/a)^2]z^2}`$. Inverse geodesic distances are evaluated directly at interior nodes. The resulting moments test both the distances and the approximation in Table S4.

## S8. Reproducing the calculations

### Reading the numerical record

The tables are available without running software. The [geometric record](records/geometric.csv) retains the source filenames, heights, geodesic objectives and diagnostics. In [the list of positions](records/centres.csv), `G1000` is the estimate obtained by applying the Albers procedure of *Delta* to the August 2018 boundary, `Limit` its continuous Albers-chord reference, `N18` the published coordinates in Nowa Wieś and `P25` and `B26` the national results of the two later studies. Fields labelled `grid_100` and `grid_250` refer to maximum edge lengths in metres before projection for the separate Lambert checks. [Diagnostics](records/diagnostics.txt) record distances to the published positions.

[Meus (2022, p. 5)](https://www.fig.net/resources/proceedings/fig_proceedings/fig2022/papers/ts05d/TS05D_meus_11377.pdf#page=5) gives the Nowa Wieś position as 52°11′27.95″ N, 19°21′19.46″ E. For the full territory of August 2018 with geodesic edges, subtracting these angles from each result gives differences in latitude and longitude of +0.00377″ and −0.00175″ for $C$, and −0.00771″ and +0.00083″ for $F$. All four differences have magnitudes below 0.01″. The latitude of $F$ rounds to 27.94″ in the seconds field.

For the [December 2026 full territory](records/poland_centres.csv) the corresponding differences in latitude and longitude are +0.00391″ and −0.00648″ for $C$, and −0.00757″ and −0.00390″ for $F$. The [reproduction script](reproduce.py) checks the 0.01″ tolerance against the printed Nowa Wieś position for both dates before rounding.

Comparing the two August 2018 estimates **with each other** gives a latitude difference of 0.01148″. In the latitude seconds field, 27.95377″ and 27.94229″ round to 27.95″ and 27.94″. Both longitudes round to 19°21′19.46″ E. Thus our two estimates agree with each other within 0.01″ per coordinate only when the seconds are rounded separately. Meus (2019, §4) reports agreement within 0.01″ but gives one pair of coordinates and no rounding protocol. Neither the calculation of his second estimate nor the basis of comparison can be recovered from that statement (S2). The later [account of GNSS setting-out (p. 6)](https://www.fig.net/resources/proceedings/fig_proceedings/fig2022/papers/ts05d/TS05D_meus_11377.pdf#page=6) concerns the establishment of the site. An independent survey would be needed to confirm the present position of the column.

For the same 2018 boundary the C++ solver reports a separation of 0.358092468 m between $C$ and $F$. The inverse geodesic between the two coordinate pairs printed by the C++ program to ten decimal places in degrees gives 0.358099 m. Both round to 0.358 m. Using the seven decimal places displayed in Table 2 instead gives 0.359271 m. This is why the distances in the article are calculated before tabular rounding.

### Running from a checkout or the portable archive

For the article version, clone [the repository](https://github.com/develancer/srodek) and select the revision printed under *Data and software*. In the commands below, replace `REVISION` by that commit ID. The article link contains the full ID. A fresh clone otherwise follows the latest development branch.

```sh
git clone https://github.com/develancer/srodek.git
cd srodek
git checkout --detach REVISION
cd supplement
```

If you have the portable numerical archive, open its `calculations` directory and skip the Git commands.

For a quick offline check, run `python3 reproduce.py --check-records` in the directory containing this file. This requires only the Python standard library. The check verifies the file hashes, the displayed values in Table 1, the comparison with Nowa Wieś, the minimum distance to the Antarctic mean parallel, the shifts for Jerusalem on both surfaces and the Polish results for both dates. It also checks the reported distances against the curvature bounds in S2. Applied to the angle between two surface normals, the smallest and largest radii bound the geodesic distance from below and above. For the original Antarctic mean parallel we use the normal on the meridian of the point being tested.

The modern program needs a C++11 compiler, Make, GeographicLib, PROJ and Shapelib with development headers. OpenMP is optional. The Python dependencies were tested with Python 3.12. The [boundary data guide](data/README.md) lists the Polish source layers supplied with the code. The international comparison downloads the three [external packages](data/external.csv) from SCAR and the World Bank on first use. Allow several gigabytes of free disk space and memory.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements-computation.txt
python reproduce.py --threads 6
```

[The driver](reproduce.py) copies the numerical sources into `work/`, builds a separate calculator and adapter, runs the program tests and compares the new results against the reference files. Fresh table data appear under `work/paper/data/` and four illustrations under `work/paper/figures/`. Use `--serial` if the compiler lacks OpenMP.

The offline command `python reproduce.py --poland-only` rebuilds the two sets of Polish outlines and repeats S9. To run the S3 and S4 reconstructions offline without compiling the calculator, use the [Polish data preparation instructions](data/README.md#preparing-the-outlines) and the following commands.

```sh
python reproduce.py --poland-only --inputs-only
python work/review/compare.py
python work/review/grid.py
```

The first command stages the inputs and scripts. The second includes the controlled change of boundary edges, the Albers cell size and the printed-angle comparisons. The third repeats the point sampling, clipped cells and northern-limit tests. The full `python reproduce.py --inputs-only` also prepares the Antarctic and Russian polygons. The driver checks downloaded and cached files against the byte counts and SHA-256 digests in [external.csv](data/external.csv).

The [Polish source checksums](data/poland.sha256) cover the original files, including the December 2026 service responses. The [prepared input checksums](records/inputs.sha256) cover the geometry and projections used for the calculations. Separate checksums identify the [analysis scripts and records](records/snapshot.sha256) and the [C++ calculator](records/engine.sha256). The script reports when the calculator differs from that used for the article. Library versions, ring order and file serialisation can affect the processed geometry hashes. The [drawing script](code/paper/src/prepare_land.py) recreates the land shading in Figure 2 from the full-resolution 2018 land outline.

### Repeating the grid method of Różański (2018)

The default full run uses the [saved seven-column result](records/legacy_1000.txt). To repeat the calculation, use the [source at tag `2018.1`](https://github.com/develancer/srodek/blob/2018.1/srodek.cpp) from the repository. The portable `computational-supplement.zip` includes the same file as `calculations/legacy.cpp`, so **omit the first command in the portable archive**. Run the following in `supplement/` or `calculations/` with the environment above activated. Only the historical program needs MPI and Boost.Geometry.

```sh
git show 2018.1:srodek.cpp > legacy.cpp
mpic++ -std=c++14 -O2 -include list -DMajorRadius=EquatorialRadius legacy.cpp -o legacy -lshp -lGeographicLib -lm
python reproduce.py --poland-only --legacy-exe ./legacy
```

The extra include supplies a standard header needed with current Boost versions. The definition of `MajorRadius` uses the name `EquatorialRadius` in GeographicLib 2.3. On older versions that provide `MajorRadius()` omit the definition. The older linker flag may be `-lGeographic`.

The driver stages the original PL-1992 files under `work/audit/data/`, resolves the executable path and runs it from `work/audit/` with the sole argument `1000`. Release `2018.1` opens `data/Państwo.shp` and inverts PL-1992 internally. It accepts no input filename. The driver saves the output as `work/paper/data/legacy_1000.txt` and checks the distance to the continuous Albers result directly on GRS80. Omit `--poland-only` to include this run in the full international comparison.

For a standalone check without compiling the modern calculator, use the same `legacy` executable and run

```sh
python reproduce.py --poland-only --inputs-only
(cd work/audit && ../../legacy 1000)
```

The saved calculation uses one MPI rank. This run establishes the behaviour of release `2018.1` with the archived layer and specified grid. S2 explains the unresolved differences from the cell size and depth in Meus (2019). Changes in summation order can affect the final decimal digit. An eight-rank check gave longitude 19.3554050629° E in place of 19.3554050628° E, a difference of about 0.007 mm. Both results lie within 0.02 mm of the continuous estimate with straight Albers edges. This test concerns the surface position, with the printed angles as inputs.

The article and this supplement distinguish the two geometric objectives from the numerical rules used to evaluate them. The program's separate geometric median option is outside this comparison.

## S9. Three outlines of Poland in December 2026

The geodesic distance from the centre of the land area at Goślub to the administrative centre at Siemieniczki is 1.74 km. From there to the centre of the full territory at Nowa Wieś it is a further 8.72 km. To the nearest 10 m, both distances are the same whether we use the surface projection of the centre of mass or the intrinsic mean.

For the 2026 land outline we started with the union of the 16 voivodeships. We removed the territorial sea supplied by [GUGiK’s PRG service](https://ogcapi.geoportal.gov.pl/res/ims/maps/PRG/apiFeatures/collections?f=html) and the internal marine waters from **W03 dated 7 May 2026** in the [PRG special boundaries archive](https://www.geoportal.gov.pl/pl/dane/panstwowy-rejestr-granic-prg/#paczki-danych).

The [collection descriptions](data/README.md#the-december-2026-snapshot) retrieved on 18 December advertise CRS84 (WGS 84 longitude and latitude) for delivery. We treated the returned angles as ETRS89 without a datum transformation, including when combining them with W03. The metadata alone do not establish whether the service transformed the stored coordinates before delivery.

**Table S8.** Centres in Table 4 of the article, based on boundaries retrieved on 16 December 2026. The last column gives the geodesic distance from the same centre for the corresponding 2018 outline.

| Outline | Cadastral district | Centre | Latitude (°N) | Longitude (°E) | From 2018 (m) |
|:---|:---|:---:|---:|---:|---:|
| Full | Nowa Wieś | $C$ | 52.19109831 | 19.35540375 | 0.090 |
| Full | Nowa Wieś | $F$ | 52.19109512 | 19.35540447 | 0.090 |
| Administrative | Siemieniczki | $C$ | 52.12395261 | 19.42107197 | 1065.134 |
| Administrative | Siemieniczki | $F$ | 52.12394923 | 19.42107071 | 1065.008 |
| Land | Goślub | $C$ | 52.10945868 | 19.43071317 | 6.562 |
| Land | Goślub | $F$ | 52.10945638 | 19.43071154 | 6.562 |

The coordinates are geodetic angles on GRS80. We retain eight decimal places to distinguish the computed positions. Locating any of them on the ground would require a survey. The [coordinate file](records/poland_centres.csv) and [GeoPackage](records/poland_centres.gpkg) give the communes and cadastral district identifiers for all twelve positions. For **both boundary years** we queried the same cadastral map on 16 December 2026 using [GUGiK’s GetRegionByXY service](https://uldk.gugik.gov.pl/opis.html). The [calculation script](code/review/poland.py) stores these names and codes as constants so that later queries cannot silently change them. The [GIS export](code/review/poland_gis.py) assigns ETRS89 (EPSG 4258) to both point layers, one for each year, in accordance with the working convention above.

### What changes when the boundary changes?

The administrative area grew by 1236 km² between the two editions, largely because waters of Puck Bay and the Gulf of Gdańsk were assigned to coastal communes in 2023 (S1). Both administrative centres moved about 1.065 km from Balków into Siemieniczki, with initial bearings about 9.2° west of north. For $C$ the initial displacement components are 1051 m north and 171 m west. These waters already formed part of the full territory. Under the ETRS89 assumption the two full-territory files give a difference of 9 cm for each centre at Nowa Wieś. This comparison alone cannot establish a physical displacement. Measured from the printed Nowa Wieś pair, the distances to $C$ and $F$ were 0.121 and 0.239 m for August 2018 and 0.173 and 0.245 m for December 2026.

**Table S9.** Ellipsoidal areas and geodesic distances between the two centres for each outline. The final column gives the separations in Table 4 of the article.

| Outline | Area in 2018 (km²) | Area in 2026 (km²) | $C$ to $F$ in 2018 (m) | $C$ to $F$ in 2026 (m) |
|:---|---:|---:|---:|---:|
| Full | 322720.426 | 322720.321 | 0.358 | 0.358 |
| Administrative | 312700.944 | 313937.357 | 0.302 | 0.386 |
| Land | 311896.561 | 311902.763 | 0.279 | 0.279 |

### Which boundaries were used?

For 2026 we took the state polygon and the union of the 16 voivodeships from [GUGiK’s PRG service](https://ogcapi.geoportal.gov.pl/res/ims/maps/PRG/apiFeatures/collections?f=html). The state record dates from 28 July and the most recent provincial records from 16 December. The full territory includes the territorial sea and internal marine waters. To obtain the land area, including lakes and rivers, we subtracted both marine layers from the administrative polygon. We performed the overlay in longitude and latitude and joined successive vertices of the resulting rings by shortest geodesics on GRS80. The areas in Table S9 are computed from these polygons. [Statistics Poland (2026, pp. 17–18)](https://publikacje.new.stat.gov.pl/sites/default/files/2026-08/concise_statistical_yearbook_of_poland_2026_21.08.pdf#page=20) reports 311902 km² of land and 313937 km² of administrative area as at 1 January.

Two [checks on the land outline](records/poland_controls.csv) illustrate the importance of the source date. Subtracting the same marine polygons from the state polygon changes either centre by less than 1 mm. In the second check (`older water polygons`) we kept the administrative boundary and the territorial sea fixed. Replacing W03 alone with the nine internal water polygons dated 2017 and 2018 available through the PRG service moves both points by 6.42 m. The resulting $C$ and $F$ lie 0.151 m from their respective 2018 land positions. The 6.56 m difference in Table S8 therefore depends strongly on how the two land outlines were delineated.

For August 2018 we used the state boundary and the outer boundary of the union of the 16 voivodeships in the [PRG archive](https://www.geoportal.gov.pl/pl/dane/panstwowy-rejestr-granic-prg/#dane-archiwalne), together with the author’s original land polygon of 100745 vertices (S1). The difference for land thus includes changes in delineation. The administrative comparison starts with the August 2018 recalculation. The [January example in *Delta* (p. 16)](https://www.deltami.edu.pl/media/articles/2018/01/delta-2018-01-wyznaczamy-srodek-polski.pdf#page=3) gave 52.1143385° N, 19.4236714° E. An inverse geodesic from this printed pair to the August administrative $C$ gives 19.84 m. We have kept this comparison separate from the 1.065 km displacement in Table S8.

The [preparation script](code/review/poland_inputs.py) combines the [archived source layers](data/README.md) into `work/poland/poland_2018.shp` and `work/poland/poland_2026.shp`. In each file records 0, 1 and 2 give the full, administrative and land outlines respectively. Run `python reproduce.py --poland-only` with the dependencies in S8 to repeat the [calculations](code/review/poland.py) and checks offline.
