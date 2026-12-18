# Boundary data for the geographical centre calculations

The [Polish layers](poland/) are included at their original resolution. The [external file list](external.csv) gives the download URL, local path, byte count and SHA-256 digest of each Antarctic and Russian source file. These three downloads are needed only for the international comparisons.

## Poland

The official layers come from the [National Register of Boundaries (PRG), GUGiK](https://www.geoportal.gov.pl/pl/dane/panstwowy-rejestr-granic-prg/). Only the layers used in the calculations are included. Keep each `.shp` file together with its `.shx`, `.dbf` and `.prj` files and the `.cpg` file where supplied.

| Local directory | Source and contents | Use |
| --- | --- | --- |
| [2018](poland/2018/) | [August PRG archive](https://opendata.geoportal.gov.pl/prg/granice_archiwalne/PRG_jednostki_administracyjne_2018.zip), `Państwo` and `województwa`, and Piotr T. Różański’s separate `land` outline | The three-region comparison, the historical grid calculation, Figure 2 and the baseline in S9 |
| [2024](poland/2024/) | [PRG 2024](https://opendata.geoportal.gov.pl/prg/granice_archiwalne/PRG_jednostki_administracyjne_2024.zip), A00 and A01 | Reconstructions in S3 and S4 |
| [2025](poland/2025/) | [PRG 2025](https://opendata.geoportal.gov.pl/prg/granice_archiwalne/PRG_jednostki_administracyjne_2025.zip), A00 and A01 | Clipped cells in S4 and convergence in Table 1 |
| [2026](poland/2026/) | Four PRG feature responses and the W03 marine layer, retrieved on 16 December 2026, with collection metadata retrieved on 18 December | Table 4 and the two marine boundary checks in S9 |

### The 2018 layers and the historical calculation

The 2018 files use PL-1992 (EPSG 2180). The `Państwo` polygon includes the territorial sea. Its four files match the contents of [`data-20180822.zip`](https://github.com/develancer/srodek/releases/download/2018.1/data-20180822.zip) byte for byte. This separate asset of [release `2018.1`](https://github.com/develancer/srodek/releases/tag/2018.1) has SHA-256 `d50d429f8a3981085f16e0d8bdc0ffa9dcdab7891e4448220b48ebb1295fd792`. The automatic source archives contain the program. The [historical run in S8](../README.md#repeating-the-grid-method-of-różański-2018) uses the copy of the state layer supplied here.

The author's [full 100745-point land polygon](poland/2018/land.shp) supplies the land calculations in S9. Only the shading in Figure 2 uses the [simplified CSV](../records/poland_land_2018.csv). The archived files are preserved as supplied. **Calculate the extent and area from the geometry.** Two features of the original files matter when using them in a GIS.

- The headers of `land.shp` and `land.shx` retain the full state's maximum northing of 797228.497 m. The land vertices reach 774923.769 m.
- The [land attribute table](poland/2018/land.dbf) retains the state layer's `IIP_IDENTY`, `JPT_POWIER` (31267966) and `Shape_Area`. The latter is stored as `42,44129024480` with a decimal comma. In our test GDAL 3.12.4 warned of an incomplete conversion and read it as 42. Neither area field represents the land polygon. [Table S9](../README.md#what-changes-when-the-boundary-changes) gives the areas computed on GRS80 with geodesic edges.

### The 2024 and 2025 reconstructions

A00 represents the state and A01 contains the 16 voivodeships. Case A uses their union and case B uses A00. The 2025 A00 record has an `IIP_WERSJA` date of 27 January 2025. In A01 one record is dated 28 July, two are dated 18 November, nine are dated 3 December and four are dated 8 December. Thus 15 records postdate the acceptance of [Banasik et al. (2026, p. 12)](https://doi.org/10.2478/pcr-2026-0002) on 29 October 2025. We use 2025 A01 as a sensitivity test in [S4](../README.md#s4-clipped-cells-in-the-2026-study). These are record dates and alone cannot establish changes in geometry.

### The December 2026 snapshot

The register changes over time. Each saved GeoJSON response retains the acquisition time and the individual `idWersja` identifiers. The first column links to the source queries and to the [PRG special boundaries archive](https://www.geoportal.gov.pl/pl/dane/panstwowy-rejestr-granic-prg/#paczki-danych). A new query can return a different version. The last column links to local copies of the collection descriptions retrieved on **18 December 2026**, two days after the features. To request a description, replace `/items?f=json&limit=…` in the corresponding URL with `?f=json`.

| Collection or layer | Records | Version dates | Collection metadata |
| --- | ---: | --- | --- |
| [GranicaPanstwa](https://ogcapi.geoportal.gov.pl/res/ims/maps/PRG/apiFeatures/collections/GranicaPanstwa/items?f=json&limit=1) | 1 | 28 July 2026 | [State](poland/2026/metadata/GranicaPanstwa.json) |
| [GranicaWojewodztwa](https://ogcapi.geoportal.gov.pl/res/ims/maps/PRG/apiFeatures/collections/GranicaWojewodztwa/items?f=json&limit=20) | 16 | 20 November to 16 December 2026 | [Voivodeships](poland/2026/metadata/GranicaWojewodztwa.json) |
| [MorzeTerytorialneRP](https://ogcapi.geoportal.gov.pl/res/ims/maps/PRG/apiFeatures/collections/MorzeTerytorialneRP/items?f=json&limit=1) | 1 | 10 October 2017 | [Territorial sea](poland/2026/metadata/MorzeTerytorialneRP.json) |
| [W03_Morskie_wody_wewnetrzne](https://opendata.geoportal.gov.pl/prg/granice/00_granice_specjalne_shp.zip) | 1 | 7 May 2026 | [Shapefile CRS](poland/2026/W03_Morskie_wody_wewnetrzne.prj) |
| [MorskieWodyWewnetrzne](https://ogcapi.geoportal.gov.pl/res/ims/maps/PRG/apiFeatures/collections/MorskieWodyWewnetrzne/items?f=json&limit=20) | 9 | 10 October 2017 and 28 June 2018 | [Earlier internal waters](poland/2026/metadata/MorskieWodyWewnetrzne.json) |

**Delivery and storage.** The feature requests specify no alternative coordinate reference system. All four collections advertise only CRS84 in `crs`, the WGS 84 longitude–latitude default under [OGC API Features, Part 1, requirement 10](https://docs.ogc.org/is/17-069r4/17-069r4.html#req_core_crs84). The separate `storageCrs` field gives EPSG 4258 (ETRS89) for the voivodeships and internal marine waters. For the state and territorial sea the value ends in `/EPSG/0/0`, which does not identify a storage frame. These descriptions do not establish whether the service transformed the stored angles before delivery.

**Working convention.** The [preparation script](../code/review/poland_inputs.py) treats the returned longitudes and latitudes as ETRS89 without a datum transformation. It overlays these coordinates with W03, copies the W03 projection file to the combined 2026 shapefile and preserves longitude as the first ordinate. The [GIS export](../code/review/poland_gis.py) assigns EPSG 4258 to both point layers. The distances between editions in Table S8 are conditional on this convention.

**Land area.** For Table 4 we start with the union of the 16 voivodeships and remove the territorial sea supplied by the service and the internal marine waters delineated in W03. In the [control](../records/poland_controls.csv) labelled `older water polygons` only the internal marine waters change. Substituting the nine service polygons for W03 moves both land centres by 6.42 m.

### Preparing the outlines

With the [computation dependencies](../requirements-computation.txt) installed, run the following from the directory containing [reproduce.py](../reproduce.py). This step works offline and needs no C++ compiler.

```sh
python reproduce.py --poland-only --inputs-only
```

The [preparation script](../code/review/poland_inputs.py) writes `work/poland/poland_2018.shp` and `work/poland/poland_2026.shp` with their companion files. Use the zero-based record index as the last argument to the calculator.

| Index | Outline | Year |
| ---: | --- | --- |
| 0 | Full territory | Both |
| 1 | Administrative area | Both |
| 2 | Land including inland waters | Both |
| 3 | Territorial sea | 2026 |
| 4 | Internal marine waters, W03 | 2026 |
| 5 | Internal marine waters, earlier delineation | 2026 |

The 2018 administrative outline follows the exterior of the provincial union. It omits 1064 interior gaps at provincial joins with a combined area of 0.102 m². In 2026 record 2 is record 1 less the union of records 3 and 4. The two sensitivity checks substitute 0 for 1 or 5 for 4. Run `python reproduce.py --poland-only` to compute and check all twelve centres and both sensitivity tests.

The preparation step also stages `work/audit/data/Państwo.shp` and its companions for the historical calculation. Run `python work/review/grid.py` to repeat the 2024 and 2025 sampling and clipping checks offline. Run `python work/review/compare.py` for the printed angles, frame, planar centroids, effect of edge choice and historical Albers cell size. The four GUGiK grid nodes used for the frame test are included in the script and documented with their source and checksum in [S1](../README.md#published-angles-rounding-and-reference-frames).

## Antarctica and Russia

| Original file | Source | Use |
| --- | --- | --- |
| `add_coastline_high_res_polygon_v7_13.shp.zip` | [SCAR Antarctic Digital Database v7.13](https://doi.org/10.5285/1c81cf24-576f-43df-be72-a5c7dbb51ffb) | All 17689 polygons and the subset of 17257 land polygons |
| `WB_GAD_ADM0.gpkg` | [World Bank Official Boundaries](https://datacatalog.worldbank.org/search/dataset/0038272/world-bank-official-boundaries), December 2026 | RUS feature for the principal calculation |
| `wb_countries_admin0_10m.zip` | [World Bank Official Boundaries](https://datacatalog.worldbank.org/search/dataset/0038272/world-bank-official-boundaries), 2020 | RUS feature for the sensitivity calculation |

Use `python reproduce.py --inputs-only` to retrieve and prepare all three regions. The driver checks every downloaded or cached file against [external.csv](external.csv) before processing. For offline use, place the exact files at the listed paths relative to `work/`. The local filenames for the two ZIP files are `scar.zip` and `wbcountries.zip`. If a provider changes a file, use the edition matching the recorded digest.

The World Bank catalogue has moved the 2026 file since the original calculation. The link in the manifest was verified on 18 December 2026 against the original file, including its SHA-256 digest. If the link changes again, look for `WB_GAD_ADM0.gpkg` in resource `DR0095370` of catalogue entry `0038272`. Other editions can have nearly identical coordinates and different file hashes.

The [Antarctic preparation](../code/review/antarctica/coast.py) combines the polygons in Antarctic Polar Stereographic coordinates. Data credit goes to Gerrish, L., Ireland, L., Fretwell, P., Cooper, P., & Skachkova, A. (2026), *High resolution vector polygons of the Antarctic coastline* (Version 7.13), NERC EDS UK Polar Data Centre, © Scientific Committee on Antarctic Research, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [Russian preparation](../code/review/russia/boundary.py) selects `ISO_A3 = RUS` and snaps coordinates within 0.0000000002° of the antimeridian to ±180°. Adapted from the World Bank under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

## Verification

- [poland.sha256](poland.sha256) identifies the 38 Polish boundary files and four collection descriptions relative to this directory. Run `sha256sum -c poland.sha256` here or `python3 reproduce.py --check-records` from the parent directory.
- [external.csv](external.csv) identifies the three original external packages, including the complete files from which the two Russian features are selected.
- [inputs.sha256](../records/inputs.sha256) identifies the prepared inputs relative to `work/`. It includes the eight components of the two shapefiles used in S9.
