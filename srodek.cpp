// Centres of a uniform sheet on GRS80.
//
// All three methods start with the surface area and Cartesian first moments.
// The two geodesic searches start at the normal projection of the centre
// of mass and use a second pass to sample the boundary.
//
// The mathematical definitions come first, followed by polygon integration
// and the command-line interface. See calculate() for the complete sequence.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

#include <GeographicLib/Accumulator.hpp>
#include <GeographicLib/Geocentric.hpp>
#include <GeographicLib/Geodesic.hpp>
#include <GeographicLib/GeodesicLine.hpp>
#include <GeographicLib/Math.hpp>

namespace {
using GeographicLib::Accumulator;
using GeographicLib::Geocentric;
using GeographicLib::Geodesic;
using GeographicLib::Math;
using std::size_t;

// GRS80 geometry ------------------------------------------------------------

const double GRS80_A = 6378137.0;
const double GRS80_F = 1.0 / 298.257222101;
const double GRS80_E2 = GRS80_F * (2 - GRS80_F);
const Geodesic earth(GRS80_A, GRS80_F);
const Geocentric ellipsoid(GRS80_A, GRS80_F);

struct Point {
	double lon, lat; // degrees
};

enum class Centre { Mass, Frechet, Median };

// Cartesian centre of mass --------------------------------------------------

struct MassCentre {
	Point point; // normal projection onto the ellipsoid
	double height, area; // metres and square metres
};

struct Moments {
	Accumulator<> area, x, y, z;

	// For clockwise rings, apply Green's theorem by integrating (1,X,Y,Z)
	// over longitude analytically, then integrating the resulting strip
	// along the boundary in latitude. The ellipsoidal area element is
	// rho * r * dlon * dlat. Counterclockwise holes subtract automatically.
	void addStrip(Point p, double lon0, double dlat) {
		double sinLat, cosLat;
		Math::sincosd(p.lat, sinLat, cosLat);
		const double d = 1 - GRS80_E2 * sinLat * sinLat;
		const double nu = GRS80_A / std::sqrt(d);
		const double rho = nu * (1 - GRS80_E2) / d;
		const double r = nu * cosLat;
		const double surfaceZ = nu * (1 - GRS80_E2) * sinLat;
		const double width = p.lon - lon0;
		const double factor = -rho * r * dlat;
		const double stripArea = factor * width * Math::degree();

		// Half-angle identities avoid subtracting nearly equal sines
		// and cosines for strips close to the reference meridian.
		const double chord = 2 * r * Math::sind(width/2);
		double sinMid, cosMid;
		Math::sincosd(lon0 + width/2, sinMid, cosMid);
		area += stripArea;
		x += factor * chord * cosMid;
		y += factor * chord * sinMid;
		z += stripArea * surfaceZ;
	}

	MassCentre centre() const {
		const double a = area();
		if (!(a > 0) || !std::isfinite(a))
			throw std::runtime_error("non-positive or invalid area (check polygon winding)");
		double lat, lon, h;
		ellipsoid.Reverse(x()/a, y()/a, z()/a, lat, lon, h);
		if (!std::isfinite(lat) || !std::isfinite(lon) || !std::isfinite(h))
			throw std::runtime_error("invalid centre of mass");
		return {{lon, lat}, h, a};
	}
};

// Geodesic Fréchet mean (L2) and geometric median (L1) ----------------------

// Weighted differential of the 3D boundary in the local tangent frame.
struct BoundaryNode {
	Point point;
	double east, north; // metres
};

struct Boundary {
	std::vector<BoundaryNode> samples;
	bool refine;
	explicit Boundary(bool refined) : refine(refined) {}
};

struct GeodesicResult {
	Point point;
	double initialMean, mean; // metres
	double initialMse, mse; // square metres
	double shift, step, radius; // metres
	double residual; // norm of mean log vector (m) or mean unit vector (dimensionless)
	double areaError; // largest discrepancy between the two area integrals (m²)
	int iterations;
};

// Gauss-Legendre on [0,1] along a geodesic from the trial centre.
const int RAY_ORDER = 8;
const double rayNodes[RAY_ORDER] = {
	0.019855071751231884, 0.10166676129318663, 0.23723379504183550, 0.40828267875217510,
	0.59171732124782490, 0.76276620495816450, 0.89833323870681337, 0.98014492824876812
};
const double rayWeights[RAY_ORDER] = {
	0.05061426814518813, 0.11119051722668724, 0.15685332293894365, 0.18134189168918099,
	0.18134189168918099, 0.15685332293894365, 0.11119051722668724, 0.05061426814518813
};

// Integrate both distance criteria at the same nodes. The negative gradient
// and Hessian correspond to either r (median) or r²/2 (Fréchet mean).
struct GeodesicIntegrals {
	Accumulator<> area, distance, squared;
	Accumulator<> east, north; // negative gradient
	Accumulator<> ee, en, nn;  // symmetric Hessian
	double radius = 0;

	void add(Point centre, const BoundaryNode& q, int panels, bool median) {
		double s, az1, az2, m;
		earth.Inverse(centre.lat, centre.lon, q.point.lat, q.point.lon, s, az1, az2, m);
		if (s == 0) return; // the radial primitive vanishes at the origin
		radius = std::max(radius, s);
		if (!(m > 0) || !std::isfinite(s)) {
			radius = HUGE_VAL;
			return;
		}

		// In geodesic polar coordinates dA = m(r) dr d(azimuth).
		// The transverse component of dq at the endpoint is m(s) d(azimuth).
		// Azimuth increases clockwise, matching exterior shapefile rings.
		double sinAz, cosAz;
		Math::sincosd(az2, sinAz, cosAz);
		const double factor = (q.east*cosAz - q.north*sinAz) * s/(m*panels);
		const unsigned outputs = Geodesic::REDUCEDLENGTH | Geodesic::GEODESICSCALE;
		const auto ray = earth.Line(centre.lat, centre.lon, az1, outputs | Geodesic::DISTANCE_IN);
		double a = 0, first = 0, second = 0, transverse = 0;
		for (int panel = 0; panel < panels; ++panel) {
			for (int i = 0; i < RAY_ORDER; ++i) {
				const double r = (panel+rayNodes[i])*s/panels;
				double reduced, scale, unused;
				ray.GenPosition(false, r, outputs, unused, unused, unused, unused,
				                reduced, scale, unused, unused);
				const double da = rayWeights[i]*reduced;
				a += da;
				first += da*r;
				second += da*r*r;
				// For loss L(r), the transverse second derivative is
				// L'(r) M12/m12. The factor m12 in dA cancels the
				// singularity at r=0 even when L'(r) = 1.
				transverse += rayWeights[i]*(median ? 1 : r)*scale;
			}
		}
		Math::sincosd(az1, sinAz, cosAz);
		area += factor*a;
		distance += factor*first;
		squared += factor*second;
		// Integrate L'(r) times the unit bearing and L''(r) along the ray.
		const double direction = median ? a : first;
		const double radial = median ? 0 : a;
		east += factor*direction*sinAz;
		north += factor*direction*cosAz;
		ee += factor*(radial*sinAz*sinAz + transverse*cosAz*cosAz);
		en += factor*(radial-transverse)*sinAz*cosAz;
		nn += factor*(radial*cosAz*cosAz + transverse*sinAz*sinAz);
	}

	void combine(const GeodesicIntegrals& part) {
		area += part.area();
		distance += part.distance();
		squared += part.squared();
		east += part.east();
		north += part.north();
		ee += part.ee();
		en += part.en();
		nn += part.nn();
		radius = std::max(radius, part.radius);
	}
};

GeodesicIntegrals integrateRays(Point centre, const Boundary& boundary, bool median) {
	// Fixed reduction order, with or without OpenMP.
	const size_t block = 4096;
	const int panels = boundary.refine ? 2 : 1;
	const auto& samples = boundary.samples;
	std::vector<GeodesicIntegrals> partial((samples.size()+block-1)/block);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(partial.size() > 4)
#endif
	for (size_t j = 0; j < partial.size(); ++j) {
		const size_t end = std::min((j+1)*block, samples.size());
		GeodesicIntegrals sum;
		for (size_t i = j*block; i < end; ++i)
			sum.add(centre, samples[i], panels, median);
		partial[j] = sum;
	}
	GeodesicIntegrals total;
	for (const auto& part : partial) total.combine(part);
	return total;
}

// At each trial point, boundaryAt supplies either cached or newly refined
// samples. The polar integral must recover the area computed from strips.
template<typename BoundaryAt>
GeodesicResult geodesicCentre(const BoundaryAt& boundaryAt, Point initial,
                              double area, Centre method) {
	const bool median = method == Centre::Median;
	const double limit = Math::pi()*GRS80_A*(1-GRS80_F)/2;
	GeodesicResult result = {};
	result.point = initial;
	auto v = integrateRays(initial, boundaryAt(initial), median);
	for (int step = 0; step <= 32; ++step) {
		// Stay in a normal neighbourhood with positive transverse Hessian.
		if (!(v.radius < limit))
			throw std::runtime_error("region too extensive for the geodesic solver's polar chart");
		const double error = std::abs(v.area() - area);
		if (!(error <= 5e-9*area + 0.001) || !(v.squared() >= 0 && v.distance() >= 0))
			throw std::runtime_error("inconsistent surface integrals in geodesic calculation");
		result.areaError = std::max(result.areaError, error);
		result.radius = std::max(result.radius, v.radius);
		result.mean = v.distance()/area;
		result.mse = v.squared()/area;
		if (step == 0) {
			result.initialMean = result.mean;
			result.initialMse = result.mse;
		}

		// Solve H delta = -gradient in the east/north basis at p.
		const double ee = v.ee()/area, en = v.en()/area, nn = v.nn()/area;
		const double det = ee*nn - en*en;
		if (!(ee > 0 && det > 0))
			throw std::runtime_error("geodesic Hessian is not positive definite");
		const double east = v.east()/area, north = v.north()/area;
		const double de = (east*nn - north*en)/det;
		const double dn = (north*ee - east*en)/det;
		const double length = std::hypot(de, dn);
		if (length < 1e-6) {
			result.step = length;
			result.residual = std::hypot(east, north);
			result.iterations = step;
			earth.Inverse(initial.lat, initial.lon, result.point.lat, result.point.lon, result.shift);
			return result;
		}
		// A median step can overshoot, especially between separated islands.
		// Backtrack on the mean distance and reuse the accepted evaluation.
		const double azimuth = Math::atan2d(de, dn);
		for (double scale = 1; ; scale *= 0.5) {
			Point trial;
			earth.Direct(result.point.lat, result.point.lon, azimuth, scale*length,
			             trial.lat, trial.lon);
			auto next = integrateRays(trial, boundaryAt(trial), median);
			const double decrease = 1e-4*scale*(east*de + north*dn);
			if (!median || (next.radius < limit &&
			    next.distance()/area <= result.mean - decrease + 1e-13*result.mean)) {
				result.point = trial;
				v = next;
				break;
			}
			if (scale < 1e-10)
				throw std::runtime_error("median line search did not converge");
		}
	}
	throw std::runtime_error("geodesic iteration did not converge");
}

} // namespace

// The supplement supplies its own transformed boundary to geodesicCentre.
// It only needs the mathematics above and GeographicLib.
#ifndef SRODEK_SOLVER_ONLY

#include <climits>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <memory>
#include <sstream>
#include <string>

#include <proj.h>
#include <shapefil.h>

namespace {

// Polygon coordinates and edge quadrature -----------------------------------

// Shapefiles store x before y, regardless of the CRS's formal axis order.
class Coordinates {
	typedef std::unique_ptr<PJ, decltype(&proj_destroy)> Transform;
	Transform transform;

public:
	explicit Coordinates(std::string path) : transform(nullptr, proj_destroy) {
		const auto ext = path.find_last_of("./\\");
		if (ext != std::string::npos && path[ext] == '.') path.erase(ext);
		std::ifstream prj(path + ".prj");
		if (!prj) prj.open(path + ".PRJ");
		if (!prj) return; // Original input convention: longitude, latitude.

		std::ostringstream wkt;
		wkt << prj.rdbuf();
		Transform op(proj_create_crs_to_crs(nullptr, wkt.str().c_str(),
			"+proj=longlat +ellps=GRS80 +type=crs", nullptr), proj_destroy);
		if (op) transform.reset(proj_normalize_for_visualization(nullptr, op.get()));
		if (!transform) throw std::runtime_error("cannot interpret shapefile projection");
	}

	Point operator()(double x, double y) const {
		if (transform) {
			PJ_COORD p = proj_trans(transform.get(), PJ_FWD, proj_coord(x, y, 0, 0));
			x = p.xy.x;
			y = p.xy.y;
		}
		if (!(std::abs(x) <= 180 && std::abs(y) <= 90))
			throw std::runtime_error("invalid longitude or latitude (check the .prj file)");
		return {x, y};
	}
};

// Eight-point Gauss-Lobatto rule on [0,1]. Both endpoints are shared
// with adjacent edges, so a closed ring stays closed after transformation.
const int EDGE_ORDER = 8;
const double edgeNodes[EDGE_ORDER] = {
	0, 0.06412992574519669, 0.20414990928342885, 0.39535039104876057,
	0.60464960895123943, 0.79585009071657115, 0.93587007425480331, 1
};
const double edgeWeights[EDGE_ORDER] = {
	1.0/56, 0.10535211357175302, 0.17056134624175218, 0.20622939732935194,
	0.20622939732935194, 0.17056134624175218, 0.10535211357175302, 1.0/56
};

// Differentiate the interpolated latitude at each node. For Lobatto nodes
// the off-diagonal entries of the weighted differentiation matrix w_i D_ij
// are (-1)^(i+j) sqrt(w_i w_j) / (t_i - t_j). Each row sums to zero.
double weightedLatitudeChange(const Point p[], int i) {
	double change = 0;
	for (int j = 0; j < EDGE_ORDER; ++j) {
		if (j == i) continue;
		double sign = (i+j) % 2 ? -1 : 1;
		change += sign * std::sqrt(edgeWeights[i] * edgeWeights[j])
			* (p[j].lat - p[i].lat) / (edgeNodes[i] - edgeNodes[j]);
	}
	return change * Math::degree();
}

// Boundary samples for the geodesic searches --------------------------------

void cartesian(Point p, double xyz[3]) {
	ellipsoid.Forward(p.lat, p.lon, 0, xyz[0], xyz[1], xyz[2]);
}

double chord(const double a[3], const double b[3]) {
	const double x = a[0]-b[0], y = a[1]-b[1], z = a[2]-b[2];
	return std::sqrt(x*x + y*y + z*z);
}

// Differentiate the boundary in Earth-centred Cartesian coordinates. This
// also works at a pole and across a longitude cut. Project each weighted
// differential onto the east and north axes at that same boundary point.
template<int N>
void recordEdge(std::vector<BoundaryNode>& out, const Point (&p)[N],
                const double (&t)[N], const double (&w)[N]) {
	double xyz[N][3];
	for (int i = 0; i < N; ++i) cartesian(p[i], xyz[i]);
	for (int i = 0; i < N; ++i) {
		double d[3] = {};
		for (int j = 0; j < N; ++j) {
			if (i == j) continue;
			const double sign = (i+j) % 2 ? -1 : 1;
			const double coeff = sign*std::sqrt(w[i]*w[j])/(t[i]-t[j]);
			for (int k = 0; k < 3; ++k)
				d[k] += coeff*(xyz[j][k]-xyz[i][k]);
		}
		double sl, cl, sp, cp;
		Math::sincosd(p[i].lon, sl, cl);
		Math::sincosd(p[i].lat, sp, cp);
		const double east = -sl*d[0] + cl*d[1];
		const double north = -sp*(cl*d[0]+sl*d[1]) + cp*d[2];
		if (!out.empty() && out.back().point.lon == p[i].lon && out.back().point.lat == p[i].lat) {
			out.back().east += east;
			out.back().north += north;
		} else {
			out.push_back({p[i], east, north});
		}
	}
}

struct BoundaryCache {
	Boundary boundary;
	double origin[3] = {};
	double reuseRadius = 0;

	BoundaryCache(bool refine, size_t vertices) : boundary(refine) {
		// Adjacent edges share their endpoints.
		boundary.samples.reserve((refine ? 7 : 2)*vertices);
	}

	// Moving less than half the distance to the nearest panel endpoint
	// can at most double the length/distance ratio. Reuse those samples.
	bool resetIfNeeded(Point centre) {
		double xyz[3];
		cartesian(centre, xyz);
		if (chord(xyz, origin) < reuseRadius) return false;
		std::copy(xyz, xyz+3, origin);
		reuseRadius = HUGE_VAL;
		boundary.samples.clear();
		return true;
	}

	// For L1 the direction varies rapidly near the trial point, even
	// along a short edge. Ask the caller to subdivide panels that are
	// long relative to their distance from the centre.
	template<typename Curve>
	bool tryAddPanel(const Point (&p)[EDGE_ORDER], Point end, const Curve& curve,
	                 double a, double b, int depth) {
		double x[3], y[3];
		cartesian(p[0], x);
		cartesian(end, y);
		const double length = chord(x, y);
		const double distance = std::min(chord(x, origin), chord(y, origin));
		const double ratio = boundary.refine ? 0.08 : 0.16;
		// At a boundary contact the distance may stay zero under subdivision.
		if (length > ratio*distance && length > 1e-4 && depth < 32)
			return false;
		reuseRadius = std::min(reuseRadius, 0.5*distance);
		if (!boundary.refine && length < 0.001*distance && length < 3000) {
			const Point q[] = {p[0], curve((a+b)/2), p[EDGE_ORDER-1]};
			const double t[] = {0, 0.5, 1}, w[] = {1.0/6, 2.0/3, 1.0/6};
			recordEdge(boundary.samples, q, t, w);
		} else {
			recordEdge(boundary.samples, p, edgeNodes, edgeWeights);
		}
		return true;
	}
};

// Traversal shared by both boundary integrals --------------------------------

// The first pass accumulates strips. Subsequent passes, if required, fill
// the geodesic solver's cache along exactly the same polygon edges.
struct PolygonIntegral {
	Moments moments;
	BoundaryCache* cache;

	explicit PolygonIntegral(BoundaryCache* target = nullptr) : cache(target) {}

	// Follow an edge in its own parameter, keeping longitude continuous
	// across the antimeridian. Subdivide long or rapidly turning edges.
	template<typename Curve>
	Point integrateEdge(const Curve& curve, double lon0, Point start, Point end,
	                    double a = 0, double b = 1, int depth = 0) {
		Point p[EDGE_ORDER];
		p[0] = start;
		auto split = [&]() {
			const double mid = (a+b)/2;
			Point middle = integrateEdge(curve, lon0, start, curve(mid), a, mid, depth+1);
			return integrateEdge(curve, lon0, middle, end, mid, b, depth+1);
		};
		for (int i = 1; i < EDGE_ORDER; ++i) {
			p[i] = i == EDGE_ORDER-1 ? end : curve(a + edgeNodes[i] * (b-a));
			p[i].lon += 360 * std::round((p[i-1].lon - p[i].lon) / 360);
			if (std::abs(p[i].lat - p[i-1].lat) > 1 ||
			    (std::abs(p[i].lon - p[i-1].lon) > 1 &&
			     std::abs(p[i].lat) != 90 && std::abs(p[i-1].lat) != 90)) {
				if (depth >= 24) throw std::runtime_error("discontinuous edge coordinates");
				return split();
			}
		}
		if (cache) {
			if (!cache->tryAddPanel(p, end, curve, a, b, depth)) return split();
		} else {
			for (int i = 0; i < EDGE_ORDER; ++i)
				moments.addStrip(p[i], lon0, weightedLatitudeChange(p, i));
		}
		return p[EDGE_ORDER-1];
	}

	Point meridian(double lon0, Point start, double endLat) {
		auto curve = [&](double t) {
			return Point{start.lon, start.lat + t*(endLat - start.lat)};
		};
		return integrateEdge(curve, lon0, start, {start.lon, endLat});
	}

	Point geodesic(double lon0, Point start, Point end) {
		// Opposite meridians meet at a pole, where longitude jumps by 180°.
		const double delta = Math::AngDiff(start.lon, end.lon);
		if (std::abs(delta) == 180) {
			const double pole = start.lat + end.lat < 0 ? -90 : 90;
			Point vertex = meridian(lon0, start, pole);
			vertex.lon += delta;
			return meridian(lon0, vertex, end.lat);
		}
		const auto line = earth.InverseLine(start.lat, start.lon, end.lat, end.lon,
			Geodesic::LATITUDE | Geodesic::LONGITUDE | Geodesic::DISTANCE_IN);
		auto curve = [&](double t) {
			Point p;
			line.Position(t * line.Distance(), p.lat, p.lon);
			return p;
		};
		return integrateEdge(curve, lon0, start, end);
	}

	void integratePolygon(const SHPObject& shape, const Coordinates& coordinates, bool straight) {
		const double *x = shape.padfX, *y = shape.padfY;
		for (int part = 0; part < shape.nParts; ++part) {
			const int first = shape.panPartStart[part];
			const int last = (part+1 < shape.nParts ? shape.panPartStart[part+1] : shape.nVertices) - 1;
			if (last-first < 3 || x[first] != x[last] || y[first] != y[last])
				throw std::runtime_error("invalid or unclosed polygon ring");

			Point start = coordinates(x[first], y[first]);
			const double lon0 = start.lon;
			const double previousArea = moments.area();
			for (int i = first+1; i <= last; ++i) {
				if (x[i] == x[i-1] && y[i] == y[i-1]) continue;
				Point end = coordinates(x[i], y[i]);
				if (straight) {
					// Interpolate before applying the inverse map projection.
					auto segment = [&](double t) {
						return coordinates(x[i-1] + t*(x[i]-x[i-1]), y[i-1] + t*(y[i]-y[i-1]));
					};
					start = integrateEdge(segment, lon0, start, end);
				} else {
					start = geodesic(lon0, start, end);
				}
			}

			// If the ring winds around a pole, close the unrolled longitude
			// chart via that pole. The return along lon0 has zero strip width.
			if (!cache && std::abs(start.lon - lon0) > 180) {
				meridian(lon0, start, std::copysign(90.0, start.lat));
				// Select the smaller polar region even if the first vertex is
				// across the equator. The whole ellipsoid has zero first moments.
				const double ringArea = moments.area() - previousArea;
				if (std::abs(ringArea) > earth.EllipsoidArea()/2)
					moments.area -= std::copysign(earth.EllipsoidArea(), ringArea);
			}
		}
	}
};

// Command-line interface ----------------------------------------------------

struct Options {
	Centre method = Centre::Mass;
	bool straight = false;
	bool refine = false;
	bool stats = false;
};

void printDMS(double angle) {
	const long ticks = std::lround(360000 * std::abs(angle));
	std::printf(" %s%ld°%02ld′%02ld.%02ld″", angle < 0 && ticks ? "-" : "",
		ticks/360000, ticks/6000%60, ticks/100%60, ticks%100);
}

void printResult(Point point, double height, double area) {
	// Preserve the old seven columns with a zero in place of grid size.
	std::printf("%6d  %10.3f %12.10f %12.10f %.3f", 0, 1.0e-6*area, point.lat, point.lon, height);
	printDMS(point.lat);
	printDMS(point.lon);
	std::putchar('\n');
}

void printStats(Point initial, const GeodesicResult& result, Centre method) {
	std::fprintf(stderr,
		"{\"initial_lat\":%.12f,\"initial_lon\":%.12f,\"shift_m\":%.9f,"
		"\"initial_mean_m\":%.17g,\"mean_m\":%.17g,"
		"\"initial_mse_m2\":%.17g,\"mse_m2\":%.17g,\"%s\":%.9g,\"step_m\":%.9g,"
		"\"radius_m\":%.6f,\"area_error_m2\":%.9g,\"iterations\":%d}\n",
		initial.lat, initial.lon, result.shift,
		result.initialMean, result.mean, result.initialMse, result.mse,
		method == Centre::Median ? "unit_vector_residual" : "residual_m",
		result.residual, result.step, result.radius, result.areaError, result.iterations);
}

void calculate(const SHPObject& shape, const Coordinates& coordinates, const Options& options) {
	PolygonIntegral integral;
	integral.integratePolygon(shape, coordinates, options.straight);
	const MassCentre mass = integral.moments.centre();
	if (options.method == Centre::Mass) {
		printResult(mass.point, mass.height, mass.area);
		return;
	}

	BoundaryCache cache(options.refine, shape.nVertices);
	auto boundaryAt = [&](Point centre) -> const Boundary& {
		if (cache.resetIfNeeded(centre))
			PolygonIntegral(&cache).integratePolygon(shape, coordinates, options.straight);
		return cache.boundary;
	};
	const auto result = geodesicCentre(boundaryAt, mass.point, mass.area, options.method);
	if (options.stats) printStats(mass.point, result, options.method);
	printResult(result.point, 0, mass.area);
}

} // namespace

int main(int argc, char** argv) {
	Options options;
	bool frechet = false, median = false;
	int arg = 1;
	for (; arg < argc; ++arg) {
		const std::string flag(argv[arg]);
		if (flag == "--straight") options.straight = true;
		else if (flag == "--frechet") frechet = true;
		else if (flag == "--median") median = true;
		else if (flag == "--stats") options.stats = true;
		else if (flag == "--refine") options.refine = true;
		else break;
	}
	if (frechet) options.method = Centre::Frechet;
	if (median) options.method = Centre::Median;
	if (argc < arg+1 || argc > arg+2 || argv[arg][0] == '-' || (frechet && median) ||
	    ((options.stats || options.refine) && options.method == Centre::Mass)) {
		std::fprintf(stderr, "USAGE: %s [--straight] [--frechet | --median] [--stats] [--refine] "
		                     "path_to_shapefile [object_index]\n", argv[0]);
		return 1;
	}
	try {
		const char* path = argv[arg];
		long index = 0;
		if (argc == arg+2) {
			char* end;
			index = std::strtol(argv[arg+1], &end, 10);
			if (end == argv[arg+1] || *end || index < 0 || index > INT_MAX)
				throw std::runtime_error("invalid object index");
		}
		std::unique_ptr<SHPInfo, decltype(&SHPClose)> file(SHPOpen(path, "rb"), SHPClose);
		if (!file) throw std::runtime_error("cannot open shapefile");
		std::unique_ptr<SHPObject, decltype(&SHPDestroyObject)> shape(
			SHPReadObject(file.get(), static_cast<int>(index)), SHPDestroyObject);
		if (!shape || shape->nSHPType != SHPT_POLYGON || shape->nParts < 1)
			throw std::runtime_error("expected a polygon at the requested index");
		calculate(*shape, Coordinates(path), options);
	} catch (const std::exception& ex) {
		std::fprintf(stderr, "ERROR: %s\n", ex.what());
		return 1;
	}
}

#endif // SRODEK_SOLVER_ONLY
