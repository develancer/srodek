"""Independent GRS80 surface moments for the 2018 Poland file and regional tests.

Use decimal degrees (longitude, latitude) for closed rings. The boundary
integral assumes no longitude wrap or pole. ESRI exterior rings run clockwise.
"""
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import Legendre, leggauss
from pyproj import Geod, Proj
import shapefile

A = 6378137.0
F = 1 / 298.257222101
E2 = F * (2 - F)
GEOD = Geod(a=A, f=F)
ALBERS = Proj("+proj=aea +lat_0=52 +lat_1=52 +lat_2=52 +lon_0=19 +ellps=GRS80")


def project(p, xy, inverse=False):
    return np.column_stack(p(*xy.T, inverse=inverse, errcheck=True))


def poland(path):
    path = Path(path)
    tm = Proj(path.with_suffix(".prj").read_text())
    with shapefile.Reader(str(path), encoding="cp1250") as sf:
        obj = sf.shape(0)
        assert len(sf) == len(obj.parts) == 1
        xy = np.asarray(obj.points)
    assert np.array_equal(xy[0], xy[-1])
    return xy, tm, project(tm, xy, inverse=True)


def radii(phi):
    # Distance to the spin axis, height above equator, area per radian^2.
    s = np.sin(phi)
    d = 1 - E2 * s**2
    nu = A / np.sqrt(d)
    return nu * np.cos(phi), nu * (1 - E2) * s, A**2 * (1 - E2) * np.cos(phi) / d**2


def geodetic(xyz):
    # Invert ECEF for centres near the surface (not deep inside the Earth).
    x, y, z = xyz
    p = np.hypot(x, y)
    phi = np.arctan2(z, p * (1 - E2))
    for _ in range(6):
        s = np.sin(phi)
        phi = np.arctan2(z + E2*A*s/np.sqrt(1 - E2*s**2), p)
    h = p*np.cos(phi) + z*np.sin(phi) - A*np.sqrt(1 - E2*np.sin(phi)**2)
    return np.array([np.degrees(phi), np.degrees(np.arctan2(y, x)), h])


def solution(moments):
    return np.r_[moments[0], geodetic(moments[1:] / moments[0])]


def offset(test, ref):
    """East, north and height differences in metres, using surface distances."""
    lat, lon, h = test
    lat0, lon0, h0 = ref
    az, _, dist = GEOD.inv(lon0, lat0, lon, lat)
    az = np.radians(az)
    return np.array([dist*np.sin(az), dist*np.cos(az), h-h0])


def lobatto(n):
    # Quadrature weights and derivative of the interpolation polynomial at
    # Legendre-Gauss-Lobatto nodes, including both endpoints of every edge.
    p = Legendre.basis(n-1)
    t = np.r_[-1., p.deriv().roots(), 1.]
    weights = 2 / (n * (n-1) * p(t)**2)
    dt = t[:, None] - t[None, :]
    deriv = (p(t)[:, None] / p(t)[None, :]) / (dt + np.eye(n))
    np.fill_diagonal(deriv, 0)
    np.fill_diagonal(deriv, -deriv.sum(axis=1))
    return (t+1)/2, weights, deriv


def boundary(ll, model, n=8, source=None):
    """Return area, X, Y, Z moments by Green's theorem, signed for holes.

    model is 'geodesic', 'lonlat', 'albers', or 'source'. For 'source',
    supply (original projected points, PROJ projection). For a clockwise
    contour the integral is -integral Q dphi where dQ/dlambda is the desired
    integrand. Use a fixed common longitude of 19 degrees as primitive origin.
    """
    t, w, deriv = lobatto(n)
    start, stop = ll[:-1], ll[1:]
    if model == 'geodesic':
        az, _, dist = GEOD.inv(*start.T, *stop.T)
        def sample(f):
            lon, lat, _ = GEOD.fwd(*start.T, az, dist * f)
            return np.column_stack([lon, lat])
    elif model == 'lonlat':
        def sample(f):
            return start + f*(stop - start)
    else:
        if model == 'albers':
            xy, proj = project(ALBERS, ll), ALBERS
        elif model == 'source':
            xy, proj = source
        else:
            raise ValueError(model)
        delta = np.diff(xy, axis=0)
        def sample(f):
            return project(proj, xy[:-1] + f*delta, inverse=True)

    # Reuse the exact endpoints so adjacent edges meet without numerical gaps.
    nodes = np.stack([start, *(sample(f) for f in t[1:-1]), stop])
    lon, phi = np.radians(nodes).transpose(2, 0, 1)
    dphi = deriv @ (phi - phi[0])
    r, z, jac = radii(phi)
    l0 = np.radians(19.)
    wt = -w[:, None] * dphi * jac
    dl = lon - l0
    # Analytic longitude integrals of 1, r*cos(lon), r*sin(lon), z.
    scale = 2 * r * np.sin(dl/2)
    return np.array([np.sum(wt * v) for v in
                     (dl, scale*np.cos(l0 + dl/2), scale*np.sin(l0 + dl/2), z*dl)])


def fan(ll, n=5):
    """Cross-check by direct 2D Gauss integration on signed Albers triangles."""
    xy = project(ALBERS, ll)
    x, y = xy[:-1].T
    dx, dy = np.diff(xy, axis=0).T
    det = y*dx - x*dy  # clockwise sign
    t, w = leggauss(n)
    out = np.zeros(4)
    for u, wu in zip((t+1)/2, w/2):
        for v, wv in zip((t+1)/2, w/2):
            # Triangle with vertices origin, vertex i, vertex i+1.
            lon, phi = np.radians(ALBERS(u*(x+v*dx), u*(y+v*dy), inverse=True, errcheck=True))
            r, z, _ = radii(phi)
            wt = u*wu*wv*det
            out += [wt.sum(), (wt*r*np.cos(lon)).sum(), (wt*r*np.sin(lon)).sum(), (wt*z).sum()]
    return out


if __name__ == "__main__":
    import sys
    xy, tm, ll = poland(sys.argv[1] if len(sys.argv)>1 else next(Path("data").glob("*.shp")))
    print(f"{len(xy)-1} segments, longest in CS92 {np.hypot(*np.diff(xy, axis=0).T).max():.3f} m")
    print("Geod.polygon_area_perimeter (clockwise)", GEOD.polygon_area_perimeter(*ll.T))
    print("Method       n      Area (m^2)        Latitude       Longitude      Height (m)    East (m)    North (m)      dh (m)")
    base = solution(boundary(ll, 'albers'))[1:]
    for name in ['albers', 'source', 'geodesic', 'lonlat', 'fan']:
        for n in (4, 8) if name != 'fan' else (5,):
            moments = fan(ll, n) if name == 'fan' else boundary(ll, name, n, (xy, tm))
            area, lat, lon, h = solution(moments)
            de, dn, dh = offset([lat, lon, h], base)
            print(f"{name:10s} {n:3d} {area:17.3f} {lat:15.11f} {lon:15.11f} {h:14.7f} {de:11.7f} {dn:12.7f} {dh:11.7f}")
            if name == 'albers' and n == 8:
                print("Albers mean ECEF (m)", *moments[1:]/area)
