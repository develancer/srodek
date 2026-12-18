"""Reproduce the two competing continuous means and the published comparisons.

Run from any directory with the adjacent documentation. All point pairs are
(lon,lat) in degrees. Polygons are regional with a continuous longitude.
"""
from pathlib import Path
import sys
import hashlib
import numpy as np
from pyproj import Proj
import shapefile
import shapely as sh

ROOT = Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent / 'audit'))
from reference import A, E2, GEOD, ALBERS, radii, lobatto, project, geodetic

OLD = np.array([19+21/60+19.46/3600, 52+11/60+27.95/3600])
P25 = {'A': np.array([19+24/60+20.6/3600, 52+5/60+49.6/3600]),
       'B': np.array([19+20/60+14.9/3600, 52+9/60+45.8/3600])}
P26 = {'A': np.array([19+24/60+20.8183/3600, 52+5/60+49.6170/3600]),
       'B': np.array([19+20/60+13.1125/3600, 52+9/60+50.5140/3600])}
P26_FULL = {'A': np.array([19+24/60+22.3151/3600, 52+5/60+59.4172/3600]),
            'B': np.array([19+20/60+15.3928/3600, 52+9/60+59.9325/3600])}
MAPPINGS = {code: Proj(f'EPSG:{code}') for code in (2180, 3034, 3035)}


def en(start, end):
    az, _, d = GEOD.inv(*start, *end)
    a = np.radians(az)
    return np.array([d*np.sin(a), d*np.cos(a), d])


def printed_positions():
    """Sensitivity to the printed resolution and a possible change of frame (S1)."""
    corners = np.array([[-1,-1],[-1,1],[1,-1],[1,1]])
    b = P26['B']
    distances = [en(pt,b)[2] for pt in OLD + corners * (0.005/3600)]
    radius = max(en(b,pt)[2] for pt in b + corners * (0.00005/3600))
    print('Nowa Wieś rounding corners to B (m)', np.array(distances))
    print('B to farthest rounding corner (mm)', 1000*radius)
    assert (round(min(distances),3), round(max(distances),3)) == (3264.657,3265.015)
    assert round(1000*radius,2) == 1.81

    # GUGiK grid, PL-ETRF89 to PL-ETRF2000 (see S1 for source and checksum).
    # Rows 52.19, 52.20 N. Columns 19.35, 19.36 E. Entries (dLon,dLat) in 10^-9 deg.
    nodes = np.array([[[-290,7],[-291,7]],[[-289,5],[-291,6]]])
    x,y = (OLD-[19.35,52.19])/0.01
    assert 0 < x < 1 and 0 < y < 1
    correction = np.array([1-y,y]) @ (nodes[:,0]*(1-x) + nodes[:,1]*x)
    transformed = OLD + correction*1e-9
    print('Conditional frame change at Nowa Wieś (mm)', 1000*en(OLD,transformed))
    print('Transformed Nowa Wieś to B (m)', en(transformed,b))
    assert round(en(transformed,b)[2],3) == 3264.829


def location(pt):
    lon, lat = pt
    return (f"{lat:.11f} {lon:.11f}  "
            f"{int(lat)}d{int(lat*60)%60:02d}'{(lat*3600)%60:07.4f}\" "
            f"{int(lon)}d{int(lon*60)%60:02d}'{(lon*3600)%60:07.4f}\"")


def data(year, variant='B'):
    if year == 2018:
        assert variant == 'B'
        path = ROOT.parent / 'audit' / 'data' / 'Państwo.shp'
    else:
        code = {'A':'A01', 'B':'A00'}[variant]
        path = next((ROOT/'sources'/str(year)).glob(code+'*.shp'))
    crs = Proj(path.with_suffix('.prj').read_text())
    with shapefile.Reader(str(path)) as sf:
        polys = [sh.geometry.shape(obj.__geo_interface__) for obj in sf.iterShapes()]
    poly = sh.union_all(polys)
    assert sh.is_valid(poly)
    if crs.crs.is_projected:
        poly = sh.transform(poly, lambda xy: project(crs, xy, inverse=True))
    return sh.orient_polygons(poly, exterior_cw=True), crs, path


def moments(ring, edges='degrees', n=6):
    """Green's theorem on one clockwise ring. Integrate both means at once.

    Last three moments give the variances and covariance for a Taylor check.
    Use local angles u = lambda-19°, v = phi-52° (radians) for stability.
    """
    t, w, deriv = lobatto(n)
    a, b = ring[:-1], ring[1:]
    if edges == 'degrees':
        sample = lambda f: a + (b-a)*f
    elif edges == 'geodesic':
        az, _, d = GEOD.inv(*a.T, *b.T)
        sample = lambda f: np.column_stack(GEOD.fwd(*a.T, az, d*f)[:2])
    else:
        xy = project(edges, ring)
        step = np.diff(xy, axis=0)
        sample = lambda f: project(edges, xy[:-1]+f*step, inverse=True)
    nodes = np.stack([a, *(sample(f) for f in t[1:-1]), b])
    lam, phi = np.radians(nodes).transpose(2, 0, 1)
    r, z, J = radii(phi)
    u, v = lam-np.deg2rad(19), phi-np.deg2rad(52)
    weight = -w[:,None] * (deriv @ (phi-phi[0])) * J * u
    mid = lam-u/2
    rho = r*np.sinc(u/(2*np.pi))
    # Longitude integrals divided by u. sinc uses the normalized convention.
    return np.array([(weight*g).sum() for g in
                     (1., rho*np.cos(mid), rho*np.sin(mid), z, u/2, v,
                      u*u/3, v*v, v*u/2)])


def continuous(poly, edges='degrees', n=6):
    m = sum(moments(sh.get_coordinates(ring), edges, n)
            for ring in sh.get_rings(sh.get_parts(poly)))
    assert m[0] > 0
    xyz = m[1:4]/m[0]
    lat, lon, h = geodetic(xyz)
    angular = np.degrees(m[4:6]/m[0])+[19,52]
    return np.array([lon,lat]), angular, h, m


def taylor(m):
    u,v,u2,v2,uv = m[4:]/m[0]
    phi = np.deg2rad(52)+v
    s,c = np.sin(phi), np.cos(phi)
    D = 1-E2*s*s
    M = A*(1-E2)/D**1.5
    Mp = 3*M*E2*s*c/D
    r = A*c/np.sqrt(D)
    return np.array([-M*s*(uv-u*v), (Mp*(v2-v*v)+r*s*(u2-u*u))/2])


def planar(poly, proj):
    cent = sh.transform(poly, lambda ll: project(proj, ll)).centroid
    return np.array(proj(cent.x, cent.y, inverse=True))


def albers_cells(poly, n=1000):
    """Reconstruct the projected rectangle used by release 2018.1 (S2)."""
    projected = sh.transform(poly, lambda ll: project(ALBERS, ll))
    west, south, east, north = projected.bounds
    dx, dy = (east-west)/n, (north-south)/n
    x, y = west + (n//2)*dx, south + (n//2)*dy
    assert projected.contains(sh.box(x, y, x+dx, y+dy))
    full = dx * dy / 10000
    average = projected.area / (n*n) / 10000
    print('Albers cell width and height (m)', dx, dy)
    print('  complete cell (ha)', full, 'mean covered area including empty cells (ha)', average)
    assert (round(dx, 2), round(dy, 2)) == (690.46, 663.83)
    assert (round(full, 2), round(average, 2)) == (45.83, 32.27)


def main():
    np.set_printoptions(precision=6, suppress=True)
    print("All distances in m. Triples = initial east, initial north, distance.")
    for name,start,end in [('Meus to 2025 B',OLD,P25['B']), ('Meus to 2026 B',OLD,P26['B']),
                           ('2026 A to B',P26['A'],P26['B'])]:
        print(name, en(start,end))
    printed_positions()
    for variant in 'AB':
        print(variant, '2025 to 2026',en(P25[variant],P26[variant]))
        print(variant, '2026 to complete only',en(P26[variant],P26_FULL[variant]))
    for year,variant in [(2018,'B'), (2024,'A'), (2024,'B'), (2025,'A'), (2025,'B')]:
        p, source, path = data(year,variant)
        print('\n',year,variant, path.name, 'SHA256',hashlib.sha256(path.read_bytes()).hexdigest())
        print('bounds',sh.bounds(p),'rings',len(sh.get_rings(sh.get_parts(p))))
        models = {'geodesic':'geodesic','linear degrees':'degrees'}
        if year==2018:
            albers_cells(p)
            models.update({'CS92':source,'Albers':ALBERS})
        estimates = {}
        for name,model in models.items():
            foot, ang, h, m = continuous(p,model)
            estimates[name] = (foot, ang, en(ang,foot)[2])
            foot4, ang4, h4, m4 = continuous(p,model,4)
            assert max(en(foot,foot4)[2],en(ang,ang4)[2],abs(h-h4)) < 1e-5
            print(f'{name} area {m[0]:.3f} m², h {h:.6f} m')
            print('  ECEF foot  ',location(foot))
            print('  angular    ',location(ang))
            print('  angle to foot',en(ang,foot), 'Taylor EN',taylor(m))
            print('  angle to 2026',en(ang,P26[variant]),'foot to 2026',en(foot,P26[variant]))
            if year == 2018:
                print('  foot to 2025',en(foot,P25['B']),'foot to Meus',en(foot,OLD))
        if (year, variant) == (2025, 'B'):
            c0, q0, length0 = estimates['linear degrees']
            c1, q1, length1 = estimates['geodesic']
            dc, dq = en(c0, c1)[2], en(q0, q1)[2]
            print('Straight angular edges to geodesics (m), C', dc, 'Q', dq,
                  'signed change of separation', length1-length0)
            assert (round(dc,3), round(dq,3), round(length1-length0,4)) == (0.260, 0.263, -0.0019)
        centres = {code: planar(p,proj) for code,proj in MAPPINGS.items()}
        for code,pt in centres.items():
            print('planar',code,location(pt))
        if year==2024 and variant=='A':
            delta = en(centres[2180],centres[3035])
            print('Reconstructed PL-1992 to PL-LAEA, before rounding (m)',delta)
            assert round(delta[2],2) == 226.23
        if year==2024 and variant=='B':
            above = sh.orient_polygons(sh.clip_by_rect(p,13.,55.,26.,56.),exterior_cw=True)
            top = continuous(above)[3]
            cut = m-top
            ang55 = np.degrees(cut[4:6]/cut[0])+[19,52]
            print('above 55 deg, area m²', top[0], 'angular mean up to 55',location(ang55))
            print('  total to truncated',en(ang,ang55),'truncated to 2025',en(ang55,P25['B']))


if __name__ == '__main__':
    main()
