"""Cross-check Green's theorem by 2D Gaussian quadrature, plus analytic tests."""
import numpy as np
from numpy.polynomial.legendre import leggauss
import shapely as sh
from compare import (A, E2, continuous, data, en, location, geodetic,
                     radii, P25, P26, OLD, MAPPINGS, planar)


def direct(ring,n=5):
    """Integrate over signed triangles anchored at 19° E, 52° N in degree space."""
    origin = np.radians([19.,52.])
    ll=np.radians(ring)
    x,y=(ll[:-1]-origin).T
    dx,dy=np.diff(ll,axis=0).T
    det=y*dx-x*dy
    t,w=leggauss(n)
    out=np.zeros(6)
    for u,wu in zip((t+1)/2,w/2):
        for v,wv in zip((t+1)/2,w/2):
            lam=origin[0]+u*(x+v*dx)
            phi=origin[1]+u*(y+v*dy)
            # Direct GRS80 parametrization at every interior quadrature node.
            D=1-E2*np.sin(phi)**2
            N=A/np.sqrt(D)
            M=N*(1-E2)/D
            R=N*np.cos(phi)
            wt=wu*wv*u*det*M*R
            out += [np.sum(wt*f) for f in (1., R*np.cos(lam),R*np.sin(lam),
                                            N*(1-E2)*np.sin(phi),lam,phi)]
    lat,lon,h=geodetic(out[1:4]/out[0])
    return np.array([lon,lat]),np.degrees(out[4:]/out[0]),h,out[0]


def check():
    for year in (2024,2025):
        p=data(year)[0]
        foot,ang,h,m=continuous(p)
        test=direct(sh.get_coordinates(p))
        errors=np.array([en(foot,test[0])[2],en(ang,test[1])[2],abs(h-test[2])])
        print('PRG',year,'B — direct 2D vs Green. Foot, angles, height (m)',
              errors,'area (m²)',test[3]-m[0])
        assert errors.max()<1e-5 and abs(test[3]-m[0])<0.1
        print('2025 B to true angular',en(P25['B'],ang))
        print('2026 B to true angular',en(P26['B'],ang))
        print('2026 B to foot',en(P26['B'],foot))
        print('Meus to foot',en(OLD,foot))
        print('PL-1992 A and B separation (m)',en(planar(data(year,'A')[0],MAPPINGS[2180]),
                                                      planar(p,MAPPINGS[2180])))
        print('N/E difference (seconds) from angular mean to foot', (foot-ang)[::-1]*3600)
    print('GRS80 rectangles, 51°–53°N and centre longitude 19°E')
    t,w=leggauss(16)
    phi=np.radians(52+t)
    r,z,J=radii(phi)
    for half in (1,5):
        poly=sh.box(19-half,51,19+half,53,ccw=False)
        foot,ang,h,m=continuous(poly)
        pxy=np.average(r,weights=J*w)*np.sinc(half/180)
        zbar=np.average(z,weights=J*w)
        phi0=geodetic([pxy,0,zbar])[0]
        print('half span',half,'degrees',location(ang),location(foot),en(ang,foot))
        assert abs(foot[1]-phi0)<1e-11
        assert abs(ang[1]-np.average(52+t,weights=J*w))<1e-11


if __name__=='__main__':
    check()
