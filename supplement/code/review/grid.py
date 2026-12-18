"""Reconstruct the published 2025 point selection and 2026 variant IIIa.
These are independent implementations, not the authors' programs.
"""
import numpy as np
from numpy.polynomial.legendre import leggauss
from pyproj import Proj
import shapely as sh
from compare import (GEOD, MAPPINGS, data, en, location, project, radii,
                     continuous, P25, P26, P26_FULL, geodetic)

LOCAL = Proj('+proj=tmerc +lat_0=0 +lon_0=0 +k=1 +ellps=GRS80')
LAEA, TM = MAPPINGS[3035], MAPPINGS[2180]
CELLS = np.array([[14.,49.],[24.,49.],[14.,55.],[24.,55.],[19.,52.]])


def band(lat, step):
    """Ellipsoid area and latitude mean of cells with given centre latitude."""
    t,w = leggauss(6)
    y = lat[:,None]+step*t/2
    g = radii(np.radians(y))[2]*w
    return g.sum(axis=1)*np.radians(step)**2/2, (g*y).sum(axis=1)/g.sum(axis=1)


def point_grid(poly, step, extra=0):
    # Regular Points starts at the north-west corner, with zero inset here.
    # extra optionally adds whole rows, so no change in grid phase.
    x = np.arange(14,25,step)
    y = 55-np.arange(-extra, int((55-49)/step)+1)*step
    sh.prepare(poly)
    keep = sh.contains_xy(poly,x,y[:,None])
    count, sumx = keep.sum(axis=1), keep @ x
    def mean(w):
        return np.array([w@sumx, w@(y*count)])/(w@count)
    return keep.sum(),mean(np.cos(np.radians(y))),mean(band(y,step)[0])


def p25check():
    for variant in 'AB':
        p = data(2024,variant)[0]
        print('2024 PRG',variant,'  spacing (degrees), northernmost grid row, total, sphere and GRS80')
        for s in (1,1/60,1/240,0.004167):
            for extra in ((0,12) if variant=='B' and s<0.005 else (0,)):
                n,sphere,ell=point_grid(p,s,extra)
                print(f'{s:.10f} {55+extra*s} {n}',location(sphere),location(ell),
                      'to 2025 GRS80 (m)',en(ell,P25[variant]))
                if s==0.004167:
                    print('   sphere to ellipsoid',en(sphere,ell))
                if s==0.004167 and variant=='B':
                    if not extra:
                        capped, count = ell, n
                    else:
                        print('   added points', n-count, 'shift (m)', en(capped,ell))
                        to_case_b = en(ell, P26['B'])
                        print('   extended array to published 2026 B (m)', to_case_b)
                        assert n-count == 1194 and round(en(capped,ell)[2],2) == 150.03
                        assert round(to_case_b[2], 4) == 4.1846
                    h=continuous(p)[1]
                    print('   to continuous B',en(ell,h))
        if variant=='A':
            p1 = np.array([19+25/60+17.4/3600,52+7/60+26/3600])
            p2 = np.array([19+25/60+5.5/3600,52+7/60+25.4/3600])
            print('Published Table 1 PL-1992 to PL-LAEA, rounded to 0.1 arcsec (m)', en(p1,p2))


def squares(ll,step):
    return ll[:,None,:]+step*np.array([[0,0],[0,1],[1,1],[1,0]])


def mass(centres, area):
    lam, phi=np.radians(centres.T)
    r,z,_=radii(phi)
    xyz = np.column_stack((r*np.cos(lam),r*np.sin(lam),z))
    lat,lon,h=geodetic(np.average(xyz,axis=0,weights=area))
    return np.array([lon,lat]),h


def polygons(rect, proj, digits=None):
    """Translated shoelace areas and planar centroids for complete cells."""
    shift = rect[:,[0,2],0].mean(axis=1) if proj is LOCAL else np.zeros(len(rect))
    x,y=proj(rect[:,:,0]-shift[:,None],rect[:,:,1],errcheck=True)
    if digits is not None:
        x,y=x.round(digits),y.round(digits)
    x0,y0=x[:,0].copy(),y[:,0].copy()
    x-=x0[:,None]
    y-=y0[:,None]
    xx,yy = np.roll(x,-1,axis=1),np.roll(y,-1,axis=1)
    c=y*xx-x*yy
    twice=c.sum(axis=1)
    cx=x0+(c*(x+xx)).sum(axis=1)/(3*twice)
    cy=y0+(c*(y+yy)).sum(axis=1)/(3*twice)
    lon,lat=proj(cx,cy,inverse=True,errcheck=True)
    return twice/2, np.column_stack([lon+shift,lat]),np.column_stack([cx,cy])


def five():
    print('\nFive complete cells. Array order A through E')
    step=0.01
    corners=squares(CELLS,step)
    mid=CELLS+step/2
    true_area,true_y=band(mid[:,1],step)
    true_ll=np.column_stack([mid[:,0],true_y])
    ref=np.average(mid,axis=0,weights=true_area)
    ideal=np.average(true_ll,axis=0,weights=true_area)
    print('Areas',true_area)
    print('Variant I',location(ref),'continuous angular mean',location(ideal),en(ref,ideal))
    print('Continuous N wrt midpoint (m)',[round(en(q,p)[1],6) for p,q in zip(true_ll,mid)])
    spherical=6371000*np.deg2rad(step)
    print('At 52 deg. Meridian then parallel, sphere (m)', spherical, spherical*np.cos(np.deg2rad(52)))
    print('GRS80 (m)',GEOD.inv(19,52,19,52+step)[2],radii(np.deg2rad(52))[0]*np.deg2rad(step))
    print('Full arc minus chord, approx (m)', spherical**3/(24*6371000**2))
    print('ECEF with same 5 points and weights',en(ref,mass(mid,true_area)[0]))
    for tag,pr in [('PL-1992',TM),('PL-LAEA',LAEA),('PL-LAEA cm',LAEA),('Local-GK',LOCAL),('Local-CTP',None)]:
        if pr is not None:
            areas,ll,xy=polygons(corners,pr,2 if tag.endswith("cm") else None)
        else:
            areas=radii(np.radians(mid[:,1]))[2]*np.deg2rad(step)**2
            ll=mid
        print(tag, 'delta areas (m²)',areas-true_area)
        print('  centroid EN (m)',np.array([en(m,p)[:2] for m,p in zip(mid,ll)]).T)
        for letter,w in [('a',areas),('b',true_area)]:
            if pr in (TM, LAEA):
                p=pr(*np.average(xy,axis=0,weights=w),inverse=True)
                print(' II'+letter,en(ref,p),'20/30 scale', (np.asarray(p)-ref)*3600*[20,30])
            p=np.average(ll,axis=0,weights=w)
            print('III'+letter,en(ref,p),'20/30 scale', (p-ref)*3600*[20,30])


def cells(poly, per_degree=100):
    """Clip the degree-linear polygon before projecting. Retain all components."""
    k=per_degree
    size=1/k
    xmin,ymin,xmax,ymax=sh.bounds(poly)
    i=np.arange(int(xmin*k),int(xmax*k)+1)
    j=np.arange(int(ymin*k),int(ymax*k)+1)
    sh.prepare(poly)
    keep=sh.contains_xy(poly, (i+.5)/k, (j[:,None]+.5)/k)
    # Densification plus neighbours contains every box touched by the border.
    path=sh.segmentize(sh.boundary(poly),size/2)
    ij=(sh.get_coordinates(path)*k).astype(int)-[i[0],j[0]]
    near=np.zeros_like(keep)
    for di in (-1,0,1):
        for dj in (-1,0,1):
            near[(ij[:,1]+dj).clip(0,len(j)-1),(ij[:,0]+di).clip(0,len(i)-1)]=True
    y,x=np.nonzero(near)
    boxes=sh.box(i[x]/k,j[y]/k,(i[x]+1)/k,(j[y]+1)/k)
    border=sh.boundary(poly)
    sh.prepare(border)
    hit=sh.intersects(border,boxes)
    keep[y[hit],x[hit]]=False
    clipped=[sh.clip_by_rect(poly,*box) for box in sh.bounds(boxes[hit])]
    parts=sh.get_parts(clipped)
    parts=parts[sh.area(parts)>0]
    yy,xx=np.nonzero(keep)
    full=np.column_stack([i[xx],j[yy]])/k
    assert abs(poly.area-len(full)*size**2-sh.area(parts).sum()) < 2e-9
    print('complete cells',len(full),'partial cells',sum(sh.area(clipped)>0),
          'partial pieces',len(parts),'max vertices per piece',max(sh.get_num_coordinates(parts))-1)
    return full,parts


def partial(parts,pr,digits=None):
    """Project the vertices of each border fragment with its assigned meridian."""
    bounds=sh.bounds(parts)
    shift=bounds[:,[0,2]].mean(axis=1) if pr is LOCAL else np.zeros(len(parts))
    coords,idx=sh.get_coordinates(parts,return_index=True)
    coords[:,0]-=shift[idx]
    xy=project(pr,coords)
    if digits is not None:
        xy=xy.round(digits)
    g=sh.set_coordinates(parts.copy(),xy)
    c=project(pr,sh.get_coordinates(sh.centroid(g)),inverse=True)
    c[:,0]+=shift
    return sh.area(g), c


def reconstruction(year,variant,k=100):
    print('\nPRG',year,variant,'grid',1/k,'deg')
    p=data(year,variant)[0]
    foot,ang,h,m=continuous(p)
    full,parts=cells(p,k)
    for name,pr,digits in [('Local-GK',LOCAL,None),('PL-LAEA',LAEA,None),('PL-LAEA cm',LAEA,2)]:
        if k != 100 and pr is not LOCAL:
            continue
        chunks = [polygons(squares(group,1/k),pr,digits)[:2]
                  for group in np.array_split(full,1+len(full)//100000)]
        fa,fc = (np.concatenate(arrays) for arrays in zip(*chunks))
        pa,pc=partial(parts,pr,digits)
        a,c=np.r_[fa,pa],np.vstack([fc,pc])
        point=np.average(c,axis=0,weights=a)
        base=np.average(fc,axis=0,weights=fa)
        masspt,massh=mass(c,a)
        print(name, 'area',round(a.sum(),3),'m², full area range',np.round([min(fa),max(fa)],2),
              'partial range',np.round([min(pa),max(pa)],2))
        print('  all cells',location(point),'to published',en(point,P26[variant]))
        print('  complete ',location(base),'to published',en(base,P26_FULL[variant]))
        print('  relative to continuous means (m): angles',en(ang,point),'ECEF',en(foot,masspt),'dh',massh-h)
        print('  same grid switch angular to Cartesian, shift',en(point,masspt))
        if variant == 'A' and k == 100 and pr is LOCAL:
            # Compare areas and counts separately with Banasik et al. (2026, pp. 20–21).
            excess = a.sum() - 313932947354
            print('  Local-GK area minus published case A (m²)', round(excess,3))
            assert (len(fa), len(pa), round(excess)) == {
                2024: (409833, 4985, 284750),
                2025: (409837, 4982, 4334857),
            }[year]
        if (year,variant,k) == (2025,'B',100) and pr is LOCAL:
            # The parallel at 55 N is a cell edge. No fragment straddles it.
            north = full[:,1] >= 55
            border = sh.bounds(parts)
            assert not np.any((border[:,1] < 55) & (border[:,3] > 55))
            offshore = border[:,1] >= 55
            keep = ~np.r_[north,offshore]
            capped = np.average(c[keep],axis=0,weights=a[keep])
            shift = en(point,capped)
            print('  northern edge (degrees)', np.ceil(p.bounds[3]*k)/k,
                  'complete cells and pieces north of 55 N', north.sum(), offshore.sum())
            print('  capped at 55 N, pieces', keep.sum(), 'minimum complete area (m²)',
                  round(min(fa[~north]),2), 'shift (m)', shift)
            assert (north.sum(),offshore.sum(),keep.sum()) == (183,90,426806)
            assert round(min(fa),2) == 711965.16 and round(min(fa[~north]),2) == 712493.23
            assert round(shift[2],2) == 161.04


if __name__ == '__main__':
    np.set_printoptions(precision=6,suppress=True)
    five()
    p25check()
    for k in (50,100,200):
        reconstruction(2025,'B',k)
    reconstruction(2024,'A')
    reconstruction(2025,'A')
