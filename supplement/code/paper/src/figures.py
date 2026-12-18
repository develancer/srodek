"""Draw the article's original diagrams and maps from the measured data.
Run with no arguments to write vector PDFs and 600 dpi Word images. Use
'python src/figures.py 2 3 --draft' for fast low-resolution proof images.
All coordinates passed to Page are millimetres from the upper left.
"""

import csv
import sys

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.patheffects as effects
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties, findfont
from matplotlib.patches import Circle, FancyArrowPatch, PathPatch, Polygon, Rectangle
from matplotlib.path import Path as MPath

from lambert import Lambert
from surface import BUILD, DATA, EARTH, PAPER

OUT = PAPER / "figures"
OUT.mkdir(exist_ok=True)
WIDTH = 135.4
INK = "#152E3C"
SEA = "#005C64"
FILL = "#DFEEEB"
LINE = "#30586A"
WATER = "#9BCAD6"
PAPERWHITE = "#FFFFFF"
PALE = "#F5F8F9"
RED = "#A43A14"
PLUM = "#633C8E"
MID = "#3F5965"
GRID = "#496770"  # Contrast ratios of 5.08 against FILL and 3.42 against WATER.
MUTE = "#CAD9DC"
SILVER = "#DAE4E6"
BLACK = "#12222D"
FAMILY = "Arial"
try:
    findfont(FontProperties(family=FAMILY), fallback_to_default=False)
except ValueError:
    FAMILY = "Liberation Sans"
matplotlib.rcParams.update(
    {
        "font.family": FAMILY,
        "font.size": 11,
        "mathtext.fontset": "stix",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "pdf.compression": 9,
        "axes.unicode_minus": True,
        "figure.facecolor": "white",
        "hatch.linewidth": 0.53,
        "lines.solid_capstyle": "round",
        "lines.solid_joinstyle": "round",
        "path.simplify": False,
        "savefig.pad_inches": 0,
    }
)
with (DATA / "centres.csv").open() as f:
    RESULTS = {(r["region"], r["method"]): r for r in csv.DictReader(f)}
OUTLINES = np.load(DATA / "outlines.npz")


def ll(region, marker):
    r = RESULTS[(region, marker)]
    return float(r["lon"]), float(r["lat"])


def halo(n=2, c="white"):
    return [effects.withStroke(linewidth=n, foreground=c)] if n else []


class Page:
    def __init__(self, height, name, title):
        self.h = height
        self.name = name
        self.title = title
        self.fig = plt.figure(figsize=(WIDTH / 25.4, self.h / 25.4), dpi=140)
        self.ax = self.fig.add_axes([0, 0, 1, 1], xlim=(0, WIDTH), ylim=(self.h, 0))
        self.ax.set_axis_off()
        self.labels = []

    def line(self, x, y, col=INK, lw=0.8, ls="-", z=3, clip=None, under=0):
        obj = self.ax.plot(x, y, color=col, lw=lw, ls=ls, zorder=z, path_effects=halo(under))[0]
        if clip is not None:
            obj.set_clip_path(clip)
        return obj

    def path(self, pts, **kw):
        return self.line(*np.asarray(pts).T, **kw)

    def arrow(self, start, end, col=INK, lw=0.85, size=9, z=6, two=False):
        a = FancyArrowPatch(
            start,
            end,
            arrowstyle="<->" if two else "-|>",
            mutation_scale=size,
            color=col,
            lw=lw,
            zorder=z,
            shrinkA=0.0,
            shrinkB=0.0,
        )
        self.ax.add_patch(a)

    def t(
        self,
        x,
        y,
        s,
        col=INK,
        align="left",
        size=11,
        bold=False,
        italic=False,
        glow=0,
        bg="white",
        rot=0,
        z=10,
        va="center",
        ls=1.09,
    ):
        t = self.ax.text(
            x,
            y,
            s,
            color=col,
            ha=align,
            va=va,
            fontsize=size,
            linespacing=ls,
            fontweight="bold" if bold else "normal",
            style="italic" if italic else "normal",
            zorder=z,
            rotation=rot,
            path_effects=halo(glow, bg),
        )
        self.labels.append(t)
        return t

    def box(self, x, y, w, h, fc="none", ec="none", lw=0.6, z=0):
        obj = Rectangle((x, y), w, h, facecolor=fc, edgecolor=ec, lw=lw, zorder=z)
        self.ax.add_patch(obj)
        return obj

    def circle(self, x, y, r, fc="none", ec=INK, lw=0.75, z=5):
        self.ax.add_patch(Circle((x, y), r, facecolor=fc, edgecolor=ec, lw=lw, zorder=z))

    def mark(self, x, y, code, r=1.5, z=9):
        col = {
            "C": SEA,
            "F": INK,
            "Q": RED,
            "G": MID,
            "P": RED,
            "B": RED,
            "S": INK,
            "M": INK,
        }[code]
        if code == "S":
            self.circle(x, y, r, "white", col, 0.85, z)
            self.line([x - 1.6 * r, x + 1.6 * r], [y, y], col, lw=1.0, z=z + 1)
            self.line([x, x], [y - 1.6 * r, y + 1.6 * r], col, lw=1.0, z=z + 1)
        elif code in ("C", "B", "M"):
            self.circle(x, y, r, col, "white", 0.85, z)
        elif code == "Q":
            self.box(x - r, y - r, 2 * r, 2 * r, RED, "white", 0.88, z)
        elif code in ("P", "G"):
            self.box(x - 0.82 * r, y - 0.82 * r, 1.64 * r, 1.64 * r, col, "white", 0.8, z)
        elif code == "F":
            pts = np.array([[0, -1.2], [1, 0], [0, 1.2], [-1, 0]]) * r + [x, y]
            self.ax.add_patch(Polygon(pts, facecolor=col, edgecolor="white", lw=0.8, zorder=z))

    def panel(self, x, y, letter, title):
        self.t(x, y, letter, SEA, bold=True, size=11.4)
        self.t(x + 7.6, y, title, INK, bold=True, size=11.4)

    def lead(self, p, end, s, col=INK, align="left", bend=None, **kw):
        x, y = end
        k = 1 if align == "left" else -1
        self.path(
            [p] + ([bend] if bend else []) + [(x - k * 0.9, y)], col=col, lw=0.73, z=7, under=1.55
        )
        self.t(x, y, s, col, align, glow=2.7, **kw)

    def save(self):
        self.fig.canvas.draw()
        r = self.fig.canvas.get_renderer()
        old = []
        for t in self.labels:
            box = t.get_window_extent(r).transformed(self.ax.transData.inverted())
            if (
                box.xmin < 0.2
                or box.ymin < 0.2
                or box.xmax > WIDTH - 0.2
                or box.ymax > self.h - 0.2
            ):
                print(self.name, "check bounds", t.get_text(), box)
            for s, b in old:
                if box.shrunk(0.98, 0.95).overlaps(b.shrunk(0.98, 0.95)):
                    print(self.name, "check labels", s, t.get_text())
            old.append((t.get_text(), box))
        self.fig.savefig(BUILD / (self.name + ".png"), dpi=160)
        if "--draft" not in sys.argv:
            meta = {
                "Title": self.title,
                "Author": "Piotr T. Różański",
                "CreationDate": None,
                "ModDate": None,
            }
            self.fig.savefig(OUT / (self.name + ".pdf"), metadata=meta)
            self.fig.savefig(OUT / (self.name + ".png"), dpi=600)
        plt.close(self.fig)


class Map:
    """The pole of the authalic sphere is the normal foot C for this region."""

    def __init__(self, page, name, top, height, km_per_mm):
        self.page = page
        self.name = name
        self.map = Lambert(ll(name, "C"))
        assert np.allclose(OUTLINES[name + "_origin"], self.map.origin, rtol=0, atol=1.0e-9)
        self.origin = np.array([WIDTH / 2, top + height / 2])
        self.div = np.array([km_per_mm, -km_per_mm])
        self.top = top
        self.height = height
        self.clip = page.box(0.35, top, WIDTH - 0.70, height, "#FAFCFC")

    def coords(self, x, y):
        return np.r_[x / self.div[0] + self.origin[0], y / self.div[1] + self.origin[1]]

    def project(self, lon, lat):
        x, y = self.map(lon, lat)
        return x / (1000 * self.div[0]) + self.origin[0], y / (1000 * self.div[1]) + self.origin[1]

    def marker(self, k):
        return np.array(self.project(*ll(self.name, k)))

    def outline(self, key=None, fc=FILL, ec=LINE, lw=0.65, z=2, hatch=None):
        k = key or self.name
        path = MPath(OUTLINES[k] / self.div + self.origin, OUTLINES[k + "_codes"])
        o = PathPatch(
            path, facecolor=fc, edgecolor=ec, lw=lw, joinstyle="round", zorder=z, hatch=hatch
        )
        self.page.ax.add_patch(o)
        o.set_clip_path(self.clip)
        return o

    def grat(self, longitudes, latitudes, lo=(-180, 180), la=(-90, 90)):
        for lat in latitudes:
            lon = np.linspace(*lo, 1001)
            self.page.line(
                *self.project(lon, np.full_like(lon, lat)), GRID, 0.44, clip=self.clip, z=2.5
            )
        for lon in longitudes:
            lat = np.linspace(*la, 401)
            self.page.line(
                *self.project(np.full_like(lat, lon), lat), GRID, 0.44, clip=self.clip, z=2.5
            )

    def glabel(self, lon, lat, s, **kw):
        self.page.t(*self.project(lon, lat), s, MID, align="center", glow=2.8, **kw)

    def frame(self):
        self.page.box(0.35, self.top, WIDTH - 0.7, self.height, ec="#94AFB5", lw=0.55, z=11)

    def scale(self, x, y, km):
        # This is the scale along an east-going geodesic starting at the pole.
        a, b, _ = EARTH.fwd(*self.map.origin, 90, km * 1000)
        v = np.linalg.norm(self.marker("C") - self.project(a, b))
        self.page.box(x, y, v, 1.0, "white", INK, 0.71, z=6)
        self.page.box(x, y, v / 2, 1.0, INK, INK, 0.71, z=6)
        self.page.t(x + v / 2, y - 3.1, f"{km} km", INK, "center", glow=2.5)


def strip():
    p = Page(73.0, "01-strip", "Averaging a thin strip along half a parallel")
    p.panel(1.0, 3.8, "A", "View from the pole")
    p.panel(69.7, 3.8, "B", "Meridian section")
    p.line([66, 66], [9, 71], MUTE, 0.68)
    latitude = 35.0
    theta = np.radians(latitude)
    q_text = f"{latitude:g}° N"
    k = 2 / np.pi
    phi = np.arctan(np.tan(theta) / k)
    # Both coordinate views use the same scale.
    R = 27.8
    rr = R * np.cos(theta)
    cx, cy = 31.6, 37.2
    q = cx + rr, cy
    m = cx + rr * k, cy
    # Orthographic view. At 35° the strip falls inside the equatorial limb.
    p.circle(cx, cy, R, PALE, LINE, 1.05, z=1)
    p.circle(cx, cy, rr, "none", GRID, 0.77, z=1.5)
    t = np.linspace(-np.pi / 2, np.pi / 2, 240)
    p.line(cx + rr * np.cos(t), cy - rr * np.sin(t), RED, 3.65, z=2)
    p.line([cx, cx], [cy - rr, cy + rr], MID, 0.74, (0, (3, 3)))
    p.line([cx, q[0]], [cy, cy], MID, 0.86)
    p.circle(cx, cy, 0.65, INK, INK, 0.3, z=6)
    p.t(cx - 2.7, cy, "Pole", INK, "right")
    p.mark(*m, "M", 1.45)
    p.mark(*q, "B", 1.60)
    p.lead(q, (cx + R + 1.85, cy), r"$Q$", RED, bold=True, size=13)
    p.t(m[0], m[1] + 4.3, r"$\mu$", INK, "center", size=13)
    p.t(cx + 7.6, cy - 13.7, "Strip\n" + q_text, RED, "center", bold=True)
    p.arrow((q[0] - 0.5, cy - 5.0), (m[0], cy - 5.0), RED, lw=1.1)
    p.t(cx, 69.2, "Equator", LINE, "center")
    x0, y0 = 80.4, 52.8
    q2 = x0 + rr, y0 - R * np.sin(theta)
    mu = x0 + rr * k, q2[1]
    normal = x0 + R * np.cos(phi), y0 - R * np.sin(phi)
    t = np.linspace(0, np.pi / 2, 230)
    arc = np.c_[x0 + R * np.cos(t), y0 - R * np.sin(t)]
    p.ax.add_patch(Polygon(np.vstack(([x0, y0], arc)), facecolor=PALE, edgecolor="none"))
    p.line(*arc.T, LINE, 1.05)
    p.line([x0, x0], [y0 + 1.6, y0 - R - 5], MID, 0.85)
    p.line([x0 - 1.6, x0 + R + 4], [y0, y0], MID, 0.85)
    p.t(x0, y0 - R - 8.5, "Pole", INK, "center")
    p.t(x0 + R + 10, y0 + 3.7, "Equator", LINE, "center")
    p.circle(x0, y0 - R, 0.65, INK, INK, 0.3, z=6)
    p.line([x0, mu[0]], [mu[1]] * 2, GRID, 0.76, (0, (2, 2)))
    p.line([mu[0], q2[0]], [mu[1]] * 2, RED, 1.1)
    p.path([(x0, y0), q2], col=RED, lw=0.9, ls=(0, (3, 2)))
    p.path([(x0, y0), normal], col=SEA, lw=1.2)
    p.circle(x0, y0, 0.65, INK, INK, 0.35)
    p.t(x0 - 1.7, y0 + 2.7, r"$O$", INK, "right", size=12)
    p.mark(*q2, "B", 1.65)
    p.mark(*normal, "C", 1.65)
    p.mark(*mu, "M", 1.40)
    p.lead(mu, (87.3, 29.0), r"$\mu$", INK, align="right", size=14)
    p.lead(normal, (106.0, 22.2), rf"$C$    {np.degrees(phi):.2f}° N", SEA, bold=True)
    p.lead(q2, (111.0, q2[1]), r"$Q$    " + q_text, RED, bold=True)
    p.t(101.4, 69.2, "Same height for " + r"$\mu$" + " and " + r"$Q$", MID, "center")
    p.save()


def poland():
    p = Page(
        150.0,
        "02-poland",
        "Poland, territory and local displacements of the published and geometric centres",
    )
    m = Map(p, "Poland", 0.75, 95, 8.35)
    m.outline(fc=WATER, ec=LINE, lw=0.82)
    m.outline("Land", fc=FILL, ec=LINE, lw=0.54, z=2.2)
    m.grat([16, 19, 22], [50, 52, 54], lo=(9, 30), la=(47, 57))
    for lon in [16, 19, 22]:
        m.glabel(lon, 55.48, str(lon) + "° E")
    for lat in [50, 52, 54]:
        _x, y = m.project(12.4, lat)
        p.t(2.4, y - 0.2, str(lat) + "° N", MID, glow=3.0)
    p.lead(
        m.project(17.6, 54.89),
        (28.7, 10.6),
        "Maritime\nwaters",
        LINE,
        align="right",
        bend=(39, 10.6),
    )
    lon = np.linspace(16.0, 28.0, 160)
    p.line(*m.project(lon, np.full_like(lon, 55)), RED, 0.83, (0, (3, 3)), z=5, clip=m.clip)
    p.t(132.9, m.project(27.5, 55)[1], "55° N", RED, "right", glow=3.0)
    c = m.marker("C")
    p.mark(*c, "C", 1.72)
    p.lead(c, (76.3, 42.0), "Nowa Wieś", SEA, bold=True, bend=(73.0, 42.0))
    m.scale(106, 91.0, 200)
    m.frame()
    p.panel(1.0, 102.0, "A", "Published locations")
    p.panel(70.0, 102.0, "B", "Three estimates")
    p.line([66.0, 66.0], [99.7, 148.8], MUTE, 0.68)
    old = ll("Poland", "N18")

    def offset(origin, target, scale, ref):
        # Both insets enlarge the same Lambert map. Only the distances
        # written beside them are inverse geodesic lengths.
        xy = np.array(m.map(*target)) - np.array(m.map(*origin))
        return xy * np.array([scale, -scale]) + ref

    base = (29.0, 111.5)
    b = offset(old, ll("Poland", "B26"), 0.00945, base)
    a = offset(old, ll("Poland", "P25"), 0.00945, base)
    p.path([base, b, a], col=LINE, lw=1.1, z=3)
    p.mark(*base, "C", 1.12)
    p.mark(*b, "B", 0.69)
    p.mark(*a, "P", 0.86)
    p.lead(base, (34.0, 111.5), "2018", SEA, bold=True)
    p.t(44.3, 111.5, "Nowa Wieś", INK)
    p.lead(a, (25.0, 145.5), "2025", RED, bold=True, bend=(22, 145.5))
    p.t(35.3, 145.5, "Pędzich", INK)
    p.lead(b, (25.0, 137.6), "2026", RED, bold=True, bend=(22, 137.6))
    p.t(35.3, 137.6, "Banasik et al.", INK)
    published_m = EARTH.inv(*old, *ll("Poland", "B26"))[2]
    p.t(26.5, 124.4, f"{published_m:.0f} m", INK, bold=True)
    grid = offset(ll("Poland", "C"), ll("Poland", "G1000"), 88.0, (81.0, 111.6))
    end = offset(ll("Poland", "C"), ll("Poland", "F"), 88.0, (81.0, 111.6))
    p.path([(81.0, 111.6), end], col=LINE, lw=1.15, z=3)
    p.mark(81.0, 111.6, "C", 0.96)
    p.mark(*grid, "G", 1.0)
    p.mark(*end, "F", 1.25)
    p.lead((81.0, 111.6), (93.0, 109.8), "Integral  " + r"$C$", SEA, bold=True, bend=(87.0, 109.8))
    p.lead(grid, (93.0, 117.7), "Albers, 1000 × 1000", MID, bend=(87.0, 117.7))
    separation_m = float(RESULTS[("Poland", "F")]["from_C_m"])
    p.t(87.8, 127.5, f"{separation_m:.3f} m", INK, bold=True)
    p.lead(end, (93.0, 142.8), "Geodesic  " + r"$F$", INK, bold=True)
    p.save()


def antarctica():
    p = Page(
        135.0,
        "03-antarctica",
        "Antarctica and the parallel of mean latitude",
    )
    m = Map(p, "Antarctica", 0.75, 133.0, 47.0)
    m.outline(fc=WATER, lw=0.66)
    m.outline("Grounded", fc=FILL, ec=LINE, lw=0.48, z=2.24)
    m.grat([0, 45, 90, 135, 180, -135, -90, -45], [-70, -80], la=(-90, -40))
    lon = np.linspace(-180.0, 180.0, 900)
    lat = float(RESULTS[("Antarctica", "Q")]["lat"])
    ring = m.project(lon, np.full_like(lon, lat))
    p.line(*ring, RED, 1.34, (0, (4, 2.4)), z=5, under=2.55)
    m.glabel(90, -59.0, "90° E")
    m.glabel(180, -64.5, "180°")
    m.glabel(0, -63.0, "0°")
    m.glabel(-90, -67.3, "90° W")
    m.glabel(-154, -70, "70° S")
    m.glabel(-133, -80, "80° S")
    p.lead(m.project(171, -80.2), (108.0, 98.4), "Ross\nIce Shelf", LINE, bend=(104, 98.4))
    p.lead(
        m.project(41.0, lat),
        (30.5, 27.5),
        f"Mean parallel\n{abs(lat):.2f}° S",
        RED,
        "right",
        bend=(35.0, 27.5),
        bold=True,
    )
    p.lead(
        m.project(-61.0, -81.0),
        (28.7, 100.8),
        "Ronne\nIce Shelf",
        LINE,
        "right",
        bend=(35.0, 100.8),
    )
    s = m.project(0.0, -90.0)
    p.mark(*s, "S", 1.23)
    p.lead(s, (60.3, 83.0), "South Pole", INK, "right", bend=(64.0, 83.0))
    c = m.marker("C")
    limit = m.project(m.map.origin[0], lat)
    p.arrow((c[0], c[1] - 1.65), (limit[0], limit[1] + 0.52), col=INK, two=True, size=8)
    d = float(RESULTS[("Antarctica", "C")]["from_Q_parallel_m"])
    p.t(c[0] - 2.0, (c[1] + limit[1]) / 2, f"{d / 1000:.0f} km", INK, "right", glow=3.0)
    p.mark(*c, "C", 1.54)
    p.lead(c, (76.0, 63.7), r"$C$, $F$", SEA, bend=(73.0, 63.7), bold=True, size=13)
    m.scale(106.0, 128.5, 1000)
    m.frame()
    p.save()


def russia():
    p = Page(95.5, "04-russia", "Angular and geometric centres of Russia")
    m = Map(p, "Russia", 0.75, 94.0, 67.5)
    m.outline(lw=0.57)
    m.grat([30, 60, 90, 120, 150, 180], [50, 60, 70, 80], la=(20.0, 90.0))
    for lon, lat in [(30, 48.4), (60, 42), (90, 40), (120, 41), (150, 43.5), (180, 56)]:
        m.glabel(lon, lat, str(lon) + ("° E" if lon != 180 else "°"))
    for lon, lat in [(67, 50), (57, 60), (12, 70), (26, 80)]:
        m.glabel(lon, lat, str(lat) + "° N")
    s = m.project(0.0, 90.0)
    p.mark(*s, "S", 1.03)
    p.lead(s, (53.0, 5.4), "North Pole", INK, "right", bend=(61.0, 5.4))
    c, q = m.marker("C"), m.marker("Q")
    p.path([c, q], col=INK, lw=1.16, under=2.4)
    p.mark(*c, "C", 1.51)
    p.mark(*q, "Q", 1.34)
    p.lead(c, (76.0, 44.1), r"$C$, $F$", SEA, bend=(73.0, 44.1), size=13)
    p.lead(q, (77.5, 61.2), r"$Q$", RED, bend=(75.2, 61.2), size=13.5)
    d = float(RESULTS[("Russia", "Q")]["from_C_m"])
    p.t(65.6, 52.1, f"{d / 1000:.1f} km", INK, "right", glow=3.0)
    m.scale(101.6, 90.0, 2000)
    m.frame()
    p.save()


if __name__ == "__main__":
    nums = [int(a) for a in sys.argv[1:] if a.isdigit()]
    for i, fn in enumerate((strip, poland, antarctica, russia), 1):
        if not nums or i in nums:
            fn()
