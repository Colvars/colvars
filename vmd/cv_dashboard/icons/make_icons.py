#!/usr/bin/env python3
"""Generate the Colvars Dashboard's (cvdash) toolbar, tab and menu icons.

The plot icons are miniatures of the dashboard's plots, drawn with the
plugin's palettes; the action icons share one glyph style with
DynNetView's and DihedralView's.  Each icon is drawn at 16x
supersampling and downsampled, so that the 16, 24 and 32 px versions
stay crisp.

    cd icons && python3 make_icons.py
Requires Pillow.
"""
import math
from pathlib import Path
from PIL import Image, ImageDraw

HERE = Path(__file__).resolve().parent
SIZES = (16, 24, 32)
SS = 16                       # supersampling factor
BASE = 32                     # design grid: 32 x 32 units

INK = (59, 66, 80)
MUTED = (138, 144, 156)
GRID = (214, 219, 228)
CARD = (255, 255, 255)
CARD_EDGE = (180, 187, 199)
ACCENT = (31, 95, 174)
CURSOR = (214, 39, 40)
# VMD's colours of the first communities (blue, red, green, orange, purple, cyan)
COMM = [(0, 0, 255), (255, 0, 0), (0, 178, 0), (255, 127, 0), (166, 0, 255), (0, 255, 255)]
COMM = [(46, 89, 196), (212, 52, 52), (44, 150, 64), (236, 132, 28), (132, 70, 196), (40, 170, 190)]
DIVERGING = ["#053061", "#2a71b2", "#9bc9e0", "#f7f6f6", "#fbccb4", "#d05548", "#67001f"]
VIRIDIS = ["#440154", "#3b528b", "#21918c", "#5ec962", "#fde725"]


def hexrgb(h):
    h = h.lstrip("#")
    return tuple(int(h[i:i + 2], 16) for i in (0, 2, 4))


def ramp(stops, t):
    t = min(max(t, 0.0), 1.0) * (len(stops) - 1)
    k = min(int(t), len(stops) - 2)
    f = t - k
    a, b = hexrgb(stops[k]), hexrgb(stops[k + 1])
    return tuple(int(round(a[i] + (b[i] - a[i]) * f)) for i in range(3))


class Canvas:
    """Draw in 32 x 32 design units at SS x resolution."""

    def __init__(self):
        self.n = BASE * SS
        self.img = Image.new("RGBA", (self.n, self.n), (0, 0, 0, 0))
        self.d = ImageDraw.Draw(self.img)

    def u(self, v):
        return v * SS

    def pts(self, xy):
        return [(self.u(x), self.u(y)) for x, y in xy]

    def line(self, xy, fill, width=1.0):
        self.d.line(self.pts(xy), fill=fill, width=max(1, int(self.u(width))), joint="curve")

    def rect(self, x0, y0, x1, y1, fill=None, outline=None, width=1.0, r=0):
        box = [self.u(x0), self.u(y0), self.u(x1), self.u(y1)]
        w = max(1, int(self.u(width))) if outline else 0
        if r:
            self.d.rounded_rectangle(box, radius=self.u(r), fill=fill, outline=outline, width=w)
        else:
            self.d.rectangle(box, fill=fill, outline=outline, width=w)

    def ellipse(self, cx, cy, rx, ry=None, fill=None, outline=None, width=1.0):
        ry = rx if ry is None else ry
        self.d.ellipse([self.u(cx - rx), self.u(cy - ry), self.u(cx + rx), self.u(cy + ry)],
                       fill=fill, outline=outline, width=max(1, int(self.u(width))) if outline else 0)

    def polygon(self, xy, fill=None, outline=None, width=1.0):
        self.d.polygon(self.pts(xy), fill=fill, outline=outline,
                       width=max(1, int(self.u(width))) if outline else 0)

    def arc(self, cx, cy, r, a0, a1, fill, width=1.0):
        self.d.arc([self.u(cx - r), self.u(cy - r), self.u(cx + r), self.u(cy + r)],
                   a0 - 90, a1 - 90, fill=fill, width=max(1, int(self.u(width))))

    def save(self, name):
        for s in SIZES:
            self.img.resize((s, s), Image.LANCZOS).save(HERE / f"{name}_{s}.png")


def card(c):
    """The miniature-plot 'card' shared by all plot icons."""
    c.rect(1.5, 1.5, 30.5, 30.5, fill=CARD, outline=CARD_EDGE, width=1.4, r=4)


GREEN = (46, 139, 87)
WHITE = (255, 255, 255, 255)


def tint(col, f):
    """`col` mixed with white; f = 0 keeps it, f = 1 is white."""
    return tuple(int(round(v + (255 - v) * f)) for v in col[:3])


def shade(col, f):
    """`col` mixed with black."""
    return tuple(int(round(v * (1 - f))) for v in col[:3])


def arrow(c, p0, p1, col, width=2.0, head=None, both=False, halo=0.0):
    """A straight arrow from p0 to p1 with a filled head (two if `both`)."""
    head = head or width * 2.4
    (x0, y0), (x1, y1) = p0, p1
    dx, dy = x1 - x0, y1 - y0
    ln = math.hypot(dx, dy)
    ux, uy = dx / ln, dy / ln
    nx, ny = -uy, ux
    hw = head * 0.62

    def tip(px, py, sx, sy, fill, grow=0.0):
        px, py = px + sx * grow, py + sy * grow
        bx, by = px - sx * (head + 2 * grow), py - sy * (head + 2 * grow)
        w = hw + grow
        c.polygon([(px, py), (bx + nx * w, by + ny * w), (bx - nx * w, by - ny * w)], fill=fill)

    a = (x0 + ux * head * 0.7, y0 + uy * head * 0.7) if both else p0
    b = (x1 - ux * head * 0.7, y1 - uy * head * 0.7)
    if halo:
        c.line([a, b], WHITE, width + 2 * halo)
        tip(x1, y1, ux, uy, WHITE, halo)
        if both:
            tip(x0, y0, -ux, -uy, WHITE, halo)
    c.line([a, b], col, width)
    tip(x1, y1, ux, uy, col)
    if both:
        tip(x0, y0, -ux, -uy, col)


def sphere(c, x, y, r, col, edge=1.0):
    """An atom: a disc with an outline and a soft highlight."""
    c.ellipse(x, y, r, fill=(*col, 255), outline=INK, width=edge)
    c.ellipse(x - r * 0.33, y - r * 0.33, r * 0.34, fill=(*tint(col, 0.55), 255))


def plus_badge(c, cx=24.2, cy=24.2, r=6.2):
    """The green 'add' badge, with a white ring to lift it off the glyph."""
    c.ellipse(cx, cy, r + 1.2, fill=WHITE)
    c.ellipse(cx, cy, r, fill=(*GREEN, 255))
    k = r * 0.58
    c.line([(cx - k, cy), (cx + k, cy)], WHITE, 2.3)
    c.line([(cx, cy - k), (cx, cy + k)], WHITE, 2.3)


def page(c, x0, y0, x1, y1, fold=5.5, fill=CARD, width=1.3):
    """A document page with a folded top-right corner."""
    c.polygon([(x0, y0), (x1 - fold, y0), (x1, y0 + fold), (x1, y1), (x0, y1)],
              fill=fill, outline=INK, width=width)
    c.polygon([(x1 - fold, y0), (x1 - fold, y0 + fold), (x1, y0 + fold)],
              fill=(214, 221, 232, 255), outline=INK, width=width * 0.8)


def braces(c, cx, cy, h=13.0, gap=3.0, w=4.2, col=ACCENT, width=2.3):
    """A bold '{ }' pair centred on (cx, cy)."""
    yt, yb = cy - h / 2, cy + h / 2
    for s in (-1, 1):
        xo = cx + s * gap              # the brace's ends (towards the centre)
        xm = xo + s * w * 0.5          # the stem
        xp = xo + s * w                # the middle point
        c.line([(xo, yt), (xm, yt + h * 0.12), (xm, cy - h * 0.13), (xp, cy),
                (xm, cy + h * 0.13), (xm, yb - h * 0.12), (xo, yb)], (*col, 255), width)


def dashed(c, p0, p1, col, width=1.0, dash=2.6, gap=1.6):
    (x0, y0), (x1, y1) = p0, p1
    ln = math.hypot(x1 - x0, y1 - y0)
    ux, uy = (x1 - x0) / ln, (y1 - y0) / ln
    t = 0.0
    while t < ln:
        e = min(t + dash, ln)
        c.line([(x0 + ux * t, y0 + uy * t), (x0 + ux * e, y0 + uy * e)], col, width)
        t += dash + gap


def blob(cx, cy, r, bumps, phase=0.0, n=72):
    """A closed wobbly outline: r * (1 + sum a*cos(k*theta + p))."""
    pts = []
    for i in range(n):
        t = 2 * math.pi * i / n
        rr = r * (1 + sum(a * math.cos(k * t + p + phase) for k, a, p in bumps))
        pts.append((cx + rr * math.cos(t), cy + rr * math.sin(t)))
    return pts


# ----------------------------------------------------------------- plot icons
def tab_timeline():
    """Time series: two variables over time, a restraint centre, the current frame."""
    c = Canvas(); card(c)
    x0, x1, yt, yb = 5, 27, 6, 26
    dashed(c, (x0, 17), (x1, 17), MUTED, 1.2)                    # restraint centre
    n = 40
    for y0, y1, amp, cyc, col in ((24.5, 18, 1.7, 3.2, COMM[0]), (9, 10, 1.5, 2.5, COMM[3])):
        xy = []
        for i in range(n + 1):
            t = i / n
            v = (y1 + (y0 - y1) * math.exp(-3.5 * t)
                 + amp * math.sin(2 * math.pi * cyc * t) + 0.5 * amp * math.sin(2 * math.pi * 2.3 * cyc * t + 1))
            xy.append((x0 + (x1 - x0) * t, max(yt, min(yb, v))))
        c.line(xy, (*col, 255), 1.6)
    c.line([(21, yt - 1), (21, yb + 1)], (*CURSOR, 255), 1.6)
    c.save("tab_timeline")


def tab_dist():
    """Distribution: a histogram, its cumulative curve and the current value."""
    c = Canvas(); card(c)
    x0, x1, yt, yb = 5, 27, 6, 26
    hs = [2, 5, 10, 16, 18, 13, 7, 3]
    w = (x1 - x0) / len(hs)
    for i, h in enumerate(hs):
        c.rect(x0 + i * w + 0.25, yb - h, x0 + (i + 1) * w - 0.25, yb, fill=(*tint(ACCENT, 0.35), 255))
    c.line([(x0 - 0.5, yb), (x1 + 0.5, yb)], MUTED, 1.0)
    tot = float(sum(hs))
    cdf, acc = [(x0, yb)], 0.0
    for i, h in enumerate(hs):
        acc += h
        cdf.append((x0 + (i + 1) * w, yb - (yb - yt) * acc / tot))
    c.line(cdf, INK, 1.3)
    c.line([(19, yt - 1), (19, yb + 1)], (*CURSOR, 255), 1.6)
    c.save("tab_dist")


def tab_pair():
    """2D: one variable against another, two basins, points coloured by time."""
    c = Canvas(); card(c)
    x0, x1, yt, yb = 6, 27, 5, 26
    c.line([(x0, yt), (x0, yb), (x1, yb)], MUTED, 1.1)
    pts = [(10, 20.5), (12.5, 18), (14, 21.5), (10.5, 23.5), (11.5, 20), (14.5, 18.5), (9, 17.5),
           (12.5, 23.5), (13, 15.5), (9.5, 21), (15.5, 23), (17, 17), (18, 14.5), (19.5, 12.5),
           (21.5, 11), (19.5, 9), (22.5, 14), (20, 12.5), (20.5, 8.5), (23, 12), (18.5, 11.5),
           (24.5, 13), (20, 6.5), (21.5, 10), (24.5, 7.5)]
    n = len(pts)
    c.line(pts, GRID, 0.8)
    for i, (x, y) in enumerate(pts):
        c.ellipse(x, y, 1.7, fill=(*ramp(VIRIDIS, i / (n - 1)), 255))
    x, y = pts[-1]
    c.ellipse(x, y, 3.3, outline=(*CURSOR, 255), width=1.3)
    c.save("tab_pair")


def tab_energy():
    """Bias energy: a spiky trace, filled underneath, and the current frame."""
    c = Canvas(); card(c)
    x0, x1, yb = 5, 27, 26
    hs = [2, 3, 2.5, 8, 3.5, 3, 5, 15, 5.5, 4, 3, 9, 4, 3.5, 6, 18, 6, 4.5, 3.5, 7, 4]
    col = COMM[4]
    pts = [(x0 + (x1 - x0) * i / (len(hs) - 1), yb - h) for i, h in enumerate(hs)]
    c.polygon([(x0, yb)] + pts + [(x1, yb)], fill=(*tint(col, 0.68), 255))
    c.line(pts, (*shade(col, 0.1), 255), 1.3)
    c.line([(x0 - 0.5, yb), (x1 + 0.5, yb)], MUTED, 1.0)
    c.line([(21, 5), (21, yb + 1)], (*CURSOR, 255), 1.2)
    c.save("tab_energy")


def tab_forces():
    """Forces: a force oscillating around zero, and a force arrow."""
    c = Canvas(); card(c)
    x0, x1, y0 = 5, 27, 19
    c.line([(x0, y0), (x1, y0)], MUTED, 1.1)                   # zero
    n = 22
    xy = []
    for i in range(n + 1):
        t = i / n
        v = y0 - 5.5 * math.sin(2 * math.pi * 2.2 * t + 0.4) * (0.55 + 0.45 * math.cos(3.1 * t))
        xy.append((x0 + (x1 - x0) * t, v))
    c.line(xy, (*COMM[2], 255), 1.6)
    arrow(c, (5.5, 7), (15, 7), (*INK, 255), 2.2, head=4.2)
    c.save("tab_forces")


def tab_corr():
    """Correlation between the variables: a 5 x 5 matrix."""
    c = Canvas(); card(c)
    m = [[1.0, 0.7, 0.2, -0.4, -0.7],
         [0.7, 1.0, 0.4, -0.2, -0.5],
         [0.2, 0.4, 1.0, 0.3, -0.1],
         [-0.4, -0.2, 0.3, 1.0, 0.6],
         [-0.7, -0.5, -0.1, 0.6, 1.0]]
    x0, y0, n, s = 6, 6, 5, 4.0
    for i in range(n):
        for j in range(n):
            col = ramp(DIVERGING, 0.5 + 0.5 * m[i][j])
            c.rect(x0 + j * s, y0 + i * s, x0 + (j + 1) * s, y0 + (i + 1) * s, fill=(*col, 255))
    c.rect(x0, y0, x0 + n * s, y0 + n * s, outline=INK, width=0.9)
    c.save("tab_corr")


# ----------------------------------------------------------------- action icons
def act_open():
    c = Canvas()
    c.polygon([(3, 9), (12, 9), (14.5, 11.5), (27, 11.5), (27, 25), (3, 25)], fill=(*hexrgb("#f2c46d"), 255), outline=INK, width=1.3)
    c.polygon([(3, 25), (7.5, 15), (30, 15), (26, 25)], fill=(*hexrgb("#f7d88f"), 255), outline=INK, width=1.3)
    c.save("open")


def act_movie():
    """A film strip with a play triangle."""
    c = Canvas()
    c.rect(4, 7, 28, 25, fill=(*INK[:3], 255), r=2)
    for x in (6.5, 11, 15.5, 20, 24.5):
        c.rect(x, 8.5, x + 2, 10.5, fill=(255, 255, 255, 255))
        c.rect(x, 21.5, x + 2, 23.5, fill=(255, 255, 255, 255))
    c.rect(6, 12, 26, 20, fill=(*ACCENT, 255))
    c.polygon([(13.5, 13), (13.5, 19), (19.5, 16)], fill=(255, 255, 255, 255))
    c.save("movie")


def act_save():
    c = Canvas()
    c.rect(4, 4, 28, 28, fill=(*ACCENT, 255), outline=INK, width=1.2, r=2.5)
    c.rect(9, 4, 23, 12, fill=(255, 255, 255, 255), outline=INK, width=1.0)
    c.rect(18.5, 5.5, 21, 10.5, fill=(*ACCENT, 255))
    c.rect(8, 17, 24, 28, fill=(236, 240, 246, 255), outline=INK, width=1.0)
    c.line([(11, 21), (21, 21)], MUTED, 0.9); c.line([(11, 24.5), (21, 24.5)], MUTED, 0.9)
    c.save("save")


def act_export():
    c = Canvas()
    c.rect(3, 5, 21, 27, fill=CARD, outline=INK, width=1.2, r=1.5)
    for y in (10, 14.5, 19, 23.5):
        c.line([(3.5, y), (20.5, y)], GRID, 0.8)
    c.line([(9, 5.5), (9, 26.5)], GRID, 0.8); c.line([(15, 5.5), (15, 26.5)], GRID, 0.8)
    c.rect(3.6, 5.6, 20.4, 9.6, fill=(*COMM[0], 255))
    c.line([(15, 17), (27, 17)], (*COMM[2], 255), 2.6)
    c.polygon([(24, 12.5), (30.5, 17), (24, 21.5)], fill=(*COMM[2], 255))
    c.save("export")


def act_figure():
    c = Canvas()
    c.rect(3, 5, 29, 27, fill=CARD, outline=INK, width=1.3, r=2.5)
    c.rect(6, 8, 26, 24, fill=(247, 249, 252, 255))
    for i, h in enumerate([5, 9, 13, 8, 11]):
        c.rect(7.5 + i * 3.6, 23 - h, 10 + i * 3.6, 23, fill=(*COMM[0], 255))
    c.line([(7, 14), (11, 11), (15, 13), (19, 9), (25, 10.5)], COMM[1], 1.4)
    c.save("figure")


def act_analyze():
    c = Canvas()
    c.ellipse(16, 16, 13, fill=(*hexrgb("#2e8b57"), 255))
    c.polygon([(12.5, 9.5), (23.5, 16), (12.5, 22.5)], fill=(255, 255, 255, 255))
    c.save("analyze")


def act_cancel():
    c = Canvas()
    c.ellipse(16, 16, 13, fill=(*hexrgb("#c0392b"), 255))
    c.rect(11, 11, 21, 21, fill=(255, 255, 255, 255), r=1)
    c.save("cancel")


def act_focus():
    c = Canvas()
    c.ellipse(16, 16, 10, outline=INK, width=1.6)
    c.ellipse(16, 16, 4.5, outline=(*CURSOR, 255), width=1.6)
    for a, b in (((16, 2), (16, 8)), ((16, 24), (16, 30)), ((2, 16), (8, 16)), ((24, 16), (30, 16))):
        c.line([a, b], INK, 1.6)
    c.ellipse(16, 16, 1.4, fill=CURSOR)
    c.save("focus")


def act_render():
    c = Canvas()
    c.rect(3, 9, 29, 26, fill=(*INK, 255), r=3)
    c.rect(10, 5.5, 19, 10, fill=(*INK, 255), r=1)
    c.ellipse(16, 17.5, 6.5, fill=(236, 240, 246, 255))
    c.ellipse(16, 17.5, 4.2, fill=(*ACCENT, 255))
    c.ellipse(14.5, 16, 1.2, fill=(255, 255, 255, 255))
    c.rect(23.5, 11.5, 26.5, 13.5, fill=(*COMM[3], 255))
    c.save("render")


def act_settings():
    c = Canvas()
    cx = cy = 16
    teeth = []
    for k in range(16):
        a = math.radians(k * 22.5)
        r = 13 if k % 2 == 0 else 10
        teeth.append((cx + r * math.sin(a), cy - r * math.cos(a)))
    c.polygon(teeth, fill=(*INK, 255))
    c.ellipse(cx, cy, 8.5, fill=(*INK, 255))
    c.ellipse(cx, cy, 4, fill=(255, 255, 255, 255))
    c.save("settings")


def act_help():
    c = Canvas()
    c.ellipse(16, 16, 13, fill=(*ACCENT, 255))
    c.arc(16, 12.5, 4.8, -90, 150, (255, 255, 255, 255), 2.6)
    c.line([(18.5, 16.6), (16, 19), (16, 20.5)], (255, 255, 255, 255), 2.6)
    c.ellipse(16, 24.5, 1.7, fill=(255, 255, 255, 255))
    c.save("help")


def config_page(c):
    """The Colvars configuration: a page with a bold '{ }'."""
    page(c, 4, 2.5, 22, 28)
    braces(c, 13, 13.5, h=14, gap=1.9, w=5.2, width=3.0)


def act_config_open():
    """Open a Colvars configuration: the '{ }' page on a folder."""
    c = Canvas()
    config_page(c)
    c.polygon([(13, 19.5), (18, 19.5), (20, 21.5), (28.8, 21.5), (28.8, 30), (13, 30)],
              fill=(*hexrgb("#f2c46d"), 255), outline=INK, width=1.3)
    c.polygon([(13, 30), (16, 24), (30.3, 24), (28, 30)],
              fill=(*hexrgb("#f7d88f"), 255), outline=INK, width=1.3)
    c.save("config_open")


def act_config_save():
    """Save the Colvars configuration: the '{ }' page and a down arrow."""
    c = Canvas()
    config_page(c)
    arrow(c, (25, 12), (25, 26.5), (*ACCENT, 255), 3.2, head=6.2, halo=1.2)
    c.line([(18.5, 29.5), (31, 29.5)], (*ACCENT, 255), 2.2)
    c.save("config_save")


def act_edit():
    """Edit: a page and a pencil across it."""
    c = Canvas()
    page(c, 3, 2.5, 21, 28)
    for y in (10, 14.5, 19):
        c.line([(7, y), (17, y)], MUTED, 1.4)
    ux, uy = 1 / math.sqrt(2), -1 / math.sqrt(2)
    nx, ny = -uy, ux
    tx, ty, hw = 10.5, 28.5, 2.7                          # the tip and the half width
    at = lambda s, k: (tx + ux * s + nx * k, ty + uy * s + ny * k)
    c.polygon([at(0, 0), at(6, hw), at(6, -hw)], fill=(*hexrgb("#f1d7a8"), 255), outline=INK, width=1.0)
    c.polygon([at(0, 0), at(2.2, 1.0), at(2.2, -1.0)], fill=(*INK, 255))
    c.polygon([at(6, hw), at(19, hw), at(19, -hw), at(6, -hw)], fill=(*COMM[3], 255), outline=INK, width=1.0)
    c.polygon([at(19, hw), at(21, hw), at(21, -hw), at(19, -hw)], fill=(*MUTED, 255), outline=INK, width=1.0)
    c.polygon([at(21, hw), at(24.5, hw), at(24.5, -hw), at(21, -hw)], fill=(*hexrgb("#e88a94"), 255),
              outline=INK, width=1.0)
    c.save("edit")


def act_new_cv():
    """New collective variable: two atoms and the distance between them."""
    c = Canvas()
    a, b = (7.5, 23.5), (23, 8)
    arrow(c, (10.9, 20.1), (19.6, 11.4), (*INK, 255), 2.0, head=4.8, both=True)
    sphere(c, *a, 4.6, COMM[0])
    sphere(c, *b, 4.6, COMM[1])
    plus_badge(c)
    c.save("new_cv")


def act_new_bias():
    """New bias: a harmonic well with a ball at its bottom."""
    c = Canvas()
    vx, vy = 13, 23.5
    pts = [(vx + x, vy - 17.5 * (x / 10.5) ** 2) for x in [i * 0.5 - 10.5 for i in range(43)]]
    c.line(pts, (*INK, 255), 2.6)
    sphere(c, vx, vy - 5.3, 4.1, COMM[3])
    plus_badge(c)
    c.save("new_bias")


def act_delete():
    """Delete: a trash can."""
    c = Canvas()
    red = hexrgb("#c0392b")
    c.rect(12.5, 3.5, 19.5, 8, outline=INK, width=1.6, r=1)
    c.polygon([(7.5, 10.5), (24.5, 10.5), (22.8, 29), (9.2, 29)], fill=(*red, 255), outline=INK, width=1.2)
    c.rect(5, 7, 27, 10.8, fill=(*INK, 255), r=1.2)
    for x0, x1 in ((13, 13.4), (19, 18.6)):
        c.line([(x0, 14), (x1, 25.5)], WHITE, 2.0)
    c.save("delete")


def act_duplicate():
    """Duplicate: two overlapping pages."""
    c = Canvas()
    page(c, 3, 2.5, 19, 22, fold=4.5, fill=(236, 240, 246, 255))
    page(c, 12, 9.5, 29, 29.5, fold=5)
    for y in (17, 21, 25):
        c.line([(15.5, y), (25.5, y)], MUTED, 1.4)
    c.save("duplicate")


def act_traj():
    """Load a colvars.traj file: a page of columns and an arrow into it."""
    c = Canvas()
    page(c, 9.5, 2.5, 29.5, 29.5)
    c.line([(12.5, 7.5), (21.5, 7.5)], (*ACCENT, 255), 1.8)
    for y in (12.5, 17, 21.5, 26):
        for x in (12.5, 18, 23.5):
            c.line([(x, y), (x + 3.5, y)], MUTED, 1.6)
    arrow(c, (3, 4.5), (15.5, 17), (*COMM[2], 255), 3.0, head=6.6, halo=1.2)
    c.save("traj")


def act_app():
    """Application icon: two atoms, their distance and its time series."""
    c = Canvas()
    c.ellipse(16, 16, 14, fill=WHITE, outline=INK, width=1.2)
    c.line([(9, 12.5), (23, 12.5)], (*INK, 255), 1.5)
    sphere(c, 9, 12.5, 4.2, COMM[0], edge=0.9)
    sphere(c, 23, 12.5, 4.2, COMM[1], edge=0.9)
    xy = [(7.5 + i * 0.85, 22 + 2.6 * math.sin(i * 0.45)) for i in range(21)]
    c.line(xy, (*ACCENT, 255), 2.0)
    c.save("app")


# ----------------------------------------------------------------- panel tabs
def pane_setup():
    """Setup: a selection and the analysis options."""
    c = Canvas()
    c.rect(3, 3, 29, 29, fill=CARD, outline=INK, width=1.2, r=3)
    for i, (on, col) in enumerate(((True, COMM[0]), (True, COMM[1]), (False, MUTED))):
        y = 8.5 + i * 7.5
        c.rect(6.5, y - 2.8, 12.1, y + 2.8, fill=(*ACCENT, 255) if on else (255, 255, 255, 255),
               outline=INK if not on else (*ACCENT, 255), width=0.9, r=1)
        if on:
            c.line([(7.7, y), (9, y + 1.6), (11.2, y - 1.6)], (255, 255, 255, 255), 1.3)
        c.line([(15, y), (26, y)], (*col, 255), 2.0)
    c.save("pane_setup")


def pane_vars():
    """Variables: the list of variables, each with its series colour."""
    c = Canvas()
    c.rect(3, 4, 29, 28, fill=CARD, outline=INK, width=1.2, r=2)
    c.rect(3.6, 4.6, 28.4, 9, fill=(*ACCENT, 255))
    for i, k in enumerate((0, 3, 2)):
        y = 9 + i * 6.3
        c.rect(6, y + 1.5, 10.2, y + 5.1, fill=(*COMM[k], 255))
        c.line([(13, y + 3.3), (19, y + 3.3)], MUTED, 1.4)
        c.line([(21.5, y + 3.3), (26, y + 3.3)], MUTED, 1.4)
        if i < 2:
            c.line([(3.6, y + 6.3), (28.4, y + 6.3)], GRID, 0.7)
    c.save("pane_vars")


def pane_3d():
    """3D view: atoms and a gradient vector."""
    c = Canvas()
    c.line([(9, 21), (21.5, 25.5)], (*INK, 255), 2.2)
    sphere(c, 21.5, 25.5, 4.0, COMM[2])
    sphere(c, 9, 21, 5.4, COMM[3])
    arrow(c, (12.5, 17), (26.5, 4), (*ACCENT, 255), 3.0, head=7.0)
    c.save("pane_3d")


def pane_ai():
    """AI assistant: a speech bubble with a text."""
    c = Canvas()
    c.polygon([(8, 20), (8, 28.5), (16, 21)], fill=(*ACCENT, 255))
    c.rect(3, 5, 29, 22.5, fill=(*ACCENT, 255), r=4)
    for y, x in ((10.5, 24), (16.5, 18)):
        c.line([(8, y), (x, y)], (255, 255, 255, 255), 2.4)
    c.save("pane_ai")


# ----------------------------------------------------------------- 3D panel sections
def v3d_atoms():
    """Atoms: a cluster of spheres."""
    c = Canvas()
    sphere(c, 16, 10, 6.4, COMM[1])
    sphere(c, 9.5, 21, 6.4, COMM[0])
    sphere(c, 22.5, 21, 6.4, COMM[0])
    c.save("v3d_atoms")


def v3d_grads():
    """Gradients: an atom with two gradient vectors."""
    c = Canvas()
    arrow(c, (10, 22), (10, 3), (*ACCENT, 255), 3.0, head=6.8)
    arrow(c, (10, 22), (29.5, 13), (*ACCENT, 255), 3.0, head=6.8)
    sphere(c, 10, 22, 6.2, MUTED)
    c.save("v3d_grads")


def v3d_forces():
    """Forces: an atom held by a spring, and the force on it."""
    c = Canvas()
    c.line([(28.8, 15.5), (28.8, 26.5)], (*INK, 255), 2.2)    # the anchor
    c.line([(13, 21), (15.5, 21), (17.2, 17), (20.2, 25), (23.2, 17), (26, 25), (27.5, 21), (28.8, 21)],
           (*INK, 255), 1.9)
    sphere(c, 9, 21, 5.4, MUTED)
    arrow(c, (11.5, 16), (21.5, 3.5), (*CURSOR, 255), 3.0, head=6.8)
    c.save("v3d_forces")


def v3d_rot():
    """Rotation: an axis, two clock hands and a turning arrow around it."""
    c = Canvas()
    cx, cy, rx, ry = 16, 19, 12, 4.8
    back = [(cx + rx * math.cos(t), cy + ry * math.sin(t))
            for t in [math.pi * (1 + i / 30) for i in range(31)]]
    c.line(back, (*ACCENT, 255), 1.5)
    c.line([(cx, 29.5), (cx, 9)], (*INK, 255), 2.4)             # the axis
    c.polygon([(cx - 3.4, 10), (cx + 3.4, 10), (cx, 2)], fill=(*INK, 255))
    c.line([(cx, cy), (cx + 9, cy + 2.4)], (*CURSOR, 255), 1.6)  # the clock hands
    c.line([(cx, cy), (cx - 6.5, cy + 3.3)], (*MUTED, 255), 1.6)
    c.ellipse(cx, cy, 1.3, fill=(*INK, 255))
    front = [(cx + rx * math.cos(t), cy + ry * math.sin(t))
             for t in [math.pi * (0.05 + 0.8 * i / 24) for i in range(25)]]
    c.line(front, (*ACCENT, 255), 2.2)
    t = math.pi * 0.05                                           # arrow head at the front right
    x, y = cx + rx * math.cos(t), cy + ry * math.sin(t)
    c.polygon([(x - 3.2, y + 0.5), (x + 3.0, y + 0.8), (x + 0.4, y - 5.0)], fill=(*ACCENT, 255))
    c.save("v3d_rot")


def v3d_volmap():
    """Volumetric map: an isosurface blob."""
    c = Canvas()
    outer = blob(16, 16, 12.2, [(2, 0.10, 0.4), (3, 0.08, 1.2), (5, 0.03, 0.0)])
    inner = blob(14.5, 15, 5.8, [(2, 0.12, 1.0), (3, 0.08, 0.3)])
    c.polygon(outer, fill=(*tint(COMM[5], 0.35), 255), outline=(*shade(COMM[5], 0.45), 255), width=1.6)
    c.polygon(inner, fill=(*tint(COMM[5], 0.8), 255))
    c.save("v3d_volmap")


def panel_left():
    c = Canvas()
    c.rect(3, 5, 29, 27, fill=CARD, outline=INK, width=1.4, r=3)
    c.rect(3.7, 5.7, 12, 26.3, fill=(*ACCENT, 255), r=2.4)
    c.rect(9, 5.7, 12, 26.3, fill=(*ACCENT, 255))
    for y in (10, 14, 18):
        c.line([(5.8, y), (10, y)], (255, 255, 255, 255), 1.3)
    c.line([(12, 5.5), (12, 26.5)], INK, 1.2)
    c.save("panel_left")


def panel_right():
    c = Canvas()
    c.rect(3, 5, 29, 27, fill=CARD, outline=INK, width=1.4, r=3)
    c.rect(19, 5.7, 28.3, 26.3, fill=(236, 240, 246, 255), r=2.4)
    c.rect(19, 5.7, 22, 26.3, fill=(236, 240, 246, 255))
    c.line([(19, 5.5), (19, 26.5)], INK, 1.2)
    for y, x in ((10.5, 25), (16, 22.5), (21.5, 26)):
        c.line([(21, y), (27, y)], MUTED, 1.2)
        c.ellipse(x, y, 1.9, fill=(*ACCENT, 255))
    c.line([(6, 22), (9, 17), (12, 19), (16, 11)], COMM[1], 1.6)
    c.save("panel_right")


# ----------------------------------------------------------------- flat theme parts
UI_SIZES = (16, 20, 24)
FLAT_ACCENT = (47, 111, 219)
FLAT_BORDER = (179, 186, 197)


def indicator(name, kind, on, state):
    """Check box / radio button of the plugin's flat theme (16-unit grid)."""
    n = 16 * SS
    img = Image.new("RGBA", (n, n), (0, 0, 0, 0))
    d = ImageDraw.Draw(img)
    u = lambda v: v * SS
    box = [u(1.5), u(1.5), u(14.5), u(14.5)]
    if state == "disabled":
        fill = (160, 184, 228, 255) if on else (240, 241, 243, 255)
        edge = (160, 184, 228, 255) if on else (211, 215, 221, 255)
    elif state == "hover":
        fill = FLAT_ACCENT + (255,) if on else (255, 255, 255, 255)
        edge = FLAT_ACCENT + (255,) if on else (127, 163, 227, 255)
    else:
        fill = FLAT_ACCENT + (255,) if on else (255, 255, 255, 255)
        edge = FLAT_ACCENT + (255,) if on else FLAT_BORDER + (255,)
    if kind == "check":
        d.rounded_rectangle(box, radius=u(3), fill=fill, outline=edge, width=int(u(1.1)))
        if on:
            d.line([(u(4.3), u(8.3)), (u(6.9), u(10.9)), (u(11.8), u(5.4))],
                   fill=(255, 255, 255, 255), width=int(u(2.0)), joint="curve")
    else:
        d.ellipse(box, fill=fill, outline=edge, width=int(u(1.1)))
        if on:
            d.ellipse([u(5.3), u(5.3), u(10.7), u(10.7)], fill=(255, 255, 255, 255))
    for s in UI_SIZES:
        img.resize((s, s), Image.LANCZOS).save(HERE / f"{name}_{s}.png")


def flat_parts():
    for kind in ("check", "radio"):
        for on in (False, True):
            for state in ("normal", "hover", "disabled"):
                nm = f"ui_{kind}_{'on' if on else 'off'}" + ("" if state == "normal" else f"_{state}")
                indicator(nm, kind, on, state)


def dimmed():
    """A dimmed copy of every icon, for disabled toolbar buttons."""
    for f in sorted(HERE.glob("*_[0-9]*.png")):
        if f.stem.startswith("ui_") or f.stem.endswith("_dim"):
            continue
        im = Image.open(f).convert("RGBA")
        r, g, b, a = im.split()
        grey = Image.merge("RGB", (r, g, b)).convert("L").point(lambda v: 150 + v * 0.35)
        out = Image.merge("RGBA", (grey, grey, grey, a.point(lambda v: v * 0.55)))
        out.save(f.with_name(f.stem + "_dim.png"))


if __name__ == "__main__":
    for f in (tab_timeline, tab_dist, tab_pair, tab_energy, tab_forces, tab_corr,
              act_open, act_save, act_movie, act_export, act_figure, act_analyze, act_cancel, act_focus,
              act_render, act_settings, act_help,
              act_config_open, act_config_save, act_edit, act_new_cv, act_new_bias, act_delete,
              act_duplicate, act_traj, act_app,
              pane_vars, pane_setup, pane_3d, pane_ai,
              v3d_atoms, v3d_grads, v3d_forces, v3d_rot, v3d_volmap,
              panel_left, panel_right, flat_parts):
        f()
    dimmed()
    print("icons written to", HERE)
