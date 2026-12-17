"""Shared layout for the vector figures. All coordinates are PDF points."""
from math import hypot
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas

DIR = Path(__file__).resolve().parent / "paper" / "figures"
W = 464
INK, MUTED, GRID = "#172F44", "#425C6D", "#D3DFE5"
BLUE, GOLD, SEA, PINK = "#2255A0", "#B04717", "#006860", "#9C2255"
FAINT, CREAM, ICE, MIST = "#CBE9E0", "#FCE4D0", "#E1EBFA", "#F2F6F7"
WHITE = "#FFFFFF"
BOLD = "Helvetica-Bold"
REG = "Helvetica"


def canvas(name, title, height):
    DIR.mkdir(parents=True, exist_ok=True)
    c = Canvas(str(DIR / (name+".pdf")), pagesize=(W, height), invariant=1, pageCompression=1)
    c.setTitle(title)
    c.setAuthor("")
    c.setLineCap(1)
    c.setLineJoin(1)
    return c


def label(c, x, y, text, color=INK, size=8.5, face=REG, align="left"):
    c.setFillColor(HexColor(color))
    c.setFont(face, size)
    {"left": c.drawString, "center": c.drawCentredString, "right": c.drawRightString}[align](x, y, text)


def line(c, pts, color, width=1, dash=(), fill=None):
    path = c.beginPath()
    path.moveTo(*pts[0])
    for item in pts[1:]:
        path.lineTo(*item)
    if fill:
        path.close()
        c.setFillColor(HexColor(fill))
    c.setStrokeColor(HexColor(color))
    c.setLineWidth(width)
    c.setDash(dash)
    c.drawPath(path, stroke=bool(width), fill=bool(fill))
    c.setDash()


def dot(c, pos, color, radius=2, open_mark=False):
    c.setFillColor(HexColor(WHITE if open_mark else color))
    c.setStrokeColor(HexColor(color))
    c.setLineWidth(1)
    c.circle(*pos, radius, fill=True, stroke=True)


def key(c, x, y, name, color, dash=()):
    line(c, [(x, y+2.5), (x+15, y+2.5)], color, 1.8, dash)
    label(c, x+20, y, name, color, 8.2, BOLD)


def mapping(x, y, w, h, limits):
    left, right, low, high = limits
    return lambda a, b: (x+w*(a-left)/(right-left), y+h*(b-low)/(high-low))


def axes(c, xy, limits, xticks, yticks, title="", xlabel="S", ylabel="K",
         fx="g", fy="g", size=7.8):
    left, right, low, high = limits
    l, b = xy(left, low)
    r, t = xy(right, high)
    for y in yticks:
        _, Y = xy(left, y)
        line(c, [(l, Y), (r, Y)], GRID, .4)
        label(c, l-4, Y-2.5, format(y, fy), MUTED, size, align="right")
    line(c, [(l, t), (l, b), (r, b)], MUTED, .65)
    for x in xticks:
        X, _ = xy(x, low)
        line(c, [(X, b), (X, b-2.7)], MUTED, .6)
        label(c, X, b-11.5, format(x, fx), MUTED, size, align="center")
    if title:
        label(c, l, t+8, title, INK, 9.3, BOLD)
    if xlabel:
        label(c, (l+r)/2, b-23, xlabel, INK, 8.6, align="center")
    if ylabel:
        label(c, l-4, t+2, ylabel, INK, 8.4, BOLD, "right")


def clip(c, xy, limits):
    c.saveState()
    x, y = xy(limits[0], limits[2])
    r, t = xy(limits[1], limits[3])
    p = c.beginPath()
    p.rect(x, y, r-x, t-y)
    c.clipPath(p, stroke=False)


def arrow(c, src, dst, color, trim=9, width=1.3):
    d = hypot(dst[0]-src[0], dst[1]-src[1])
    dx, dy = (dst[0]-src[0])/d, (dst[1]-src[1])/d
    x, y = dst[0]-dx*trim, dst[1]-dy*trim
    line(c, [(src[0]+trim*dx, src[1]+trim*dy), (x, y)], color, width)
    line(c, [(x, y), (x-5*dx-2.6*dy, y-5*dy+2.6*dx),
             (x-5*dx+2.6*dy, y-5*dy-2.6*dx)], color, 0, fill=color)


def vertex(c, p, text, color, radius=8):
    dot(c, p, color, radius)
    label(c, p[0], p[1]-3, str(text), WHITE, 8.6, BOLD, "center")


def twins(c, bottom=0):
    """Diagrams of the two graphs in example.py."""
    for j, base in enumerate((10, 248)):
        title = "a   One cycle and a leaf" if not j else "b   Two independent cycles"
        label(c, base+100, bottom+118, title, INK, 10, BOLD, "center")
        y = bottom+32 if not j else bottom+56
        nodes = {0: (base+24, y), 2: (base+176, y),
                 1: (base+100, bottom+(66 if not j else 96)),
                 3: (base+100, bottom+(99 if not j else 16))}
        for u, v in [(0, 1), (1, 2)]:
            line(c, [nodes[u], nodes[v]], MUTED, 1.55)
        for u, v in ([(1, 3)] if not j else [(0, 3), (3, 2)]):
            line(c, [nodes[u], nodes[v]], GOLD, 1.55)
        arrow(c, nodes[2], nodes[0], PINK, 9, 1.7)
        for k, p in nodes.items():
            vertex(c, p, k, GOLD if k == 3 else (SEA if k == 1 else INK))
        label(c, base+100, y-12, "net count", PINK, 8, BOLD, "center")
    line(c, [(229, bottom+8), (229, bottom+110)], GRID, .65)
