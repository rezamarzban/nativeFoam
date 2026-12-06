"""Animated GIF of a field versus time (pure Python, no plotting library needed).

    nativefoam gif CASE FIELD [-o out.gif] [options]

1-D tubes (cells in one row) give a line plot of FIELD along the tube; 2-D cases (and 3-D with --slice)
give a colour map of the cells.  FIELD is any scalar written by the solver (p T rho maxp Qdot magGradrho
H2 OH ...) or a derived one: Umag, Ux, Uy, Uz, Mach.  The colour/vertical scale is fixed over all frames
(--per-frame to change that), so the animation is comparable from frame to frame.
"""
import argparse
import math
import os
import sys

from . import NativeFoamError
from .foamio import Case, DERIVED
from . import draw, gifenc
from .draw import Canvas, WHITE, BLACK, LGRAY, GRAY, RED, BLUE, N_CMAP

UNITS = {"p": "Pa", "maxp": "Pa", "T": "K", "rho": "kg/m3", "Umag": "m/s", "Ux": "m/s", "Uy": "m/s",
         "Uz": "m/s", "Qdot": "W/m3", "magGradrho": "kg/m4", "Mach": "-"}


def _pick_frames(case, field, args):
    sel = case.time_names(args.tmin, args.tmax, args.every, include_zero=not args.no_zero)
    sel = [(t, d) for t, d in sel if case.has(field, d)]
    if not sel:
        names = sorted(set(f for _, d in case.times for f in case.field_names(d)) | set(DERIVED))
        raise NativeFoamError("no time has the field '%s'. Available: %s" % (field, " ".join(names)))
    if args.max_frames and len(sel) > args.max_frames:
        k = (len(sel) - 1) / float(args.max_frames - 1)
        sel = [sel[int(round(i * k))] for i in range(args.max_frames)]
    return sel


def _spread(case):
    c = case.centres
    return [max(p[i] for p in c) - min(p[i] for p in c) for i in range(3)]


def _live_axes(case):
    sp = _spread(case)
    m = max(sp)
    return [i for i in range(3) if sp[i] > 1e-6 * m]


def _tf(v, log, lo):
    return math.log10(max(v, lo)) if log else v


def _label(field):
    u = UNITS.get(field)
    return "%s [%s]" % (field, u) if u else field


def _time_text(t):
    return "t = %s s" % ("%.5g" % t)


# ------------------------------------------------------------------ line plot
def _line_frames(case, field, frames, args, axis, rng, log):
    W = args.size
    H = int(W * 0.5)
    L, R, T, B = 78, 18, 40, 46
    pw, ph = W - L - R, H - T - B
    xs = [c[axis] for c in case.centres]
    order = sorted(range(len(xs)), key=lambda i: xs[i])
    x0, x1 = case.bbox()[axis]
    if x1 <= x0:
        raise NativeFoamError("the cells have no extent along %s" % "xyz"[axis])
    lo, hi = rng
    tlo, thi = _tf(lo, log, lo), _tf(hi, log, lo)
    pad = 0.05 * (thi - tlo)
    ylo, yhi = tlo - pad, thi + pad
    pal = draw.palette(args.cmap)

    def px(x):
        return L + (x - x0) / (x1 - x0) * pw

    def py(v):
        return T + (yhi - v) / (yhi - ylo) * ph
    base = Canvas(W, H)
    base.rect(L, T, L + pw, T + ph, WHITE)
    for xv in draw.nice_ticks(x0, x1, 6):
        xp = int(round(px(xv)))
        base.rect(xp, T, xp, T + ph, LGRAY)
        base.text(xp, T + ph + 8, draw.fmt(xv), BLACK, 2, "c")
    if log:
        ticks = [(math.log10(v), v) for v in draw.log_ticks(lo, hi)]
    else:
        ticks = [(v, v) for v in draw.nice_ticks(ylo, yhi, 6)]
    for yv, label in ticks:
        yp = int(round(py(yv)))
        base.rect(L, yp, L + pw, yp, LGRAY)
        base.text(L - 6, yp - 5, draw.fmt(label), BLACK, 2, "r")
    base.frame(L, T, L + pw, T + ph, BLACK)
    base.text(L + pw // 2, H - 16, "%s [M]" % "xyz"[axis], BLACK, 2, "c")
    base.text(L, 10, _label(field), BLACK, 2)
    first = None
    out = []
    for k, (t, d) in enumerate(frames):
        v = case.get(field, d)
        pts = [(px(xs[i]), py(_tf(v[i], log, lo))) for i in order]
        if first is None and args.trace_first:
            first = pts
        cv = base.copy()
        if first is not None:
            for a, b in zip(first, first[1:]):
                cv.line(a[0], a[1], b[0], b[1], GRAY, 1)
        for a, b in zip(pts, pts[1:]):
            cv.line(a[0], a[1], b[0], b[1], BLUE, 2)
        cv.text(L + pw, 10, _time_text(t), BLACK, 2, "r")
        out.append(bytes(cv.px))
    return out, W, H, pal


# ------------------------------------------------------------------- colour map
def _hull(pts):
    pts = sorted(set(pts))
    if len(pts) <= 2:
        return pts

    def cross(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
    lower = []
    for p in pts:
        while len(lower) >= 2 and cross(lower[-2], lower[-1], p) <= 0:
            lower.pop()
        lower.append(p)
    upper = []
    for p in reversed(pts):
        while len(upper) >= 2 and cross(upper[-2], upper[-1], p) <= 0:
            upper.pop()
        upper.append(p)
    return lower[:-1] + upper[:-1]


def _cell_points(mesh):
    cp = [set() for _ in range(mesh.n_cells)]
    nint = len(mesh.neighbour)
    for f, ids in enumerate(mesh.faces):
        cp[mesh.owner[f]].update(ids)
        if f < nint:
            cp[mesh.neighbour[f]].update(ids)
    return cp


def _map_frames(case, field, frames, args, axes, slice_spec, rng, log):
    W = args.size
    mesh = case.mesh
    pts3 = mesh.points
    a1, a2 = axes
    cells = list(range(case.n_cells))
    cp = _cell_points(mesh)
    if slice_spec is not None:
        sax, sval = slice_spec
        keep = []
        for c in cells:
            zs = [pts3[i][sax] for i in cp[c]]
            if min(zs) - 1e-12 <= sval <= max(zs) + 1e-12:
                keep.append(c)
        if not keep:
            raise NativeFoamError("the slice %s = %g cuts no cell" % ("xyz"[sax], sval))
        cells = keep
    allp = [pts3[i] for c in cells for i in cp[c]]
    u0, u1 = min(p[a1] for p in allp), max(p[a1] for p in allp)
    v0, v1 = min(p[a2] for p in allp), max(p[a2] for p in allp)
    du, dv = u1 - u0, v1 - v0
    if du <= 0 or dv <= 0:
        raise NativeFoamError("the plotted plane has no extent")
    L, R, T, B = 70, 120, 44, 46
    pw = W - L - R
    stretch = args.stretch
    ph = pw * dv / du * stretch
    if args.stretch == 1.0 and ph < 120:
        stretch = 120.0 / ph
        ph = 120.0
    if ph > 620:
        pw = int(pw * 620 / ph)
        ph = 620.0
    pw, ph = int(pw), int(ph)
    H = T + ph + B
    pal = draw.palette(args.cmap)
    lo, hi = rng
    if hi <= lo:
        hi = lo + 1.0
    tlo, thi = _tf(lo, log, lo), _tf(hi, log, lo)

    def X(u):
        return L + (u - u0) / du * pw

    def Y(v):
        return T + (v1 - v) / dv * ph
    base = Canvas(W, H)
    base.rect(L, T, L + pw - 1, T + ph - 1, LGRAY)
    pix = {}
    for c in cells:
        poly = _hull([(X(pts3[i][a1]), Y(pts3[i][a2])) for i in cp[c]])
        if len(poly) < 3:
            continue
        xmin, xmax = min(p[0] for p in poly), max(p[0] for p in poly)
        ymin, ymax = min(p[1] for p in poly), max(p[1] for p in poly)
        hit = False
        n = len(poly)
        for yy in range(max(T, int(ymin)), min(T + ph - 1, int(ymax) + 1) + 1):
            for xx in range(max(L, int(xmin)), min(L + pw - 1, int(xmax) + 1) + 1):
                cx, cy = xx + 0.5, yy + 0.5
                s = 0
                ok = True
                for k in range(n):
                    ax, ay = poly[k]
                    bx, by = poly[(k + 1) % n]
                    cr = (bx - ax) * (cy - ay) - (by - ay) * (cx - ax)
                    if cr > 1e-9:
                        if s < 0:
                            ok = False
                            break
                        s = 1
                    elif cr < -1e-9:
                        if s > 0:
                            ok = False
                            break
                        s = -1
                if ok:
                    pix[yy * W + xx] = c
                    hit = True
        if not hit:
            ccx = sum(p[0] for p in poly) / n
            ccy = sum(p[1] for p in poly) / n
            xx, yy = int(ccx), int(ccy)
            if L <= xx < L + pw and T <= yy < T + ph:
                pix[yy * W + xx] = c
    covered = sorted(pix.items())
    # axes, ticks, colour bar
    for uv in draw.nice_ticks(u0, u1, 6):
        xp = int(round(X(uv)))
        base.rect(xp, T + ph, xp, T + ph + 3, BLACK)
        base.text(xp, T + ph + 8, draw.fmt(uv), BLACK, 2, "c")
    for vv in draw.nice_ticks(v0, v1, 5):
        yp = int(round(Y(vv)))
        base.rect(L - 4, yp, L - 1, yp, BLACK)
        base.text(L - 7, yp - 5, draw.fmt(vv), BLACK, 2, "r")
    base.text(L + pw // 2, H - 16, "%s [M]" % "xyz"[a1], BLACK, 2, "c")
    note = "%s [M]" % "xyz"[a2] + (" (x%.2g)" % stretch if stretch > 1.0001 else "")
    base.text(L, 24, note, BLACK, 2)
    cb0, cb1 = L + pw + 16, L + pw + 32
    for yy in range(T, T + ph):
        f = 1.0 - (yy - T) / float(max(1, ph - 1))
        base.rect(cb0, yy, cb1, yy, int(round(f * (N_CMAP - 1))))
    base.frame(cb0 - 1, T - 1, cb1 + 1, T + ph, BLACK)
    if log:
        ticks = [(math.log10(v), v) for v in draw.log_ticks(lo, hi)]
    else:
        ticks = [(v, v) for v in draw.nice_ticks(tlo, thi, 6)]
    for tv, label in ticks:
        f = (tv - tlo) / (thi - tlo)
        yp = int(round(T + (1.0 - f) * (ph - 1)))
        base.rect(cb1 + 2, yp, cb1 + 5, yp, BLACK)
        base.text(cb1 + 8, yp - 5, draw.fmt(label), BLACK, 2)
    base.frame(L - 1, T - 1, L + pw, T + ph, BLACK)
    base.text(L, 10, _label(field), BLACK, 2)
    out = []
    inv = (N_CMAP - 1) / (thi - tlo)
    for t, d in frames:
        v = case.get(field, d)
        cidx = {}
        for c in cells:
            cidx[c] = min(N_CMAP - 1, max(0, int((_tf(v[c], log, lo) - tlo) * inv)))
        cv = base.copy()
        buf = cv.px
        for off, c in covered:
            buf[off] = cidx[c]
        cv.rect(L + pw - 190, 8, L + pw + 8, 24, WHITE)
        cv.text(L + pw + 8, 10, _time_text(t), BLACK, 2, "r")
        out.append(bytes(buf))
    return out, W, H, pal


# ------------------------------------------------------------------------ main
def _range(case, field, frames, args, log):
    if args.range:
        try:
            lo, hi = [float(x) for x in args.range.split(",")]
        except ValueError:
            raise NativeFoamError("--range needs 'min,max'")
        return lo, hi
    los, his = [], []
    pos_min = None
    for k, (t, d) in enumerate(frames):
        v = case.get(field, d)
        los.append(min(v))
        his.append(max(v))
        if log:
            pv = [x for x in v if x > 0]
            if pv:
                m = min(pv)
                pos_min = m if pos_min is None else min(pos_min, m)
    lo, hi = min(los), max(his)
    if log:
        if pos_min is None:
            raise NativeFoamError("--log needs positive values")
        lo = pos_min
    if hi == lo:
        hi = lo + (abs(lo) * 1e-3 if lo else 1.0)
    return lo, hi


def parse_slice(text):
    try:
        k, v = text.split("=")
        return "xyz".index(k.strip()), float(v)
    except (ValueError, IndexError):
        raise NativeFoamError("--slice looks like z=0.025 (axis=value)")


def render(case, field, args):
    frames = _pick_frames(case, field, args)
    live = _live_axes(case)
    log = args.log
    mode = args.mode
    if mode == "auto":
        mode = "line" if len(live) == 1 else "map"
    rng = _range(case, field, frames, args, log)
    if args.per_frame:
        pass          # handled by rendering each frame with its own range
    if mode == "line":
        axis = live[0] if len(live) == 1 else "xyz".index(args.axis)
        imgs, W, H, pal = _line_frames(case, field, frames, args, axis, rng, log)
    else:
        slice_spec = parse_slice(args.slice) if args.slice else None
        if len(live) == 3 and slice_spec is None:
            mid = 0.5 * sum(case.bbox()[2])
            slice_spec = (2, mid)
            print("3-D case: showing the slice z = %.6g (use --slice to choose)" % mid)
        if slice_spec is not None:
            axes = [i for i in range(3) if i != slice_spec[0]]
        else:
            axes = live[:2] if len(live) >= 2 else [0, 1]
        imgs, W, H, pal = _map_frames(case, field, frames, args, axes, slice_spec, rng, log)
    return imgs, W, H, pal, frames, rng, mode


def build_parser():
    ap = argparse.ArgumentParser(prog="nativefoam gif", description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case", help="case directory with the time directories")
    ap.add_argument("field", help="p, T, rho, maxp, Qdot, magGradrho, a species, Umag, Mach, ...")
    ap.add_argument("-o", "--output", help="output file (default <field>.gif)")
    ap.add_argument("--tmin", type=float)
    ap.add_argument("--tmax", type=float)
    ap.add_argument("--every", type=int, default=1, help="use every n-th time")
    ap.add_argument("--max-frames", type=int, default=120, help="at most this many frames (default 120)")
    ap.add_argument("--no-zero", action="store_true", help="skip the initial time directory")
    ap.add_argument("--size", type=int, default=720, help="image width in pixels (default 720)")
    ap.add_argument("--cmap", default="viridis", choices=draw.CMAPS)
    ap.add_argument("--range", help="fixed scale 'min,max' (default: min/max over all frames)")
    ap.add_argument("--log", action="store_true", help="logarithmic scale (positive values)")
    ap.add_argument("--mode", default="auto", choices=["auto", "line", "map"])
    ap.add_argument("--axis", default="x", choices=["x", "y", "z"], help="line plot: axis (3-D/2-D cases)")
    ap.add_argument("--slice", help="3-D: plot the plane axis=value, e.g. z=0.01")
    ap.add_argument("--stretch", type=float, default=1.0,
                    help="map: stretch the vertical axis (default: only if the plot would be too flat)")
    ap.add_argument("--trace-first", action="store_true", help="line plot: keep the first frame as a grey trace")
    ap.add_argument("--per-frame", action="store_true", help=argparse.SUPPRESS)
    ap.add_argument("--fps", type=float, default=8.0, help="frames per second (default 8)")
    ap.add_argument("--hold", type=float, default=1.0, help="extra seconds on the last frame (default 1)")
    return ap


def main(argv=None):
    args = build_parser().parse_args(argv)
    try:
        if args.size < 300 or args.size > 4000:
            raise NativeFoamError("--size must be between 300 and 4000")
        case = Case(args.case)
        imgs, W, H, pal, frames, rng, mode = render(case, args.field, args)
        out = args.output or "%s.gif" % args.field
        delay = max(1, int(round(100.0 / args.fps)))
        delays = [delay] * len(imgs)
        delays[-1] += int(round(args.hold * 100))
        gifenc.write_gif(out, imgs, W, H, pal, delays)
        print("wrote %s: %d frames, %dx%d px, %s plot of %s, scale %.6g .. %.6g, t = %s .. %s"
              % (out, len(imgs), W, H, mode, args.field, rng[0], rng[1], frames[0][1], frames[-1][1]))
        return 0
    except NativeFoamError as e:
        sys.stderr.write("nativefoam gif: error: %s\n" % e)
        return 2
