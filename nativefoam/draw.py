"""Tiny raster drawing (palette images): colormaps, a 3x5 bitmap font, lines, rectangles.
Standard library only; used by the GIF animator."""
import math

N_CMAP = 224                       # palette entries 0..223 hold the colormap
WHITE, BLACK, LGRAY, GRAY, RED, BLUE, DGRAY, PAPER = range(224, 232)

_ANCHORS = {
    "viridis": [(68, 1, 84), (72, 40, 120), (62, 74, 137), (49, 104, 142), (38, 130, 142),
                (31, 158, 137), (53, 183, 121), (109, 205, 89), (180, 222, 44), (253, 231, 37)],
    "inferno": [(0, 0, 4), (31, 12, 72), (85, 15, 109), (136, 34, 106), (186, 54, 85),
                (227, 89, 51), (249, 140, 10), (249, 201, 50), (252, 255, 164)],
    "jet": [(0, 0, 143), (0, 0, 255), (0, 255, 255), (255, 255, 0), (255, 0, 0), (128, 0, 0)],
    "coolwarm": [(59, 76, 192), (141, 176, 254), (221, 221, 221), (245, 156, 125), (180, 4, 38)],
    "gray": [(0, 0, 0), (255, 255, 255)],
    "hot": [(10, 0, 0), (180, 0, 0), (255, 120, 0), (255, 230, 60), (255, 255, 255)],
}
CMAPS = tuple(sorted(_ANCHORS))


def colormap(name):
    if name not in _ANCHORS:
        raise ValueError("unknown colormap '%s' (choose from %s)" % (name, ", ".join(CMAPS)))
    a = _ANCHORS[name]
    out = []
    for i in range(N_CMAP):
        x = i / (N_CMAP - 1.0) * (len(a) - 1)
        k = min(int(x), len(a) - 2)
        f = x - k
        out.append(tuple(int(round(a[k][c] + f * (a[k + 1][c] - a[k][c]))) for c in range(3)))
    return out


def palette(cmap):
    fixed = [(255, 255, 255), (0, 0, 0), (222, 222, 222), (150, 150, 150), (200, 30, 30),
             (30, 70, 200), (96, 96, 96), (246, 246, 242)]
    return colormap(cmap) + fixed


# 3x5 font: each glyph is five 3-bit rows
_G = {
    "0": "111101101101111", "1": "010110010010111", "2": "111001111100111", "3": "111001111001111",
    "4": "101101111001001", "5": "111100111001111", "6": "111100111101111", "7": "111001001001001",
    "8": "111101111101111", "9": "111101111001111", ".": "000000000000010", "-": "000000111000000",
    "+": "000010111010000", " ": "000000000000000", "/": "001001010100100", "=": "000111000111000",
    ":": "000010000010000", "(": "010100100100010", ")": "010001001001010", "%": "101001010100101",
    ",": "000000000010100", "_": "000000000000111", "^": "010101000000000", "*": "000101010101000",
    "[": "110100100100110", "]": "011001001001011",
    "A": "010101111101101", "B": "110101110101110", "C": "011100100100011", "D": "110101101101110",
    "E": "111100110100111", "F": "111100110100100", "G": "011100101101011", "H": "101101111101101",
    "I": "111010010010111", "J": "001001001101010", "K": "101101110101101", "L": "100100100100111",
    "M": "101111111101101", "N": "110101101101101", "O": "010101101101010", "P": "110101110100100",
    "Q": "010101101111011", "R": "110101110101101", "S": "011100010001110", "T": "111010010010010",
    "U": "101101101101111", "V": "101101101101010", "W": "101101111111101", "X": "101101010101101",
    "Y": "101101010010010", "Z": "111001010100111",
}


class Canvas(object):
    def __init__(self, w, h, fill=WHITE):
        self.w, self.h = w, h
        self.px = bytearray([fill]) * (w * h)

    def copy(self):
        c = Canvas(self.w, self.h)
        c.px = bytearray(self.px)
        return c

    def set(self, x, y, c):
        if 0 <= x < self.w and 0 <= y < self.h:
            self.px[y * self.w + x] = c

    def rect(self, x0, y0, x1, y1, c):
        """Filled rectangle, corners inclusive."""
        x0, x1 = max(0, min(x0, x1)), min(self.w - 1, max(x0, x1))
        y0, y1 = max(0, min(y0, y1)), min(self.h - 1, max(y0, y1))
        row = bytes([c]) * (x1 - x0 + 1)
        for y in range(y0, y1 + 1):
            self.px[y * self.w + x0:y * self.w + x1 + 1] = row

    def frame(self, x0, y0, x1, y1, c):
        self.rect(x0, y0, x1, y0, c)
        self.rect(x0, y1, x1, y1, c)
        self.rect(x0, y0, x0, y1, c)
        self.rect(x1, y0, x1, y1, c)

    def line(self, x0, y0, x1, y1, c, thick=1):
        x0, y0, x1, y1 = int(round(x0)), int(round(y0)), int(round(x1)), int(round(y1))
        dx, dy = abs(x1 - x0), -abs(y1 - y0)
        sx = 1 if x0 < x1 else -1
        sy = 1 if y0 < y1 else -1
        err = dx + dy
        r = thick // 2
        while True:
            for ox in range(-r, r + (thick % 2 or 1)):
                for oy in range(-r, r + (thick % 2 or 1)):
                    self.set(x0 + ox, y0 + oy, c)
            if x0 == x1 and y0 == y1:
                break
            e2 = 2 * err
            if e2 >= dy:
                err += dy
                x0 += sx
            if e2 <= dx:
                err += dx
                y0 += sy

    def text_size(self, s, scale=2):
        return len(s) * 4 * scale - scale, 5 * scale

    def text(self, x, y, s, c=BLACK, scale=2, anchor="l"):
        w, _ = self.text_size(s, scale)
        if anchor == "r":
            x -= w
        elif anchor == "c":
            x -= w // 2
        for ch in s.upper():
            g = _G.get(ch, _G[" "])
            for r in range(5):
                for k in range(3):
                    if g[r * 3 + k] == "1":
                        self.rect(x + k * scale, y + r * scale,
                                  x + (k + 1) * scale - 1, y + (r + 1) * scale - 1, c)
            x += 4 * scale


def nice_ticks(lo, hi, n=5):
    """Round tick values covering [lo, hi]."""
    if hi <= lo:
        return [lo]
    raw = (hi - lo) / float(n)
    mag = 10 ** math.floor(math.log10(raw))
    for m in (1, 2, 2.5, 5, 10):
        if raw <= m * mag:
            step = m * mag
            break
    first = math.ceil(lo / step - 1e-9) * step
    out, v = [], first
    while v <= hi + 1e-9 * step:
        out.append(v)
        v += step
    return out


def fmt(v):
    if v == 0:
        return "0"
    a = abs(v)
    if 1e-3 <= a < 1e5:
        s = "%.4g" % v
    else:
        s = "%.3g" % v
    return s


def log_ticks(lo, hi):
    """Tick values 1, 2, 5 x 10^k inside [lo, hi] (linear values, lo > 0)."""
    out = []
    k0, k1 = int(math.floor(math.log10(lo))), int(math.ceil(math.log10(hi)))
    for k in range(k0, k1 + 1):
        for m in (1, 2, 5):
            v = m * 10.0 ** k
            if lo * (1 - 1e-9) <= v <= hi * (1 + 1e-9):
                out.append(v)
    if len(out) < 2:
        out = [lo, hi]
    return out
