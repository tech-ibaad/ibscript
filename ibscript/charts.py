"""A tiny plotting engine.

IBScript draws SVG with no third-party dependency at all, so `plot ... into
"x.svg"` always works.  If matplotlib happens to be installed, `.png`/`.pdf`
targets are rendered through it by replaying the same series list.
"""
from __future__ import annotations

import math
import os

from .errors import RuntimeError_

PALETTE = ["#2a7ec4", "#e8590c", "#2f9e44", "#c2255c", "#7048e8", "#f08c00",
           "#0c8599", "#845ef7", "#d6336c", "#1098ad", "#5c940d", "#e03131"]

FG = "#1d2733"
MUTED = "#7a8798"
GRID = "#e4e9f0"
BG = "#ffffff"


# A single-hue sequential ramp, light (low) to dark (high), for heatmaps.
SEQUENTIAL = ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac",
              "#0f4a96", "#0e3d7e"]
MISSING = "#eef1f5"


def _hex(c):
    return [int(c[i:i + 2], 16) for i in (1, 3, 5)]


def sequential_color(f):
    """Colour for a value at fraction f in [0, 1] of the scale."""
    if not (f == f):
        return MISSING
    f = min(1.0, max(0.0, f))
    x = f * (len(SEQUENTIAL) - 1)
    k = min(int(x), len(SEQUENTIAL) - 2)
    t = x - k
    a, b = _hex(SEQUENTIAL[k]), _hex(SEQUENTIAL[k + 1])
    return "#%02x%02x%02x" % tuple(int(round(a[i] + (b[i] - a[i]) * t)) for i in range(3))


def _edges(centres):
    """Cell edges around sorted, possibly uneven, cell centres."""
    if len(centres) == 1:
        half = abs(centres[0]) * 0.05 or 0.5
        return [centres[0] - half, centres[0] + half]
    mids = [(a + b) / 2 for a, b in zip(centres, centres[1:])]
    return [centres[0] - (mids[0] - centres[0])] + mids + \
        [centres[-1] + (centres[-1] - mids[-1])]


def _esc(s):
    return (str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;"))


def nice_ticks(lo, hi, target=6):
    if not (math.isfinite(lo) and math.isfinite(hi)):
        return [0.0, 1.0]
    if hi <= lo:
        hi = lo + (abs(lo) or 1.0) * 0.1
    raw = (hi - lo) / max(target, 2)
    mag = 10.0 ** math.floor(math.log10(raw)) if raw > 0 else 1.0
    norm = raw / mag
    for m in (1.0, 2.0, 2.5, 5.0, 10.0):
        if norm <= m:
            step = m * mag
            break
    else:
        step = 10.0 * mag
    start = math.ceil(lo / step) * step
    ticks = []
    v = start
    while v <= hi + 1e-9 * step and len(ticks) < 40:
        ticks.append(0.0 if abs(v) < 1e-12 * step else v)
        v += step
    return ticks


def log_ticks(lo, hi):
    lo = max(lo, 1e-300)
    a = math.floor(math.log10(lo))
    b = math.ceil(math.log10(hi))
    step = max(1, int((b - a) // 8) + 1)
    return [10.0 ** e for e in range(int(a), int(b) + 1, step)]


def fmt_tick(v):
    if v == 0:
        return "0"
    a = abs(v)
    if a >= 1e5 or a < 1e-3:
        m = "%.0e" % v
        mant, exp = m.split("e")
        return "%se%d" % (mant, int(exp))
    if a >= 100:
        return "%.0f" % v
    if a >= 1:
        return ("%.2f" % v).rstrip("0").rstrip(".")
    return ("%.4f" % v).rstrip("0").rstrip(".")


class Figure:
    def __init__(self, title=None, xlabel="", ylabel="", width=920, height=560,
                 xlog=False, ylog=False, equal=False, invert_x=False,
                 subtitle=None, legend=True):
        self.title = title
        self.subtitle = subtitle
        self.xlabel = xlabel
        self.ylabel = ylabel
        self.width = int(width)
        self.height = int(height)
        self.xlog = xlog
        self.ylog = ylog
        self.equal = equal
        self.invert_x = invert_x
        self.legend = legend
        self.series = []
        self.colorbar = None
        self.limits = None            # (x0, x1, y0, y1) instead of fitting the data
        self.fixed_ticks = None       # (xticks, yticks) instead of choosing them

    # -- series -------------------------------------------------------
    def _color(self, color):
        return color or PALETTE[len(self.series) % len(PALETTE)]

    def line(self, xs, ys, label=None, color=None, width=2.0, dash=None, alpha=1.0):
        self.series.append(dict(kind="line", xs=list(xs), ys=list(ys), label=label,
                                color=self._color(color), width=width, dash=dash,
                                alpha=alpha))
        return self

    def scatter(self, xs, ys, label=None, color=None, size=3.5, alpha=0.9, colors=None):
        self.series.append(dict(kind="scatter", xs=list(xs), ys=list(ys), label=label,
                                color=self._color(color), size=size, alpha=alpha,
                                colors=colors))
        return self

    def step(self, edges, values, label=None, color=None, width=2.0):
        xs, ys = [], []
        for i, v in enumerate(values):
            xs += [edges[i], edges[i + 1]]
            ys += [v, v]
        self.series.append(dict(kind="line", xs=xs, ys=ys, label=label,
                                color=self._color(color), width=width, dash=None, alpha=1.0))
        return self

    def marker(self, x, y, label=None, color=None, size=6.0):
        self.series.append(dict(kind="marker", xs=[x], ys=[y], label=label,
                                color=self._color(color), size=size, alpha=1.0))
        return self

    def heatmap(self, xs, ys, values, label="", log=False):
        """Colour a grid of cells: one (x, y, value) triple per cell. The grid
        need not be complete or evenly spaced; a missing or nan value is grey."""
        xu = sorted(set(xs))
        yu = sorted(set(ys))
        xe, ye = _edges(xu), _edges(yu)
        xi = {v: k for k, v in enumerate(xu)}
        yi = {v: k for k, v in enumerate(yu)}
        finite = [v for v in values if v == v and math.isfinite(v) and (v > 0 or not log)]
        if not finite:
            lo, hi = 0.0, 1.0
        else:
            lo, hi = min(finite), max(finite)
        if log and finite:
            lo, hi = math.log10(lo), math.log10(hi)
        span = (hi - lo) or 1.0
        cells = []
        for x, y, v in zip(xs, ys, values):
            ok = v == v and math.isfinite(v) and (v > 0 or not log)
            f = ((math.log10(v) if log else v) - lo) / span if ok else float("nan")
            if ok and hi == lo:
                f = 0.5
            cells.append((xe[xi[x]], xe[xi[x] + 1], ye[yi[y]], ye[yi[y] + 1],
                          sequential_color(f), x, y, v))
        self.series.append(dict(kind="cells", xs=[xe[0], xe[-1]], ys=[ye[0], ye[-1]],
                                cells=cells, label=None, color=None, alpha=1.0))
        self.colorbar = dict(lo=lo, hi=hi, label=label, log=log)
        self.legend = False
        return self

    def hline(self, y, color=MUTED, dash="4 4"):
        self.series.append(dict(kind="hline", xs=[], ys=[y], label=None,
                                color=color, width=1.2, dash=dash, alpha=1.0))
        return self

    # -- bounds -------------------------------------------------------
    def bounds(self):
        xs, ys = [], []
        for s in self.series:
            if s["kind"] == "vline":
                continue
            if s["kind"] == "hline":
                ys.extend(s["ys"])
                continue
            for x, y in zip(s["xs"], s["ys"]):
                if not (math.isfinite(x) and math.isfinite(y)):
                    continue
                if self.xlog and x <= 0:
                    continue
                if self.ylog and y <= 0:
                    continue
                xs.append(x)
                ys.append(y)
        if self.limits:
            return self.limits
        if not xs:
            return 0.0, 1.0, 0.0, 1.0
        if any(s["kind"] == "cells" for s in self.series):
            return min(xs), max(xs), min(ys), max(ys)      # cells fill the frame
        x0, x1 = min(xs), max(xs)
        y0, y1 = min(ys), max(ys)
        if self.equal:
            cx, cy = (x0 + x1) / 2, (y0 + y1) / 2
            half = max(x1 - x0, y1 - y0) / 2 or 1.0
            half *= 1.08
            return cx - half, cx + half, cy - half, cy + half
        px = (x1 - x0) * 0.04 or (abs(x0) * 0.05 + 0.5)
        py = (y1 - y0) * 0.08 or (abs(y0) * 0.05 + 0.5)
        if self.xlog:
            x0, x1 = x0 / 1.2, x1 * 1.2
        else:
            x0, x1 = x0 - px, x1 + px
        if self.ylog:
            y0, y1 = y0 / 1.5, y1 * 1.5
        else:
            y0, y1 = y0 - py, y1 + py
        return x0, x1, y0, y1

    # -- output -------------------------------------------------------
    def save(self, path):
        ext = os.path.splitext(path)[1].lower()
        if ext in (".png", ".pdf", ".jpg", ".jpeg"):
            return self._save_matplotlib(path)
        if ext not in (".svg", ""):
            raise RuntimeError_("don't know how to write %r; use .svg (always available) "
                                "or .png (needs matplotlib)" % path)
        text = self.to_svg()
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(text)
        return path

    def to_svg(self):
        W, H = self.width, self.height
        ml = 86 if self.ylabel else 70
        mr = 120 if self.colorbar else 26
        mt = 54 if self.title else 24
        mb = 62
        pw, ph = W - ml - mr, H - mt - mb
        x0, x1, y0, y1 = self.bounds()
        if self.equal and pw > 0 and ph > 0 and not (self.xlog or self.ylog):
            xr, yr = x1 - x0, y1 - y0
            if xr / pw < yr / ph:
                t = yr * pw / ph
                c = (x0 + x1) / 2
                x0, x1 = c - t / 2, c + t / 2
            else:
                t = xr * ph / pw
                c = (y0 + y1) / 2
                y0, y1 = c - t / 2, c + t / 2

        def tx(v):
            if self.xlog:
                v = math.log10(max(v, 1e-300))
                a, b = math.log10(max(x0, 1e-300)), math.log10(max(x1, 1e-299))
            else:
                a, b = x0, x1
            f = (v - a) / (b - a) if b != a else 0.5
            if self.invert_x:
                f = 1.0 - f
            return ml + f * pw

        def ty(v):
            if self.ylog:
                v = math.log10(max(v, 1e-300))
                a, b = math.log10(max(y0, 1e-300)), math.log10(max(y1, 1e-299))
            else:
                a, b = y0, y1
            f = (v - a) / (b - a) if b != a else 0.5
            if getattr(self, "invert_y", False):
                f = 1.0 - f
            return mt + ph - f * ph

        out = []
        add = out.append
        add('<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" '
            'viewBox="0 0 %d %d" font-family="ui-sans-serif, Helvetica, Arial, sans-serif">'
            % (W, H, W, H))
        add('<rect width="%d" height="%d" fill="%s"/>' % (W, H, BG))
        if self.title:
            add('<text x="%d" y="30" font-size="17" font-weight="600" fill="%s">%s</text>'
                % (ml, FG, _esc(self.title)))
        if self.subtitle:
            add('<text x="%d" y="%d" font-size="11" fill="%s">%s</text>'
                % (ml, H - 14, MUTED, _esc(self.subtitle)))

        xticks = log_ticks(x0, x1) if self.xlog else nice_ticks(x0, x1)
        yticks = log_ticks(y0, y1) if self.ylog else nice_ticks(y0, y1, 5)
        if self.fixed_ticks:
            xticks, yticks = self.fixed_ticks
        for v in xticks:
            X = tx(v)
            if X < ml - 1 or X > ml + pw + 1:
                continue
            add('<line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="%s" stroke-width="1"/>'
                % (X, mt, X, mt + ph, GRID))
            add('<text x="%.2f" y="%.2f" font-size="11" fill="%s" text-anchor="middle">%s</text>'
                % (X, mt + ph + 18, MUTED, _esc(fmt_tick(v))))
        for v in yticks:
            Y = ty(v)
            if Y < mt - 1 or Y > mt + ph + 1:
                continue
            add('<line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="%s" stroke-width="1"/>'
                % (ml, Y, ml + pw, Y, GRID))
            add('<text x="%.2f" y="%.2f" font-size="11" fill="%s" text-anchor="end">%s</text>'
                % (ml - 8, Y + 4, MUTED, _esc(fmt_tick(v))))
        add('<rect x="%d" y="%d" width="%d" height="%d" fill="none" stroke="#c9d2de"/>'
            % (ml, mt, pw, ph))
        if self.xlabel:
            add('<text x="%.1f" y="%d" font-size="12" fill="%s" text-anchor="middle">%s</text>'
                % (ml + pw / 2, mt + ph + 42, FG, _esc(self.xlabel)))
        if self.ylabel:
            add('<text transform="translate(%d,%.1f) rotate(-90)" font-size="12" fill="%s" '
                'text-anchor="middle">%s</text>' % (20, mt + ph / 2, FG, _esc(self.ylabel)))

        if self.colorbar:
            self._svg_colorbar(add, ml + pw + 22, mt, ph)

        clip = "plotclip%x" % (id(self) & 0xffffff)
        add('<clipPath id="%s"><rect x="%d" y="%d" width="%d" height="%d"/></clipPath>'
            % (clip, ml, mt, pw, ph))
        add('<g clip-path="url(#%s)">' % clip)
        for s in self.series:
            if s["kind"] == "cells":
                for (a, b, c, d, col, x, y, v) in s["cells"]:
                    X0, X1 = sorted((tx(a), tx(b)))
                    Y0, Y1 = sorted((ty(c), ty(d)))
                    w, h = X1 - X0, Y1 - Y0
                    gap = 1.0 if w > 6 and h > 6 else 0.0
                    add('<rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" fill="%s">'
                        '<title>%s, %s: %s</title></rect>'
                        % (X0 + gap / 2, Y0 + gap / 2, max(w - gap, 0.5),
                           max(h - gap, 0.5), col, _esc(fmt_tick(x)), _esc(fmt_tick(y)),
                           _esc("%.4g" % v if v == v else "no data")))
                continue
            if s["kind"] == "vline":
                X = tx(s["xs"][0])
                add('<line x1="%.2f" y1="%d" x2="%.2f" y2="%d" stroke="%s" stroke-width="%.1f" '
                    'stroke-dasharray="%s"/>' % (X, mt, X, mt + ph, s["color"], s["width"],
                                                 s["dash"] or "none"))
                continue
            if s["kind"] == "hline":
                Y = ty(s["ys"][0])
                add('<line x1="%d" y1="%.2f" x2="%d" y2="%.2f" stroke="%s" stroke-width="%.1f" '
                    'stroke-dasharray="%s"/>' % (ml, Y, ml + pw, Y, s["color"], s["width"],
                                                 s["dash"] or "none"))
            elif s["kind"] == "line":
                d = []
                pen_up = True
                for x, y in zip(s["xs"], s["ys"]):
                    ok = math.isfinite(x) and math.isfinite(y) and \
                        not (self.xlog and x <= 0) and not (self.ylog and y <= 0)
                    if not ok:
                        pen_up = True
                        continue
                    d.append("%s%.2f %.2f" % ("M" if pen_up else "L", tx(x), ty(y)))
                    pen_up = False
                if d:
                    add('<path d="%s" fill="none" stroke="%s" stroke-width="%.1f" '
                        'stroke-linejoin="round" stroke-linecap="round" opacity="%.2f"%s/>'
                        % (" ".join(d), s["color"], s["width"], s["alpha"],
                           ' stroke-dasharray="%s"' % s["dash"] if s["dash"] else ""))
            elif s["kind"] == "scatter":
                cols = s.get("colors")
                for i, (x, y) in enumerate(zip(s["xs"], s["ys"])):
                    if not (math.isfinite(x) and math.isfinite(y)):
                        continue
                    if (self.xlog and x <= 0) or (self.ylog and y <= 0):
                        continue
                    c = cols[i] if cols else s["color"]
                    add('<circle cx="%.2f" cy="%.2f" r="%.2f" fill="%s" opacity="%.2f"/>'
                        % (tx(x), ty(y), s["size"], c, s["alpha"]))
            elif s["kind"] == "marker":
                x, y = s["xs"][0], s["ys"][0]
                add('<circle cx="%.2f" cy="%.2f" r="%.2f" fill="%s" stroke="#fff" '
                    'stroke-width="1.5"/>' % (tx(x), ty(y), s["size"], s["color"]))
        add('</g>')

        labelled = [s for s in self.series if s.get("label")]
        if self.legend and labelled:
            bw = 12 + max(len(s["label"]) for s in labelled) * 7 + 22
            bh = 8 + 18 * len(labelled)
            bx, by = ml + pw - bw - 10, mt + 10
            add('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" rx="6" fill="#ffffffdd" '
                'stroke="#d8e0ea"/>' % (bx, by, bw, bh))
            for i, s in enumerate(labelled):
                cy = by + 17 + 18 * i
                add('<circle cx="%.1f" cy="%.1f" r="4.5" fill="%s"/>' % (bx + 13, cy - 4, s["color"]))
                add('<text x="%.1f" y="%.1f" font-size="12" fill="%s">%s</text>'
                    % (bx + 24, cy, FG, _esc(s["label"])))
        add("</svg>")
        return "\n".join(out)

    def _svg_colorbar(self, add, x, top, height):
        cb = self.colorbar
        gid = "cbar%x" % (id(self) & 0xffffff)
        add('<linearGradient id="%s" x1="0" y1="1" x2="0" y2="0">' % gid)
        for k, c in enumerate(SEQUENTIAL):
            add('<stop offset="%.3f" stop-color="%s"/>' % (k / (len(SEQUENTIAL) - 1.0), c))
        add('</linearGradient>')
        add('<rect x="%.1f" y="%d" width="14" height="%d" rx="3" fill="url(#%s)"/>'
            % (x, top, height, gid))
        lo, hi = cb["lo"], cb["hi"]
        for v in nice_ticks(lo, hi, 5):
            if v < lo - 1e-12 or v > hi + 1e-12:
                continue
            Y = top + height - (v - lo) / ((hi - lo) or 1.0) * height
            label = fmt_tick(10.0 ** v) if cb["log"] else fmt_tick(v)
            add('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s"/>'
                % (x + 14, Y, x + 18, Y, MUTED))
            add('<text x="%.1f" y="%.1f" font-size="11" fill="%s">%s</text>'
                % (x + 21, Y + 4, MUTED, _esc(label)))
        if cb["label"]:
            add('<text transform="translate(%.1f,%.1f) rotate(-90)" font-size="12" '
                'fill="%s" text-anchor="middle">%s</text>'
                % (x + 84, top + height / 2, FG, _esc(cb["label"])))

    def _save_matplotlib(self, path):
        try:
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
        except Exception:
            raise RuntimeError_(
                "writing %r needs matplotlib, which is not installed" % os.path.basename(path),
                hint="either `pip install matplotlib`, or change the file name to end in "
                     ".svg - IBScript renders SVG with no extra packages")
        fig, ax = plt.subplots(figsize=(self.width / 100.0, self.height / 100.0), dpi=140)
        for s in self.series:
            if s["kind"] == "line":
                ax.plot(s["xs"], s["ys"], color=s["color"], lw=s["width"], label=s["label"],
                        alpha=s["alpha"])
            elif s["kind"] == "scatter":
                ax.scatter(s["xs"], s["ys"], c=s.get("colors") or s["color"],
                           s=s["size"] ** 2, label=s["label"], alpha=s["alpha"],
                           linewidths=0)
            elif s["kind"] == "marker":
                ax.plot(s["xs"], s["ys"], "o", color=s["color"], ms=s["size"],
                        mec="white", label=s["label"])
            elif s["kind"] == "hline":
                ax.axhline(s["ys"][0], color=s["color"], ls="--", lw=1.0)
            elif s["kind"] == "cells":
                from matplotlib.patches import Rectangle
                for (a, b, c, d, col, _x, _y, _v) in s["cells"]:
                    ax.add_patch(Rectangle((a, c), b - a, d - c, facecolor=col,
                                           edgecolor="white", linewidth=0.5))
                ax.set_xlim(s["xs"][0], s["xs"][1])
                ax.set_ylim(s["ys"][0], s["ys"][1])
        if self.limits:
            ax.set_xlim(self.limits[0], self.limits[1])
            ax.set_ylim(self.limits[2], self.limits[3])
        if self.fixed_ticks:
            ax.set_xticks(self.fixed_ticks[0])
            ax.set_yticks(self.fixed_ticks[1])
        if self.colorbar:
            from matplotlib.colors import LinearSegmentedColormap, Normalize
            import matplotlib.cm as cm
            cmap = LinearSegmentedColormap.from_list("ibs_seq", SEQUENTIAL)
            sm = cm.ScalarMappable(norm=Normalize(self.colorbar["lo"], self.colorbar["hi"]),
                                   cmap=cmap)
            sm.set_array([])
            bar = fig.colorbar(sm, ax=ax)
            bar.set_label(self.colorbar["label"] +
                          (" (log10)" if self.colorbar["log"] else ""))
        if self.xlog:
            ax.set_xscale("log")
        if self.ylog:
            ax.set_yscale("log")
        if self.equal:
            ax.set_aspect("equal", adjustable="datalim")
        if self.invert_x:
            ax.invert_xaxis()
        ax.set_xlabel(self.xlabel)
        ax.set_ylabel(self.ylabel)
        if self.title:
            ax.set_title(self.title)
        if self.legend and any(s.get("label") for s in self.series):
            ax.legend(loc="best", fontsize=8)
        ax.grid(alpha=0.25)
        fig.tight_layout()
        fig.savefig(path)
        plt.close(fig)
        return path


def animated_orbits_svg(names, tracks, colors, times, path, width=760, height=760,
                        trail=120, title=None, loop=True, radii=None):
    """Write a self-contained animated SVG of moving bodies (SMIL; plays in browsers)."""
    xs = [p[0] for tr in tracks for p in tr]
    ys = [p[1] for tr in tracks for p in tr]
    if not xs:
        raise RuntimeError_("nothing to animate")
    cx, cy = (min(xs) + max(xs)) / 2, (min(ys) + max(ys)) / 2
    half = max(max(xs) - min(xs), max(ys) - min(ys)) / 2 * 1.12 or 1.0
    pad = 28
    scale = (min(width, height) - 2 * pad) / (2 * half)

    def sx(x):
        return width / 2 + (x - cx) * scale

    def sy(y):
        return height / 2 - (y - cy) * scale

    dur = max(1.0, min(30.0, len(times) / 25.0))
    out = ['<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d" '
           'font-family="ui-sans-serif, Helvetica, Arial, sans-serif">' % (width, height, width, height)]
    out.append('<rect width="%d" height="%d" fill="#0b1020"/>' % (width, height))
    if title:
        out.append('<text x="%d" y="28" font-size="15" fill="#e8eefc">%s</text>' % (pad, _esc(title)))
    for i, (name, tr) in enumerate(zip(names, tracks)):
        color = colors[i] if colors and colors[i] else PALETTE[i % len(PALETTE)]
        d = " ".join("%s%.2f %.2f" % ("M" if k == 0 else "L", sx(p[0]), sy(p[1]))
                     for k, p in enumerate(tr))
        out.append('<path d="%s" fill="none" stroke="%s" stroke-width="1" opacity="0.35"/>'
                   % (d, color))
        vx = ";".join("%.2f" % sx(p[0]) for p in tr)
        vy = ";".join("%.2f" % sy(p[1]) for p in tr)
        r = 5.0
        if radii and radii[i]:
            r = max(3.0, min(14.0, radii[i] * scale))
        out.append('<circle r="%.1f" fill="%s">'
                   '<animate attributeName="cx" values="%s" dur="%.2fs" repeatCount="%s"/>'
                   '<animate attributeName="cy" values="%s" dur="%.2fs" repeatCount="%s"/>'
                   '</circle>' % (r, color, vx, dur, "indefinite" if loop else "1",
                                  vy, dur, "indefinite" if loop else "1"))
        out.append('<text x="%d" y="%d" font-size="12" fill="%s">%s</text>'
                   % (pad, height - pad - 16 * (len(names) - 1 - i), color, _esc(name)))
    out.append("</svg>")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(out))
    return path
