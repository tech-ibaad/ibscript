"""Real 3D rendering for IBScript.

Two renderers share one camera model:

* :class:`Scene3D` writes a static SVG with a perspective camera, a floor grid,
  ground shadows, drop lines and a corner axis triad - the cues that make a
  projected curve read unambiguously as three-dimensional.
The interactive WebGL renderer lives in :mod:`ibscript.render3d`; this module
shares its camera model.
"""
from __future__ import annotations

import math

from .charts import PALETTE, _esc
from .errors import RuntimeError_

THEMES = {
    "dark": dict(bg="#0b1020", fg="#e8eefc", muted="#7c89a8", grid="#1c2743",
                 floor="#111a30", shadow="#243055", axis="#8fa3c8"),
    "light": dict(bg="#ffffff", fg="#1d2733", muted="#7a8798", grid="#e2e8f2",
                  floor="#f4f7fb", shadow="#c9d3e2", axis="#6b7a90"),
}


class Camera:
    """A perspective camera orbiting a target point."""

    def __init__(self, centre, radius, azimuth=45.0, elevation=25.0, zoom=1.0,
                 fov=38.0, width=900, height=760):
        self.centre = centre
        self.radius = max(radius, 1e-12)
        self.azimuth = azimuth
        self.elevation = elevation
        self.zoom = max(zoom, 1e-3)
        self.fov = fov
        self.width = width
        self.height = height
        self._build()

    def _build(self):
        az = math.radians(self.azimuth)
        el = math.radians(max(-89.0, min(89.0, self.elevation)))
        d = self.radius / math.tan(math.radians(self.fov) / 2.0) * 1.35 / self.zoom
        direction = (math.cos(el) * math.cos(az), math.cos(el) * math.sin(az), math.sin(el))
        self.eye = tuple(self.centre[k] + d * direction[k] for k in range(3))
        f = tuple(-direction[k] for k in range(3))
        up = (0.0, 0.0, 1.0)
        right = _norm(_cross(f, up))
        if right is None:                       # looking straight down the pole
            right = (1.0, 0.0, 0.0)
        self.f = f
        self.right = right
        self.up = _cross(right, f)
        self.focal = (self.height / 2.0) / math.tan(math.radians(self.fov) / 2.0)
        self.near = self.radius * 1e-4

    def project(self, p):
        """World point -> (screen x, screen y, depth). Depth <= near means behind."""
        v = (p[0] - self.eye[0], p[1] - self.eye[1], p[2] - self.eye[2])
        z = _dot(v, self.f)
        if z <= self.near:
            return None, None, z
        s = self.focal / z
        return (self.width / 2.0 + _dot(v, self.right) * s,
                self.height / 2.0 - _dot(v, self.up) * s,
                z)


def _cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _norm(v):
    n = math.sqrt(_dot(v, v))
    if n < 1e-12:
        return None
    return (v[0] / n, v[1] / n, v[2] / n)


class Scene3D:
    def __init__(self, title=None, subtitle=None, width=900, height=760,
                 azimuth=45.0, elevation=25.0, zoom=1.0, unit="AU", style="dark",
                 grid=True, shadows=True, legend=True):
        self.title = title
        self.subtitle = subtitle
        self.width = int(width)
        self.height = int(height)
        self.azimuth = azimuth
        self.elevation = elevation
        self.zoom = zoom
        self.unit = unit
        self.theme = THEMES.get(style, THEMES["dark"])
        self.grid = grid
        self.shadows = shadows
        self.legend = legend
        self.paths = []
        self.markers = []

    def add_path(self, points, color=None, label=None, width=1.4, alpha=0.95):
        self.paths.append(dict(points=list(points), label=label, width=width, alpha=alpha,
                               color=color or PALETTE[len(self.paths) % len(PALETTE)]))
        return self

    def add_marker(self, point, color=None, label=None, size=5.0, drop=True):
        self.markers.append(dict(point=tuple(point), label=label, size=size, drop=drop,
                                 color=color or PALETTE[len(self.markers) % len(PALETTE)]))
        return self

    # -- geometry -----------------------------------------------------
    def bounds(self):
        pts = [p for path in self.paths for p in path["points"]]
        pts += [m["point"] for m in self.markers]
        if not pts:
            return (0.0, 0.0, 0.0), 1.0
        lo = [min(p[k] for p in pts) for k in range(3)]
        hi = [max(p[k] for p in pts) for k in range(3)]
        centre = tuple((lo[k] + hi[k]) / 2.0 for k in range(3))
        radius = max(max(hi[k] - lo[k] for k in range(3)) / 2.0, 1e-9) * 1.05
        return centre, radius

    def save(self, path):
        if not path.lower().endswith(".svg"):
            raise RuntimeError_("3D plots are written as SVG; give a .svg file name")
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(self.to_svg())
        return path

    def to_svg(self):
        t = self.theme
        centre, radius = self.bounds()
        cam = Camera(centre, radius, self.azimuth, self.elevation, self.zoom,
                     width=self.width, height=self.height)
        floor_z = centre[2] - radius
        out = ['<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" '
               'viewBox="0 0 %d %d" font-family="ui-sans-serif, Helvetica, Arial, sans-serif">'
               % (self.width, self.height, self.width, self.height)]
        out.append('<rect width="%d" height="%d" fill="%s"/>' % (self.width, self.height, t["bg"]))

        if self.grid:
            out.extend(self._floor(cam, centre, radius, floor_z))

        if self.shadows:
            for path in self.paths:
                flat = [(p[0], p[1], floor_z) for p in path["points"]]
                d = self._polyline(cam, flat)
                if d:
                    out.append('<path d="%s" fill="none" stroke="%s" stroke-width="1" '
                               'opacity="0.55"/>' % (d, t["shadow"]))

        ordered = sorted(self.paths, key=lambda pa: -self._mean_depth(cam, pa["points"]))
        for path in ordered:
            d = self._polyline(cam, path["points"])
            if d:
                out.append('<path d="%s" fill="none" stroke="%s" stroke-width="%.2f" '
                           'stroke-linejoin="round" stroke-linecap="round" opacity="%.2f"/>'
                           % (d, path["color"], path["width"], path["alpha"]))

        for m in sorted(self.markers, key=lambda mk: -(cam.project(mk["point"])[2] or 0.0)):
            x, y, z = cam.project(m["point"])
            if x is None:
                continue
            if m["drop"]:
                fx, fy, fz = cam.project((m["point"][0], m["point"][1], floor_z))
                if fx is not None:
                    out.append('<line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="%s" '
                               'stroke-width="1" stroke-dasharray="2 3" opacity="0.7"/>'
                               % (x, y, fx, fy, t["shadow"]))
                    out.append('<circle cx="%.2f" cy="%.2f" r="1.8" fill="%s" opacity="0.8"/>'
                               % (fx, fy, t["shadow"]))
            r = m["size"] * min(2.0, max(0.45, cam.radius / max(z, 1e-9) * 1.2))
            out.append('<circle cx="%.2f" cy="%.2f" r="%.2f" fill="%s" stroke="%s" '
                       'stroke-width="1"/>' % (x, y, r, m["color"], t["bg"]))
            if m["label"]:
                out.append('<text x="%.2f" y="%.2f" font-size="11" fill="%s">%s</text>'
                           % (x + r + 4, y + 4, t["fg"], _esc(m["label"])))

        out.extend(self._triad(cam))
        if self.title:
            out.append('<text x="24" y="32" font-size="17" font-weight="600" fill="%s">%s</text>'
                       % (t["fg"], _esc(self.title)))
        if self.subtitle:
            out.append('<text x="24" y="52" font-size="11" fill="%s">%s</text>'
                       % (t["muted"], _esc(self.subtitle)))
        out.append('<text x="%d" y="%d" font-size="11" fill="%s" text-anchor="end">'
                   'az %.0f deg, el %.0f deg, axes in %s</text>'
                   % (self.width - 18, self.height - 16, t["muted"],
                      self.azimuth, self.elevation, _esc(self.unit)))

        labelled = [p for p in self.paths if p.get("label")]
        if self.legend and labelled:
            bw = 26 + max(len(p["label"]) for p in labelled) * 7
            by = 70 if self.subtitle else 50
            out.append('<rect x="18" y="%d" width="%d" height="%d" rx="6" fill="%s" '
                       'opacity="0.75" stroke="%s"/>'
                       % (by, bw, 8 + 18 * len(labelled), t["floor"], t["grid"]))
            for i, p in enumerate(labelled):
                cy = by + 17 + 18 * i
                out.append('<circle cx="31" cy="%.1f" r="4.5" fill="%s"/>' % (cy - 4, p["color"]))
                out.append('<text x="42" y="%.1f" font-size="12" fill="%s">%s</text>'
                           % (cy, t["fg"], _esc(p["label"])))
        out.append("</svg>")
        return "\n".join(out)

    # -- pieces -------------------------------------------------------
    def _polyline(self, cam, points):
        d = []
        pen_up = True
        for p in points:
            x, y, z = cam.project(p)
            if x is None:
                pen_up = True
                continue
            d.append("%s%.2f %.2f" % ("M" if pen_up else "L", x, y))
            pen_up = False
        return " ".join(d)

    def _mean_depth(self, cam, points):
        if not points:
            return 0.0
        step = max(1, len(points) // 40)
        zs = [cam.project(p)[2] for p in points[::step]]
        return sum(zs) / len(zs)

    def _floor(self, cam, centre, radius, floor_z):
        t = self.theme
        n = 8
        lo = [centre[k] - radius for k in range(2)]
        hi = [centre[k] + radius for k in range(2)]
        out = []
        quad = []
        for corner in ((lo[0], lo[1]), (hi[0], lo[1]), (hi[0], hi[1]), (lo[0], hi[1])):
            x, y, z = cam.project((corner[0], corner[1], floor_z))
            if x is None:
                quad = []
                break
            quad.append("%.2f,%.2f" % (x, y))
        if quad:
            out.append('<polygon points="%s" fill="%s" opacity="0.6"/>'
                       % (" ".join(quad), t["floor"]))
        for i in range(n + 1):
            u = lo[0] + (hi[0] - lo[0]) * i / n
            v = lo[1] + (hi[1] - lo[1]) * i / n
            for a, b in (((u, lo[1]), (u, hi[1])), ((lo[0], v), (hi[0], v))):
                x1, y1, _ = cam.project((a[0], a[1], floor_z))
                x2, y2, _ = cam.project((b[0], b[1], floor_z))
                if x1 is None or x2 is None:
                    continue
                out.append('<line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="%s" '
                           'stroke-width="1" opacity="0.9"/>' % (x1, y1, x2, y2, t["grid"]))
        return out

    def _triad(self, cam):
        """A small axis indicator in the corner, rotated with the camera."""
        t = self.theme
        ox, oy, L = 56.0, self.height - 56.0, 34.0
        out = ['<circle cx="%.1f" cy="%.1f" r="44" fill="%s" opacity="0.5"/>' % (ox, oy, t["floor"])]
        for axis, name, col in (((1, 0, 0), "x", "#e8590c"), ((0, 1, 0), "y", "#2f9e44"),
                                ((0, 0, 1), "z", "#2a7ec4")):
            dx = _dot(axis, cam.right) * L
            dy = -_dot(axis, cam.up) * L
            out.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" '
                       'stroke-width="2" stroke-linecap="round"/>'
                       % (ox, oy, ox + dx, oy + dy, col))
            out.append('<text x="%.1f" y="%.1f" font-size="11" fill="%s" text-anchor="middle">'
                       '%s</text>' % (ox + dx * 1.28, oy + dy * 1.28 + 4, col, name))
        return out


def animated_scene3d_svg(path, names, colors, radii, tracks, times, unit="AU",
                         title=None, subtitle=None, width=900, height=760,
                         azimuth=45.0, elevation=25.0, zoom=1.0, style="dark", loop=True):
    """An animated SVG seen through the 3D camera: static orbits, moving bodies."""
    scene = Scene3D(title=title, subtitle=subtitle, width=width, height=height,
                    azimuth=azimuth, elevation=elevation, zoom=zoom, unit=unit, style=style)
    for name, track, color in zip(names, tracks, colors):
        scene.add_path(track, color=color, label=name, width=1.2, alpha=0.7)
    centre, radius = scene.bounds()
    cam = Camera(centre, radius, azimuth, elevation, zoom, width=width, height=height)
    svg = scene.to_svg()
    dur = max(2.0, min(40.0, len(times) / 24.0))
    rep = "indefinite" if loop else "1"
    parts = []
    for i, (track, color) in enumerate(zip(tracks, colors)):
        xs, ys = [], []
        for point in track:
            x, y, z = cam.project(point)
            if x is None:
                x, y = -9999.0, -9999.0
            xs.append("%.1f" % x)
            ys.append("%.1f" % y)
        r = 5.0
        if radii and radii[i]:
            r = max(3.0, min(20.0, radii[i] * cam.focal / max(cam.radius, 1e-9) * 1.2))
        parts.append('<circle r="%.1f" fill="%s" stroke="%s" stroke-width="1">'
                     '<animate attributeName="cx" values="%s" dur="%.2fs" repeatCount="%s"/>'
                     '<animate attributeName="cy" values="%s" dur="%.2fs" repeatCount="%s"/>'
                     '</circle>' % (r, color or PALETTE[i % len(PALETTE)],
                                    scene.theme["bg"], ";".join(xs), dur, rep,
                                    ";".join(ys), dur, rep))
    svg = svg.replace("</svg>", "\n".join(parts) + "\n</svg>")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(svg)
    return path
