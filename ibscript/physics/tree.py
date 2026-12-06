"""Barnes-Hut tree gravity.

Direct summation costs O(N^2) per step, which runs out of road somewhere around
a thousand bodies.  This groups distant mass into cells and uses a monopole
(plus the cell's centre of mass) when a cell subtends less than `theta`, giving
O(N log N).  `theta = 0` reduces exactly to direct summation.
"""
from __future__ import annotations

import math

from ..units import G


class Cell:
    __slots__ = ("cx", "cy", "cz", "half", "mass", "mx", "my", "mz",
                 "children", "body", "count")

    def __init__(self, cx, cy, cz, half):
        self.cx, self.cy, self.cz, self.half = cx, cy, cz, half
        self.mass = 0.0
        self.mx = self.my = self.mz = 0.0
        self.children = None
        self.body = None
        self.count = 0


class BarnesHut:
    def __init__(self, theta=0.5, leaf_limit=1):
        self.theta = theta
        self.leaf_limit = leaf_limit
        self.root = None
        self.cells = 0
        self.max_depth = 0

    # -- building -----------------------------------------------------
    def build(self, pos, masses):
        n = len(masses)
        if n == 0:
            self.root = None
            return
        lo = [min(p[k] for p in pos) for k in range(3)]
        hi = [max(p[k] for p in pos) for k in range(3)]
        centre = [(lo[k] + hi[k]) * 0.5 for k in range(3)]
        half = max(max(hi[k] - lo[k] for k in range(3)) * 0.5, 1e-30) * 1.0000001
        self.root = Cell(centre[0], centre[1], centre[2], half)
        self.cells = 1
        self.max_depth = 0
        for i in range(n):
            self._insert(self.root, i, pos, masses, 0)
        self._centre_of_mass(self.root, pos, masses)

    def _octant(self, cell, p):
        return ((1 if p[0] > cell.cx else 0) |
                (2 if p[1] > cell.cy else 0) |
                (4 if p[2] > cell.cz else 0))

    def _child(self, cell, oct_):
        h = cell.half * 0.5
        cx = cell.cx + (h if oct_ & 1 else -h)
        cy = cell.cy + (h if oct_ & 2 else -h)
        cz = cell.cz + (h if oct_ & 4 else -h)
        return Cell(cx, cy, cz, h)

    def _insert(self, cell, i, pos, masses, depth):
        if depth > self.max_depth:
            self.max_depth = depth
        if depth > 96:                       # coincident points: stop splitting
            cell.count += 1
            if cell.children is None and cell.body is None:
                cell.body = i
            return
        if cell.children is None:
            if cell.body is None and cell.count == 0:
                cell.body = i
                cell.count = 1
                return
            existing = cell.body
            cell.body = None
            cell.children = [None] * 8
            self.cells += 8
            if existing is not None:
                o = self._octant(cell, pos[existing])
                if cell.children[o] is None:
                    cell.children[o] = self._child(cell, o)
                self._insert(cell.children[o], existing, pos, masses, depth + 1)
        o = self._octant(cell, pos[i])
        if cell.children[o] is None:
            cell.children[o] = self._child(cell, o)
        cell.count += 1
        self._insert(cell.children[o], i, pos, masses, depth + 1)

    def _centre_of_mass(self, cell, pos, masses):
        if cell.children is None:
            if cell.body is not None:
                m = masses[cell.body]
                cell.mass = m
                cell.mx, cell.my, cell.mz = (pos[cell.body][0], pos[cell.body][1],
                                             pos[cell.body][2])
            return
        mx = my = mz = mass = 0.0
        for ch in cell.children:
            if ch is None:
                continue
            self._centre_of_mass(ch, pos, masses)
            if ch.mass <= 0.0:
                continue
            mass += ch.mass
            mx += ch.mass * ch.mx
            my += ch.mass * ch.my
            mz += ch.mass * ch.mz
        cell.mass = mass
        if mass > 0.0:
            cell.mx, cell.my, cell.mz = mx / mass, my / mass, mz / mass

    # -- forces -------------------------------------------------------
    def accel(self, pos, masses, soft2, acc):
        self.build(pos, masses)
        theta2 = self.theta * self.theta
        for i in range(len(masses)):
            self._walk(self.root, i, pos[i], soft2, theta2, acc[i])
        return acc

    def _walk(self, cell, i, p, soft2, theta2, out):
        if cell is None or cell.mass <= 0.0:
            return
        dx = cell.mx - p[0]
        dy = cell.my - p[1]
        dz = cell.mz - p[2]
        r2 = dx * dx + dy * dy + dz * dz
        if cell.children is None:
            if cell.body == i or r2 == 0.0:
                return
            r2 += soft2
            f = G * cell.mass / (r2 * math.sqrt(r2))
            out[0] += f * dx
            out[1] += f * dy
            out[2] += f * dz
            return
        size = cell.half * 2.0
        if r2 > 0.0 and size * size < theta2 * r2:
            r2s = r2 + soft2
            f = G * cell.mass / (r2s * math.sqrt(r2s))
            out[0] += f * dx
            out[1] += f * dy
            out[2] += f * dz
            return
        for ch in cell.children:
            self._walk(ch, i, p, soft2, theta2, out)

    def potential_energy(self, pos, masses, soft2=0.0):
        """Exact pairwise potential; the tree only approximates forces."""
        from .forces import newtonian_potential
        return newtonian_potential(pos, masses, soft2)
