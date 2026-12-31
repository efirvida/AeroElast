"""Section rotation of the load-carrying box, read on a flat cut of the skin (``bem.twist_estimator: box_cut``).

The BEM uses the polars of the undeformed airfoil, so the twist it needs is the rotation of the section as a rigid body.  Outboard,
the box (two spar caps and the shear webs between them) deforms far less than the trailing panel, whose deflection a fit over the
whole skin reads as rotation.  This module cuts the skin with a plane perpendicular to the span and keeps only the walls between
the outer web junctions, one piece on each surface, clipped at the junctions.

Where the webs end, no part of the section keeps its shape: the caps lose their support and bend locally, by several degrees on the
IEA 15 MW blade.  No cut is read there.  The rotation is interpolated linearly between two sections that are held in shape:

* the last box section clear of the web end (one local chord inboard of it, the usual decay length of an end disturbance);
* the tip section, closed by the tip cap.

At the root, inboard of the first full box section, the window keeps the chord fractions of that section.

The read is linear in the nodal displacement, exact for any rigid motion and continuous along the span.  Design, limits, the rejected
alternatives and the acceptance criteria: ``odd/tasks/box-twist-read.md``.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

__all__ = ["BoxCut", "BoxContour"]

#: The box starts, from the root, where the outer webs are first this fraction of their median separation apart (they may start from one line).
FULL_BOX_SEPARATION = 0.9


@dataclass(frozen=True)
class BoxContour:
    """The clipped walls of one cut: two points per wall piece.

    ``nodes`` / ``shares`` ``(2 m, 4)``: the mesh nodes of each point and their interpolation weights; ``x`` / ``y`` its chordwise and
    thickness coordinates; ``weight`` half the length of its piece; ``upper`` its surface; ``element`` the row of ``corners`` it was cut from.
    """

    nodes: np.ndarray
    shares: np.ndarray
    x: np.ndarray
    y: np.ndarray
    weight: np.ndarray
    upper: np.ndarray
    element: np.ndarray

    def affine_gains(self, chord: np.ndarray, normal: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray] | None:
        """``(nodes, slope, slide)`` of the length-weighted affine fit, ``None`` when the points are collinear.

        ``sum(slope * U[nodes])`` is ``d u_y / d x`` (the slope of the caps) and ``sum(slide * U[nodes])`` is ``-d u_x / d y`` (the relative
        chordwise slide of the caps over the box height).  A rigid rotation gives both the same value; their mean is the section
        rotation and their difference is the shear of the box.
        """
        w = self.weight
        x, y = self.x - (w @ self.x) / w.sum(), self.y - (w @ self.y) / w.sum()
        design = np.column_stack([x, y, np.ones(len(x))])
        gram = design.T @ (w[:, None] * design)
        scale = np.sqrt(np.diag(gram))
        if scale.min() <= 0.0 or np.linalg.matrix_rank(gram / np.outer(scale, scale)) < 3:
            return None
        fit = np.linalg.solve(gram, design.T * w)
        nodes, inverse = np.unique(self.nodes.ravel(), return_inverse=True)
        slope, slide = np.zeros((len(nodes), 3)), np.zeros((len(nodes), 3))
        np.add.at(slope, inverse.ravel(), ((fit[0][:, None] * self.shares).ravel())[:, None] * normal)
        np.add.at(slide, inverse.ravel(), ((-fit[1][:, None] * self.shares).ravel())[:, None] * chord)
        return nodes, slope, slide


class BoxCut:
    """The box read of one blade, fixed on its reference geometry.

    Parameters
    ----------
    coords : (N, 3) reference coordinates.
    corners : (E, 4) corner indices of the skin elements, ``-1`` in the fourth column of a triangle.
    junction_edges : (J, 2) mesh edges shared by a skin and a shear-web element (the web junction lines).
    span_dir : span direction, the normal of the cuts.
    chord_dir : chordwise direction the web separation is measured along; its part along the span is removed.
    tip_height : span coordinate of the section the tip cap closes.
    hold_outer : keep the rotation of the last box section up to the tip instead of interpolating to the tip section (study variant).

    ``ValueError`` when no height has a full box section (fewer than two webs, or no web at all), when the box is shorter than the
    distance kept from the web end, or when the tip section cannot be read.
    """

    def __init__(
        self,
        coords: np.ndarray,
        corners: np.ndarray,
        junction_edges: np.ndarray,
        span_dir: np.ndarray,
        chord_dir: np.ndarray,
        tip_height: float,
        hold_outer: bool = False,
    ):
        self._hold_outer = bool(hold_outer)
        self._coords = np.asarray(coords, dtype=float)
        self._corners = np.asarray(corners, dtype=np.intp).reshape(-1, 4)
        self._junctions = np.asarray(junction_edges, dtype=np.intp).reshape(-1, 2)
        self.span = np.asarray(span_dir, dtype=float) / np.linalg.norm(span_dir)
        chord = np.asarray(chord_dir, dtype=float)
        chord = chord - (chord @ self.span) * self.span
        self.chord = chord / np.linalg.norm(chord)
        self.normal = np.cross(self.span, self.chord)
        self._z = self._coords @ self.span
        self._cycle = np.where(self._corners < 0, self._corners[:, :1], self._corners)  # a triangle repeats its first corner

        levels = np.unique(self._z[self._junctions])
        middle = 0.5 * (levels[1:] + levels[:-1])
        separation = np.array([self._separation(h) for h in middle])
        if not np.isfinite(separation).any():
            raise ValueError("no section has two shear webs: there is no box whose rotation could be read")
        start = int(np.argmax(separation >= FULL_BOX_SEPARATION * np.nanmedian(separation)))
        #: Heights sampled along the junction lines that have a full box section; the first and the last bound the part read at the junctions.
        self.full_heights = middle[start:][np.isfinite(separation[start:])]
        web_end, self.tip_height = float(self.full_heights[-1]), float(tip_height)
        x = self._cut(web_end)[2]
        #: The box is read up to here, one local chord inboard of the web end; from here to ``tip_height`` the rotation is interpolated.
        self.box_end = web_end - float(x.max() - x.min())
        if self.box_end <= self.full_heights[0]:
            raise ValueError("the webs are shorter than one chord: no box section is clear of their end")
        self._outer = [self._read(h) for h in (self.box_end, self.tip_height)]
        if any(op is None for op in self._outer):
            raise ValueError(f"the box cannot be read at its last section ({self.box_end:.2f} m) or at the tip section ({self.tip_height:.2f} m)")

    # -- window -------------------------------------------------------------------------------------------------
    def _junction_points(self, height: float) -> np.ndarray | None:
        """``(2, 2)`` chordwise coordinates ``[lower, upper] x [low edge, high edge]`` of the outer web junctions, ``None`` without two webs."""
        a, b = self._junctions.T
        da, db = self._z[a] - height, self._z[b] - height
        crossed = (da < 0.0) != (db < 0.0)
        a, b, t = a[crossed], b[crossed], da[crossed] / (da[crossed] - db[crossed])
        if len(a) < 4 or len(a) % 2:
            return None
        points = self._coords[a] + t[:, None] * (self._coords[b] - self._coords[a])
        x, y = points @ self.chord, points @ self.normal
        order = np.argsort(x, kind="stable")
        return np.array([[x[i] for i in pair[np.argsort(y[pair], kind="stable")]] for pair in (order[:2], order[-2:])]).T

    def _separation(self, height: float) -> float:
        points = self._junction_points(height)
        return np.nan if points is None else float((points[:, 1] - points[:, 0]).mean())

    def _held_fractions(self, height: float) -> np.ndarray:
        """Chord fractions of the junctions at the full box section ``height``."""
        x = self._cut(height)[2]
        return (self._junction_points(height) - x.min()) / (x.max() - x.min())

    def window(self, height: float) -> np.ndarray | None:
        """``(2, 2)`` chordwise edges ``[lower, upper] x [low, high]`` of the box at ``height``; ``None`` where the skin is not cut."""
        cut = self._cut(height)
        if cut is None:
            return None
        full = self.full_heights
        k = int(np.searchsorted(full, height))
        if full[0] <= height <= full[-1]:
            points = self._junction_points(height)
            neighbour = self._separation(full[min(k, len(full) - 1)])
            if points is not None and (points[:, 1] - points[:, 0]).mean() >= 0.5 * neighbour:
                return points
            below, above = full[max(k - 1, 0)], full[min(k, len(full) - 1)]  # a gap in a junction line: interpolate across it
            s = 0.0 if above == below else (height - below) / (above - below)
            fractions = (1.0 - s) * self._held_fractions(below) + s * self._held_fractions(above)
        else:
            fractions = self._held_fractions(full[0] if height < full[0] else full[-1])
        x = cut[2]
        return x.min() + fractions * (x.max() - x.min())

    # -- cut ----------------------------------------------------------------------------------------------------
    def _cut(self, height: float) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray] | None:
        """``(nodes (m, 2, 2), shares (m, 2, 2), x (m, 2), y (m, 2), element (m,))`` of the skin cut, one wall segment per element.

        The rules of ``section_contour.flat_cut_rotation_operator``: a node on the plane counts as above it, and a contour shorter than the
        mean edge of the elements it cuts is a plane that only touches the mesh, not a section (``None``).
        """
        distance = self._z[self._cycle] - float(height)
        below = distance < 0.0
        crossed = below != np.roll(below, -1, axis=1)
        element = np.flatnonzero(crossed.sum(axis=1) == 2)
        if element.size < 2:
            return None
        edge = np.argsort(~crossed[element], axis=1, kind="stable")[:, :2]
        row = element[:, None]
        a, b = self._cycle[row, edge], self._cycle[row, (edge + 1) % 4]
        da, db = distance[row, edge], distance[row, (edge + 1) % 4]
        t = da / (da - db)
        points = self._coords[a] + t[..., None] * (self._coords[b] - self._coords[a])
        ring = self._coords[self._cycle[element]]
        lengths = np.linalg.norm(np.roll(ring, -1, axis=1) - ring, axis=2)
        if np.linalg.norm(points[:, 1] - points[:, 0], axis=1).sum() < lengths[lengths > 0.0].mean():
            return None
        return np.stack([a, b], axis=-1), np.stack([1.0 - t, t], axis=-1), points @ self.chord, points @ self.normal, element

    @staticmethod
    def _is_upper(x: np.ndarray, y: np.ndarray) -> np.ndarray:
        """Surface of every segment: above or below the middle of the contour at the segment's own chordwise position."""
        xm, ym = x.mean(axis=1), y.mean(axis=1)
        lo, hi = x.min(axis=1), x.max(axis=1)
        spans = (lo[None, :] <= xm[:, None]) & (xm[:, None] <= hi[None, :])
        dx = np.where(x[:, 1] == x[:, 0], 1.0, x[:, 1] - x[:, 0])
        at = y[:, 0] + (xm[:, None] - x[:, 0]) / dx * (y[:, 1] - y[:, 0])
        top = np.where(spans, at, -np.inf).max(axis=1)
        bottom = np.where(spans, at, np.inf).min(axis=1)
        return ym > 0.5 * (top + bottom)

    def contour(self, height: float, window: np.ndarray | None = None) -> BoxContour | None:
        """The skin walls of the box at ``height``; ``None`` when the skin is not cut there or the box lacks a wall on one surface.

        ``window`` replaces :meth:`window` (same layout), to study the choice of the edges; infinite edges keep the whole skin.
        """
        cut = self._cut(height)
        if cut is None:
            return None
        window = self.window(height) if window is None else np.asarray(window, dtype=float)
        nodes, shares, x, y, element = cut
        upper = self._is_upper(x, y)
        low, high = window[upper.astype(int)].T
        dx = x[:, 1] - x[:, 0]
        flat = dx == 0.0  # a wall along the thickness: inside or outside as a whole
        safe = np.where(flat, 1.0, dx)
        ends = np.sort(np.stack([(low - x[:, 0]) / safe, (high - x[:, 0]) / safe], axis=1), axis=1)
        inside = (low <= x[:, 0]) & (x[:, 0] <= high)
        ends[flat] = np.where(inside[flat][:, None], [0.0, 1.0], [0.0, 0.0])
        ends = np.clip(ends, 0.0, 1.0)
        keep = ends[:, 1] > ends[:, 0]
        if not (keep & upper).any() or not (keep & ~upper).any():
            return None
        s, x, y = ends[keep], x[keep], y[keep]
        along = np.stack([1.0 - s, s], axis=-1)  # (m, 2 new ends, 2 old ends)
        length = np.hypot(x[:, 1] - x[:, 0], y[:, 1] - y[:, 0]) * (s[:, 1] - s[:, 0])
        m = int(keep.sum())
        return BoxContour(
            nodes=np.repeat(nodes[keep].reshape(m, 1, 4), 2, axis=1).reshape(2 * m, 4),
            shares=(along[..., None] * shares[keep][:, None, :, :]).reshape(2 * m, 4),
            x=np.einsum("mij,mj->mi", along, x).ravel(),
            y=np.einsum("mij,mj->mi", along, y).ravel(),
            weight=np.repeat(0.5 * length, 2),
            upper=np.repeat(upper[keep], 2),
            element=np.repeat(element[keep], 2),
        )

    def _read(self, height: float) -> tuple[np.ndarray, np.ndarray] | None:
        """:meth:`operator` read on the cut at ``height`` itself, wherever that is."""
        contour = self.contour(height)
        parts = None if contour is None else contour.affine_gains(self.chord, self.normal)
        if parts is None:
            return None
        nodes, slope, slide = parts
        return nodes, 0.5 * (slope + slide)

    def operator(self, height: float) -> tuple[np.ndarray, np.ndarray] | None:
        """``(nodes (m,), gains (m, 3))`` with ``rotation about the span [rad] = sum(gains * U[nodes])``; ``None`` where the skin is not cut.

        Up to ``box_end`` the cut at ``height``; beyond it the linear interpolation in the span coordinate between the reads at ``box_end``
        and at ``tip_height`` (the tip read itself above it).
        """
        if height <= self.box_end:
            return self._read(height)
        if self._cut(height) is None:
            return None
        if self._hold_outer:
            return self._outer[0]
        s = min((height - self.box_end) / (self.tip_height - self.box_end), 1.0)
        (box_nodes, box_gains), (tip_nodes, tip_gains) = self._outer
        return np.concatenate([box_nodes, tip_nodes]), np.concatenate([(1.0 - s) * box_gains, s * tip_gains])
