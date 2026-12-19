"""L5 T79 (logs/l5_twoway/t79/README.md section 3): a thin-wall laminate section integral that does not use the shell model.

A section is a closed (or open, TE-closed) outline with, at every arc sample, a STACK of plies from the outer surface inward (material, thickness), plus straight webs between two outline
points.  ``integrate`` places every ply at its true depth below the outer surface (exact curved-wall area element ``dA = (1 - kappa n) ds dn``, 2-point Gauss in ``n`` per ply slice),
truncates stacks where the outline's own other side is closer than the depth (TE wedge, box corners: a point belongs to the wall of its NEAREST outline point), trims the webs at the shell stack
so no material is counted twice, and returns the stiffness-weighted moments ``int E dA, int E c dA, ..., int E c^2 dA`` (``E`` = effective beam-axis modulus of the ply in its wall, hoop stress and
in-plane shear flow free) and the mass moments.  ``integrate_lumped`` is the shell-like idealisation (variant b): each wall lumped on its mid-depth line, no through-thickness position.
``torsion`` is multi-cell Bredt-Batho on the wall mid-lines plus the walls' own St-Venant term.

Coordinates: ``c`` first (chordwise, LE -> TE), ``h`` second (thickness, suction side positive); the outline runs counter-clockwise so that the outward normal is ``(T_h, -T_c)``.
The closed-form gates (annulus, two-layer annulus, rectangle with and without a web, hand-solved Bredt) are in ``tools/tests/test_l5tw_t79_section.py``.  Pure numpy / scipy; no aeroelast import.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.spatial import cKDTree

GAUSS2 = 0.5 + np.array([-0.5, 0.5]) / np.sqrt(3.0)  # nodes on [0, 1]; both weights are 1/2


# ---------------------------------------------------------------------------------------------------- materials
@dataclass(frozen=True)
class Mat:
    """Plane-stress orthotropic ply in its own axes (1 = span, 2 = hoop): E1, E2, nu12 (major), G12 [Pa], rho [kg/m3]."""

    E1: float
    E2: float
    nu12: float
    G12: float
    rho: float
    name: str = ""

    @classmethod
    def iso(cls, E: float, nu: float, rho: float) -> "Mat":
        return cls(E, E, nu, E / (2.0 * (1.0 + nu)), rho)

    def q(self) -> tuple[float, float, float]:
        """(Q11, Q22, Q12) with the reciprocal Poisson ratio nu21 = nu12 E2 / E1."""
        nu21 = self.nu12 * self.E2 / self.E1
        d = 1.0 - self.nu12 * nu21
        return self.E1 / d, self.E2 / d, self.nu12 * self.E2 / d


def wall_moduli(plies, hoop_free: bool = True) -> list[float]:
    """Effective beam-axis modulus of every ply of one wall, ``plies = [(Mat, t), ...]``.

    Hoop-free: the wall carries no net hoop stress (N_2 = 0), so every ply sees the common hoop strain eps_2 = -(A12 / A22) eps_1 and its axial stress is
    ``(Q11_k - Q12_k A12 / A22) eps_1``; ``sum_k E_k t_k = A11 - A12^2 / A22``.  Hoop-constrained (sensitivity only): ``Q11_k``.  All fibre angles of the yaml are 0, so A16 = A26 = 0.
    """
    qs = [m.q() for m, _ in plies]
    if not hoop_free:
        return [q[0] for q in qs]
    a22 = sum(q[1] * t for q, (_, t) in zip(qs, plies))
    a12 = sum(q[2] * t for q, (_, t) in zip(qs, plies))
    if a22 <= 0.0:
        return [q[0] for q in qs]
    return [q[0] - q[2] * a12 / a22 for q in qs]


# ---------------------------------------------------------------------------------------------------- outlines
class Outline:
    """Arc samples (midpoints of ``M`` equal arc cells) with tangent, outward normal, curvature, plus a dense polyline for nearest-point queries."""

    def __init__(self, P, T, N, kappa, ds, Pd, Nd, sd, closed: bool, nd_gap: float | None = None):
        self.P, self.T, self.N, self.kappa = (np.asarray(a, float) for a in (P, T, N, kappa))
        self.M = len(self.P)
        self.ds = float(ds)
        self.perimeter = self.ds * self.M
        self.s = (np.arange(self.M) + 0.5) * self.ds
        self.Pd, self.Nd, self.sd = (np.asarray(a, float) for a in (Pd, Nd, sd))
        self.closed = closed
        self.nd_gap = nd_gap  # open outlines: length g of the open TE segment, used by the nd_arc conversion (None for synthetic sections)
        self.tree = cKDTree(self.Pd)
        self.sample_of_dense = np.minimum((self.sd / self.ds).astype(int), self.M - 1)

    # --- constructors
    @classmethod
    def circle(cls, radius: float, M: int) -> "Outline":
        th = (np.arange(M) + 0.5) * 2 * np.pi / M
        n = np.stack([np.cos(th), np.sin(th)], 1)
        t = np.stack([-np.sin(th), np.cos(th)], 1)
        nd = max(int(np.ceil(2 * np.pi * radius / 5e-4)), 64)
        thd = (np.arange(nd) + 0.5) * 2 * np.pi / nd
        nrm = np.stack([np.cos(thd), np.sin(thd)], 1)
        return cls(radius * n, t, n, np.full(M, 1.0 / radius), 2 * np.pi * radius / M, radius * nrm, nrm, thd * radius, True)

    @classmethod
    def rectangle(cls, width: float, height: float, M: int) -> "Outline":
        """Axis-aligned rectangle centred on the origin, starting at the middle of the right side and running counter-clockwise (right side up first)."""
        w2, h2 = width / 2.0, height / 2.0
        corners = np.array([[w2, 0.0], [w2, h2], [-w2, h2], [-w2, -h2], [w2, -h2], [w2, 0.0]])
        return cls._polygon(corners, M)

    @classmethod
    def _polygon(cls, verts: np.ndarray, M: int) -> "Outline":
        seg = np.diff(verts, axis=0)
        ln = np.hypot(seg[:, 0], seg[:, 1])
        cum = np.concatenate([[0.0], np.cumsum(ln)])
        total = cum[-1]
        ds = total / M

        def at(s):
            k = np.clip(np.searchsorted(cum, s, side="right") - 1, 0, len(seg) - 1)
            u = seg[k] / ln[k][:, None]
            return verts[k] + (s - cum[k])[:, None] * u, u

        s = (np.arange(M) + 0.5) * ds
        p, t = at(s)
        n = np.stack([t[:, 1], -t[:, 0]], 1)
        nd = int(np.ceil(total / 5e-4))
        sd = (np.arange(nd) + 0.5) * total / nd
        pd, td = at(sd)
        nrm = np.stack([td[:, 1], -td[:, 0]], 1)
        return cls(p, t, n, np.zeros(M), ds, pd, nrm, sd, True)

    @classmethod
    def from_open_curve(cls, xy: np.ndarray, M: int, gap: float) -> "Outline":
        """Open counter-clockwise curve (e.g. the airfoil from the TE on the suction side, round the LE, to the TE on the pressure side) as a smooth spline; ``gap`` = the closing TE segment."""
        xy = np.asarray(xy, float)
        u0 = np.concatenate([[0.0], np.cumsum(np.hypot(*np.diff(xy, axis=0).T))])
        cs = CubicSpline(u0, xy, bc_type="natural")
        ud = np.linspace(0.0, u0[-1], 40 * len(xy))
        sd_fine = np.concatenate([[0.0], np.cumsum(np.hypot(*(cs(ud[1:]) - cs(ud[:-1])).T))])
        total = sd_fine[-1]
        ds = total / M
        s = (np.arange(M) + 0.5) * ds
        u = np.interp(s, sd_fine, ud)
        d1, d2 = cs(u, 1), cs(u, 2)
        sp = np.hypot(d1[:, 0], d1[:, 1])
        t = d1 / sp[:, None]
        n = np.stack([t[:, 1], -t[:, 0]], 1)
        kappa = (d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0]) / sp**3
        nd = int(np.ceil(total / 5e-4))
        sdn = (np.arange(nd) + 0.5) * total / nd
        udn = np.interp(sdn, sd_fine, ud)
        pd, dd = cs(udn), cs(udn, 1)
        dd = dd / np.hypot(dd[:, 0], dd[:, 1])[:, None]
        return cls(cs(u), t, n, kappa, ds, pd, np.stack([dd[:, 1], -dd[:, 0]], 1), sdn, False, nd_gap=gap)

    # --- queries
    def point_at_s(self, s: float) -> np.ndarray:
        return np.array([np.interp(s, self.sd, self.Pd[:, k]) for k in (0, 1)])

    def s_of_nd(self, nd: float) -> float:
        """Arc length from the first sample end for the non-dimensional arc ``nd`` (0 at the TE mid-point of the closed outline, perimeter + TE gap)."""
        g = self.nd_gap or 0.0
        return float(np.clip(nd * (self.perimeter + g) - g / 2.0, 0.0, self.perimeter))

    def nd_of_s(self, s):
        g = self.nd_gap or 0.0
        return (np.asarray(s, float) + g / 2.0) / (self.perimeter + g)

    def nearest_sample(self, point) -> int:
        _, idx = self.tree.query(np.asarray(point, float))
        return int(self.sample_of_dense[idx])


# ---------------------------------------------------------------------------------------------------- webs and results
@dataclass(frozen=True)
class Web:
    """Straight web between the outline points ``a`` and ``b`` (a = the smaller arc); ``plies`` from the LEFT of the a -> b direction to its right, centred on the line."""

    a: tuple
    b: tuple
    plies: list


@dataclass(eq=False)
class Section:
    EA: float = 0.0
    S_c: float = 0.0
    S_h: float = 0.0
    I_cc: float = 0.0
    I_hh: float = 0.0
    I_ch: float = 0.0
    mass: float = 0.0
    M_c: float = 0.0
    M_h: float = 0.0
    # per-sample wall data (included thickness, shear stiffness per length, own torsion / bending integrals) used by torsion and the lumped variant
    T_inc: np.ndarray = field(default=None, repr=False)
    T_nom: np.ndarray = field(default=None, repr=False)
    EAwall: np.ndarray = field(default=None, repr=False)
    RHOwall: np.ndarray = field(default=None, repr=False)
    Gwall: np.ndarray = field(default=None, repr=False)
    D66: np.ndarray = field(default=None, repr=False)
    Bown: np.ndarray = field(default=None, repr=False)
    web_info: list = field(default_factory=list, repr=False)
    area_by_name: dict = field(default_factory=dict)  # included area [m2] per material name (diagnostic: compared with the L3 per-material areas)

    def add(self, w, c, h, e, rho=None):
        """Accumulate points with stiffness weights ``w * e`` (``w`` = area element)."""
        we = w * e
        self.EA += we.sum()
        self.S_c += (we * c).sum()
        self.S_h += (we * h).sum()
        self.I_cc += (we * c * c).sum()
        self.I_hh += (we * h * h).sum()
        self.I_ch += (we * c * h).sum()
        if rho is not None:
            wr = w * rho
            self.mass += wr.sum()
            self.M_c += (wr * c).sum()
            self.M_h += (wr * h).sum()


def _slices(t: float, slice_m: float):
    nsl = max(1, int(np.ceil(t / slice_m - 1e-12)))
    h = t / nsl
    a = (np.arange(nsl)[:, None] * h + h * GAUSS2[None, :]).ravel()
    return a, np.full(a.size, h / 2.0)


def integrate(outline: Outline, stacks, webs, *, truncate: bool = True, trim_webs: bool = True, hoop_free: bool = True,
              slice_m: float = 0.002, web_du: float = 0.001, tol: float = 1e-4) -> Section:
    """Variant (a): every ply at its true depth.  ``stacks[i]`` = ``[(Mat, t), ...]`` outer -> inner at arc sample ``i``."""
    M = outline.M
    cache, ply_mat, ply_sample = {}, [], []
    I_, K_, N_, W_, PL_ = [], [], [], [], []
    for i in range(M):
        n0 = 0.0
        for k, (mat, t) in enumerate(stacks[i]):
            if t <= 0.0:
                continue
            if t not in cache:
                cache[t] = _slices(t, slice_m)
            a, w = cache[t]
            pid = len(ply_mat)
            ply_mat.append((mat, t, i))
            ply_sample.append(i)
            I_.append(np.full(a.size, i))
            PL_.append(np.full(a.size, pid))
            N_.append(n0 + a)
            W_.append(w)
            n0 += t
    sec = Section()
    sec.T_inc, sec.T_nom, sec.EAwall, sec.RHOwall, sec.Gwall, sec.D66, sec.Bown = (np.zeros(M) for _ in range(7))
    for i in range(M):
        sec.T_nom[i] = sum(t for _, t in stacks[i] if t > 0.0)
    nply = len(ply_mat)
    if nply:
        I_, PL_, N_, W_ = (np.concatenate(a) for a in (I_, PL_, N_, W_))
        pts = outline.P[I_] - N_[:, None] * outline.N[I_]
        if truncate:
            d, _ = outline.tree.query(pts)
            keep = d >= N_ - tol
        else:
            keep = np.ones(len(N_), bool)
        t_inc = np.bincount(PL_, weights=W_ * keep, minlength=nply)
        ply_sample = np.asarray(ply_sample)
        starts = np.searchsorted(ply_sample, np.arange(M + 1))
        e_ply, g_ply, rho_ply = np.zeros(nply), np.zeros(nply), np.zeros(nply)
        mod_cache = {}
        for i in range(M):
            lo, hi = starts[i], starts[i + 1]
            if lo == hi:
                continue
            plies = [(ply_mat[p][0], float(t_inc[p])) for p in range(lo, hi)]
            key = (tuple(id(m) for m, _ in plies), tuple(round(t, 10) for _, t in plies), hoop_free)
            if key not in mod_cache:
                act = [(m, t) for m, t in plies if t > 0.0]
                ek = wall_moduli(act, hoop_free) if act else []
                z = -sum(t for _, t in act) / 2.0
                d66 = bown = 0.0
                full = iter(ek)
                emap = []
                for m, t in plies:
                    if t > 0.0:
                        e = next(full)
                        z1 = z + t
                        d66 += m.G12 * (z1**3 - z**3) / 3.0
                        bown += e * (z1**3 - z**3) / 3.0
                        z = z1
                    else:
                        e = 0.0
                    emap.append(e)
                mod_cache[key] = (emap, d66, bown)
            emap, d66, bown = mod_cache[key]
            for j, p in enumerate(range(lo, hi)):
                e_ply[p] = emap[j]
                g_ply[p] = plies[j][0].G12
                rho_ply[p] = plies[j][0].rho
            sec.T_inc[i] = t_inc[lo:hi].sum()
            sec.EAwall[i] = sum(e * t for e, (_, t) in zip(emap, plies))
            sec.RHOwall[i] = sum(plies[j][0].rho * plies[j][1] for j in range(len(plies)))
            sec.Gwall[i] = sum(plies[j][0].G12 * plies[j][1] for j in range(len(plies)))
            sec.D66[i], sec.Bown[i] = d66, bown
        area = W_ * keep * (1.0 - outline.kappa[I_] * N_) * outline.ds
        sec.add(area, pts[:, 0], pts[:, 1], e_ply[PL_], rho_ply[PL_])
        for pid, a_ in enumerate(np.bincount(PL_, weights=area, minlength=nply)):
            nm = ply_mat[pid][0].name
            sec.area_by_name[nm] = sec.area_by_name.get(nm, 0.0) + float(a_)
    # ------------------------------------------------------------------ webs
    for web in webs:
        a, b = np.asarray(web.a, float), np.asarray(web.b, float)
        length = float(np.hypot(*(b - a)))
        u = (b - a) / length
        e_left = np.array([-u[1], u[0]])
        plies = [(m, t) for m, t in web.plies if t > 0.0]
        info = {"length": length, "u": u, "e_left": e_left, "t": sum(t for _, t in plies), "g": sum(m.G12 * t for m, t in plies), "plies": plies}
        if plies:
            ek = wall_moduli(plies, hoop_free)
            tw = info["t"]
            nu = max(int(np.ceil(length / web_du)), 1)
            uc, du = (np.arange(nu) + 0.5) * length / nu, length / nu
            v0, z, d66, bown = tw / 2.0, -tw / 2.0, 0.0, 0.0
            for (m, t), e in zip(plies, ek):
                al, wl = _slices(t, slice_m)
                v = v0 - al
                pts = a[None, :] + uc[:, None, None] * u[None, None, :] + v[None, :, None] * e_left[None, None, :]
                pts = pts.reshape(-1, 2)
                w = np.tile(wl, nu) * du
                if trim_webs:
                    d, idx = outline.tree.query(pts)
                    inside = np.einsum("ij,ij->i", pts - outline.Pd[idx], outline.Nd[idx]) < 0.0
                    keep = inside & (d >= sec.T_inc[outline.sample_of_dense[idx]] - tol)
                    w = w * keep
                sec.add(w, pts[:, 0], pts[:, 1], np.full(len(w), e), np.full(len(w), m.rho))
                sec.area_by_name[m.name] = sec.area_by_name.get(m.name, 0.0) + float(w.sum())
                v0 -= t
                z1 = z + t
                d66 += m.G12 * (z1**3 - z**3) / 3.0
                bown += e * (z1**3 - z**3) / 3.0
                z = z1
            info["d66"], info["bown"], info["e_wall"] = d66, bown, ek
        else:
            info["d66"] = info["bown"] = 0.0
        sec.web_info.append(info)
    return sec


def integrate_lumped(outline: Outline, res: Section, webs, *, own_bending: bool = False, n_line: int = 2000) -> Section:
    """Variant (b): each wall's ``sum E_k t_k`` on its mid-depth line (OML offset by T/2), no through-thickness position; webs run the FULL length between the skin mid-line points at their arcs.

    ``own_bending=True`` adds the wall's own bending ``int E z^2 dz`` (what a shell's D carries), projected on the wall normal.
    """
    sec = Section()
    q = outline.P - (res.T_inc / 2.0)[:, None] * outline.N
    w = (1.0 - outline.kappa * res.T_inc / 2.0) * outline.ds
    sec.add(w, q[:, 0], q[:, 1], res.EAwall, res.RHOwall)  # w = length element of the mid-line, e = sum E t per length, rho = sum rho t per length
    if own_bending:
        b = res.Bown * w
        sec.I_cc += (b * outline.N[:, 0] ** 2).sum()
        sec.I_hh += (b * outline.N[:, 1] ** 2).sum()
        sec.I_ch += (b * outline.N[:, 0] * outline.N[:, 1]).sum()
    for web, info in zip(webs, res.web_info):
        if not info["plies"]:
            continue
        qa = q[outline.nearest_sample(web.a)]
        qb = q[outline.nearest_sample(web.b)]
        length = float(np.hypot(*(qb - qa)))
        s = (np.arange(n_line) + 0.5) / n_line
        pts = qa[None, :] + s[:, None] * (qb - qa)[None, :]
        dw = np.full(n_line, length / n_line)
        ea_line = sum(e * t for e, (_, t) in zip(info["e_wall"], info["plies"]))
        rho_line = sum(m.rho * t for m, t in info["plies"])
        sec.add(dw, pts[:, 0], pts[:, 1], np.full(n_line, ea_line), np.full(n_line, rho_line))
        if own_bending:
            u = (qb - qa) / length
            nrm = np.array([-u[1], u[0]])
            bw = info["bown"] * length
            sec.I_cc += bw * nrm[0] ** 2
            sec.I_hh += bw * nrm[1] ** 2
            sec.I_ch += bw * nrm[0] * nrm[1]
    return sec


# ---------------------------------------------------------------------------------------------------- bending reduction
def reduce_bending(EA, S_c, S_h, I_cc, I_hh, I_ch) -> dict:
    """The table definitions of the 3x3 axial-bending block: elastic-centre offset (c, h), Schur block at the elastic centre, principal values (lo = flap, hi = edge) and the angle of the ``hi`` axis from the chord."""
    off = np.array([S_c / EA, S_h / EA])
    blk = np.array([[I_cc - S_c**2 / EA, I_ch - S_c * S_h / EA], [I_ch - S_c * S_h / EA, I_hh - S_h**2 / EA]])
    lam, vec = np.linalg.eigh(blk)
    ang = float(np.degrees(np.arctan2(vec[1, 1], vec[0, 1])))
    ang = (ang + 90.0) % 180.0 - 90.0
    return {"offset": off, "lo": float(lam[0]), "hi": float(lam[1]), "angle_deg": ang, "block": blk}


# ---------------------------------------------------------------------------------------------------- torsion
@dataclass
class Torsion:
    gj_closed: float
    gj_open: float
    q: list
    areas: list
    compliance: list

    @property
    def gj(self) -> float:
        return self.gj_closed + self.gj_open


def _crossing(outline: Outline, q: np.ndarray, a, e_left, near: int, window: int = 80):
    """Index j and point where the mid-line ``q`` crosses the web line through ``a`` with left normal ``e_left``, nearest to sample ``near`` (fallback: the sample itself)."""
    lo, hi = max(near - window, 0), min(near + window, outline.M - 2)
    f = (q[lo : hi + 2] - np.asarray(a)[None, :]) @ e_left
    sgn = np.nonzero(f[:-1] * f[1:] <= 0.0)[0]
    if len(sgn) == 0:
        return near, q[near]
    j = int(sgn[np.argmin(np.abs(sgn + lo - near))])
    lam = f[j] / (f[j] - f[j + 1]) if f[j] != f[j + 1] else 0.0
    jj = lo + j
    return jj, q[jj] + lam * (q[jj + 1] - q[jj])


def _shoelace(poly: np.ndarray) -> float:
    x, y = poly[:, 0], poly[:, 1]
    return 0.5 * float(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y))


def torsion(outline: Outline, res: Section, webs, *, te_open: bool = False) -> Torsion:
    """Multi-cell Bredt-Batho on the wall mid-lines (nested webs: LE cell, middle cells, TE cell) + the walls' own St-Venant ``4 D66`` per length.

    Mid-line samples whose stack was truncated by the nearest-wall rule (TE wedge, sharp corners of a synthetic polygon) are NOT part of the flow path: the path is closed there by the straight chord
    between the neighbouring full-thickness samples, weighted with the shear stiffness of the wall it leaves, so a mitre is not weighted by its truncated thickness.
    ``te_open=True`` (sensitivity): the last cell (the TE cell, whose closing is a straight chord across the open TE in the default) carries no flow, i.e. the TE is an open slit.
    """
    M = outline.M
    q = outline.P - (res.T_inc / 2.0)[:, None] * outline.N
    dsm = (1.0 - outline.kappa * res.T_inc / 2.0) * outline.ds
    valid = (res.T_inc >= res.T_nom - 1e-9) & (res.Gwall > 0)
    g = np.where(res.Gwall > 0, res.Gwall, np.inf)
    comp = dsm / g

    def path(idx: np.ndarray, close_to: np.ndarray | None = None):
        """Vertices and compliance of the flow path through the full-thickness samples ``idx`` (ascending); gaps and the optional closing chord enter by chord length / g."""
        idx = idx[valid[idx]]
        if len(idx) == 0:
            return np.zeros((0, 2)), 0.0
        c = float(comp[idx].sum())
        gap = np.nonzero(np.diff(idx) > 1)[0]
        for k in gap:
            c += float(np.hypot(*(q[idx[k + 1]] - q[idx[k]]))) / (0.5 * (g[idx[k]] + g[idx[k + 1]]))
        return q[idx], c

    open_term = float(np.sum(4.0 * res.D66[valid] * dsm[valid]))
    live = [(w, inf) for w, inf in zip(webs, res.web_info) if inf["plies"]]
    cross = []
    for w, inf in live:
        ja, xa = _crossing(outline, q, w.a, inf["e_left"], outline.nearest_sample(w.a))
        jb, xb = _crossing(outline, q, w.a, inf["e_left"], outline.nearest_sample(w.b))
        lw = float(np.hypot(*(xb - xa)))
        cross.append({"ja": ja, "jb": jb, "xa": xa, "xb": xb, "len": lw, "c": lw / inf["g"]})
        open_term += 4.0 * inf["d66"] * lw

    if not live:
        idx = np.arange(M)
        v, c_sk = path(idx)
        c_sk += float(np.hypot(*(v[0] - v[-1]))) / float(g[idx[valid][0]])
        area = abs(_shoelace(v))
        return Torsion(4.0 * area**2 / c_sk, open_term, [2.0 * area / c_sk], [area], [c_sk])
    cross.sort(key=lambda d: -d["ja"])  # LE-most (largest arc on the suction side) first
    n = len(cross)
    cells = []
    for k in range(n + 1):
        if k == 0:  # LE cell: from web 0 on the suction side round the LE to web 0 on the pressure side
            v, c = path(np.arange(cross[0]["ja"] + 1, cross[0]["jb"] + 1))
            verts = [cross[0]["xa"], *v, cross[0]["xb"]]
        elif k < n:
            v1, c1 = path(np.arange(cross[k]["ja"] + 1, cross[k - 1]["ja"] + 1))
            v2, c2 = path(np.arange(cross[k - 1]["jb"] + 1, cross[k]["jb"] + 1))
            verts = [cross[k]["xa"], *v1, cross[k - 1]["xa"], cross[k - 1]["xb"], *v2, cross[k]["xb"]]
            c = c1 + c2
        else:  # TE cell: the TE closing chord joins the pressure-side end to the suction-side start
            last = cross[n - 1]
            v1, c1 = path(np.arange(0, last["ja"] + 1))
            v2, c2 = path(np.arange(last["jb"] + 1, M))
            verts = [*v1, last["xa"], last["xb"], *v2]
            c = c1 + c2
            if len(v1) and len(v2):
                c += float(np.hypot(*(v2[-1] - v1[0]))) / float(0.5 * (g[np.nonzero(valid)[0][0]] + g[np.nonzero(valid)[0][-1]]))
        cells.append((np.array(verts), c))
    areas = [abs(_shoelace(v)) for v, _ in cells]
    A = np.zeros((n + 1, n + 1))
    for k in range(n + 1):
        A[k, k] += cells[k][1]
    for j in range(n):  # web j separates cell j (LE side) and cell j + 1
        c = cross[j]["c"]
        for a_, b_ in ((j, j + 1), (j + 1, j)):
            A[a_, a_] += c
            A[a_, b_] -= c
    if te_open:
        qv = np.append(np.linalg.solve(A[:n, :n], 2.0 * np.array(areas[:n])), 0.0)
    else:
        qv = np.linalg.solve(A, 2.0 * np.array(areas))
    return Torsion(float(2.0 * np.dot(qv, areas)), open_term, qv.tolist(), areas, [c for _, c in cells])
