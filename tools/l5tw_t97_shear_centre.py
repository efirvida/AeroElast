"""L5 T97 (logs/l5_twoway/t97/README.md): the shear centre of a thin-walled multi-cell section from a shear-flow solution (Jourawski / Bredt-Batho), independent of the shell, SONATA and the deck.

Model.  The section is a planar graph of wall lines.  Every wall element has an axial stiffness weight ``ea = E t ds`` (at the point where its stiffness acts), a shear compliance
``comp = ds / (G t)`` (``G t`` = the membrane shear stiffness A66 of the wall; every ply of the yaml is 0 deg, so there is no shear-extension coupling) and a chord vector ``d`` (the
direction the shear flow carries force).  For a transverse force ``F = (F_c, F_h)`` the Euler-Bernoulli strain gradient ``(alpha', beta') = B^-1 F`` (B: modulus-weighted second moments about
the elastic centre) gives the wall source ``dq/ds = - E t (alpha' c~ + beta' h~)``; the flows are fixed by the balance of the flows at every node and by the vanishing of the twist rate
(``sum q comp = 0`` around every independent cycle).  The point where F must act so that its moment equals the moment of the wall flows is the shear centre: ``c_sc = M_O(F_h = 1)``,
``h_sc = - M_O(F_c = 1)``, ``M_O = sum q (c d_h - h d_c)``.  Warping restraint, shear lag, section distortion and the through-thickness shear of sandwich panels are not in the model.

Coordinates are those of ``l5tw_t79_yaml``: ``c`` chordwise (LE -> TE), ``h`` thickness (suction side positive), origin on the reference axis.  Pure numpy; the section geometry and the layup come from
``l5tw_t79_section`` (``integrate``, ``Outline``, ``Web``) and ``l5tw_t79_yaml`` (the yaml station), called, not copied.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

import l5tw_t79_section as S

TIE = 1e-12  # float slack on the inclusive comparisons of the decision rule


# ---------------------------------------------------------------------------------------------------- the network and its solver
@dataclass
class Branch:
    """Ordered wall elements from node ``u`` to node ``v``: chord vectors ``d`` (n, 2), the points where the axial stiffness acts (``pos``) and where the shear flow acts (``posq``), ``ea = E t ds``, ``comp = ds / (G t)``."""

    u: int
    v: int
    d: np.ndarray
    pos: np.ndarray
    posq: np.ndarray
    ea: np.ndarray
    comp: np.ndarray

    def __post_init__(self):
        self.d, self.pos, self.posq = (np.asarray(a, float).reshape(-1, 2) for a in (self.d, self.pos, self.posq))
        self.ea, self.comp = (np.asarray(a, float).ravel() for a in (self.ea, self.comp))
        n = len(self.ea)
        if not (len(self.d) == len(self.pos) == len(self.posq) == len(self.comp) == n):
            raise ValueError("branch arrays have different lengths")


@dataclass
class Network:
    n_nodes: int
    branches: list


@dataclass
class Solution:
    c_sc: float
    h_sc: float
    EA: float
    ec: np.ndarray
    B: np.ndarray
    n_cells: int
    checks: dict = field(default_factory=dict)
    flows: dict = field(default_factory=dict)


def polyline_branch(points, ea_per_length, gt_per_length, n_per_segment: int, u: int, v: int) -> Branch:
    """A branch along the polyline ``points`` (k, 2); segment i has ``E t`` = ``ea_per_length[i]`` and ``G t`` = ``gt_per_length[i]`` and is split into ``n_per_segment`` elements."""
    pts = np.asarray(points, float)
    d, pos, ea, comp = [], [], [], []
    for i in range(len(pts) - 1):
        seg = pts[i + 1] - pts[i]
        length = float(np.hypot(*seg))
        for j in range(n_per_segment):
            d.append(seg / n_per_segment)
            pos.append(pts[i] + seg * (j + 0.5) / n_per_segment)
            ea.append(ea_per_length[i] * length / n_per_segment)
            comp.append(length / n_per_segment / gt_per_length[i])
    pos = np.array(pos)
    return Branch(u, v, np.array(d), pos, pos.copy(), np.array(ea), np.array(comp))


def _tree_paths(net: Network):
    """Signed incidence vector P[node] of the tree path node -> root (+1 along a branch, -1 against it), and the list of non-tree branches (BFS from node 0)."""
    nb = len(net.branches)
    adj = [[] for _ in range(net.n_nodes)]
    for i, b in enumerate(net.branches):
        adj[b.u].append((i, b.v, +1.0))  # moving u -> v goes along the branch
        adj[b.v].append((i, b.u, -1.0))
    P = {0: np.zeros(nb)}
    in_tree = set()
    queue = [0]
    while queue:
        n = queue.pop(0)
        for i, m, sgn in adj[n]:
            if m not in P:
                # walking from m to the root: m -> n is the reverse of the step n -> m
                P[m] = P[n].copy()
                P[m][i] += -sgn
                in_tree.add(i)
                queue.append(m)
    if len(P) != net.n_nodes:
        raise ValueError("the network is not connected")
    chords = [i for i in range(nb) if i not in in_tree]
    return P, chords


def solve(net: Network) -> Solution:
    """Shear centre of the network (see the module docstring).  ``Solution.checks`` holds the identities that must be ~0: force (flows reproduce the unit force), node and cycle residuals, total source."""
    br = net.branches
    nb = len(br)
    P, chords = _tree_paths(net)
    ea = np.concatenate([b.ea for b in br])
    pos = np.concatenate([b.pos for b in br])
    EA = float(ea.sum())
    ec = (ea[:, None] * pos).sum(0) / EA
    rel = pos - ec
    B = (ea[:, None] * rel).T @ rel
    ccomp = np.array([b.comp.sum() for b in br])
    offs = np.cumsum([0] + [len(b.ea) for b in br])

    # linear system A Q = rhs (Q = flow at the start of every branch): nodes 0 .. V-2 then one row per independent cycle
    n_rows = (net.n_nodes - 1) + len(chords)
    if n_rows != nb:
        raise ValueError(f"network is not a connected graph ({n_rows} equations for {nb} unknowns)")
    A = np.zeros((nb, nb))
    for i, b in enumerate(br):
        if b.v < net.n_nodes - 1:
            A[b.v, i] += 1.0
        if b.u < net.n_nodes - 1:
            A[b.u, i] -= 1.0
    sigma = []
    for r, ci in enumerate(chords):
        vec = np.zeros(nb)
        vec[ci] = 1.0
        vec += P[br[ci].v] - P[br[ci].u]
        sigma.append(vec)
        A[net.n_nodes - 1 + r] = vec * ccomp
    sigma = np.array(sigma).reshape(len(chords), nb)
    rown = np.maximum(np.abs(A).max(axis=1), 1e-300)  # rows of very different magnitude (node rows O(1), cycle rows ~ compliance): scaled so that the pivoting is meaningful
    A = A / rown[:, None]

    out = {"c_sc": None, "h_sc": None}
    chk = {"force": 0.0, "node": 0.0, "cycle": 0.0, "source": 0.0}
    flows = {}
    for name, load in (("Fc", np.array([1.0, 0.0])), ("Fh", np.array([0.0, 1.0]))):
        ab = np.linalg.solve(B, load)
        src = ea * (rel @ ab)
        rhs = np.zeros(nb)
        cum_k, ssum = [], np.zeros(nb)
        for i in range(nb):
            s = src[offs[i] : offs[i + 1]]
            cs = np.cumsum(s) - 0.5 * s  # source accumulated up to the middle of every element
            cum_k.append(cs)
            ssum[i] = s.sum()
        for i, b in enumerate(br):
            if b.v < net.n_nodes - 1:
                rhs[b.v] += ssum[i]
        pc = np.array([float((cum_k[i] * br[i].comp).sum()) for i in range(nb)])
        for r in range(len(chords)):
            rhs[net.n_nodes - 1 + r] = float(sigma[r] @ pc)
        Q = np.linalg.solve(A, rhs / rown)
        q = [Q[i] - cum_k[i] for i in range(nb)]
        force = np.zeros(2)
        moment = 0.0
        for i, b in enumerate(br):
            force += (q[i][:, None] * b.d).sum(0)
            moment += float((q[i] * (b.posq[:, 0] * b.d[:, 1] - b.posq[:, 1] * b.d[:, 0])).sum())
        out["h_sc" if name == "Fc" else "c_sc"] = -moment if name == "Fc" else moment
        scale = max(max(float(np.abs(x).max()) for x in q), 1e-300)
        node_res = np.zeros(net.n_nodes)
        for i, b in enumerate(br):
            node_res[b.v] += Q[i] - ssum[i]
            node_res[b.u] -= Q[i]
        cyc = [abs(float(sigma[r] @ np.array([float((q[i] * br[i].comp).sum()) for i in range(nb)]))) for r in range(len(chords))]
        cyc_scale = [float(np.abs(sigma[r]) @ np.array([float((np.abs(q[i]) * br[i].comp).sum()) for i in range(nb)])) for r in range(len(chords))]
        chk["force"] = max(chk["force"], float(np.abs(force - load).max()))
        chk["node"] = max(chk["node"], float(np.abs(node_res).max()) / scale)
        chk["cycle"] = max([chk["cycle"]] + [c / max(s_, 1e-300) for c, s_ in zip(cyc, cyc_scale, strict=True)])
        chk["source"] = max(chk["source"], abs(float(src.sum())) / max(float(np.abs(src).sum()), 1e-300))
        flows[name] = q
    return Solution(float(out["c_sc"]), float(out["h_sc"]), EA, ec, B, len(chords), chk, flows)


# ---------------------------------------------------------------------------------------------------- the adapter: one yaml / synthetic section -> network
def wall_depths(stacks, res: S.Section, hoop_free: bool = True):
    """E-weighted and G-weighted depth (from the OML, along the inward normal) of every full-thickness wall sample; truncated samples keep their mid-depth (README section 1)."""
    M = len(stacks)
    zE, zG = res.T_inc / 2.0, res.T_inc / 2.0
    zE, zG = zE.copy(), zG.copy()
    cache = {}
    for i in range(M):
        if res.T_inc[i] < res.T_nom[i] - 1e-9 or res.Gwall[i] <= 0.0:
            continue
        plies = [(m, t) for m, t in stacks[i] if t > 0.0]
        key = (tuple(id(m) for m, _ in plies), tuple(t for _, t in plies))
        if key not in cache:
            ek = S.wall_moduli(plies, hoop_free)
            z, num_e, num_g, den_e, den_g = 0.0, 0.0, 0.0, 0.0, 0.0
            for (m, t), e in zip(plies, ek, strict=True):
                mid = z + t / 2.0
                num_e += e * t * mid
                den_e += e * t
                num_g += m.G12 * t * mid
                den_g += m.G12 * t
                z += t
            cache[key] = (num_e / den_e if den_e > 0 else z / 2.0, num_g / den_g if den_g > 0 else z / 2.0)
        zE[i], zG[i] = cache[key]
    return zE, zG


def network_from_section(outline: S.Outline, res: S.Section, webs, *, te: str = "chord", bridge: str = "neighbour", place: str = "mid", stacks=None,
                         te_scale: float = 1.0, hoop_free: bool = True, n_web: int = 400) -> Network:
    """The wall network of an integrated section (README section 1).

    Skin sample ``i`` is a wall element on the mid-depth line of its included stack (cell boundaries = midpoints of consecutive mid-line points, so that every branch closes exactly against its
    nodes); webs run between the boundary nodes at their mid-line crossings.  ``te``: ``"chord"`` closes the outline across the TE gap with the mean A66 of the two end walls (x ``te_scale``),
    ``"open"`` leaves a slit.  ``bridge``: truncated samples (box corners, TE wedge) get the A66 of their nearest full-thickness neighbours (``"neighbour"``) or no compliance (``"zero"``).
    ``place``: ``"mid"`` everything on the mid-depth line; ``"ecentroid"`` the stiffness of full samples at their E-weighted depth; ``"gcentroid"`` the shear-flow line at the G-weighted depth.
    """
    M = outline.M
    t_inc = res.T_inc
    q_mid = outline.P - (t_inc / 2.0)[:, None] * outline.N
    dsm = (1.0 - outline.kappa * t_inc / 2.0) * outline.ds
    src_pos, flow_pos = q_mid, q_mid
    if place in ("ecentroid", "gcentroid"):
        if stacks is None:
            raise ValueError("place='ecentroid' / 'gcentroid' needs the stacks")
        zE, zG = wall_depths(stacks, res, hoop_free)
        if place == "ecentroid":
            src_pos = outline.P - zE[:, None] * outline.N
        else:
            flow_pos = outline.P - zG[:, None] * outline.N
    elif place != "mid":
        raise ValueError(f"unknown place {place!r}")
    bnd = np.empty((M + 1, 2))
    bnd[1:M] = 0.5 * (q_mid[:-1] + q_mid[1:])
    bnd[0] = q_mid[0] - 0.5 * (q_mid[1] - q_mid[0])
    bnd[M] = q_mid[-1] + 0.5 * (q_mid[-1] - q_mid[-2])
    d_all = bnd[1:] - bnd[:-1]
    ea_all = res.EAwall * dsm

    g = res.Gwall
    valid = (t_inc >= res.T_nom - 1e-9) & (g > 0.0)
    if not valid.any():
        raise ValueError("no full-thickness wall sample")
    idx = np.arange(M)
    left = np.maximum.accumulate(np.where(valid, idx, -1))
    right = np.minimum.accumulate(np.where(valid, idx, M)[::-1])[::-1]
    gl, gr = np.where(left >= 0, g[np.clip(left, 0, M - 1)], np.nan), np.where(right < M, g[np.clip(right, 0, M - 1)], np.nan)
    g_nb = np.nanmean(np.stack([gl, gr]), axis=0)
    if bridge == "neighbour":
        comp_all = np.where(valid, dsm / np.where(g > 0, g, 1.0), dsm / g_nb)
    elif bridge == "zero":
        comp_all = np.where(valid, dsm / np.where(g > 0, g, 1.0), 0.0)
    else:
        raise ValueError(f"unknown bridge {bridge!r}")

    live = [(w, inf) for w, inf in zip(webs, res.web_info, strict=True) if inf["plies"]]
    cross = []
    for w, inf in live:
        ja, _ = S._crossing(outline, q_mid, w.a, inf["e_left"], outline.nearest_sample(w.a))
        jb, _ = S._crossing(outline, q_mid, w.a, inf["e_left"], outline.nearest_sample(w.b))
        cross.append((ja + 1, jb + 1, w, inf))
    cross.sort(key=lambda x: x[0])  # TE-most web first on the suction side
    n = len(cross)
    ia = [c[0] for c in cross]
    ib = [c[1] for c in cross]
    if n and (any(a1 >= a2 for a1, a2 in zip(ia[:-1], ia[1:], strict=True)) or any(b1 <= b2 for b1, b2 in zip(ib[:-1], ib[1:], strict=True)) or ia[-1] >= ib[-1]):
        raise ValueError("webs are not nested between the suction and the pressure side")
    cuts = [0, *ia, *ib[::-1], M]
    node_s = {k: 1 + k for k in range(n)}
    node_p = {k: n + 1 + k for k in range(n)}
    chain = [0, *[node_s[k] for k in range(n)], *[node_p[k] for k in range(n - 1, -1, -1)], 2 * n + 1]  # TE start, suction junctions (TE-most first), pressure junctions (LE-most first), TE end
    branches = []
    for u, v, lo, hi in zip(chain[:-1], chain[1:], cuts[:-1], cuts[1:], strict=True):
        sl = slice(lo, hi)
        branches.append(Branch(u, v, d_all[sl], src_pos[sl], flow_pos[sl], ea_all[sl], comp_all[sl]))
    for k, (a_, b_, _w, inf) in enumerate(cross):
        pa, pb = bnd[a_], bnd[b_]
        length = float(np.hypot(*(pb - pa)))
        ea_line = sum(e * t for e, (_, t) in zip(inf["e_wall"], inf["plies"], strict=True))
        t_ = (np.arange(n_web) + 0.5) / n_web
        pos = pa[None, :] + t_[:, None] * (pb - pa)[None, :]
        branches.append(Branch(node_s[k], node_p[k], np.tile((pb - pa) / n_web, (n_web, 1)), pos, pos.copy(), np.full(n_web, ea_line * length / n_web), np.full(n_web, length / n_web / inf["g"])))
    if te == "chord":
        iv = np.nonzero(valid)[0]
        g_avg = 0.5 * (g[iv[0]] + g[iv[-1]]) * te_scale
        vec = bnd[0] - bnd[M]
        mid = 0.5 * (bnd[0] + bnd[M])
        branches.append(Branch(2 * n + 1, 0, vec[None, :], mid[None, :], mid[None, :], np.zeros(1), np.array([float(np.hypot(*vec)) / g_avg])))
    elif te != "open":
        raise ValueError(f"unknown te {te!r}")
    return Network(2 * n + 2, branches)


# ---------------------------------------------------------------------------------------------------- the 6x6 side (README section 2)
def shear_centre_from_6x6(K: np.ndarray) -> tuple[float, float]:
    """(c_sc, h_sc) of a BeamDyn 6x6 (index 0 / 1 = shear x / y, 5 = torsion; y = c, x = -h): zero twist rate for a transverse force at the shear centre, c_sc = C61 / C66, h_sc = C62 / C66 with C = K^-1."""
    C = np.linalg.inv(np.asarray(K, float))
    return float(C[5, 0] / C[5, 5]), float(C[5, 1] / C[5, 5])


def stiffness_offsets(K: np.ndarray) -> tuple[float, float]:
    """T96's offsets e16 = K16 / K11, e26 = K26 / K22 (equal to -c_sc, -h_sc when K12 = 0)."""
    K = np.asarray(K, float)
    return float(K[0, 5] / K[0, 0]), float(K[1, 5] / K[1, 1])


# ---------------------------------------------------------------------------------------------------- the decision rule (README section 7)
SONATA, SHELL, NEITHER, UNDECIDED = "SONATA-0R SUPPORTED", "shell SUPPORTED", "NEITHER", "NOT DECIDED"


def classify_station(c_tw: float, c_S: float, c_sh: float, eps: float) -> str:
    """Delta = |c_S - c_sh| <= 2 eps: NOT DECIDED; else the model within eps of the thin-wall value is supported, none: NEITHER."""
    if abs(c_S - c_sh) <= 2.0 * eps + TIE:
        return UNDECIDED
    if abs(c_tw - c_S) <= eps + TIE:
        return SONATA
    if abs(c_tw - c_sh) <= eps + TIE:
        return SHELL
    return NEITHER


def classify_band(classes: list[str]) -> str:
    """A class holds for the band if it is the station class at >= two thirds of the stations and no station supports the opposite model; NEITHER is vetoed by a station that supports either model; otherwise NOT DECIDED."""
    n = len(classes)
    for x, veto in ((SONATA, {SHELL}), (SHELL, {SONATA}), (NEITHER, {SONATA, SHELL})):
        if 3 * sum(c == x for c in classes) >= 2 * n and not (veto & set(classes)):
            return x
    return UNDECIDED
