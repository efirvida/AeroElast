"""T75 / S51: thickness-scaling isolating variant, shared definitions (no change under src/ or tests/).

The scaling is applied in the TOOL, to the data both models are fed from:
  * the shell: ``tests.support.v2_blade.load_raw`` is wrapped, the raw arrays (layup table, material table, per-element mid-surface
    offset) are rewritten on a COPY (the process memo / disk cache of the mesh stay untouched);
  * the solid: ``l7q_geom.Lev`` is wrapped, so that every level the loft evaluates carries the scaled ply thicknesses and materials.

Scaling s (0 < s <= 1) of a laminate: every ply thickness x s (OML fixed, plies stacked inward as before, so the laminate mid-line moves
toward the OML), and every ply IN-PLANE stiffness x 1/s: E1, E2 and G12 / s; E3, G13, G23 and every Poisson ratio unchanged.  The membrane
stiffness A = sum Q h of every laminate is therefore invariant, hence the GJ and EI of a thin-walled section (to the change of the enclosed
area / wall radius, which both models share); the bending stiffness D = Q h^3 / 12 goes as s^2 and the transverse shear rigidity G13 h as s, i.e.
the shear / bending / offset effects of a thick wall shrink while the membrane does not move.  Isotropic plies (gelcoat, foam) are expressed as
orthotropic with the same rule (E, E, E / G, G, G -> E/s, E/s, E / G/s, G, G).  The TE adhesive of the solid (not a ply: the filler of the gap
between the two TE stacks) is NOT scaled.

Modes: ``all`` (every laminate, webs included; S51 s in {1, 0.5, 0.25}) and ``caps`` (variant C: only the spar-cap laminates, i.e. the
skin laminates that contain the ``CarbonUD`` ply; webs and every other laminate untouched).

    --scale s --scale-mode all|caps     (accepted by tools/l7s_loft.py and tools/l7s_shellcomp.py)
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

CFG = {"s": 1.0, "mode": "all"}
CAP_PLY = "CarbonUD"  # the spar-cap ply of the official yaml (cells 4-6 and 11-13 of the z 62-90 sections)
MODES = ("all", "caps")


def add_args(ap: argparse.ArgumentParser) -> None:
    ap.add_argument("--scale", type=float, default=1.0)
    ap.add_argument("--scale-mode", default="all", choices=MODES)


def parse_and_strip(argv):
    """Consume --scale / --scale-mode from argv, set CFG, return the remaining argv (for the l7q tool's own parser)."""
    ap = argparse.ArgumentParser(add_help=False)
    add_args(ap)
    known, rest = ap.parse_known_args(argv)
    assert 0.0 < known.scale <= 1.0, "scale must be in (0, 1]"
    CFG.update(s=float(known.scale), mode=known.scale_mode)
    return rest


def tag(s=None, mode=None):
    s = CFG["s"] if s is None else s
    mode = CFG["mode"] if mode is None else mode
    return ("C" if mode == "caps" else "s") + f"{s:g}".replace(".", "p")


def suffix(s):
    return f"__x{1.0 / s:g}"


def laminate_scaled(mats, mode):
    """Does this laminate (list of ply material names) take the scaling?"""
    return mode == "all" or CAP_PLY in mats


# ------------------------------------------------------------------------------------------------ materials
def scale_solid_props(p, s):
    """Prov.mprop dict -> orthotropic dict with E1, E2, G12 divided by s (E3, G13, G23, nu unchanged)."""
    E, nu, G = p["E"], p["nu"], p["G"]
    if np.ndim(E) == 0:
        return {"E": (E / s, E / s, E), "nu": (nu, nu, nu), "G": (G / s, G, G)}
    return {"E": (E[0] / s, E[1] / s, E[2]), "nu": tuple(nu), "G": (G[0] / s, G[1], G[2])}


def scale_table_material(m, s):
    """Entry of the raw ``tables['materials']`` ({E, nu, G, rho}; scalars for isotropic) -> orthotropic, in-plane stiffness / s."""
    E, nu, G = m["E"], m["nu"], m["G"]
    if not isinstance(E, list):
        G = float(G) if G is not None else E / (2.0 * (1.0 + nu))
        return {"E": [E / s, E / s, E], "nu": [nu, nu, nu], "G": [G / s, G, G], "rho": m["rho"]}
    G = list(G) if G is not None else [E[0] / (2 * (1 + nu[0])), E[1] / (2 * (1 + nu[1])), E[2] / (2 * (1 + nu[2]))]
    return {"E": [E[0] / s, E[1] / s, E[2]], "nu": list(nu), "G": [G[0] / s, G[1], G[2]], "rho": m["rho"]}


# ------------------------------------------------------------------------------------------------ shell: raw arrays
def plane_stress_Q(m):
    """Reduced in-plane stiffness (Q11, Q22, Q12, Q66) of a table material (E1, E2, nu12, G12)."""
    if isinstance(m["E"], list):
        E1, E2, nu12 = m["E"][0], m["E"][1], m["nu"][0]
        G12 = m["G"][0] if m["G"] is not None else E1 / (2 * (1 + nu12))
    else:
        E1 = E2 = m["E"]
        nu12 = m["nu"]
        G12 = m["G"] if m["G"] is not None else E1 / (2 * (1 + nu12))
    nu21 = nu12 * E2 / E1
    d = 1.0 - nu12 * nu21
    return E1 / d, E2 / d, nu12 * E2 / d, G12


def shear13(m):
    """Transverse shear modulus G13 of a table material (isotropic: E / 2(1 + nu))."""
    if isinstance(m["E"], list):
        return m["G"][1] if m["G"] is not None else m["E"][0] / (2 * (1 + m["nu"][1]))
    return m["G"] if m["G"] is not None else m["E"] / (2 * (1 + m["nu"]))


def laminate_matrices(layers, mats):
    """(A (N/m, Voigt 11 22 12 66), D, shear rigidity sum G13 t, h) of a 0-degree stack centred on its mid-plane."""
    h = sum(t for _, t, _ in layers)
    A = np.zeros(4)
    D = np.zeros(4)
    S = 0.0
    z = -0.5 * h
    for name, t, _ang in layers:
        m = mats[name]
        q = np.array(plane_stress_Q(m))
        A += q * t
        D += q * ((z + t) ** 3 - z**3) / 3.0
        S += shear13(m) * t
        z += t
    return A, D, S, h


def scale_raw(raw, s, mode):
    """A scaled COPY of the cached raw arrays of the v2 mesh (shell side).  Returns (new raw, report dict).  s = 1 returns the arrays unchanged."""
    if s == 1.0:
        return raw, {"s": 1.0, "mode": mode, "identity": True}
    tables = json.loads(bytes(raw["tables_json"]).decode())
    h_lay = np.array([sum(t for _, t, _ in layers) for layers in tables["layups"]])
    mats0 = tables["materials"]
    new_mats = dict(mats0)
    new_layups, ratio, flags = [], [], []
    A_dev = 0.0
    D_ratio, S_ratio, h_ratio = [], [], []
    for layers in tables["layups"]:
        names = [n for n, _, _ in layers]
        sc = laminate_scaled(names, mode)
        flags.append(sc)
        if not sc:
            new_layups.append(layers)
            ratio.append(1.0)
            continue
        nl = []
        for n, t, ang in layers:
            nn = n + suffix(s)
            if nn not in new_mats:
                new_mats[nn] = scale_table_material(mats0[n], s)
            nl.append([nn, round(t * s, 14), ang])
        new_layups.append(nl)
        ratio.append(sum(t for _, t, _ in nl) / sum(t for _, t, _ in layers))
        A0, D0, S0, h0 = laminate_matrices(layers, mats0)
        A1, D1, S1, h1 = laminate_matrices(nl, new_mats)
        A_dev = max(A_dev, float(np.abs(A1 / A0 - 1.0).max()))
        D_ratio.append(float((D1[:3] / D0[:3]).mean()))
        S_ratio.append(S1 / S0)
        h_ratio.append(h1 / h0)
    tables = {**tables, "layups": new_layups, "materials": new_mats}
    ratio = np.array(ratio)
    out = dict(raw)
    out["tables_json"] = np.frombuffer(json.dumps(tables).encode(), dtype=np.uint8)
    lid = np.asarray(raw["layup_id"])
    out["offsets"] = np.asarray(raw["offsets"], float) * ratio[lid]
    out["key"] = f"{raw['key']}-l7s-{tag(s, mode)}"
    # the offset is -h/2 of the stack (OML reference): check on the original arrays, skin elements
    h_el = h_lay[lid]
    skin = np.asarray(raw["surfaces"]) == "skin"
    off_dev = float(np.abs(np.asarray(raw["offsets"], float)[skin] + 0.5 * h_el[skin]).max())
    rep = {"s": s, "mode": mode, "identity": False, "n_layups": len(flags), "n_layups_scaled": int(sum(flags)), "A_max_rel_dev": A_dev,
           "D_ratio_range": [min(D_ratio), max(D_ratio)] if D_ratio else None, "S_ratio_range": [min(S_ratio), max(S_ratio)] if S_ratio else None,
           "h_ratio_range": [min(h_ratio), max(h_ratio)] if h_ratio else None, "offset_vs_minus_h_half_max_abs_m": off_dev,
           "n_elem_scaled": int(np.isin(lid, np.flatnonzero(flags)).sum()), "n_elem": int(len(lid))}
    return out, rep


def install_shell_patch():
    """Wrap ``tests.support.v2_blade.load_raw`` (the loader ``build_v2_blade`` calls) so every mesh built in this process is the scaled one."""
    import tests.support.v2_blade as VB

    orig = VB.load_raw
    state = {"reports": []}

    def wrapped(*a, **kw):
        raw = orig(*a, **kw)
        new, rep = scale_raw(raw, CFG["s"], CFG["mode"])
        rep["original_key"] = str(raw["key"])
        rep["scaled_key"] = str(new["key"])
        state["reports"].append(rep)
        return new

    VB.load_raw = wrapped
    return state


# ------------------------------------------------------------------------------------------------ solid: Lev
def install_solid_patch():
    """Wrap ``l7q_geom.Lev.__init__``: after the yaml section at a level is read, scale the thickness / material of the selected laminates (skin cells and, in mode ``all``, web layers)."""
    import l7q_geom as G

    orig = G.Lev.__init__

    def scaled_init(self, prov, z):
        orig(self, prov, z)
        s, mode = CFG["s"], CFG["mode"]
        if s == 1.0:
            return

        def mat(name):
            nn = name + suffix(s)
            if nn not in prov.mats:
                base = prov.mats[name]
                prov.mats[nn] = scale_solid_props(base, s)
            return nn

        for i, names in enumerate(self.cell_mats):
            if laminate_scaled(names, mode):
                self.cell_t[i] = [t * s for t in self.cell_t[i]]
                self.cell_cum[i] = np.concatenate([[0.0], np.cumsum(self.cell_t[i])])
                self.cell_mats[i] = [mat(n) for n in names]
        if mode == "all":
            for w in self.webs:
                w["layers"] = [(mat(n), t * s) for n, t in w["layers"]]

    G.Lev.__init__ = scaled_init


def cfg_record():
    return {"s": CFG["s"], "mode": CFG["mode"], "tag": tag(), "adhesive_scaled": False, "stiffness_rule": "E1, E2, G12 / s; E3, G13, G23, nu unchanged; thickness x s"}


def write_cfg(path, extra=None):
    d = cfg_record()
    d.update(extra or {})
    Path(path).write_text(json.dumps(d, indent=1) + "\n")
