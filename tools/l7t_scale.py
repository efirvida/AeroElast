"""T76 / S52: web-cap junction and TE adhesive isolating variants, shared definitions (no change under src/ or tests/; the l7q / l7s files are untouched).

Variants, applied in the TOOL to the data both models are fed from (the model of L125's ``l7s_scale``: the shell loader ``tests.support.v2_blade.load_raw`` is wrapped and the raw arrays
are rewritten on a COPY; the solid ``l7q_geom.Lev`` / ``Prov`` are wrapped):

  W   webs x ``--web-scale f`` (f = 1e-3): every ply of the WEB laminates has E1, E2, E3, G12, G13, G23 x f (nu, rho and thickness unchanged); skin laminates untouched (the foam that is shared by
      skin sandwiches and webs gets a separate web copy ``<name>__w<f>``).  Shell: the layups used by the web elements (surfaces web0 / web1) only; solid: the layers of the yaml webs.
  W2  ``--web-foot mid`` (solid only): the web laminate ends at the MID-SURFACE of the skin laminate of its foot columns (depth = half the column's laminate depth; the nearest depth level of the
      solid's through-thickness lattice) instead of at the inner face.  The skin elements of the foot strip are kept (the shell also keeps the skin shell through its web junction), so the first web
      elements of the solid overlap the inner half of the skin laminate in the footprint (width = the web laminate thickness); they are tied to it at the mid-surface nodes only.
  A   ``--adhesive-scale f`` (solid only): E and G of the yaml ``adhesive`` (the filler of the TE band, E 4.56 GPa, G 1.52 GPa, nu 0.49) x f.  The shell has NO adhesive laminate (no shell layup uses
      the material; its SS and PS skins meet in one line of shared nodes at the TE), so there is no matching shell change: the shell of an A variant is the baseline shell.

    --web-scale f --adhesive-scale f --web-foot inner|mid     (accepted by tools/l7t_loft.py;  --web-scale by tools/l7t_shellcomp.py)

s = 1 / defaults (f = 1, adhesive 1, foot inner) is the identity: the L125 s = 1 (= L120) regression point.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

CFG = {"web": 1.0, "adh": 1.0, "foot": "inner"}
FOOTS = ("inner", "mid")


def fmt(f):
    return f"{f:g}".replace(".", "p").replace("-", "m").replace("+", "")


def tag():
    t = []
    if CFG["web"] != 1.0:
        t.append(f"W{fmt(CFG['web'])}")
    if CFG["foot"] != "inner":
        t.append("W2")
    if CFG["adh"] != 1.0:
        t.append(f"A{fmt(CFG['adh'])}")
    return "_".join(t) or "base"


def add_args(ap: argparse.ArgumentParser) -> None:
    ap.add_argument("--web-scale", type=float, default=1.0)
    ap.add_argument("--adhesive-scale", type=float, default=1.0)
    ap.add_argument("--web-foot", default="inner", choices=FOOTS)


def parse_and_strip(argv):
    """Consume the T76 options from argv, set CFG, return the remaining argv (for the l7q tool's own parser)."""
    ap = argparse.ArgumentParser(add_help=False)
    add_args(ap)
    known, rest = ap.parse_known_args(argv)
    assert known.web_scale > 0 and known.adhesive_scale > 0
    CFG.update(web=float(known.web_scale), adh=float(known.adhesive_scale), foot=known.web_foot)
    return rest


def wsuffix(f):
    return f"__w{fmt(f)}"


# ------------------------------------------------------------------------------------------------ shell: raw arrays (web laminates)
def scale_table_material(m, f):
    """Entry of the raw ``tables['materials']`` ({E, nu, G, rho}; scalars for isotropic) with every modulus x f (nu, rho unchanged); G made explicit for isotropic entries."""
    E, nu, G = m["E"], m["nu"], m["G"]
    if not isinstance(E, list):
        G = float(G) if G is not None else E / (2.0 * (1.0 + nu))
        return {"E": E * f, "nu": nu, "G": G * f, "rho": m["rho"]}
    G = list(G) if G is not None else [E[0] / (2 * (1 + nu[0])), E[1] / (2 * (1 + nu[1])), E[2] / (2 * (1 + nu[2]))]
    return {"E": [e * f for e in E], "nu": list(nu), "G": [g * f for g in G], "rho": m["rho"]}


def scale_raw(raw, f):
    """A COPY of the cached raw arrays of the v2 mesh with the layups of the web elements rewritten (every ply modulus x f).  f = 1 returns the arrays unchanged."""
    if f == 1.0:
        return raw, {"web": 1.0, "identity": True}
    tables = json.loads(bytes(raw["tables_json"]).decode())
    surf = np.asarray(raw["surfaces"])
    lid = np.asarray(raw["layup_id"])
    web = surf != "skin"
    web_ids = {int(i) for i in np.unique(lid[web])}
    skin_ids = {int(i) for i in np.unique(lid[~web])}
    assert not (web_ids & skin_ids), "a layup is shared by web and skin elements"
    mats0 = tables["materials"]
    new_mats = dict(mats0)
    new_layups = []
    used = set()
    for i, layers in enumerate(tables["layups"]):
        if i not in web_ids:
            new_layups.append(layers)
            continue
        nl = []
        for n, t, ang in layers:
            nn = n + wsuffix(f)
            if nn not in new_mats:
                new_mats[nn] = scale_table_material(mats0[n], f)
            used.add(n)
            nl.append([nn, t, ang])
        new_layups.append(nl)
    # the unscaled names still used by skin elements are kept in new_mats (dict(mats0)); the report lists what changed
    tables = {**tables, "layups": new_layups, "materials": new_mats}
    out = dict(raw)
    out["tables_json"] = np.frombuffer(json.dumps(tables).encode(), dtype=np.uint8)
    out["key"] = f"{raw['key']}-l7t-W{fmt(f)}"
    rep = {"web": f, "identity": False, "n_layups": len(tables["layups"]), "n_web_layups_rewritten": len(web_ids), "n_web_elements": int(web.sum()), "n_skin_elements": int((~web).sum()),
           "web_materials": sorted(used), "E_ratio_check": {n: float(np.max(np.array(new_mats[n + wsuffix(f)]["E"]) / np.array(mats0[n]["E"]))) for n in sorted(used)},
           "G_ratio_check": {n: float(np.max(np.array(new_mats[n + wsuffix(f)]["G"]) / np.array(mats0[n]["G"] if mats0[n]["G"] is not None else new_mats[n + wsuffix(f)]["G"]))) for n in sorted(used)}}
    return out, rep


def install_shell_patch():
    """Wrap ``tests.support.v2_blade.load_raw`` (the loader ``build_v2_blade`` calls) so every mesh built in this process has the web laminates scaled."""
    import tests.support.v2_blade as VB

    orig = VB.load_raw
    state = {"reports": []}

    def wrapped(*a, **kw):
        raw = orig(*a, **kw)
        new, rep = scale_raw(raw, CFG["web"])
        rep["original_key"] = str(raw["key"])
        rep["scaled_key"] = str(new["key"])
        state["reports"].append(rep)
        return new

    VB.load_raw = wrapped
    return state


# ------------------------------------------------------------------------------------------------ solid
def scale_solid_props(p, f):
    """Prov.mprop dict (isotropic: scalars, orthotropic: 3-tuples) with E and G x f (nu unchanged)."""
    E, nu, G = p["E"], p["nu"], p["G"]
    if np.ndim(E) == 0:
        return {"E": E * f, "nu": nu, "G": G * f}
    return {"E": tuple(e * f for e in E), "nu": tuple(nu), "G": tuple(g * f for g in G)}


def install_solid_patch():
    """Wrap ``l7q_geom.Lev.__init__`` (web layers x f, copies named ``<name>__w<f>``) and ``l7q_geom.Prov.__init__`` (the yaml adhesive x f, in place)."""
    import l7q_geom as G

    orig_lev, orig_prov = G.Lev.__init__, G.Prov.__init__

    def lev_init(self, prov, z):
        orig_lev(self, prov, z)
        f = CFG["web"]
        if f == 1.0:
            return
        for w in self.webs:
            lay = []
            for n, t in w["layers"]:
                nn = n + wsuffix(f)
                if nn not in prov.mats:
                    prov.mats[nn] = scale_solid_props(prov.mats[n], f)
                lay.append((nn, t))
            w["layers"] = lay

    def prov_init(self, *a, **kw):
        orig_prov(self, *a, **kw)
        f = CFG["adh"]
        if f != 1.0:
            self.mats["adhesive"] = scale_solid_props(self.mats["adhesive"], f)

    G.Lev.__init__ = lev_init
    G.Prov.__init__ = prov_init


def apply_mid_foot(T):
    """W2: move the foot end of every web grid line (the node of the foot column at the inner level) to the node of the same column at the level nearest to half the column's laminate depth.
    Edits the template in place; returns the list of (web, end, q, column, k_inner, k_mid, depth fraction of the mid node)."""
    Dn = T.Dn
    moved, info = {}, []
    for wd in T.webs:
        wi, Q = wd["wi"], wd["Q"]
        for end in ("A", "B"):
            for q in range(Q):
                c = T.foot_col[("foot", wi, end, q)]
                kt = T.ktot_col[c]
                k = int(np.argmin(np.abs(Dn[: kt + 1] - 0.5 * Dn[kt])))
                assert 0 < k < kt, f"no mid level in column {c}"
                old, new = T.nid[("col", c, kt)], T.nid[("col", c, k)]
                assert old not in moved, "foot node shared by two grid lines"
                moved[old] = new
                info.append((wd["name"], end, q, int(c), int(kt), k, float(Dn[k] / Dn[kt])))
    names = {wd["name"] for wd in T.webs}
    for qi, (ids, mat, tp, tag) in enumerate(T.quads):
        if tag in names:
            T.quads[qi] = ([moved.get(i, i) for i in ids], mat, tuple(moved.get(i, i) for i in tp), tag)
    for i, d in enumerate(T.nodes):
        if d[0] == "lin":
            T.nodes[i] = ("lin", moved.get(d[1], d[1]), moved.get(d[2], d[2]), d[3])
    T.mid_foot_info = info
    return info


def cfg_record():
    return {"web_scale": CFG["web"], "adhesive_scale": CFG["adh"], "web_foot": CFG["foot"], "tag": tag(),
            "rule": "web: every ply modulus (E1 E2 E3 G12 G13 G23) x f, nu / rho / thickness unchanged; adhesive: E, G x f; foot mid: web grid line ends at the skin mid-surface node (nearest level) of the foot column"}


def write_cfg(path, extra=None):
    d = cfg_record()
    d.update(extra or {})
    Path(path).write_text(json.dumps(d, indent=1) + "\n")
