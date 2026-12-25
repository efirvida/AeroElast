import sys
p=sys.argv[1]; t=open(p).read()
a=t.index("def fill_te_coating_cells("); b=t.index("def _pad_corners(")
new='''def _structural(cell):
    """The live layers of a source cell that are not of an isotropic (coating, core) material, in source order."""
    return [s for s in cell.layers if s.thickness_m > 0 and not _isotropic(s.material)]


def _top_up(cell, ref):
    """``cell`` plus the live layers of ``ref`` it lacks, scaled by ``1 - own / missing`` structural thickness; ``cell`` itself when its own
    structural layers already make up the missing ones, ``ref`` itself when it has none."""
    own = _structural(cell)
    if not own:
        return ref
    have = {s.name: s for s in cell.layers if s.thickness_m > 0}
    missing = sum(s.thickness_m for s in _structural(ref) if s.name not in have)
    scale = 1.0 - sum(s.thickness_m for s in own) / missing if missing > 0 else 0.0
    if scale <= 0.0:
        return cell
    layers = [have.pop(s.name) if s.name in have else replace(s, thickness_m=scale * s.thickness_m) for s in ref.layers if s.thickness_m > 0]
    return replace(cell, layers=(*layers, *have.values()))  # what the reference does not carry lies under its skin


def fill_te_coating_cells(elements, cells, corner_nd):
    """Complete the skin elements of the TE band that lack the outer skin, from an edge neighbour that carries it.

    windIO blades end the structural skin short of the TE (IEA-15 ``Shell_skin`` 0.01-0.99) and leave the gelcoat, alone or over a
    TE reinforcement that tapers to zero, on the last band; a mesh row with its centroid there would otherwise be a ~1 mm shell along
    the TE, a hinge ~70x softer than the laminate beside it that doubles the outboard twist and breaks its convergence in N
    (odd/tasks/gmsh-chord-scaled-mesh.md L33-L36, L40 option B, L47; odd/tasks/l5-two-way.md L269, logs/l5_twoway/t124/DESIGN.md).

    A layer is structural when its material is not isotropic.  An element is bare when it has no structural layer (coating only), or
    when its outermost structural layer lies under another structural layer in some cell of the mesh: its outer skin is missing
    (source order is outside to inside).  The TE band is a set of edge-connected bare elements of which at least one has a corner on
    the TE seam (``corner_nd`` 0 or 1).  The source cell bounds cannot decide it: other layer breakpoints split the band (IEA-15 N 15:
    (0.99, 0.9987) and (0.9987, 1)).

    A coating-only element takes the neighbour's cell as is, the stack a row whose centroid fell past the band edge would have.  An
    element with structural layers keeps them and gets the neighbour's layers it lacks scaled by ``1 - own / missing`` structural
    thickness, so its structural thickness is ``max(own, missing)``: nothing changes where the reinforcement alone is as thick as the
    skin, the full skin arrives where the reinforcement reaches zero, and there is no spanwise jump at either end.

    Jacobi passes: an element first takes a neighbour that was a laminate at the start of the pass, so each side keeps its own
    laminate and several rows of a band are filled from the laminate side; neighbours share two nodes, lowest element index first.
    Bare elements away from the TE, and a band with no laminate neighbour, are left as they are.  ``elements`` (n, 4) with -1
    padding, ``corner_nd`` (n, 4) chart nd of the corners; returns (list of cells, number changed)."""
    cells = list(cells)
    elements, corner_nd = np.asarray(elements), np.asarray(corner_nd, float)
    stacks = [[s.name for s in _structural(c)] for c in cells]
    under = {name for names in stacks for name in names[1:]}
    cand = {i for i, (c, names) in enumerate(zip(cells, stacks, strict=True))
            if (names[0] in under if names else any(s.thickness_m > 0 for s in c.layers))}
    if not cand:
        return cells, 0
    by_edge = {}
    for i, el in enumerate(elements):
        v = [int(x) for x in el if x >= 0]
        for a, b in zip(v, v[1:] + v[:1], strict=True):
            by_edge.setdefault((min(a, b), max(a, b)), []).append(i)
    nbr = {i: set() for i in cand}
    for owners in by_edge.values():
        for i in owners:
            if i in nbr:
                nbr[i].update(j for j in owners if j != i)
    live = elements >= 0
    seam = [i for i in sorted(cand) if np.any(live[i] & ((corner_nd[i] <= EPS_GAP) | (corner_nd[i] >= 1.0 - EPS_GAP)))]
    todo, stack = set(seam), list(seam)
    while stack:  # the TE bands: bare elements edge-connected to a seam element
        for j in nbr[stack.pop()]:
            if j in cand and j not in todo:
                todo.add(j)
                stack.append(j)
    ref = {}  # band element -> the laminate it is completed from
    while todo:
        step = {}
        for i in sorted(todo):
            src = sorted(j for j in nbr[i] if j not in cand or j in ref)
            if src:
                step[i] = ref.get(src[0], cells[src[0]])
        if not step:
            break
        todo -= set(step)
        ref |= step
    n_changed = 0
    for i, laminate in ref.items():
        new = _top_up(cells[i], laminate)
        n_changed += new is not cells[i]
        cells[i] = new
    return cells, n_changed


'''
t=t[:a]+new+t[b:]
old='''the TE band whose cells are coating only'''
open(p,'w').write(t)
t=open(p).read()
def one(o,n):
    global t
    assert t.count(o)==1,(t.count(o),o); t=t.replace(o,n)
one("from dataclasses import dataclass, field\n","from dataclasses import dataclass, field, replace\n")
one('''    ``te_coating_fill`` (default True) gives a skin element whose source cell is TE coating only the laminate of its edge
    neighbour (:func:`fill_te_coating_cells`); the count is''','''    ``te_coating_fill`` (default True) completes the TE skin elements whose source cell lacks the outer skin from their edge
    neighbour (:func:`fill_te_coating_cells`); the count of changed elements is''')
one("    from dataclasses import replace\n","") if t.count("    from dataclasses import replace\n")==1 else None
open(p,'w').write(t)
