"""L5 two-way T113 (odd/tasks/l5-two-way.md S5 S6 S12): the builders and drivers of ``tools/l5tw_t113.py``.

Part (c): the prism builder for eta > 0.8 (the legacy NuMAD reader's ``np.min(np.nonzero(band))`` of ``keypoints.py`` needs a non-zero LE and TE band width, and the yaml's LE / TE reinforcement
widths are exactly zero outboard of eta 0.82).  Part (a): the prism families of the equal-spacing design (pre-set ``logs/l5_twoway/t113/README.md``).  Every test goes through the tool's public functions.
"""

from __future__ import annotations

import hashlib
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t113 as T  # noqa: E402


# ---------------------------------------------------------------------------------------------------------------- stations, families
def test_station_list_is_the_t112_list_plus_0p38_and_0p42():
    """User choice L242: the stations of T112 (0.76 in place of 0.75, README addendum 2 of T112) plus eta 0.38 and 0.42."""
    assert T.ETAS == pytest.approx([0.25, 0.30, 0.35, 0.38, 0.40, 0.42, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70, 0.76, 0.80, 0.90, 0.95])


def test_families_pair_up_at_equal_nominal_spanwise_size():
    """size_s = aspect c / N: F20 and F30w share the spanwise size c / 20, F20f and F30 share c / 30, F40w shares c / 20 and F40x shares c / 30 (the 2 x 2 design plus the N40 check)."""
    size = {k: a / n for k, (n, a) in T.FAMILIES.items()}
    assert size["F20"] == pytest.approx(size["F30w"]) == pytest.approx(size["F40w"]) == pytest.approx(1.0 / 20.0)
    assert size["F20f"] == pytest.approx(size["F30"]) == pytest.approx(size["F40x"]) == pytest.approx(1.0 / 30.0)
    assert T.FAMILIES["F20"] == (20, 1.0) and T.FAMILIES["F30"] == (30, 1.0)  # the production blade meshes N20 and N30 (span_aspect 1)


def test_prism_length_is_ten_chords_of_the_station():
    """T100 / T112: 10 chords of the section (4.700 m at eta 0.4 gives 47.0 m, the stored T100 length)."""
    assert T.prism_length(0.4) == pytest.approx(47.0)
    assert T.prism_length(0.5) == pytest.approx(42.0, abs=0.5)


def test_prism_file_names_are_per_family_and_station():
    assert T.prism_name("F30w", 0.38) == "F30w_e038"
    assert T.prism_name("F20", 0.95) == "F20_e095"


def test_ring_comparability_is_a_relative_count_difference():
    assert T.ring_comparable(379, 379)
    assert T.ring_comparable(379, 361)  # |a - b| / max(a, b) = 4.7 % <= 5 %
    assert not T.ring_comparable(379, 350)  # 7.7 %
    assert not T.ring_comparable(105, 379)
    assert not T.ring_comparable(229, 308)


# ---------------------------------------------------------------------------------------------------------------- part (c): the legacy band floor
def test_floor_of_an_all_zero_band_is_the_floor_value_and_a_nonzero_band_is_untouched():
    z = np.zeros(7)
    assert np.all(T.floored_band(z, "auto") == T.BAND_FLOOR_MM)
    nz = np.array([0.0, 0.0, 3.0, 2.0, 0.0])
    assert np.array_equal(T.floored_band(nz, "auto"), nz)
    assert np.array_equal(T.floored_band(nz, "off"), nz)
    assert np.all(T.floored_band(nz, "force") == T.BAND_FLOOR_MM)
    assert np.array_equal(T.floored_band(z, "off"), z)
    with pytest.raises(ValueError):
        T.floored_band(z, "sometimes")


def test_the_zero_width_prism_yaml_reads_with_zero_bands_and_the_builder_floors_them(tmp_path):
    """The constant-section yaml of eta 0.90 has LE and TE bands of zero width.  T112 / T113 could not read it ("zero-size array") and floored the legacy arrays; since T116 (dc826bec,
    2026-12-25) the reader keeps an all-zero band as zero.  The builder still floors them for its own duration, which is what the stored T113 / T115 prisms were made with."""
    from scipy.interpolate import PchipInterpolator
    import l5tw_t100_prism as P
    import yaml

    chord = yaml.load(P.SRC_YAML.read_bytes(), Loader=yaml.Loader)["components"]["blade"]["outer_shape"]["chord"]
    P.ETA_LENGTH[0.9] = round(10.0 * float(PchipInterpolator(chord["grid"], chord["values"])(0.9)), 1)
    P.WORK = tmp_path
    _, path = P.derived_source(0.9)
    from aeroelast.models.blade.numad.objects.blade import Blade

    plain = Blade().read_yaml(str(path)).definition
    assert np.size(plain.leband) and np.size(plain.teband) and not np.any(plain.leband) and not np.any(plain.teband)
    with T.legacy_band_floor("auto"):
        blade = Blade().read_yaml(str(path))
    assert blade.windio2_topology is not None
    # the topology keeps the TRUE zero width: only the vestigial legacy arrays carry the floor
    le = [a for a in blade.windio2_topology.source["components"]["blade"]["structure"]["anchors"] if a["name"] == "LE_reinforcement"][0]
    assert max(le["width"]["values"]) == 0.0
    assert np.all(np.asarray(blade.definition.leband) == T.BAND_FLOOR_MM)
    # and the patch is gone afterwards
    after = Blade().read_yaml(str(path)).definition
    assert not np.any(after.leband) and not np.any(after.teband)


def test_the_builder_does_not_change_a_station_whose_bands_are_nonzero(tmp_path):
    """Eta 0.80 reads without it: under ``auto`` the legacy arrays are exactly the unpatched ones."""
    from scipy.interpolate import PchipInterpolator
    import l5tw_t100_prism as P
    import yaml

    chord = yaml.load(P.SRC_YAML.read_bytes(), Loader=yaml.Loader)["components"]["blade"]["outer_shape"]["chord"]
    P.ETA_LENGTH[0.8] = round(10.0 * float(PchipInterpolator(chord["grid"], chord["values"])(0.8)), 1)
    P.WORK = tmp_path
    _, path = P.derived_source(0.8)
    from aeroelast.models.blade.numad.objects.blade import Blade

    plain = Blade().read_yaml(str(path))
    with T.legacy_band_floor("auto"):
        patched = Blade().read_yaml(str(path))
    assert np.array_equal(plain.definition.leband, patched.definition.leband)
    assert np.array_equal(plain.definition.teband, patched.definition.teband)
    assert np.any(plain.definition.leband) and np.any(plain.definition.teband)


def test_the_builder_passes_the_span_aspect_of_the_family_to_the_mesher():
    from aeroelast.core.mesh import gmsh_blade as GL

    orig = GL.GmshBladeMesh
    with T.family_builder("F30w", "auto"):
        gm = GL.GmshBladeMesh(yaml_file="x.yaml", chord_divisions=30.0, span_aspect=1.0, tip_cap=False, skin_reference="mid")
        assert gm.span_aspect == pytest.approx(1.5) and gm.chord_divisions == pytest.approx(30.0)
        assert "span_aspect=1.5" in gm.describe()
    assert GL.GmshBladeMesh is orig  # restored


# ---------------------------------------------------------------------------------------------------------------- provenance
def test_provenance_lists_the_tool_files_with_their_sha256():
    import l5tw_t112  # noqa: F401  (a tool module the drivers import)

    prov = T.provenance()
    rows = {Path(r["file"]).name: r for r in prov["files"]}
    me = Path(T.__file__)
    assert rows[me.name]["sha256"] == hashlib.sha256(me.read_bytes()).hexdigest()
    assert "l5tw_t112.py" in rows and "git_head" in prov
    assert all(set(r) >= {"file", "sha256", "tracked", "dirty"} for r in prov["files"])


def test_check_preset_refuses_a_missing_or_altered_readme(tmp_path, monkeypatch):
    monkeypatch.setattr(T, "T113", tmp_path)
    with pytest.raises(SystemExit) as e:
        T.check_preset()
    assert e.value.code == 3
    (tmp_path / "README.md").write_text("pre-set")
    (tmp_path / "preset_sha256.txt").write_text(hashlib.sha256(b"pre-set").hexdigest() + "  README.md\n")
    assert T.check_preset() == hashlib.sha256(b"pre-set").hexdigest()
    (tmp_path / "README.md").write_text("pre-set, edited")
    with pytest.raises(SystemExit):
        T.check_preset()
    _ = SimpleNamespace  # keep the import used by later tests


def test_the_builder_takes_an_explicit_aspect_for_the_configuration_scan():
    """J0b scans span_aspect values of N30 at eta 0.38 (the ring count of F20 there has no partner among the scanned families): ``aspect`` overrides the family's."""
    from aeroelast.core.mesh import gmsh_blade as GL

    with T.family_builder("F30", "auto", aspect=1.2):
        gm = GL.GmshBladeMesh(yaml_file="x.yaml", chord_divisions=30.0, span_aspect=1.0, tip_cap=False, skin_reference="mid")
        assert gm.span_aspect == pytest.approx(1.2) and "span_aspect=1.2" in gm.describe()
    assert T.prism_name("F30", 0.38, aspect=1.2) == "F30_a1.2_e038"
    assert T.prism_name("F30", 0.38) == "F30_e038"


def test_f30m_is_the_equal_spacing_partner_of_f20_at_eta_0p38_by_the_scanned_ring_counts():
    """J0 / J0b (mesh only): at eta 0.38 F20 has 265 rings, F30w 200, F30 294; N30 at span_aspect 1.15 and 1.2 has 265 (1.25 - 1.35: 229).  F30m = (30, 1.2) is used at that station only."""
    import json

    scan = REPO / "logs/l5_twoway/t113/mesh"
    scan_b = REPO / "logs/l5_twoway/t113/mesh_b"
    if not (scan / "F20_e038.json").exists() or not (scan_b / "F30_a1.2_e038.json").exists():
        pytest.skip("configuration scans J0 / J0b not present")
    r = {k: json.loads((scan / f"{k}_e038.json").read_text())["n_rings"] for k in ("F20", "F30w", "F30", "F20f")}
    assert r == {"F20": 265, "F30w": 200, "F30": 294, "F20f": 294}
    assert not T.ring_comparable(r["F20"], r["F30w"])
    rb = json.loads((scan_b / "F30_a1.2_e038.json").read_text())["n_rings"]
    assert rb == 265 and T.ring_comparable(r["F20"], rb)
    assert T.FAMILIES["F30m"] == (30, 1.2)


# ---------------------------------------------------------------------------------------------------------------- T115 (0): the shell driver builds the K_eff load as the aero load plus the centrifugal load
MEANS_N20 = REPO / "logs/l5_twoway/t128/ring_n20/long/means.npz"  # corrected mesher (f7f18809); the tool's default (t64) is a field of the pre-fix mesh, 1.09 mm away at 151 nodes, and is refused
DECK_DIR = REPO / "tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"


@pytest.mark.slow
@pytest.mark.skipif(not (MEANS_N20.exists() and DECK_DIR.exists()), reason="stored N20 means or the deck not present")
def test_the_shell_driver_smoke_run_stores_the_k_eff_load_as_the_aero_load_plus_a_radial_centrifugal_load(tmp_path, monkeypatch):
    """``cmd_shell --smoke`` (no factorisation, about 4.5 min on the login node: the mesh, the participant, the K_eff assembly and the writer) of the N20 K_eff: the stored load ``F`` is the stored
    production aero field of the run plus the centrifugal load of ``rotating_system`` (T112 ``cmd_shell``: ``f = dof(aero) + f_cf``): resultant z about 1.325e6 N (within 2 %), no y component, and the aero
    part equals the means field (a driver that forgot ``f_cf`` would store the aero field alone)."""
    import json

    monkeypatch.setenv("IEA15_DECK_DIR", str(DECK_DIR))
    monkeypatch.setenv("V2_BLADE_MESHER", "gmsh")
    monkeypatch.setenv("V2_BLADE_CHORD_DIVISIONS", "20")  # restored by monkeypatch: the driver assigns it
    out, fields = tmp_path / "s.json", tmp_path / "s.npz"
    assert T.cmd_shell(SimpleNamespace(n=20, op="Keff", kind="run", means=MEANS_N20, out=out, fields=fields, smoke=True)) == 0
    f = np.load(fields)["F"]
    aero = np.load(MEANS_N20)["F"]
    cf = f.sum(axis=0) - aero.sum(axis=0)
    assert cf[2] == pytest.approx(1.325e6, rel=0.02) and abs(cf[1]) < 1.0
    assert json.loads(out.read_text())["load_resultant_rotor_frame_N"] == pytest.approx(aero.sum(axis=0).tolist(), rel=1e-12)  # the json's resultant is the aero part
    assert json.loads(out.read_text())["config"]["smoke"] is True and "t113" in json.loads(out.read_text())


# ---------------------------------------------------------------------------------------------------------------- T115: a later unit reuses the builders with its own scratch root
def test_the_prism_scratch_root_is_a_module_setting_and_defaults_to_t113(tmp_path, monkeypatch):
    sys.path.insert(0, str(REPO))
    import l5tw_t100_prism as P

    monkeypatch.setenv("SCRATCH", str(tmp_path))
    monkeypatch.setattr(P, "WORK", P.WORK)
    monkeypatch.setitem(P.ETA_LENGTH, 0.33, None)
    monkeypatch.setitem(P.SOLID, 0.33, None)
    assert T.WORK_ROOT == "l5_twoway/t113"
    _, work, _ = T._prepare_prism(SimpleNamespace(eta=0.33), "F20_e033")
    assert work == tmp_path / "l5_twoway/t113/F20_e033" and work.is_dir()
    monkeypatch.setattr(T, "WORK_ROOT", "l5_twoway/t115")
    _, work, _ = T._prepare_prism(SimpleNamespace(eta=0.33), "F40x_e033")
    assert work == tmp_path / "l5_twoway/t115/F40x_e033" and work.is_dir() and P.WORK == work
