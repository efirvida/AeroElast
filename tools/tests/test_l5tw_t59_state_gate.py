"""L5 T59: the state gate of ``logs/l5_twoway/t59/read.sbatch`` (``tools/l5tw_t59_state_gate.py``): the read refuses unless the job is COMPLETED 0:0, except for an explicit, logged override
that names the exact accepted state and carries a reason, both written into the read's products."""

import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t59_state_gate as G  # noqa: E402

OK = "COMPLETED|0:0"
FAILED = "FAILED|2:0"


def test_completed_job_passes_without_any_override():
    g = G.gate(OK, accept="", reason="")
    assert g["ok"] is True and g["override"] is False


def test_failed_job_is_refused_without_an_override_and_with_an_incomplete_one():
    for accept, reason in (("", ""), (FAILED, ""), ("", "the script was edited"), (FAILED, "   ")):
        g = G.gate(FAILED, accept=accept, reason=reason)
        assert g["ok"] is False and g["override"] is False and "not COMPLETED 0:0" in g["message"]


def test_override_must_name_the_exact_state_of_the_job():
    g = G.gate("CANCELLED|0:15", accept=FAILED, reason="the script was edited under the job")
    assert g["ok"] is False and "does not match" in g["message"]
    g = G.gate("FAILED|1:0", accept=FAILED, reason="the script was edited under the job")
    assert g["ok"] is False


def test_override_with_state_and_reason_is_accepted_and_carries_both_in_the_record():
    g = G.gate(FAILED, accept=FAILED, reason="shell syntax error after the simulation: the sbatch script was edited under the running job")
    assert g["ok"] is True and g["override"] is True
    assert g["state"] == FAILED and g["accepted_state"] == FAILED and "edited under the running job" in g["reason"]


def test_override_never_applies_to_a_completed_job_record_it_as_no_override():
    g = G.gate(OK, accept=OK, reason="x")
    assert g["ok"] is True and g["override"] is False


def test_cli_writes_the_record_and_appends_the_note_to_a_product(tmp_path):
    out = tmp_path / "state_gate.json"
    md = tmp_path / "table.md"
    md.write_text("# table\n")
    rc = G.main(["--state", FAILED, "--accept", FAILED, "--reason", "script edited under the job", "--job", "11789095", "--out", str(out), "--append-md", str(md)])
    assert rc == 0
    rec = json.loads(out.read_text())
    assert rec["override"] is True and rec["job"] == "11789095" and rec["reason"] == "script edited under the job"
    text = md.read_text()
    assert text.startswith("# table\n") and "State override" in text and "script edited under the job" in text and FAILED in text
    # a refused call returns 2 and writes nothing
    out2 = tmp_path / "refused.json"
    assert G.main(["--state", FAILED, "--job", "1", "--out", str(out2)]) == 2
    assert not out2.exists()


def test_cli_without_override_on_a_completed_job_leaves_the_product_untouched(tmp_path):
    md = tmp_path / "table.md"
    md.write_text("# table\n")
    assert G.main(["--state", OK, "--job", "1", "--out", str(tmp_path / "g.json"), "--append-md", str(md)]) == 0
    assert md.read_text() == "# table\n"
    with pytest.raises(SystemExit):
        G.main(["--job", "1"])
