"""L5 T59: the state gate of ``logs/l5_twoway/t59/read.sbatch``.

The read refuses a job that is not ``COMPLETED|0:0`` (``sacct -X -n -P -o State,ExitCode``).  The one way past it is explicit and logged: ``ACCEPT_STATE`` names the exact state of the job
(``FAILED|2:0``) and ``ACCEPT_REASON`` says why that state does not mean an incomplete run.  Both are written to ``state_gate.json`` and appended to ``table.md`` ("State override"), so no product
of the read can be separated from the deviation.  A wrong state, an empty reason or a completed job gives no override.

    python tools/l5tw_t59_state_gate.py --state "$st" --accept "$ACCEPT_STATE" --reason "$ACCEPT_REASON" --job $JID --out <dir>/state_gate.json [--append-md <dir>/table.md]

Exit 0 = read allowed (``--append-md`` adds the note only when an override was used), 2 = refused (nothing is written).
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

COMPLETED = "COMPLETED|0:0"


def gate(state: str, accept: str = "", reason: str = "") -> dict:
    """Decide whether the read may proceed for a job in ``state`` (``State|ExitCode``)."""
    state, accept, reason = state.strip(), accept.strip(), reason.strip()
    if state == COMPLETED:
        return {"ok": True, "override": False, "state": state, "accepted_state": "", "reason": "", "message": "job COMPLETED 0:0"}
    if not accept or not reason:
        return {"ok": False, "override": False, "state": state, "accepted_state": accept, "reason": reason,
                "message": f"job is not COMPLETED 0:0 ({state}); an override needs ACCEPT_STATE (the exact state) and ACCEPT_REASON"}
    if accept != state:
        return {"ok": False, "override": False, "state": state, "accepted_state": accept, "reason": reason,
                "message": f"ACCEPT_STATE {accept!r} does not match the job's state {state!r}: not accepted"}
    return {"ok": True, "override": True, "state": state, "accepted_state": accept, "reason": reason, "message": f"OVERRIDE: job state {state} accepted, reason: {reason}"}


def note(job: str, g: dict) -> str:
    return (f"\n## State override\n\nThe read ran on job {job} in state `{g['state']}`, not `{COMPLETED}`; accepted explicitly (`ACCEPT_STATE={g['accepted_state']}`). Reason given: {g['reason']}\n"
            "See `README.md`, section 'Deviation: the job state'.\n")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--state", required=True)
    ap.add_argument("--accept", default="")
    ap.add_argument("--reason", default="")
    ap.add_argument("--job", required=True)
    ap.add_argument("--out", type=Path)
    ap.add_argument("--append-md", type=Path)
    a = ap.parse_args(argv)
    g = gate(a.state, a.accept, a.reason)
    print(g["message"])
    if not g["ok"]:
        return 2
    g["job"] = a.job
    if a.out:
        a.out.parent.mkdir(parents=True, exist_ok=True)
        a.out.write_text(json.dumps(g, indent=1) + "\n")
    if a.append_md and g["override"]:
        with open(a.append_md, "a") as f:
            f.write(note(a.job, g))
    return 0


if __name__ == "__main__":
    sys.exit(main())
