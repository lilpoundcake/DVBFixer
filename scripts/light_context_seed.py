"""Freeze deletion-only 1DSL controls, then run guarded search in a separate process."""

import csv
import hashlib
import json
import sys
from contextlib import ExitStack
from pathlib import Path
from unittest.mock import patch

OLD = Path("tmp/light-context-01")
ROOT = Path("tmp/light-context-seed-01")
PIN = "d93ff56a325185ca2965e9e9405b92e25475ca2376f70e4d302bb88343e13ff7"
SITE = ("A", "89", "")
NAMES = ("CD", "CG", "CZ", "NE", "NH1", "NH2")
RULE = """Synthetic 1DSL A89 controls. Remove only ATOM serials 835..840
(CD CG CZ NE NH1 NH2); preserve all other bytes including dangling 839.
One light_arg_seed.search per input, 81 grid poses, five refinements,
minimum accepted after, stable tie, no fallback. Block OpenMM System
construction, ForceField.createSystem and Modeller.addHydrogens during search.
Record forbidden calls even if caught. Both cross-links must raise dangling
or target CONECT errors. Distinguish all five refused from exceptions.
For winners require exact input after stripping six unique new ARG records,
unchanged waters, CONECT and valid serials. Keep every failure. No reference
comparison. Contact/far labels describe the former staged pose only."""


def check(ok, message):
    if not ok:
        raise ValueError(message)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def encode(obj):
    return (json.dumps(obj, sort_keys=True, indent=2, allow_nan=False) + "\n").encode()


def moving(line):
    return (
        line.startswith(b"ATOM  ")
        and line[17:27] == b"ARG A  89 "
        and line[12:16].decode().strip() in NAMES
    )


def inventory(data):
    lines = data.splitlines(keepends=True)
    atoms = [l for l in lines if l.startswith((b"ATOM  ", b"HETATM"))]
    ids = {int(l[6:11]) for l in atoms}
    check(len(ids) == len(atoms), "duplicate serial")
    waters = [l for l in atoms if l[17:20] == b"HOH"]
    links = [l for l in lines if l.startswith(b"CONECT")]
    refs = {int(l[i : i + 5]) for l in links for i in range(6, len(l.rstrip()), 5)}
    return waters, links, refs - ids


def freeze():
    raw = (OLD / "plan.json").read_bytes()
    check(sha(raw) == PIN, "old plan")
    cases = {}
    files = {}
    for label, prior in json.loads(raw)["cases"].items():
        data = (OLD / f"{label}.pdb").read_bytes()
        check(sha(data) == prior["sha256"], label)
        lines = data.splitlines(keepends=True)
        deleted = [(int(l[6:11]), l[12:16].decode().strip()) for l in lines if moving(l)]
        check(deleted == list(zip(range(835, 841), NAMES, strict=True)), "unexpected deletion")
        masked = b"".join(l for l in lines if not moving(l))
        waters, links, missing = inventory(masked)
        negative = label.startswith("SO4-refuse-")
        check(missing == ({839} if negative else set()), "unexpected dangling endpoint")
        check(len(waters) == 81 + label.startswith("HOH-"), "water count")
        files[label] = masked
        cases[label] = dict(
            original_sha256=sha(data),
            sha256=sha(masked),
            negative=negative,
            waters=len(waters),
            conect=len(links),
        )
    check(len(files) == 11 and sum(c["negative"] for c in cases.values()) == 2, "coverage")
    code = {
        n: sha(Path(f"scripts/{n}.py").read_bytes())
        for n in ("light_arg_seed", "light_arg", "light_arg_panel", "light_context_seed")
    }
    plan = encode(dict(rule=RULE, prior=PIN, site=SITE, code=code, cases=cases))
    ROOT.mkdir()
    for label, data in files.items():
        (ROOT / f"{label}.pdb").write_bytes(data)
    (ROOT / "plan.json").write_bytes(plan)
    (ROOT / "plan.sha256").write_text(sha(plan) + "\n")
    print(sha(plan))


def audit(source, output, best):
    lines = output.splitlines(keepends=True)
    added = [l for l in lines if moving(l)]
    check(sorted(l[12:16].decode().strip() for l in added) == list(NAMES), "added atoms")
    check(b"".join(l for l in lines if not moving(l)) == source, "observations changed")
    check(
        inventory(source) == inventory(output) and not inventory(output)[2],
        "water or links changed",
    )
    check(sha(output) == best["output_sha"], "winner hash")
    for l in added:
        name = l[12:16].decode().strip()
        check(l[76:78].decode().strip() == name[0], "element")
        check(
            [float(l[i : i + 8]) for i in (30, 38, 46)] == list(best["candidate"][name]),
            "winner coordinates",
        )


def run(pin):
    raw = (ROOT / "plan.json").read_bytes()
    check(sha(raw) == pin == (ROOT / "plan.sha256").read_text().strip(), "plan changed")
    plan = json.loads(raw)
    for name, digest in plan["code"].items():
        check(sha(Path(f"scripts/{name}.py").read_bytes()) == digest, "code changed: " + name)
    sources = {k: (ROOT / f"{k}.pdb").read_bytes() for k in plan["cases"]}
    check(all(sha(v) == plan["cases"][k]["sha256"] for k, v in sources.items()), "input changed")
    from openmm import System
    from openmm.app import ForceField, Modeller

    from scripts.light_arg_seed import search

    folder = ROOT / "runs"
    folder.mkdir()
    rows = []
    with ExitStack() as stack:
        guards = [
            stack.enter_context(
                patch.object(
                    cls, method, side_effect=RuntimeError(f"blocked {cls.__name__}.{method}")
                )
            )
            for cls, method in (
                (System, "__init__"),
                (ForceField, "createSystem"),
                (Modeller, "addHydrogens"),
            )
        ]
        for label, source in sources.items():
            case = plan["cases"][label]
            row = dict(
                case=label,
                status="error",
                attempts="",
                accepted="",
                winner="",
                after="",
                waters=case["waters"],
                conect=case["conect"],
                exact="",
                blocked=0,
            )
            rows.append(row)
            path = folder / label
            detail = {}
            for guard in guards:
                guard.reset_mock()
            try:
                attempts, best, output = search(source, SITE, path)
            except Exception as exc:
                detail["exception"] = repr(exc)
                if (
                    case["negative"]
                    and isinstance(exc, ValueError)
                    and "CONECT" in str(exc)
                    and any(word in str(exc) for word in ("dangling", "target"))
                ):
                    row.update(status="conect-refused", attempts=0, accepted=0)
            else:
                detail["attempts"] = attempts
                accepted = [a for a in attempts if not a["issues"]]
                row.update(attempts=len(attempts), accepted=len(accepted))
                try:
                    check(not case["negative"], "missing expected refusal")
                    check(
                        len(attempts) == 5
                        and best is min(accepted, key=lambda a: a["after"], default=None),
                        "selection",
                    )
                    if best is None:
                        check(output is None, "unexpected output")
                        row["status"] = "all-refused"
                    else:
                        audit(source, output, best)
                        (path / "winner.pdb").write_bytes(output)
                        row.update(
                            status="pass",
                            winner=best["index"],
                            after=f"{best['after']:.8f}",
                            exact=1,
                        )
                except Exception as exc:
                    detail["audit_error"] = repr(exc)
                    row["status"] = "audit-error"
            row["blocked"] = sum(g.call_count for g in guards)
            if row["blocked"]:
                row["status"] = "forbidden-call"
            (folder / f"{label}.json").write_bytes(encode(dict(row=row, **detail)))
    with (ROOT / "seed.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return int(any(r["status"] not in {"pass", "conect-refused"} for r in rows))


if __name__ == "__main__":
    if sys.argv[1:] == ["freeze"]:
        freeze()
    elif len(sys.argv) == 3 and sys.argv[1] == "run":
        raise SystemExit(run(sys.argv[2]))
    else:
        raise SystemExit("freeze | run PLAN_SHA256")
