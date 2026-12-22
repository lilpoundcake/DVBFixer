"""Post hoc certificates for impossibility of winning by nonnegative reweighting."""

import csv
from decimal import Decimal
from pathlib import Path

from scripts import arg_envelope, arg_medoid
from scripts.ccd_pairs import hit

IMAGE = "a4a53a55c6d7ac3ac90dccdb41f5f28e5aa22fca8daab8fe07398150845c13a1"


def load(name, pin):
    data = Path(f"docs/research/arg-{name}-choices-2026-12-22.csv").read_bytes()
    if arg_medoid.sha(data) != pin:
        raise ValueError("archive drift")
    return list(csv.DictReader(data.decode().splitlines()))


def blocks(a, b, columns):
    # Even equality on the entire support of the weights must lose the tie.
    return int(a["position"]) < int(b["position"]) and all(
        Decimal(a[k]) >= Decimal(b[k]) for k in columns
    )


def certificates():
    images = {r["staged_sha"]: r for r in load("image-contacts", IMAGE)}
    evidence = {r["staged_sha"]: r for r in arg_medoid.read("shortlist-all")}
    groups = {}
    for r in load("terms", arg_envelope.PIN):
        image = images.pop(r["staged_sha"])
        item = evidence.pop(r["staged_sha"])
        if any(r[k] != v[k] for k in ("source_sha", "index") for v in (image, item)) or (
            r["position"] != image["position"] or r["control"] != image["control"]
        ):
            raise ValueError("identity")
        r.update(
            crystal=2 * int(image["after"]),
            augmented=image["augmented"],
            case=item["case"],
            full=hit(item),
        )
        groups.setdefault(r["source_sha"], []).append(r)
    if images or len(groups) != 34:
        raise ValueError("coverage")
    for group in groups.values():
        group.sort(key=lambda r: int(r["position"]))
        for arm, contact in (("control", "matching"), ("augmented", "crystal")):
            winner = max(group, key=lambda r: Decimal(r[arm]))
            terms = ("radial", "steric", contact)
            for b in group:
                if not b["full"]:
                    continue
                a = next((x for x in group if blocks(x, b, terms)), None)
                yield dict(
                    case=b["case"],
                    source_sha=b["source_sha"],
                    arm=arm,
                    index=b["index"],
                    selected=int(winner is b),
                    blocker=a["index"] if a else "",
                    **{
                        name: str(Decimal(a[k]) - Decimal(b[k])) if a else ""
                        for name, k in zip(
                            ("radial_gap", "steric_gap", "contact_gap"), terms, strict=True
                        )
                    },
                )


if __name__ == "__main__":
    arg_medoid.write(Path("docs/research/arg-dominance-2026-12-22.csv"), list(certificates()))
