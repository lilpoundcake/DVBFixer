"""Transport deposited metal LINK metadata through legacy PDB serialization."""

from collections import defaultdict
from pathlib import Path

from dvbfixer.ffutils.variants import VARIANT_TO_PARENT
from dvbfixer.parametrize import _METAL_ELEMENTS


def _index(lines):
    sites = defaultdict(list)
    for line in lines:
        if line.startswith(("ATOM  ", "HETATM")):
            sites[line[21:27], line[12:16].strip()].append(line)
    return sites


def metal_links(path: Path):
    lines = path.read_text().splitlines()
    links = [line for line in lines if line.startswith("LINK  ")]
    if not links:
        return []
    sites = _index(lines)
    retained = []
    for line in links:
        pair = [sites[line[i + 21 : i + 27], line[i + 12 : i + 16].strip()] for i in (0, 30)]
        if not any(a[76:78].strip().upper() in _METAL_ELEMENTS for group in pair for a in group):
            continue
        if (
            any(len(group) != 1 for group in pair)
            or len(line) < 72
            or any(line[start : start + 6].strip() not in ("", "1555") for start in (59, 66))
            or any(
                line[i + 16 : i + 20] != group[0][16:20] or line[i + 16] != " "
                for i, group in zip((0, 30), pair, strict=True)
            )
        ):
            print(
                f"WARNING: ambiguous or symmetry-related metal LINK not transferred: {line.rstrip()}"
            )
            continue
        retained.append((line, [group[0] for group in pair]))
    return retained


def restore_metal_links(path: Path, links):
    if not links:
        return
    lines = path.read_text().splitlines(keepends=True)
    sites = _index(lines)
    restored = []
    for line, endpoints in links:
        for offset, original in zip((0, 30), endpoints, strict=True):
            hits = sites[original[21:27], original[12:16].strip()]
            if len(hits) != 1:
                break
            atom = hits[0]
            old, new = original[17:20].strip(), atom[17:20].strip()
            if (
                VARIANT_TO_PARENT.get(old, old) != VARIANT_TO_PARENT.get(new, new)
                or atom[76:78].strip().upper() != original[76:78].strip().upper()
                or atom[30:54] != original[30:54]
                or atom[16] != " "
            ):
                break
            line = line[: offset + 12] + atom[12:20] + line[offset + 20 :]
        else:
            restored.append(line + "\n")
            continue
        print(f"WARNING: metal LINK endpoint removed, changed or ambiguous: {line.rstrip()}")
    if restored:
        index = next(i for i, line in enumerate(lines) if line.startswith(("ATOM  ", "HETATM")))
        lines[index:index] = restored
        path.write_text("".join(lines))
