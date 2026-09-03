#!/usr/bin/env python3
"""Remap chain coords from stitched NP+NCP back to original chroms.

nf-LO writes source(query) as chain t* and target(ref) as chain q*.

Two stitch sides:
  ref-side stitch (ak58→panref):  q = stitched → remap q → NP/NCP; keep t
  query-side stitch (panref→ZM16): t = stitched → remap t → NP/NCP; keep q
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass


@dataclass
class Seg:
    stitched_chr: str
    orig_chr: str
    kind: str  # NP|PAD|NCP
    s0: int
    s1: int  # half-open on stitched
    o0: int
    o1: int


def load_map(path: str) -> dict[str, list[Seg]]:
    by: dict[str, list[Seg]] = {}
    with open(path) as f:
        next(f)
        for line in f:
            if not line.strip():
                continue
            sc, oc, kind, s0, s1, o0, o1 = line.rstrip().split("\t")
            by.setdefault(sc, []).append(
                Seg(sc, oc, kind, int(s0), int(s1), int(o0), int(o1))
            )
    for segs in by.values():
        segs.sort(key=lambda s: s.s0)
    return by


def locate(segs: list[Seg], pos: int) -> Seg | None:
    for s in segs:
        if s.s0 <= pos < s.s1:
            return s if s.kind != "PAD" else None
    return None


def map_interval(
    segs: list[Seg], a0: int, a1: int
) -> list[tuple[str, int, int, str]]:
    out: list[tuple[str, int, int, str]] = []
    cur = a0
    while cur < a1:
        s = locate(segs, cur)
        if s is None:
            nxt = None
            for seg in segs:
                if seg.s0 > cur and seg.kind != "PAD":
                    nxt = seg.s0
                    break
            if nxt is None or nxt >= a1:
                break
            cur = nxt
            continue
        end = min(a1, s.s1)
        o0 = s.o0 + (cur - s.s0)
        o1 = s.o0 + (end - s.s0)
        if o1 > o0:
            out.append((s.orig_chr, o0, o1, s.kind))
        cur = end
    return out


def orig_sizes_from_map(by: dict[str, list[Seg]]) -> dict[str, int]:
    sizes: dict[str, int] = {}
    for segs in by.values():
        for s in segs:
            if s.kind == "PAD":
                continue
            sizes[s.orig_chr] = max(sizes.get(s.orig_chr, 0), s.o1)
    return sizes


def pick_piece(pieces, span: int):
    if not pieces:
        return None
    oc, o0, o1, kind = max(pieces, key=lambda p: p[2] - p[1])
    kept = o1 - o0
    if span > 0 and kept / span < 0.5:
        return None
    return oc, o0, o1, kind


def unstitch_chain(chain_path: str, map_path: str, out_path: str) -> None:
    by = load_map(map_path)
    sizes = orig_sizes_from_map(by)
    cid = 1
    n_in = n_out = n_skip = 0
    with open(chain_path) as fi, open(out_path, "w") as fo:
        header = None
        blocks: list[str] = []

        def flush() -> None:
            nonlocal cid, header, blocks, n_in, n_out, n_skip
            if header is None:
                return
            n_in += 1
            x = header.split()
            # chain score tName tSize tStrand tStart tEnd qName qSize qStrand qStart qEnd id
            t, tl, tstrand, ts, te = x[2], int(x[3]), x[4], int(x[5]), int(x[6])
            q, ql, qstrand, qs, qe = x[7], int(x[8]), x[9], int(x[10]), int(x[11])

            if q in by and t not in by:
                # ref-side stitch: t=query, q=stitched → remap q only
                segs = by[q]
                if qstrand == "+":
                    s0, s1 = qs, qe
                    fwd = True
                else:
                    s0, s1 = ql - qe, ql - qs
                    fwd = False
                picked = pick_piece(map_interval(segs, s0, s1), s1 - s0)
                if not picked:
                    n_skip += 1
                    header, blocks = None, []
                    return
                oc, o0, o1, _ = picked
                if fwd:
                    nqs, nqe, nqsd = o0, o1, "+"
                else:
                    ol = sizes[oc]
                    nqs, nqe, nqsd = ol - o1, ol - o0, "-"
                h = (
                    f"chain {x[1]} {t} {tl} {tstrand} {ts} {te} "
                    f"{oc} {sizes[oc]} {nqsd} {nqs} {nqe} {cid}"
                )
                cid += 1
                fo.write(h + "\n")
                for b in blocks:
                    fo.write(b)
                if blocks and not blocks[-1].endswith("\n"):
                    fo.write("\n")
                fo.write("\n")
                n_out += 1
            elif t in by:
                # query-side stitch: t=stitched, q=ref → remap t only, keep q
                segs = by[t]
                picked = pick_piece(map_interval(segs, ts, te), te - ts)
                if not picked:
                    n_skip += 1
                    header, blocks = None, []
                    return
                oc, o0, o1, _ = picked
                h = (
                    f"chain {x[1]} {oc} {sizes[oc]} + {o0} {o1} "
                    f"{q} {ql} {qstrand} {qs} {qe} {cid}"
                )
                cid += 1
                fo.write(h + "\n")
                for b in blocks:
                    fo.write(b)
                if blocks and not blocks[-1].endswith("\n"):
                    fo.write("\n")
                fo.write("\n")
                n_out += 1
            else:
                n_skip += 1
            header = None
            blocks = []

        for line in fi:
            if line.startswith("chain "):
                flush()
                header = line.rstrip()
                blocks = []
            elif header is not None:
                if line.strip() == "":
                    flush()
                else:
                    blocks.append(line)
        flush()
    print(
        f"unstitch: in={n_in} out={n_out} skip={n_skip} → {out_path}",
        flush=True,
    )


def self_check() -> None:
    segs = [
        Seg("chr1A__stitch", "chr1A", "NP", 0, 1000, 0, 1000),
        Seg("chr1A__stitch", ".", "PAD", 1000, 1200, 0, 0),
        Seg("chr1A__stitch", "chrNCP-chr1A", "NCP", 1200, 1700, 0, 500),
    ]
    assert map_interval(segs, 100, 200) == [("chr1A", 100, 200, "NP")]
    assert map_interval(segs, 1300, 1400) == [("chrNCP-chr1A", 100, 200, "NCP")]
    assert pick_piece(map_interval(segs, 100, 200), 100)[0] == "chr1A"
    # query-side: stitched name is t → remap to NP/NCP piece
    assert pick_piece(map_interval(segs, 1300, 1500), 200)[0] == "chrNCP-chr1A"
    print("OK: unstitch_coords self-check")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--chain", required=False)
    ap.add_argument("--map", required=False)
    ap.add_argument("-o", "--out", required=False)
    ap.add_argument("--self-check", action="store_true")
    a = ap.parse_args()
    if a.self_check:
        self_check()
        return
    if not (a.chain and a.map and a.out):
        ap.error("need --chain --map -o (or --self-check)")
    unstitch_chain(a.chain, a.map, a.out)


if __name__ == "__main__":
    main()
