#!/usr/bin/env python3
"""Convert minimap2 PAF records with cg:Z CIGAR tags to UCSC chain."""
from __future__ import annotations

import argparse
import re


def tags(fields: list[str]) -> dict[str, str]:
    return {
        x.split(":", 2)[0]: x.split(":", 2)[2]
        for x in fields[12:]
        if x.count(":") >= 2
    }


def paf_to_chains(
    paf: str,
    min_mapq: int = 0,
    min_aln: int = 1000,
    min_id: float = 0.0,
) -> list[tuple[str, int, str, list[list[int]]]]:
    """Return list of (tName, tStart, header_wo_newline, blocks)."""
    chains: list[tuple[str, int, str, list[list[int]]]] = []
    cid = 1
    with open(paf) as f:
        for line in f:
            if not line.strip():
                continue
            x = line.rstrip().split("\t")
            if len(x) < 12:
                continue
            q, ql, qs, qe, strand, t, tl, ts, te, nm, al, mapq = x[:12]
            ql, qs, qe, tl, ts, te, nm, al, mapq = map(
                int, (ql, qs, qe, tl, ts, te, nm, al, mapq)
            )
            if mapq < min_mapq or al < min_aln or (al and nm / al < min_id):
                continue
            tg = tags(x)
            cigar = tg.get("cg")
            if not cigar:
                continue
            qstart, qend = (qs, qe) if strand == "+" else (ql - qe, ql - qs)
            ops = re.findall(r"(\d+)([MIDNSHP=X])", cigar)
            blocks: list[list[int]] = []
            for n, op in ops:
                n = int(n)
                if op in "M=X":
                    blocks.append([n, 0, 0])
                elif op in "I":
                    if blocks:
                        blocks[-1][2] += n
                elif op in "D N":
                    if blocks:
                        blocks[-1][1] += n
            if not blocks:
                continue
            score = nm
            h = (
                f"chain {score} {t} {tl} + {ts} {te} "
                f"{q} {ql} {strand} {qstart} {qend} {cid}"
            )
            chains.append((t, ts, h, blocks))
            cid += 1
    chains.sort(key=lambda z: (z[0], z[1]))
    return chains


def write_chains(
    chains: list[tuple[str, int, str, list[list[int]]]], output: str
) -> None:
    with open(output, "w") as out:
        for _, _, h, bs in chains:
            out.write(h + "\n")
            for i, (size, dt, dq) in enumerate(bs):
                if i == len(bs) - 1:
                    out.write(f"{size}\n")
                else:
                    out.write(f"{size} {dt} {dq}\n")
            out.write("\n")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("paf")
    ap.add_argument("output")
    ap.add_argument("--min-mapq", type=int, default=0)
    ap.add_argument("--min-aln", type=int, default=1000)
    ap.add_argument("--min-id", type=float, default=0.0)
    a = ap.parse_args()
    write_chains(paf_to_chains(a.paf, a.min_mapq, a.min_aln, a.min_id), a.output)


if __name__ == "__main__":
    main()
