#!/usr/bin/env python3
"""Offset block chains to absolute coords, concat with optional mm2 chain, score-sort + renumber."""
from __future__ import annotations

import argparse
import os
from collections import defaultdict


def parse_sizes(path: str) -> dict[str, int]:
    out = {}
    with open(path) as f:
        for line in f:
            if not line.strip():
                continue
            name, size = line.split()[:2]
            out[name] = int(size)
    return out


def read_chains_offset(
    path: str,
    src_off: int,
    tgt_off: int,
    tgt_end: int,
    src_sizes: dict[str, int],
    tgt_sizes: dict[str, int],
) -> list[tuple[int, str]]:
    """Return (score, chain_text_without_id) with absolute coords."""
    chains: list[tuple[int, str]] = []
    cur: list[str] | None = None
    score = 0
    with open(path) as f:
        for line in f:
            if line.startswith("chain "):
                if cur is not None:
                    chains.append((score, "".join(cur)))
                a = line.split()
                score = int(a[1])
                tName, tSize, tStrand = a[2], int(a[3]), a[4]
                tStart, tEnd = int(a[5]) + src_off, int(a[6]) + src_off
                qName, qStrand = a[7], a[9]
                qStart, qEnd = int(a[10]), int(a[11])
                src_full = src_sizes.get(tName, tSize)
                tgt_full = tgt_sizes.get(qName, int(a[8]))
                if qStrand == "+":
                    qStart += tgt_off
                    qEnd += tgt_off
                else:
                    # ponytail: -strand coords are from chunk end; shift by untrimmed 3' of chunk
                    qStart += tgt_full - tgt_end
                    qEnd += tgt_full - tgt_end
                hdr = (
                    f"chain {score} {tName} {src_full} {tStrand} {tStart} {tEnd} "
                    f"{qName} {tgt_full} {qStrand} {qStart} {qEnd}"
                )
                cur = [hdr + "\n"]
            elif cur is not None:
                cur.append(line)
        if cur is not None:
            chains.append((score, "".join(cur)))
    return chains


def read_chains_plain(path: str) -> list[tuple[int, str]]:
    chains: list[tuple[int, str]] = []
    cur: list[str] | None = None
    score = 0
    with open(path) as f:
        for line in f:
            if line.startswith("chain "):
                if cur is not None:
                    chains.append((score, "".join(cur)))
                a = line.split()
                score = int(a[1])
                # drop trailing id if present
                if len(a) >= 13:
                    hdr = " ".join(a[:12])
                else:
                    hdr = line.rstrip("\n")
                cur = [hdr + "\n"]
            elif cur is not None:
                cur.append(line)
        if cur is not None:
            chains.append((score, "".join(cur)))
    return chains


def write_sorted(chains: list[tuple[int, str]], out_path: str) -> int:
    chains.sort(key=lambda x: -x[0])
    with open(out_path, "w") as out:
        for i, (_score, text) in enumerate(chains, 1):
            body = text.rstrip("\n")
            first, _, rest = body.partition("\n")
            # strip any existing id
            parts = first.split()
            if len(parts) >= 13:
                first = " ".join(parts[:12])
            out.write(f"{first} {i}\n")
            if rest:
                out.write(rest + "\n")
            out.write("\n")
    return len(chains)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tsv", required=True, help="blocks.tsv from split")
    ap.add_argument("--blat-root", required=True, help="dir with <tag>/bXX/chainnet/liftover.chain")
    ap.add_argument("--mm2-chain", default="", help="optional whole-genome mm2 liftover.chain")
    ap.add_argument("--source-sizes", required=True)
    ap.add_argument("--target-sizes", required=True)
    ap.add_argument("-o", "--out", required=True, help="sorted merged chain path")
    args = ap.parse_args()

    src_sizes = parse_sizes(args.source_sizes)
    tgt_sizes = parse_sizes(args.target_sizes)

    rows = defaultdict(list)
    with open(args.tsv) as f:
        next(f)
        for line in f:
            p = line.rstrip("\n").split("\t")
            tag, bid = p[0], p[1]
            src_s, src_e = int(p[3]), int(p[4])
            tgt_s, tgt_e = int(p[6]), int(p[7])
            rows[tag].append((bid, src_s, src_e, tgt_s, tgt_e))

    all_chains: list[tuple[int, str]] = []
    if args.mm2_chain and os.path.isfile(args.mm2_chain) and os.path.getsize(args.mm2_chain) > 0:
        all_chains.extend(read_chains_plain(args.mm2_chain))
        print(f"mm2: loaded {args.mm2_chain}", flush=True)

    for tag, blocks in rows.items():
        for bid, src_s, _src_e, tgt_s, tgt_e in blocks:
            cpath = os.path.join(args.blat_root, tag, f"b{bid}", "chainnet", "liftover.chain")
            if not os.path.isfile(cpath) or os.path.getsize(cpath) == 0:
                print(f"WARN skip empty {cpath}", flush=True)
                continue
            all_chains.extend(
                read_chains_offset(cpath, src_s, tgt_s, tgt_e, src_sizes, tgt_sizes)
            )

    n = write_sorted(all_chains, args.out)
    print(f"wrote {args.out}  chains={n}", flush=True)


if __name__ == "__main__":
    main()
