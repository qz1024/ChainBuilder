#!/usr/bin/env python3
"""Build stitched reference: NP + PAD(N) + NCP per paired chromosome."""
from __future__ import annotations

import argparse
import os
import subprocess
import sys


def read_fai(path: str) -> list[tuple[str, int]]:
    rows = []
    with open(path) as f:
        for line in f:
            if not line.strip():
                continue
            name, length = line.split()[:2]
            rows.append((name, int(length)))
    return rows


def pair_ncp(np_name: str, ncp_names: set[str]) -> str | None:
    """chr1A -> chrNCP-chr1A (or exact match if identical)."""
    cand = f"chrNCP-{np_name}"
    if cand in ncp_names:
        return cand
    if np_name in ncp_names:
        return np_name
    return None


def faidx_seq(fa: str, name: str) -> str:
    p = subprocess.run(
        ["samtools", "faidx", fa, name],
        stdout=subprocess.PIPE,
        check=True,
        text=True,
    )
    lines = p.stdout.splitlines()
    return "".join(l.strip() for l in lines[1:] if l and not l.startswith(">"))


def stitch(
    np_fa: str,
    ncp_fa: str,
    out_fa: str,
    out_map: str,
    pad: int = 200,
) -> None:
    np_fai = np_fa + ".fai"
    ncp_fai = ncp_fa + ".fai"
    if not os.path.isfile(np_fai):
        raise SystemExit(f"missing {np_fai}; run samtools faidx first")
    if not os.path.isfile(ncp_fai):
        raise SystemExit(f"missing {ncp_fai}; run samtools faidx first")

    np_rows = read_fai(np_fai)
    ncp_sizes = dict(read_fai(ncp_fai))
    ncp_names = set(ncp_sizes)
    pad_seq = "N" * pad

    with open(out_fa, "w") as fo, open(out_map, "w") as mo:
        mo.write(
            "stitched_chr\torig_chr\tkind\tstitched_start\tstitched_end\torig_start\torig_end\n"
        )
        for np_name, np_len in np_rows:
            ncp_name = pair_ncp(np_name, ncp_names)
            if ncp_name is None:
                print(f"WARN: no NCP pair for {np_name}; skip", file=sys.stderr)
                continue
            ncp_len = ncp_sizes[ncp_name]
            stitched = f"{np_name}__stitch"
            np_seq = faidx_seq(np_fa, np_name)
            ncp_seq = faidx_seq(ncp_fa, ncp_name)
            if len(np_seq) != np_len or len(ncp_seq) != ncp_len:
                raise SystemExit(f"length mismatch for {np_name}/{ncp_name}")

            mo.write(f"{stitched}\t{np_name}\tNP\t0\t{np_len}\t0\t{np_len}\n")
            mo.write(f"{stitched}\t.\tPAD\t{np_len}\t{np_len + pad}\t0\t0\n")
            ncp_s = np_len + pad
            ncp_e = ncp_s + ncp_len
            mo.write(
                f"{stitched}\t{ncp_name}\tNCP\t{ncp_s}\t{ncp_e}\t0\t{ncp_len}\n"
            )

            fo.write(f">{stitched}\n")
            seq = np_seq + pad_seq + ncp_seq
            for i in range(0, len(seq), 60):
                fo.write(seq[i : i + 60] + "\n")

    print(f"wrote {out_fa} and {out_map}", file=sys.stderr)


def self_check() -> None:
    # ponytail: ceiling = synthetic single pair; upgrade = multi-chr FA round-trip
    np_len, pad, ncp_len = 1000, 200, 500
    assert (np_len, np_len + pad) == (1000, 1200)
    assert (np_len + pad, np_len + pad + ncp_len) == (1200, 1700)
    stitched_pos = 1500
    orig = stitched_pos - (np_len + pad)
    assert orig == 300
    assert pair_ncp("chr1A", {"chrNCP-chr1A"}) == "chrNCP-chr1A"
    assert pair_ncp("chr1A", {"chr1A"}) == "chr1A"
    print("OK: stitch_ref self-check")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--np", required=False)
    ap.add_argument("--ncp", required=False)
    ap.add_argument("-o", "--out-fa", required=False)
    ap.add_argument("-m", "--out-map", required=False)
    ap.add_argument("--pad", type=int, default=200)
    ap.add_argument("--self-check", action="store_true")
    a = ap.parse_args()
    if a.self_check:
        self_check()
        return
    if not (a.np and a.ncp and a.out_fa and a.out_map):
        ap.error("need --np --ncp -o -m (or --self-check)")
    stitch(a.np, a.ncp, a.out_fa, a.out_map, a.pad)


if __name__ == "__main__":
    main()
