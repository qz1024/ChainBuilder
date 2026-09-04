#!/usr/bin/env python3
"""Detect target gaps, classify, cascade-rescue, filter, emit rescue chain.

Gaps = holes in *aligned blocks* on chain t (query genome), not chain-header
spans. Header ts–te can look continuous while block dt gaps leave hard regions.

Cascade (stop at first usable chain):
  unique: high-sens minimap2 → mm2 -f0 → nucmer --maxmatch → LASTZ(soft)
  repeat/NCP: mm2 -f0 → nucmer → LASTZ(soft)
  terminal: same as unique
  no_anchor: skip

ponytail: repeat class without masker = escalate after weak/multi mm2;
ceiling = miss true unique low-id regions (upgrade: WindowMasker/TRF bed).
"""
from __future__ import annotations

import argparse
import multiprocessing as mp
import os
import subprocess
import sys
from concurrent.futures import (
    ProcessPoolExecutor,
    wait,
    FIRST_COMPLETED,
)
from contextlib import contextmanager
from dataclasses import dataclass

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paf2chain import paf_to_chains, write_chains  # noqa: E402
from unstitch_coords import load_map  # noqa: E402


def faidx(fa: str, name: str, s: int, e: int, out: str) -> None:
    reg = f"{name}:{s + 1}-{e}"
    p = subprocess.run(
        ["samtools", "faidx", fa, reg],
        stdout=subprocess.PIPE,
        check=True,
        text=True,
    )
    lines = p.stdout.splitlines(True)
    if lines and lines[0].startswith(">"):
        lines[0] = f">{name}\n"
    with open(out, "w") as h:
        h.writelines(lines)


def offset_chain(
    src: str, dst: str, tn: str, qn: str, to: int, qo: int, ts: int, qs: int
) -> None:
    with open(src) as i, open(dst, "w") as o:
        for l in i:
            if l.startswith("chain "):
                x = l.split()
                x[2] = tn
                x[3] = str(ts)
                x[5] = str(int(x[5]) + to)
                x[6] = str(int(x[6]) + to)
                x[7] = qn
                x[8] = str(qs)
                ls, le = int(x[10]), int(x[11])
                if x[9] == "-":
                    x[10] = str(qs - (le + qo))
                    x[11] = str(qs - (ls + qo))
                else:
                    x[10] = str(ls + qo)
                    x[11] = str(le + qo)
                l = " ".join(x) + "\n"
            o.write(l)


def chain_has_blocks(path: str) -> bool:
    with open(path) as f:
        for line in f:
            if line.startswith("chain "):
                return True
    return False


def axt_has_blocks(path: str) -> bool:
    with open(path) as f:
        for line in f:
            if line.strip() and not line.startswith("#"):
                return True
    return False


def parse_chains(path: str):
    """Yield chains with aligned blocks: blocks = [(t0,t1,q0,q1), ...] (q0<q1)."""
    with open(path) as f:
        cur = None
        t = q = None
        q_sign = 1
        for line in f:
            if line.startswith("chain "):
                if cur is not None:
                    yield cur
                x = line.split()
                q_strand = x[9]
                qs, qe = int(x[10]), int(x[11])
                if q_strand == "+":
                    q = qs
                    q_sign = 1
                else:
                    q = qe
                    q_sign = -1
                t = int(x[5])
                cur = {
                    "t": x[2],
                    "tl": int(x[3]),
                    "ts": int(x[5]),
                    "te": int(x[6]),
                    "q": x[7],
                    "ql": int(x[8]),
                    "qstrand": q_strand,
                    "qs": qs,
                    "qe": qe,
                    "score": int(float(x[1])),
                    "blocks": [],
                }
            elif not line.strip():
                if cur is not None:
                    yield cur
                    cur = None
                    t = q = None
            elif cur is not None and line and line[0].isdigit():
                parts = line.split()
                size = int(parts[0])
                if size > 0:
                    if q_sign > 0:
                        cur["blocks"].append((t, t + size, q, q + size))
                    else:
                        cur["blocks"].append((t, t + size, q - size, q))
                    t += size
                    q += q_sign * size
                if len(parts) == 3:
                    t += int(parts[1])
                    q += q_sign * int(parts[2])
        if cur is not None:
            yield cur


def merge_intervals(iv):
    if not iv:
        return []
    iv = sorted(iv)
    out = [list(iv[0])]
    for s, e in iv[1:]:
        if s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def gaps_from_coverage(covered, length, min_gap):
    gaps = []
    cur = 0
    for s, e in covered:
        if s - cur >= min_gap:
            gaps.append((cur, s))
        cur = max(cur, e)
    if length - cur >= min_gap:
        gaps.append((cur, length))
    return gaps


@dataclass
class GapJob:
    t: str
    tl: int
    t0: int
    t1: int
    q: str
    ql: int
    q0: int
    q1: int
    klass: str  # unique|repeat|ncp|terminal|no_anchor
    qstrand: str


def _is_ncp_name(name: str) -> bool:
    return name.startswith("chrNCP-") or name.startswith("NCP")


def build_gap_jobs(
    chains,
    min_gap: int,
    flank: int,
    max_win: int,
    stitch_by,  # unused; NCP classified by chrom name
    target_sizes: dict[str, int],  # t = query genome sizes
    query_sizes: dict[str, int],  # q = ref sizes
    gap_axis: str = "t",
) -> list[GapJob]:
    """Find block-coverage gaps on chain t (default) or q (query-side stitch)."""
    if gap_axis == "q":
        return _build_gap_jobs_on_q(
            chains, min_gap, flank, max_win, target_sizes, query_sizes
        )
    return _build_gap_jobs_on_t(
        chains, min_gap, flank, max_win, target_sizes, query_sizes
    )


def _build_gap_jobs_on_t(
    chains,
    min_gap: int,
    flank: int,
    max_win: int,
    target_sizes: dict[str, int],
    query_sizes: dict[str, int],
) -> list[GapJob]:
    """Gaps on query(t) — used when NP+NCP is ref (ak58→panref)."""
    by_t: dict[str, list] = {}
    for c in chains:
        for t0, t1, q0, q1 in c.get("blocks") or []:
            by_t.setdefault(c["t"], []).append(
                {
                    "t0": t0,
                    "t1": t1,
                    "q": c["q"],
                    "ql": c["ql"],
                    "q0": q0,
                    "q1": q1,
                    "qstrand": c["qstrand"],
                    "score": c["score"],
                }
            )

    jobs: list[GapJob] = []
    for t, tl in target_sizes.items():
        bl = by_t.get(t, [])
        covered = merge_intervals([(b["t0"], b["t1"]) for b in bl])
        bl_sorted = sorted(bl, key=lambda b: b["t0"])
        for g0, g1 in gaps_from_coverage(covered, tl, min_gap):
            left = right = None
            for b in bl_sorted:
                if b["t1"] <= g0:
                    left = b
                if b["t0"] >= g1 and right is None:
                    right = b
                    break

            terminal = g0 == 0 or g1 == tl
            if not left and not right:
                jobs.append(GapJob(t, tl, g0, g1, "", 0, 0, 0, "no_anchor", "+"))
                continue

            if left and right and left["q"] == right["q"]:
                q, ql, qstrand = left["q"], left["ql"], left["qstrand"]
                if qstrand == "+":
                    qq0 = max(0, left["q1"] - flank)
                    qq1 = min(ql, right["q0"] + flank)
                else:
                    qq0 = max(0, min(left["q0"], right["q0"]) - flank)
                    qq1 = min(ql, max(left["q1"], right["q1"]) + flank)
            elif left:
                q, ql, qstrand = left["q"], left["ql"], left["qstrand"]
                span = g1 - g0
                if qstrand == "+":
                    qq0 = max(0, left["q1"] - flank)
                    qq1 = min(ql, left["q1"] + span + flank)
                else:
                    qq0 = max(0, left["q0"] - span - flank)
                    qq1 = min(ql, left["q1"] + flank)
            else:
                q, ql, qstrand = right["q"], right["ql"], right["qstrand"]
                span = g1 - g0
                if qstrand == "+":
                    qq0 = max(0, right["q0"] - span - flank)
                    qq1 = min(ql, right["q0"] + flank)
                else:
                    qq0 = max(0, right["q0"] - flank)
                    qq1 = min(ql, right["q1"] + span + flank)

            if q in query_sizes:
                ql = query_sizes[q]
                qq1 = min(qq1, ql)

            if qq1 - qq0 < 50:
                jobs.append(GapJob(t, tl, g0, g1, "", 0, 0, 0, "no_anchor", "+"))
                continue

            is_ncp = _is_ncp_name(q)
            if left and _is_ncp_name(left["q"]):
                is_ncp = True
            if right and _is_ncp_name(right["q"]):
                is_ncp = True
            if is_ncp:
                klass = "ncp"
            elif terminal:
                klass = "terminal"
            else:
                klass = "unique"

            tpos = g0
            while tpos < g1:
                tt1 = min(g1, tpos + max_win)
                span = tt1 - tpos
                max_q = max(max_win, span + 2 * flank)
                if g1 > g0 and qq1 > qq0:
                    frac0 = (tpos - g0) / (g1 - g0)
                    frac1 = (tt1 - g0) / (g1 - g0)
                    q0 = qq0 + int((qq1 - qq0) * frac0)
                    q1 = qq0 + int((qq1 - qq0) * frac1)
                    if q1 - q0 < 50:
                        q0, q1 = qq0, qq1
                else:
                    q0, q1 = qq0, qq1
                if q1 - q0 > max_q:
                    mid = (q0 + q1) // 2
                    half = max_q // 2
                    q0, q1 = max(0, mid - half), min(ql, mid + half)
                jobs.append(
                    GapJob(t, tl, tpos, tt1, q, ql, q0, q1, klass, qstrand)
                )
                tpos = tt1
    return jobs


def _build_gap_jobs_on_q(
    chains,
    min_gap: int,
    flank: int,
    max_win: int,
    target_sizes: dict[str, int],
    query_sizes: dict[str, int],
) -> list[GapJob]:
    """Gaps on ref(q) — used when NP+NCP is query (panref→ZM16)."""
    by_q: dict[str, list] = {}
    for c in chains:
        for t0, t1, q0, q1 in c.get("blocks") or []:
            by_q.setdefault(c["q"], []).append(
                {
                    "q0": q0,
                    "q1": q1,
                    "t": c["t"],
                    "tl": c["tl"],
                    "t0": t0,
                    "t1": t1,
                    "qstrand": c["qstrand"],
                    "score": c["score"],
                }
            )

    jobs: list[GapJob] = []
    for q, ql in query_sizes.items():
        bl = by_q.get(q, [])
        covered = merge_intervals([(b["q0"], b["q1"]) for b in bl])
        bl_sorted = sorted(bl, key=lambda b: b["q0"])
        for g0, g1 in gaps_from_coverage(covered, ql, min_gap):
            left = right = None
            for b in bl_sorted:
                if b["q1"] <= g0:
                    left = b
                if b["q0"] >= g1 and right is None:
                    right = b
                    break

            terminal = g0 == 0 or g1 == ql
            if not left and not right:
                jobs.append(GapJob("", 0, 0, 0, q, ql, g0, g1, "no_anchor", "+"))
                continue

            # map ref-gap → query(t) window via flanks (t may be NP or NCP)
            if left and right and left["t"] == right["t"]:
                t, tl, qstrand = left["t"], left["tl"], left["qstrand"]
                if left["t1"] <= right["t0"]:
                    tt0 = max(0, left["t1"] - flank)
                    tt1 = min(tl, right["t0"] + flank)
                else:
                    tt0 = max(0, min(left["t0"], right["t0"]) - flank)
                    tt1 = min(tl, max(left["t1"], right["t1"]) + flank)
            elif left:
                t, tl, qstrand = left["t"], left["tl"], left["qstrand"]
                span = g1 - g0
                tt0 = max(0, left["t1"] - flank)
                tt1 = min(tl, left["t1"] + span + flank)
            else:
                t, tl, qstrand = right["t"], right["tl"], right["qstrand"]
                span = g1 - g0
                tt0 = max(0, right["t0"] - span - flank)
                tt1 = min(tl, right["t0"] + flank)

            if t in target_sizes:
                tl = target_sizes[t]
                tt1 = min(tt1, tl)

            if tt1 - tt0 < 50:
                jobs.append(GapJob("", 0, 0, 0, q, ql, g0, g1, "no_anchor", "+"))
                continue

            # NCP classified by query(t) flank name when NP+NCP is query
            is_ncp = _is_ncp_name(t)
            if left and _is_ncp_name(left["t"]):
                is_ncp = True
            if right and _is_ncp_name(right["t"]):
                is_ncp = True
            if is_ncp:
                klass = "ncp"
            elif terminal:
                klass = "terminal"
            else:
                klass = "unique"

            qpos = g0
            while qpos < g1:
                qq1 = min(g1, qpos + max_win)
                span = qq1 - qpos
                max_t = max(max_win, span + 2 * flank)
                near_left = (qpos - g0) <= (g1 - qq1)
                if left and (near_left or not right):
                    t0 = max(0, left["t1"] - flank)
                    t1 = min(tl, left["t1"] + span + flank)
                elif right:
                    t0 = max(0, right["t0"] - span - flank)
                    t1 = min(tl, right["t0"] + flank)
                else:
                    t0, t1 = tt0, tt1
                if t1 - t0 > max_t:
                    mid = (t0 + t1) // 2
                    half = max_t // 2
                    t0, t1 = max(0, mid - half), min(tl, mid + half)
                if t1 - t0 < 50:
                    t0, t1 = tt0, min(tl, tt0 + max_t)
                jobs.append(
                    GapJob(t, tl, t0, t1, q, ql, qpos, qq1, klass, qstrand)
                )
                qpos = qq1
    return jobs


def read_bed(path: str) -> list[tuple[str, int, int]]:
    """Return (chrom, start0, end0) from BED/TSV; ignore track lines / comments."""
    out: list[tuple[str, int, int]] = []
    with open(path) as f:
        for line in f:
            if not line.strip() or line.startswith("#") or line.startswith("track"):
                continue
            x = line.split()
            if len(x) < 3:
                continue
            try:
                s, e = int(x[1]), int(x[2])
            except ValueError:
                continue
            if e > s:
                out.append((x[0], s, e))
    return out


def _dedupe_jobs(jobs: list[GapJob]) -> list[GapJob]:
    seen: set[tuple] = set()
    out: list[GapJob] = []
    for j in jobs:
        key = (j.t, j.t0, j.t1, j.q, j.q0, j.q1, j.klass)
        if key in seen:
            continue
        seen.add(key)
        out.append(j)
    return out


def _jobs_for_interval_on_t(
    g0: int,
    g1: int,
    t: str,
    tl: int,
    bl_sorted: list,
    flank: int,
    max_win: int,
    query_sizes: dict[str, int],
) -> list[GapJob]:
    """Build GapJob tiles for a forced [g0,g1) on chain-t using flanking blocks."""
    left = right = None
    for b in bl_sorted:
        if b["t1"] <= g0:
            left = b
        if b["t0"] >= g1 and right is None:
            right = b
            break
    terminal = g0 == 0 or g1 == tl
    if not left and not right:
        return [GapJob(t, tl, g0, g1, "", 0, 0, 0, "no_anchor", "+")]

    if left and right and left["q"] == right["q"]:
        q, ql, qstrand = left["q"], left["ql"], left["qstrand"]
        if qstrand == "+":
            qq0 = max(0, left["q1"] - flank)
            qq1 = min(ql, right["q0"] + flank)
        else:
            qq0 = max(0, min(left["q0"], right["q0"]) - flank)
            qq1 = min(ql, max(left["q1"], right["q1"]) + flank)
    elif left:
        q, ql, qstrand = left["q"], left["ql"], left["qstrand"]
        span = g1 - g0
        if qstrand == "+":
            qq0 = max(0, left["q1"] - flank)
            qq1 = min(ql, left["q1"] + span + flank)
        else:
            qq0 = max(0, left["q0"] - span - flank)
            qq1 = min(ql, left["q1"] + flank)
    else:
        q, ql, qstrand = right["q"], right["ql"], right["qstrand"]
        span = g1 - g0
        if qstrand == "+":
            qq0 = max(0, right["q0"] - span - flank)
            qq1 = min(ql, right["q0"] + flank)
        else:
            qq0 = max(0, right["q0"] - flank)
            qq1 = min(ql, right["q1"] + span + flank)

    if q in query_sizes:
        ql = query_sizes[q]
        qq1 = min(qq1, ql)
    if qq1 - qq0 < 50:
        return [GapJob(t, tl, g0, g1, "", 0, 0, 0, "no_anchor", "+")]

    is_ncp = _is_ncp_name(q)
    if left and _is_ncp_name(left["q"]):
        is_ncp = True
    if right and _is_ncp_name(right["q"]):
        is_ncp = True
    if is_ncp:
        klass = "ncp"
    elif terminal:
        klass = "terminal"
    else:
        klass = "unique"

    jobs: list[GapJob] = []
    tpos = g0
    while tpos < g1:
        tt1 = min(g1, tpos + max_win)
        span = tt1 - tpos
        max_q = max(max_win, span + 2 * flank)
        if g1 > g0 and qq1 > qq0:
            frac0 = (tpos - g0) / (g1 - g0)
            frac1 = (tt1 - g0) / (g1 - g0)
            q0 = qq0 + int((qq1 - qq0) * frac0)
            q1 = qq0 + int((qq1 - qq0) * frac1)
            if q1 - q0 < 50:
                q0, q1 = qq0, qq1
        else:
            q0, q1 = qq0, qq1
        if q1 - q0 > max_q:
            mid = (q0 + q1) // 2
            half = max_q // 2
            q0, q1 = max(0, mid - half), min(ql, mid + half)
        jobs.append(GapJob(t, tl, tpos, tt1, q, ql, q0, q1, klass, qstrand))
        tpos = tt1
    return jobs


def jobs_from_force_bed(
    bed_path: str,
    chains,
    flank: int,
    max_win: int,
    target_sizes: dict[str, int],
    query_sizes: dict[str, int],
    gap_axis: str = "t",
) -> list[GapJob]:
    """Force-rescue BED intervals on gap-axis (ignore min-gap; still need anchors)."""
    if gap_axis != "t":
        # q-axis force-bed: map BED on q to jobs via existing q builder by
        # temporarily treating each bed as a synthetic coverage hole.
        # Practical path: convert each interval into a mini gap list on q.
        return _jobs_from_force_bed_on_q(
            bed_path, chains, flank, max_win, target_sizes, query_sizes
        )

    by_t: dict[str, list] = {}
    for c in chains:
        t = c["t"]
        tl = c["tl"]
        for t0, t1, q0, q1 in c["blocks"]:
            by_t.setdefault(t, []).append(
                {
                    "t0": t0,
                    "t1": t1,
                    "q": c["q"],
                    "ql": c["ql"],
                    "q0": min(q0, q1),
                    "q1": max(q0, q1),
                    "qstrand": c["qstrand"],
                }
            )
    jobs: list[GapJob] = []
    for chrom, s, e in read_bed(bed_path):
        tl = target_sizes.get(chrom)
        if tl is None:
            print(f"WARN force-bed: {chrom} not in target-sizes; skip", flush=True)
            continue
        s = max(0, min(s, tl))
        e = max(0, min(e, tl))
        if e - s < 50:
            continue
        bl = by_t.get(chrom, [])
        bl_sorted = sorted(bl, key=lambda b: b["t0"])
        jobs.extend(
            _jobs_for_interval_on_t(
                s, e, chrom, tl, bl_sorted, flank, max_win, query_sizes
            )
        )
    return jobs


def _jobs_from_force_bed_on_q(
    bed_path: str,
    chains,
    flank: int,
    max_win: int,
    target_sizes: dict[str, int],
    query_sizes: dict[str, int],
) -> list[GapJob]:
    """Force-bed when gap-axis=q: BED is on ref/q; reuse q-gap job builder logic."""
    # Build synthetic coverage = all blocks except forced intervals → then
    # call gaps... Simpler: for each bed, invent left/right from q-sorted blocks.
    by_q: dict[str, list] = {}
    for c in chains:
        for t0, t1, q0, q1 in c["blocks"]:
            qa, qb = (q0, q1) if q0 < q1 else (q1, q0)
            by_q.setdefault(c["q"], []).append(
                {
                    "q0": qa,
                    "q1": qb,
                    "t": c["t"],
                    "tl": c["tl"],
                    "t0": t0,
                    "t1": t1,
                    "qstrand": c["qstrand"],
                    "ql": c["ql"],
                }
            )
    jobs: list[GapJob] = []
    for chrom, s, e in read_bed(bed_path):
        ql = query_sizes.get(chrom)
        if ql is None:
            print(f"WARN force-bed: {chrom} not in query-sizes; skip", flush=True)
            continue
        s = max(0, min(s, ql))
        e = max(0, min(e, ql))
        if e - s < 50:
            continue
        # Use build_gap_jobs on a fake chain set that has a hole exactly at [s,e)
        # by calling the public builder with min_gap=1 on chains as-is won't force
        # covered regions. Instead tile with flanking q-blocks:
        bl = sorted(by_q.get(chrom, []), key=lambda b: b["q0"])
        left = right = None
        for b in bl:
            if b["q1"] <= s:
                left = b
            if b["q0"] >= e and right is None:
                right = b
                break
        if not left and not right:
            jobs.append(GapJob("", 0, 0, 0, chrom, ql, s, e, "no_anchor", "+"))
            continue
        # Prefer left anchor's t chrom for window
        anc = left or right
        t, tl, qstrand = anc["t"], anc["tl"], anc["qstrand"]
        span = e - s
        if left and right and left["t"] == right["t"]:
            if qstrand == "+":
                tt0 = max(0, left["t1"] - flank)
                tt1 = min(tl, right["t0"] + flank)
            else:
                tt0 = max(0, min(left["t0"], right["t0"]) - flank)
                tt1 = min(tl, max(left["t1"], right["t1"]) + flank)
        elif left:
            if qstrand == "+":
                tt0 = max(0, left["t1"] - flank)
                tt1 = min(tl, left["t1"] + span + flank)
            else:
                tt0 = max(0, left["t0"] - span - flank)
                tt1 = min(tl, left["t1"] + flank)
        else:
            if qstrand == "+":
                tt0 = max(0, right["t0"] - span - flank)
                tt1 = min(tl, right["t0"] + flank)
            else:
                tt0 = max(0, right["t0"] - flank)
                tt1 = min(tl, right["t1"] + span + flank)
        if tt1 - tt0 < 50:
            jobs.append(GapJob("", 0, 0, 0, chrom, ql, s, e, "no_anchor", "+"))
            continue
        is_ncp = _is_ncp_name(chrom) or _is_ncp_name(t)
        klass = "ncp" if is_ncp else ("terminal" if s == 0 or e == ql else "unique")
        qpos = s
        while qpos < e:
            qq1 = min(e, qpos + max_win)
            jobs.append(GapJob(t, tl, tt0, tt1, chrom, ql, qpos, qq1, klass, qstrand))
            qpos = qq1
    return jobs


def _self_check() -> None:
    """Tiny synthetic chain: block holes on t and on q."""
    import tempfile

    text = (
        "chain 100 chrT 100000 + 0 40000 chrQ 80000 + 0 35000 1\n"
        "10000 12000 5000\n"  # align 10k, skip 12k on t, 5k on q
        "15000\n"
        "\n"
    )
    with tempfile.NamedTemporaryFile("w", delete=False) as h:
        h.write(text)
        path = h.name
    try:
        chains = list(parse_chains(path))
        assert len(chains) == 1 and len(chains[0]["blocks"]) == 2
        jobs = build_gap_jobs(
            chains,
            min_gap=10000,
            flank=1000,
            max_win=500000,
            stitch_by=None,
            target_sizes={"chrT": 100000},
            query_sizes={"chrQ": 80000},
            gap_axis="t",
        )
        runnable = [j for j in jobs if j.klass != "no_anchor"]
        assert any(j.t0 == 10000 and j.t1 == 22000 for j in runnable), runnable[:5]
        jobs_q = build_gap_jobs(
            chains,
            min_gap=4000,
            flank=1000,
            max_win=500000,
            stitch_by=None,
            target_sizes={"chrT": 100000},
            query_sizes={"chrQ": 80000},
            gap_axis="q",
        )
        run_q = [j for j in jobs_q if j.klass != "no_anchor"]
        # blocks cover q 0-10000 and 15000-30000 → gap 10000-15000 (5k)
        assert any(j.q0 == 10000 and j.q1 == 15000 for j in run_q), run_q[:5]
        forced = jobs_from_force_bed(
            path,  # not a bed — skip via empty read; use tempfile bed instead
            chains,
            flank=1000,
            max_win=500000,
            target_sizes={"chrT": 100000},
            query_sizes={"chrQ": 80000},
            gap_axis="t",
        )
        # path is chain file not bed → 0 jobs ok
        assert isinstance(forced, list)
        with tempfile.NamedTemporaryFile("w", delete=False) as hb:
            hb.write("chrT\t10000\t22000\n")
            bedp = hb.name
        forced2 = jobs_from_force_bed(
            bedp,
            chains,
            flank=1000,
            max_win=500000,
            target_sizes={"chrT": 100000},
            query_sizes={"chrQ": 80000},
            gap_axis="t",
        )
        assert any(j.klass != "no_anchor" for j in forced2), forced2
        assert not soft_needs_chunk(100_000, 100_000)
        assert soft_needs_chunk(540_000, 500_000)
        tiles = _tile_1d(540_000)
        assert tiles[0] == (0, SOFT_ALIGN_CHUNK)
        assert tiles[-1][1] == 540_000
        assert all(b - a <= SOFT_ALIGN_CHUNK for a, b in tiles)
        # 50kb/5kb → more tiles than old 100kb/10kb (was 6 on 540kb)
        assert len(tiles) >= 11
        print("OK: rescue_gaps block-gap self-check")
    finally:
        os.unlink(path)
        try:
            os.unlink(bedp)
        except Exception:
            pass


def _run(cmd, timeout=None, **kw):
    # ponytail: default timeout kills hung blat/lastz; ceiling → raise --step-timeout
    if timeout is None:
        timeout = _STEP_TIMEOUT
    return subprocess.run(cmd, check=True, timeout=timeout, **kw)


_STEP_TIMEOUT = 600  # seconds per aligner step; overridden in main()
# Cross-process cap on concurrent lastz (set via ProcessPool initializer).
_LASTZ_SLOTS = None


def _init_worker(lastz_slots) -> None:
    global _LASTZ_SLOTS
    _LASTZ_SLOTS = lastz_slots


@contextmanager
def _lastz_slot():
    """Serialize lastz across ProcessPool workers so tiles don't thrash CPUs."""
    s = _LASTZ_SLOTS
    if s is None:
        yield
        return
    s.acquire()
    try:
        yield
    finally:
        s.release()


def try_mm2(tf, qf, out_paf, threads, f_frac, preset="asm20") -> bool:
    args = [
        "minimap2",
        "-x",
        preset,
        "-c",
        "--cs=long",
        "-t",
        str(max(1, threads)),
    ]
    if f_frac is None:
        args += ["-f", "0"]
    else:
        args += ["-f", str(f_frac)]
    with open(out_paf, "w") as h:
        try:
            _run(args + [tf, qf], stdout=h, stderr=subprocess.DEVNULL)
        except (subprocess.CalledProcessError, subprocess.TimeoutExpired):
            return False
    return os.path.getsize(out_paf) > 0


def paf_is_weak(paf: str, min_mapq: int = 10) -> bool:
    """True if empty, all low MAPQ, or many primary-ish hits (repeat-like)."""
    n = 0
    low = 0
    with open(paf) as f:
        for line in f:
            if not line.strip():
                continue
            x = line.split("\t")
            if len(x) < 12:
                continue
            n += 1
            if int(x[11]) < min_mapq:
                low += 1
    if n == 0:
        return True
    if low == n:
        return True
    if n >= 5:
        return True
    return False


def paf_to_global_chain(paf, gc, t, q, t0, q0, tl, ql, min_aln=100) -> bool:
    tmp = gc + ".local.chain"
    chains = paf_to_chains(paf, min_mapq=0, min_aln=min_aln, min_id=0.0)
    if not chains:
        return False
    write_chains(chains, tmp)
    # offset each chain — paf2chain uses local fa names/lengths; rewrite via offset
    # Local FA headers are t/q bare names with local lengths; offset_chain fixes.
    offset_chain(tmp, gc, t, q, t0, q0, tl, ql)
    return chain_has_blocks(gc)

def _read_fa(path: str) -> tuple[str, str]:
    name, chunks = "", []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
    return name, "".join(chunks).upper()


def _revcomp(s: str) -> str:
    return s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def _apply_delta(
    tseq: str,
    qseq: str,
    rs: int,
    re: int,
    qs: int,
    deltas: list[int],
    plus: bool,
) -> tuple[str, str]:
    """Build gapped strings from MUMmer delta (1-based inclusive rs..re)."""
    t_pos = rs - 1
    q_pos = qs - 1
    q_step = 1 if plus else -1
    ta: list[str] = []
    qa: list[str] = []

    def qbase() -> str:
        c = qseq[q_pos]
        return c if plus else _revcomp(c)

    for d in deltas:
        dist = abs(d)
        for _ in range(dist - 1):
            ta.append(tseq[t_pos])
            t_pos += 1
            qa.append(qbase())
            q_pos += q_step
        if d > 0:
            ta.append("-")
            qa.append(qbase())
            q_pos += q_step
        else:
            ta.append(tseq[t_pos])
            t_pos += 1
            qa.append("-")
    while t_pos < re:
        ta.append(tseq[t_pos])
        t_pos += 1
        qa.append(qbase())
        q_pos += q_step
    return "".join(ta), "".join(qa)


def delta_to_axt(delta: str, tf: str, qf: str, out_axt: str, min_len: int = 100) -> bool:
    """MUMmer .delta → axt without delta2axt."""
    _, tseq = _read_fa(tf)
    _, qseq = _read_fa(qf)
    n_out = 0
    with open(delta) as fi, open(out_axt, "w") as fo:
        next(fi, None)
        next(fi, None)
        ref = qry = "seq"
        for line in fi:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                p = line[1:].split()
                ref, qry = p[0], p[1]
                continue
            parts = line.split()
            if len(parts) < 7:
                continue
            rs, re, qs, qe = (int(parts[0]), int(parts[1]), int(parts[2]), int(parts[3]))
            deltas: list[int] = []
            for dline in fi:
                d = dline.strip()
                if d == "0":
                    break
                if d:
                    deltas.append(int(d))
            if abs(re - rs) + 1 < min_len:
                continue
            plus = qs <= qe
            try:
                t_aln, q_aln = _apply_delta(tseq, qseq, rs, re, qs, deltas, plus)
            except IndexError:
                continue
            if not t_aln or len(t_aln) != len(q_aln):
                continue
            strand = "+" if plus else "-"
            q_lo, q_hi = (qs, qe) if plus else (qe, qs)
            fo.write(f"{n_out} {ref} {rs} {re} {qry} {q_lo} {q_hi} {strand} 1000\n")
            fo.write(t_aln + "\n")
            fo.write(q_aln + "\n\n")
            n_out += 1
    return n_out > 0


def try_nucmer(tf, qf, out_axt, work) -> bool:
    prefix = os.path.join(work, "nuc")
    try:
        _run(
            ["nucmer", "--maxmatch", "-p", prefix, tf, qf],
            stderr=subprocess.DEVNULL,
        )
        delta = prefix + ".delta"
        if not os.path.isfile(delta) or os.path.getsize(delta) < 10:
            return False
        return delta_to_axt(delta, tf, qf, out_axt)
    except (subprocess.CalledProcessError, subprocess.TimeoutExpired, OSError, ValueError):
        return False


def try_lastz(tf, qf, out_axt) -> bool:
    # ponytail: default lastz identity/coverage too strict for wheat hard gaps
    # (0 hits); soft thresh matches what recovers former fail windows. Ceiling =
    # more weak HSPs → rely on filter_chain_vs_anchors + PreNet.
    try:
        with _lastz_slot():
            with open(out_axt, "w") as h:
                _run(
                    [
                        "lastz",
                        tf,
                        qf,
                        "--format=axt",
                        "--identity=40",
                        "--coverage=1",
                        "--hspthresh=300",
                        "--gappedthresh=300",
                        "--ydrop=10000",
                    ],
                    stdout=h,
                    stderr=subprocess.DEVNULL,
                )
        return axt_has_blocks(out_axt)
    except (subprocess.CalledProcessError, subprocess.TimeoutExpired):
        return False


# Soft lastz only when t*q <= this; larger windows skip lastz (too slow to tile).
SOFT_ALIGN_MAX_PROD = 20_000_000_000
SOFT_ALIGN_CHUNK = 50_000  # self-check / docs only (tiling disabled)
SOFT_ALIGN_OVERLAP = 5_000


def soft_needs_chunk(t_bp: int, q_bp: int) -> bool:
    return t_bp * q_bp > SOFT_ALIGN_MAX_PROD


def _tile_1d(
    n: int, chunk: int = SOFT_ALIGN_CHUNK, overlap: int = SOFT_ALIGN_OVERLAP
) -> list[tuple[int, int]]:
    if n <= chunk:
        return [(0, n)]
    step = max(1, chunk - overlap)
    out: list[tuple[int, int]] = []
    i = 0
    while True:
        j = min(n, i + chunk)
        out.append((i, j))
        if j >= n:
            return out
        i += step


def try_soft_align_chunked(
    step: str,
    tf: str,
    qf: str,
    work: str,
    job: GapJob,
    n: int,
    ax: str,
    lc: str,
    gc: str,
    *,
    blat_min_score: int = 100,
    blat_min_identity: int = 98,
    chunk_workers: int = 8,
) -> bool:
    """Run lastz/blat on short windows only.

    If t*q > SOFT_ALIGN_MAX_PROD, skip (tiled soft lastz too slow on wheat).
    """
    # lengths from job coords (avoid re-read); fa must match faidx window
    t_bp = job.t1 - job.t0
    q_bp = job.q1 - job.q0
    if soft_needs_chunk(t_bp, q_bp):
        print(
            f"[{n:06d}] skip {step} too long "
            f"(t={t_bp} q={q_bp} prod={t_bp * q_bp} > {SOFT_ALIGN_MAX_PROD})",
            flush=True,
        )
        return False

    if step == "blat":
        psl = ax
        if not try_blat(
            tf, qf, psl, min_score=blat_min_score, min_identity=blat_min_identity
        ):
            return False
        return psl_to_global(
            psl, tf, qf, lc, gc, job.t, job.q, job.t0, job.q0, job.tl, job.ql
        )
    if not try_lastz(tf, qf, ax):
        return False
    return axt_to_global(
        ax, tf, qf, lc, gc, job.t, job.q, job.t0, job.q0, job.tl, job.ql
    )


def psl_has_alignments(path: str) -> bool:
    with open(path) as f:
        for line in f:
            if line.strip() and not line.startswith("psLayout"):
                return True
    return False


def try_blat(tf, qf, out_psl, min_score: int = 100, min_identity: int = 98) -> bool:
    """Local gap BLAT (no genome-wide chunking / ooc). t.fa=db, q.fa=query."""
    try:
        _run(
            [
                "blat",
                tf,
                qf,
                "-t=dna",
                "-q=dna",
                "-noHead",
                "-tileSize=11",
                f"-minScore={min_score}",
                f"-minIdentity={min_identity}",
                out_psl,
            ],
            stderr=subprocess.DEVNULL,
        )
    except (subprocess.CalledProcessError, subprocess.TimeoutExpired):
        return False
    return os.path.isfile(out_psl) and os.path.getsize(out_psl) > 0 and psl_has_alignments(
        out_psl
    )


def psl_to_global(psl, tf, qf, lc, gc, t, q, t0, q0, tl, ql) -> bool:
    try:
        _run(
            [
                "axtChain",
                "-linearGap=medium",
                "-psl",
                "-faT",
                "-faQ",
                psl,
                tf,
                qf,
                lc,
            ],
            stderr=subprocess.DEVNULL,
        )
    except (subprocess.CalledProcessError, subprocess.TimeoutExpired):
        return False
    if not chain_has_blocks(lc):
        return False
    offset_chain(lc, gc, t, q, t0, q0, tl, ql)
    return chain_has_blocks(gc)


def axt_to_global(ax, tf, qf, lc, gc, t, q, t0, q0, tl, ql) -> bool:
    try:
        _run(
            ["axtChain", "-linearGap=medium", "-faT", "-faQ", ax, tf, qf, lc],
            stderr=subprocess.DEVNULL,
        )
    except (subprocess.CalledProcessError, subprocess.TimeoutExpired):
        return False
    if not chain_has_blocks(lc):
        return False
    offset_chain(lc, gc, t, q, t0, q0, tl, ql)
    return chain_has_blocks(gc)


def filter_chain_vs_anchors(gc: str, job: GapJob, min_score: int = 1000) -> bool:
    """Keep if same chroms + score ok; prefer near expected q window.

    ponytail: flank-guessed q windows are often wrong in NCP/repeats, so
    high-score same-chrom hits far from the window are kept and left for
    PreNet/Net to arbitrate. Ceiling = more noisy remote paralog chains.
    """
    if job.klass == "ncp":
        min_score = max(min_score, 2000)
    # far from expected window but still keep if score is strong
    remote_ok = 5000 if job.klass == "ncp" else 10000
    pad = 1000000 if job.klass == "ncp" else 500000
    best = None
    with open(gc) as f:
        for line in f:
            if not line.startswith("chain "):
                continue
            x = line.split()
            score = int(float(x[1]))
            t, ts, te = x[2], int(x[5]), int(x[6])
            qn, qs, qe = x[7], int(x[10]), int(x[11])
            if t != job.t or qn != job.q:
                continue
            if score < min_score:
                continue
            ov = max(0, min(qe, job.q1) - max(qs, job.q0))
            if ov <= 0 and (job.q1 - job.q0) > 0:
                mid_q = (qs + qe) // 2
                near = job.q0 - pad <= mid_q <= job.q1 + pad
                if not near and score < remote_ok:
                    continue
            if best is None or score > best[0]:
                best = (score, line)
    return best is not None


def worker(item):
    n, job, a = item
    job: GapJob
    if job.klass == "no_anchor":
        return None, None
    d = os.path.join(a.outdir, f"{n:06d}")
    os.makedirs(d, exist_ok=True)
    gc = os.path.join(d, "global.chain")
    if a.resume and os.path.isfile(gc) and chain_has_blocks(gc):
        return gc, "resume"

    tf, qf = os.path.join(d, "t.fa"), os.path.join(d, "q.fa")
    try:
        faidx(a.target, job.t, job.t0, job.t1, tf)
        faidx(a.query, job.q, job.q0, job.q1, qf)
    except (subprocess.CalledProcessError, subprocess.TimeoutExpired, OSError) as e:
        print(f"[{n:06d}] skip faidx: {e}", flush=True)
        return None, None

    local_t = max(1, a.mm2_threads)
    preset = getattr(a, "mm2_preset", "asm20") or "asm20"
    # Always try sensitive mm2 first (incl. NCP); then -f0 → nucmer → lastz.
    steps = ["mm2_sens", "mm2_f0", "nucmer", "lastz"]

    for step in steps:
        paf = os.path.join(d, f"{step}.paf")
        ax = os.path.join(d, f"{step}.axt")
        lc = os.path.join(d, f"{step}.chain")
        print(
            f"[{n:06d}] {step} klass={job.klass} "
            f"t={job.t}:{job.t0}-{job.t1} q={job.q}:{job.q0}-{job.q1}",
            flush=True,
        )
        ok = False
        try:
            if step == "mm2_sens":
                if not try_mm2(tf, qf, paf, local_t, f_frac=0.0002, preset=preset):
                    continue
                if paf_is_weak(paf):
                    continue
                ok = paf_to_global_chain(
                    paf, gc, job.t, job.q, job.t0, job.q0, job.tl, job.ql
                )
            elif step == "mm2_f0":
                if not try_mm2(tf, qf, paf, local_t, f_frac=None, preset=preset):
                    continue
                ok = paf_to_global_chain(
                    paf, gc, job.t, job.q, job.t0, job.q0, job.tl, job.ql
                )
            elif step == "nucmer":
                if not try_nucmer(tf, qf, ax, d):
                    continue
                ok = axt_to_global(
                    ax, tf, qf, lc, gc, job.t, job.q, job.t0, job.q0, job.tl, job.ql
                )
            elif step == "lastz":
                # ponytail: ThreadPool sized to fill lastz_slots; global semaphore
                # caps total lastz across gap workers (avoids 30×7 thrash).
                cw = max(4, min(64, int(a.threads)))
                ok = try_soft_align_chunked(
                    "lastz", tf, qf, d, job, n, ax, lc, gc, chunk_workers=cw
                )
        except (subprocess.CalledProcessError, subprocess.TimeoutExpired, OSError, ValueError) as e:
            print(f"[{n:06d}] {step} err: {e}", flush=True)
            continue
        if ok and filter_chain_vs_anchors(gc, job):
            print(f"[{n:06d}] OK via {step}", flush=True)
            return gc, step
        if os.path.isfile(gc):
            os.remove(gc)
    print(f"[{n:06d}] fail after {steps}", flush=True)
    return None, None


def read_sizes(path: str) -> dict[str, int]:
    d = {}
    with open(path) as f:
        for line in f:
            if not line.strip():
                continue
            n, s = line.split()[:2]
            d[n] = int(s)
    return d


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--chain", action="append", default=[])
    p.add_argument("--target", default=None, help="chain t FA = source/query genome (ak58)")
    p.add_argument("--query", default=None, help="chain q FA = ref (NP or NP+NCP)")
    p.add_argument("--outdir", default=None)
    p.add_argument("--target-sizes", default=None, help="sizes for chain t (query genome)")
    p.add_argument(
        "--query-sizes",
        default=None,
        help="sizes for chain q (ref); gap axis when --gap-axis q",
    )
    p.add_argument(
        "--gap-axis",
        choices=("t", "q"),
        default="t",
        help="find block gaps on chain t (query; default) or q (ref; when NP+NCP is query)",
    )
    p.add_argument("--stitch-map", default=None)
    p.add_argument("--min-gap", type=int, default=2000)
    p.add_argument("--flank", type=int, default=50000)
    p.add_argument(
        "--max-win",
        type=int,
        default=200000,
        help="split long gaps into this many bp",
    )
    p.add_argument("--threads", type=int, default=4, help="parallel gap workers")
    p.add_argument(
        "--mm2-threads",
        type=int,
        default=1,
        help="minimap2 threads per gap job",
    )
    p.add_argument(
        "--mm2-preset",
        default="asm20",
        help="minimap2 -x preset for mm2_sens / mm2_f0 (default asm20)",
    )
    p.add_argument(
        "--force-bed",
        default=None,
        help="BED (chrom start end) on gap-axis; force-rescue these windows even if < min-gap",
    )
    p.add_argument("--resume", action="store_true")
    p.add_argument(
        "--step-timeout",
        type=int,
        default=600,
        help="seconds per aligner subprocess (mm2/nucmer/lastz/blat); kills hung tools",
    )
    p.add_argument("--self-check", action="store_true")
    a = p.parse_args()
    if a.self_check:
        _self_check()
        return
    global _STEP_TIMEOUT
    _STEP_TIMEOUT = max(30, int(a.step_timeout))
    missing = [
        n
        for n, attr in (
            ("--chain", a.chain),
            ("--target", a.target),
            ("--query", a.query),
            ("--outdir", a.outdir),
            ("--target-sizes", a.target_sizes),
            ("--query-sizes", a.query_sizes),
        )
        if not attr
    ]
    if missing:
        p.error("required: " + ", ".join(missing))
    os.makedirs(a.outdir, exist_ok=True)

    if a.threads >= 8 and a.mm2_threads > 1:
        print(
            f"WARN: --threads={a.threads} with --mm2-threads={a.mm2_threads} "
            f"may oversubscribe; forcing mm2-threads=1",
            flush=True,
        )
        a.mm2_threads = 1

    chains = []
    for path in a.chain:
        chains.extend(parse_chains(path))
    stitch_by = load_map(a.stitch_map) if a.stitch_map else None
    target_sizes = read_sizes(a.target_sizes)
    query_sizes = read_sizes(a.query_sizes)
    jobs = build_gap_jobs(
        chains,
        a.min_gap,
        a.flank,
        a.max_win,
        stitch_by,
        target_sizes,
        query_sizes,
        gap_axis=a.gap_axis,
    )
    if a.force_bed:
        forced = jobs_from_force_bed(
            a.force_bed,
            chains,
            a.flank,
            a.max_win,
            target_sizes,
            query_sizes,
            gap_axis=a.gap_axis,
        )
        print(f"force-bed {a.force_bed}: +{len(forced)} windows", flush=True)
        jobs = _dedupe_jobs(jobs + forced)
    n_skip_anchor = sum(1 for j in jobs if j.klass == "no_anchor")
    runnable = [j for j in jobs if j.klass != "no_anchor"]
    from collections import Counter

    axis_label = "t/query" if a.gap_axis == "t" else "q/ref"
    print(
        f"gap windows (block holes on {axis_label}): {len(jobs)} runnable={len(runnable)} "
        f"(no_anchor={n_skip_anchor}); klass={dict(Counter(j.klass for j in runnable))}; "
        f"max_win={a.max_win}; workers={a.threads}; mm2_per_job={a.mm2_threads}; "
        f"min_gap={a.min_gap}; mm2_preset={a.mm2_preset}; gap_axis={a.gap_axis}; "
        f"resume={a.resume}",
        flush=True,
    )
    print(
        "cascade: mm2_sens → mm2 -f 0 → nucmer → lastz(soft, skip if t*q too large)",
        flush=True,
    )

    items = [(i + 1, job, a) for i, job in enumerate(runnable)]
    out_chains = []
    step_ok: dict[str, int] = {}
    n_ok = n_fail = done = 0
    # per-window wall clock: cascade steps + slack. Frees the pool if a worker
    # whole-window budget: cascade + soft lastz tile grid (50kb tiles).
    job_timeout = _STEP_TIMEOUT * 40 + 120
    n_slots = max(1, int(a.threads))
    print(
        f"step_timeout={_STEP_TIMEOUT}s job_timeout={job_timeout}s "
        f"lastz_slots={n_slots} soft_chunk={SOFT_ALIGN_CHUNK}",
        flush=True,
    )

    import time

    lastz_slots = mp.Semaphore(n_slots)
    pool = ProcessPoolExecutor(
        max_workers=max(1, a.threads),
        initializer=_init_worker,
        initargs=(lastz_slots,),
    )
    try:
        futs = {pool.submit(worker, it): it[0] for it in items}
        pending = set(futs)
        started = {f: time.monotonic() for f in pending}
        while pending:
            finished, pending = wait(pending, timeout=30, return_when=FIRST_COMPLETED)
            now = time.monotonic()
            for fut in finished:
                done += 1
                try:
                    c, step = fut.result(timeout=1)
                except Exception as e:
                    n_fail += 1
                    print(f"skip future: {type(e).__name__}: {e}", flush=True)
                    continue
                if c:
                    out_chains.append(c)
                    n_ok += 1
                    step_ok[step or "?"] = step_ok.get(step or "?", 0) + 1
                else:
                    n_fail += 1
                if done % 20 == 0 or done == len(futs):
                    print(
                        f"progress {done}/{len(futs)} ok={n_ok} fail={n_fail} "
                        f"by_step={dict(sorted(step_ok.items()))}",
                        flush=True,
                    )
            # drop wedged workers so we can finish + merge
            wedged = [f for f in list(pending) if now - started[f] > job_timeout]
            for fut in wedged:
                pending.discard(fut)
                done += 1
                n_fail += 1
                n = futs.get(fut, "?")
                print(
                    f"[{n:06d}] skip future: job_timeout>{job_timeout}s "
                    f"(elapsed={now - started[fut]:.0f}s)",
                    flush=True,
                )
                fut.cancel()
                if done % 20 == 0 or done == len(futs):
                    print(
                        f"progress {done}/{len(futs)} ok={n_ok} fail={n_fail} "
                        f"by_step={dict(sorted(step_ok.items()))}",
                        flush=True,
                    )
    finally:
        # don't block forever on still-running wedges
        try:
            pool.shutdown(wait=False, cancel_futures=True)
        except TypeError:
            pool.shutdown(wait=False)
        procs = getattr(pool, "_processes", None) or []
        # py3.10 ProcessPoolExecutor: _processes may be list or dict
        if isinstance(procs, dict):
            proc_iter = list(procs.values())
        else:
            proc_iter = list(procs)
        for proc in proc_iter:
            try:
                if proc is not None and proc.is_alive():
                    proc.terminate()
            except Exception:
                pass
    out_chains.sort()
    filled = os.path.join(a.outdir, "rescue.chain")
    with open(filled, "w") as o:
        for c in out_chains:
            with open(c) as h:
                o.write(h.read())
    print(
        f"rescue ok: {n_ok}; failed: {n_fail}; by_step={dict(sorted(step_ok.items()))}; "
        f"write {filled}",
        flush=True,
    )


if __name__ == "__main__":
    main()
