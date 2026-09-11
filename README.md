# ChainBuilder

Stitch is **not** used when both NP and NCP are present. Instead ChainBuilder runs
**NP-only** and **NCP-only** nf-LO **in parallel** (half the CPU budget each), cascade-
rescues inside each child, then merges the two `*.liftover.chain` files. That avoids
UCSC `chainNet`'s `2^30-1` t-chrom limit and one giant mm2 target.

```
query + ref   (either side may be NP[+NCP])
  → if NP+NCP: parallel child runs (NP alone | NCP alone) → merge chains
  → if NP-only: nf-LO minimap2 → initial chain → gap rescue → PreNet/Net
  → *.liftover.chain

re-rescue (existing chain):
  *.liftover.chain → cascade fill block holes → PreNet/Net → new *.liftover.chain
```

Defaults are tuned for wheat / PanRef **bridge** internal block gaps
(`min-gap=500`, `max-win=200000`, `flank=50000`, `asm20`, `chainNet -minScore=10000`).

## Requirements

- Local [nf-LO](https://github.com/evotools/nf-LO) checkout (`--nflo`, default sibling `../nf-LO-main`) — only needed for `run`
- Conda env from [`chainbuilder.yml`](chainbuilder.yml)

```bash
conda env create -f chainbuilder.yml
conda activate chainbuilder
```

## Quick start

```bash
# ak58 → panref NP+NCP  (gaps on query/t)
./chainbuilder run \
  --ref-np  /path/to/panref_chr1A.fa \
  --ref-ncp /path/to/chrNCP-chr1A.fa \
  --query   /path/to/ak58_chr1A.fa \
  -o        ./out_ak58_to_panref \
  -p        ak58_to_panref \
  --mm2-threads 60 --rescue-threads 60 --resume

# panref NP+NCP → ZM16  (gaps on ref/q)
./chainbuilder run \
  --query-np  /path/to/panref_chr1A.fa \
  --query-ncp /path/to/chrNCP-chr1A.fa \
  --ref       /path/to/ZM16_chr1A.fa \
  -o          ./out_panref_to_ZM16 \
  -p          panref_to_ZM16 \
  --mm2-threads 60 --rescue-threads 60 --resume

# Re-fill internal block holes in an existing chain (no nf-LO)
./chainbuilder re-rescue \
  --chain ak58_to_panref_1A.liftover.chain \
  --t-fa  ak58_chr1A.fa \
  --q-fa  WheatPanRef.fa \
  -o out_reresuce -p ak58_to_panref \
  --force-bed fix_AK58_to_PanRef.regions.bed \
  --rescue-threads 64 --no-resume
```

`--ref target.fa` is an alias for `--ref-np` alone (ref-side), or the single target when using `--query-np`.

## Useful flags

| Flag | Default | Meaning |
|------|---------|---------|
| `-p` / `--prefix` | `<query>_to_<ref>` | output name prefix |
| `--mm2-custom` | `-cx asm20 -f 0.02` | passed to nf-LO `--custom` |
| `--distance` | near | nf-LO distance preset |
| `--min-gap` | **500** | min uncovered bp to rescue (was 2000) |
| `--chainnet-min-score` | **10000** | final/single-ref `chainNet -minScore` (NP/NCP children use 2000) |
| `--max-win` | **200000** | split long gaps into this many bp |
| `--rescue-threads` | 8 | parallel gap workers |
| `--rescue-mm2-threads` | 1 | mm2 threads per job (keep 1 when rescue-threads is large) |
| `--rescue-mm2-preset` | **asm20** | minimap2 `-x` for rescue mm2_sens / mm2_f0 |
| `--refine-flank` | **50000** | flank around gap / anchors |
| `--force-bed` | off | BED on gap-axis; force-rescue these windows |
| `--resume` | **on** | skip finished stages; heal empty nf-LO chains and re-run |
| `--no-resume` | off | redo all stages |
| `--pad` | 200 | N-run between NP and NCP in stitch |
| `--gap-axis` | auto | `t` or `q`; override (split sub-runs force `q`) |
| `--skip-rescue` | off | backbone only |
| `--nflo` / `--nflo-env` | sibling / `$CONDA_PREFIX` | paths |

### `re-rescue` only

| Flag | Meaning |
|------|---------|
| `--chain` | existing `*.liftover.chain` |
| `--t-fa` | chain-t FASTA (lift-from) |
| `--q-fa` | chain-q FASTA (lift-to) |
| `--force-bed` | optional BED of windows to force-fill |

## Outputs

```
outdir/
  stitched.fa  stitch_map.tsv
  ref_NP_NCP.fa          # ref-side stitch (chain q FASTA)
  query_NP_NCP.fa        # query-side stitch (chain t FASTA)
  out_mm2/chainnet/liftover.chain   # nf-LO backbone (stitched coords)
  initial.np_ncp.chain              # unstitched / copied input for re-rescue
  rescue/rescue.chain
  combined.sorted.chain
  <prefix>.liftover.chain           # final: NP + NCP merged
```
