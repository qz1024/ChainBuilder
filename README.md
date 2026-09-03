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
```

## Requirements

- Local [nf-LO](https://github.com/evotools/nf-LO) checkout (`--nflo`, default sibling `../nf-LO-main`)
- Conda env from [`chainbuilder.yml`](chainbuilder.yml)

```bash
conda env create -f chainbuilder.yml
conda activate chainbuilder
```

## Quick start

```bash
# ak58 → panref NP+NCP  (stitch on ref; gaps on query/t)
./chainbuilder run \
  --ref-np  /path/to/panref_chr1A.fa \
  --ref-ncp /path/to/chrNCP-chr1A.fa \
  --query   /path/to/ak58_chr1A.fa \
  -o        ./out_ak58_to_panref \
  -p        ak58_to_panref \
  --mm2-threads 60 --rescue-threads 60 --resume

# panref NP+NCP → ZM16  (stitch on query; gaps on ref/q)
./chainbuilder run \
  --query-np  /path/to/panref_chr1A.fa \
  --query-ncp /path/to/chrNCP-chr1A.fa \
  --ref       /path/to/ZM16_chr1A.fa \
  -o          ./out_panref_to_ZM16 \
  -p          panref_to_ZM16 \
  --mm2-threads 60 --rescue-threads 60 --resume

# NP only as ref
./chainbuilder run --ref-np panref.fa --query q.fa -o ./out
```

`--ref target.fa` is an alias for `--ref-np` alone (ref-side), or the single target when using `--query-np`.

## Useful flags

| Flag | Default | Meaning |
|------|---------|---------|
| `-p` / `--prefix` | `<query>_to_<ref>` | output name prefix |
| `--mm2-custom` | `-cx asm5 -f 0.05` | passed to nf-LO `--custom` |
| `--distance` | near | nf-LO distance preset |
| `--min-gap` | 10000 | min uncovered bp to rescue |
| `--max-win` | 500000 | split long gaps into this many bp (more jobs → better parallel fill) |
| `--rescue-threads` | 8 | parallel gap workers |
| `--rescue-mm2-threads` | 1 | mm2 threads per job (keep 1 when rescue-threads is large) |
| `--refine-flank` | 20000 | flank around gap / anchors |
| `--resume` | **on** | skip finished stages; heal empty nf-LO chains and re-run |
| `--no-resume` | off | redo all stages |
| `--pad` | 200 | N-run between NP and NCP in stitch |
| `--gap-axis` | auto | `t` or `q`; override (split sub-runs force `q`) |
| `--skip-rescue` | off | backbone only |
| `--nflo` / `--nflo-env` | sibling / `$CONDA_PREFIX` | paths |

## Outputs

```
outdir/
  stitched.fa  stitch_map.tsv
  ref_NP_NCP.fa          # ref-side stitch (chain q FASTA)
  query_NP_NCP.fa        # query-side stitch (chain t FASTA)
  out_mm2/chainnet/liftover.chain   # nf-LO backbone (stitched coords)
  initial.np_ncp.chain              # unstitched
  rescue/rescue.chain
  combined.sorted.chain
  <prefix>.liftover.chain           # final: NP + NCP merged
```
