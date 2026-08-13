# ChainBuilder

Generate a liftover **chain** from a reference + query FASTA by running two tracks in parallel, then merging and de-duplicating:

1. **minimap2** via [nf-LO](https://github.com/evotools/nf-LO)
2. **windowed BLAT** via nf-LO (default window `50M`, step `25M`)
3. **merge** block chains → absolute coords → `chainPreNet` / `chainNet` / `netChainSubset` → `{prefix}.liftover.chain`

## Requirements

- Local [nf-LO](https://github.com/evotools/nf-LO) checkout (`--nflo`)
- Conda env from [`chainbuilder.yml`](chainbuilder.yml) (nf-LO deps + nextflow/samtools/python)

```bash
conda env create -f chainbuilder.yml
conda activate chainbuilder
```

## Quick start

```bash
./chainbuilder \
  --ref   /path/to/target.fa \
  --query /path/to/source.fa \
  -o      ./out_run1 \
  -p      ak58_to_panref \
  --window 50M --step 25M \
  --jobs 8
```

Aliases: `--target` = `--ref`, `--source` = `--query` (lift **from** source/query **to** target/ref).  
If `-p` is omitted, prefix defaults to `<query_stem>_to_<ref_stem>`.  
Tools come from the active conda env (`$CONDA_PREFIX`), or set `--nflo-env DIR`.

## Useful flags

| Flag | Default | Meaning |
|------|---------|---------|
| `-p` / `--prefix` | `<query>_to_<ref>` | output name prefix |
| `--window` | 50M | block size |
| `--step` | 25M | slide step |
| `--flank` | 0 | expand **target** window by ±flank |
| `--aligners` | both | `both` \| `mm2` \| `blat` |
| `--jobs` | 8 | concurrent BLAT block jobs |

## Outputs

```
outdir/
  blocks.tsv
  out_mm2/ / out_blat/
  merged/<prefix>.liftover.chain
  <prefix>.liftover.chain → ...
```
