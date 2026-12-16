# kiloMETER

A Nextflow (DSL2) + Singularity pipeline that takes Illumina 5-base BAM files
aligned with DRAGEN, converts them into Bismark-like BAM files and analyses them
with the [METER](https://github.com/caos-lab-unifi/METER) R package (METER
quant, METER detect and, for breast cancer, METER subtype).

For a complete walkthrough (setup, input checks, running, resources, monitoring,
output and troubleshooting), see the [usage guide](docs/usage.md).

## Pipeline

| Process           | Scope      | Description |
|-------------------|------------|-------------|
| `CONVERT_5BASE`   | per sample | `samtools sort -n` piped into `create_bismark_bam_from_5base_and_subset.py`: keeps primary, properly paired R1/R2 reads carrying the `XM`/`XR`/`XG` tags; optional per-pair subsampling |
| `BISMARK_EXTRACT` | per sample | `bismark_methylation_extractor --paired-end --comprehensive --no_overlap --gzip --bedGraph` (CpG context only) |
| `METER_SAMPLE`    | per sample | `create_read_table` + `filter_cov_alpha100` |
| `METER_QUANT`     | cohort     | `create_dms_beta_table` + `meter_quant_PTS` |
| `METER_DETECT`    | cohort     | `meter_detect_PTR` + detection call from the PTR z-score table |
| `METER_SUBTYPE`   | cohort     | `create_dmr_beta_table` + `meter_subtype` (only with `--tumor_type breast`) |

## Requirements

- Nextflow >= 24.10
- Singularity/Apptainer (default) or Docker (`-profile docker`)
- Input BAM files from DRAGEN with methylation calling enabled
  (`--enable-cpg-methylated-mapping true`), i.e. carrying Bismark-style
  `XM`/`XR`/`XG` tags, aligned to hg38 (`chr` naming, as in the bundled DMR/DMS
  tables).

## Quick start

```bash
git clone https://github.com/caos-lab-unifi/kiloMETER.git
cd kiloMETER

# the container is pulled from ghcr.io on the first run and cached here
export NXF_SINGULARITY_CACHEDIR=/path/to/singularity_cache

# breast cancer: quant + detect + subtype
nextflow run main.nf --input samplesheet.csv --outdir results --tumor_type breast

# colorectal cancer: quant + detect
nextflow run main.nf --input samplesheet.csv --outdir results --tumor_type colon

# custom DMR/DMS tables (default mode)
nextflow run main.nf --input samplesheet.csv --outdir results \
    --dmr my_dmr.rds --dms my_dms.rds

# keep ~10% of the read pairs
nextflow run main.nf ... --subsample 0.1 --seed 42

# resume after a failure or after adding samples
nextflow run main.nf ... -resume
```

### Samplesheet

A CSV file with a header and two columns (see `assets/samplesheet_example.csv`):

```
sample,bam
sample01,/path/to/sample01_tumor.bam
sample02,/path/to/sample02_tumor.bam
```

`sample` may only contain letters, digits, `_` and `-`; it becomes the sample ID
in every METER table. Sample names must be unique.

## Parameters

| Parameter             | Default                           | Notes |
|-----------------------|-----------------------------------|-------|
| `--input`             | -                                 | samplesheet CSV (required) |
| `--outdir`            | `results`                         | |
| `--tumor_type`        | `custom`                          | `custom`, `breast` or `colon` |
| `--dmr`, `--dms`      | -                                 | required with, and only allowed with, `custom` |
| `--subsample`         | off                               | fraction of read pairs to keep, in (0, 1] |
| `--seed`              | `42`                              | subsampling seed |
| `--ptr_zscores`       | `assets/PTR_z_scores.rds`         | PTR threshold table |
| `--ptr_z`             | `z3`                              | threshold column (`z1`..`z5`) of the `PTR_all` row |
| `--min_sites`         | `6`                               | minimum CpGs per read (quant/detect) |
| `--min_sites_subtype` | `10`                              | minimum CpGs per DMR (subtype) |
| `--subtype_dmr`       | `assets/breast_dmr_subtype.rds`   | |
| `--subtype_ref`       | `assets/ERpos_TNBC_ref.rds`       | |
| `--save_bismark_bam`  | `false`                           | also publish the converted BAM |
| `--save_cpg_context`  | `false`                           | also publish `CpG_context_*.txt.gz` |
| `--max_cpus`          | `48`                              | local executor limit |
| `--max_memory`        | `512 GB`                          | local executor limit |
| `--container`         | `docker://ghcr.io/caos-lab-unifi/kilometer:0.1.0` | container image (or a local `.sif`) |

### Reference sets

| `--tumor_type` | DMR                       | DMS                       | METER subtype |
|----------------|---------------------------|---------------------------|---------------|
| `custom`       | `--dmr`                   | `--dms`                   | no            |
| `breast`       | `breast_dmr.rds`          | `breast_dms.rds`          | yes           |
| `colon`        | `crc_dmr.rds`             | `crc_dms.rds`             | no            |

Custom DMR tables need the columns `dmr_id`, `chr`, `start`, `end`, `type`
(`hyper`/`hypo`); custom DMS tables need `dms_id`, `chr`, `pos`, `type`.

Sources of the files in `assets/`:

- `breast_dm{r,s}.rds`, `breast_dmr_subtype.rds`, `ERpos_TNBC_ref.rds`,
  `PTR_z_scores.rds`: distributed with METER (`inst/extdata`).
- `crc_dmr.rds`, `crc_dms.rds`: colorectal cancer DMR/DMS tables from
  caos-lab-unifi.

The METER detect threshold (`PTR_z_scores.rds`) is the one distributed with
METER; with `colon` and `custom` the pipeline prints a warning that this default
threshold is being used. A different table can be given with `--ptr_zscores`
(same format: columns `est_method`, `z1`..`z5`).

## Output

```
results/
├── conversion/<sample>.convert.log        read pairs seen/kept
├── bismark/<sample>/                      *.bismark.cov.gz, *.bedGraph.gz, reports
├── meter/
│   ├── read_tables/<sample>.rds
│   ├── filter_cov_alpha100/<sample>.alpha100.cov.gz
│   ├── quant/   dms_beta.rds, meter_quant_PTS.{rds,csv}
│   ├── detect/  meter_detect_PTR.{rds,csv}   (column meter_detected)
│   └── subtype/ dmr_beta_subtype.rds, RPC_components.{rds,csv}
└── pipeline_info/                         execution report, timeline, trace
```

Intermediate files (name-sorted and converted BAMs, `CpG_context` files, ...)
stay in the Nextflow `work/` directory (by default `./work` in the launch
directory; change it with `-w /path/to/scratch`). Files in `results/` are
copies, so `work/` can be deleted once the analysis is done (`nextflow clean -f`
or `rm -rf work`), at the cost of losing `-resume`.

## Container

A single image, published as `ghcr.io/caos-lab-unifi/kilometer:0.1.0` and built
from `containers/kiloMETER/Dockerfile`:

- R 4.3.3 / Bioconductor 3.18
- METER 0.3.1 from GitHub (`caos-lab-unifi/METER`), pinned to commit `7a508da`
- Bismark 0.25.1
- samtools 1.13, pysam 0.22.1

Nextflow pulls it on the first run and converts it to a `.sif` file in
`NXF_SINGULARITY_CACHEDIR`, which is reused by later runs. To build it locally
instead (no network, or a modified Dockerfile), run `containers/build.sh` and pass
`--container containers/kiloMETER_0.1.0.sif`.

To update METER, change `METER_COMMIT` in the Dockerfile, bump `VERSION` in
`containers/build.sh` and the image tag in `nextflow.config`, rebuild, and push
the new tag to ghcr.io (see `docs/usage.md`, section 3).

With Docker instead of Singularity, run with `-profile docker`.

## Notes

- The cohort-level analyses (PTS, PTR, subtype) run once on all samples of the
  samplesheet.
- Input BAM files are never modified and nothing is written next to them.
- Bismark output for the non-CpG contexts is deleted right after extraction.

## Citation

If you use kiloMETER, please cite METER:
<https://github.com/caos-lab-unifi/METER>.

## License

MIT, see `LICENSE`.
