# Running kiloMETER: a step-by-step guide

This guide walks through a complete kiloMETER analysis: installing the
requirements, getting the container, preparing the input, running the pipeline,
and reading the results. For a short overview of the pipeline and its
parameters, see the [README](../README.md).

## 1. Requirements

| Tool                   | Needed for                       | Check                    |
|------------------------|----------------------------------|--------------------------|
| Nextflow >= 24.10      | running the pipeline             | `nextflow -v`            |
| Java 17+               | Nextflow                         | `java -version`          |
| Singularity/Apptainer  | running the container (default)  | `singularity --version`  |
| Docker                 | only to build the image yourself | `docker info`            |
| samtools (host)        | optional checks on input BAMs    | `samtools --version`     |

Everything used by the pipeline itself (R, METER, Bismark, samtools, pysam)
lives inside the container, so nothing else has to be installed on the host.

The image is downloaded from the GitHub Container Registry, so Docker is only
needed if you want to build it yourself (section 3).

## 2. Get the pipeline

```bash
git clone https://github.com/caos-lab-unifi/kiloMETER.git
cd kiloMETER
```

All the commands below assume that you are inside this folder.

## 3. Get the container

The image is published at `ghcr.io/caos-lab-unifi/kilometer:0.1.0` and is the
default of `--container`. On the first run Nextflow pulls it and converts it to a
`.sif` file (about 1.5 GB, a couple of minutes). Set where that file is kept, so that it
is reused by every run instead of being stored in each work directory:

```bash
export NXF_SINGULARITY_CACHEDIR=/path/to/singularity_cache
export SINGULARITY_TMPDIR=/path/to/large/tmp   # the conversion needs a few GB
```

Add both lines to your `~/.bashrc` to make them permanent. To download the
image ahead of time, for example on a node without internet access later:

```bash
singularity pull $NXF_SINGULARITY_CACHEDIR/ghcr.io-caos-lab-unifi-kilometer-0.1.0.img \
    docker://ghcr.io/caos-lab-unifi/kilometer:0.1.0
```

Check the image:

```bash
singularity exec docker://ghcr.io/caos-lab-unifi/kilometer:0.1.0 \
    Rscript -e 'library(METER); packageVersion("METER")'
```

### Build it yourself (optional)

Needed only without network access or with a modified Dockerfile. It requires
Docker and Singularity:

```bash
SINGULARITY_TMPDIR=/path/to/large/tmp containers/build.sh
```

This builds the Docker image `kilometer:0.1.0` and writes
`containers/kiloMETER_0.1.0.sif`. Use it with
`--container containers/kiloMETER_0.1.0.sif`.

### Publish a new image (maintainers)

After changing the Dockerfile, bump `VERSION` in `containers/build.sh`, rebuild,
and push the new tag (needs a GitHub token with `write:packages`):

```bash
gh auth token | docker login ghcr.io -u <github-user> --password-stdin
docker tag  kilometer:<version> ghcr.io/caos-lab-unifi/kilometer:<version>
docker push ghcr.io/caos-lab-unifi/kilometer:<version>
```

Then update the tag of `container` in `nextflow.config`.

## 4. Check the input BAM files

kiloMETER expects BAM files produced by Illumina DRAGEN with methylation calling
enabled (`--enable-cpg-methylated-mapping true`), aligned to hg38 with
`chr`-prefixed chromosome names.

Each read must carry the Bismark-style tags `XM`, `XR` and `XG`. Check one file
with:

```bash
samtools view sample.bam | head -1000 | grep -c 'XM:Z:'      # should be > 0
samtools view -H sample.bam | grep '^@SQ' | head -3          # chr1, chr2, ...
```

If `XM:Z:` is missing, the conversion step keeps no read pairs and the run stops
with empty output. If chromosomes are named `1`, `2`, ... instead of `chr1`,
`chr2`, ..., no read overlaps the bundled DMR/DMS tables.

The pipeline only reads the input BAMs: they are never modified, and nothing is
written next to them. The BAM index (`.bai`) is not required.

## 5. Create the samplesheet

The samplesheet is a CSV file with a header and two columns:

```
sample,bam
patient01_tumor,/data/run1/patient01_tumor.bam
patient02_tumor,/data/run1/patient02_tumor.bam
```

Rules:

- `sample` may only contain letters, digits, `_` and `-`, and must be unique. It
  becomes the sample ID in every output table.
- `bam` should be an absolute path.

To generate a samplesheet from all the BAMs in a folder, using the file name
without `.bam` as the sample name:

```bash
{
  echo "sample,bam"
  for f in /data/run1/*.bam; do
    echo "$(basename "$f" .bam),$(realpath "$f")"
  done
} > samplesheet.csv
```

Check the result before running: rename samples whose name contains dots or
other characters that are not allowed.

## 6. Choose the reference set

`--tumor_type` selects the DMR/DMS tables and the METER modules that run:

| `--tumor_type`     | DMR / DMS tables                            | Modules run              |
|--------------------|---------------------------------------------|--------------------------|
| `custom` (default) | your own, via `--dmr` and `--dms`           | quant, detect            |
| `breast`           | `assets/breast_dm{r,s}.rds`                 | quant, detect, subtype   |
| `colon`            | `assets/crc_dm{r,s}.rds`                    | quant, detect            |

With `colon` and `custom`, METER detect uses the default PTR threshold
distributed with METER, and the pipeline prints a warning about it. To use a
different threshold table, pass `--ptr_zscores` (see section 7).

### Custom tables

Custom tables are R `data.frame`s saved as `.rds`:

- DMR: columns `dmr_id`, `chr`, `start`, `end`, `type`
- DMS: columns `dms_id`, `chr`, `pos`, `type`

`type` is `hyper` or `hypo` (methylation in tumor compared with healthy cfDNA).
To create them from CSV files:

```r
dmr <- read.csv("my_dmr.csv")   # dmr_id,chr,start,end,type
dms <- read.csv("my_dms.csv")   # dms_id,chr,pos,type
saveRDS(dmr, "my_dmr.rds")
saveRDS(dms, "my_dms.rds")
```

Then run with `--tumor_type custom --dmr my_dmr.rds --dms my_dms.rds`.

## 7. Run the pipeline

### A basic run

```bash
nextflow run main.nf \
    --input samplesheet.csv \
    --outdir results \
    --tumor_type breast \
    -w /scratch/$USER/kilometer_work
```

- `-w` sets the work directory, which holds all the intermediate files. Put it
  on a large, fast filesystem (see section 9).
- At start-up the pipeline prints a summary: number of samples, reference
  tables, subsampling, output and work directories. Check it before leaving the
  run alone.

### Running in the background

A full run on whole-genome BAMs takes hours. To keep it alive after logging out,
use either:

```bash
# Nextflow's own background mode (log in .nextflow.log)
nextflow run main.nf ... -bg

# or a terminal multiplexer
tmux new -s kilometer
nextflow run main.nf ...
# detach with Ctrl-b d, re-attach with: tmux attach -t kilometer
```

### Resuming

If a run fails or is stopped, fix the problem and rerun the same command with
`-resume`:

```bash
nextflow run main.nf ... -resume
```

Completed steps are taken from the cache and only the rest is recomputed. This
also works after adding new samples to the samplesheet: the per-sample steps run
only for the new samples, and the cohort steps (quant, detect, subtype) are
recomputed on the whole cohort.

`-resume` only works from the same launch directory, with the same work
directory, as long as the work directory has not been deleted.

### Subsampling

`--subsample` keeps a random fraction of the read pairs (R1 and R2 are always
kept or dropped together):

```bash
nextflow run main.nf ... --subsample 0.1 --seed 42
```

Typical uses:

- quick test runs on full-size BAM files;
- bringing samples sequenced at different depths down to a similar depth.

The same `--seed` gives the same subset. Subsampling happens after name sorting,
so the sorting step still reads the whole BAM file.

### Other useful options

| Option                       | Effect |
|------------------------------|--------|
| `--ptr_z z2`                 | use a different column of the PTR threshold table (`z1`..`z5`, default `z3`) |
| `--ptr_zscores my_z.rds`     | use your own threshold table (columns `est_method`, `z1`..`z5`) |
| `--save_bismark_bam true`    | also copy the converted BAM to `results/conversion/` |
| `--save_cpg_context true`    | also copy `CpG_context_*.txt.gz` to `results/bismark/` (large files) |
| `--min_sites 6`              | minimum CpGs per read for quant/detect |
| `--min_sites_subtype 10`     | minimum CpGs per DMR for subtype |
| `--help`                     | print the usage message |

## 8. Resources

kiloMETER uses Nextflow's local executor: all tasks run on the machine where you
launch it. The defaults are:

| Step                     | CPUs | Memory | Peak measured (7x WGS, 51 M pairs) |
|--------------------------|------|--------|------------------------------------|
| `CONVERT_5BASE`          | 6    | 48 GB  | 36 GB, 1.6 cores, 35 min           |
| `BISMARK_EXTRACT`        | 12   | 16 GB  | <1 GB, 5.7 cores, 30 min           |
| `METER_SAMPLE`           | 1    | 48 GB  | 22 GB, 10 min                      |
| `METER_QUANT`, `METER_DETECT`, `METER_SUBTYPE` | 8 | 32 GB | <8 GB, 3 min |
| Total for all concurrent tasks | 48 | 512 GB | |

A single sample takes about 80 minutes. Most of the memory of `CONVERT_5BASE`
goes to `samtools sort` (70% of the task memory), and its run time is set by the
single-threaded conversion script, so more CPUs do not make it faster.

The totals cap how many tasks run at the same time, and no single task is given
more than them: with `--max_memory '100 GB'`, a step configured for more is
lowered to 100 GB. On a shared server, lower them so that other users keep some
room:

```bash
nextflow run main.nf ... --max_cpus 24 --max_memory '256 GB'
```

To change the resources of a single step, write a small config file and pass it
with `-c`:

```groovy
// my_resources.config
process {
    withName: 'METER_SAMPLE' {
        memory = 200.GB
    }
    withName: 'BISMARK_EXTRACT' {
        cpus   = 18
        memory = 64.GB
    }
}
```

```bash
nextflow run main.nf ... -c my_resources.config
```

`METER_SAMPLE` loads the whole Bismark `CpG_context` file of one sample into
memory, so it is the step most likely to need more memory on deeply sequenced
samples. After the first full run, check the actual usage in
`results/pipeline_info/report_*.html` (section 10) and adjust.

## 9. Disk space

The intermediate files stay in the work directory:

- the converted, name-sorted BAM of each sample;
- the Bismark files, including `CpG_context_*.txt.gz`, which can be several GB
  per sample;
- temporary files of the name sorting and of the Bismark extractor. The non-CpG
  context files are written in full and deleted at the end of the extraction, so
  the peak usage during this step is much higher than what remains afterwards.

Plan for several times the size of the input BAMs, and keep the work directory
on a scratch filesystem rather than in your home or project folder.

Files in `--outdir` are copies, so the work directory can be removed when the
analysis is finished:

```bash
nextflow clean -f        # from the launch directory
# or
rm -rf /scratch/$USER/kilometer_work
```

After that, `-resume` is no longer possible for that run.

## 10. Monitoring a run

- **Console**: one line per process, with the number of completed tasks.
- **`.nextflow.log`** in the launch directory: the full log, including the
  errors.
- **`nextflow log`**: lists past runs. To see each task of a run with its
  status, run time, peak memory and work directory:

  ```bash
  nextflow log <run_name> -f name,status,exit,duration,peak_rss,workdir
  ```

- **`results/pipeline_info/`**:
  - `report_*.html`: CPU, memory and time of each step;
  - `timeline_*.html`: when each task ran;
  - `trace_*.txt`: the same information as a table.

To inspect a single task, go to its work directory (shown in the error message
or in `nextflow log`). It contains:

- `.command.sh`: the exact command that was run;
- `.command.log`, `.command.err`: its output and errors;
- `.command.run`: the wrapper; `bash .command.run` reruns the task by hand.

## 11. Output

```
results/
├── conversion/<sample>.convert.log
├── bismark/<sample>/
│   ├── <sample>.bismark.cov.gz
│   ├── <sample>.bedGraph.gz
│   ├── <sample>_splitting_report.txt
│   └── <sample>.M-bias.txt
├── meter/
│   ├── read_tables/<sample>.rds
│   ├── filter_cov_alpha100/<sample>.alpha100.cov.gz
│   ├── quant/meter_quant_PTS.{csv,rds}, dms_beta.rds
│   ├── detect/meter_detect_PTR.{csv,rds}
│   └── subtype/RPC_components.{csv,rds}, dmr_beta_subtype.rds   (breast only)
└── pipeline_info/
```

### Quality checks

- `conversion/<sample>.convert.log`: `Groups seen` (read names in the BAM) and
  `Pairs kept` (pairs passed to Bismark). Normally most pairs are kept; a very
  low fraction points to missing tags or a badly paired BAM. With `--subsample`,
  `Pairs kept` drops accordingly.
- `bismark/<sample>/<sample>_splitting_report.txt`: number of methylation calls
  and global CpG methylation.
- `bismark/<sample>/<sample>.M-bias.txt`: methylation by read position, to spot
  biases at the read ends.

### METER results

All tables have one row per sample, identified by `samp_id`.

**`meter/quant/meter_quant_PTS.csv`** (METER quant): proportion of tumor-like
sites, computed on the DMS that are fully methylated or fully unmethylated in
the filtered reads:

| Column      | Meaning |
|-------------|---------|
| `pts_hyper` | PTS on hypermethylated DMS |
| `pts_hypo`  | PTS on hypomethylated DMS |
| `pts_all`   | PTS on all DMS |

**`meter/detect/meter_detect_PTR.csv`** (METER detect): proportion of tumor-like
reads in the DMR:

| Column           | Meaning |
|------------------|---------|
| `ptr_hyper`, `ptr_hypo`, `ptr_all` | PTR on hyper, hypo and all DMR |
| `threshold`      | threshold value used |
| `threshold_def`  | where it comes from, e.g. `PTR_all:z3` |
| `meter_detected` | `TRUE` when `ptr_all >= threshold` |

**`meter/subtype/RPC_components.csv`** (METER subtype, breast only): fraction of
each reference component estimated by EpiDISH (RPC):

| Column          | Meaning |
|-----------------|---------|
| `ERposHer2neg`  | ER-positive/HER2-negative component |
| `TNBC`          | triple-negative component |
| `healthy_cfDNA` | healthy cfDNA component |
| `pred_subtype`  | tumor component with the highest fraction; `NA` on a tie |

For the methods behind these values and how to interpret them, see the METER
documentation: <https://github.com/caos-lab-unifi/METER>.

The `.rds` files contain the same tables for use in R, together with the
intermediate beta tables (`dms_beta.rds`, `dmr_beta_subtype.rds`).

## 12. A quick test before a full run

Before launching a full cohort, you can check the setup on a small subset in a
few minutes, for example one chromosome of two samples:

```bash
mkdir -p test && cd test
samtools view -b -o s1_chr19.bam /data/run1/sample1.bam chr19   # needs .bai
samtools view -b -o s2_chr19.bam /data/run1/sample2.bam chr19
printf "sample,bam\ns1,$PWD/s1_chr19.bam\ns2,$PWD/s2_chr19.bam\n" > samplesheet.csv

nextflow run ../main.nf -profile test \
    --input samplesheet.csv --outdir results --tumor_type breast
```

The `test` profile lowers the resources so that the run fits on a small machine.
Values from a single chromosome are not biologically meaningful; this only
checks that every step runs.

## 13. Troubleshooting

| Symptom | Likely cause and fix |
|---------|----------------------|
| `--tumor_type custom requires --dmr and --dms` | `custom` is the default: pass `--tumor_type breast` or `colon`, or give your own tables. |
| `--dmr/--dms are only allowed with --tumor_type custom` | Remove `--dmr`/`--dms`, or switch to `--tumor_type custom`. |
| `Invalid sample name` / `Duplicated sample name` | Fix the `sample` column of the samplesheet (section 5). |
| `Pairs kept: 0` in the conversion log, then empty Bismark output | The BAM lacks `XM`/`XR`/`XG` tags or is not paired-end (section 4). |
| Container cannot be pulled | No network or no space in `SINGULARITY_TMPDIR`: pull it in advance or build it yourself (section 3). |
| A task cannot see the input BAM ("No such file") | The BAM is a symlink to another filesystem that Singularity does not mount. Use the real path in the samplesheet (`realpath`), or add `-B /that/filesystem` with `singularity.runOptions` in a config passed with `-c`. |
| Exit status 137 or `OutOfMemory` | The task ran out of memory: raise it for that step (section 8) and rerun with `-resume`. |
| `No space left on device` | The work directory is full: move it with `-w` to a larger filesystem (section 9). |
| `No common CpG between sequencing reads and DMR` warning | No read overlaps the DMR: wrong genome build, chromosome naming, or very low coverage. |
| `meter_detected` is `NA` | No read covered enough CpGs in the DMR for that sample (low coverage, or too strong `--subsample`). |
