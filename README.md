# NVD: Identify Low-Abundance Viruses in Big Environmental Metagenomes

[![Release](https://github.com/dholab/nvd/actions/workflows/release.yml/badge.svg)](https://github.com/dholab/nvd/actions/workflows/release.yml)
[![Latest Release](https://img.shields.io/github/v/release/dholab/nvd)](https://github.com/dholab/nvd/releases/latest)
[![License](https://img.shields.io/github/license/dholab/nvd)](LICENSE)

## Overview

NVD is a Nextflow pipeline focused on finding human-infecting viruses in environmental metagenome samples. It leverages a fast _in silico_ enrichment approach together with de novo assembly and BLAST verification to maximize recall and precision. It supports Illumina short-read as well as Nanopore long-read inputs and offers a configurable deduplication approach tuned for shotgun sequencing datasets.

NVD was designed from the ground up to handle enormous datasets and performs particularly well with complex Illumina deep sequencing datasets like those from wastewater sewersheds. To perform well with these kinds of datasets, it must:

1. Handle highly fragmented genome recovery.
2. Be resilient to wild fluctuations in depth-of-coverage.
3. Resolve ambiguities between closely related organisms with high sequence identity.

Many pipelines for classifying mixtures of organisms exist, but none satisfied these criteria to a satisfactory degree for human viruses--hence, NVD was born!

This pipeline in its 3rd major version, which brings with it a helpful CLI and pipeline control system, vast performance improvements over its predecessor, and a tighter focus on BLAST-searching viral hits. This means better and faster results for viruses, but worse results for other taxa like bacteria. We recommend users try [jhuapl-bio/taxtriage](https://github.com/jhuapl-bio/taxtriage) or [nf-core/mag](https://nf-co.re/mag/5.4.2) if they're interested in more than viruses.

### Pipeline subway diagram

![Metro map of the NVD pipeline, from the samplesheet through target enrichment, read preprocessing, assembly and map-back, two-phase BLAST, and reporting](docs/nvd_metro_map.svg)

The map follows the default short-read path: paired Illumina reads with target enrichment on and host depletion off. Reads are enriched, merged, and cleaned on one shared track, then assembled. The track forks at the map-back step. Contigs that pass the filters continue as the assembled route, and reads that map back to no contig continue as the unassembled route. Both routes are searched with megablast and then blastn, and both feed the final tables. Each stop names what happens, with the tool in brackets. Nanopore inputs and LabKey upload are not drawn, and the sample similarity sketch only runs with `--experimental`. The big tables run by default and can be turned off with `--skip-big-tables`.

## Get Started

NVD set-up has a few phases, including dependency setup, reference database setup, sample data setup, and run command construction. These phases can be handled manually, but we recommend users use our installer script to get started.

### Dependency setup

#### Option 1: Interactive Installer Script

NVD includes an interactive install script to help configure database paths and establish user settings:

```bash
curl -fsSL https://raw.githubusercontent.com/dholab/nvd/main/install.sh | bash
```

Or download and inspect first:

```bash
curl -fsSL https://raw.githubusercontent.com/dholab/nvd/main/install.sh -o install.sh
chmod +x install.sh
./install.sh
```

**Prerequisites** (must be installed separately):

- Java 11 or newer
- Nextflow
- Docker, Apptainer/Singularity, or Pixi (for containerized execution)

The script will help you:

- Check that prerequisites are installed
- Detect available execution environments (Docker, Apptainer)
- Configure database paths
- Optionally download reference databases
- Create a configuration file at `~/.nvd/user.config`

See the [Installation Guide](./docs/INSTALLATION.md) for more details.

#### Option 2: Manual Setup

**Required dependencies:**

- Java 11 or newer (required by Nextflow)
- [Nextflow](https://nextflow.io/)
- Container runtime: [Docker](https://www.docker.com/),
  [Apptainer/Singularity](https://apptainer.org/), or [Pixi](https://pixi.sh)
  (for local execution)

With Nextflow and a container runtime installed, the pipeline can run using containerized dependencies. No additional software installation needed.

**For Conda-based dependencies** (optional): The pipeline includes a `pyproject.toml` and `pixi.lock` for reproducible Conda environments via [Pixi](https://pixi.sh/latest/). Note that Pixi is only needed for managing Conda dependencies - containerized execution (Docker/Apptainer) is generally preferred and doesn't require Pixi.

```bash
# If using Pixi for local execution
pixi shell --frozen
```

Note also that new versions of our container image are automatically built and pushed to [docker hub](https://hub.docker.com/r/nrminor/nvd/tags) on each NVD release.

### Reference database setup

NVD is predominantly designed to be run offline, which means users must download the required reference files ahead of time. Since version 3.0, the list of required files is significantly decreased; users just need our [Deacon](https://github.com/bede/deacon) index of human infecting viruses, which is less than half a gigabyte, and the BLAST core_nt database, which is about 230 gigabytes. We provide both via our LabKey server as follows.

> [!IMPORTANT]\
> Prefer the installer for reference setup. The installer can download, verify, arrange, and place the reference artifacts for you, including extracting the BLAST database archive and checking that your system has enough available space for it. Manual download is still supported, but it is easier to get paths, checksums, or extraction layout wrong by hand.

Both of these reference datasets are publicly available via `wget` or `curl` from the O'Connor Laboratory's LabKey server, like so:

```bash
# download the BLAST database archive
wget https://dholk.primate.wisc.edu/_webdav/dho/projects/lungfish/InfinitePath/public/%40files/release-v3.0.0/v3.0.0/blast_db_v3_0.tar.gz

# download the deacon human-infecting virus index
wget https://dholk.primate.wisc.edu/_webdav/dho/projects/lungfish/InfinitePath/public/%40files/release-v3.0.0/v3.0.0/human_infecting_viruses.k31w1.idx
```

(`curl -fSsL` can be substituted for `wget` in the above commands if desired)

If you download manually, verify the files against the checksum manifest:

```bash
wget https://dholk.primate.wisc.edu/_webdav/dho/projects/lungfish/InfinitePath/public/%40files/release-v3.0.0/v3.0.0/checksums_v3_0.txt
```


```bash
apptainer pull nvd-v3.5.0.sif docker://nrminor/nvd:latest
```

Image tags match NVD release versions without the leading `v`, and `docker://nrminor/nvd:latest` follows the newest release.

The installer extracts the BLAST tarball for you. If you download manually, extract `blast_db_v3_0.tar.gz` before use and point `blast_db` at the extracted directory. The deacon index is already a single `.idx` file and does not need extraction.

#### The virus enrichment index

To reduce sequence search space before assembly and BLAST verification, NVD uses a the aforementioned minimizer index representing human-infecting viruses. This index is derived from NCBI's STAT dense tree-of-life minimizer database, filtered to NVD's curated human-virus taxid list, and converted into deacon's `.idx` format. It is used as a fast screening step, not as the final taxonomic classifier.

You can pass it through a params file as `virus_index`, or with the CLI:

```bash
nvd run --params-file run.yaml --virus-index /path/to/human_infecting_viruses.k31w1.idx
```

For the rationale, source STAT database, curated taxid list, conversion script, build parameters, and reproducibility notes, see the [Virus Enrichment Index Guide](./docs/virus_enrichment_index.md).

#### Background depletion instead of enrichment

Step 1 runs exactly one Deacon filter. By default it keeps reads that match the virus enrichment index. Setting `background_index` switches that pass to depletion: reads and later contigs that match the background index, for example a ribosomal RNA index built from SILVA and Rfam, are removed, and everything else continues to assembly and BLAST. NVD does not build or fetch background indexes; supply a prebuilt `.idx` file.

```bash
nvd run --params-file run.yaml --no-enrichment --background-index /path/to/rrna.k31w15.idx
```

A background index cannot be combined with an enabled virus index, and the run stops at startup if both are set. A shared preset that carries `virus_index` still works: add `--no-enrichment` to select background mode. `background_abs_threshold` (default 1) and `background_rel_threshold` (default 0.0) tune how many minimizer hits remove a record; the defaults mirror enrichment, so one hit decides either way. Host depletion after deduplication (`host_index`) is independent and may be combined with either mode. In background mode the step-one report counts reads removed as background, and the results stay under `01_target_enrichment/` with their usual file names.

### NVD setup management

After the initial installer has cloned NVD and installed the Pixi environment, you can re-run the setup portion directly with:

```bash
nvd setup
```

`nvd setup` handles the following:

- detects whether you are on an O'Connor Lab [CHTC](https://chtc.cs.wisc.edu/) access point or a generic system
- detects your shell and can install the `nvd setup shell-hook` line into your shell startup file
- writes or refreshes `~/.nvd/setup.conf`, including the stable repo path used by the wrapper
- on CHTC, records the default profile, shared taxonomy location, and shared preset store location
- on CHTC, creates or refreshes `~/.nvd/user.config` from the CHTC template if you approve overwriting it
- installs or refreshes the lightweight `~/.local/bin/nvd` wrapper script if you approve overwriting it
- generates shell completions
- on CHTC, offers to download or re-download the release SIF into `~/.nvd`

Those conveniences are intentionally separate from run-specific configuration. BLAST database paths, the deacon virus index path, samplesheets, output locations, preprocessing choices, and LabKey settings should still be provided through params files, presets, explicit CLI flags, or direct Nextflow config when you really need it.

Useful setup variants include:

```bash
nvd setup --force              # overwrite existing setup-managed files without repeated prompts
nvd setup --skip-container     # skip the CHTC SIF download prompt
nvd setup --skip-shell-hook    # leave shell startup files untouched
nvd setup --config-dir ~/.nvd  # choose the NVD config directory explicitly
```

### Sample data setup

With the environment and source code set up, next you'll need to organize your input reads into a simple CSV samplesheet. It must look like this:

```csv
sample_id,srr,platform,fastq1,fastq2
nanopore_test,,ont,/absolute/path/to/nanopore.fastq.gz,
illumina_test,,illumina,/absolute/path/to/illumina_R1.fastq.gz,/absolute/path/to/illumina_R2.fastq.gz
sra_test,SRR33296246,illumina,,
```

Local FASTQ paths should be absolute paths, or absolute symlink paths from the stable filesystem namespace that will also be visible to the machine or cluster worker running NVD. NVD preserves those user-facing symlink paths rather than rewriting them through `realpath`. Example samplesheets in the repo's [assets](./assets) directory are illustrative; replace placeholder FASTQ paths with paths that exist in your run environment before validation.

Paired-end reads that another preprocessing pipeline already wrote as one interleaved file (R1, R2, R1, R2, ...) can go in as they are. Add an `interleaved` column, put the file in `fastq1` (or the chunks in `fastq1_glob`), and leave `fastq2` empty:

```csv
sample_id,srr,platform,fastq1,fastq2,interleaved
upstream_sample,,illumina,/absolute/path/to/upstream_sample.interleaved.fastq.gz,,true
```

NVD then keeps the mates together exactly as it does for an R1/R2 pair: target enrichment keeps or drops both mates of a pair, and pair merging and assembly see paired reads. Without the flag, the same file would be read as single-end reads and the mates would be filtered apart. `true`/`yes`/`1` turn it on, and a blank cell, `false`, or no column at all leaves it off. It applies to Illumina reads only. Turn on `check_pairs` if you also want Deacon to check that each consecutive pair of records has matching names.

Again, while manual setup is supported, it's also more error-prone. We instead recommend users take advantage of the `nvd samplesheet` CLI. It can scan a directory of FASTQ files, infer paired-end samples by filename, preview the generated table, write the CSV, and validate the result before you run the pipeline.

For local FASTQ files:

```bash
nvd samplesheet generate --from-dir ./fastqs --platform illumina --output samplesheet.csv
```

If your Illumina FASTQs use CASAVA-style names like `patient-001_S7_L003_R1_001.fastq.gz`, add `--sanitize` when you want the generated `sample_id` to be `patient-001` rather than `patient-001_S7_L003`:

```bash
nvd samplesheet generate --from-dir ./fastqs --platform illumina --sanitize --output samplesheet.csv
```

`--sanitize` only changes generated sample IDs. It does not group multiple lanes by itself; multi-lane Illumina inputs still produce one row per discovered read pair unless you also provide `--group-by illumina-lanes`.

For Illumina directories where each biological sample may have reads split across multiple lanes, use `--group-by illumina-lanes`:

```bash
nvd samplesheet generate --from-dir ./fastqs --platform illumina --group-by illumina-lanes --sanitize --output samplesheet.csv
```

For Nanopore/ONT files, use `--platform ont`:

```bash
nvd samplesheet generate --from-dir ./nanopore-fastqs --platform ont --output samplesheet.csv
```

For demultiplexed ONT barcode directories where each `barcodeXX` directory contains multiple FASTQ chunks, use `--group-by ont-barcodes` and point `--from-dir` at the directory containing those barcode directories, such as `fastq_pass`:

```bash
nvd samplesheet generate --from-dir ./fastq_pass --platform ont --group-by ont-barcodes --output samplesheet.csv
```

For public SRA inputs, put one accession per line in a text file:

```text
SRR33296246
SRR33296247
```

Then generate a samplesheet from that accession list:

```bash
nvd samplesheet generate --from-sra accessions.txt --platform illumina --output samplesheet.csv
```

NVD decodes each SRA run as a stream through target enrichment rather than materializing decoded raw FASTQ files. Raw-read FastQC therefore runs only for local FASTQ inputs; the `skip_fastqc` setting controls those local tasks. SRA reads rejoin local reads immediately after target enrichment and receive the same subsequent preprocessing.

If you want to inspect what NVD would write before touching the filesystem, use dry-run mode:

```bash
nvd samplesheet generate --from-dir ./fastqs --platform illumina --dry-run
```

You can also validate any existing samplesheet explicitly:

```bash
nvd samplesheet validate samplesheet.csv
```

Like other NVD subcommands, the samplesheet commands also have shorter aliases for command line wizards:

```bash
nvd samplesheet gen -d ./fastqs -p illumina -o samplesheet.csv
nvd samplesheet val samplesheet.csv
nvd ss gen -d ./fastqs -p illumina -o samplesheet.csv
nvd ss val samplesheet.csv
```

### Running NVD

If you have reference databases downloaded and a samplesheet generated, you're ready to run NVD!

#### Option 1: Using `nvd run`

The impetus for the `nvd` command line interface was to make complex Nextflow runs easier to launch, validate, resume, and repeat. The `nvd run` subcommand is the recommended entry point for normal use. It accepts the same kinds of runtime values you would otherwise pass to Nextflow, but it also handles params-file merging, preset lookup, config discovery, CHTC setup integration, taxonomy environment handling, and friendlier dry-run behavior.

For reproducibility, we recommend putting run settings in a YAML or JSON params file rather than building one long shell command. The generated params files include schema references, so editors like VS Code and Neovim can offer autocomplete and inline validation when YAML or JSON language support is installed.

Start by generating a params file and editing it for your environment:

```bash
nvd params init run.yaml
```

At minimum, a first run usually needs a samplesheet, an experiment ID, BLAST database settings, a deacon enrichment index, and a taxonomy directory. Those can all live in `run.yaml`; paths should point to locations visible to the machine or cluster worker that will execute the pipeline.

Before launching, validate the params file:

```bash
nvd params check run.yaml
```

If you are preparing the file on a laptop but the paths only exist on CHTC or another cluster, skip local path checks:

```bash
nvd params check run.yaml --no-check-paths
```

Then launch the run:

```bash
nvd run --params-file run.yaml --profile docker
```

You can preview the generated Nextflow command without starting the pipeline:

```bash
nvd run --params-file run.yaml --profile docker --dry-run
```

If you'd rather spell out your params in the command line, that's supported too:

```bash
nvd run \
  --samplesheet samplesheet.csv \
  --experiment-id exp001 \
  --blast-db /path/to/blast_db \
  --blast-db-prefix core_nt \
  --virus-index /path/to/human_infecting_viruses.k31w1.idx \
  --taxonomy-dir /path/to/taxdump \
  --profile docker
```

If your group has a shared preset, use it for common reference paths and defaults, then keep run-specific values in your params file:

```bash
nvd run --preset chtc-defaults --params-file run.yaml
```

CLI flags override both presets and params files, which is useful for small one-off changes:

```bash
nvd run --preset chtc-defaults --params-file run.yaml --results ./results/exp001
```

Resume with the same inputs by adding `--resume`, or ask NVD to resume the last cached command:

```bash
nvd run --params-file run.yaml --resume
nvd resume
```

Treat a results directory as belonging to one run identity and sample set. Same-run resume is supported for interrupted work; unrelated or concurrent reuse of a results directory is unsupported, especially with live FASTQ glob inputs.

NVD best-effort reporting retries twice and is then ignored so scientific work can finish. When available, the report artifacts are `${results}/nvd/multiqc_report.html` and `${results}/nvd/12_experiment_summary/multiqc_data/`; raw-read FastQC payloads may be partially available under `${results}/nvd/00_input_preparation/raw_fastq_qc/fastqc/` as generated `*_fastqc.zip` and `*_fastqc.html` files. Resolved input declarations are published under `${results}/nvd/00_input_preparation/input_resolution/`. `multiqc_data/nvd_inputs`, manifest fields/schema, generated YAML names, receipt schemas, and section IDs are internal and not a downstream API.

For more on authoring params, managing presets, samplesheet helpers, secrets, and taxonomy setup, see the [NVD CLI Guide](./docs/nvd_cli_guide.md).

**Note**: Prepend commands with `pixi run` when not in an active environment shell, for example `pixi run nvd run --params-file run.yaml`.

#### Option 2: Direct Nextflow Execution

Direct Nextflow execution is still available, but we recommend treating it as a lower-level fallback for debugging workflow behavior. The `nvd run` CLI handles parameter merging, preset lookup, config discovery, CHTC setup integration, taxonomy environment handling, and friendlier validation before it launches Nextflow.

If you do need to run Nextflow directly, pass the same explicit runtime values that `nvd run` would pass for you. In v3 there is no `--tools` selector as in v2; the main workflow runs the current NVD pipeline, and optional behavior is controlled by params.

```bash
nextflow run . \
  -profile docker \
  --samplesheet $YOUR_SAMPLESHEET \
  --experiment_id github_readme_test \
  --blast_db $YOUR_REFERENCE_PATH/blast_db \
  --blast_db_prefix core_nt \
  --virus_index $YOUR_REFERENCE_PATH/human_infecting_viruses.k31w1.idx \
  --taxonomy_dir $YOUR_TAXDUMP_PATH
```

This command assumes `YOUR_SAMPLESHEET` points to your samplesheet CSV, `YOUR_REFERENCE_PATH` points to the directory where the BLAST database directory and deacon index live, and `YOUR_TAXDUMP_PATH` points to an NCBI taxdump directory visible to the machine or worker running the pipeline.

If you are using a generated params file, direct Nextflow can consume it too:

```bash
nextflow run . -profile docker -params-file run.yaml
```

That said, prefer this equivalent CLI form unless you specifically need to bypass the wrapper:

```bash
nvd run --params-file run.yaml --profile docker
```

## Important Notes

### Network Requirements

NVD is designed so heavyweight references are prepared before pipeline execution. The BLAST database, deacon virus index, and NCBI taxonomy dump should be available before launching a serious run, especially on CHTC or other distributed systems where worker jobs may not have the same filesystem view or outbound network access as the login node.

Use `nvd taxonomy ensure` or the installer/setup flow to prepare taxonomy, and use `nvd taxonomy status` to inspect it. On CHTC, `nvd setup` records the shared taxonomy location in `NVD_TAXONOMY_DB`, and `nvd run` passes that through to the pipeline.

### Reference paths are explicit

The installer can download and arrange reference artifacts, but it does not silently persist BLAST or deacon paths as hidden runtime state. Put those paths in a params file, preset, CLI flags, or explicit Nextflow config.

### Taxonomy data

NVD uses NCBI taxonomy files for BLAST annotation and LCA resolution. The taxonomy directory should contain the standard taxdump files:

- `nodes.dmp`, `names.dmp`, `merged.dmp` - Raw NCBI taxonomy files
- `taxonomy.sqlite` - Indexed database for fast lookups

For local CLI taxonomy commands, NVD can manage a local taxonomy directory. For pipeline runs, especially distributed runs, the taxonomy directory should be explicit and visible to worker jobs.

Useful commands:

```bash
nvd taxonomy ensure --taxonomy-dir /path/to/taxdump
nvd taxonomy status --taxonomy-dir /path/to/taxdump
```

Existing taxonomy data is reused even when it is older than the freshness warning window. NVD downloads or rebuilds taxonomy only when required files are absent, which avoids mutating shared HPC taxonomy directories merely because they are old.

For pipeline runs, `taxonomy_mode` controls whether NVD may prepare missing taxonomy. The default `null` preserves legacy behavior: `NVD_TAXONOMY_OFFLINE=1` selects read-only mode, otherwise NVD prepares taxonomy only when required files are absent. Set `taxonomy_mode: read_only` to require prepared taxonomy and never download or rebuild during the run, or `taxonomy_mode: missing` to allow missing-only preparation explicitly.

For administrators refreshing a taxonomy directory outside a run, `nvd taxonomy ensure` accepts `--taxonomy-refresh missing|stale|force` and `--taxonomy-max-age-days`.


You can also set:

```bash
export NVD_TAXONOMY_DB=/shared/path/taxdump
```

When using `nvd run`, this environment variable is materialized into the pipeline's `--taxonomy_dir` parameter if you do not pass `--taxonomy-dir` directly.

### Offline Mode

For offline or restricted-network environments, pre-populate the BLAST database, deacon virus index, and taxonomy directory before launching the pipeline. To prevent taxonomy helpers from attempting network refreshes, set:

```bash
export NVD_TAXONOMY_OFFLINE=1
```

Offline mode requires the taxonomy directory to already contain the expected NCBI taxdump files.

## Testing

### Test tiers

| Command | What it runs | Network | When |
|---|---|---|---|
| `just test` | Pure Python and Nextflow-backed unit tests | none | Every save |
| `just e2e` | The whole pipeline on the committed fixtures | **none** | Every PR, in CI |
| `just e2e-full` | The same pipeline on the **full SRA runs** | ~190 MB download | Before tagging a release |

`just e2e` is **offline**. Every read it processes is committed to
`tests/data`, so it needs no network, no credentials and no download cache, and
it cannot be broken by an SRA outage.

> **`just e2e-full` is not redundant.** Because the default tier reads only
> local files, it never exercises `FETCH_FASTQ`/`sracha` - the code path that
> resolves an accession and streams it into Deacon. `just e2e-full` sets
> `NVD_E2E_USE_SRA=1`, which swaps the three committed downsamples for their
> source accessions and proves that path still works. It is the only tier that
> does, so run it before tagging a release. Both tiers run the same samples with
> the same sample ids and the same assertions; only the origin of the reads
> differs.
>
> In CI the offline tier is the `offline-nextflow` job and runs on every push and
> pull request. The full tier is the `full-sra-nextflow` job and runs only on
> `workflow_dispatch`, so it is there when you want it without putting an SRA
> download on the critical path of every PR.

### Test dataset

NVD's end-to-end test runs the whole pipeline on a small, fully documented
dataset. It has two parts: **downsampled copies of real SRA runs**, and samples
that are **simulated** on purpose. This section explains exactly how both are
built, so that anyone can rebuild them and get the same bytes back.

#### The downsampled real samples

Three real runs cover the code paths that simulated data cannot: real sequencer
error profiles, a real hybrid-capture library, and the long-read route. Each is
a seeded subsample of the full run, small enough to commit:

| Sample | Source | Platform | Fraction | Reads | Viral reads | Size | What it covers |
|---|---|---|---|---|---|---|---|
| `orf_virus_ov_pt001_2024` | ERR17363849 | Illumina | 0.05 | 7,759 pairs | 7,578 | 2.28 MB | Paired Illumina capture; assembles to contigs |
| `monkeypox_pt1020_2026` | ERR17356125 | Illumina | 0.02 | 16,184 pairs | 16,157 | 2.04 MB | The only real-library monkeypox sample |
| `sample_ont_srr27720442` | SRR27720442 | ONT | 0.1 | 6,035 reads | 4,823 | 3.47 MB | **The only long-read sample**; covers the long-read assembly route |

"Viral reads" is measured, not assumed: `deacon filter -a 1 -r 0` against
`tests/data/mini_virus_deacon.k31w1.idx`. Every fixture keeps thousands of
target reads, far above the measured assembly floor of roughly 1,000 viral
pairs, so the fractions have real headroom. **Do not lower a fraction** without
re-measuring: a fixture that loses its virus makes the test assert nothing.

The sample ids deliberately match the full runs' rather than carrying an `_s42`
suffix. The parity check compares a reduced run against a recording keyed on
full-run sample ids, so matching ids keep that comparison meaningful. The `_s42`
provenance marker lives in the file names instead.

Rebuild any of them - the downsample is byte-reproducible with seqkit 2.13.0:

```bash
# fetch the source run
pixi run -e dev sracha get --split split-3 --gzip-level 1 --threads 4 \
    --no-progress --yes --output-dir . ERR17363849

# downsample; give R1 and R2 the same seed so mates stay in sync
pixi run -e dev seqkit sample -s 42 -p 0.05 \
    -o tests/data/orf_virus_ov_pt001_2024_s42_R1.fastq.gz ERR17363849_1.fastq.gz
pixi run -e dev seqkit sample -s 42 -p 0.05 \
    -o tests/data/orf_virus_ov_pt001_2024_s42_R2.fastq.gz ERR17363849_2.fastq.gz
```

Per-file sizes, sha256s, source accessions and measured viral counts are in
`tests/data/e2e_sra_fixtures.manifest.json`. `tests/test_e2e_sra_fixtures.py`
checks the committed bytes against it, and fails if a FASTQ appears in
`tests/data` that the manifest does not document.

#### Why some of the test data is synthetic

NVD exists to find a **low-abundance** virus inside a **large** environmental
metagenome. Public data cannot give us that in a file small enough to test with,
for two independent reasons:

1. **Hybrid-capture libraries are not representative.** Every SRA run the test
   suite originally used was a probe-capture library in which 97-100% of reads
   are the target virus. Those runs confirm the pipeline's steps connect, but
   they never exercise the needle-in-a-haystack problem.
2. **A realistic low-abundance sample is inherently large.** Assembly needs
   roughly 10-30x depth, so the number of target reads required scales with the
   target's genome length, while the total read count scales as
   `target reads / target fraction`. Orf virus is 139,962 bp and monkeypox is
   about 197,000 bp, so a 1%-abundance Orf sample needs on the order of a
   million read pairs - over 100 MB for one sample.

Simulation removes both problems at once. We choose the abundance, we know the
ground truth exactly, and the sample is defined by a short recipe in version
control rather than by opaque FASTQ bytes.

#### What the simulated samples look like

Composition is modelled on a real 18-sample Illumina NovaSeq X wastewater run
(`rapid-ww-metagenomics` run `rww_20261029_32720`). The properties reproduced
are the ones that matter for this pipeline:

- Plant viruses dominate the sewage virome; tobamoviruses (pepper mild mottle
  virus, tobacco mosaic virus) were the most abundant and most frequently
  detected species in that run.
- Human enteric viruses sit below them: astrovirus, cosavirus, norovirus and
  mastadenovirus were all called repeatedly.
- crAssphage-type gut phage is a reliable sewage component.
- Bacteria make up the bulk of what survives host and rRNA depletion.
- **Large DNA viruses appear only as traces.** That run detected Poxviridae
  (molluscum contagiosum virus) in 6 of 18 samples on **21 reads in total**,
  covering at most **0.4%** of the genome.

Two samples are generated, deliberately on opposite sides of the assembly
threshold:

| Sample | Complexity | Genomes | Reads | Size | Targets | What it covers |
|---|---|---|---|---|---|---|
| `synthetic_ww_lowcx` | low | 5 | 100,000 (50,000 pairs) | 5.45 MB | Orf virus, 6.00% of reads, 6.5x depth | The assembly route: SPAdes builds 17 contigs >=200 bp, 135,712 bp total, N50 10,442 bp, longest 23,779 bp |
| `synthetic_ww_highcx` | high | 12 | 109,400 (54,700 pairs) | 5.79 MB | Orf virus 0.46% (0.54x), monkeypox 0.37% (0.31x) | The unassembled-read route: too shallow to assemble, exactly like a real sewage poxvirus, but still detected by BLAST on reads |

The high-complexity sample **cannot** assemble its targets, and that is the
point: at 0.3-0.5x depth SPAdes exits without writing contigs, so the sample
pins the behaviour NVD relies on when a large DNA virus shows up in sewage at
trace level.

Full per-genome composition, read counts, achieved fractions, expected coverage
and file checksums are written to `synthetic_metagenomes.manifest.json`
alongside the reads.

#### Rebuilding the simulated samples

```bash
pixi run -e dev python tests/scripts/build_synthetic_metagenomes.py \
    --out-dir tests/data --seed 42 --cpus 4
```

The reads are committed, so a rebuild is only needed to change the recipe or to
verify reproducibility; the end-to-end test never builds them. Rebuilding in
place overwrites the committed files, so check `git diff --stat` afterwards: a
faithful rebuild changes nothing.

Add `--only synthetic_ww_lowcx` to build a single sample. Reference genomes are
downloaded from NCBI and cached under `--cache-dir`, so a second run does no
network I/O.

Reproducibility rests on four things, all enforced by the builder:

- **Seed 42** is passed to InSilicoSeq, which fixes the reads.
- **The worker count is fixed at 4.** InSilicoSeq splits a run into one chunk
  per CPU and seeds each worker from the base seed, so the worker count is part
  of the random stream: the same seed at a different `--cpus` produces different
  reads. It is therefore a reproducibility parameter rather than a performance
  knob. It is recorded in the manifest, and `--cpus` should be left alone when
  reproducing a published checksum.
- **Compression is normalised.** A gzip header carries both a modification time
  and the original filename, either of which changes the compressed bytes while
  the reads stay identical. The builder therefore writes plain FASTQ from
  InSilicoSeq and compresses it itself with the timestamp zeroed and the
  filename blank - the library equivalent of `gzip -n`. One sha256 then serves
  both download integrity and rebuild verification.
- **Genome lengths are re-checked** against NCBI on every build. The coverage
  arithmetic, and therefore the whole design, depends on them, so a revised
  RefSeq record fails the build loudly instead of silently shifting an
  abundance.

Verify a rebuild against the published checksums:

```bash
sha256sum -c <(python - <<'PY'
import json, pathlib
manifest = json.loads(pathlib.Path(
    "tests/data/synthetic_metagenomes.manifest.json"
).read_text())
for sample in manifest["samples"]:
    for item in sample["files"]:
        print(f"{item['sha256']}  tests/data/{item['name']}")
PY
)
```

Tooling is pinned in the `dev` Pixi environment: `insilicoseq` 2.0.1, error
model `NovaSeq`, 151 bp reads. The manifest also records the NumPy version,
because NumPy supplies the random stream InSilicoSeq draws from and an upgrade
can change the reads even when the InSilicoSeq version has not moved. Note that InSilicoSeq's `--readcount_file` counts
**total reads**, not pairs, so `6000` means 3,000 pairs.

#### Ground truth

Because the reads are simulated from known genomes, every count is exact. The
built samples were checked against the pipeline's own tools:

- `deacon filter -a 1 -r 0` against the test virus index retains
  **6,000 / 100,000** reads for `synthetic_ww_lowcx` (6.000%, i.e. precisely the
  Orf reads) and **900 / 109,400** for `synthetic_ww_highcx` (0.823%, precisely
  500 Orf + 400 monkeypox), with **no** false positives from the ten background
  genomes.
- `blastn -task megablast` against the test database assigns 3,221 enriched
  reads to taxid 10258 (Orf virus) in the low-complexity sample, and 272 to
  10258 plus 221 to 10244 (monkeypox) in the high-complexity sample.

## Further Documentation

- **[NVD CLI Guide](./docs/nvd_cli_guide.md)** - Comprehensive guide to
  the `nvd` command-line tool, params files, and presets (recommended)
- **[Installation Guide](./docs/INSTALLATION.md)** - Detailed installation
  instructions using `install.sh`
- **[Direct Nextflow Examples](./docs/example_commands.md)** - Traditional
  Nextflow command examples
- **[Virus Enrichment Index Guide](./docs/virus_enrichment_index.md)** - Notes on
  the deacon human-infecting virus enrichment index
- **[Contributor Guide](./docs/contributor_guide.md)** - Development guidelines
  and best practices

## Grab bag of features

- **Multi-platform sequencing support**: Seamlessly processes both Illumina and Oxford Nanopore data with platform-specific optimizations
- **Smart contig assembly**: Automatically assembles reads with SPAdes and filters contigs for optimal classification accuracy
- **Two-phase BLAST verification**: Uses both megablast and blastn with intelligent filtering to minimize false positives
- **Least Common Ancestor (LCA) resolution**: Resolves ambiguous BLAST hits by computing taxonomic consensus. The references scoring at least 95% as highly as the best retained hit decide the assignment: when they agree on one taxid, that taxid is assigned directly, and when they span several taxids, NVD assigns their lowest common ancestor to avoid over-specificity when closely-scoring hits disagree at the species level
- **Human read scrubbing**: Built-in capability to remove human sequences for privacy-compliant public data sharing
- **LIMS data integration**: Native LabKey LIMS integration with WebDAV file uploads and structured metadata management
- **Comprehensive quality control**: Read counting, contig metrics, and BLAST hit validation throughout the pipeline
- **Production-ready deployment**: Docker/Apptainer containerization with Pixi environment management for reproducible execution
- **Intelligent error handling**: Robust retry logic and graceful failure modes for reliable high-throughput processing
- **SRA integration**: Direct processing of NCBI SRA datasets alongside local FASTQ files
- **Real-time validation**: Pre-flight checks for database integrity and API connectivity
- **Multi-format output**: Generates taxonomic reports, FASTA sequences, and structured CSV files for downstream analysis

## Citation

Coming soon!

## Acknowledgments

- [Marc Johnson](https://medicine.missouri.edu/faculty/marc-johnson-phd) and
  [Shelby O'Connor](https://slo.pathology.wisc.edu), our partners in innovative pathogen monitoring from environmental samples.
- Kenneth Katz, NCBI, for developing NCBI STAT, maintaining pre-built databases
  for STAT, and helpful discusssions
- [C. Titus Brown](https://www.vetmed.ucdavis.edu/faculty/c-titus-brown), for helpful discussions of using kmer classifiers as part of metagenomic workflows
- Development funded by [Inkfish](https://ink.fish)

## License

See `LICENSE` for more information. NVD2's predecessor used the [copyleft](https://en.wikipedia.org/wiki/Copyleft) GPLv3 license, which means we have to as well. This means you’re welcome to use it, share it, and modify it, **as long as any changes you distribute are also shared under the same
license**.

By contributing to this project, you are thus locked into agreeing that your code will be released under GPLv3. This means:

- **Share alike** – if you share modified versions of this project, they _must_ also be under GPLv3.
- **Freedom to use** – anyone can use the code for personal, educational, or commercial purposes, as long as they respect the license.
- **Source availability** – if you distribute the software (original or modified), you must also make the source code available under GPLv3.
- **Community contributions** – your pull requests and patches automatically become part of the GPLv3-licensed project.
- **Commercial use** - You’re free to use NVD2 code in commercial contexts, but you can’t combine it with proprietary software without open-sourcing that software under GPLv3 too.
- **No Warranty and Liability** - The software is provided as-is, without any warranty or liability.
