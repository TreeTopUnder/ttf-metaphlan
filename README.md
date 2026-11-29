# ttf-metaphlan

Shotgun Taxonomic Profiling (MetaPhlAn 4) — a lean Nextflow DSL2 pipeline maintained by TreeTopUnder.

**Research use only. Not for clinical or diagnostic use.**

Version `0.1.1` profiles Illumina shotgun metagenomes with MetaPhlAn 4.1.1: fastp quality control and trimming, optional Bowtie2 host-read removal (off by default), MetaPhlAn 4 taxonomic profiling, merged and tidy tables, optional phyloseq RDS and Krona plots, MultiQC, and optional StrainPhlAn 4 strain-level trees (`--run_strainphlan`, off by default).

## What it does

1. Trim and quality-filter reads with fastp (`--min_read_len`, default 70).
2. Optionally remove host reads with Bowtie2 against `--host_index` when `--skip_host_removal false`. Host-aligned BAMs and host reads are never published; only unmapped reads continue.
3. Profile taxonomy with MetaPhlAn 4 (`mpa_vJun23_CHOCOPhlAnSGB_202403` by default).
4. Merge sample profiles and write species-level (`s__`) and SGB-level (`t__`) tables.
5. Optionally build a phyloseq RDS and Krona charts, and always write a MultiQC report.
6. Optionally run StrainPhlAn 4 on selected SGB clades.

## Inputs

`--input` samplesheet CSV (required):

```csv
sample,fastq_1,fastq_2
SAMPLE_PE,/path/to/SAMPLE_PE_R1.fastq.gz,/path/to/SAMPLE_PE_R2.fastq.gz
SAMPLE_SE,/path/to/SAMPLE_SE.fastq.gz,
```

- Paired-end: set `fastq_1` and `fastq_2`.
- Single-end: leave `fastq_2` blank.
- Paths may be absolute or relative to the launch directory or pipeline root.

Optional `--metadata` TSV for phyloseq `sample_data`. The first column must be `ID` or `sample` and must match samplesheet sample IDs:

```tsv
sample	condition	batch
SAMPLE_PE	control	1
SAMPLE_SE	treatment	1
```

## Outputs

```
outdir/
  qc/fastp/*.fastp.json
  qc/fastp/*.fastp.html
  host_removal/*.bowtie2.log              # when --skip_host_removal false
  host_removal/host_removal_summary.tsv   # when --skip_host_removal false
  metaphlan/*.profile.txt
  metaphlan/*.biom
  metaphlan/merged_abundance_table.tsv
  metaphlan/merged_species_table.tsv
  metaphlan/merged_sgb_table.tsv
  phyloseq/metaphlan_phyloseq.rds
  krona/krona_combined.html
  krona/<sample>.krona.html
  multiqc/multiqc_report.html
  multiqc/multiqc_data/multiqc_general_stats.txt
  pipeline_info/software_versions.yml
  strainphlan/consensus_markers/*.json.bz2   # when --run_strainphlan
  strainphlan/strainphlan_summary.tsv        # when --run_strainphlan
  strainphlan/selected_clades.txt            # when --run_strainphlan
  strainphlan/<clade>/RAxML_bestTree.*.tre   # when a clade passes StrainPhlAn QC
  strainphlan/<clade>/*.aln
  strainphlan/<clade>/*.info
  strainphlan/<clade>/status.txt
```

`merged_species_table.tsv` is the `s__` level (excluding `t__`). `merged_sgb_table.tsv` is the SGB `t__` level. Phyloseq uses SGB abundances when present, with taxonomy ranks Kingdom through SGB, optional `sample_data`, and optional `phy_tree` if an SGB `.nwk` file is inside `--metaphlan_db`.

When `--run_strainphlan` is true, MetaPhlAn writes compressed SAM alignments (`*.sam.bz2`) in the work directory only — they are not published. `sample2markers.py` (MetaPhlAn 4.1.1) turns those SAMs into consensus markers. Clades are either the explicit `--strainphlan_clades` list or up to `--strainphlan_top_n` SGBs present in at least `--strainphlan_min_samples` samples. If a clade has too few markers or samples for StrainPhlAn QC, that clade writes `status.txt` and the rest of the pipeline continues.

## Requirements

- Nextflow 23.10.0 or later (the pipeline manifest requires `>=23.10.0`). TreeTopFlow production has been run with Nextflow 26.04.6.
- Docker, Singularity, or Conda. The documented command-line path uses `-profile docker` (images from quay.io / Biocontainers).
- A MetaPhlAn 4 CHOCOPhlAnSGB database (default below). A Bowtie2 host index is required only when host removal is enabled.

## Quick start

```bash
nextflow run TreeTopUnder/ttf-metaphlan -r v0.1.1 \
  --input samplesheet.csv \
  --outdir results \
  -profile docker
```

Optional metadata:

```bash
nextflow run TreeTopUnder/ttf-metaphlan -r v0.1.1 \
  --input samplesheet.csv \
  --outdir results \
  --metadata metadata.tsv \
  -profile docker
```

The S3 defaults below are used unless you override them. `--host_index` is staged only when you enable host removal (`--skip_host_removal false`). If you cannot read the default `s3://codonyat/refdb/public/...` prefixes, pass the HTTPS mirrors or a local path, for example:

```bash
nextflow run TreeTopUnder/ttf-metaphlan -r v0.1.1 \
  --input samplesheet.csv \
  --outdir results \
  --metaphlan_db https://refdb.treetopunder.com/metaphlan4/mpa_vJun23_CHOCOPhlAnSGB_202403/ \
  -profile docker
```

AWS Batch (TreeTopFlow controllers pass the worker config with `-c`; do not require `--aws_queue`):

```bash
nextflow run TreeTopUnder/ttf-metaphlan -r v0.1.1 \
  -profile awsbatch \
  -c /path/to/worker/awsbatch.config \
  -work-dir s3://bucket/work \
  --input samplesheet.csv \
  --outdir s3://bucket/results
```

Stub-run (DAG compile, no containers required), from a clone:

```bash
nextflow run . -profile test -stub-run --outdir results_nohost
nextflow run . -profile test -stub-run --skip_host_removal false --outdir results_host
nextflow run . -profile test -stub-run --run_strainphlan true --strainphlan_min_samples 2 --outdir results_strain_auto
```

## Parameters

| Parameter | Default | Description |
|---|---|---|
| `--input` | required | Samplesheet CSV |
| `--outdir` | required | Output directory (local or `s3://`) |
| `--metadata` | `null` | Optional sample metadata TSV |
| `--metaphlan_db` | `s3://codonyat/refdb/public/metaphlan4/mpa_vJun23_CHOCOPhlAnSGB_202403` | Unpacked MetaPhlAn 4 CHOCOPhlAnSGB directory (or `.tar`/`.tar.gz`). HTTPS: `https://refdb.treetopunder.com/metaphlan4/mpa_vJun23_CHOCOPhlAnSGB_202403/` |
| `--host_index` | `s3://codonyat/refdb/public/host/GRCh38_noalt_as` | Unpacked GRCh38_noalt_as Bowtie2 directory (or `.tar`/`.tar.gz`). Required only when host removal is enabled (`--skip_host_removal false`). HTTPS: `https://refdb.treetopunder.com/host/GRCh38_noalt_as/` |
| `--skip_host_removal` | `true` | When true (default), trimmed reads go straight to MetaPhlAn. Set to `false` to run Bowtie2 host removal against `--host_index` first |
| `--analysis_type` | `rel_ab_w_read_stats` | MetaPhlAn `-t` (`rel_ab_w_read_stats` or `rel_ab`) |
| `--add_viruses` | `false` | Pass `--add_viruses` |
| `--unclassified_estimation` | `true` | Pass `--unclassified_estimation` |
| `--min_read_len` | `70` | fastp `--length_required` |
| `--skip_krona` | `false` | Skip Krona plots |
| `--skip_phyloseq` | `false` | Skip phyloseq RDS |
| `--run_strainphlan` | `false` | Run StrainPhlAn 4 (research use only) |
| `--strainphlan_clades` | `null` | Optional comma-separated SGB clade IDs (`t__SGB1877,t__SGB15316`). If unset, auto-selects top shared SGBs |
| `--strainphlan_top_n` | `5` | Max auto-selected SGB clades when `--strainphlan_clades` is unset |
| `--strainphlan_min_samples` | `4` | Minimum samples carrying an SGB clade for StrainPhlAn tree building |
| `--strainphlan_phylophlan_mode` | `fast` | PhyloPhlAn preset for StrainPhlAn (`fast` or `accurate`) |

Host indexes and MetaPhlAn databases may be an unpacked directory (local or `s3://`, trailing slash optional) or a `.tar` / `.tar.gz` archive (unpacked with `nf-core/untar`).

## Reference databases

Defaults are unpacked prefixes on S3 (`s3://codonyat/refdb/public/...`), mirrored at `https://refdb.treetopunder.com`. Override with `--metaphlan_db` / `--host_index` for a local copy or a `.tar`/`.tar.gz` archive. `-profile test` points both params at `tests/fixtures/` so stub-runs stay offline.

| Resource | Default S3 prefix | HTTPS mirror | Contents |
|---|---|---|---|
| MetaPhlAn 4 (`mpa_vJun23_CHOCOPhlAnSGB_202403`) | `s3://codonyat/refdb/public/metaphlan4/mpa_vJun23_CHOCOPhlAnSGB_202403` | https://refdb.treetopunder.com/metaphlan4/mpa_vJun23_CHOCOPhlAnSGB_202403/ | Flat unpacked dir: `mpa_vJun23_CHOCOPhlAnSGB_202403.pkl`, `.{1,2,3,4,rev.1,rev.2}.bt2l`, `mpa_vJun23_CHOCOPhlAnSGB_202403.nwk`, `mpa_latest`, and related files |
| Host genome (`GRCh38_noalt_as`) | `s3://codonyat/refdb/public/host/GRCh38_noalt_as` | https://refdb.treetopunder.com/host/GRCh38_noalt_as/ | Unpacked dir: `GRCh38_noalt_as.{1,2,3,4}.bt2`, `GRCh38_noalt_as.rev.{1,2}.bt2` |

## Citations

If you use this pipeline, please cite the core tools and, where you use them, the optional steps:

- Blanco-Míguez A, Beghini F, Cumbo F, *et al.* Extending and improving metagenomic taxonomic profiling with uncharacterized species using MetaPhlAn 4. *Nature Biotechnology* (2023). https://doi.org/10.1038/s41587-023-01688-w
- Chen S, Zhou Y, Chen Y, Gu J. fastp: an ultra-fast all-in-one FASTQ preprocessor. *Bioinformatics* (2018) 34:i884–i890. https://doi.org/10.1093/bioinformatics/bty560
- Langmead B, Salzberg SL. Fast gapped-read alignment with Bowtie 2. *Nature Methods* (2012) 9:357–359. https://doi.org/10.1038/nmeth.1923
- Ondov BD, Bergman NH, Phillippy AM. Interactive metagenomic visualization in a Web browser. *BMC Bioinformatics* (2011) 12:385. https://doi.org/10.1186/1471-2105-12-385
- Ewels P, Magnusson M, Lundin S, Käller M. MultiQC: summarize analysis results for multiple tools and samples in a single report. *Bioinformatics* (2016) 32:3047–3048. https://doi.org/10.1093/bioinformatics/btw354
- McMurdie PJ, Holmes S. phyloseq: an R package for reproducible interactive analysis and graphics of microbiome census data. *PLOS ONE* (2013) 8:e61217. https://doi.org/10.1371/journal.pone.0061217
- Di Tommaso P, *et al.* Nextflow enables reproducible computational workflows. *Nature Biotechnology* (2017) 35:316–319. https://doi.org/10.1038/nbt.3820
- Ewels P, *et al.* The nf-core framework for community-curated bioinformatics pipelines. *Nature Biotechnology* (2020) 38:276–278. https://doi.org/10.1038/s41587-020-0439-x

StrainPhlAn is distributed with MetaPhlAn 4. Cite the MetaPhlAn 4 paper above when you use `--run_strainphlan`. See also the [MetaPhlAn citation notes](https://github.com/biobakery/MetaPhlAn) for any additional StrainPhlAn references the authors request.

## Maintained by TreeTopUnder

This pipeline is maintained by TreeTopUnder.

https://treetopunder.com

## Available in TreeTopFlow

You can run this analysis in TreeTopFlow without using the command line, when the pipeline is enabled for your team.

TreeTopFlow: https://flow.treetopunder.com

In TreeTopFlow it is listed as **Shotgun Taxonomic Profiling (MetaPhlAn 4)**.

## Third-party tools and licences

The MIT licence below covers this pipeline’s Nextflow workflow, configuration, and local helper scripts. It does not cover the tools the pipeline calls, the nf-core modules they are wrapped in, or the reference databases. Those keep their own terms. The pipeline invokes the tools as separate programs in containers; it does not bundle their source.

| Component | Version in this pipeline | Licence (software) | Notes |
|---|---|---|---|
| MetaPhlAn / StrainPhlAn | 4.1.1 (`biocontainers/metaphlan:4.1.1--pyhdfd78af_0`) | MIT | https://github.com/biobakery/MetaPhlAn |
| CHOCOPhlAnSGB database (`mpa_vJun23_CHOCOPhlAnSGB_202403`) | default `--metaphlan_db` | Not stated in a licence file with the database | See the licence note below |
| fastp | 0.24.0 | MIT | |
| Bowtie2 | 2.5.4 | GPL-3.0 | Host removal, when enabled |
| samtools / htslib | 1.21 (with the Bowtie2 module) | MIT | |
| Krona Tools | 2.8.1 | BSD-3-Clause-style (Battelle National Biodefense Institute), with a separate KRONA trademark restriction | https://github.com/marbl/Krona |
| MultiQC | 1.29 (`biocontainers/multiqc:1.29--pyhdfd78af_0`) | GPL-3.0 | |
| phyloseq | 1.46.0 (`biocontainers/bioconductor-phyloseq:1.46.0--r43hdfd78af_0`) | AGPL-3.0 | Optional RDS output |
| nf-core modules | vendored in `modules/nf-core` | MIT | https://github.com/nf-core/modules |
| Nextflow | required `>=23.10.0` | Apache-2.0 | |

**CHOCOPhlAn / MetaPhlAn database.** MetaPhlAn itself is MIT-licensed. The marker database used here is distributed by bioBakery without a licence file in the database tree. A June 2026 question on the [bioBakery forum](https://forum.biobakery.org/t/license-for-chocophlan/8951) about storing the database on servers for a commercial hosted service had no public reply at the time of this draft. Confirm terms with the authors before relying on a mirror (including `https://refdb.treetopunder.com`) in a commercial service.

**Human host index.** `GRCh38_noalt_as` is a prebuilt Bowtie2 index of the GRCh38 assembly without alternate haplotypes. The underlying assembly is from the Genome Reference Consortium. Confirm any additional terms that apply to the particular index files you redistribute.

Users are responsible for complying with the licences of the tools and data they run.

## Licence

This pipeline’s code is released under the MIT Licence. Copyright (c) 2026 TreeTopUnder. See [LICENSE](LICENSE).
