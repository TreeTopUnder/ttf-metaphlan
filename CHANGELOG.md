# Changelog

All notable changes to `ttf-metaphlan` are documented in this file.

## [0.1.1] - 2026-11-28

### Changed

- Bowtie2 host-read removal is **off by default** (`--skip_host_removal` default `true`). Trimmed reads from fastp go directly to MetaPhlAn; no host index is required or staged unless you set `--skip_host_removal false`.
- Enable host removal explicitly with `--skip_host_removal false` and `--host_index` (default S3 GRCh38_noalt_as prefix unchanged).
- Boolean CLI values for `--skip_host_removal` are normalised via `RefPaths.truthyParam` so `false` enables host removal reliably.