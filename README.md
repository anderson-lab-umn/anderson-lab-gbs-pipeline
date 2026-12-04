# Anderson Lab GBS Pipeline

[![DOI](https://zenodo.org/badge/github/980817603.svg)](https://doi.org/10.5281/zenodo.24846900)

A five-step SLURM pipeline that turns raw, multiplexed genotyping-by-sequencing (GBS) reads into a filtered, analysis-ready VCF of SNP calls. It was developed in the Anderson Lab (Department of Agronomy and Plant Genetics, University of Minnesota) for two-enzyme (PstI–MspI) GBS libraries prepared following Poland et al. (2012), and runs on the Minnesota Supercomputing Institute (MSI) cluster.

Supported crops: hexaploid wheat (*Triticum aestivum*), intermediate wheatgrass/Kernza (*Thinopyrum intermedium*), rye (*Secale cereale*), pennycress (*Thlaspi arvense*), and camelina (*Camelina sativa*).

**Authors:** Emily Conley ([ORCID 0000-0001-5110-3745](https://orcid.org/0000-0001-5110-3745)) and James A. Anderson
**Current version:** 1.0.0. See [CHANGELOG.md](CHANGELOG.md).

If you use this pipeline, please cite it (see [Citation](#citation)).

---

## Pipeline overview

| Step | Script | What it does |
|---|---|---|
| Setup | `00_pipeline_setup.sh` | Interactively builds the project config file (`<pop>.cfg`) |
| Setup | `00_build_pipeline_barcode_files.R` | Builds per-pool barcode files from a sample manifest and the barcode plate reference |
| 1 | `01_demux_and_concat.sh` | Demultiplexes each pool with Sabre, checks FASTQ integrity, and concatenates each sample's reads (both barcodes, all pools) into one FASTQ |
| 2 | `02_trim_adapters.sh` | Trims the adapter (`AGATCGGAAGAGC`) with Cutadapt and discards reads shorter than `read_len` |
| 3 | `03_align_and_verify.sh` | Aligns reads with BWA-MEM; keeps primary alignments with MAPQ ≥ `align_q`; sorts and indexes BAMs; sets aside blanks and placeholders; verifies read counts |
| 4 | `04_variant_calling.sh` | Calls SNPs per chromosome with BCFtools `mpileup`/`call`; concatenates into one master VCF with clean sample names |
| 5 | `05_filter_variants.sh` | Filters the master VCF; thresholds are set per project (presets provided) and recorded in a provenance file |

Step 2 trims adapters and filters reads by length only. **No base-quality trimming is performed.**

### Default settings

These are the defaults offered by `00_pipeline_setup.sh`. Every run's actual values are stored in its `.cfg` file and copied to the Step 5 provenance record.

| Setting | Default | Where applied |
|---|---|---|
| Minimum read length after trimming (`read_len`) | 60 bp | Step 2, Cutadapt `-m` |
| Minimum alignment mapping quality (`align_q`) | 30 | Step 3, `samtools view -q` |
| Alignments removed | unmapped, secondary, supplementary | Step 3, `samtools view -F 2308` |
| Base alignment quality (BAQ) | disabled | Step 4, `bcftools mpileup -B` |
| Indels | skipped | Step 4, `bcftools mpileup -I` |
| Caller | consensus | Step 4, `bcftools call -c` |
| Unplaced scaffolds | excluded | Step 4 |
| Minimum site mapping quality (`MQ`) | 40 | Step 5 |

---

## Requirements

The scripts are written for MSI (SLURM, environment modules, `/scratch.global`). To run them elsewhere, see [Adapting to another cluster](#adapting-to-another-cluster).

| Software | Version used | Reference |
|---|---|---|
| Sabre | 1.000 (Bioconda) | https://github.com/najoshi/sabre |
| Cutadapt | 5.0 | Martin (2011) |
| BWA (BWA-MEM) | 0.7.17-r1188 | Li (2013) |
| SAMtools | 1.21 | Danecek et al. (2021) |
| BCFtools / HTSlib | 1.23.1 / 1.23.1 (MSI module `bcftools/1.23.1`). Data called before Dec 2026 used MSI's mislabeled `bcftools/1.16-gcc-8.2.0-5d4xg4y` module, which is actually BCFtools 1.6 (HTSlib 1.16) | Danecek et al. (2021) |
| GNU parallel | 20210822 | Tange (2011) |
| R (base only) | ≥ 4.0 | R Core Team |

Sabre runs from a conda environment. Recreate it from `environment.yml`:

```
conda env create -f environment.yml -p /path/to/conda_envs/sabre
```

Then set `SABRE_ENV` in `01_demux_and_concat.sh` to that path.

The reference genome must be indexed with both `bwa index` and `samtools faidx`. `00_pipeline_setup.sh` checks for both indexes and warns if either is missing.

Each run records the tool versions it actually used (see [Outputs](#outputs)).

---

## Repository layout

```
scripts/          00–05 pipeline scripts and the barcode-file builder
barcodes/         GBS_barcode_plate_reference_A-P.txt (barcode + cut-site sequences, plates A–P)
templates/        sample_manifest_template.txt (Pool, BCcombo, well, LineID)
docs/             Anderson Lab GBS Pipeline protocol (full step-by-step guide)
environment.yml   conda environment for Sabre
```

---

## Quick start

The full protocol in `docs/` covers each step in detail, including troubleshooting and resource benchmarks. In brief:

1. **Create the config file.** Run `bash 00_pipeline_setup.sh` and answer the prompts: crop, reference assembly, number of pools, and read-processing and calling options. The config is written to `$PROJECT_ROOT/<crop>/<pop>/keyDir/<pop>.cfg`.
2. **Build barcode files.** Copy `templates/sample_manifest_template.txt`, fill in the `LineID` column, and run:
   ```
   Rscript 00_build_pipeline_barcode_files.R --pop <pop> \
       --manifest sample_manifest.txt \
       --reference GBS_barcode_plate_reference_A-P.txt \
       --outdir $PROJECT_ROOT/<crop>/<pop>/keyDir
   ```
   Any barcode used more than once within a pool is dropped from that pool, because it can't be demultiplexed reliably. Leave the `LineID` cell **empty** for unused wells. The script stops if a LineID is `NA`, an Excel error such as `#VALUE!`, or contains characters other than letters, digits, `.`, `_` and `-`.

   Name negative controls with "blank" in the LineID (e.g. `F62026_blank0001`) and non-germinated lines with an `x...x` placeholder (e.g. `F62026_x0018x`). Step 3 sets both aside, so they don't stop the run with zero reads.
3. **Stage the raw reads** in `keyDir` as `<pop>_pool<N>.fastq.gz`, one file per pool.
4. **Run Steps 1–5 in order.** Each script finds the project from its SLURM job name. The scripts ship with a `POP` placeholder and stop if it hasn't been replaced. Either edit the `#SBATCH --job-name` line or set the name when you submit:

   ```
   sbatch --job-name=F62026_demux_concat 01_demux_and_concat.sh
   ```

   | Step | Job name |
   |---|---|
   | 1 | `<pop>_demux_concat` |
   | 2 | `<pop>_trim` |
   | 3 | `<pop>_align_verify` |
   | 4 | `<pop>_varcall` |
   | 5 | `filter<pop>` (a prefix, not a suffix) |

5. **Before Step 5,** set every value in its `USER-EDITABLE FILTERING PARAMETERS` block. Presets are provided for GWAS, genomic prediction, and mapping populations. The script won't run while any value is still `CHANGE_ME`.

### Outputs

- **Step 3:** one coordinate-sorted, CSI-indexed BAM per sample (`<LineID>.fs.bam`). These BAMs are also suitable for read-count analyses, e.g. `bedtools multicov`.
- **Step 4:** the unfiltered master VCF (`<pop>.vcf`), with sample columns named by LineID.
- **Step 5:** the filtered VCF (`<pop>.filtered.vcf.gz`) and a provenance record (`<pop>.run_provenance.txt`). The record lists every setting used and the version of each tool used in Steps 1–5.
- **Every step** appends the tool versions it used to `keyDir/<pop>.tool_versions.txt`.

`/scratch.global` is purged periodically. Copy the final VCF, the provenance record, and the BAMs to permanent storage.

---

## Adapting to another cluster

Each script starts with a **SITE CONFIGURATION** block, which holds all of its site-specific paths:

| Variable | Scripts | MSI value |
|---|---|---|
| `PROJECT_ROOT` | all (00–05); must match | `/scratch.global/wheatlab` |
| `GENOME_ROOT` | 00 setup | `/projects/standard/janderso/shared/genomes` |
| `CONDA_ACTIVATE`, `SABRE_ENV` | 01 | MSI anaconda install; Sabre conda environment |
| `PARALLEL_BIN` | 01, 02 | GNU parallel usable inside `compat-start` |

You'll also need to change the `module load` lines, the SLURM partitions and resource requests in each `#SBATCH` header, and the MSI-specific `compat-start` compatibility layer used in Steps 1–2. Outside MSI, the `compat-start` blocks can usually be run directly.

---

## Citation

If you use this pipeline, please cite:

> Conley, E., Fraser, M. H., Zhang, X., Bajgain, P., Gao, L., & Anderson, J. A. (2026). *Anderson Lab GBS Pipeline* (Version 1.0.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.24846901

Please also cite the tools the pipeline wraps:

- Danecek, P., Bonfield, J. K., Liddle, J., Marshall, J., Ohan, V., Pollard, M. O., Whitwham, A., Keane, T., McCarthy, S. A., Davies, R. M., & Li, H. (2021). Twelve years of SAMtools and BCFtools. *GigaScience*, 10(2), giab008.
- Li, H. (2013). Aligning sequence reads, clone sequences and assembly contigs with BWA-MEM. *arXiv*:1303.3997.
- Martin, M. (2011). Cutadapt removes adapter sequences from high-throughput sequencing reads. *EMBnet.journal*, 17(1), 10–12.
- Poland, J. A., Brown, P. J., Sorrells, M. E., & Jannink, J.-L. (2012). Development of high-density genetic maps for barley and wheat using a novel two-enzyme genotyping-by-sequencing approach. *PLoS ONE*, 7(2), e32253.
- Sabre: https://github.com/najoshi/sabre

A machine-readable citation is in `CITATION.cff`.

---

## License

Copyright © 2026 Regents of the University of Minnesota. Released under the [MIT License](LICENSE); see [Copyright.txt](Copyright.txt). Authorship and citation are unaffected: please cite as shown in [Citation](#citation).

## Acknowledgments

Developed in the lab of James A. Anderson, University of Minnesota. The pipeline unifies and extends earlier standalone scripts used in the lab, with contributions from Max Fraser, Prabin Bajgain, Xiaofei Zhang, and Liangliang Gao.

The author acknowledges the Minnesota Supercomputing Institute (MSI) at the University of Minnesota for providing resources that contributed to the development of this pipeline.

If you publish results produced with this pipeline on MSI, MSI asks you to acknowledge it, e.g.: *"The authors acknowledge the Minnesota Supercomputing Institute (MSI) at the University of Minnesota for providing resources that contributed to the research results reported within this paper."*

## Contact

Emily Conley (econley@umn.edu), Department of Agronomy and Plant Genetics, University of Minnesota. Please report problems through [GitHub Issues](https://github.com/anderson-lab-umn/anderson-lab-gbs-pipeline/issues).
