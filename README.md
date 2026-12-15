# idisba

Research scripts for copy-number variant (CNV) analysis in human sequencing data. The repository includes an exome-depth workflow, a whole-genome sequencing workflow, VarScan/Circular Binary Segmentation utilities, and a BAM preparation script.

These are standalone scripts, not a single turnkey pipeline. They use local paths and example sample names that need to be reviewed before use.

## Repository contents

| File | Purpose |
| --- | --- |
| `exome_depth.R` | Uses ExomeDepth to call CNVs from exon-level read counts, comparing a case exome with an aggregate reference built from control exomes. Uses the `hg19` exon annotation. |
| `cnmops.R` | Uses `cn.mops` to estimate copy numbers from WGS BAM files, with read counts summarized in 25 kb windows. |
| `CBS_CNV.R` | Provides functions for VarScan copy-number output, Circular Binary Segmentation with DNAcopy, event merging, gene overlap, and CNV plots. |
| `picard.sh` | Sorts BAM files, marks duplicates, adds read groups, reorders reads to match a reference, and indexes the reordered BAMs using SAMtools and Picard. |

## Requirements

The scripts require R and the packages they load:

- `exome_depth.R`: `ExomeDepth`.
- `cnmops.R`: `cn.mops`.
- `CBS_CNV.R`: `DNAcopy`, `tibble`, `ggplot2`, and `ggrepel`. The plotting code also uses `scales`.
- `picard.sh`: Bash, Java, SAMtools, and Picard.

The CBS workflow also calls external tools: VarScan, `mergeSegments.pl`, and BEDTools. The scripts do not pin software or package versions.

## Inputs and configuration

Input data are not included. Before running a script, update its paths, reference files, sample names, and parameters to match your data and environment.

| Script | Inputs and configuration |
| --- | --- |
| `exome_depth.R` | Case BAM and BAI files, control exome BAM and BAI files for the aggregate reference, and the `hg19` reference FASTA used for GC-content calculation. The script contains example sample identifiers and local paths. |
| `cnmops.R` | WGS BAM files in the configured working directory and a chromosome list file. The script specifies example sample names and a 25 kb read-count window. |
| `CBS_CNV.R` | VarScan `.copynumber` output, `refArmSize.txt`, `mergeSegments.pl`, BEDTools, and a gene-coordinate BED file for the hg19 assembly. |
| `picard.sh` | BAM files matching `*[0-9].bam`, an hg19 reference FASTA, SAMtools, Java, and the Picard directory. Edit `REF_GENOME` and `PICARD_DIR` before running. |

The scripts contain machine-specific paths and fixed sample names. Verify input formats, reference build, chromosome naming, and sample matching before analysis. Human sequencing data may contain sensitive information; only store or share data in accordance with the applicable consent and data-governance requirements.

## Workflow notes

### Exome CNV calling

`exome_depth.R` calculates exon-level read counts and uses ExomeDepth to compare each case against a selected aggregate reference set. The script assumes that the reference exomes do not contain the CNVs of interest. Review control selection and the case-to-reference correlation before interpreting calls.

### WGS copy-number analysis

`cnmops.R` builds a read-count matrix from BAM files and runs `cn.mops` over 25 kb windows. This script is configured for WGS data and is separate from the exome workflow.

### VarScan and CBS utilities

`CBS_CNV.R` documents a workflow beginning with VarScan `copynumber` output, followed by segmentation with DNAcopy. It also includes utilities for merging events and intersecting predicted CNVs with gene coordinates.

### BAM preparation

Review the Picard and SAMtools paths and the reference assembly in `picard.sh` before running it. The script removes intermediate sorted, duplicate-marked, and read-group BAM files after producing the reordered BAM and its index. Keep separate backups if those intermediate files are needed.

## Running the scripts

After configuring the paths, tools, sample names, and input files, run the relevant script. For example:

```sh
Rscript exome_depth.R
Rscript cnmops.R
Rscript CBS_CNV.R
bash picard.sh
```

The scripts do not expose a common command-line interface. Review the code and its assumptions before running it on new samples.

## Outputs

`cnmops.R` writes CNV calls to `cnmops_CNVs.bed`. The CBS utilities write text and BED outputs when their functions are called. `exome_depth.R` creates call objects and plots in the R session; configure explicit output files if results need to be saved for later use.

## Reproducibility and interpretation

The repository does not include input data, pinned software versions, or a test dataset. Record the reference genome build, input data provenance, software and package versions, and any changes to paths or calling parameters for each analysis.

CNV calls are computational results that require review and validation appropriate to the study. The example thresholds and sample configurations in these scripts should not be assumed suitable for every dataset.

## Citation and license

No associated publication or citation is identified in the repository files. Add the relevant citation if these scripts support a publication or dataset.

The repository does not include a `LICENSE` file, so reuse and redistribution terms are unspecified. Add a license that reflects the authors’ intent before inviting reuse.
