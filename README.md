# TRACE-AD local ancestry pipeline

Estimates the **global ancestry** of a cohort's participants and their **local ancestry
at a protein's risk variants** (APOE, TREM2), with FLARE and the gnomAD HGDP + 1000 Genomes
reference panel, and reports them as cohort-level tables and figures.

All parameters, cluster settings, adding a protein, GRCh37 input: **[the wiki](https://github.com/KahinaBch/TRACE-AD_pipeline/wiki)**. Options: `--help`.

## 1. Install (once)

You need Java 17+ and a container engine (Apptainer/Singularity or Docker; most
HPCs have Apptainer). Then:

```
curl -s https://get.nextflow.io | bash
```

## 2. Test that it works (no data needed)

```
./nextflow run KahinaBch/TRACE-AD_pipeline -r main -profile test,apptainer
```

Use `test,singularity` or `test,docker` depending on your container engine, or
`test,snellius` on SURF Snellius. It takes a few minutes on built-in synthetic data.
**It works if** it finishes without error and `pipeline_test/results_TEST_APOE/` contains
4 files, a `tables/` folder with 9 tables and a `figures/` folder with 14 figures (see section 5).

To find your container engine, check which of these commands works on the machine where
you run the pipeline, and use the first one that does:

| Command | Profile |
|---|---|
| `apptainer --version` | `apptainer` |
| `singularity --version` | `singularity` |
| `docker --version` | `docker` (laptops and servers; HPCs rarely allow it) |

None works? Ask your HPC support to make Apptainer available (often `module load apptainer`).

## 3. Check your input file

Your cohort must be **one VCF file** that is:

- [x] compressed with `bgzip` (ends in `.vcf.gz`)
- [x] on genome build **GRCh38** (hg38)
- [x] with genotypes (a `GT` field), one column per participant
- [x] containing the protein's chromosome: **chr19 for APOE, chr6 for TREM2**

Phased or not, imputed or not, one chromosome or the whole genome: all fine.
The pipeline checks all of this before starting and tells you what to fix.

## 4. Run

```
./nextflow run KahinaBch/TRACE-AD_pipeline -r main -profile slurm,apptainer \
    --vcf cohort.vcf.gz --cohort ADNI --protein TREM2
```

Replace the values after:
- `--vcf`: the path to your VCF file
- `--cohort`: a short name for your cohort, e.g. `ADNI` (your choice; it is only used to name the results)
- `--protein`: one of

  | `--protein` | Chromosome | Target variants |
  |---|---|---|
  | `APOE` | chr19 | rs429358, rs7412 |
  | `TREM2` | chr6 | R47H (rs75932628), R62H (rs143332484) |

  To add a protein, see the [wiki](https://github.com/KahinaBch/TRACE-AD_pipeline/wiki/Adding-a-protein).

`-profile` takes two names: **your cluster's scheduler**, then **your container engine**
(`apptainer`, `singularity` or `docker`). To find your scheduler, check which of these
commands exists on your cluster (e.g. `which sbatch`):

| Command available | Scheduler | Profile |
|---|---|---|
| `sbatch` | SLURM | `slurm` |
| `qsub` | PBS Pro, PBS/Torque or Grid Engine | `pbspro`, `pbs` or `sge` (ask your HPC support which one) |
| `bsub` | LSF | `lsf` |
| `condor_submit` | HTCondor | `condor` |
| none (laptop, single server) | | `local` |

**On SURF Snellius**, `-profile snellius` sets both. If Apptainer cannot start containers
there ("Failed to create user namespace"), use `-profile snellius_modules` instead: the same
steps, run with Snellius's own software modules.

Queue names, accounts and other cluster-specific settings: see the
[wiki](https://github.com/KahinaBch/TRACE-AD_pipeline/wiki/Running-the-pipeline).

## 5. Results

`results_ADNI_TREM2/` holds **counts, percentages and figures only**: no file has one row
per participant.

```
results_ADNI_TREM2/
├── tables/              the tables below (.tsv)
├── figures/             the figures below (.png and .pdf)
├── ADNI_6_flare.model   FLARE model parameters
├── ADNI_6_pca.eigenval  eigenvalues of the cohort's PCA on chr6 (10 PCs)
├── sanity_report.txt    what was checked in your input file
└── run_report.txt       tool versions, how each variant was resolved, PCA and agreement summary
```

**Tables**, in `tables/`. There is one set per target variant, so `<variant>` is `R47H` and
`R62H` for TREM2, `rs429358` and `rs7412` for APOE:

| Table | Content |
|---|---|
| `ADNI_6.global_ancestry.tsv` | one row per ancestry: participants whose dominant global ancestry it is (n, %), and its share of everyone's global ancestry (mean, SD, median, min, max %, person-equivalents adding up to N) |
| `ADNI_TREM2.local_pairs_<variant>.tsv` | every possible pair of haplotype ancestries at the variant (EUR/EUR, EUR/MENA, AFR/AMR…), zeros included: n and % of participants |
| `ADNI_TREM2.agreement_<variant>.tsv` | local vs global ancestry: both haplotypes agree, one differs, both differ, at least one differs (n, %); for all participants, then by dominant global ancestry |
| `ADNI_TREM2.confusion_<variant>.tsv` | haplotype counts: local ancestry against the global ancestry of the participant carrying it |
| `ADNI_TREM2.allele_by_local_ancestry_<variant>.tsv` | haplotypes carrying each allele of the variant, by local ancestry, and the allele frequency per ancestry |

**Figures**, in `figures/`, each as `.png` and `.pdf`: the PCA coloured by global ancestry,
and per variant the PCA coloured by local ancestry, the PCA coloured by the pair of
haplotype ancestries, and the local vs global confusion matrix.

Global ancestry is averaged over chr6 only (the protein's chromosome). MID (the reference
panel's Middle East and North Africa group) is written **MENA**. Counts are exact, small ones
included: check your data-access rules before sharing them.

**Files with one row per participant** (global and local ancestry, PCA coordinates) are
written only if you add `--individual_files`, in `individual_level/`. Participants are then
numbered 1 to N in the order of your input VCF: participant 5 is the 5th line of
`bcftools query -l cohort.vcf.gz`. No original ID is in any file, and no key file is written.

**The work folder is deleted** when the run succeeds: it holds the intermediate files
with participant-level data.

How the PCA and each figure are made: see the [wiki](https://github.com/KahinaBch/TRACE-AD_pipeline/wiki/Results-and-figures).

## If the pipeline stops

It prints the reason and what to do. The three common cases:

- **Wrong input format**: the file is not a bgzipped VCF, has no genotypes (`GT`), or lacks
  the protein's chromosome.
  - VCF compressed with plain `gzip`, or not compressed: recompress it with `bgzip`:
    ```
    gunzip -c cohort.vcf.gz | bgzip -c > cohort.bgz.vcf.gz     # was gzip-compressed
    bgzip -c cohort.vcf > cohort.vcf.gz                         # was not compressed
    ```
  - Plink files (`.bed/.bim/.fam`): convert them first (same `-profile` as in step 4);
    this writes `cohort.vcf.gz` in the current folder:
    ```
    ./nextflow run KahinaBch/TRACE-AD_pipeline -r main -profile slurm,apptainer \
        --mode plink_to_vcf --bfile path/to/cohort
    ```
- **Strand flips found**: run the fix command it prints (`--mode fix_strands ...`), then
  re-run step 4 with the fixed file it creates.
- **Input is GRCh37**: convert it to GRCh38 first ([wiki: Input on GRCh37](https://github.com/KahinaBch/TRACE-AD_pipeline/wiki/Input-on-GRCh37)).

An interrupted or failed run keeps its work folder and continues where it stopped if you add
`-resume` to the same command (a run that succeeded has deleted it, and starts again from the beginning).
Example:
```
./nextflow run KahinaBch/TRACE-AD_pipeline -r main -profile slurm,apptainer \
    --vcf cohort.vcf.gz --cohort ADNI --protein TREM2 -resume
```
