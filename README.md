# Bacterial Isolate Genomics: Species ID, AMR Profiling & Outbreak Phylogenomics

*Clinical microbiology WGS workflow for bacterial isolates: species identification (`Kraken2` + `Bracken`), assembly and QC (`Shovill`, `QUAST`, `CheckM2`), MLST, AMR/virulence/plasmid profiling (`AMRFinderPlus`, `Kleborate`, `MOB-suite`) and recombination-aware outbreak SNP trees (`Snippy`, `Gubbins`, `IQ-TREE`, `snp-dists`).*

---

## Overview

Public health and hospital labs sequence bacterial isolates to answer three questions: *what is it?*, *what is it resistant to?* and *are these cases linked?* This repository builds a lockfile-reproducible **Snakemake + Pixi** workflow that runs on a laptop, with *Klebsiella pneumoniae* as the focus organism:

1. **Read QC:** `fastp` (adapter/quality trimming, read stats).
2. **Species ID & Contamination:** `Kraken2` + `Bracken` abundance; flag mixed or mislabeled isolates.
3. **Assembly & QC:** `Shovill` (SPAdes) → `QUAST` (N50, contigs, length) → `CheckM2` (completeness/contamination).
4. **Typing:** `mlst` (PubMLST schemes); `Kleborate` for *K. pneumoniae* species complex (ST, K/O loci, virulence score, resistance score).
5. **AMR & Plasmids:** `AMRFinderPlus` (genes + point mutations, `--organism`); `MOB-suite` plasmid reconstruction, replicon and mobility typing.
6. **Outbreak Phylogenomics:** `Snippy` → `snippy-core` alignment → `Gubbins` recombination masking → `IQ-TREE` ML tree → `snp-dists` pairwise SNP matrix with transmission thresholds.
7. **Validation:** species/ST/AMR genotype vs. reference metadata, AMR genotype vs. AST phenotype, and tree topology vs. benchmark outbreak trees.

---

## Pipeline Architecture

```text
Paired-end FASTQ (isolates)
  │
  ▼
[fastp] ──► [Kraken2 + Bracken] ──► species / contamination check
  │
  ▼
[Shovill] ──► [QUAST + CheckM2] ──► assembly QC gate
  │
  ├──► [mlst] + [Kleborate] ──► ST, K/O loci, virulence
  ├──► [AMRFinderPlus] ──► AMR genes + point mutations ──► genotype vs AST phenotype
  └──► [MOB-suite] ──► plasmids / replicons (which AMR genes are plasmid-borne)
  │
  ▼  (reads, per outbreak set)
[Snippy ─► snippy-core] ──► [Gubbins] ──► [IQ-TREE] ──► [snp-dists + ggtree]
                                   │
                                   ▼
               [Quarto Microbiology & Outbreak Report]
```

---

## Analytical Validation

*Metrics will be populated upon completion of Phase 3 validation.*

| Component | Truth / Reference | Isolates | Metric | Result |
| :--- | :--- | :---: | :--- | :---: |
| **Species ID** | FDA-ARGOS reference-grade genomes | *TBD* | Correct species % | *TBD* |
| **MLST / Kleborate ST** | FDA-ARGOS / PubMLST metadata | *TBD* | Concordance % | *TBD* |
| **AMR genotype → phenotype** | CDC & FDA AR Isolate Bank AST (MICs) | *TBD* | Categorical agreement, VME / ME rates | *TBD* |
| **Outbreak tree** | GenomeTrakr phylogenomic benchmark datasets (Timme et al. 2017) | *TBD* | Topology agreement (RF distance), SNP distances | *TBD* |

---

## Project Roadmap & TODOs

### Phase 0: Pixi Environment & Task Setup
- [x] `pixi.toml` + `pixi.lock` with `default` (Snakemake, fastp, mlst, snp-dists, IQ-TREE), `taxonomy` (Kraken2/Bracken), `assembly` (Shovill/QUAST), `checkm2`, `amrfinder`, `kleborate`, `mobsuite`, `snippy`, `gubbins` and `report` (Quarto, R, `ggtree`) environments. Check `pixi.toml` for linux-64-only environments.
- [ ] Download databases (not committed): Kraken2 standard-8GB index, CheckM2 DIAMOND DB, `amrfinder -u`, MOB-suite DB (`mob_init`).

### Phase 1: Dataset & Reference Setup
- [ ] Choose 20–40 *K. pneumoniae* isolates with reads on SRA and AST phenotypes: CDC & FDA AR Isolate Bank entries and FDA-ARGOS genomes.
- [ ] Download one GenomeTrakr benchmark outbreak dataset (reads + reference tree).
- [ ] Pick an outbreak reference genome (closed assembly of the dominant ST) for Snippy.
- [ ] *Test profile:* 4–6 isolates subsampled to ~30x for a fast run.

### Phase 2: Core Snakemake Pipeline
- [ ] **`qc.smk`:** fastp → Kraken2/Bracken; fail an isolate if the top species is < 90% of reads.
- [ ] **`assembly.smk`:** Shovill → QUAST + CheckM2; QC gate (contigs, N50, completeness ≥ 95%, contamination ≤ 5%).
- [ ] **`typing.smk`:** mlst; Kleborate (`-p kpsc` preset) for *Klebsiella*.
- [ ] **`amr.smk`:** `amrfinder -n contigs.fa --organism Klebsiella_pneumoniae --plus`; MOB-suite `mob_recon`; link AMR genes to plasmids.
- [ ] **`phylo.smk`:** snippy per isolate → snippy-core → `run_gubbins.py` → IQ-TREE (`-m GTR+G -B 1000`) → snp-dists.

### Phase 3: Validation & Reporting
- [ ] **`workflow/scripts/geno_pheno.py`:** predicted resistance per drug class vs. AST category; categorical agreement, very major / major errors.
- [ ] Compare the outbreak tree to the GenomeTrakr benchmark tree (Robinson–Foulds distance) and SNP distances.
- [ ] **Quarto report:** QC table, species/ST/K-O, AMR heatmap (gene × isolate), plasmid map, annotated `ggtree` with SNP-distance clusters.

---

## Repository Structure

```text
amr-genomics-smk/
├── pixi.toml / pixi.lock
├── config/      (config.yaml, config_test.yaml, samples.tsv, outbreak_sets.tsv)
├── workflow/
│   ├── Snakefile
│   ├── rules/   (qc, assembly, typing, amr, phylo, benchmark, report)
│   └── scripts/ (geno_pheno.py, report.qmd)
├── resources/   (databases, reference genome; not committed)
└── README.md
```

---

## Quick Start (Target Interface)

```bash
git clone https://github.com/nesirli/amr-genomics-smk.git
cd amr-genomics-smk
pixi install --all
pixi run dry-run
pixi run test
```

---

## Disclaimer
Built for bioinformatics learning, portfolio demonstration and research benchmarking with public isolate data. Not validated for clinical AST reporting or infection-control decisions.
