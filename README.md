# Amplicon Metagenomics Pipeline (Nanopore + Kraken2)

This repository contains a workflow for amplicon metagenomics analysis using Oxford Nanopore sequencing data. The pipeline includes read preprocessing, adapter trimming, quality and length filtering, taxonomic classification using Kraken2, abundance estimation with Bracken, and optional genome assembly.

The workflow is designed for execution in a Unix/Linux environment or HPC system with module and conda environments.

---
## Table of Contents

1. [Overview](#overview)  
2. [Requirements](#requirements)  
3. [Input Data](#input-data)  
4. [Workflow Summary](#workflow-summary)  
5. [Pipeline Steps](#pipeline-steps)  
   - [5.1 Decompress FASTQ Files](#51-decompress-fastq-files)  
   - [5.2 Merge FASTQ Files per Barcode](#52-merge-fastq-files-per-barcode)  
   - [5.3 Quality Control (FastQC)](#53-quality-control-fastqc)  
   - [5.4 Adapter Trimming (Porechop)](#54-adapter-trimming-porechop)  
   - [5.5 Custom Quality and Length Filtering](#55-custom-quality-and-length-filtering)  
   - [5.6 Taxonomic Classification (Kraken2)](#56-taxonomic-classification-kraken2)  
   - [5.7 Abundance Estimation (Bracken)](#57-abundance-estimation-bracken)  
   - [5.8 Optional Genome Assembly (Flye)](#58-optional-genome-assembly-flye)  
6. [Outputs](#outputs)  
7. [Notes](#notes)  
8. [Acknowledgements](#acknowledgements)

---

## 1. Overview

Amplicon metagenomics targets specific marker genes to identify organisms in environmental samples. Common markers include:

* 16S rRNA for bacteria
* 18S rRNA for eukaryotes
* ITS for fungi

This pipeline processes Nanopore sequencing reads and assigns taxonomy using Kraken2 with reference databases such as SILVA (16S) or UNITE (ITS).

---

## 2. Requirements

Tools used in this pipeline:

* FastQC
* Porechop
* Kraken2
* Bracken
* Python (BioPython, pandas, matplotlib, numpy)
* Flye (optional assembly)
* BUSCO (assembly assessment)

Most tools are installed via Conda environments.

---

## 3. Input Data

Input data consists of Nanopore FASTQ files organized in barcode directories:

```text
barcode01/
barcode03/
barcode48/
barcode50/
```

Each directory contains multiple FASTQ files that must be merged per barcode.

---

## 4. Workflow Summary

The pipeline consists of the following major steps:

1. Decompress FASTQ files
2. Merge FASTQ files per barcode
3. Perform quality control
4. Remove adapters using Porechop
5. Filter reads based on length and quality
6. Assign taxonomy using Kraken2
7. Normalize abundances using Bracken
8. Optional genome assembly and binning

---

## 5. Pipeline Steps

### 5.1 Decompress FASTQ Files

Unzip all compressed FASTQ files recursively:

```bash
find . -name '*.fastq.gz' -exec gunzip {} +
```

---

### 5.2 Merge FASTQ Files per Barcode

Merge all FASTQ files within each barcode directory into a single file:

```bash
cat barcode01/*fastq > barcode01_merged.fastq
cat barcode03/*fastq > barcode03_merged.fastq
cat barcode48/*fastq > barcode48_merged.fastq
cat barcode50/*fastq > barcode50_merged.fastq
```

Loop version:

```bash
for i in 01 03 48 50; do cat barcode${i}/*fastq > barcode${i}_merged.fastq; done
```

---

### 5.3 Quality Control (FastQC)

Run FastQC on the merged FASTQ files:

```bash
module load gcc/14.2.0 fastqc/0.12.1
fastqc *
```

This step evaluates sequencing quality, read length distribution, and potential adapter contamination.

---

### 5.4 Adapter Trimming (Porechop)

Porechop removes Oxford Nanopore adapters and splits chimeric reads.

Create and activate a conda environment and install Porechop:

```bash
module load gcc/14.2.0 miniconda3/24.7.1
source $CONDA_PROFILE/conda.sh

conda create --name <your_environment>
conda activate <your_environment>
conda install -c bioconda porechop
```

Run Porechop:

```bash
for i in 01 03 48 50; do porechop -i barcode${i}_merged.fastq --discard_middle -o barcode${i}_merged_porechop.fastq --threads 4; done
```

Run FastQC again after trimming:

```bash
module load gcc/14.2.0 fastqc/0.12.1
fastqc *
```

---

### 5.5 Custom Quality and Length Filtering

Reads are filtered based on length and average quality score using a Python script.

Filtering thresholds (example for 16S):

* Minimum length: 1300 bp
* Maximum length: 1600 bp
* Minimum average Q score: 15

Run filtering script and generate filtered FASTQ files.

Count sequences per barcode:

```bash
for i in 01 03 48 50; do echo "Barcode${i}: $(($(cat ./EYDAP/barcode${i}_merged_porechop_filtered_q15.fastq | wc -l) / 4)) sequences"; done
```

---

### 5.6 Taxonomic Classification (Kraken2)

Install Kraken2 and Bracken:

```bash
conda install bioconda::kraken2
conda install bioconda::bracken
```

Run Kraken2 for 16S data using the SILVA database:

```bash
for i in 48 50; do kraken2 --db ./7_kraken2/SILVA_db_138.2 --use-names --confidence 0.1 --report barcode${i}_Kraken2_report.tabular --output barcode${i}_Kraken2_classification.tabular ./6_custom_filtering/barcode${i}_merged_porechop_filtered.fastq; done
```

Run Kraken2 for ITS data using the UNITE database:

```bash
for i in 01 03; do kraken2 --db ./7_kraken2/ITS_DB_UNITE_KRAKEN2_WORKING --use-names --confidence 0.1 --report barcode${i}_Kraken2_report.tabular --output barcode${i}_Kraken2_classification.tabular ./6_custom_filtering/barcode${i}_merged_porechop_filtered.fastq; done
```

---

### 5.7 Abundance Estimation (Bracken)

Bracken refines abundance estimates from Kraken2 results.

```bash
for i in 48 50; do bracken -d 7_kraken2/SILVA_db_138.2 -i ./8_bracken/barcode${i}_Kraken2_report.tabular -o 8_bracken/barcode${i}_Kraken2_report.bracken -r 1400 -l G -t 0; done
```

Taxonomic levels:

* P = Phylum
* C = Class
* O = Order
* F = Family
* G = Genus

---

### 5.8 Optional Genome Assembly (Flye)

Install Flye:

```bash
mamba create -n assembly -c bioconda -c conda-forge flye
mamba activate assembly
```

Run assembly for Nanopore reads:

```bash
flye \
    --nano-raw reads.fastq.gz \
    --out-dir assembly_output \
    --threads 4 \
    --genome-size 5m
```

Metagenomic assembly mode:

```bash
flye --nano-hq data/Zymo_HMW_20.fastq.gz --out-dir meta --threads 8 --meta
```

---

## 6. Outputs

The pipeline produces:

* Filtered FASTQ files
* Kraken2 classification reports
* Bracken abundance tables
* Taxonomic abundance summaries
* Optional genome assemblies

---

## 7. Notes

* Filtering thresholds depend on the amplicon type (16S, ITS, 18S).
* Kraken2 confidence threshold can be adjusted.
* Bracken must be run separately for each taxonomic level.
* Assembly is optional and used for genome reconstruction.

---

## 8. Acknowledgements

This pipeline was developed based on course material from the Metagenomics module of the MSc Applied Bioinformatics program (AUTH/IHU) by Prof. Spyridon Papakostas & Dr. Themis Parisis
