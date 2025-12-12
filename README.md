# CS 4775 Final Project – Ancestry-Aware Hidden Markov Models

## Project Overview

This project evaluates how local ancestry segments influence the probability of carrying disease-associated genetic variants. We implement a 26-state Hidden Markov Model (HMM) for local ancestry inference on chromosome 22 using 1000 Genomes Project data, then integrate GWAS loci (e.g., HBB, TCF7L2, APOB, LDLR, PCSK9, COMT, MYH9) to compute:

> P(risk allele | ancestry state)

We also benchmark our local ancestry results against global ancestry estimates from ADMIXTURE (K = 26).

## Repository Structure

- `data/raw/` – raw 1000 Genomes and GWAS inputs
- `data/processed/` – filtered VCFs, allele frequency tables, etc.
- `src/` – preprocessing, HMM implementation, risk analysis, plotting
- `results/` – figures and tables for the final report
- `notebooks/` – exploratory analysis (optional)
- `requirements.txt` – Python dependencies

## Environment Setup

```bash
conda create -n cs4775-hmm python=3.11 -y
conda activate cs4775-hmm
pip install -r requirements.txt
