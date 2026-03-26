# Genome-wide Microsatellite Identification in Perna viridis

This repository contains a custom Python pipeline for the identification of microsatellites (simple sequence repeats, SSRs) from genome assemblies.

## Script
scripts/ssr_miner_improved.py

## Usage
python3 ssr_miner_improved.py <input_fasta> <output_tsv>

## Input
- Genome assembly in FASTA format

## Output
Tab-separated file with:
- seqid
- start
- end
- motif_len
- motif
- repeats
- tract_len

## Detection Criteria
- Motif sizes: 1–6 bp
- Minimum repeats:
  - Mono: ≥10
  - Di: ≥6
  - Tri–Hexa: ≥5

## Features
- Detects perfect uninterrupted tandem repeats
- Resolves overlapping SSRs by:
  - longest tract length
  - longer motif length
  - higher repeat count

## Notes
- Only canonical bases (A, C, G, T) are considered
- Motifs are reported in genomic orientation (no collapsing of reverse complements)
