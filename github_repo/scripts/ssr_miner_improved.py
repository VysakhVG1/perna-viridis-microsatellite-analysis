#!/usr/bin/env python3
import sys
from collections import OrderedDict

if len(sys.argv) != 3:
    print("Usage: python3 ssr_miner_improved.py <input.fa> <output.tsv>")
    sys.exit(1)

fasta_file = sys.argv[1]
output_file = sys.argv[2]

# Minimum repeat thresholds
min_repeats = {
    1: 10,
    2: 6,
    3: 5,
    4: 5,
    5: 5,
    6: 5
}

def read_fasta(path):
    seqs = OrderedDict()
    name = None
    seq = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(seq).upper()
                name = line[1:].split()[0]
                seq = []
            else:
                seq.append(line)
        if name is not None:
            seqs[name] = "".join(seq).upper()
    return seqs

def find_raw_ssrs(seqid, seq):
    n = len(seq)
    results = []

    for k in range(1, 7):
        min_r = min_repeats[k]
        i = 0
        while i <= n - k * min_r:
            motif = seq[i:i+k]

            if len(motif) < k or any(base not in "ACGT" for base in motif):
                i += 1
                continue

            rep = 1
            j = i + k
            while j + k <= n and seq[j:j+k] == motif:
                rep += 1
                j += k

            if rep >= min_r:
                start = i + 1
                end = j
                tract_len = j - i
                results.append({
                    "seqid": seqid,
                    "start": start,
                    "end": end,
                    "motif_len": k,
                    "motif": motif,
                    "repeats": rep,
                    "tract_len": tract_len
                })
                i += 1
            else:
                i += 1

    return results

def resolve_overlaps(ssrs):
    if not ssrs:
        return []

    ssrs = sorted(
        ssrs,
        key=lambda x: (x["start"], x["end"], -x["tract_len"], -x["motif_len"], -x["repeats"])
    )

    selected = []

    for ssr in ssrs:
        overlap_idx = None
        for idx, kept in enumerate(selected):
            if not (ssr["end"] < kept["start"] or ssr["start"] > kept["end"]):
                overlap_idx = idx
                break

        if overlap_idx is None:
            selected.append(ssr)
        else:
            kept = selected[overlap_idx]
            candidate_key = (ssr["tract_len"], ssr["motif_len"], ssr["repeats"])
            kept_key = (kept["tract_len"], kept["motif_len"], kept["repeats"])
            if candidate_key > kept_key:
                selected[overlap_idx] = ssr

    return sorted(selected, key=lambda x: (x["seqid"], x["start"], x["end"]))

seqs = read_fasta(fasta_file)

with open(output_file, "w") as out:
    out.write("seqid\tstart\tend\tmotif_len\tmotif\trepeats\ttract_len\n")
    for sid, seq in seqs.items():
        raw_ssrs = find_raw_ssrs(sid, seq)
        final_ssrs = resolve_overlaps(raw_ssrs)
        for row in final_ssrs:
            out.write(
                f"{row['seqid']}\t{row['start']}\t{row['end']}\t"
                f"{row['motif_len']}\t{row['motif']}\t{row['repeats']}\t{row['tract_len']}\n"
            )
