from pathlib import Path
import csv
import statistics
from collections import Counter
from Bio import SeqIO

def summarize_fasta(fasta_path: Path):
    lengths = []
    start_codons = Counter()
    strand_counts = Counter()
    
    for record in SeqIO.parse(str(fasta_path), "fasta"):
        Lengths = len(record.seq)
        lengths.append(Lengths)
        desc_parts = record.description.split()
        for part in desc_parts:
            if part.startswith("start_codon="):
                start_codons[part.split("=", 1)[1]] += 1
        id_parts = record.id.split("|")
        if len(id_parts) >= 2:
            strand_counts[id_parts[1]] += 1
            
    genome_id = fasta_path.stem.replace("orfs_", "")
    total = len(lengths)
    if total == 0:
        return {
            "genome": genome_id, "total_orfs": 0, "mean_aa_len": 0,
            "median_aa_len": 0, "min_aa_len": 0, "max_aa_len": 0,
            "fwd_strand": 0, "rev_strand": 0, "ATG_starts": 0,
            "GTG_starts": 0, "TTG_starts": 0
        }
    return {
        "genome": genome_id,
        "total_orfs": total,
        "mean_aa_len": round(statistics.mean(lengths), 1),
        "median_aa_len": round(statistics.median(lengths), 1),
        "min_aa_len": min(lengths),
        "max_aa_len": max(lengths),
        "fwd_strand": strand_counts.get("+", 0),
        "rev_strand": strand_counts.get("-", 0),
        "ATG_starts": start_codons.get("ATG", 0),
        "GTG_starts": start_codons.get("GTG", 0),
        "TTG_starts": start_codons.get("TTG", 0),
    }

if "snakemake" in globals():
    if snakemake.log:
        import sys
        sys.stderr = sys.stdout = open(snakemake.log[0], "w")

    input_fastas = [Path(p) for p in snakemake.input.fastas]
    output_tsv = Path(snakemake.output.tsv)
        
    fieldnames = [
        "genome", "total_orfs", "mean_aa_len", "median_aa_len",
        "min_aa_len", "max_aa_len", "fwd_strand", "rev_strand",
        "ATG_starts", "GTG_starts", "TTG_starts"
    ]
    rows = []
    for f in sorted(input_fastas):
        print(f"[summarize] Reading {f.name}")
        rows.append(summarize_fasta(f))
        
    output_tsv.parent.mkdir(parents=True, exist_ok=True)
    with output_tsv.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    print(f"[summarize] Wrote {output_tsv}")
