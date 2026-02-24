from pathlib import Path
import csv
import sqlite3

def write_rich_report(db_path: Path, tsv_out: Path, min_genomes: int = 2) -> None:
    print(f"[report_orfs] Querying database for ORFs found in >= {min_genomes} genomes...")
    conn = sqlite3.connect(db_path)
    
    query = f"""
        SELECT 
            p.aa_hash, 
            p.aa_seq, 
            s.aa_len, 
            s.genome_count, 
            s.instance_count,
            (s.genome_count * s.instance_count) AS recurrence_score
        FROM peptide_stats s
        JOIN peptides p ON p.aa_hash = s.aa_hash
        WHERE s.genome_count >= ? AND s.aa_len >= 30
        ORDER BY recurrence_score DESC, s.genome_count DESC, s.instance_count DESC
    """
    
    rows = conn.execute(query, (min_genomes,)).fetchall()
    conn.close()
    
    fieldnames = [
        "aa_hash", "length", "genome_count", "total_instances", 
        "recurrence_score", "peptide_sequence"
    ]
    
    tsv_out.parent.mkdir(parents=True, exist_ok=True)
    with tsv_out.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for r in rows:
            writer.writerow({
                "aa_hash": r[0][:12], # Short hash
                "peptide_sequence": r[1],
                "length": r[2],
                "genome_count": r[3],
                "total_instances": r[4],
                "recurrence_score": r[5]
            })
            
    print(f"[report_orfs] Wrote {len(rows)} interesting ORFs to {tsv_out.name}")

if "snakemake" in globals():
    if snakemake.log:
        import sys
        sys.stderr = sys.stdout = open(snakemake.log[0], "w")

    db_path = Path(snakemake.input.db)
    tsv_out = Path(snakemake.output.tsv)
    min_genomes = snakemake.params.get("min_reporting_genomes", 2)
    
    write_rich_report(db_path, tsv_out, min_genomes)
