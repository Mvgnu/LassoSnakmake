
import hashlib
from pathlib import Path
import sys

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from workflow.contracts.tsv import validate_contigs_tsv


def _sha256(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def ingest_genomes(gbk_paths: list[Path], contigs_fna: Path, contigs_tsv: Path) -> None:
    rows: list[dict[str, object]] = []
    fasta_records: list[SeqRecord] = []

    for gbk_path in sorted(gbk_paths):
        genome_id = gbk_path.stem
        for idx, record in enumerate(SeqIO.parse(str(gbk_path), "genbank"), start=1):
            contig_local = str(record.id or record.name or f"contig_{idx:04d}")
            contig_id = f"{genome_id}::{contig_local}"
            seq = str(record.seq).upper()
            if not seq:
                continue
            fasta_records.append(
                SeqRecord(
                    Seq(seq),
                    id=contig_id,
                    description=f"genome_id={genome_id}|contig_len_nt={len(seq)}",
                )
            )
            rows.append(
                {
                    "genome_id": genome_id,
                    "contig_id": contig_id,
                    "contig_len_nt": len(seq),
                    "source_path": str(gbk_path),
                    "contig_sha256": _sha256(seq),
                }
            )

    rows.sort(key=lambda row: str(row["contig_id"]))
    fasta_records.sort(key=lambda record: record.id)

    if rows:
        df = pd.DataFrame(rows)
    else:
        df = pd.DataFrame(
            columns=[
                "genome_id",
                "contig_id",
                "contig_len_nt",
                "source_path",
                "contig_sha256",
            ]
        )
    if not df.empty:
        validate_contigs_tsv(df)

    contigs_fna.parent.mkdir(parents=True, exist_ok=True)
    contigs_tsv.parent.mkdir(parents=True, exist_ok=True)

    with contigs_fna.open("w", encoding="utf-8") as handle:
        SeqIO.write(fasta_records, handle, "fasta")

    df.to_csv(contigs_tsv, sep="\t", index=False)


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")

    gbks = [Path(path) for path in snakemake.input.gbks]
    ingest_genomes(gbks, Path(snakemake.output.contigs_fna), Path(snakemake.output.contigs_tsv))
