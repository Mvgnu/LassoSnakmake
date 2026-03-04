from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from workflow.scripts.genomes.ingest_genomes import merge_ingest_parts


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")

    merge_ingest_parts(
        part_contigs_fna=[Path(path) for path in snakemake.input.part_contigs_fna],
        part_contigs_tsv=[Path(path) for path in snakemake.input.part_contigs_tsv],
        part_cds_tsv=[Path(path) for path in snakemake.input.part_cds_tsv],
        part_status_json=[Path(path) for path in snakemake.input.part_status_json],
        out_contigs_fna=Path(snakemake.output.contigs_fna),
        out_contigs_tsv=Path(snakemake.output.contigs_tsv),
        out_cds_tsv=Path(snakemake.output.cds_tsv),
        out_status_tsv=Path(snakemake.output.ingest_status_tsv),
    )
