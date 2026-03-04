from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from workflow.scripts.genomes.ingest_genomes import ingest_single_gbk


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")

    ingest_single_gbk(
        gbk_path=Path(snakemake.input.gbk),
        contigs_fna=Path(snakemake.output.contigs_fna),
        contigs_tsv=Path(snakemake.output.contigs_tsv),
        cds_tsv=Path(snakemake.output.cds_tsv),
        status_json=Path(snakemake.output.status_json),
        fail_on_malformed_gbk=bool(snakemake.params.fail_on_malformed_gbk),
    )
