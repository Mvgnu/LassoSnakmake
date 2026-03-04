import json
import sys
from pathlib import Path

from workflow.contracts.json_contracts import validate_holdout_summary

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


def compare_holdout_summaries(summary_paths: list[Path], out_json: Path) -> None:
    payloads: list[dict[str, object]] = []
    for path in sorted(summary_paths, key=lambda item: str(item)):
        summary = json.loads(path.read_text(encoding="utf-8"))
        validate_holdout_summary(summary)
        payloads.append(summary)

    methods = sorted(payloads, key=lambda item: str(item["method"]))
    best_method = None
    if methods:
        best = sorted(
            methods,
            key=lambda item: (
                -float(item["ranking_topk"]["top1"]),
                -float(item["ranking_topk"]["top5"]),
                str(item["method"]),
            ),
        )[0]
        best_method = str(best["method"])

    compare = {
        "methods": methods,
        "best_method_by_top1": best_method,
        "method_count": int(len(methods)),
    }
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(compare, indent=2, sort_keys=True), encoding="utf-8")


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")
    summary_paths = [Path(path) for path in snakemake.input.summaries]
    compare_holdout_summaries(
        summary_paths=summary_paths, out_json=Path(snakemake.output.compare_json)
    )
