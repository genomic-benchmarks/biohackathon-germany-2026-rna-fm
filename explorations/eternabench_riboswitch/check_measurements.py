"""Check published target definitions without changing source measurements.

Run from the repository root:
    uv run python explorations/eternabench_riboswitch/check_measurements.py
"""
from collections import defaultdict
import json
import math
from pathlib import Path
import zipfile

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data/raw/eternabench_riboswitch/EternaBench_Riboswitch_Filtered_23May2022.json.zip"
OUT = ROOT / "data/inspection/eternabench_riboswitch/measurement_checks.json"
TOLERANCE = 1e-7


def main():
    with zipfile.ZipFile(RAW) as archive:
        members = [name for name in archive.namelist() if not name.endswith("/")]
        if len(members) != 1:
            raise ValueError("Expected a single source table")
        columns = json.loads(archive.read(members[0]))
    groups = defaultdict(list)
    log_ar_checks, log_kd_checks = [], []
    examples = {}
    for key in columns["sequence"]:
        row = {name: values[key] for name, values in columns.items()}
        ratio = row["KDOFF"] / row["KDON"]
        error = abs(math.log(row["Activation Ratio"]) - math.log(ratio))
        groups[row["Dataset"]].append(error)
        log_ar_checks.append(abs(row["log_AR"] - math.log(row["Activation Ratio"])) < TOLERANCE)
        nolig, lig = ((row["KDON"], row["KDOFF"]) if row["switch"] == "OFF"
                      else (row["KDOFF"], row["KDON"]))
        log_kd_checks.append(
            abs(row["logkd_nolig"] - math.log(nolig)) < TOLERANCE
            and abs(row["logkd_lig"] - math.log(lig)) < TOLERANCE
        )
        if row["Dataset"] not in examples:
            examples[row["Dataset"]] = {
                "upstream_row_key": key,
                **{name: row[name] for name in ("switch", "KDON", "KDOFF", "Activation Ratio", "log_AR")},
                "recomputed_kd_ratio": ratio,
            }
    report = {
        "rows": len(log_ar_checks),
        "absolute_tolerance_in_natural_log_units": TOLERANCE,
        "log_AR_matches_ln_stored_Activation_Ratio": sum(log_ar_checks),
        "logkd_columns_match_switch_dependent_mapping": sum(log_kd_checks),
        "stored_AR_vs_KDOFF_divided_by_KDON": {
            library: {"rows": len(errors),
                      "matching_rows": sum(error < TOLERANCE for error in errors),
                      "max_absolute_log_difference": max(errors),
                      "example": examples[library]}
            for library, errors in groups.items()
        },
        "interpretation": "Preserve the published log_AR. Rounded source measurements are a plausible explanation for small ratio differences; their exact history has not been established.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"Rows checked: {report['rows']}")
    print(f"log_AR agrees with ln(stored Activation Ratio): {sum(log_ar_checks)}")
    print(f"Binding-constant mapping agrees with upstream code: {sum(log_kd_checks)}")
    for library, errors in groups.items():
        print(f"{library}: {sum(error < TOLERANCE for error in errors)}/{len(errors)} ratios match within tolerance")
    print(f"Report: {OUT}")


if __name__ == "__main__":
    main()
