"""Build a dataset and run the documented class/split QC commands.

Run with: uv run python -m explorations.eternabench_riboswitch.run_qc DATASET
Use planted_gc first to check the tools, then eternabench_riboswitch.
"""
import argparse
from datetime import datetime, UTC
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

from shared.data import ROOT, data_root


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset", choices=["planted_gc", "eternabench_riboswitch"])
    parser.add_argument("--skip-classes", action="store_true", help="Reuse an existing class report after a split-search retry")
    args = parser.parse_args()
    name = args.dataset
    env = {**os.environ, "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
           "MKL_NUM_THREADS": "1", "MPLBACKEND": "Agg"}
    local_mmseqs = ROOT / "data/tools/mmseqs/bin"
    if (local_mmseqs / "mmseqs").is_file():
        env["PATH"] = str(local_mmseqs) + os.pathsep + env["PATH"]
    qc = shutil.which("gb-qc", path=env["PATH"])
    mmseqs = shutil.which("mmseqs", path=env["PATH"])
    if not qc or not mmseqs:
        raise SystemExit("Install gb-qc and MMseqs2 as CONTRIBUTING.md describes")
    out = data_root() / "qc" / name
    out.mkdir(parents=True, exist_ok=True)
    if args.skip_classes and not list((out / "class").rglob("gb-qc-report.html")):
        raise SystemExit("--skip-classes requires an existing class report")
    entry = json.loads((ROOT / "datasets" / name / "dataset.json").read_text())
    collection = json.loads((ROOT / "datasets/collection.json").read_text())["collection"]
    subprocess.run([sys.executable, "-m", "shared.build", name], cwd=ROOT, env=env, check=True)
    paths = {split: data_root() / collection / f"{name}_{split}.csv.gz" for split in entry["splits"]}
    commands = {}
    class_command = [qc, "evaluate-classes"]
    for path in paths.values():
        class_command.extend(["--input", str(path)])
    if entry["task_type"] == "Regression":
        class_command.append("--regression")
    class_command.extend(["--out-folder", str(out)])
    if not args.skip_classes:
        commands["classes"] = class_command
    comparisons = [("train", "test")] if name == "planted_gc" else [("train", "test"), ("train", "val"), ("val", "test")]
    for first, second in comparisons:
        if first in paths and second in paths:
            commands[f"{first}_vs_{second}"] = [
                qc, "evaluate-splits", "--train-input", str(paths[first]),
                "--test-input", str(paths[second]), "--out-folder", str(out),
                "--threads", "2", "--split-memory-limit", "12G",
            ]
    manifest = {"dataset": name, "started_utc": datetime.now(UTC).isoformat(),
                "mmseqs_version": subprocess.run([mmseqs, "version"], capture_output=True,
                                                 text=True, check=True).stdout.strip(),
                "commands": commands, "reused_existing_class_report": args.skip_classes, "completed": []}
    manifest_path = out / "commands.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
    for step, command in commands.items():
        log = out / f"{step}.log"
        print(f"Running {name}: {step}; log: {log}", flush=True)
        with log.open("w") as handle:
            result = subprocess.run(command, cwd=ROOT, env=env, stdout=handle,
                                    stderr=subprocess.STDOUT, check=False)
        if result.returncode:
            raise SystemExit(f"QC failed at {step}; see {log}")
        manifest["completed"].append(step)
        manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
    manifest["ended_utc"] = datetime.now(UTC).isoformat()
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"QC completed: {out}", flush=True)


if __name__ == "__main__":
    main()
