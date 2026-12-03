#!/usr/bin/env python3
"""Run the exclusive e′pπ− channel selection, dilution and asymmetry fit."""

import argparse
import json
import os
from pathlib import Path
import shlex
import subprocess
import sys

HERE = Path(__file__).resolve().parent
STAGES = ("selection", "dilution", "asymmetry")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=("all", *STAGES), default="all")
    parser.add_argument("--input-root", type=Path, help="Directory containing the loose ROOT files")
    parser.add_argument("--output-root", type=Path, required=True, help="Directory for this analysis run")
    parser.add_argument("--datasets", type=Path, default=HERE / "imports/datasets.json")
    parser.add_argument("--run-info", type=Path, default=HERE / "imports/clas12_run_info_ND3_source.csv")
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--dry-run", action="store_true", help="Print the stage commands")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")

    stages = STAGES if args.stage == "all" else (args.stage,)
    if "selection" in stages and args.input_root is None:
        parser.error("--input-root is required for channel selection")

    out = args.output_root.resolve()
    selected = out / "channel_selection/selected_inputs.json"
    dilution = out / "dilution_factor/joint_period_method1.json"
    workers = str(args.workers)
    run_info = args.run_info.resolve()
    shared = ["--selected-inputs", str(selected), "--run-info", str(run_info)]
    commands = {
        "dilution": [
            "dilution_factor/determine_dilution_factor.py", *shared,
            "--output", str(out / "dilution_factor"), "--joint-workers", workers,
        ],
        "asymmetry": [
            "asymmetry_extraction/extract_structure_function_ratios.py", *shared,
            "--dilution", str(dilution), "--output", str(out / "asymmetry_extraction"),
            "--workers", workers,
        ],
    }
    if "selection" in stages:
        input_root = args.input_root.resolve()
        datasets = args.datasets.resolve()
        commands["selection"] = [
            "channel_selection/run_channel_selection.py",
            "--input-root", str(input_root), "--datasets", str(datasets),
            "--output", str(out / "channel_selection"), "--workers", workers,
        ]
        if not args.dry_run:
            registry = json.loads(datasets.read_text())
            missing = [input_root / name for name in registry["files"].values()
                       if not (input_root / name).is_file()]
            if missing:
                parser.error("Missing loose ROOT files:\n" + "\n".join(map(str, missing)))

    env = os.environ.copy()
    env["MPLBACKEND"] = "Agg"
    for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        env[name] = "1"

    for stage in stages:
        script, *options = commands[stage]
        command = [sys.executable, str(HERE / script), *options]
        print(shlex.join(command), flush=True)
        if not args.dry_run:
            subprocess.run(command, check=True, env=env)


if __name__ == "__main__":
    main()
