#!/usr/bin/env python3
"""Regenerate the six numerical reports from the repository root."""

import json
from pathlib import Path
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path("src")))

from ghost_open import adaptation, clocks, coarse, emergence, ep, reporters


def compact(data):
    """Retain twelve significant figures while keeping small residuals visible."""
    if isinstance(data, dict):
        return {key: compact(value) for key, value in data.items()}
    if isinstance(data, list):
        return [compact(value) for value in data]
    if isinstance(data, float):
        return float(f"{data:.12g}")
    return data


def main():
    output = Path("results")
    output.mkdir(exist_ok=True)
    for index, module in enumerate((adaptation, coarse, reporters, clocks, ep, emergence), 1):
        name = module.__name__.split(".")[-1]
        report = {"classification": "[Numerical / Stochastic Observation]",
                  "checks": compact(module.experiment())}
        payload = json.dumps(report, indent=2, allow_nan=False, sort_keys=True)
        path = output / f"{index:02d}_{name}.json"
        path.write_text(payload + "\n", encoding="utf-8")
        print(path)


if __name__ == "__main__":
    main()
