"""Source checks and a clean Lean build isolated from the working tree."""

from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory

import pytest


FORMAL = Path(__file__).resolve().parents[1] / "formal"


def test_no_proof_holes_or_axiom_declarations():
    sources = [p for p in FORMAL.rglob("*.lean") if ".lake" not in p.parts]
    assert FORMAL / "GhostOpen.lean" in sources
    imports = (FORMAL / "GhostOpen.lean").read_text(encoding="utf-8").splitlines()
    for module in ("Adaptation", "Sensing", "Phase", "Clocks", "Four", "Five", "Ep",
                   "Emergence"):
        assert FORMAL / "GhostOpen" / f"{module}.lean" in sources
    for module in (FORMAL / "GhostOpen").glob("*.lean"):
        assert f"import GhostOpen.{module.stem}" in imports
    forbidden = re.compile(r"\b(sorry|admit|axioms?|native_decide)\b")
    for path in sources:
        assert not forbidden.search(path.read_text(encoding="utf-8")), path.name


def test_clean_lean_build():
    lake = shutil.which("lake")
    if lake is None:
        pytest.skip("Lake is unavailable")
    with TemporaryDirectory() as tmp:
        project = shutil.copytree(
            FORMAL, Path(tmp) / "formal", ignore=shutil.ignore_patterns(".lake")
        )
        result = subprocess.run(
            [lake, "build"], cwd=project, capture_output=True, text=True, timeout=120
        )
        output = result.stdout + result.stderr
        assert result.returncode == 0, output
        assert "warning:" not in output.lower(), output

        source = (project / "GhostOpen" / "Emergence.lean").read_text(encoding="utf-8")
        names = re.findall(r"^theorem (\w+)", source, flags=re.MULTILINE)
        assert {"interventionGap", "aboveFold", "hopfSigns", "shockVariance",
                "qBinomialRecursion", "uniformEnergyBounds"}.issubset(names)
        queries = ["import GhostOpen.Emergence"]
        queries += [f"#print axioms GhostOpen.Emergence.{name}" for name in names]
        audit = subprocess.run(
            [lake, "env", "lean", "--stdin"], input="\n".join(queries) + "\n",
            cwd=project, capture_output=True, text=True, timeout=60,
        )
        assert audit.returncode == 0, audit.stdout + audit.stderr
        for deps in re.findall(r"depends on axioms: \[([^\]]*)\]", audit.stdout):
            assert set(re.split(r",\s*", deps)) <= {"propext", "Classical.choice", "Quot.sound"}
