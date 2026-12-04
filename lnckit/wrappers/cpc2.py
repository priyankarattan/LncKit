"""CPC2 wrapper - species-neutral coding-potential classifier."""
from __future__ import annotations
import sys
from pathlib import Path
from typing import List
from lnckit.wrappers.base import BaseWrapper
from lnckit.wrappers.registry import register


@register("coding_potential", "cpc2")
class Cpc2Wrapper(BaseWrapper):
    requires = ("cpc2",)
    tool_name = "cpc2"

    def build_command(self, *, fasta: Path, out_prefix: Path, **_) -> List[str]:
        # Run the VENDORED (Python-3) CPC2.py directly under the interpreter running
        # LncKit (sys.executable = the main lnckit py3 env), bypassing the managed-bin
        # CPC2.py shim. This is deliberate: an older install could leave a shim that runs
        # CPC2.py under the Python-2 env (CNCI/PLEK's env), and since CPC2 is Python 3 now
        # that fails with 'ImportError: No module named six'. Invoking sys.executable makes
        # CPC2 always use the correct Python 3, so that error cannot recur. Falls back to
        # 'CPC2.py' on PATH only if the vendored copy is absent (e.g. a conda cpc2 install).
        vendored = (Path(__file__).resolve().parents[2]
                    / "third_party" / "CPC2_standalone" / "bin" / "CPC2.py")
        if vendored.exists():
            return [sys.executable, str(vendored), "-i", str(fasta), "-o", str(out_prefix)]
        return ["CPC2.py", "-i", str(fasta), "-o", str(out_prefix)]

    def expected_outputs(self, *, out_prefix: Path, **_) -> List[Path]:
        return [Path(f"{out_prefix}.txt")]
