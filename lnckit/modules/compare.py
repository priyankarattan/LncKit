"""Transcript-to-reference comparison stage (gffcompare) + novel extraction."""
from __future__ import annotations
import shutil
from pathlib import Path
from lnckit.core.context import RunContext
from lnckit.wrappers import get_wrapper


def run_compare(ctx: RunContext, merged_gtf):
    ann = ctx.config.get("reference.annotation_gtf")
    # gffcompare output is a pure intermediate (feeds the identify step), so it lives
    # under temporary/ rather than as its own results folder.
    cmp_dir = ctx.tmp / "gffcompare"
    cmp_dir.mkdir(parents=True, exist_ok=True)
    prefix = cmp_dir / "gffcmp"
    get_wrapper("compare", "gffcompare")(threads=ctx.config.threads, log_dir=ctx.logs).run(
        query_gtf=merged_gtf, reference_gtf=ann, out_prefix=prefix)
    # gffcompare writes <prefix>.<query>.tmap/.refmap next to the QUERY file, not next to
    # the prefix; move them beside the prefix, where find_tmap() looks for them.
    for ext in ("tmap", "refmap"):
        src = Path(merged_gtf).parent / f"{prefix.name}.{Path(merged_gtf).name}.{ext}"
        if src.exists():
            shutil.move(str(src), str(cmp_dir / src.name))
    return prefix
