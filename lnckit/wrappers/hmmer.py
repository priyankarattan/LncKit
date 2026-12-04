"""HMMER wrappers - Pfam-A profile-HMM scan for protein-domain homology.

Why this stage exists
---------------------
A protein-coding transcript's translated ORF tends to carry a recognisable Pfam
domain; a genuine lncRNA does not. Scanning the translated ORFs (getorf) against the
Pfam-A profile HMMs therefore removes transcripts that contain a known protein domain.
It runs as a HARD filter inside the protein-homology stage, exactly like the diamond
protein search: a hit => coding => dropped.

This REPLACES the older "diamond BLASTX vs Pfam-A.fasta" route. A profile-HMM scan is
the canonical way to detect Pfam domains, and Pfam-A.hmm (~1.5 GB) is roughly ten times
smaller than Pfam-A.fasta (~20 GB). UniProt/COG stay on DIAMOND; only Pfam moves here.

`Pfam-A.hmm` must be indexed by `hmmpress` before `hmmscan` can read it (hmmscan uses the
binary .h3f/.h3i/.h3m/.h3p siblings, not the plain text). The protein filter runs that
automatically when the index is missing - exactly like cmpress for Rfam.
"""
from __future__ import annotations
import os
from pathlib import Path
from typing import List

from lnckit.wrappers.base import BaseWrapper
from lnckit.wrappers.registry import register


@register("hmmpress", "hmmer")
class HmmpressWrapper(BaseWrapper):
    """Index a Pfam-A.hmm file (one-off; writes .h3f/.h3i/.h3m/.h3p siblings)."""

    requires = ("hmmpress",)
    tool_name = "hmmpress"

    def build_command(self, *, pfam_hmm: Path, **_) -> List[str]:
        # -f: overwrite any stale/partial press files rather than erroring out.
        return ["hmmpress", "-f", str(pfam_hmm)]

    def expected_outputs(self, *, pfam_hmm: Path, **_) -> List[Path]:
        return [Path(f"{pfam_hmm}.h3m")]


@register("pfam_scan", "hmmer")
class HmmscanWrapper(BaseWrapper):
    """Scan translated ORF peptides against the pressed Pfam-A.hmm (--domtblout)."""

    requires = ("hmmscan",)
    tool_name = "hmmscan"
    allow_empty_outputs = True   # a domtblout with only comment lines is a valid (no-hit) result

    def build_command(self, *, peptides: Path, pfam_hmm: Path, domtblout: Path,
                      evalue: float = 1e-5, use_ga: bool = True, **_) -> List[str]:
        # The human-readable main output is discarded; only the parseable --domtblout is kept.
        cmd = ["hmmscan", "--cpu", self.threads, "-o", os.devnull,
               "--domtblout", str(domtblout)]
        if use_ga:
            # Pfam's curated per-family gathering threshold - the cutoff Pfam itself uses.
            # --cut_ga overrides -E, so (like cmscan) pass one OR the other, never both.
            cmd.append("--cut_ga")
        else:
            cmd += ["-E", evalue]
        cmd += [str(pfam_hmm), str(peptides)]
        return cmd

    def expected_outputs(self, *, domtblout: Path, **_) -> List[Path]:
        return [Path(domtblout)]
