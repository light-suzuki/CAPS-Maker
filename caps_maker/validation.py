"""Anchor-aware BLAST interpretation for CAPS and dCAPS primers."""
from __future__ import annotations

import json
import subprocess
import sys
from functools import lru_cache
from typing import Dict, Optional, Sequence, Tuple

from .experiments import GelProfile, off_target_verdict
from .sources import BlastGenome, LocusWindow


def reference_anchor(window: Optional[LocusWindow],
                     left: int, right: int) -> Optional[Tuple[str, Tuple[int, int]]]:
    if window is None:
        return None
    mapping = window.inverse("A")
    if left not in mapping or right not in mapping:
        return None
    a, b = mapping[left], mapping[right]
    if b <= a:
        return None
    return window.chrom, (a, b)


# primerblast-oss also marks a primer repeat-limited when its raw HSP count passes
# --high-copy-hit-threshold. With word_size 7 and evalue 30000 that count is mostly
# chance seed hits: it sits near the evalue on any large genome and does not track
# priming sites (pea V2: a 76-site primer gave 116,850 HSPs, a 1,450-site primer
# 76,951), so no genome-size scaling separates specific from repeat primers.
# Repeats and truncation stay guarded by the priming-site threshold and the BLAST
# subject cap; the raw count is still reported. Upstream 7eb6926 made it
# informational for the same reason.
RAW_HSP_THRESHOLD_OFF = 2**31 - 1


def primerblast_spec_args() -> list:
    return ["--high-copy-hit-threshold", str(RAW_HSP_THRESHOLD_OFF)]


def run_primer_check(forward: str, reverse: str, databases: Sequence[str],
                     max_product: int = 10000, timeout: int = 600,
                     max_target_seqs: int = 5000) -> Sequence[dict]:
    if not databases:
        raise ValueError("BLAST DBが指定されていません。")
    cmd = [
        sys.executable, "-m", "primerblast_oss", "check",
        "--forward", forward, "--reverse", reverse,
        "--max-product", str(max_product),
        "--max-target-seqs", str(max_target_seqs),
        "--format", "json",
        *primerblast_spec_args(),
    ]
    for database in databases:
        cmd.extend(["--db", database])
    result = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout,
                            check=False)
    if result.returncode:
        raise RuntimeError("primerblast-oss check: " + (result.stderr or result.stdout)[-1500:])
    try:
        return json.loads(result.stdout)["results"]
    except (ValueError, KeyError, TypeError) as exc:
        raise RuntimeError("PrimerBlastOssの特異性レポートが不正です。") from exc


@lru_cache(maxsize=128)
def _reference_segment_in_db(db: str, chrom: str, start: int, end: int) -> str:
    from .sources import fetch_reference
    return fetch_reference("BLAST DB", db, chrom, start, end)


@lru_cache(maxsize=128)
def _reference_aligns_in_db(db: str, chrom: str, start: int, end: int, sequence: str) -> bool:
    """Same-assembly check for DBs built without -parse_seqids (no blastdbcmd -entry).

    The window must align to the DB end to end, 100% identical, on the plus strand
    of the sequence titled ``chrom`` at exactly ``start``-``end``. That is the same
    property the blastdbcmd comparison establishes, so acceptance is not loosened.
    """
    import shutil
    executable = shutil.which("blastn")
    if not executable:
        raise RuntimeError("BLAST+のblastnが見つかりません。")
    completed = subprocess.run(
        [executable, "-task", "megablast", "-db", db, "-dust", "no", "-soft_masking", "false",
         "-perc_identity", "100", "-evalue", "1e-20", "-max_target_seqs", "500",
         "-outfmt", "6 stitle pident length mismatch gapopen qstart qend sstart send"],
        input=f">window\n{sequence}\n", capture_output=True, text=True, timeout=600, check=False)
    if completed.returncode:
        raise RuntimeError("blastn: " + completed.stderr[-800:])
    for line in completed.stdout.splitlines():
        fields = line.split("\t")
        if len(fields) < 9 or (fields[0].split() or [""])[0] != chrom:
            continue
        pident, length, mismatch, gaps, qstart, qend, sstart, send = fields[1:9]
        if (float(pident) == 100.0 and int(mismatch) == 0 and int(gaps) == 0
                and int(qstart) == 1 and int(qend) == len(sequence) == int(length)
                and int(sstart) == start and int(send) == end):
            return True
    return False


def _primary_reference_matches(db: str, window: LocusWindow) -> bool:
    try:
        return _reference_segment_in_db(db, window.chrom, window.start, window.end) == window.reference
    except RuntimeError as exc:
        if "accession" not in str(exc).lower():
            raise
    return _reference_aligns_in_db(db, window.chrom, window.start, window.end, window.reference)


def gel_specificity(
    *,
    evidence: Sequence[dict],
    databases: Sequence[str],
    reference: Optional[LocusWindow],
    left: int, right: int,
    forward: str, reverse: str,
    enzyme: str,
    fragments_a: Sequence[int],
    fragments_b: Sequence[int],
    gel_profile: GelProfile,
    policy: str = "strict",
    genome_fasta_by_db: Optional[Dict[str, str]] = None,
) -> Dict:
    anchor = reference_anchor(reference, left, right)
    if reference is not None and databases and reference.source_kind:
        try:
            same_assembly = _primary_reference_matches(databases[0], reference)
        except (OSError, ValueError, RuntimeError, subprocess.SubprocessError) as exc:
            return {
                "status": "primary_reference_unverifiable",
                "accepted": False,
                "note": "設計座標とBLAST DBが同じアセンブリか照合できません: " + str(exc),
            }
        if not same_assembly:
            return {
                "status": "primary_reference_mismatch",
                "accepted": False,
                "note": "最初のBLAST DBと参照FASTA/BLAST配列が一致しません。"
                        "同じアセンブリから作成したDBを指定してください。",
            }
    if not anchor:
        return {
            "status": "no_reference_anchor",
            "accepted": False,
            "note": "参照座標で標的座位を確認できないため、自動採用不可",
        }
    from primerblast_oss.genome import Genome

    genome_fasta_by_db = genome_fasta_by_db or {}
    genomes = {}
    # For gel-tolerant, every off-target product must be reconstructed from
    # its actual DB. Never substitute a different assembly's reference.
    if policy == "gel-tolerant":
        for db in databases:
            fasta = genome_fasta_by_db.get(db)
            try:
                genomes[db] = Genome(fasta) if fasta else BlastGenome(db)
            except (OSError, RuntimeError, ValueError):
                # Underlying off-target digest then becomes unresolved.
                pass
    return off_target_verdict(
        rows_by_db=evidence,
        genomes_by_db=genomes,
        primers={"F": forward, "R": reverse},
        enzyme=enzyme,
        a_fragments=fragments_a,
        b_fragments=fragments_b,
        profile=gel_profile,
        target_chrom=anchor[0],
        target_interval=anchor[1],
        policy=policy,
    )


def parse_fragment_column(text: str) -> Sequence[int]:
    lengths = []
    for token in text.split(" + "):
        if "×" in token:
            size, copies = token.split("×")
            lengths.extend([int(size)] * int(copies))
        elif token:
            lengths.append(int(token))
    return lengths
