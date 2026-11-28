"""Same-assembly check for BLAST DBs built without -parse_seqids (synthetic, real BLAST+)."""
import random
import shutil
import subprocess

import pytest

from caps_maker.sources import LocusWindow
from caps_maker.validation import _primary_reference_matches


def _window(chrom, start, seq):
    return LocusWindow(chrom, start, start + len(seq) - 1, seq, seq, seq, {}, {}, [], "FASTA", "ref.fa")


@pytest.mark.integration
def test_db_without_accessions_is_verified_by_exact_alignment(tmp_path):
    if not all(shutil.which(p) for p in ("makeblastdb", "blastn", "blastdbcmd")):
        pytest.skip("requires BLAST+")
    rng = random.Random(7)
    chr1 = "".join(rng.choice("ACGT") for _ in range(5000))
    chr2 = "".join(rng.choice("ACGT") for _ in range(5000))
    fasta = tmp_path / "genome.fa"
    fasta.write_text(f">chr1 assembly v2\n{chr1}\n>chr2\n{chr2}\n", encoding="utf-8")
    db = tmp_path / "genome"
    subprocess.run(["makeblastdb", "-in", str(fasta), "-dbtype", "nucl", "-out", str(db)],
                   check=True, capture_output=True)
    # This is the DB layout the pea assemblies on a real workstation use.
    probe = subprocess.run(["blastdbcmd", "-db", str(db), "-entry", "chr1", "-range", "1-10"],
                           capture_output=True, text=True)
    assert probe.returncode and "accession" in probe.stderr.lower()

    seq = chr1[1999:3600]
    assert _primary_reference_matches(str(db), _window("chr1", 2000, seq))
    assert not _primary_reference_matches(str(db), _window("chr1", 2001, seq))    # shifted
    assert not _primary_reference_matches(str(db), _window("chr2", 2000, seq))    # other sequence
    edited = seq[:800] + ("A" if seq[800] != "A" else "C") + seq[801:]
    assert not _primary_reference_matches(str(db), _window("chr1", 2000, edited))  # different assembly
