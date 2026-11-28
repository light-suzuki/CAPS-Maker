from unittest.mock import patch
import json
from types import SimpleNamespace

from caps_maker.core import align_alleles
from caps_maker.primers import _amplicons_for_pair, design_caps


def example_pair(a):
    return {
        "forward": "G" * 20,
        "reverse": "G" * 20,
        "left_start": 0,
        "left_len": 20,
        "right_start": len(a) - 1,
        "right_len": 20,
        "product_size": len(a),
        "tm_f": 60,
        "tm_r": 60,
        "specificity": {
            "specificity_status": "specific",
            "search_completeness": "complete",
            "total_off_target": 0,
        }
    }


def test_allele_binding_and_digest_on_real_products():
    a = "G" * 80 + "GAATTC" + "C" * 80
    b = "G" * 80 + "GACTTC" + "C" * 80
    alignment = align_alleles(a, b)
    pair = example_pair(a)
    assert _amplicons_for_pair(pair, a, b, alignment) == (a, b)
    mock_response = SimpleNamespace(
        returncode=0,
        stdout=json.dumps({"pairs": [pair], "primer3_explain": ""}),
        stderr="",
    )
    with patch("caps_maker.primers.subprocess.run", return_value=mock_response):
        rows, summary = design_caps(
            a, b, alignment, alignment.variants[0], ["EcoRI"], ["mock_db"]
        )
    assert summary["both_alleles_bind"] == 1
    assert rows and rows[0]["酵素"] == "EcoRI"
    assert rows[0]["BLAST判定"] == "specific"
    assert rows[0]["Forward(5'-3')"] == "G" * 20


def test_allele_specific_primer_is_not_labeled_shared():
    a = "G" * 80 + "GAATTC" + "C" * 80
    b = "A" + a[1:]
    alignment = align_alleles(a, b)
    assert _amplicons_for_pair(example_pair(a), a, b, alignment) is None


def test_same_dcaps_from_two_parent_pairs_is_listed_once():
    a = "G" * 80 + "GAATTC" + "C" * 80
    b = "G" * 80 + "GACTTC" + "C" * 80
    alignment = align_alleles(a, b)
    pairs = [example_pair(a), dict(example_pair(a), tm_f=59)]
    mock_response = SimpleNamespace(
        returncode=0, stdout=json.dumps({"pairs": pairs, "primer3_explain": ""}), stderr="")
    dcaps = {"Forward(5'-3')": "A" * 20, "Reverse(5'-3')": "T" * 20, "酵素": "HinfI",
             "人工ミスマッチ位置(A配列1-based)": "84:C>T", "設計方式": "dCAPS",
             "_left_start": 0, "_right_start": len(a) - 1}
    checks = []
    with patch("caps_maker.primers.subprocess.run", return_value=mock_response), \
            patch("caps_maker.dcaps.design_dcaps_for_pair", side_effect=lambda *x, **k: [dict(dcaps)]), \
            patch("caps_maker.validation.run_primer_check",
                  side_effect=lambda *x, **k: checks.append(x) or []), \
            patch("caps_maker.primers._qc_row", side_effect=lambda row, **k: row):
        rows, summary = design_caps(a, b, alignment, alignment.variants[0], ["HinfI"],
                                    ["mock_db"], dcaps_mode="always")
    assert sum(r["設計方式"] == "dCAPS" for r in rows) == 1
    assert len(checks) == 1


def test_raw_hsp_count_does_not_gate_but_site_threshold_stays_default():
    from caps_maker import validation
    a = "G" * 80 + "GAATTC" + "C" * 80
    b = "G" * 80 + "GACTTC" + "C" * 80
    alignment = align_alleles(a, b)
    calls = []

    def fake_run(cmd, *args, **kwargs):
        calls.append(cmd)
        out = {"pairs": [example_pair(a)]} if "design" in cmd else {"results": []}
        return SimpleNamespace(returncode=0, stdout=json.dumps(out), stderr="")

    with patch("caps_maker.primers.subprocess.run", side_effect=fake_run), \
            patch("caps_maker.validation.subprocess.run", side_effect=fake_run):
        design_caps(a, b, alignment, alignment.variants[0], ["EcoRI"], ["mock_db"])
        validation.run_primer_check("A" * 20, "T" * 20, ["mock_db"])
    assert len(calls) == 2
    for cmd in calls:
        i = cmd.index("--high-copy-hit-threshold")
        assert int(cmd[i + 1]) == validation.RAW_HSP_THRESHOLD_OFF
        assert "--high-copy-site-threshold" not in cmd
