"""Tests for custom reference-bundle signing/provenance and recomb parental-role warnings."""
from __future__ import annotations

from pathlib import Path

from calicityper import cli, config as cg, provenance as prov, recomb as rc
from calicityper.recomb_config import RecombConfig


def test_custom_bundle_rebuild_verify_and_provenance(tmp_path, monkeypatch):
    """Copying a bundle, editing a reference, rebuilding its manifest, and running with
    CALICITYPER_DATA must verify cleanly, stamp a distinct SHA-256 hash, and fail on tampering."""
    custom_dir = tmp_path / "custom_ref"
    # Stage a minimal valid reference subset under ALLOWED_TOP
    (custom_dir / "database").mkdir(parents=True)
    (custom_dir / "reference_sequences_VP1").mkdir(parents=True)
    ref_fa = custom_dir / "database" / "refseq_2.fasta"
    ref_fa.write_text(">GII|TEST1\n" + "ACGT" * 50 + "\n", encoding="utf-8")
    vp1_aln = custom_dir / "reference_sequences_VP1" / "GII.aln"
    vp1_aln.write_text(">GII.4|REF1\n" + "ACGT" * 50 + "\n", encoding="utf-8")
    # Ensure .npz caches are ignored by manifest signing
    (custom_dir / "reference_sequences_VP1" / "GII.aln.npz").write_bytes(b"cache")

    # 1. Sign custom bundle via CLI
    assert cli.main([
        "setup", "--rebuild-manifest",
        "--data-dir", str(custom_dir),
        "--custom-version", "0.8.1+local",
    ]) == 0
    manifest_file = custom_dir / "reference_manifest.json"
    assert manifest_file.exists()

    # 2. Verify custom bundle via CLI (auto-discovers local reference_manifest.json)
    assert cli.main(["setup", "--verify-only", "--data-dir", str(custom_dir)]) == 0

    # 3. Provenance must report the custom manifest, distinct from the shipped v0.8.1 manifest
    shipped = prov.reference_set_info()
    monkeypatch.setattr(cg, "DATA", custom_dir)
    custom = prov.reference_set_info()
    assert custom["available"] is True
    assert custom["custom_bundle"] is True
    assert custom["reference_set_version"] == "0.8.1+local"
    assert custom["n_artefacts"] == 2
    assert custom["manifest_sha256"] != shipped["manifest_sha256"]
    assert Path(custom["manifest_path"]).resolve() == manifest_file.resolve()

    # 4. Tampering with any artefact after signing must fail verification
    ref_fa.write_text(">GII|TEST1\n" + "TGCA" * 50 + "\n", encoding="utf-8")
    assert cli.main(["setup", "--verify-only", "--data-dir", str(custom_dir)]) == 1


def test_recomb_parental_role_warning_flagged_when_query_is_parent():
    """When supporting OpenRDP hits name the query predominantly as a parent rather than
    as the recombinant, parental_role_warning must be True and surfaced in event notes."""
    seq_len = 6000
    a_seq = "ACGT" * (seq_len // 4)
    b_seq = "TGCA" * (seq_len // 4)
    c_seq = a_seq[:3000] + b_seq[3000:]
    d_seq = b_seq[:3000] + a_seq[3000:]
    aln = rc.Alignment(
        names=["PARENT_Q", "OTHER_P", "DESC_RECOMB", "OUT_REF"],
        seqs=[a_seq, b_seq, c_seq, d_seq],
        length=seq_len,
    )
    cfg = RecombConfig(build_segment_trees=False)
    meta = {n: {} for n in aln.names}

    # Case 1: query appears solely in parent1 across 3 agreeing methods (ancestral prototype FP)
    parent_hits = [
        rc.Hit(method="RDP", recombinant="DESC_RECOMB", parent1="PARENT_Q",
                     parent2="OTHER_P", start=2950, end=5950, pvalue=1e-8),
        rc.Hit(method="MaxChi", recombinant="DESC_RECOMB", parent1="PARENT_Q",
                     parent2="OTHER_P", start=2980, end=5960, pvalue=1e-7),
        rc.Hit(method="3Seq", recombinant="DESC_RECOMB", parent1="PARENT_Q",
                     parent2="OTHER_P", start=2960, end=5940, pvalue=1e-9),
    ]
    res_parent = rc.analyse_query(aln, "PARENT_Q", parent_hits, cfg, meta)
    ev_p = res_parent["recombination"]["events"][0]
    assert ev_p["parental_role_warning"] is True
    assert "parental_role_warning" in ev_p["notes"]

    # Case 2: query appears as the recombinant across 3 agreeing methods (true recombinant)
    res_recomb = rc.analyse_query(aln, "DESC_RECOMB", parent_hits, cfg, meta)
    ev_r = res_recomb["recombination"]["events"][0]
    assert ev_r["parental_role_warning"] is False
    assert "parental_role_warning" not in ev_r["notes"]
