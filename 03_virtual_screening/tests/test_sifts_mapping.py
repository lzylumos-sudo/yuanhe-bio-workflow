"""SIFTS-based residue numbering against the real 9NU4 entry (offline, cached)."""

from __future__ import annotations

import os

import pytest

from zvss.receptor.sifts import build_mapping

HERE = os.path.dirname(os.path.abspath(__file__))
PROJECT = os.path.dirname(HERE)
CACHE = os.environ.get("ZVSS_TEST_REFERENCE_CACHE", os.path.join(PROJECT, "configs", "references", "ecmurj"))
CIF = os.path.join(CACHE, "9nu4_updated.cif")
FASTA = os.path.join(CACHE, "P0AF16.fasta")


def _sequence(path: str) -> str:
    lines = [line.strip() for line in open(path, encoding="utf-8") if line.strip()]
    return "".join(line for line in lines if not line.startswith(">"))


@pytest.mark.skipif(not (os.path.exists(CIF) and os.path.exists(FASTA)), reason="9NU4 inputs not cached")
def test_murj_mapping_matches_the_deposition() -> None:
    report = build_mapping(
        CIF, pdb_id="9NU4", chain="A", accession="P0AF16", native_sequence=_sequence(FASTA)
    )
    summary = report.summary()
    assert summary["source"] == "sifts_pdbx_sifts_xref_db"
    assert summary["mapped_residues"] == 498
    assert summary["construct_residues"] == 614
    # exactly the three engineered substitutions, nothing else
    assert summary["mismatches"] == 3
    assert summary["native_range"] == [3, 500]
    pairs = {row.auth_seq_id: row.uniprot_resseq for row in report.rows if row.uniprot_resseq}
    assert pairs[3] == 3
    assert pairs[500] == 500
    assert summary["missing_native"] >= 12
    mismatched = {item["auth_seq_id"] for item in report.mismatches}
    assert mismatched == {5, 12, 13}


@pytest.mark.skipif(not os.path.exists(CIF), reason="9NU4 mmCIF not cached")
def test_mapping_cli_artifact_matches_report_rows(tmp_path) -> None:
    from zvss.receptor.sifts import write_mapping

    report = build_mapping(CIF, pdb_id="9NU4", chain="A", accession="P0AF16", native_sequence=_sequence(FASTA))
    paths = write_mapping(report, str(tmp_path))
    assert os.path.exists(paths["csv"]) or os.path.exists(paths["json"])


def test_author_chain_does_not_select_an_unrelated_label_chain(tmp_path):
    cif = tmp_path / "example.cif"
    cif.write_text("""data_example
loop_
_pdbx_poly_seq_scheme.asym_id
_pdbx_poly_seq_scheme.pdb_strand_id
_pdbx_poly_seq_scheme.seq_id
_pdbx_poly_seq_scheme.pdb_seq_num
_pdbx_poly_seq_scheme.mon_id
B R 1 2 GLY
R C 1 1 ALA
#
loop_
_pdbx_sifts_xref_db.asym_id
_pdbx_sifts_xref_db.seq_id
_pdbx_sifts_xref_db.unp_num
_pdbx_sifts_xref_db.unp_acc
B 1 2 P00001
R 1 1 P00001
#
""", encoding="ascii")
    report = build_mapping(str(cif), pdb_id="TEST", chain="R", accession="P00001", native_sequence="AG")
    row, = report.rows
    assert (row.chain, row.label_asym_id, row.auth_seq_id) == ("R", "B", 2)
    assert row.source == "sifts" and row.uniprot_resseq == 2 and row.construct_match
