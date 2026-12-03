"""Unit tests on the critical bricks: format reading and ontology propagation."""

import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

from godata.ontology import GoOntology  # noqa: E402
from godata.readers import GafReader, GoCamReader, PantherReader  # noqa: E402
from godata.tables import normalise_ref  # noqa: E402

FIX = ROOT / "tests" / "fixtures"


# ------------------------------------------------------------------ ontology
@pytest.fixture(scope="module")
def go():
    return GoOntology.from_obo(FIX / "mini.obo")


def test_obo_header_and_terms(go):
    assert go.data_version == "releases/test"
    assert set(go.terms) == {"GO:0008150", "GO:0006281", "GO:0006284", "GO:0045008", "GO:9999999"}
    assert "part_of" not in go.terms  # [Typedef] stanzas are not terms


def test_propagation_follows_is_a_and_part_of(go):
    assert go.ancestors("GO:0045008") == {"GO:0006284", "GO:0006281", "GO:0008150"}
    assert go.ancestors("GO:0006284", include_self=True) == {"GO:0006284", "GO:0006281", "GO:0008150"}


def test_depth_and_level1(go):
    assert go.depth("GO:0008150") == 0
    assert go.depth("GO:0045008") == 3
    assert go.level1_terms("P") == ["GO:0006281"]


def test_alt_id_and_obsolete(go):
    assert go.resolve("GO:0000001") == "GO:0006281"
    assert go.resolve("GO:0006284") == "GO:0006284"
    assert go.terms["GO:9999999"].is_obsolete
    assert go.terms["GO:9999999"].replaced_by == ["GO:0006281"]


# ----------------------------------------------------------------------- GAF
def test_gaf_reader_keeps_human_and_line_numbers():
    r = GafReader(FIX / "mini.gaf", "test", "taxon:9606")
    df = r.read()
    assert r.header["gaf-version"] == "2.2"
    # mouse line dropped; a second taxon (interacting organism) does not exclude a line
    assert df["db_object_id"].tolist() == ["P00001", "P00002"]
    assert df["line_no"].tolist() == [3, 4]
    assert df.loc[1, "qualifier"] == "NOT|involved_in"


def test_gaf_reader_rejects_bad_column_count(tmp_path):
    bad = tmp_path / "bad.gaf"
    bad.write_text("UniProtKB\tP1\tG\n", encoding="utf-8")
    with pytest.raises(ValueError, match="17 expected"):
        GafReader(bad, "bad").read()


def test_normalise_ref():
    assert normalise_ref("REACTOME:R-HSA-1") == "Reactome:R-HSA-1"
    assert normalise_ref(" PMID:12") == "PMID:12"
    assert normalise_ref("GO_REF:0000033") == "GO_REF:0000033"


# ------------------------------------------------------------------- PANTHER
def test_panther_reader_parses_goslim_and_pathways():
    out = PantherReader(FIX / "mini_panther.txt").read()
    p = out["proteins"].iloc[0]
    assert (p["panther_family"], p["panther_subfamily"], p["hgnc"]) == ("PTHR10000", "PTHR10000:SF1", "1")
    slim = out["goslim"]
    assert set(slim["go_id"]) == {"GO:0006281", "GO:0009987"} and set(slim["aspect"]) == {"P"}
    pw = out["pathways"]
    assert pw["panther_pathway_id"].tolist() == ["P00001", "P06959"]
    assert pw["component_id"].tolist() == ["P00002", "G07292"]  # G-prefixed components exist


# -------------------------------------------------------------------- GO-CAM
def test_gocam_reader_expands_complexes(tmp_path):
    model = {
        "id": "gomodel:R-HSA-1", "title": "t", "taxon": "NCBITaxon:9606", "status": "production",
        "activities": [{
            "id": "a1",
            "enabled_by": {"term": "GO:0000001", "has_part": [{"term": "UniProtKB:P1"},
                                                              {"term": "UniProtKB:P2"}]},
            "part_of": {"term": "GO:0006281",
                        "evidence": [{"term": "ECO:0000314", "reference": "PMID:1"}]},
        }],
    }
    d = tmp_path / "json"
    d.mkdir()
    (d / "m.json").write_text(json.dumps(model), encoding="utf-8")
    out = GoCamReader(d).read()
    a = out["assertions"]
    assert sorted(a["gene"]) == ["UniProtKB:P1", "UniProtKB:P2"]
    assert set(a["via_complex"]) == {"GO:0000001"}
    assert set(a["aspect"]) == {"P"} and set(a["eco"]) == {"ECO:0000314"}


# ---------------------------------------------------------------------- EDA
def test_wilson_interval():
    from eda_2d import wilson
    lo, hi = wilson(50, 100)
    assert lo == pytest.approx(0.4038, abs=1e-3) and hi == pytest.approx(0.5962, abs=1e-3)
