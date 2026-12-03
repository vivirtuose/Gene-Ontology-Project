"""ProvenanceGraph: the multi-level (\"3D\") view of the data as an RDF graph.

The 2D tables flatten three hierarchies that matter for the project:
  1. the GO DAG (is_a / part_of), needed to propagate annotations;
  2. the provenance of each annotation (evidence code -> evidence group,
     references, assigned_by, With/From, GO-CAM model);
  3. the pathway hierarchies (Reactome parent/child, PANTHER family ->
     subfamily, PANTHER pathway, PathBank).
Here each annotation is a node linked to all of these, so that SPARQL property
paths (e.g. rdfs:subClassOf*) traverse the hierarchies at query time.

Vocabulary: standard IRIs for shared entities (OBO GO terms, UniProt,
identifiers.org, Reactome) and a project vocabulary `dl:` for the rest.
GO part_of is written as a direct BFO_0000050 edge between classes, a
deliberate simplification of the OWL existential restriction.
"""

from __future__ import annotations

import gzip
from pathlib import Path
from typing import Iterator
from urllib.parse import quote

import pandas as pd
import pyoxigraph as ox

from .ontology import GoOntology

RDF_TYPE = ox.NamedNode("http://www.w3.org/1999/02/22-rdf-syntax-ns#type")
RDFS_LABEL = ox.NamedNode("http://www.w3.org/2000/01/rdf-schema#label")
SUBCLASS = ox.NamedNode("http://www.w3.org/2000/01/rdf-schema#subClassOf")
PART_OF = ox.NamedNode("http://purl.obolibrary.org/obo/BFO_0000050")
XSD = "http://www.w3.org/2001/XMLSchema#"
OBO = "http://purl.obolibrary.org/obo/"

PREFIXES = {
    "dl": None,  # filled from the config base IRI
    "obo": OBO,
    "rdfs": "http://www.w3.org/2000/01/rdf-schema#",
    "rdf": "http://www.w3.org/1999/02/22-rdf-syntax-ns#",
    "xsd": XSD,
    "up": "http://purl.uniprot.org/uniprot/",
    "pubmed": "http://identifiers.org/pubmed/",
    "goref": "http://identifiers.org/GO_REF:",
    "reactome": "https://reactome.org/content/detail/",
    "pthr": "http://identifiers.org/panther.family:",
    "pthrpw": "http://identifiers.org/panther.pathway:",
    "pathbank": "https://pathbank.org/view/",
    "gomodel": "http://model.geneontology.org/",
}


def _q(local: str) -> str:
    """Percent-encode the characters that are not allowed in an IRI path."""
    return quote(local.strip(), safe=":/-._~()+,;=@")


class ProvenanceGraph:
    """Builds the RDF graph from the processed TSV tables and queries it."""

    def __init__(self, processed_dir: Path, obo_path: Path, base_iri: str,
                 aspects: list[str]) -> None:
        self.dir = Path(processed_dir)
        self.obo_path = Path(obo_path)
        self.base = base_iri.rstrip("/") + "/"
        self.vocab = self.base + "vocab#"
        self.aspects = set(aspects)
        self.prefixes = dict(PREFIXES, dl=self.vocab)
        self.n_triples = 0

    # ------------------------------------------------------------ node makers
    def v(self, local: str) -> ox.NamedNode:
        return ox.NamedNode(self.vocab + local)

    def r(self, kind: str, local: str) -> ox.NamedNode:
        return ox.NamedNode(f"{self.base}{kind}/{_q(local)}")

    @staticmethod
    def go(go_id: str) -> ox.NamedNode:
        return ox.NamedNode(OBO + go_id.replace(":", "_"))

    @staticmethod
    def gene(db: str, acc: str) -> ox.NamedNode:
        if db == "UniProtKB":
            return ox.NamedNode("http://purl.uniprot.org/uniprot/" + _q(acc))
        if db == "RNAcentral":
            return ox.NamedNode("https://rnacentral.org/rna/" + _q(acc))
        if db == "ComplexPortal":
            return ox.NamedNode("https://www.ebi.ac.uk/complexportal/complex/" + _q(acc))
        return ox.NamedNode(f"http://identifiers.org/{_q(db)}:{_q(acc)}")

    def ref(self, ref: str) -> ox.NamedNode:
        prefix, _, local = ref.partition(":")
        if prefix == "PMID":
            return ox.NamedNode("http://identifiers.org/pubmed/" + _q(local))
        if prefix == "GO_REF":
            return ox.NamedNode("http://identifiers.org/GO_REF:" + _q(local))
        if prefix == "Reactome":
            return ox.NamedNode("https://reactome.org/content/detail/" + _q(local))
        if prefix == "DOI":
            return ox.NamedNode("https://doi.org/" + _q(local))
        return self.r("ref", ref)

    def pathway(self, resource: str, pid: str) -> ox.NamedNode:
        if resource == "Reactome":
            return ox.NamedNode("https://reactome.org/content/detail/" + _q(pid))
        if resource == "PANTHER":
            return ox.NamedNode("http://identifiers.org/panther.pathway:" + _q(pid))
        return ox.NamedNode("https://pathbank.org/view/" + _q(pid))

    @staticmethod
    def lit(value, dtype: str | None = None) -> ox.Literal:
        if dtype:
            return ox.Literal(str(value), datatype=ox.NamedNode(XSD + dtype))
        return ox.Literal(str(value))

    # -------------------------------------------------------------- triples
    def _read(self, name: str, **kw) -> pd.DataFrame:
        return pd.read_csv(self.dir / f"{name}.tsv.gz", sep="\t", dtype=str,
                           keep_default_na=False, **kw)

    def triples(self) -> Iterator[ox.Quad]:
        T = lambda s, p, o: ox.Quad(s, p, o, ox.DefaultGraph())  # noqa: E731
        yield from self._ontology(T)
        yield from self._annotations(T)
        yield from self._genes(T)
        yield from self._pathways(T)
        yield from self._gocam(T)

    def _ontology(self, T):
        terms = self._read("go_terms")
        go_class = self.v("GoTerm")
        for row in terms.itertuples(index=False):
            s = self.go(row.go_id)
            yield T(s, RDF_TYPE, go_class)
            yield T(s, RDFS_LABEL, self.lit(row.go_name))
            if row.aspect:
                yield T(s, self.v("aspect"), self.lit(row.aspect))
            if row.is_obsolete == "True":
                yield T(s, self.v("obsolete"), self.lit("true", "boolean"))
            if row.depth:
                yield T(s, self.v("depth"), self.lit(int(float(row.depth)), "integer"))
        # is_a / part_of edges come straight from the OBO file (not in go_terms)
        for t in GoOntology.from_obo(self.obo_path).terms.values():
            for p in t.is_a:
                yield T(self.go(t.id), SUBCLASS, self.go(p))
            for p in t.part_of:
                yield T(self.go(t.id), PART_OF, self.go(p))

    def _annotations(self, T):
        cols = ["annotation_id", "source_file", "db", "db_object_id", "negated", "relation",
                "go_id", "aspect", "evidence_code", "evidence_group", "references",
                "with_from", "assigned_by", "date", "gocam_models"]
        seen_codes: set[str] = set()
        seen_res: set[str] = set()
        for chunk in self._read("annotations", usecols=cols, chunksize=200_000):
            chunk = chunk[chunk["aspect"].isin(self.aspects)]
            for row in chunk.itertuples(index=False):
                a = self.r("annotation", row.annotation_id)
                yield T(a, RDF_TYPE, self.v("Annotation"))
                yield T(a, self.v("sourceFile"), self.r("source", row.source_file))
                yield T(a, self.v("geneProduct"), self.gene(row.db, row.db_object_id))
                yield T(a, self.v("goTerm"), self.go(row.go_id))
                yield T(a, self.v("relation"), self.lit(row.relation))
                yield T(a, self.v("negated"), self.lit(row.negated.lower(), "boolean"))
                code = self.r("evidence", row.evidence_code)
                yield T(a, self.v("evidenceCode"), code)
                if row.evidence_code not in seen_codes:
                    seen_codes.add(row.evidence_code)
                    yield T(code, RDF_TYPE, self.v("EvidenceCode"))
                    yield T(code, RDFS_LABEL, self.lit(row.evidence_code))
                    yield T(code, self.v("evidenceGroup"), self.r("evidence-group", row.evidence_group))
                res = self.r("resource", row.assigned_by)
                yield T(a, self.v("assignedBy"), res)
                if row.assigned_by not in seen_res:
                    seen_res.add(row.assigned_by)
                    yield T(res, RDF_TYPE, self.v("Resource"))
                    yield T(res, RDFS_LABEL, self.lit(row.assigned_by))
                for ref in filter(None, row.references.split("|")):
                    yield T(a, self.v("reference"), self.ref(ref))
                for wf in filter(None, row.with_from.replace(",", "|").split("|")):
                    yield T(a, self.v("withFromRaw"), self.lit(wf))
                    if wf.startswith("PANTHER:PTN"):
                        yield T(a, self.v("withFromPantherNode"), self.r("panther-node", wf[8:]))
                    elif wf.startswith("UniProtKB:"):
                        yield T(a, self.v("withFrom"), self.gene("UniProtKB", wf[10:]))
                if len(row.date) == 8:
                    yield T(a, self.v("date"),
                            self.lit(f"{row.date[:4]}-{row.date[4:6]}-{row.date[6:]}", "date"))
                for m in filter(None, row.gocam_models.split("|")):
                    yield T(a, self.v("sameGeneTermInGoCam"), self.gomodel(m))

    def gomodel(self, model_id: str) -> ox.NamedNode:
        return ox.NamedNode("http://model.geneontology.org/" + _q(model_id.split(":", 1)[-1]))

    def _genes(self, T):
        gp = self._read("gene_products")
        for row in gp.itertuples(index=False):
            db = row.db or "UniProtKB"  # genes absent from GOA come from UniProt-based files
            g = self.gene(db, row.db_object_id)
            yield T(g, RDF_TYPE, self.v("GeneProduct"))
            if row.symbol:
                yield T(g, RDFS_LABEL, self.lit(row.symbol))
            if row.panther_family:
                fam = ox.NamedNode("http://identifiers.org/panther.family:" + row.panther_family)
                sub = ox.NamedNode("http://identifiers.org/panther.family:" + row.panther_subfamily)
                yield T(g, self.v("pantherSubfamily"), sub)
                yield T(sub, self.v("subfamilyOf"), fam)
                yield T(fam, RDF_TYPE, self.v("PantherFamily"))
                if row.family_name:
                    yield T(fam, RDFS_LABEL, self.lit(row.family_name))
        slim = self._read("panther_goslim")
        slim = slim[slim["aspect"].isin(self.aspects)]
        for row in slim.itertuples(index=False):
            yield T(self.gene("UniProtKB", row.uniprot), self.v("pantherGoSlim"), self.go(row.go_id))

    def _pathways(self, T):
        pw = self._read("pathways")
        for row in pw.itertuples(index=False):
            p = self.pathway(row.resource, row.pathway_id)
            yield T(p, RDF_TYPE, self.v("Pathway"))
            yield T(p, RDFS_LABEL, self.lit(row.pathway_name))
            yield T(p, self.v("resource"), self.r("resource", row.resource))
            for parent in filter(None, row.parent_ids.split("|")):
                yield T(self.pathway(row.resource, parent), self.v("hasSubPathway"), p)
            for g in filter(None, row.go_xrefs.split("|")):
                yield T(p, self.v("goXref"), self.go(g))
        m = self._read("pathway_membership")
        for row in m.itertuples(index=False):
            yield T(self.gene("UniProtKB", row.uniprot), self.v("memberOf"),
                    self.pathway(row.resource, row.pathway_id))

    def _gocam(self, T):
        models = self._read("gocam_models")
        for row in models.itertuples(index=False):
            mo = self.gomodel(row.model_id)
            yield T(mo, RDF_TYPE, self.v("GoCamModel"))
            yield T(mo, RDFS_LABEL, self.lit(row.title.strip()))
            for pb in filter(None, row.provided_by.split("|")):
                yield T(mo, self.v("providedBy"), ox.NamedNode(pb))
            yield T(mo, self.v("importedFromReactome"),
                    self.lit(str(row.model_id.startswith("gomodel:R-HSA-")).lower(), "boolean"))
        ga = self._read("gocam_assertions")
        ga = ga[ga["aspect"].isin(self.aspects) & (ga["uniprot"] != "")]
        for i, row in enumerate(ga.itertuples(index=False)):
            s = self.r("gocam-assertion", str(i))
            yield T(s, RDF_TYPE, self.v("GoCamAssertion"))
            yield T(s, self.v("inModel"), self.gomodel(row.model_id))
            yield T(s, self.v("geneProduct"), self.gene("UniProtKB", row.uniprot))
            yield T(s, self.v("goTerm"), self.go(row.go_id))
            if row.evidence_code:
                yield T(s, self.v("evidenceCode"), self.r("evidence", row.evidence_code))
            if row.reference:
                yield T(s, self.v("reference"), self.ref(row.reference))

    # ------------------------------------------------------------ build/query
    def build(self, store_dir: Path, ntriples_gz: Path) -> ox.Store:
        store_dir = Path(store_dir)
        if store_dir.exists() and any(store_dir.iterdir()):
            raise FileExistsError(f"{store_dir} is not empty; remove it to rebuild the store")
        store = ox.Store(str(store_dir))
        store.bulk_extend(self.triples())
        store.optimize()
        # mtime=0 keeps the gzip bytes identical across rebuilds
        with gzip.GzipFile(ntriples_gz, "wb", mtime=0) as fh:
            store.dump(fh, ox.RdfFormat.N_TRIPLES, from_graph=ox.DefaultGraph())
        self.n_triples = len(store)
        return store

    def sparql_prefix_block(self) -> str:
        return "".join(f"PREFIX {k}: <{v}>\n" for k, v in self.prefixes.items())
