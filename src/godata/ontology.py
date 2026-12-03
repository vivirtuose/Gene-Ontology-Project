"""Gene Ontology (OBO 1.2) parsing and propagation along is_a / part_of."""

from __future__ import annotations

from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path

NAMESPACE_TO_ASPECT = {
    "biological_process": "P",
    "molecular_function": "F",
    "cellular_component": "C",
}
ASPECT_ROOTS = {"P": "GO:0008150", "F": "GO:0003674", "C": "GO:0005575"}


@dataclass
class GoTerm:
    id: str
    name: str = ""
    namespace: str = ""
    is_obsolete: bool = False
    is_a: list[str] = field(default_factory=list)
    part_of: list[str] = field(default_factory=list)
    alt_ids: list[str] = field(default_factory=list)
    replaced_by: list[str] = field(default_factory=list)
    consider: list[str] = field(default_factory=list)

    @property
    def aspect(self) -> str:
        return NAMESPACE_TO_ASPECT.get(self.namespace, "")


class GoOntology:
    """In-memory GO graph restricted to is_a and part_of edges."""

    def __init__(self, terms: dict[str, GoTerm], data_version: str = "") -> None:
        self.terms = terms
        self.data_version = data_version
        # alt_id -> primary id, so that annotations made with a merged id resolve
        self.alt_to_primary = {alt: t.id for t in terms.values() for alt in t.alt_ids}
        self._ancestors = lru_cache(maxsize=None)(self._ancestors_uncached)

    # ----------------------------------------------------------------- parsing
    @classmethod
    def from_obo(cls, path: str | Path) -> "GoOntology":
        terms: dict[str, GoTerm] = {}
        data_version = ""
        current: GoTerm | None = None
        in_term = False
        with open(path, encoding="utf-8") as fh:
            for raw in fh:
                line = raw.rstrip("\r\n")
                if line.startswith("["):
                    if current is not None:
                        terms[current.id] = current
                    current = None
                    in_term = line == "[Term]"
                    continue
                if not line or ":" not in line:
                    continue
                tag, value = line.split(":", 1)
                value = value.strip()
                if current is None and not in_term:
                    if tag == "data-version":
                        data_version = value
                    continue
                if tag == "id":
                    current = GoTerm(id=value)
                    continue
                if current is None:
                    continue
                value = value.split(" ! ", 1)[0].strip()
                if tag == "name":
                    current.name = value
                elif tag == "namespace":
                    current.namespace = value
                elif tag == "is_obsolete":
                    current.is_obsolete = value == "true"
                elif tag == "is_a":
                    current.is_a.append(value.split()[0])
                elif tag == "relationship":
                    rel, target = value.split()[:2]
                    if rel == "part_of":
                        current.part_of.append(target)
                elif tag == "alt_id":
                    current.alt_ids.append(value)
                elif tag == "replaced_by":
                    current.replaced_by.append(value)
                elif tag == "consider":
                    current.consider.append(value)
        if current is not None:
            terms[current.id] = current
        return cls(terms, data_version)

    # ----------------------------------------------------------------- queries
    def resolve(self, go_id: str) -> str:
        """Map an alt_id to its primary id; other ids are returned unchanged."""
        return self.alt_to_primary.get(go_id, go_id)

    def parents(self, go_id: str, relations: tuple[str, ...] = ("is_a", "part_of")) -> list[str]:
        term = self.terms.get(go_id)
        if term is None:
            return []
        out: list[str] = []
        if "is_a" in relations:
            out += term.is_a
        if "part_of" in relations:
            out += term.part_of
        return out

    def _ancestors_uncached(self, go_id: str) -> frozenset[str]:
        seen: set[str] = set()
        stack = list(self.parents(go_id))
        while stack:
            p = stack.pop()
            if p not in seen:
                seen.add(p)
                stack.extend(self.parents(p))
        return frozenset(seen)

    def ancestors(self, go_id: str, include_self: bool = False) -> frozenset[str]:
        """Transitive closure over is_a and part_of (go-basic guarantees no cycle)."""
        anc = self._ancestors(go_id)
        return anc | {go_id} if include_self else anc

    @lru_cache(maxsize=None)
    def depth(self, go_id: str) -> int:
        """Length of the longest is_a/part_of path from the term to its root."""
        ps = self.parents(go_id)
        return 0 if not ps else 1 + max(self.depth(p) for p in ps)

    def children_map(self) -> dict[str, list[str]]:
        children: dict[str, list[str]] = {}
        for t in self.terms.values():
            for p in t.is_a + t.part_of:
                children.setdefault(p, []).append(t.id)
        return children

    def level1_terms(self, aspect: str = "P") -> list[str]:
        """Direct non-obsolete children of an aspect root (coarse branches)."""
        root = ASPECT_ROOTS[aspect]
        return sorted(t.id for t in self.terms.values()
                      if not t.is_obsolete and root in t.is_a)

    def name(self, go_id: str) -> str:
        t = self.terms.get(go_id)
        return t.name if t else ""
