from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterable, Iterator, List, Optional, Set, Tuple


@dataclass
class Taxon:
    taxid: str
    parent: str
    rank: str = "no rank"
    name: str = ""
    children: List[str] = field(default_factory=list)


class Taxonomy:
    """Small, dependency-free NCBI taxonomy helper.

    Supports standard NCBI ``nodes.dmp`` / ``names.dmp`` files and tiny TSV files
    for tests or curated databases.
    """

    def __init__(self, taxa: Optional[Dict[str, Taxon]] = None, root_taxid: str = "1"):
        self.taxa: Dict[str, Taxon] = taxa or {}
        self.root_taxid = str(root_taxid)
        self._lineage_cache: Dict[str, List[str]] = {}
        self._depth_cache: Dict[str, int] = {}
        self._rebuild_children()

    def _rebuild_children(self) -> None:
        for t in self.taxa.values():
            t.children = []
        for taxid, taxon in list(self.taxa.items()):
            if taxid != taxon.parent and taxon.parent in self.taxa:
                self.taxa[taxon.parent].children.append(taxid)
        for t in self.taxa.values():
            t.children.sort(key=lambda x: (self.taxa[x].rank, self.taxa[x].name, x))

    @classmethod
    def from_ncbi(cls, nodes: str | Path, names: str | Path, root_taxid: str = "1") -> "Taxonomy":
        taxa: Dict[str, Taxon] = {}
        with open(nodes, "r", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                parts = [p.strip() for p in line.split("|")]
                if len(parts) < 3:
                    continue
                taxid, parent, rank = parts[0], parts[1], parts[2]
                taxa[taxid] = Taxon(taxid=taxid, parent=parent, rank=rank, name=taxid)
        with open(names, "r", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                parts = [p.strip() for p in line.split("|")]
                if len(parts) < 4:
                    continue
                taxid, name, _unique, name_class = parts[0], parts[1], parts[2], parts[3]
                if name_class == "scientific name" and taxid in taxa:
                    taxa[taxid].name = name
        return cls(taxa, root_taxid=root_taxid)

    @classmethod
    def from_tsv(cls, path: str | Path, root_taxid: str = "1") -> "Taxonomy":
        """Load a simple taxonomy TSV.

        Accepted columns: taxid,parent_taxid,rank,name. Header required.
        """
        import csv
        taxa: Dict[str, Taxon] = {}
        with open(path, "r", encoding="utf-8", newline="") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            for row in reader:
                taxid = str(row.get("taxid") or row.get("tax_id") or "").strip()
                parent = str(row.get("parent_taxid") or row.get("parent") or "").strip() or taxid
                if not taxid:
                    continue
                taxa[taxid] = Taxon(
                    taxid=taxid,
                    parent=parent,
                    rank=(row.get("rank") or "no rank").strip(),
                    name=(row.get("name") or row.get("scientific_name") or taxid).strip(),
                )
        return cls(taxa, root_taxid=root_taxid)

    @classmethod
    def from_paths(
        cls,
        nodes: str | Path | None = None,
        names: str | Path | None = None,
        taxonomy_tsv: str | Path | None = None,
        root_taxid: str = "1",
    ) -> "Taxonomy":
        if taxonomy_tsv:
            return cls.from_tsv(taxonomy_tsv, root_taxid=root_taxid)
        if nodes and names:
            return cls.from_ncbi(nodes, names, root_taxid=root_taxid)
        raise ValueError("Provide either --taxonomy-tsv or both --nodes and --names")

    def ensure_taxon(self, taxid: str, name: Optional[str] = None, rank: str = "no rank") -> None:
        taxid = str(taxid)
        if taxid not in self.taxa:
            self.taxa[taxid] = Taxon(taxid=taxid, parent=self.root_taxid, rank=rank, name=name or taxid)
            if self.root_taxid in self.taxa:
                self.taxa[self.root_taxid].children.append(taxid)
        elif name and self.taxa[taxid].name == taxid:
            self.taxa[taxid].name = name

    def exists(self, taxid: str | int | None) -> bool:
        return str(taxid) in self.taxa if taxid is not None else False

    def name(self, taxid: str | int | None) -> str:
        if taxid is None:
            return "unclassified"
        t = self.taxa.get(str(taxid))
        return t.name if t else str(taxid)

    def rank(self, taxid: str | int | None) -> str:
        t = self.taxa.get(str(taxid)) if taxid is not None else None
        return t.rank if t else "no rank"

    def parent(self, taxid: str | int) -> str:
        t = self.taxa.get(str(taxid))
        return t.parent if t else self.root_taxid

    def lineage(self, taxid: str | int | None) -> List[str]:
        if taxid is None:
            return []
        taxid = str(taxid)
        if taxid in self._lineage_cache:
            return self._lineage_cache[taxid]
        if taxid not in self.taxa:
            return []
        seen: Set[str] = set()
        out: List[str] = []
        cur = taxid
        while cur in self.taxa and cur not in seen:
            seen.add(cur)
            out.append(cur)
            parent = self.taxa[cur].parent
            if parent == cur:
                break
            cur = parent
        out = list(reversed(out))
        self._lineage_cache[taxid] = out
        return out

    def depth(self, taxid: str | int | None) -> int:
        if taxid is None:
            return -1
        taxid = str(taxid)
        if taxid not in self._depth_cache:
            self._depth_cache[taxid] = len(self.lineage(taxid)) - 1
        return self._depth_cache[taxid]

    def ancestors(self, taxid: str | int | None, include_self: bool = True) -> List[str]:
        lin = self.lineage(taxid)
        if not include_self and lin:
            return lin[:-1]
        return lin

    def lca(self, taxids: Iterable[str | int]) -> Optional[str]:
        lineages = [self.lineage(str(t)) for t in taxids if self.exists(str(t))]
        if not lineages:
            return None
        min_len = min(len(x) for x in lineages)
        last: Optional[str] = None
        for i in range(min_len):
            vals = {lin[i] for lin in lineages}
            if len(vals) == 1:
                last = lineages[0][i]
            else:
                break
        return last

    def is_descendant(self, child: str | int, ancestor: str | int) -> bool:
        return str(ancestor) in self.lineage(str(child))

    def descendants(self, taxid: str | int) -> Iterator[str]:
        taxid = str(taxid)
        yield taxid
        for child in self.taxa.get(taxid, Taxon(taxid, taxid)).children:
            yield from self.descendants(child)

    def ranked_ancestor(self, taxid: str | int, ranks: Iterable[str]) -> Optional[str]:
        wanted = set(ranks)
        for anc in reversed(self.lineage(taxid)):
            if self.rank(anc) in wanted:
                return anc
        return None

    def sort_deepest_first(self, taxids: Iterable[str | int]) -> List[str]:
        return sorted([str(t) for t in taxids], key=lambda x: (self.depth(x), self.name(x)), reverse=True)
