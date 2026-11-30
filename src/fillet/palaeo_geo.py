"""Point-level geographic palaeo plausibility.

Builds the palaeo layer of a regional-taxa (plausibility) table from individual dated,
geolocated fossil/subfossil records instead of named-region presence lists, and merges
it with the GBIF tier rows.

Pipeline (all offline, deterministic):

1. Evidence pool -- every record becomes a :class:`PalaeoPoint` (point or PHYLACINE
   presence extent, coordinate uncertainty, age range, certain/uncertain identification,
   source). Names are cleaned of qualifiers (cf./aff./?/ex gr./-type/informal quotes),
   then resolved to NCBI taxa (scientific name, names.dmp synonym, curated alias,
   unique same-genus spelling variant, genus fallback). Names resolving above genus are
   dropped. Without a taxonomy, names are kept as cleaned strings and no implausible
   verdicts are ever issued (eco-groups, exemptions and clade lists all need a lineage).
2. Site geometry -- great-circle km from the site; R1 (native) = max(r_user, 300 km),
   R2 (nearby) = max(2.5 r_user, 750 km), R3 (broad / exclusion) = clamp(7 r_user,
   1,500, 2,500 km), where r_user is the age-scaled native radius.
3. Coarse landmass classes (:func:`landmass_of`): beyond R1 only records on the site's
   own landmass give support; any record within R2 (any landmass) or within R3 on the
   same landmass blocks an implausible verdict.
4. Per-taxon verdict (:func:`classify_points`): native / nearby / broad support, or an
   active ``implausible_fossil_range`` verdict that needs N_min independent far 0.5-degree
   cells, a per-eco-group coverage gate around the site, no blocking evidence, and no
   exemption. Uncertain identifications and out-of-window records give at most broad
   support (never eco_support).
5. Merge with GBIF (:func:`merge_tables`): best supportive tier across sources;
   GBIF rows with enough occurrences override or soften a palaeo verdict.

Weights for support tiers are unchanged from the GBIF tiers (1.25 / 0.875 / 0.55).
"""
from __future__ import annotations

import csv
import functools
import hashlib
import json
import logging
import math
import re
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Set, Tuple

log = logging.getLogger(__name__)

EARTH_RADIUS_KM = 6371.0088
KM_PER_DEGREE_LAT = 111.32  # same constant point_to_bbox() uses, so radii round-trip

# Categories written by this module (plus the GBIF ``extant_*`` ones it passes through).
CAT_FOSSIL_NATIVE = "fossil_native"
CAT_FOSSIL_NEARBY = "fossil_nearby"
CAT_FOSSIL_BROAD = "fossil_broad"
CAT_IMPLAUSIBLE = "implausible_fossil_range"
CAT_IMPLAUSIBLE_GENUS = "implausible_fossil_range_genus"
CAT_GENUS_NEUTRAL = "genus_only_neutral"
# Neutral rows (weight 1.0, never support, never a penalty; the classifier's tier helper
# reads every "neutral*" category as neutral). Written instead of a support row:
CAT_NEUTRAL_CONFLICT = "neutral_gbif_palaeo_conflict"  # modern observations vs far-fossil verdict
CAT_NEUTRAL_FEW_OBS = "neutral_gbif_few_observations"  # too few observations for support
CAT_NEUTRAL_NEVER_LISTED = "neutral_never_implausible"  # domesticate / crop / human: modern GBIF records only
CAT_CAPPED_PREFIX = "neutral_capped_"  # + fossil_native / fossil_nearby / fossil_broad
CAT_NEUTRAL_CAPTIVE = "neutral_captive_prone"  # zoo / aviary / garden clade: modern GBIF or pollen support only
CAT_NEUTRAL_DECLARED = "neutral_declared_plausible"  # researcher-declared taxon whose only evidence was a verdict
GBIF_CONFLICT_POLICIES = ("neutral", "support")

# Groups that may carry their own GBIF support minimum, keyed on GBIF kingdom / phylum.
GBIF_SUPPORT_GROUPS = ("fungi", "protists", "algae", "microbes")
_GBIF_ALGAL_PHYLA = {"chlorophyta", "rhodophyta", "charophyta", "glaucophyta", "ochrophyta",
                     "haptophyta", "cryptophyta", "bacillariophyta"}
DEFAULT_GBIF_MIN_OBS_GROUPS: Tuple[Tuple[str, int], ...] = (
    ("algae", 1), ("fungi", 1), ("microbes", 1), ("protists", 1))  # sorted, as parse_group_minimums returns


def gbif_support_group(kingdom: str, phylum: str) -> str:
    """Support-minimum group of a GBIF row: fungi (kingdom Fungi), algae (algal phyla, incl.
    green and red algae under Plantae), protists (other Chromista / Protozoa), microbes
    (Bacteria, Archaea, Viruses); '' for everything else."""
    k = (kingdom or "").strip().lower()
    p = (phylum or "").strip().lower()
    if k == "fungi":
        return "fungi"
    if p in _GBIF_ALGAL_PHYLA:
        return "algae"
    if k in ("chromista", "protozoa"):
        return "protists"
    if k in ("bacteria", "archaea", "viruses"):
        return "microbes"
    return ""


def parse_group_minimums(text: str) -> Tuple[Tuple[str, int], ...]:
    """'fungi=1,algae=2' -> (('algae', 2), ('fungi', 1)); '' or 'none' -> ()."""
    text = (text or "").strip()
    if text.lower() in ("", "none"):
        return ()
    out = {}
    for part in text.split(","):
        if not part.strip():
            continue
        g, sep, n = part.partition("=")
        g = g.strip().lower()
        if not sep or g not in GBIF_SUPPORT_GROUPS:
            raise ValueError(f"bad group minimum {part!r}; use GROUP=N with GROUP in "
                             f"{', '.join(GBIF_SUPPORT_GROUPS)}")
        out[g] = int(n)
    return tuple(sorted(out.items()))
CAT_EXTANT = ("extant_in_region", "extant_nearby_region", "extant_broad_region")
_FOSSIL_CATS = (CAT_FOSSIL_NATIVE, CAT_FOSSIL_NEARBY, CAT_FOSSIL_BROAD)
_ECO_SUPPORT_CATS = {"extant_in_region", "extant_nearby_region", CAT_FOSSIL_NATIVE, CAT_FOSSIL_NEARBY}

TSV_COLUMNS = [
    "name", "weight", "plausibility_source", "plausibility_category",
    "kingdom", "phylum", "region", "period",
    "taxid", "eco_support", "palaeo_min_km", "palaeo_min_same_landmass_km",
    "palaeo_far_cells", "palaeo_sources", "palaeo_window_ka", "gbif_occurrences",
    "evidence_basis",
]

# Fossil evidence basis. Pollen and spores are wind-dispersed regional evidence; everything
# else (macrofossils, bones, insects and other body fossils, bundled-DB and PBDB records)
# is local. Support-tier ceilings for pollen-only evidence, by name (1 native .. 3 broad).
EVIDENCE_LOCAL = "local"
EVIDENCE_POLLEN = "pollen"
POLLEN_MAX_TIERS = {"native": 1, "nearby": 2, "broad": 3}
# Neotoma dataset types whose taxa are local body fossils / macrofossils. Pollen types
# and any other or unknown type are treated as pollen (the conservative choice).
NEOTOMA_LOCAL_DATASET_TYPES = frozenset({
    "plant macrofossil", "vertebrate fauna", "insect", "macroinvertebrate", "chironomid",
    "ostracode", "ostracode surface sample", "testate amoebae", "diatom", "cladocera",
})


def neotoma_evidence_basis(dataset_type: str) -> str:
    """Evidence basis of a Neotoma record from its dataset type."""
    t = (dataset_type or "").strip().lower()
    return EVIDENCE_LOCAL if t in NEOTOMA_LOCAL_DATASET_TYPES else EVIDENCE_POLLEN

# GBIF basisOfRecord values that are direct observations of living organisms. Anything
# else (PRESERVED_SPECIMEN, FOSSIL_SPECIMEN, MATERIAL_SAMPLE, LIVING_SPECIMEN, LITERATURE,
# MATERIAL_CITATION, OCCURRENCE) can document a museum fossil or a captive animal, so
# GBIF counts that include them are not allowed to override a palaeo verdict.
GBIF_OBSERVATION_BASIS: Tuple[str, ...] = ("HUMAN_OBSERVATION", "MACHINE_OBSERVATION")
_GBIF_OBSERVATION_LIKE = {"HUMAN_OBSERVATION", "MACHINE_OBSERVATION", "OBSERVATION"}


def gbif_basis_is_observation_only(basis: Iterable[str]) -> bool:
    """True when every requested GBIF basisOfRecord value is an observation of a living
    organism (and at least one is given)."""
    values = {str(b).strip().upper() for b in basis if str(b).strip()}
    return bool(values) and values <= _GBIF_OBSERVATION_LIKE


def _data_dir() -> Path:
    return Path(__file__).resolve().parent / "data"


def default_alias_path() -> Path:
    return _data_dir() / "palaeo_db" / "name_aliases.tsv"


def default_never_implausible_path() -> Path:
    return _data_dir() / "plausibility" / "never_implausible.tsv"


def default_captive_prone_path() -> Path:
    return _data_dir() / "plausibility" / "captive_prone.tsv"


def default_no_verdict_clades_path() -> Path:
    return _data_dir() / "plausibility" / "no_verdict_clades.tsv"


def file_sha256(path: Optional[str | Path]) -> str:
    """Content hash of a data file ('' when no path, 'missing' when absent)."""
    if not path:
        return ""
    p = Path(path)
    if not p.is_file():
        return "missing"
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ---------------------------------------------------------------------------
# Geometry
# ---------------------------------------------------------------------------

def great_circle_km(lat1: float, lon1: float, lat2: float, lon2: float) -> float:
    """Haversine distance in km (antimeridian-safe)."""
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dp = p2 - p1
    dl = math.radians(((lon2 - lon1) + 180.0) % 360.0 - 180.0)
    a = math.sin(dp / 2.0) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2.0) ** 2
    return 2.0 * EARTH_RADIUS_KM * math.asin(min(1.0, math.sqrt(a)))


def _lon_in_range(lon: float, lo: float, hi: float) -> bool:
    if lo <= hi:
        return lo <= lon <= hi
    return lon >= lo or lon <= hi


def _lon_gap(lon: float, edge: float) -> float:
    return abs(((lon - edge) + 180.0) % 360.0 - 180.0)


def distance_to_extent(
    lat: float, lon: float, extent: Tuple[float, float, float, float],
) -> float:
    """Distance (km) from a point to a (lat_min, lat_max, lon_min, lon_max) rectangle:
    0 when inside, else the distance to the nearest rectangle point (latitude clamped,
    longitude snapped to the nearer edge, antimeridian-aware). ``lon_min > lon_max``
    denotes a rectangle crossing the antimeridian."""
    lat_min, lat_max, lon_min, lon_max = extent
    clat = min(max(lat, lat_min), lat_max)
    if _lon_in_range(lon, lon_min, lon_max):
        clon = lon
    else:
        clon = lon_min if _lon_gap(lon, lon_min) <= _lon_gap(lon, lon_max) else lon_max
    if clat == lat and clon == lon:
        return 0.0
    return great_circle_km(lat, lon, clat, clon)


# ---------------------------------------------------------------------------
# Landmass classes
# ---------------------------------------------------------------------------

# (class, lat_min, lat_max, lon_min, lon_max); first match wins. Shelf islands that were
# connected to their continent at Pleistocene low stands (Britain, Ireland, Japan,
# Sri Lanka, Sundaland incl. Palawan, Tasmania, New Guinea) deliberately stay with
# that continent; oceanic islands not listed fall into the surrounding continent class,
# which only ever adds support, never a verdict.
_LANDMASS_EXCLUDE: List[Tuple[str, float, float, float, float]] = [
    # Palawan and the Calamian islands are Sundaland, not Wallacea.
    ("afro_eurasia", 7.5, 12.5, 116.5, 120.4),
]
_LANDMASS_BOXES: List[Tuple[str, float, float, float, float]] = [
    ("new_zealand", -48.0, -33.5, 165.0, 179.9),
    ("new_zealand", -45.0, -43.0, -177.0, -176.0),  # Chatham Islands
    ("madagascar", -26.0, -11.5, 43.0, 51.0),
    ("sahul", -44.0, -11.0, 112.0, 154.0),  # Australia + Tasmania
    ("sahul", -11.0, 0.0, 130.0, 151.0),  # New Guinea, Aru, Cape York tip
    ("wallacea", -6.5, 4.5, 119.4, 129.9),  # Sulawesi, Moluccas, Sula, Sangihe/Talaud
    ("wallacea", -6.0, -1.0, 118.7, 119.4),  # west coast of Sulawesi
    ("wallacea", -11.0, -7.5, 115.7, 127.5),  # Lesser Sundas east of Bali
    ("wallacea", 4.5, 21.5, 119.9, 127.0),  # Philippines (Palawan excluded above)
    ("west_indies", 19.5, 23.4, -85.0, -74.0),  # Cuba
    ("west_indies", 17.3, 20.2, -78.5, -65.0),  # Hispaniola, Jamaica, Puerto Rico
    ("west_indies", 11.9, 18.8, -65.0, -59.0),  # Lesser Antilles
    ("west_indies", 20.8, 27.4, -79.4, -71.0),  # Bahamas, Turks and Caicos
    ("iceland", 63.0, 66.8, -25.0, -13.0),
    ("americas", 59.0, 84.0, -74.0, -10.0),  # Greenland
    ("americas", 51.0, 55.5, 172.0, 180.0),  # western Aleutians
    ("americas", 51.0, 55.5, -180.0, -169.0),
    ("americas", -60.0, 90.0, -169.0, -30.0),
]

LANDMASS_CLASSES = (
    "antarctica", "new_zealand", "madagascar", "sahul", "wallacea", "west_indies",
    "iceland", "americas", "afro_eurasia",
)


def landmass_of(lat: float, lon: float) -> str:
    """Coarse landmass class of a coordinate (see module docstring)."""
    if lat < -60.0:
        return "antarctica"
    lon = ((lon + 180.0) % 360.0) - 180.0 if not -180.0 <= lon <= 180.0 else lon
    for name, a, b, c, d in _LANDMASS_EXCLUDE:
        if a <= lat <= b and c <= lon <= d:
            return name
    for name, a, b, c, d in _LANDMASS_BOXES:
        if a <= lat <= b and c <= lon <= d:
            return name
    return "afro_eurasia"


# ---------------------------------------------------------------------------
# Name cleaning
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class ParsedName:
    genus: str
    epithet: str = ""
    infra: str = ""
    infra_marker: str = ""
    certain: bool = True

    @property
    def binomial(self) -> str:
        return f"{self.genus} {self.epithet}" if self.epithet else self.genus

    @property
    def trinomial_candidates(self) -> List[str]:
        if not (self.epithet and self.infra):
            return []
        base = self.binomial
        out = [f"{base} {self.infra}"]
        for marker in ([self.infra_marker] if self.infra_marker else []) + ["subsp.", "var."]:
            cand = f"{base} {marker} {self.infra}"
            if cand not in out:
                out.append(cand)
        return out


_UNCERTAIN_TOKENS = {
    "cf.", "cf", "aff.", "aff", "?", "ex", "gr.", "ex.", "informal", "s.l.", "sl", "s.lat.",
    "sensu", "lato", "nr.", "near", "group",
}
_DROP_TOKENS = {
    "sp.", "sp", "spp.", "spp", "indet.", "indet", "species", "undiff.", "undiff",
    "undifferentiated", "n.", "nov.", "nov", "gen.", "gen", "et", "type", "sp.nov.",
    "n.sp.", "subsp.indet.",
}
_INFRA_MARKERS = {"subsp.": "subsp.", "ssp.": "subsp.", "subsp": "subsp.", "var.": "var.", "var": "var."}
_EPITHET_RE = re.compile(r"^[a-z][a-z\-]+$")
_GENUS_RE = re.compile(r"^[A-Z][a-z]+$")


@functools.lru_cache(maxsize=None)
def parse_name(raw: str) -> Optional[ParsedName]:
    """Clean a source taxon name into genus / epithet / infraspecific epithet and an
    identification-certainty flag.

    Uncertain: ``cf.``, ``aff.``, ``?``, ``ex gr.``, ``sensu lato``, informal quotes,
    pollen ``-type`` names, and ``/`` alternatives (the first alternative is kept).
    ``n. sp.`` / ``sp. nov.`` are certain. ``sp.``/``indet.``/``undiff.`` reduce the
    name to its genus. Subgenera in parentheses, author strings and ``subg. X`` are
    removed. Returns None when no genus can be recovered.
    """
    if not raw:
        return None
    s = str(raw).strip()
    certain = True
    if "?" in s:
        certain = False
        s = s.replace("?", " ")
    if '"' in s or "“" in s or "”" in s:
        certain = False
        s = s.replace('"', " ").replace("“", " ").replace("”", " ")
    if "-type" in s.lower():
        certain = False
        s = re.sub(r"-type\b", "", s, flags=re.IGNORECASE)
    s = re.sub(r"\([^)]*\)", " ", s)  # subgenus / author in parentheses
    s = re.sub(r"\bsubg(?:en)?\.\s+\S+", " ", s)
    s = re.sub(r"\bsect\.\s+\S+", " ", s)
    if "/" in s:
        certain = False
        parts = []
        for tok in s.split():
            parts.append(tok.split("/")[0] if "/" in tok else tok)
        s = " ".join(parts)
    tokens = [t for t in s.replace(",", " ").split() if t]
    clean: List[str] = []
    infra_marker = ""
    i = 0
    while i < len(tokens):
        tok = tokens[i]
        low = tok.lower()
        if low in ("ex", "ex.") and i + 1 < len(tokens) and tokens[i + 1].lower().startswith("gr"):
            certain = False
            i += 2
            continue
        if low in _UNCERTAIN_TOKENS:
            certain = False
            i += 1
            continue
        if low in _INFRA_MARKERS:
            infra_marker = _INFRA_MARKERS[low]
            i += 1
            continue
        if low in _DROP_TOKENS or low.rstrip(".") in ("sp", "spp", "indet", "undiff"):
            i += 1
            continue
        clean.append(tok)
        i += 1
    if not clean:
        return None
    genus = clean[0]
    if genus.lower() in ("genus", "gen", "indet", "indet.", "unknown"):
        return None
    if not _GENUS_RE.match(genus):
        if re.match(r"^[a-z][a-z]+$", genus):
            genus = genus.capitalize()
        else:
            return None
    epithet = ""
    infra = ""
    if len(clean) >= 2 and _EPITHET_RE.match(clean[1]):
        epithet = clean[1]
        if len(clean) >= 3 and _EPITHET_RE.match(clean[2]):
            infra = clean[2]
    return ParsedName(genus=genus, epithet=epithet, infra=infra,
                      infra_marker=infra_marker if infra else "", certain=certain)


# ---------------------------------------------------------------------------
# Data files (aliases, exemptions, no-verdict clades)
# ---------------------------------------------------------------------------

def _read_data_tsv(path: Optional[str | Path],
                   expect_any: Sequence[str] = ()) -> List[Dict[str, str]]:
    """Rows of a '#'-commented, tab-separated data file with a header line.

    A UTF-8 byte-order mark (Excel "CSV UTF-8", Notepad) is tolerated. A comma- or
    semicolon-separated file (no tab in the header) raises ``ValueError`` instead of being read
    as one wide column; so does a header that has none of the ``expect_any`` column names."""
    if not path:
        return []
    p = Path(path)
    if not p.is_file():
        raise FileNotFoundError(f"plausibility data file not found: {p}")
    with open(p, encoding="utf-8-sig") as fh:
        lines = [ln for ln in fh if ln.strip() and not ln.lstrip().startswith("#")]
    if not lines:
        return []
    header = lines[0].rstrip("\r\n")
    if "\t" not in header and ("," in header or ";" in header):
        raise ValueError(f"{p.name}: the header line has no tab; this looks like a comma- or "
                         "semicolon-separated file. Save it as tab-separated text (TSV) or XLSX")
    if expect_any:
        cols = {c.strip() for c in header.split("\t")}
        if not cols & set(expect_any):
            raise ValueError(f"{p.name}: header {header!r} has none of the expected columns "
                             f"({', '.join(expect_any)}); is the file tab-separated with a header line?")
    reader = csv.DictReader(lines, delimiter="\t")
    out = []
    for row in reader:
        out.append({str(k).strip(): (v or "").strip() for k, v in row.items() if k is not None})
    return out


@dataclass(frozen=True)
class AliasRule:
    name: str
    alias_of: str  # target name, or "GENUS_ONLY"
    source: str = ""  # only records whose source starts with this (case-insensitive)
    outside_landmass: str = ""  # only records NOT located on this landmass class


def load_aliases(path: Optional[str | Path]) -> List[AliasRule]:
    rules = []
    for row in _read_data_tsv(path, ("name",)):
        name = row.get("name", "")
        target = row.get("alias_of", "")
        if not name or not target:
            continue
        rules.append(AliasRule(name=name, alias_of=target, source=row.get("source", ""),
                               outside_landmass=row.get("outside_landmass", "")))
    return rules


def load_name_list(path: Optional[str | Path]) -> List[str]:
    """Names from a never-implausible / clade data file (``name`` column)."""
    return [r["name"] for r in _read_data_tsv(path, ("name",)) if r.get("name")]


def load_captive_prone(path: Optional[str | Path]) -> Dict[str, str]:
    """{taxon: reason} from a captive/cultivated-prone list (columns ``taxon`` -- ``name``
    is accepted too --, ``rank``, ``reason``, optional ``note``). Every entry needs a reason."""
    out: Dict[str, str] = {}
    for r in _read_data_tsv(path, ("taxon", "name")):
        name = r.get("taxon", "") or r.get("name", "")
        if not name:
            continue
        reason = r.get("reason", "")
        if not reason:
            raise ValueError(f"captive_prone: entry {name!r} has no reason")
        out[name] = reason
    return out


NEVER_CLASSES = ("domesticate", "crop", "introduced", "wild_or_human")
# Classes whose fossil / pollen support rows are capped to neutral (see merge_tables).
FOSSIL_CAPPED_CLASSES = frozenset({"domesticate", "crop", "introduced"})
_REASON_TO_CLASS = {"domesticate": "domesticate", "crop": "crop", "commensal": "introduced",
                    "introduced": "introduced", "human": "wild_or_human"}


def load_never_classes(path: Optional[str | Path]) -> Dict[str, str]:
    """{name: class} from a never-implausible file. The optional ``class`` column
    (domesticate | crop | introduced | wild_or_human) decides whether fossil support rows
    are capped; when blank or absent it is derived from ``reason`` (domesticate, crop,
    commensal -> introduced, human -> wild_or_human; anything else -> wild_or_human, so a
    file without the column keeps the earlier fossil behaviour for unknown reasons)."""
    out: Dict[str, str] = {}
    for r in _read_data_tsv(path, ("name",)):
        name = r.get("name", "")
        if not name:
            continue
        cls = r.get("class", "").lower()
        if not cls:
            cls = _REASON_TO_CLASS.get(r.get("reason", "").lower(), "wild_or_human")
        if cls not in NEVER_CLASSES:
            raise ValueError(f"never_implausible: bad class {cls!r} for {name!r} "
                             f"(expected one of {', '.join(NEVER_CLASSES)})")
        out[name] = cls
    return out


def default_plausible_taxa_path() -> Path:
    return _data_dir() / "plausibility" / "plausible_taxa.tsv"


def parse_plausible_spec(spec: str) -> Tuple[str, Optional[float]]:
    """'Zea mays' -> ('Zea mays', None); 'Zea mays:1.5' -> ('Zea mays', 1.5) (plausible
    from 1.5 ka BP onwards, i.e. in samples no older than 1.5 ka). 'taxid:4577' and
    'taxid:4577:7' (prefix case-insensitive, normalised to lower case) address a taxon by NCBI
    taxid.

    Names may contain ':' (``E. coli O157:H7``): the text is split at its LAST ':' only when
    the tail parses as a number; otherwise the whole string is the name (so ``Zea mays:abc`` is
    a name that will match nothing: Fillet warns about declarations that match no taxon). A numeric tail that is not a finite number >= 0 (``Zea mays:-3``,
    ``Zea mays:nan``) and an empty tail (``Zea mays:``) raise ``ValueError``."""
    text = (spec or "").strip()
    if text[:6].lower() == "taxid:":
        text = "taxid:" + text[6:].strip()
        name, sep, ka = text[6:].rpartition(":")
        if not sep:
            return text, None  # 'taxid:4577' -- no age part
        return "taxid:" + name.strip(), _check_from_ka(ka, f"--plausible-taxon {text!r}")
    name, sep, ka = text.rpartition(":")
    if not sep:
        return text, None
    tail = ka.strip()
    if tail and not _looks_numeric(tail):
        log.warning("--plausible-taxon %r: %r after the last ':' is not a number, so the whole "
                    "text is treated as a taxon name (give the age as ka BP, e.g. 'Zea mays:1.5')",
                    text, tail)
        return text, None  # the ':' is part of the name
    return name.strip(), _check_from_ka(ka, f"--plausible-taxon {text!r}")


def _looks_numeric(s: str) -> bool:
    try:
        float(s)
        return True
    except ValueError:
        return False


def _check_from_ka(cell: Any, what: str) -> float:
    """float(cell) that must be finite and >= 0 (ka BP), else ``ValueError``."""
    try:
        val = float(str(cell).strip())
    except ValueError:
        raise ValueError(f"{what}: plausible-from age {cell!r} is not a number "
                         "(expected ka BP, e.g. 'Zea mays:1.5')") from None
    if not math.isfinite(val) or val < 0:
        raise ValueError(f"{what}: plausible-from age {cell!r} must be a finite number >= 0 ka BP")
    return val


def _read_xlsx_rows(path: Path) -> List[Dict[str, str]]:
    """Rows of the first worksheet of an .xlsx (header row, all cells as stripped text).
    openpyxl is an optional extra (``pip install fillet[xlsx]``). A corrupt or mis-named file
    raises ``ValueError`` naming it."""
    try:
        return _read_xlsx_rows_impl(path)
    except (RuntimeError, ValueError, FileNotFoundError):
        raise
    except Exception as exc:  # BadZipFile, InvalidFileException, KeyError, ...
        raise ValueError(
            f"{path.name}: could not be read as .xlsx ({type(exc).__name__}: {exc}); "
            "re-save it as a real Excel workbook or as TSV") from exc


def _read_xlsx_rows_impl(path: Path) -> List[Dict[str, str]]:
    try:
        from openpyxl import load_workbook
    except ImportError as exc:  # pragma: no cover - depends on the environment
        raise RuntimeError(
            f"reading {path.name} needs openpyxl (pip install 'fillet[xlsx]'); "
            "or save the sheet as TSV") from exc
    wb = load_workbook(path, read_only=True, data_only=True)
    ws = wb["review"] if "review" in wb.sheetnames else wb.worksheets[0]
    it = ws.iter_rows(values_only=True)
    header = [str(c).strip() if c is not None else "" for c in next(it, ())]
    out: List[Dict[str, str]] = []
    for vals in it:
        row = {}
        for h, v in zip(header, vals):
            if not h:
                continue
            if v is None:
                s = ""
            elif isinstance(v, float) and v.is_integer() and h == "taxid":
                s = str(int(v))
            else:
                s = str(v).strip()
            row[h] = s
        if any(row.values()):
            out.append(row)
    wb.close()
    return out


def load_plausible_taxa(path: Optional[str | Path]) -> Dict[str, Optional[float]]:
    """{name: plausible_from_ka_BP or None} from the researcher-editable plausible-taxa
    file (columns ``name``, optional ``plausible_from_ka_BP``; blank = always plausible).

    Also accepts a ``plausibility_review`` sheet (TSV or .xlsx; columns ``taxon``,
    ``taxid``, ``researcher_decision``, ``plausible_from_ka_BP``, ...): only rows with
    ``researcher_decision == support`` are applied (by ``taxid`` -- key ``taxid:<id>`` --
    when present, else by taxon name); blank / ``neutral`` rows are ignored.
    ``researcher_decision == penalise`` is recognised but not supported in this version and
    raises ``ValueError`` (Fillet does not down-rank ambiguous taxa on a researcher's say-so
    yet); any other decision is an error too."""
    out: Dict[str, Optional[float]] = {}
    if not path:
        return out
    p = Path(path)
    if p.suffix.lower() == ".xlsx":
        if not p.is_file():
            raise FileNotFoundError(f"plausibility data file not found: {p}")
        rows = _read_xlsx_rows(p)
    else:
        rows = _read_data_tsv(p, ("name", "taxon", "taxid"))
    state: Dict[str, Tuple[str, Optional[float]]] = {}  # key -> (decision, from_ka), for conflicts
    # lower-cased name -> (decision, from_ka): a taxid-keyed row and a name-keyed row for the
    # same taxon name must agree too.
    by_name: Dict[str, List[Tuple[bool, Tuple[str, Optional[float]]]]] = {}
    for r in rows:
        sheet = "researcher_decision" in r
        name = r.get("name", "") or r.get("taxon", "")
        key = name
        decision = "support"
        if sheet:
            decision = r.get("researcher_decision", "").strip().lower()
            if decision == "":
                continue
            if decision == "penalise":
                raise ValueError(
                    f"plausible_taxa: researcher_decision=penalise for {name!r} is recognised "
                    "but not supported in this version (only 'support' or 'neutral'/blank); "
                    "remove or change that row")
            if decision not in ("support", "neutral"):
                raise ValueError(f"plausible_taxa: bad researcher_decision {r.get('researcher_decision')!r} "
                                 f"for {name!r} (expected support, neutral or blank)")
            taxid = r.get("taxid", "").strip()
            if taxid.endswith(".0"):
                taxid = taxid[:-2]
            if taxid:
                key = f"taxid:{taxid}"
        if not key:
            continue
        cell = r.get("plausible_from_ka_BP", "").strip()
        from_ka = _check_from_ka(cell, f"plausible_taxa: plausible_from_ka_BP of {name or key!r}") if cell else None
        if decision == "neutral":
            from_ka = None
        prev = state.get(key)
        if prev is not None and prev != (decision, from_ka):
            raise ValueError(
                f"plausible_taxa: conflicting rows for {name or key!r} "
                f"({prev[0]} / {prev[1]} vs {decision} / {from_ka}); keep one row per taxon")
        state[key] = (decision, from_ka)
        if sheet and name:
            by_taxid = key.startswith("taxid:")
            for nprev_taxid, nprev in by_name.get(name.lower(), []):
                # two taxid-keyed rows with one name are homonyms: not a conflict
                if (not by_taxid or not nprev_taxid) and nprev != (decision, from_ka):
                    raise ValueError(
                        f"plausible_taxa: conflicting rows for {name!r} (one keyed by taxid, one by "
                        f"name: {nprev[0]} / {nprev[1]} vs {decision} / {from_ka}); "
                        "keep one row per taxon")
            by_name.setdefault(name.lower(), []).append((by_taxid, (decision, from_ka)))
        if decision == "support":
            out[key] = from_ka
    return out


def validate_researcher_inputs(
    plausible_taxa_path: Optional[str | Path] = None,
    plausible_taxa_extra: Sequence[str] = (),
    captive_prone_path: Optional[str | Path] = None,
    never_implausible_path: Optional[str | Path] = None,
) -> None:
    """Check every researcher-supplied plausibility input up front (each is still re-read for each
    table build), so a bad file or spec stops a
    command up front instead of failing (or being silently skipped) per sample. Raises
    ``ValueError`` (message ready to print), with unreadable / missing files and encoding
    problems converted to ``ValueError`` as well."""
    try:
        load_plausible_taxa(plausible_taxa_path)
        for spec in plausible_taxa_extra or ():
            parse_plausible_spec(spec)
        if captive_prone_path:
            load_captive_prone(captive_prone_path)
        if never_implausible_path:
            load_never_classes(never_implausible_path)
            load_name_list(never_implausible_path)
    except UnicodeDecodeError as exc:
        raise ValueError(f"a plausibility input file is not valid UTF-8 text ({exc}); "
                         "save it as UTF-8 TSV") from exc
    except ValueError:
        raise
    except (OSError, RuntimeError) as exc:
        raise ValueError(str(exc) or type(exc).__name__) from exc


def load_clade_reasons(path: Optional[str | Path]) -> Dict[str, str]:
    """{clade name: reason} from the no-verdict clade file."""
    return {r["name"]: r.get("reason", "") for r in _read_data_tsv(path, ("name",)) if r.get("name")}


# ---------------------------------------------------------------------------
# Taxonomy-backed name index
# ---------------------------------------------------------------------------

_SYNONYM_CLASSES = {"synonym", "genbank synonym", "equivalent name", "misspelling",
                    "genbank anamorph", "anamorph", "teleomorph"}
_INFRA_RANKS = {"subspecies", "varietas", "forma", "forma specialis", "strain", "isolate",
                "serotype", "biotype", "morph", "pathogroup", "serogroup", "genotype"}
_GENUS_LEVEL_RANKS = {"genus", "subgenus", "section", "subsection", "series",
                      "species group", "species subgroup"}

# (eco-group, lineage anchor names) checked in order.
_ECO_GROUP_ANCHORS: List[Tuple[str, Tuple[str, ...]]] = [
    ("mammals", ("Mammalia",)),
    ("birds", ("Aves",)),
    ("fish", ("Actinopterygii", "Chondrichthyes", "Dipnoi", "Coelacanthimorpha")),
    ("amphibians", ("Amphibia",)),
    ("insects", ("Insecta",)),
    ("reptiles", ("Sauropsida",)),
    ("plants", ("Viridiplantae",)),
    ("fungi", ("Fungi",)),
]
VERDICT_GROUPS = tuple(g for g, _ in _ECO_GROUP_ANCHORS)

# taxa_groups keywords -> lineage anchor names a row's taxon must carry.
_GROUP_KEYWORD_ANCHORS: Dict[str, Tuple[str, ...]] = {
    "animals": ("Metazoa",), "animalia": ("Metazoa",),
    "plants": ("Viridiplantae",), "plantae": ("Viridiplantae",),
    "fungi": ("Fungi",),
    "mammals": ("Mammalia",), "mammalia": ("Mammalia",),
    "birds": ("Aves",), "aves": ("Aves",),
    "fish": ("Actinopterygii", "Chondrichthyes", "Dipnoi", "Coelacanthimorpha"),
    "actinopterygii": ("Actinopterygii",),
    "amphibians": ("Amphibia",), "amphibia": ("Amphibia",),
    "insects": ("Insecta",), "insecta": ("Insecta",),
    "vertebrates": ("Vertebrata",), "vertebrata": ("Vertebrata",),
    "reptiles": ("Sauropsida",), "reptilia": ("Sauropsida",),
}
_KINGDOM_LABELS = {"Metazoa": "Animalia", "Viridiplantae": "Plantae", "Fungi": "Fungi"}

# Source-implied lineage hints used to choose between homonyms (and to reject a name
# that resolves into an unrelated kingdom). Matched by source prefix.
_SOURCE_HINTS: List[Tuple[str, str]] = [
    ("PHYLACINE", "Mammalia"),
    ("MEGA14C", "Metazoa"),
    ("FosSahul", "Chordata"),
    ("Neotoma:FAUNMAP", "Chordata"),
    ("Neotoma:Faunal Isotope", "Chordata"),
    ("Neotoma:Alaskan Archaeofaunas", "Chordata"),
    ("Neotoma:PaleoVertebrates", "Chordata"),
    ("Neotoma:NDSU Insect", "Insecta"),
]


def source_hint(source: str) -> str:
    for prefix, hint in _SOURCE_HINTS:
        if source.startswith(prefix):
            return hint
    return ""


class NameIndex:
    """Scientific-name and synonym lookup over a :class:`fillet.taxonomy.Taxonomy`.

    Unlike ``Taxonomy.name_to_taxid`` this returns ALL candidates (so homonyms can be
    disambiguated by a lineage hint) and never consults common names. Synonyms come
    from names.dmp classes synonym / genbank synonym / equivalent name / misspelling.
    """

    def __init__(self, taxonomy: Any, synonyms: Optional[Mapping[str, Set[str]]] = None):
        self.taxonomy = taxonomy
        sci: Dict[str, Set[str]] = defaultdict(set)
        for taxid, taxon in taxonomy.taxa.items():
            if taxon.name and taxon.name != taxid:
                sci[taxon.name.lower()].add(taxid)
        self._sci = dict(sci)
        self._syn: Dict[str, Set[str]] = {k: set(v) for k, v in (synonyms or {}).items()}
        self._lineage_names: Dict[str, Tuple[str, ...]] = {}
        self._children_species: Dict[str, List[str]] = {}

    @classmethod
    def from_names_dmp(cls, taxonomy: Any, names_dmp: Optional[str | Path]) -> "NameIndex":
        synonyms: Dict[str, Set[str]] = defaultdict(set)
        if names_dmp and Path(names_dmp).is_file():
            with open(names_dmp, encoding="utf-8", errors="replace") as fh:
                for line in fh:
                    parts = [p.strip() for p in line.split("|")]
                    if len(parts) < 4 or parts[3] not in _SYNONYM_CLASSES:
                        continue
                    if parts[0] in taxonomy.taxa:
                        synonyms[parts[1].lower()].add(parts[0])
        return cls(taxonomy, synonyms)

    def lineage_names(self, taxid: str) -> Tuple[str, ...]:
        hit = self._lineage_names.get(taxid)
        if hit is None:
            hit = tuple(self.taxonomy.name(t) for t in self.taxonomy.lineage(taxid))
            self._lineage_names[taxid] = hit
        return hit

    def sci(self, name: str) -> Set[str]:
        return self._sci.get(name.lower(), set())

    def syn(self, name: str) -> Set[str]:
        return self._syn.get(name.lower(), set())

    def species_in_genus(self, genus_taxid: str) -> List[str]:
        hit = self._children_species.get(genus_taxid)
        if hit is None:
            hit = sorted(t for t in self.taxonomy.descendants(genus_taxid)
                         if self.taxonomy.rank(t) == "species")
            self._children_species[genus_taxid] = hit
        return hit


@dataclass(frozen=True)
class TaxonRef:
    """A resolved taxon. ``key`` is the NCBI taxid in taxonomy mode, else the name."""
    key: str
    name: str
    rank: str  # "species" | "infraspecific" | "genus"
    species_key: str = ""
    genus_key: str = ""
    genus_name: str = ""
    taxid: str = ""


def _ortho_variants(epithet: str) -> List[str]:
    """Latin spelling variants (-i/-ii, -us/-a/-um, -ensis/-iensis)."""
    out: Set[str] = set()
    if epithet.endswith("ii"):
        out.add(epithet[:-1])
    elif epithet.endswith("i"):
        out.add(epithet + "i")
    for a in ("us", "a", "um"):
        if epithet.endswith(a):
            stem = epithet[: -len(a)]
            out.update(stem + b for b in ("us", "a", "um") if b != a)
    if epithet.endswith("iensis"):
        out.add(epithet[:-6] + "ensis")
    elif epithet.endswith("ensis"):
        out.add(epithet[:-5] + "iensis")
    out.discard(epithet)
    return sorted(out)


class NameResolver:
    """Resolve source names to :class:`TaxonRef` (see module docstring for the order).

    Every outcome is counted in ``self.log`` ({status: Counter(raw name)}) so the
    provenance bundle can list unresolved / rejected names.
    """

    def __init__(self, index: Optional[NameIndex] = None, aliases: Sequence[AliasRule] = ()):
        self.index = index
        self.aliases = list(aliases)
        self._plain_alias = {a.name.lower(): a.alias_of for a in self.aliases
                             if not a.source and not a.outside_landmass and a.alias_of != "GENUS_ONLY"}
        self._conditional = [a for a in self.aliases if a.source or a.outside_landmass or a.alias_of == "GENUS_ONLY"]
        self._cache: Dict[Tuple[str, str], Optional[TaxonRef]] = {}
        self._via_cache: Dict[Tuple[str, str], str] = {}
        self._ref_cache: Dict[str, TaxonRef] = {}
        self._last_via = "name"
        # How the last resolve() call found its taxon: "name" (scientific name, genus
        # fallback, curated alias rule), "synonym" (names.dmp synonym), "alias" (plain
        # curated alias) or "orthographic"; "" when it was dropped.
        self.last_via = ""
        self.log: Dict[str, Counter] = defaultdict(Counter)

    # -- taxonomy helpers ---------------------------------------------------
    def _ref_for_taxid(self, taxid: str) -> Optional[TaxonRef]:
        hit = self._ref_cache.get(taxid)
        if hit is not None:
            return hit
        tax = self.index.taxonomy
        rank = tax.rank(taxid)
        lineage = tax.lineage(taxid)
        genus_tid = next((t for t in reversed(lineage) if tax.rank(t) == "genus"), "")
        if rank == "species":
            ref = TaxonRef(taxid, tax.name(taxid), "species", taxid, genus_tid,
                           tax.name(genus_tid) if genus_tid else "", taxid)
        elif rank in _INFRA_RANKS or (rank == "no rank" and any(tax.rank(t) == "species" for t in lineage[:-1])):
            sp_tid = next((t for t in reversed(lineage[:-1]) if tax.rank(t) == "species"), "")
            if not sp_tid:
                return None
            ref = TaxonRef(taxid, tax.name(taxid), "infraspecific", sp_tid, genus_tid,
                           tax.name(genus_tid) if genus_tid else "", taxid)
        elif rank in _GENUS_LEVEL_RANKS:
            if not genus_tid:
                return None
            ref = TaxonRef(genus_tid, tax.name(genus_tid), "genus", "", genus_tid,
                           tax.name(genus_tid), genus_tid)
        else:
            return None
        self._ref_cache[taxid] = ref
        return ref

    def _pick(self, candidates: Set[str], hint: str, raw: str) -> Optional[str]:
        if not candidates:
            return None
        cands = sorted(candidates)
        if hint:
            hint_ok = self.index.sci(hint)
            if hint_ok:
                kept = [c for c in cands if hint in self.index.lineage_names(c)]
                if not kept:
                    self.log["lineage_rejected"][raw] += 1
                    return None
                cands = kept
        if len(cands) > 1:
            picked = self._tie_break(cands)
            if picked is None:
                self.log["ambiguous"][raw] += 1
                return None
            self.log["homonym_tie_break"][raw] += 1
            return picked
        return cands[0]

    def _tie_break(self, cands: Sequence[str]) -> Optional[str]:
        """Choose among several NCBI nodes sharing one name, or None (ambiguous).

        1. All candidates resolve to the same taxon key (e.g. genus Chironomus and its
           own nominotypical subgenus Chironomus both resolve to the genus): that taxon.
        2. Otherwise exactly one candidate of rank genus or species (the ranks source
           records use) among others of genus-level sub-ranks (subgenus, section,
           subsection, series, species group/subgroup): that one. A name in a fossil or
           occurrence record denotes a genus or species far more often than a botanical
           section or a zoological subgenus.
        Anything else stays ambiguous and is dropped (logged)."""
        refs = {c: self._ref_for_taxid(c) for c in cands}
        keys = {r.key for r in refs.values() if r is not None}
        if len(keys) == 1 and all(r is not None for r in refs.values()):
            key = next(iter(keys))
            return key if key in refs else sorted(cands)[0]
        tax = self.index.taxonomy
        primary = [c for c in cands if tax.rank(c) in ("genus", "species")]
        others_minor = all(tax.rank(c) in _GENUS_LEVEL_RANKS - {"genus"} for c in cands if c not in primary)
        if len(primary) == 1 and others_minor:
            return primary[0]
        return None

    def _lookup(self, name: str, hint: str, raw: str) -> Tuple[Optional[TaxonRef], str]:
        """(taxon, status) with status 'ok', 'above_genus' or 'none'. Sets
        ``self._last_via`` to 'synonym' when the hit came from a names.dmp synonym."""
        for finder in (self.index.sci, self.index.syn):
            tid = self._pick(finder(name), hint, raw)
            if tid:
                ref = self._ref_for_taxid(tid)
                if ref is not None:
                    self._last_via = "synonym" if finder == self.index.syn else "name"
                return (ref, "ok") if ref is not None else (None, "above_genus")
        return None, "none"

    # -- public -------------------------------------------------------------
    def resolve(
        self, raw: str, source: str = "", lat: Optional[float] = None,
        lon: Optional[float] = None, hint: str = "",
    ) -> Tuple[Optional[TaxonRef], bool]:
        """(taxon, certain) for one record; taxon None when the record is dropped."""
        parsed = parse_name(raw)
        if parsed is None:
            self.log["unparseable"][raw] += 1
            return None, False
        certain = parsed.certain
        for rule in self._conditional:
            if rule.name.lower() != parsed.binomial.lower():
                continue
            if rule.source and not source.lower().startswith(rule.source.lower()):
                continue
            # A landmass-conditional rule only applies to records with a known location.
            if rule.outside_landmass and (lat is None or lon is None
                                          or landmass_of(lat, lon) == rule.outside_landmass):
                continue
            if rule.alias_of == "GENUS_ONLY":
                parsed = ParsedName(genus=parsed.genus, certain=parsed.certain)
                self.log["alias_genus_only"][raw] += 1
            else:
                alt = parse_name(rule.alias_of)
                if alt is not None:
                    parsed = ParsedName(alt.genus, alt.epithet, alt.infra, alt.infra_marker, certain)
            break
        hint = hint or source_hint(source)
        cache_key = (f"{parsed.genus}|{parsed.epithet}|{parsed.infra}|{parsed.infra_marker}", hint)
        if cache_key in self._cache:
            ref = self._cache[cache_key]
        else:
            self._last_via = "name"
            ref = self._resolve_parsed(parsed, hint, raw)
            self._cache[cache_key] = ref
            self._via_cache[cache_key] = self._last_via
        self.last_via = self._via_cache.get(cache_key, "name") if ref is not None else ""
        if ref is None:
            return None, False
        return ref, certain

    def _resolve_parsed(self, parsed: ParsedName, hint: str, raw: str) -> Optional[TaxonRef]:
        if self.index is None:
            return self._resolve_by_name(parsed)
        for cand in parsed.trinomial_candidates:
            ref, _st = self._lookup(cand, hint, raw)
            if ref is not None:
                return ref
        name = parsed.binomial
        ref, status = self._lookup(name, hint, raw)
        if ref is not None:
            return ref
        alias = self._plain_alias.get(name.lower())
        if alias:
            ref, _st = self._lookup(alias, hint, raw)
            if ref is not None:
                self.log["alias"][raw] += 1
                self._last_via = "alias"
                return ref
        if not parsed.epithet:
            self.log["above_genus" if status == "above_genus" else "unresolved"][raw] += 1
            return None
        genus_ref, g_status = self._lookup(parsed.genus, hint, raw)
        if genus_ref is None or genus_ref.rank != "genus":
            self.log["above_genus" if g_status == "above_genus" else "unresolved"][raw] += 1
            return None
        variants = set(_ortho_variants(parsed.epithet))
        if variants:
            matches = [t for t in self.index.species_in_genus(genus_ref.genus_key)
                       if len(self.index.taxonomy.name(t).split(" ")) == 2
                       and self.index.taxonomy.name(t).split(" ")[1] in variants]
            if len(matches) == 1:
                self.log["orthographic"][raw] += 1
                self._last_via = "orthographic"
                return self._ref_for_taxid(matches[0])
        self.log["genus_only"][raw] += 1
        return genus_ref

    def _resolve_by_name(self, parsed: ParsedName) -> Optional[TaxonRef]:
        name = parsed.binomial
        alias = self._plain_alias.get(name.lower())
        if alias:
            alt = parse_name(alias)
            if alt is not None:
                parsed = alt
                name = alt.binomial
        if parsed.epithet:
            if parsed.infra:
                tri = f"{name} {parsed.infra}"
                return TaxonRef(tri, tri, "infraspecific", name, parsed.genus, parsed.genus)
            return TaxonRef(name, name, "species", name, parsed.genus, parsed.genus)
        return TaxonRef(parsed.genus, parsed.genus, "genus", "", parsed.genus, parsed.genus)

    def unresolved_report(self) -> List[Tuple[str, str, int]]:
        rows = []
        for status in sorted(self.log):
            for raw, n in sorted(self.log[status].items()):
                rows.append((status, raw, n))
        return rows


# ---------------------------------------------------------------------------
# Evidence pool
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class PalaeoPoint:
    key: str
    lat: float
    lon: float
    extent: Optional[Tuple[float, float, float, float]] = None
    unc_km: float = 0.0
    age_min: Optional[float] = None
    age_max: Optional[float] = None
    certain: bool = True
    source: str = ""
    pollen: bool = False

    def sort_key(self) -> Tuple:
        return (self.key, self.source, round(self.lat, 6), round(self.lon, 6),
                self.extent or (), self.unc_km, -1.0 if self.age_min is None else self.age_min,
                -1.0 if self.age_max is None else self.age_max, self.certain, self.pollen)


@dataclass
class RawRecord:
    """Source-neutral input record for :meth:`EvidencePool.add`."""
    name: str
    source: str
    lat: Optional[float] = None
    lon: Optional[float] = None
    extent: Optional[Tuple[float, float, float, float]] = None
    unc_km: float = 0.0
    age_min: Optional[float] = None
    age_max: Optional[float] = None
    hint: str = ""
    evidence_basis: str = EVIDENCE_LOCAL  # EVIDENCE_LOCAL or EVIDENCE_POLLEN


class EvidencePool:
    """Resolved points grouped by taxon key.

    Points of the same taxon, location, uncertainty, certainty and source are collapsed
    to one point carrying the youngest minimum age and the oldest maximum age; every
    rule in :func:`classify_points` depends only on those, so the collapse is lossless
    for the verdicts.
    """

    def __init__(self, resolver: NameResolver):
        self.resolver = resolver
        self.taxa: Dict[str, TaxonRef] = {}
        self._points: Dict[Tuple, List[Optional[float]]] = {}
        self.n_input = 0
        self.n_dropped = 0
        self.source_counts: Counter = Counter()

    def add(self, rec: RawRecord) -> bool:
        self.n_input += 1
        if rec.extent is not None:
            lat_min, lat_max, lon_min, lon_max = rec.extent
            lat = (lat_min + lat_max) / 2.0
            lon = (lon_min + lon_max) / 2.0
        else:
            if rec.lat is None or rec.lon is None:
                self.n_dropped += 1
                return False
            lat, lon = float(rec.lat), float(rec.lon)
        if not (-90.0 <= lat <= 90.0 and -180.0 <= lon <= 180.0):
            self.n_dropped += 1
            return False
        ref, certain = self.resolver.resolve(rec.name, rec.source, lat, lon, rec.hint)
        if ref is None:
            self.n_dropped += 1
            return False
        self.taxa.setdefault(ref.key, ref)
        syn_name = rec.name.strip() if self.resolver.last_via == "synonym" else ""
        k = (ref.key, round(lat, 4), round(lon, 4), rec.extent, round(float(rec.unc_km or 0.0), 1),
             bool(certain), rec.source, syn_name, rec.evidence_basis == EVIDENCE_POLLEN)
        prev = self._points.get(k)
        a_min = rec.age_min
        a_max = rec.age_max
        if prev is None:
            self._points[k] = [a_min, a_max, lat, lon]
        else:
            if prev[0] is not None and (a_min is None or a_min < prev[0]):
                prev[0] = a_min
            if a_max is not None and (prev[1] is None or a_max > prev[1]):
                prev[1] = a_max
        self.source_counts[rec.source] += 1
        return True

    def points_by_key(self) -> Dict[str, List[PalaeoPoint]]:
        """Collapsed points per taxon key.

        Synonym re-keying safeguard: a record that reached its taxon only through a
        names.dmp synonym and lies on a landmass where none of the taxon's records under
        its accepted name (points or presence extents) occur is a likely cross-continent
        re-keying (an old name used for a different, regional species, e.g. a Beringian
        ground squirrel published under an Asian species name). Such records are kept as
        uncertain identifications -- they still block a verdict but give at most broad
        support -- and are counted in ``resolver.log['synonym_cross_landmass']``.
        """
        accepted_lm: Dict[str, Set[str]] = defaultdict(set)
        for k, (_a_min, _a_max, lat, lon) in self._points.items():
            if not k[7]:
                accepted_lm[k[0]].add(landmass_of(lat, lon))
        out: Dict[str, List[PalaeoPoint]] = defaultdict(list)
        merged: Dict[Tuple, List[Optional[float]]] = {}
        for k, (a_min, a_max, lat, lon) in self._points.items():
            key, rlat, rlon, extent, unc, certain, source, syn_name, pollen = k
            if syn_name and certain and accepted_lm.get(key) \
                    and landmass_of(lat, lon) not in accepted_lm[key]:
                certain = False
                self.resolver.log["synonym_cross_landmass"][syn_name] += 1
            mk = (key, rlat, rlon, extent, unc, certain, source, pollen)
            prev = merged.get(mk)
            if prev is None:
                merged[mk] = [a_min, a_max, lat, lon]
            else:
                if prev[0] is not None and (a_min is None or a_min < prev[0]):
                    prev[0] = a_min
                if a_max is not None and (prev[1] is None or a_max > prev[1]):
                    prev[1] = a_max
        for mk, (a_min, a_max, lat, lon) in merged.items():
            key, _rlat, _rlon, extent, unc, certain, source, pollen = mk
            out[key].append(PalaeoPoint(key=key, lat=lat, lon=lon, extent=extent, unc_km=unc,
                                        age_min=a_min, age_max=a_max, certain=certain,
                                        source=source, pollen=pollen))
        for key in out:
            out[key].sort(key=PalaeoPoint.sort_key)
        return dict(out)

    def __len__(self) -> int:
        return len(self._points)


_MAX_EXTENT_LON_SPAN_DEG = 90.0
_MAX_EXTENT_LAT_SPAN_DEG = 60.0


def builtin_raw_records(db_path: str | Path) -> List[RawRecord]:
    """Every row of the bundled palaeo database as :class:`RawRecord`. Presence extents
    wider than 90 degrees of longitude or 60 of latitude are dropped (they cannot place
    a taxon anywhere useful)."""
    from .palaeo_db import read_builtin_palaeo_db, warn_builtin_db_missing

    warn_builtin_db_missing(db_path)     # W97: loud (once per run), still degrades to no palaeo records
    out: List[RawRecord] = []
    for rec in read_builtin_palaeo_db(db_path):
        extent = None
        if None not in (rec.lat_min, rec.lat_max, rec.lon_min, rec.lon_max):
            if (rec.lon_max - rec.lon_min) >= _MAX_EXTENT_LON_SPAN_DEG or \
                    (rec.lat_max - rec.lat_min) >= _MAX_EXTENT_LAT_SPAN_DEG:
                continue
            extent = (float(rec.lat_min), float(rec.lat_max), float(rec.lon_min), float(rec.lon_max))
        out.append(RawRecord(
            name=rec.taxon_name, source=rec.source, lat=rec.lat, lon=rec.lon, extent=extent,
            age_min=rec.age_min_ybp, age_max=rec.age_max_ybp,
        ))
    return out


def builtin_db_identity(db_path: Optional[str | Path]) -> str:
    """Stable identity of a bundled DB file: its manifest build_id when a
    ``fillet_manifest.json`` sits next to it, else size + mtime."""
    if not db_path:
        return ""
    p = Path(db_path)
    if not p.is_file():
        return "missing"
    manifest = p.parent / "fillet_manifest.json"
    if manifest.is_file():
        try:
            build_id = json.loads(manifest.read_text(encoding="utf-8")).get("build_id")
            if build_id:
                return f"{build_id}:{p.stat().st_size}"
        except (OSError, ValueError):
            pass
    st = p.stat()
    return f"{st.st_size}:{int(st.st_mtime)}"


# ---------------------------------------------------------------------------
# Parameters and site
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class GeoParams:
    r1_floor_km: float = 300.0
    r2_floor_km: float = 750.0
    r2_factor: float = 2.5
    r3_factor: float = 7.0
    r3_floor_km: float = 1500.0
    r3_cap_km: float = 2500.0
    window_min_ka: float = 15.0
    far_envelope_factor: float = 3.0
    far_envelope_min_ka: float = 100.0
    cell_deg: float = 0.5
    min_far_cells: float = 8.0
    min_far_cells_plants: float = 15.0
    min_far_cells_birds: float = 15.0
    bird_distance_factor: float = 2.0
    coverage_min_cells: int = 25
    coverage_retry_factor: float = 2.0
    coverage_retry_min_fraction: float = 0.5
    coverage_sectors: int = 8
    coverage_sector_min_ratio: float = 0.25
    coverage_balanced_fraction: float = 0.75
    ectotherm_groups: Tuple[str, ...] = ("amphibians", "reptiles", "fish", "insects")
    retry_excluded_groups: Tuple[str, ...] = ("plants",)
    volant_clades: Tuple[str, ...] = ("Chiroptera",)
    # Flightless bird orders: bird rules for verdicts still apply, but they are not
    # treated as flying migrants/vagrants in the fossil-vs-observation conflict rule.
    flightless_bird_clades: Tuple[str, ...] = (
        "Sphenisciformes", "Struthioniformes", "Rheiformes", "Casuariiformes",
        "Apterygiformes", "Dinornithiformes")
    genus_verdict_requires_all_species: bool = True
    gbif_override_min_occurrences: int = 3
    gbif_conflict_policy: str = "neutral"
    gbif_support_min_occurrences: int = 3
    # Per-group overrides of gbif_support_min_occurrences (see gbif_support_group). The
    # stray / escape / captive mechanism the global minimum guards against is an animal
    # and garden-plant phenomenon; fungi, algae, protists and microbes are recorded by few
    # specialists, so a single observation is already informative.
    gbif_support_min_occurrences_groups: Tuple[Tuple[str, int], ...] = DEFAULT_GBIF_MIN_OBS_GROUPS
    # Pollen and spores are a regional, wind-dispersed signal: most taxa have source areas
    # of tens to a few hundred km, wind-pollinated trees larger, and long-distance grains
    # reach far beyond the range. For support tiers a pollen/spore record's distance is
    # multiplied by pollen_distance_factor, and pollen alone gives at most pollen_max_tier.
    # Blocking and far-cell evidence use the true distance.
    pollen_distance_factor: float = 2.5
    pollen_max_tier: str = "nearby"
    implausible_weight: float = 0.50
    native_weight: float = 1.25
    nearby_weight: float = 0.875
    broad_weight: float = 0.55

    def __post_init__(self) -> None:
        if self.gbif_conflict_policy not in GBIF_CONFLICT_POLICIES:
            raise ValueError(f"gbif_conflict_policy must be one of {GBIF_CONFLICT_POLICIES}, "
                             f"got {self.gbif_conflict_policy!r}")
        if int(self.gbif_support_min_occurrences) < 1:
            raise ValueError("gbif_support_min_occurrences must be >= 1")
        for g, n in self.gbif_support_min_occurrences_groups:
            if g not in GBIF_SUPPORT_GROUPS or int(n) < 1:
                raise ValueError(f"bad gbif_support_min_occurrences_groups entry {g}={n} "
                                 f"(groups: {', '.join(GBIF_SUPPORT_GROUPS)}; minimum >= 1)")
        if float(self.pollen_distance_factor) < 1.0:
            raise ValueError("pollen_distance_factor must be >= 1.0")
        if self.pollen_max_tier not in POLLEN_MAX_TIERS:
            raise ValueError(f"pollen_max_tier must be one of {tuple(POLLEN_MAX_TIERS)}, "
                             f"got {self.pollen_max_tier!r}")

    @property
    def pollen_rules_active(self) -> bool:
        return float(self.pollen_distance_factor) != 1.0 or self.pollen_max_tier != "native"

    def min_obs_for_gbif(self, kingdom: str, phylum: str) -> int:
        """Support minimum for a GBIF row of this kingdom / phylum (group override or global)."""
        group = gbif_support_group(kingdom, phylum)
        for g, n in self.gbif_support_min_occurrences_groups:
            if g == group:
                return int(n)
        return int(self.gbif_support_min_occurrences)

    def fingerprint(self) -> str:
        return json.dumps(asdict(self), sort_keys=True)

    def coverage_retry_min_cells(self) -> int:
        """Cells a group needs within R3 itself before the wider retry radius may be used."""
        return int(math.ceil(self.coverage_retry_min_fraction * self.coverage_min_cells))

    def min_far_cells_for(self, group: str) -> float:
        if group == "birds":
            return self.min_far_cells_birds
        if group == "plants":
            return self.min_far_cells_plants
        return self.min_far_cells


@dataclass(frozen=True)
class Site:
    lat: float
    lon: float
    r1u_km: float
    age_years: float

    def radii(self, p: GeoParams) -> Tuple[float, float, float]:
        r1 = max(self.r1u_km, p.r1_floor_km)
        r2 = max(p.r2_factor * self.r1u_km, p.r2_floor_km)
        r3 = min(max(p.r3_factor * self.r1u_km, p.r3_floor_km), p.r3_cap_km)
        return r1, max(r2, r1), max(r3, r2)

    def window_hi(self, p: GeoParams) -> float:
        return self.age_years + max(self.age_years, p.window_min_ka * 1000.0)

    def far_envelope(self, p: GeoParams) -> float:
        return max(p.far_envelope_factor * self.age_years, self.age_years + p.far_envelope_min_ka * 1000.0)

    @property
    def landmass(self) -> str:
        return landmass_of(self.lat, self.lon)


def site_from_bbox(bbox: Tuple[float, float, float, float], age_years: float) -> Site:
    """Site centre and user/age-scaled native radius from an (already age-scaled)
    native-tier bbox (min_lon, min_lat, max_lon, max_lat); antimeridian-aware."""
    min_lon, min_lat, max_lon, max_lat = bbox
    if min_lon > max_lon:
        lon = (min_lon + max_lon + 360.0) / 2.0
        if lon > 180.0:
            lon -= 360.0
    else:
        lon = (min_lon + max_lon) / 2.0
    lat = (min_lat + max_lat) / 2.0
    r1u = (max_lat - min_lat) / 2.0 * KM_PER_DEGREE_LAT
    return Site(lat=lat, lon=lon, r1u_km=r1u, age_years=float(age_years))


# ---------------------------------------------------------------------------
# Taxon context (eco-group, exemptions, clades)
# ---------------------------------------------------------------------------

@dataclass
class TaxonContext:
    """Lineage-derived facts about each taxon key, plus the exemption / clade lists."""
    index: Optional[NameIndex] = None
    never_implausible: Sequence[str] = ()
    clade_reasons: Mapping[str, str] = field(default_factory=dict)
    groups_filter: Optional[Sequence[str]] = None
    # Researcher a-priori knowledge: {name: plausible_from_ka_BP or None (always)}. A named
    # taxon (and its descendants) is "declared plausible" in a run whose sample age is no
    # older than that many ka BP: it gets full GBIF support and no palaeo verdict.
    plausible_taxa: Mapping[str, Optional[float]] = field(default_factory=dict)
    # {name: class} for never_implausible entries (see load_never_classes); names without a
    # class (e.g. --never-implausible-extra) are 'wild_or_human': their fossil rows stand.
    never_classes: Mapping[str, str] = field(default_factory=dict)
    # Captive / cultivated-prone taxon names (see load_captive_prone): modern GBIF (and
    # pollen-only) support of these taxa and their descendants is capped neutral.
    captive_prone: Sequence[str] = ()

    def __post_init__(self) -> None:
        self._captive_keys: Set[str] = set()
        self._captive_names: Set[str] = set()
        self.unmatched_captive: List[str] = []
        for name in self.captive_prone:
            if self.index is not None:
                tids = sorted(self.index.sci(name)) or sorted(self.index.syn(name))
                if tids:
                    self._captive_keys.update(tids)
                else:
                    self.unmatched_captive.append(name)
            self._captive_names.add(name.lower())
        self._exempt_class_keys: Dict[str, str] = {}
        self._exempt_class_names: Dict[str, str] = {}
        self._info: Dict[str, Dict[str, Any]] = {}
        self._exempt_keys: Set[str] = set()
        self._exempt_names: Set[str] = set()
        self.unmatched_exemptions: List[str] = []
        self._plausible_keys: Dict[str, Optional[float]] = {}
        self._plausible_names: Dict[str, Optional[float]] = {}
        self.unmatched_plausible: List[str] = []
        for name, from_ka in self.plausible_taxa.items():
            if self.index is not None:
                if name.startswith("taxid:"):  # from a researcher review sheet row with a taxid
                    tids = [name[len("taxid:"):]] if name[len("taxid:"):] in self.index.taxonomy.taxa else []
                else:
                    tids = sorted(self.index.sci(name)) or sorted(self.index.syn(name))
                if tids:
                    for t in tids:
                        self._plausible_keys[t] = from_ka
                else:
                    self.unmatched_plausible.append(name)
                    log.warning("plausible-taxa declaration %r matches no taxon in the loaded "
                                "taxonomy and is ignored (check the name / taxid)", name)
            self._plausible_names[name.lower()] = from_ka
        for name in self.never_implausible:
            if self.index is not None:
                tids = sorted(self.index.sci(name)) or sorted(self.index.syn(name))
                if tids:
                    self._exempt_keys.update(tids)
                    for t in tids:
                        self._set_class(self._exempt_class_keys, t, name)
                else:
                    self.unmatched_exemptions.append(name)
            self._exempt_names.add(name.lower())
            self._set_class(self._exempt_class_names, name.lower(), name)
        anchors: Set[str] = set()
        self.unknown_groups: List[str] = []
        if self.groups_filter is not None:
            for g in self.groups_filter:
                a = _GROUP_KEYWORD_ANCHORS.get(str(g).strip().lower())
                if a:
                    anchors.update(a)
                else:
                    self.unknown_groups.append(str(g))
        self._filter_anchors = anchors

    def _set_class(self, table: Dict[str, str], key: str, name: str) -> None:
        cls = self.never_classes.get(name, "wild_or_human")
        if table.get(key) != "wild_or_human":  # on a clash the uncapped class wins
            table[key] = cls

    def info(self, ref: TaxonRef) -> Dict[str, Any]:
        hit = self._info.get(ref.key)
        if hit is not None:
            return hit
        if self.index is None:
            hit = {"group": "", "lineage": (ref.name,), "kingdom": "", "phylum": "",
                   "clade_reasons": set(), "marine": False}
        else:
            tax = self.index.taxonomy
            lineage = tax.lineage(ref.key)
            names = tuple(tax.name(t) for t in lineage)
            group = ""
            for g, anchors_ in _ECO_GROUP_ANCHORS:
                if any(a in names for a in anchors_):
                    group = g
                    break
            kingdom = next((_KINGDOM_LABELS[n] for n in names if n in _KINGDOM_LABELS), "")
            phylum = next((tax.name(t) for t in lineage if tax.rank(t) == "phylum"), "")
            reasons = {self.clade_reasons[n] for n in names if n in self.clade_reasons}
            hit = {"group": group, "lineage": names, "kingdom": kingdom, "phylum": phylum,
                   "clade_reasons": reasons,
                   "marine": any(r.startswith("marine") for r in reasons)}
        self._info[ref.key] = hit
        return hit

    def in_scope(self, ref: TaxonRef) -> bool:
        if self.groups_filter is None or self.index is None:
            return True
        names = self.info(ref)["lineage"]
        if not any(a in names for a in self._filter_anchors):
            return False
        # "reptiles" maps to Sauropsida, which also contains birds.
        if "Aves" in names and not ({"Aves", "Metazoa", "Vertebrata"} & self._filter_anchors):
            return False
        return True

    def is_exempt(self, ref: TaxonRef) -> bool:
        """Never-implausible: the taxon itself or an ancestor down to genus is listed,
        or a listed taxon is a descendant (a verdict on Canis lupus would reach dog
        reads through the ancestor fallback of the regional prior)."""
        if self.index is None:
            names = {ref.name.lower(), ref.genus_name.lower()}
            if names & self._exempt_names:
                return True
            prefix = ref.name.lower() + " "
            return any(n.startswith(prefix) for n in self._exempt_names)
        tax = self.index.taxonomy
        lineage = tax.lineage(ref.key)
        if set(lineage) & self._exempt_keys:
            return True
        return any(ref.key in tax.lineage(k) for k in self._exempt_keys)

    def merge_classifier(self, age_years: float):
        """Callable ``(key, name, genus_key) -> '' | 'neutral' | 'neutral_wild' | 'plausible'`` for
        :func:`merge_tables`.

        'plausible': the taxon is, or descends from, a plausible-taxa entry that applies at
        this sample age. 'neutral': it is, or descends from, a never-implausible entry
        (ancestors are not included: wild Canis lupus is not a domesticate) -- modern GBIF
        records of such taxa (farm, feral, garden, zoo) are not evidence of ancient presence,
        so they give no support. 'neutral' taxa (class domesticate / crop / introduced) also have
        their fossil / pollen support capped to neutral; 'neutral_wild' (class wild_or_human)
        keep fossil support. Plausible wins over both."""
        age_ka = float(age_years) / 1000.0
        tax = self.index.taxonomy if self.index is not None else None
        cache: Dict[str, str] = {}

        def _lineage_hit(key: str, keys: Mapping[str, Any]) -> Optional[str]:
            """Nearest listed taxon: the taxon itself, else its closest listed ancestor
            (``tax.lineage`` runs root -> self), so a species listed inside a listed genus
            overrides the genus entry."""
            if not keys:
                return None
            for t in reversed(tax.lineage(key)):
                if t in keys:
                    return t
            return None

        def classify(key: str, name: str, genus_key: str = "") -> str:
            hit = cache.get(key)
            if hit is not None:
                return hit
            res = ""
            low = (name or "").lower()
            if tax is not None and key in tax.taxa:
                t = _lineage_hit(key, self._plausible_keys)
                if t is not None:
                    from_ka = self._plausible_keys[t]
                    res = "plausible" if from_ka is None or age_ka <= from_ka else ""
                if not res:
                    t = _lineage_hit(key, self._exempt_class_keys)  # nearest listed taxon
                    if t is not None:
                        res = ("neutral" if self._exempt_class_keys[t] in FOSSIL_CAPPED_CLASSES
                               else "neutral_wild")
                if not res and _lineage_hit(key, self._captive_keys) is not None:
                    res = "captive"
            else:
                names = [low] + [low.rsplit(" ", 1)[0]] * (low.count(" ") > 1)
                for n in names:
                    if n in self._plausible_names:
                        from_ka = self._plausible_names[n]
                        res = "plausible" if from_ka is None or age_ka <= from_ka else ""
                        break
                if not res:
                    hits = [n for n in self._exempt_names if low == n or low.startswith(n + " ")]
                    if hits:  # nearest listed name = the longest match
                        near = self._exempt_class_names[max(hits, key=len)]
                        res = "neutral" if near in FOSSIL_CAPPED_CLASSES else "neutral_wild"
                if not res and any(low == n or low.startswith(n + " ")
                                   for n in self._captive_names):
                    res = "captive"
            cache[key] = res
            return res

        return classify

    def no_verdict_reason(self, ref: TaxonRef) -> str:
        reasons = self.info(ref)["clade_reasons"]
        return sorted(reasons)[0] if reasons else ""


# ---------------------------------------------------------------------------
# Classification
# ---------------------------------------------------------------------------

@dataclass
class Evidence:
    best_tier: Optional[int] = None  # 1 native, 2 nearby, 3 broad
    blocked: bool = False
    far_cells: float = 0.0
    min_km: Optional[float] = None
    min_same_km: Optional[float] = None
    sources: Tuple[str, ...] = ()
    # Which evidence gives support at any tier (EVIDENCE_LOCAL, EVIDENCE_POLLEN or "mixed";
    # blank with no support or with pollen rules off) and whether the pollen rules worsened
    # best_tier (pollen_capped: the pollen_max_tier ceiling was the binding reason).
    basis: str = ""
    pollen_downgraded: bool = False
    pollen_capped: bool = False


def _cell(lat: float, lon: float, deg: float) -> Tuple[int, int]:
    return (int(math.floor(lat / deg)), int(math.floor(lon / deg)))


def classify_points(
    points: Sequence[PalaeoPoint], site: Site, params: GeoParams, *,
    marine: bool = False, block_r2: Optional[float] = None, block_r3: Optional[float] = None,
    far_source_ok: Optional[Any] = None, far_same_landmass_only: bool = False,
) -> Evidence:
    """Support tier, blocking and far-cell count for one taxon's points.

    Support needs a certain, in-window identification whose whole uncertainty disc
    lies within the tier radius (beyond R1 only on the site's landmass); weak evidence
    is capped at broad. Any record whose uncertainty disc reaches within ``block_r2``
    (any landmass) or ``block_r3`` (same landmass) blocks a verdict. Far records count
    per 0.5-degree cell (1.0 certain, 0.5 when every record in the cell is uncertain)
    if not older than the far envelope and, when *far_source_ok* is given, only if it
    accepts the record's source; with *far_same_landmass_only* only records on the
    site's own landmass count as far evidence. PHYLACINE-style extents never count as far evidence:
    containing the site gives nearby support and blocks; lying within ``block_r2``
    blocks.
    """
    r1, r2, r3 = site.radii(params)
    b2 = r2 if block_r2 is None else block_r2
    b3 = r3 if block_r3 is None else block_r3
    w_hi = site.window_hi(params)
    envelope = site.far_envelope(params)
    site_lm = site.landmass
    ev = Evidence()
    cells: Dict[Tuple[int, int], float] = {}
    near_sources: Set[str] = set()
    pollen_on = params.pollen_rules_active
    pollen_factor = float(params.pollen_distance_factor)
    pollen_cap = POLLEN_MAX_TIERS[params.pollen_max_tier]
    big = 99
    local_best = pollen_best = pollen_uncapped_best = raw_best = big

    def _tier_for(dist: float, same_lm: bool) -> Optional[int]:
        if dist <= r1:
            return 1
        if same_lm and dist <= r2:
            return 2
        if same_lm and dist <= r3:
            return 3
        return None

    for p in points:
        if p.extent is not None:
            dext = distance_to_extent(site.lat, site.lon, p.extent)
            if dext == 0.0:
                ev.best_tier = 2 if ev.best_tier is None else min(ev.best_tier, 2)
                local_best = min(local_best, 2)
                raw_best = min(raw_best, 2)
                ev.blocked = True
                near_sources.add(p.source)
            elif dext <= b2:
                ev.blocked = True
            ev.min_km = dext if ev.min_km is None else min(ev.min_km, dext)
            continue
        d = great_circle_km(site.lat, site.lon, p.lat, p.lon)
        d_lo = max(0.0, d - p.unc_km)
        d_hi = d + p.unc_km
        same = marine or landmass_of(p.lat, p.lon) == site_lm
        ev.min_km = d if ev.min_km is None else min(ev.min_km, d)
        if same:
            ev.min_same_km = d if ev.min_same_km is None else min(ev.min_same_km, d)
        in_win = p.age_min is None or p.age_min <= w_hi
        weak = not p.certain or not in_win
        tier = _tier_for(d_hi, same)
        if tier is not None and weak:
            tier = 3
        if tier is not None:
            raw_best = min(raw_best, tier)
            if p.pollen and pollen_on:
                # Pollen / spores: inflated distance for the tier, then the pollen ceiling.
                tier = _tier_for(d_hi * pollen_factor, same)
                if tier is not None and weak:
                    tier = 3
                if tier is not None:
                    pollen_uncapped_best = min(pollen_uncapped_best, tier)
                    tier = max(tier, pollen_cap)
        if tier is not None:
            ev.best_tier = tier if ev.best_tier is None else min(ev.best_tier, tier)
            if p.pollen:
                pollen_best = min(pollen_best, tier)
            else:
                local_best = min(local_best, tier)
            near_sources.add(p.source)
        if d_lo <= b2 or (same and d_lo <= b3):
            ev.blocked = True
            continue
        if p.age_min is not None and p.age_min > envelope:
            continue
        if far_source_ok is not None and not far_source_ok(p.source):
            continue
        if far_same_landmass_only and not same:
            continue
        c = _cell(p.lat, p.lon, params.cell_deg)
        cells[c] = max(cells.get(c, 0.0), 1.0 if p.certain else 0.5)
    ev.far_cells = sum(cells.values())
    ev.sources = tuple(sorted(near_sources))
    if pollen_on:
        best = big if ev.best_tier is None else ev.best_tier
        if ev.best_tier is not None:
            ev.basis = "mixed" if local_best < big and pollen_best < big else \
                (EVIDENCE_LOCAL if local_best < big else EVIDENCE_POLLEN)
        ev.pollen_downgraded = raw_best < best
        ev.pollen_capped = ev.pollen_downgraded and min(local_best, pollen_uncapped_best) < best
    return ev


def coverage_cells(
    points: Iterable[PalaeoPoint], site: Site, params: GeoParams, radius_km: float,
) -> int:
    """Distinct cells of certain point records within *radius_km* of the site on the
    site's landmass, no older than the far envelope."""
    envelope = site.far_envelope(params)
    site_lm = site.landmass
    cells: Set[Tuple[int, int]] = set()
    for p in points:
        if p.extent is not None or not p.certain:
            continue
        if p.age_min is not None and p.age_min > envelope:
            continue
        if landmass_of(p.lat, p.lon) != site_lm:
            continue
        if great_circle_km(site.lat, site.lon, p.lat, p.lon) <= radius_km:
            cells.add(_cell(p.lat, p.lon, params.cell_deg))
    return len(cells)


def initial_bearing(lat1: float, lon1: float, lat2: float, lon2: float) -> float:
    """Initial great-circle bearing (degrees clockwise from north, 0-360)."""
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dl = math.radians(lon2 - lon1)
    x = math.sin(dl) * math.cos(p2)
    y = math.cos(p1) * math.sin(p2) - math.sin(p1) * math.cos(p2) * math.cos(dl)
    return (math.degrees(math.atan2(x, y)) + 360.0) % 360.0


def sector_cells(
    points: Iterable[PalaeoPoint], site: Site, params: GeoParams, radius_km: float,
) -> List[Set[Tuple[int, int]]]:
    """The cells counted by :func:`coverage_cells`, split into ``coverage_sectors``
    bearing sectors around the site plus a final core sector (the inner quarter of the
    radius, where bearings are not meaningful)."""
    n = max(1, int(params.coverage_sectors))
    out: List[Set[Tuple[int, int]]] = [set() for _ in range(n + 1)]
    envelope = site.far_envelope(params)
    site_lm = site.landmass
    for p in points:
        if p.extent is not None or not p.certain:
            continue
        if p.age_min is not None and p.age_min > envelope:
            continue
        if landmass_of(p.lat, p.lon) != site_lm:
            continue
        d = great_circle_km(site.lat, site.lon, p.lat, p.lon)
        if d > radius_km:
            continue
        if d < 0.25 * radius_km:
            idx = n
        else:
            idx = min(n - 1, int(initial_bearing(site.lat, site.lon, p.lat, p.lon) // (360.0 / n)))
        out[idx].add(_cell(p.lat, p.lon, params.cell_deg))
    return out


def coverage_balance(
    sub: Sequence[Set[Tuple[int, int]]], ref: Sequence[Set[Tuple[int, int]]], params: GeoParams,
) -> float:
    """Fraction (0-1) of the reference sampling around the site that *sub* also samples.

    *ref* is the per-sector coverage of the whole evidence pool (every taxon, every
    source): the sectors where anything at all has been found are where land and
    fossil-bearing deposits exist. A sector counts as sampled by *sub* when *sub* has at
    least ``coverage_sector_min_ratio`` of the cells it would have there if its records
    were spread like the reference. The result is the share of reference cells lying in
    sampled sectors; a truncated query (e.g. a region polygon that silently returned only
    one side of the site) scores low even when it is dense where it did return data.
    """
    ref_total = sum(len(s) for s in ref)
    sub_total = sum(len(s) for s in sub)
    if ref_total == 0 or sub_total == 0:
        return 0.0
    ok = 0
    for s_sub, s_ref in zip(sub, ref):
        if not s_ref:
            continue
        expected = sub_total * len(s_ref) / ref_total
        if len(s_sub) >= params.coverage_sector_min_ratio * expected:
            ok += len(s_ref)
    return ok / ref_total


@dataclass
class PalaeoRow:
    key: str
    name: str
    rank: str
    category: str
    weight: float
    region: str
    taxid: str = ""
    kingdom: str = ""
    phylum: str = ""
    genus_key: str = ""
    min_km: Optional[float] = None
    min_same_km: Optional[float] = None
    far_cells: Optional[float] = None
    sources: Tuple[str, ...] = ()
    note: str = ""
    evidence_basis: str = ""
    pollen_downgraded: bool = False
    pollen_capped: bool = False

    @property
    def is_support(self) -> bool:
        return self.category in _FOSSIL_CATS

    @property
    def is_implausible(self) -> bool:
        return self.category.startswith("implausible")


@dataclass
class PalaeoResult:
    rows: Dict[str, PalaeoRow]
    coverage: Dict[str, Dict[str, Any]]
    radii: Tuple[float, float, float]
    window_hi: float
    far_envelope: float
    site_landmass: str
    verdicts_enabled: bool
    blocked_verdicts: Counter
    # Taxa meeting every verdict criterion but exempt as a no-verdict clade (never written).
    shadow_rows: Dict[str, PalaeoRow] = field(default_factory=dict)


def _tier_category_weight(tier: int, p: GeoParams) -> Tuple[str, float]:
    if tier == 1:
        return CAT_FOSSIL_NATIVE, p.native_weight
    if tier == 2:
        return CAT_FOSSIL_NEARBY, p.nearby_weight
    return CAT_FOSSIL_BROAD, p.broad_weight


def classify_pool(
    pool_points: Mapping[str, Sequence[PalaeoPoint]],
    taxa: Mapping[str, TaxonRef],
    site: Site,
    params: GeoParams,
    ctx: TaxonContext,
    gated_source_prefixes: Sequence[str] = (),
    *,
    gbif_layer_loaded: bool = True,
) -> PalaeoResult:
    """Classify every species / infraspecific / genus key of the pool for one site.

    Coverage gate per eco-group (an absence near the site is only evidence where the
    group is demonstrably sampled around the site):

    * ``local``: at least ``coverage_min_cells`` certain cells within R3 on the site's
      landmass, spread around the site like the whole pool's records
      (:func:`coverage_balance` >= ``coverage_balanced_fraction``);
    * ``retry``: a balanced group with at least ``coverage_retry_min_cells()`` cells
      within R3 may reach the minimum within ``coverage_retry_factor`` x R3 instead;
      verdicts then use that larger exclusion radius. Groups in
      ``retry_excluded_groups`` (plants) never retry: plant records come from clustered
      pollen sites, floras turn over strongly across a doubled radius, and a thin local
      pollen network cannot show that a plant genus is absent;
    * ``range_edge`` (ectotherm groups failing the local test): records of amphibians,
      reptiles, fish and insects thin out with cold climates as well as with sampling,
      so a near-site absence is not used. A verdict needs ``min_far_cells`` far cells on
      the site's own landmass, all beyond the retry radius (a documented same-continent
      range edge), and the whole pool must pass the cell minimum within R3; records on
      other landmasses never count;
    * otherwise no verdicts for the group.

    *gated_source_prefixes*: sources whose spatial completeness is not guaranteed (e.g.
    raw query caches whose region polygons may have silently returned partial data).
    Their far records count toward a verdict only when that same source family passes
    the cell minimum at the verdict radius AND the balance test within R3 by itself.
    They always count for support and blocking.

    *gbif_layer_loaded*: False when no living-occurrence (GBIF) layer was loaded for the
    site. Fossil absence cannot tell "never present" from "present but unsampled" for
    living taxa, and the pool cannot reliably tell extinct from living taxa (bucket ages
    such as Pleistocene-Holocene reach 0 for nearly every taxon), so no implausible
    verdict is issued at all; support rows are unaffected.
    """
    r1, r2, r3 = site.radii(params)
    verdicts_enabled = ctx.index is not None
    # A trinomial that is its own taxon keeps its own row: subspecies records (e.g.
    # Panthera leo atrox) never give support to the species, but they do block a verdict
    # on it, since a species verdict would also reach the subspecies' reads.
    species_pts: Dict[str, List[PalaeoPoint]] = {}
    infra_pts: Dict[str, List[PalaeoPoint]] = defaultdict(list)
    genus_pts: Dict[str, List[PalaeoPoint]] = defaultdict(list)
    genus_ref: Dict[str, TaxonRef] = {}
    group_pts: Dict[str, List[PalaeoPoint]] = defaultdict(list)
    group_taxa: Counter = Counter()
    for key in sorted(pool_points):
        ref = taxa[key]
        pts = pool_points[key]
        if ref.rank == "species":
            species_pts[key] = list(pts)
        elif ref.rank == "infraspecific" and ref.species_key:
            infra_pts[ref.species_key].extend(pts)
        if ref.genus_key:
            genus_pts[ref.genus_key].extend(pts)
        if ref.rank == "genus":
            genus_ref[ref.genus_key] = ref
        if verdicts_enabled:
            g = ctx.info(ref)["group"]
            if g:
                group_pts[g].extend(pts)
                group_taxa[g] += 1

    ref_sectors: List[Set[Tuple[int, int]]] = []
    ref_cells = 0
    if verdicts_enabled:
        all_pts = [p for key in sorted(pool_points) for p in pool_points[key]]
        ref_sectors = sector_cells(all_pts, site, params, r3)
        ref_cells = len(set().union(*ref_sectors)) if ref_sectors else 0
    r_retry = r3 * params.coverage_retry_factor

    def _balance(pts_: Sequence[PalaeoPoint]) -> float:
        return round(coverage_balance(sector_cells(pts_, site, params, r3), ref_sectors, params), 4)

    coverage: Dict[str, Dict[str, Any]] = {}
    for g in VERDICT_GROUPS:
        pts = group_pts.get(g, [])
        n1 = coverage_cells(pts, site, params, r3) if verdicts_enabled else 0
        info: Dict[str, Any] = {"cells": n1, "radius_km": r3, "ok": False, "verdict_radius_km": r3,
                                "n_taxa": group_taxa[g], "mode": ""}
        if verdicts_enabled:
            bal = _balance(pts)
            balanced = bal >= params.coverage_balanced_fraction
            info["balanced_fraction"] = bal
            if n1 >= params.coverage_min_cells and balanced:
                info["ok"] = True
                info["mode"] = "local"
            elif g in params.ectotherm_groups:
                info["pool_cells"] = ref_cells
                if ref_cells >= params.coverage_min_cells:
                    info["ok"] = True
                    info["mode"] = "range_edge"
                    info["verdict_radius_km"] = r_retry
            elif (g not in params.retry_excluded_groups and balanced
                  and n1 >= params.coverage_retry_min_cells()):
                n2 = coverage_cells(pts, site, params, r_retry)
                info["retry_cells"] = n2
                info["retry_radius_km"] = r_retry
                if n2 >= params.coverage_min_cells:
                    info["ok"] = True
                    info["mode"] = "retry"
                    info["verdict_radius_km"] = r_retry
        if gated_source_prefixes and verdicts_enabled:
            gated: Dict[str, Dict[str, Any]] = {}
            for prefix in sorted(gated_source_prefixes):
                sub = [p for p in pts if p.source.startswith(prefix)]
                n = coverage_cells(sub, site, params, info["verdict_radius_km"])
                sbal = _balance(sub)
                gated[prefix] = {"cells": n, "balanced_fraction": sbal,
                                 "ok": n >= params.coverage_min_cells
                                 and sbal >= params.coverage_balanced_fraction}
            info["gated_sources"] = gated
        coverage[g] = info

    def _far_ok_for(group: str) -> Optional[Any]:
        if not gated_source_prefixes:
            return None
        gated = coverage.get(group, {}).get("gated_sources", {})
        failing = tuple(pfx for pfx in sorted(gated_source_prefixes)
                        if not gated.get(pfx, {}).get("ok"))
        if not failing:
            return None
        return lambda source: not source.startswith(failing)

    rows: Dict[str, PalaeoRow] = {}
    shadow_rows: Dict[str, PalaeoRow] = {}
    blocked = Counter()

    def _make_row(ref: TaxonRef, ev: Evidence, verdict_note: str) -> Optional[PalaeoRow]:
        inf = ctx.info(ref)
        base = dict(key=ref.key, name=ref.name, rank=ref.rank, taxid=ref.taxid,
                    kingdom=inf["kingdom"], phylum=inf["phylum"], genus_key=ref.genus_key,
                    min_km=ev.min_km, min_same_km=ev.min_same_km, far_cells=ev.far_cells,
                    sources=ev.sources, evidence_basis=ev.basis,
                    pollen_downgraded=ev.pollen_downgraded, pollen_capped=ev.pollen_capped)
        if ev.best_tier is not None:
            cat, w = _tier_category_weight(ev.best_tier, params)
            radius = (r1, r2, r3)[ev.best_tier - 1]
            return PalaeoRow(category=cat, weight=w, region=f"within_{radius:.0f}km", **base)
        if verdict_note:
            return PalaeoRow(category=CAT_IMPLAUSIBLE if ref.rank != "genus" else CAT_IMPLAUSIBLE_GENUS,
                             weight=params.implausible_weight, region=verdict_note, **base)
        return None

    def _volant(inf: Mapping[str, Any]) -> bool:
        # Flying vertebrates (birds, bats) disperse and migrate far; both get the bird rules.
        return inf["group"] == "birds" or any(c in inf["lineage"] for c in params.volant_clades)

    def _verdict(ref: TaxonRef, pts: Sequence[PalaeoPoint]) -> Tuple[Evidence, str]:
        """(evidence, region label when an implausible verdict is issued else '').

        A non-flying taxon that meets every verdict criterion but sits in a no-verdict
        clade is recorded in *shadow_rows*: it never gets a verdict, but a modern GBIF row
        for it is treated like any other fossil-vs-observation conflict in
        :func:`merge_tables`."""
        inf = ctx.info(ref)
        group = inf["group"]
        marine = inf["marine"]
        volant = _volant(inf)
        bird_f = params.bird_distance_factor if volant else 1.0
        cov = coverage.get(group, {})
        r_excl = cov.get("verdict_radius_km", r3)
        ev = classify_points(pts, site, params, marine=marine,
                             block_r2=r2 * bird_f, block_r3=r_excl * bird_f,
                             far_source_ok=_far_ok_for(group),
                             far_same_landmass_only=cov.get("mode") == "range_edge")
        if ev.best_tier is not None or ev.blocked:
            return ev, ""
        if not verdicts_enabled or ref.rank == "infraspecific":
            return ev, ""
        if not group:
            blocked["no_eco_group"] += 1
            return ev, ""
        clade_blocked = bool(marine or ctx.no_verdict_reason(ref))
        if ctx.is_exempt(ref):
            blocked["no_verdict_clade" if clade_blocked else "never_implausible"] += 1
            return ev, ""
        if not gbif_layer_loaded:
            blocked["no_verdict_clade" if clade_blocked else "no_gbif_layer"] += 1
            return ev, ""
        if not cov.get("ok"):
            blocked["no_verdict_clade" if clade_blocked else "coverage_gate"] += 1
            return ev, ""
        n_min = params.min_far_cells_birds if volant else params.min_far_cells_for(group)
        if ev.far_cells < n_min:
            blocked["no_verdict_clade" if clade_blocked else "too_few_far_cells"] += 1
            return ev, ""
        note = f"beyond_{r_excl * bird_f:.0f}km"
        if clade_blocked:
            blocked["no_verdict_clade"] += 1
            # Flying clade members (migratory / pelagic birds) seen far outside their fossil
            # range are usually genuine migrants or vagrants, so only those that cannot fly
            # (marine mammals, penguins, sea turtles, fish) enter the conflict rule.
            flies = volant and not any(c in inf["lineage"] for c in params.flightless_bird_clades)
            if not flies:
                shadow = _make_row(ref, ev, note)
                if shadow is not None:
                    shadow_rows[ref.key] = shadow
            return ev, ""
        return ev, note

    supported_species_by_genus: Dict[str, bool] = defaultdict(bool)
    for sp_key in sorted(species_pts):
        ref = taxa[sp_key]
        if not ctx.in_scope(ref):
            continue
        ev, note = _verdict(ref, species_pts[sp_key])
        if note and infra_pts.get(sp_key):
            inf = ctx.info(ref)
            bird_f = params.bird_distance_factor if _volant(inf) else 1.0
            r_excl = coverage.get(inf["group"], {}).get("verdict_radius_km", r3)
            ev_sub = classify_points(infra_pts[sp_key], site, params, marine=inf["marine"],
                                     block_r2=r2 * bird_f, block_r3=r_excl * bird_f)
            if ev_sub.best_tier is not None or ev_sub.blocked:
                blocked["infraspecific_near"] += 1
                note = ""
        row = _make_row(ref, ev, note)
        if row is not None:
            rows[ref.key] = row
            if row.is_support and ref.genus_key:
                supported_species_by_genus[ref.genus_key] = True
    for key in sorted(pool_points):
        ref = taxa[key]
        if ref.rank != "infraspecific" or not ctx.in_scope(ref):
            continue
        ev = classify_points(pool_points[key], site, params, marine=ctx.info(ref)["marine"])
        row = _make_row(ref, ev, "")
        if row is not None:
            rows[ref.key] = row
            if ref.genus_key:
                supported_species_by_genus[ref.genus_key] = True

    # Without a taxonomy a single-token name is only trusted as a genus when it is the
    # genus of some binomial in the pool (otherwise it may be a family or order).
    named_genera = {r.genus_key for r in taxa.values() if r.rank != "genus"}
    for g_key in sorted(genus_pts):
        if ctx.index is None and g_key not in named_genera:
            continue
        ref = genus_ref.get(g_key)
        if ref is None:
            sample = taxa[next(k for k in sorted(pool_points) if taxa[k].genus_key == g_key)]
            ref = TaxonRef(g_key, sample.genus_name or g_key, "genus", "", g_key,
                           sample.genus_name or g_key, g_key if ctx.index is not None else "")
        if not ref.name or not ctx.in_scope(ref):
            continue
        ev, note = _verdict(ref, genus_pts[g_key])
        if ev.best_tier is not None:
            inf = ctx.info(ref)
            rows[ref.key] = PalaeoRow(
                key=ref.key, name=ref.name, rank="genus", category=CAT_GENUS_NEUTRAL, weight=1.0,
                region="genus_level", taxid=ref.taxid, kingdom=inf["kingdom"], phylum=inf["phylum"],
                genus_key=g_key, min_km=ev.min_km, min_same_km=ev.min_same_km,
                far_cells=ev.far_cells, sources=ev.sources, evidence_basis=ev.basis)
        elif note and not supported_species_by_genus[g_key]:
            if params.genus_verdict_requires_all_species and ctx.index is not None:
                unaccounted = [s for s in _verdict_species_of_genus(ctx.index, g_key)
                               if not (s in rows and rows[s].is_implausible)]
                if unaccounted:
                    blocked["genus_species_unaccounted"] += 1
                    continue
            row = _make_row(ref, ev, note)
            if row is not None:
                rows[ref.key] = row
    return PalaeoResult(rows=rows, coverage=coverage, radii=(r1, r2, r3),
                        window_hi=site.window_hi(params), far_envelope=site.far_envelope(params),
                        site_landmass=site.landmass, verdicts_enabled=verdicts_enabled,
                        blocked_verdicts=blocked, shadow_rows=shadow_rows)


_PLACEHOLDER_SPECIES_RE = re.compile(
    r"(\bsp\.|\bspp\.|\bcf\.|\baff\.|\bnr\.|\bx\b|\d|environmental|uncultured|unclassified|unidentified)",
    re.IGNORECASE)


def _verdict_species_of_genus(index: NameIndex, genus_key: str) -> List[str]:
    """Named NCBI species of a genus (placeholder names such as "Vulpes sp." excluded).

    A genus verdict reaches every species of the genus that has no row of its own
    through the regional prior's ancestor fallback, so it is only issued when every
    named species of the genus has its own species-level verdict at the site; a
    congener without fossil records (e.g. an arid-zone fox known only from modern
    surveys) could otherwise be condemned by its relatives' distant records."""
    tax = index.taxonomy
    return [s for s in index.species_in_genus(genus_key)
            if not _PLACEHOLDER_SPECIES_RE.search(tax.name(s))]


# ---------------------------------------------------------------------------
# Merge with GBIF
# ---------------------------------------------------------------------------

_GBIF_KINGDOM_HINTS = {"Animalia": "Metazoa", "Plantae": "Viridiplantae", "Fungi": "Fungi"}


@dataclass
class GbifEntry:
    """Best GBIF tier for one taxon (tier 0 native, 1 nearby, 2 broad)."""
    key: str
    name: str
    tier: int
    occurrences: Optional[int] = None
    genus_key: str = ""
    genus_only: bool = False
    kingdom: str = ""
    phylum: str = ""
    region: str = ""
    taxid: str = ""
    # Largest observation count per tier the taxon appears in (empty: only the best tier known).
    tier_counts: Dict[int, int] = field(default_factory=dict)
    tier_regions: Dict[int, str] = field(default_factory=dict)

    def counts(self) -> Dict[int, Optional[int]]:
        if self.tier_counts:
            return dict(self.tier_counts)
        return {self.tier: self.occurrences}


def gbif_entries_from_rows(
    rows: Iterable[Tuple[int, str, Mapping[str, str]]],
    resolver: Optional[NameResolver] = None,
    region_labels: Sequence[str] = ("", "", ""),
) -> Dict[str, GbifEntry]:
    """Collapse (tier, name, gbif_query row) triples to the best tier per taxon key.
    Names resolving above genus are dropped; genus keys built from a species row
    (``_genus_only``) stay genus-only (never a boost)."""
    out: Dict[str, GbifEntry] = {}
    for tier, name, row in rows:
        name = (name or "").strip()
        if not name:
            continue
        genus_only = bool(row.get("_genus_only"))
        try:
            occ: Optional[int] = int(float(row.get("gbif_occurrence_count") or ""))
        except ValueError:
            occ = None
        genus_field = (row.get("genus") or "").strip()
        key, out_name, genus_key, taxid = name, name, genus_field or name.split(" ")[0], ""
        if resolver is not None and resolver.index is not None:
            hint = _GBIF_KINGDOM_HINTS.get((row.get("kingdom") or "").strip(), "")
            ref, _certain = resolver.resolve(name, "GBIF", hint=hint)
            if ref is None:
                parsed = parse_name(name)
                if parsed is None or not parsed.epithet:
                    continue  # unresolvable single token: cannot prove it is not above genus
            else:
                key, out_name, genus_key, taxid = ref.key, ref.name, ref.genus_key, ref.taxid
                if ref.rank == "genus":
                    genus_only = True
        elif " " not in name:
            if name != genus_field:
                continue  # a single-token name that is not this row's genus may be above genus
            genus_only = True
        prev = out.get(key)
        entry = GbifEntry(key=key, name=out_name, tier=int(tier), occurrences=occ,
                          genus_key=genus_key, genus_only=genus_only,
                          kingdom=row.get("kingdom", ""), phylum=row.get("phylum", ""),
                          region=region_labels[int(tier)] if int(tier) < len(region_labels) else "",
                          taxid=taxid)
        if not genus_only and occ is not None:
            entry.tier_counts = {int(tier): occ}
        entry.tier_regions = {int(tier): entry.region}
        if prev is None:
            out[key] = entry
            continue
        if prev.genus_only and not genus_only:
            out[key] = entry
        elif genus_only and not prev.genus_only:
            continue
        else:
            merged = dict(prev.tier_counts)
            for t, n in entry.tier_counts.items():
                merged[t] = max(merged.get(t, 0), n)
            regions = {**entry.tier_regions, **prev.tier_regions}
            if entry.tier < prev.tier or (entry.tier == prev.tier and (entry.occurrences or 0) > (prev.occurrences or 0)):
                out[key] = entry
            out[key].tier_counts = merged
            out[key].tier_regions = regions
    return out


def _fmt_km(x: Optional[float]) -> str:
    return "" if x is None else f"{x:.0f}"


def _fmt_cells(x: Optional[float]) -> str:
    if x is None:
        return ""
    return f"{x:.1f}".rstrip("0").rstrip(".") if x != int(x) else str(int(x))


def merge_tables(
    palaeo: Optional[PalaeoResult],
    gbif: Mapping[str, GbifEntry],
    params: GeoParams,
    *,
    gbif_basis_observation_only: bool,
    period_label: str = "",
    diagnostics: Optional[Dict[str, Any]] = None,
    taxon_class: Optional[Any] = None,
) -> Dict[str, Dict[str, str]]:
    """Final rows keyed by output name.

    Supportive rows: best tier across GBIF and palaeo (ties go to the fossil row).
    Observation-basis GBIF rows give native / nearby support only with at least
    ``gbif_support_min_occurrences`` observations in that tier's window (the next wider
    qualifying tier is used instead; with none, a ``neutral_gbif_few_observations`` row,
    weight 1.0): single records of strays, escapes and zoo animals do not count as
    presence.

    Fossil-vs-observation conflicts (a palaeo verdict, or a non-flying no-verdict-clade taxon that
    meets every verdict criterion, against an observation-basis GBIF row), by
    ``gbif_conflict_policy``:

    * ``"neutral"`` (default): at least the effective minimum-observation count
      (``gbif_support_min_occurrences`` or its group override) in the native / nearby
      windows gives a ``neutral_gbif_palaeo_conflict`` row (weight 1.0: no support, no penalty) -- modern
      observations at a site whose fossil record says the taxon was absent are mostly
      introductions, escapes or captives, and a true native with a sparse fossil record
      only loses its boost; >= ``gbif_override_min_occurrences`` broad-tier observations
      soften the verdict to broad (0.55); otherwise the verdict stands.
    * ``"support"``: native / nearby with >= ``gbif_override_min_occurrences``
      occurrences replaces the verdict with a support row (earlier behaviour); broad
      softens; fewer occurrences leave the verdict.

    GBIF rows whose basis may include specimens (or an unknown occurrence count) cannot
    vouch for presence, so a conflict with them yields no row at all (neutral). A genus
    verdict is dropped when GBIF has any species of that genus. *diagnostics*, when
    given, receives per-rule counts and the names of neutralised conflicts.

    *taxon_class* (see :meth:`TaxonContext.merge_classifier`) classifies each taxon:
    ``'neutral'`` (never-implausible: domesticates, crops, humans, commensals) taxa take
    support only from fossil / pollen rows; their GBIF-only rows are written as
    ``neutral_never_implausible`` (weight 1.0, no eco_support) because modern farm, feral,
    garden and zoo records say nothing about ancient presence. ``'plausible'`` (declared by
    the researcher) taxa ignore any palaeo verdict and take full GBIF support.
    ``'captive'`` (captive / cultivated-prone list, see :func:`load_captive_prone`) taxa
    keep their fossil rows (real local fossil evidence stands; GBIF cannot upgrade it) but
    GBIF-derived or pollen-only native / nearby support becomes ``neutral_captive_prone``
    (weight 1.0, no eco_support); verdicts and other rows are unchanged.
    """
    tier_weights = (params.native_weight, params.nearby_weight, params.broad_weight)
    out_by_key: Dict[str, Dict[str, str]] = {}
    gbif_genera = {e.genus_key for e in gbif.values() if e.genus_key} | \
        {e.key for e in gbif.values() if e.genus_only}
    # GBIF names that did not resolve to a taxid keep a genus-name key; match those to a
    # genus verdict by genus name within the same kingdom (or when either kingdom is unknown).
    gbif_genus_names: Dict[str, Set[str]] = defaultdict(set)
    for e in gbif.values():
        if not e.taxid:
            gname = (e.genus_key or e.name.split(" ")[0]).strip()
            if gname:
                gbif_genus_names[gname.lower()].add((e.kingdom or "").strip())

    def _gbif_has_genus(p: PalaeoRow) -> bool:
        if p.key in gbif_genera:
            return True
        kingdoms = gbif_genus_names.get(p.name.lower())
        if not kingdoms:
            return False
        return not p.kingdom or "" in kingdoms or p.kingdom in kingdoms
    p_rows = palaeo.rows if palaeo is not None else {}
    window_ka = f"{palaeo.window_hi / 1000.0:.1f}" if palaeo is not None else ""

    def _gbif_row(e: GbifEntry, weight: Optional[float] = None, category: Optional[str] = None,
                  source: str = "gbif", tier: Optional[int] = None) -> Dict[str, str]:
        if e.genus_only:
            return {"name": e.name, "weight": "1.0", "plausibility_source": source,
                    "plausibility_category": CAT_GENUS_NEUTRAL, "kingdom": e.kingdom,
                    "phylum": e.phylum, "region": e.region, "period": period_label,
                    "taxid": e.taxid, "gbif_occurrences": "" if e.occurrences is None else str(e.occurrences)}
        t = e.tier if tier is None else tier
        occ = e.counts().get(t, e.occurrences) if tier is not None else e.occurrences
        return {"name": e.name,
                "weight": str(tier_weights[t] if weight is None else weight),
                "plausibility_source": source,
                "plausibility_category": CAT_EXTANT[t] if category is None else category,
                "kingdom": e.kingdom, "phylum": e.phylum,
                "region": e.tier_regions.get(t, e.region) if tier is not None else e.region,
                "period": period_label, "taxid": e.taxid,
                "gbif_occurrences": "" if occ is None else str(occ)}

    def _palaeo_row(r: PalaeoRow) -> Dict[str, str]:
        return {"name": r.name, "weight": str(r.weight), "plausibility_source": "palaeo_geo",
                "plausibility_category": r.category, "kingdom": r.kingdom, "phylum": r.phylum,
                "region": r.region, "period": period_label, "taxid": r.taxid}

    def _add_palaeo_cols(row: Dict[str, str], p: PalaeoRow, count_diag: bool = True) -> None:
        row["palaeo_min_km"] = _fmt_km(p.min_km)
        row["palaeo_min_same_landmass_km"] = _fmt_km(p.min_same_km)
        row["palaeo_far_cells"] = _fmt_cells(p.far_cells)
        row["palaeo_sources"] = ";".join(p.sources)
        row["palaeo_window_ka"] = window_ka
        if row["plausibility_source"] == "palaeo_geo" and p.evidence_basis:
            row["evidence_basis"] = p.evidence_basis
            if count_diag:
                diag["pollen_downgraded_rows"] += int(p.pollen_downgraded)
                diag["pollen_capped_rows"] += int(p.pollen_capped)

    shadow = palaeo.shadow_rows if palaeo is not None else {}
    neutral_policy = params.gbif_conflict_policy == "neutral"
    diag: Dict[str, Any] = diagnostics if diagnostics is not None else {}
    for k in ("conflict_neutral", "conflict_softened_broad", "conflict_override_support",
              "few_observations_neutral", "few_observations_downgraded", "group_minimum_support",
              "conflict_below_minimum", "pollen_downgraded_rows", "pollen_capped_rows",
              "never_listed_neutral", "never_listed_fossil_capped", "declared_plausible",
              "captive_prone_capped", "conflict_neutral_names"):
        diag.setdefault(k, [] if k.endswith("_names") else 0)

    def _counts_known(e: GbifEntry) -> bool:
        return gbif_basis_observation_only and all(v is not None for v in e.counts().values())

    def _support_tier(e: GbifEntry) -> Optional[int]:
        """Best GBIF tier that may confer support: native / nearby need at least
        ``gbif_support_min_occurrences`` observations in that tier's window, or the
        group override for fungi / algae / protists / microbes (counts of unknown or
        specimen-including basis are taken as they are); broad has no minimum (it is a
        0.55 caution weight, not support)."""
        counts = e.counts()
        if not _counts_known(e):
            return e.tier
        min_obs = params.min_obs_for_gbif(e.kingdom, e.phylum)
        for t in (0, 1):
            if (counts.get(t) or 0) >= min_obs:
                if (counts.get(t) or 0) < params.gbif_support_min_occurrences:
                    diag["group_minimum_support"] += 1
                return t
        return 2 if 2 in counts else None

    def _near_obs(e: GbifEntry) -> int:
        counts = e.counts()
        return max((counts.get(t) or 0) for t in (0, 1)) if (0 in counts or 1 in counts) else 0

    def _neutral_row(e: GbifEntry, category: str) -> Dict[str, str]:
        return _gbif_row(e, 1.0, category, "gbif")

    def _conflict(p_row: Optional[PalaeoRow], e: GbifEntry) -> Optional[Dict[str, str]]:
        """Far-fossil verdict criteria met (p_row is the verdict, or None for a clade-exempt
        taxon) and an observation-basis GBIF row exists."""
        if neutral_policy:
            near = _near_obs(e)
            if near >= params.min_obs_for_gbif(e.kingdom, e.phylum):
                diag["conflict_neutral"] += 1
                diag["conflict_neutral_names"].append(e.name)
                return _neutral_row(e, CAT_NEUTRAL_CONFLICT)
            if near >= 1:
                diag["conflict_below_minimum"] += 1
            if (e.counts().get(2) or 0) >= params.gbif_override_min_occurrences:
                diag["conflict_softened_broad"] += 1
                return _gbif_row(e, params.broad_weight, CAT_EXTANT[2], "gbif+palaeo_conflict", tier=2)
            return _palaeo_row(p_row) if p_row is not None else None
        # "support": the earlier behaviour (best tier with enough occurrences overrides).
        if p_row is None:
            return _plain_gbif(e)
        if (e.occurrences or 0) >= params.gbif_override_min_occurrences:
            if e.tier in (0, 1):
                diag["conflict_override_support"] += 1
                return _gbif_row(e)
            diag["conflict_softened_broad"] += 1
            return _gbif_row(e, params.broad_weight, CAT_EXTANT[2], "gbif+palaeo_conflict")
        return _palaeo_row(p_row)

    def _plain_gbif(e: GbifEntry) -> Optional[Dict[str, str]]:
        if e.genus_only:
            return _gbif_row(e)
        t = _support_tier(e)
        if t is None:
            diag["few_observations_neutral"] += 1
            return _neutral_row(e, CAT_NEUTRAL_FEW_OBS)
        if t != e.tier:
            diag["few_observations_downgraded"] += 1
        return _gbif_row(e, tier=t)

    for key in sorted(set(p_rows) | set(gbif)):
        p = p_rows.get(key)
        g = gbif.get(key)
        row: Optional[Dict[str, str]]
        cls = ""
        if taxon_class is not None:
            ref_ = g if g is not None else p
            cls = taxon_class(key, ref_.name, ref_.genus_key or "")
        if cls == "plausible":
            diag["declared_plausible"] += 1
            if p is not None and p.is_implausible:
                if g is None:
                    # Only a verdict and no GBIF row: write an explicit neutral row, else the
                    # regional prior would fall back to the genus row (possibly a verdict).
                    row = _palaeo_row(p)
                    row["weight"] = "1.0"
                    row["plausibility_category"] = CAT_NEUTRAL_DECLARED
                    row["eco_support"] = "0"
                    _add_palaeo_cols(row, p, count_diag=False)  # keep the overridden verdict's evidence visible
                    out_by_key[key] = row
                    continue
                p = None
            if p is None and g is None:
                continue
        # Pollen-only support of a never-listed taxon (maize or cereal pollen) cannot tell
        # cultivation at the sample's age from later farming or contamination: no support.
        listed = cls in ("neutral", "neutral_wild")
        p_fossil = p is not None and p.is_support and not (
            listed and p.evidence_basis == "pollen")
        if listed and g is not None and not g.genus_only and not p_fossil and (
                p is None or p.is_implausible or p.is_support):
            # No fossil support: GBIF records alone never support a taxon of the
            # never-implausible list.
            diag["never_listed_neutral"] += 1
            row = _neutral_row(g, CAT_NEUTRAL_NEVER_LISTED)
        elif listed and p is not None and p.is_support and not p_fossil:
            continue  # pollen-only support and nothing else: no row (neutral 1.0 by default)
        elif cls == "neutral" and p_fossil:
            # Domesticate / crop / introduced taxon with fossil support: coarse age bins and
            # misdated records make it untrustworthy, so the row is neutral (1.0, no
            # eco_support). The fossil evidence stays visible in category and palaeo_* columns.
            diag["never_listed_fossil_capped"] += 1
            row = _palaeo_row(p)
            row["weight"] = "1.0"
            row["plausibility_category"] = CAT_CAPPED_PREFIX + p.category
        elif cls == "neutral_wild" and p_fossil:
            row = _palaeo_row(p)  # fossil evidence stands; GBIF cannot upgrade it
        elif cls == "captive" and p is not None and p.is_support and p.evidence_basis != "pollen":
            # Captive / cultivated-prone clade with a real fossil record (local evidence):
            # the fossil row stands and modern GBIF cannot upgrade it. A broad fossil row
            # (0.55 caution weight) that GBIF would have outranked becomes the neutral
            # captive row (1.0) instead, i.e. the GBIF support is capped, not turned into doubt.
            g_tier = _support_tier(g) if g is not None and not g.genus_only else None
            if p.category == CAT_FOSSIL_BROAD and g_tier is not None and g_tier < 2:
                diag["captive_prone_capped"] += 1
                row = _gbif_row(g, 1.0, CAT_NEUTRAL_CAPTIVE, "gbif", tier=g_tier)
            else:
                row = _palaeo_row(p)
        elif p is not None and p.is_implausible:
            if p.category == CAT_IMPLAUSIBLE_GENUS and _gbif_has_genus(p):
                row = _gbif_row(g) if g is not None else None
            elif g is None or g.genus_only:
                row = _palaeo_row(p)
            elif not gbif_basis_observation_only or g.occurrences is None:
                row = None
            else:
                row = _conflict(p, g)
        elif p is not None and p.is_support:
            p_tier = {CAT_FOSSIL_NATIVE: 0, CAT_FOSSIL_NEARBY: 1, CAT_FOSSIL_BROAD: 2}[p.category]
            g_tier = _support_tier(g) if g is not None and not g.genus_only else None
            # Ties go to the fossil row: same tier and weight, and the fossil label is the
            # age-relevant evidence (GBIF also holds observations of extinct taxa).
            if g_tier is not None and g_tier < p_tier:
                row = _gbif_row(g, tier=g_tier)
            else:
                row = _palaeo_row(p)
        elif p is not None:  # genus_only_neutral
            row = _palaeo_row(p)
        elif cls != "plausible" and key in shadow and not g.genus_only and _counts_known(g):
            row = _conflict(None, g)
        else:
            row = _plain_gbif(g)
        if row is None:
            continue
        if cls == "captive" and row["plausibility_category"] in _ECO_SUPPORT_CATS and (
                row["plausibility_source"] == "gbif" or (
                    p is not None and row["plausibility_source"] == "palaeo_geo"
                    and p.evidence_basis == "pollen")):
            # Support of a captive / cultivated-prone clade that rests on modern observations
            # (zoo, aviary, garden) or on pollen alone: neutral, no eco_support.
            diag["captive_prone_capped"] += 1
            row["weight"] = "1.0"
            row["plausibility_category"] = CAT_NEUTRAL_CAPTIVE
        if p is not None:
            _add_palaeo_cols(row, p)
        if g is not None and "gbif_occurrences" not in row:
            row["gbif_occurrences"] = "" if g.occurrences is None else str(g.occurrences)
        row["eco_support"] = "1" if row["plausibility_category"] in _ECO_SUPPORT_CATS else "0"
        out_by_key[key] = row

    out: Dict[str, Dict[str, str]] = {}
    for key in sorted(out_by_key):
        row = out_by_key[key]
        name = row["name"]
        if name in out:
            # Two keys with one display name (an unresolved GBIF string equal to a
            # resolved name): keep the more cautious (lower-weight) row.
            if float(out[name]["weight"]) <= float(row["weight"]):
                continue
        out[name] = row
    return out


def write_table(path: str | Path, rows: Mapping[str, Mapping[str, str]]) -> None:
    """Write rows (sorted by name) with :data:`TSV_COLUMNS`; missing cells are blank. The
    informational ``evidence_basis`` column is omitted when no row has a value (pollen
    tiering switched off), so such tables keep the earlier layout."""
    cols = TSV_COLUMNS if any(r.get("evidence_basis") for r in rows.values()) \
        else [c for c in TSV_COLUMNS if c != "evidence_basis"]
    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(cols)
        for name in sorted(rows):
            row = rows[name]
            writer.writerow([name if c == "name" else row.get(c, "") for c in cols])


def write_unresolved(path: str | Path, resolver: NameResolver) -> None:
    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(["status", "source_name", "n_records"])
        for status, raw, n in resolver.unresolved_report():
            writer.writerow([status, raw, n])


def provenance_dict(
    *, site: Site, params: GeoParams, palaeo: Optional[PalaeoResult],
    rows: Mapping[str, Mapping[str, str]], extra: Optional[Mapping[str, Any]] = None,
) -> Dict[str, Any]:
    """JSON-serialisable build record (no timestamps, so identical inputs give an
    identical file)."""
    census = Counter(r.get("plausibility_category", "") for r in rows.values())
    out: Dict[str, Any] = {
        "algorithm": "palaeo_geo/v3",
        "site": {"lat": site.lat, "lon": site.lon, "r1u_km": round(site.r1u_km, 3),
                 "age_years": site.age_years, "landmass": site.landmass},
        "params": json.loads(params.fingerprint()),
        "category_census": dict(sorted(census.items())),
        "n_rows": len(rows),
    }
    if palaeo is not None:
        out["radii_km"] = [round(x, 3) for x in palaeo.radii]
        out["window_hi_years"] = palaeo.window_hi
        out["far_envelope_years"] = palaeo.far_envelope
        out["verdicts_enabled"] = palaeo.verdicts_enabled
        out["coverage"] = {g: palaeo.coverage[g] for g in sorted(palaeo.coverage)}
        out["blocked_verdicts"] = dict(sorted(palaeo.blocked_verdicts.items()))
    if extra:
        out.update({k: extra[k] for k in sorted(extra)})
    return out


def write_provenance(path: str | Path, prov: Mapping[str, Any]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(prov, fh, indent=2, sort_keys=True, default=str)
        fh.write("\n")
