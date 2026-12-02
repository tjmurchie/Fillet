"""One registry of what every sample-sheet column is for (no Qt).

For each column: a tier (``essential`` = needed for the run, ``recommended``, ``optional`` or
``advanced``), what it is for, how to fill it, an example, the features it switches on when it is filled (``enables``)
and a display group. The wizard draws its header help buttons, the essential/feature cues, the "what your sheet
unlocks" strip and the default (Essential) column set from here; a test keeps it in step with the metadata template in
:mod:`fillet.batchmeta` and with the columns the loader reads that are not in the template.

The tiers and ``enables`` lists were derived from how the code reads each column (``batchmeta`` loader and validation,
``batch`` control synthesis and plausibility table build, ``metagenome``/``relic_lca`` UDG and damage handling, the
community panel) - see the W200 design study, section 1.2.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Tuple

TIER_ESSENTIAL = "essential"
TIER_RECOMMENDED = "recommended"
TIER_OPTIONAL = "optional"
TIER_ADVANCED = "advanced"
TIERS = (TIER_ESSENTIAL, TIER_RECOMMENDED, TIER_OPTIONAL, TIER_ADVANCED)

# feature ids -> (label, what you get)
FEATURES: Dict[str, Tuple[str, str]] = {
    "run": ("Run", "the run can start"),
    "blank_control": ("Blank-control scoring", "the Blank ctrl spoke and the blank-fraction penalty of the authenticity score"),
    "udg_damage": ("UDG-aware damage", "damage evidence is read correctly for UDG-treated libraries"),
    "age_plots": ("Age-scaled plots", "age-axis stratigraphic plots and environmental fitting in the browser"),
    "plausibility": ("Plausibility table", "a per-sample ecological plausibility table around the sample's place"),
    "palaeo_layer": ("Fossil records", "fossil/palaeo records are used for samples older than 500 years"),
    "map": ("Map", "the sample appears on the Map step and sets the plausibility region"),
    "fossil_match": ("Fossil-table matching", "rows of your fossil table are matched to the sample by site and age"),
    "merge": ("Merging", "libraries of one sample are analysed together"),
    "community_grouping": ("Community grouping", "the column can colour and group samples in community analyses"),
    "reports": ("Report labels", "the value is printed on report pages"),
}

GROUPS = ("Identity", "Reads", "Classification and controls", "Age and place", "Plausibility", "Pipeline switches", "Advanced")


@dataclass(frozen=True)
class ColumnInfo:
    name: str
    tier: str
    group: str
    purpose: str
    how: str
    example: str = ""
    enables: Tuple[str, ...] = ()

    @property
    def in_essential_set(self) -> bool:
        return self.name in ESSENTIAL_COLUMNS

    @property
    def feature_enabling(self) -> bool:
        return bool(self.enables) and self.tier != TIER_ESSENTIAL


def _c(name: str, tier: str, group: str, purpose: str, how: str, example: str = "", enables: Sequence[str] = ()) -> ColumnInfo:
    return ColumnInfo(name, tier, group, purpose, how, example, tuple(enables))


_E, _REC, _O, _A = TIER_ESSENTIAL, TIER_RECOMMENDED, TIER_OPTIONAL, TIER_ADVANCED

_REGISTRY: Tuple[ColumnInfo, ...] = (
    _c("library_id", _E, "Identity", "Unique name of this sequencing library. A row without one is skipped.",
       "Any text, unique per row. Letters, digits, dash and underscore are safest.", "NHB-7-Lib1", ("run",)),
    _c("sample_id", _E, "Identity", "The biological sample the library came from; several libraries may share one sample.",
       "Any text. Blank means the library id is used.", "NHB-7", ("merge", "reports")),
    _c("batch_id", _REC, "Identity", "Sequencing or extraction batch, used to group libraries with their blanks.",
       "Any text, the same for everything processed together.", "Batch2026-05", ("community_grouping", "blank_control")),
    _c("platform", _E, "Reads", "Sequencer model. Decides the adapters and poly-G trimming.",
       "Pick from the list.", "NextSeq1000", ("run",)),
    _c("sequencing_type", _E, "Reads", "Paired-end (PE) or single-end (SE) reads.", "PE or SE. Blank means PE.", "PE", ("run",)),
    _c("library_type", _O, "Reads", "How the library was made: shotgun, enriched or amplicon. Picks adapters.",
       "Pick from the list.", "shotgun", ("community_grouping",)),
    _c("r1_path", _E, "Reads", "Path to the R1 reads (FASTQ, optionally gzipped). Needed unless you give a BAM file.",
       "Drop the file on the cell, or type or paste a full path.", "/data/fastq/NHB-7_R1.fastq.gz", ("run",)),
    _c("r2_path", _E, "Reads", "Path to the R2 reads. Leave blank for single-end libraries.",
       "A full path; blank for SE.", "/data/fastq/NHB-7_R2.fastq.gz", ("run",)),
    _c("bam_path", _A, "Reads", "Path to a BAM file used as the input instead of FASTQ.",
       "A full path. Leave r1_path blank for that row.", "/data/bam/NHB-7.bam", ("run",)),
    _c("sample_age_type", _O, "Classification and controls", "Whether the sample is ancient or modern.",
       "ancient or modern.", "ancient", ("community_grouping",)),
    _c("material_type", _O, "Classification and controls", "What the material is (bone, tooth, sediment, water, ice ...).",
       "Pick from the list.", "sediment", ("community_grouping",)),
    _c("material_category", _O, "Classification and controls", "discrete, mixed or environmental material. Derived when blank.",
       "Leave blank unless you want to override.", "environmental", ("community_grouping",)),
    _c("is_control", _E, "Classification and controls", "Marks a blank or other control library.",
       "Tick for extraction, library and field blanks; leave unticked for real samples.", "TRUE", ("blank_control",)),
    _c("control_type", _E, "Classification and controls", "Which kind of control it is. Required when is_control is ticked.",
       "Pick from the list, for example extraction blank.", "lab_negative_extraction", ("blank_control",)),
    _c("udg_treatment", _E, "Classification and controls", "UDG treatment of the library (none, partial, full).",
       "none for untreated libraries; full or partial if UDG or USER was used. Blank is read as none.", "none", ("udg_damage",)),
    _c("damage_mode", _A, "Classification and controls", "Per-library override of damage-aware scoring (auto, ancient, modern).",
       "Leave blank for the run-wide setting; use modern for blanks and modern controls.", "modern", ("udg_damage",)),
    _c("sample_type", _E, "Classification and controls", "What kind of material or control the row is. Derived when blank.",
       "Pick from the list.", "sediment", ("blank_control", "community_grouping")),
    _c("merged_sample", _O, "Classification and controls", "Name of the group the library is merged into; equal names are analysed together.",
       "Any text; blank means not merged.", "NHB-7", ("merge",)),
    _c("age_BP", _REC, "Age and place", "Age in years before present.",
       "Plain years, no unit. Blank is read as modern.", "15000", ("plausibility", "palaeo_layer", "age_plots", "fossil_match")),
    _c("age_uncertainty", _O, "Age and place", "Plus or minus years on age_BP.", "A number of years.", "300", ("reports",)),
    _c("site_name", _REC, "Age and place", "Site or locality name.", "Any text; the same name for samples of one site.",
       "Bluefish Caves", ("fossil_match", "reports")),
    _c("context", _O, "Age and place", "Stratigraphic or sampling context.", "Any text.", "Layer 3A", ("reports",)),
    _c("latitude", _REC, "Age and place", "Latitude of the sampling place, decimal degrees (WGS84).",
       "A number from -90 to 90. The Map step can fill it by clicking the map.", "64.06", ("plausibility", "map", "age_plots")),
    _c("longitude", _REC, "Age and place", "Longitude of the sampling place, decimal degrees (WGS84).",
       "A number from -180 to 180. The Map step can fill it by clicking the map.", "-139.43", ("plausibility", "map", "age_plots")),
    _c("country", _O, "Age and place", "Country of the site.", "Any text.", "Canada", ("reports",)),
    _c("region", _O, "Age and place", "Region, province or state of the site.", "Any text.", "Yukon", ("reports",)),
    _c("eco_precision", _O, "Plausibility", "How well the coordinates are known; sets the plausibility search distance.",
       "precise, site, local or region. Blank means site.", "site", ("plausibility",)),
    _c("eco_radius_km", _O, "Plausibility", "Exact plausibility search radius in km (replaces eco_precision).",
       "A number of km.", "100", ("plausibility",)),
    _c("eco_taxa", _O, "Plausibility", "Which groups of organisms the plausibility table covers.",
       "Comma-separated groups, for example animals,plants. Blank means animals,plants.", "animals,plants", ("plausibility",)),
    _c("group", _O, "Classification and controls", "Analysis group label used when results are combined (MetaMerge).",
       "Any text.", "Pleistocene", ("merge", "community_grouping")),
    _c("notes", _O, "Identity", "Free notes. Carried to reports; nothing in the analysis changes.", "Any text.", "", ("reports",)),
    _c("skip_adapter_trim", _A, "Pipeline switches", "Skip adapter trimming (reads already trimmed). No effect for BAM input.",
       "Tick only for pre-trimmed FASTQ.", "TRUE", ("run",)),
    _c("skip_merge", _A, "Pipeline switches", "Skip merging of read pairs (reads already merged). No effect for BAM input.",
       "Tick only for already merged FASTQ.", "TRUE", ("run",)),
    _c("skip_dedup", _A, "Pipeline switches", "Skip duplicate removal (reads already de-duplicated). No effect for BAM input.",
       "Tick only for already de-duplicated FASTQ.", "TRUE", ("run",)),
    _c("include", _E, "Identity", "Whether the run uses this row.", "TRUE or blank to run it; FALSE to skip it.", "TRUE", ("run",)),
    _c("from_stage", _A, "Advanced", "Resume the pipeline from a named stage for this library.", "A stage name.", "", ()),
    _c("maf_path", _A, "Advanced", "Path to an existing alignment (MAF) to reuse.", "A full path.", "", ()),
    _c("taxid_file", _A, "Advanced", "Path to an existing taxid file to reuse.", "A full path.", "", ()),
    _c("last_db_prefix", _A, "Advanced", "Alignment database prefix to use for this library.", "A path prefix.", "", ()),
    _c("skip_build_db", _A, "Advanced", "Do not build the database for this library.", "TRUE to skip.", "", ()),
)

REGISTRY: Dict[str, ColumnInfo] = {c.name: c for c in _REGISTRY}

#: the columns the Essential set shows (the essential tier of the registry)
ESSENTIAL_COLUMNS: Tuple[str, ...] = (
    "include", "library_id", "sample_id", "platform", "sequencing_type", "r1_path", "r2_path", "bam_path",
    "udg_treatment", "sample_type", "is_control", "control_type")

#: loader-read columns that are not in the metadata template
LOADER_EXTRA_COLUMNS: Tuple[str, ...] = ("bam_path", "from_stage", "maf_path", "taxid_file", "last_db_prefix", "skip_build_db")


def info(name: str) -> Optional[ColumnInfo]:
    """Registry entry of a column (aliases and case are resolved); None for a column Fillet does not read."""
    from . import sheetops
    if name in REGISTRY:
        return REGISTRY[name]
    canon = sheetops.canonical(name)
    if canon in REGISTRY:
        return REGISTRY[canon]
    key = sheetops.norm_col(name)
    for k, v in REGISTRY.items():
        if sheetops.norm_col(k) == key:
            return v
    return None


def catalogue_columns(include_advanced: bool = False) -> List[str]:
    """Every catalogue column in display order (group order, then registry order); advanced ones only on request."""
    out: List[str] = []
    for g in GROUPS:
        out.extend(c.name for c in _REGISTRY if c.group == g and (include_advanced or c.tier != TIER_ADVANCED))
    return out


def tier_of(name: str) -> str:
    i = info(name)
    return i.tier if i is not None else ""


def is_essential(name: str) -> bool:
    i = info(name)
    return i is not None and i.name in ESSENTIAL_COLUMNS


def is_feature_enabling(name: str) -> bool:
    """Filling this column switches on something beyond running (it is not itself needed to run)."""
    i = info(name)
    return i is not None and any(f != "run" for f in i.enables) and i.name not in ESSENTIAL_COLUMNS


def enables_text(name: str) -> str:
    i = info(name)
    if i is None:
        return ""
    return "; ".join("%s: %s" % FEATURES[f] for f in i.enables if f in FEATURES and f != "run")


def help_markdown(name: str) -> str:
    """The text of a column's help popover."""
    i = info(name)
    if i is None:
        return ("**%s**\n\nNot a Fillet column. It is kept in the sheet and in exports, but the run does not read it." % name)
    from . import sheetops
    parts = ["**%s**  (%s)" % (i.name, {"essential": "essential: needed for the run",
                                         "recommended": "recommended", "optional": "optional", "advanced": "advanced"}[i.tier]),
             i.purpose, "**How to fill it:** %s" % i.how]
    choices = sheetops.column_choices(i.name)
    if choices:
        parts.append("**Allowed values:** %s" % ", ".join(choices))
    if i.example:
        parts.append("**Example:** %s" % i.example)
    en = enables_text(i.name)
    parts.append("**What it enables if filled:** %s" % en if en else "**What it enables if filled:** nothing beyond running the sample.")
    return "\n\n".join(parts)


# ---------------------------------------------------------------------------------------------- fossil table

FOSSIL_REGISTRY: Dict[str, ColumnInfo] = {c.name: c for c in (
    _c("taxon", _E, "Identity", "The organism the record is about, as a NCBI taxid or a scientific name.",
       "Type a name and use the lookup, or paste a taxid.", "Mammuthus primigenius", ("fossil_match",)),
    _c("taxname", _O, "Identity", "Readable name of the taxon (kept for you; the run does not read it).", "Filled by the lookup.", "", ()),
    _c("rank", _O, "Identity", "Taxonomic rank of the taxon (kept for you).", "Filled by the lookup.", "species", ()),
    _c("scope", _O, "Identity", "Whether the record applies to a whole site or to one sample.", "Site or Sample.", "Site", ()),
    _c("applies_to", _O, "Identity", "Which site or sample the scope refers to.", "A site name or sample id.", "", ()),
    _c("site_name", _E, "Age and place", "Site the record comes from; matched against the site_name of your samples.",
       "The same spelling as in the sample sheet.", "Bluefish Caves", ("fossil_match",)),
    _c("age_min_bp", _E, "Age and place", "Younger limit of the record's age in years before present.", "A number.", "12000", ("fossil_match",)),
    _c("age_max_bp", _E, "Age and place", "Older limit of the record's age in years before present.", "A number.", "24000", ("fossil_match",)),
    _c("evidence_type", _O, "Identity", "Kind of evidence (bone, macrofossil, ...).", "Pick from the list.", "bone", ()),
    _c("source", _O, "Identity", "Where the record is published.", "A citation or DOI.", "", ("reports",)),
    _c("notes", _O, "Identity", "Free notes.", "Any text.", "", ()),
)}


def fossil_info(name: str) -> Optional[ColumnInfo]:
    return FOSSIL_REGISTRY.get(str(name).strip().lower())


def fossil_help_markdown(name: str) -> str:
    i = fossil_info(name)
    if i is None:
        return "**%s**\n\nNot a column the fossil table uses; it is kept in the file." % name
    parts = ["**%s**" % i.name, i.purpose, "**How to fill it:** %s" % i.how]
    if i.example:
        parts.append("**Example:** %s" % i.example)
    return "\n\n".join(parts)
