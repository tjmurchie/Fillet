"""Batch metadata reader for fillet batch pipeline.

Reads the sample sheet (Excel .xlsx, .tsv, or .csv) that describes a sequencing
batch. Returns a validated list of sample dicts ready for the pipeline.

Schema (column names are case-insensitive):
  Required:
    library_id   — unique identifier for this library
    r1_path      — path to R1 FASTQ (or SE/pre-merged FASTQ)
    platform     — sequencing platform (see PLATFORMS below)

  Strongly recommended:
    sample_id    — biological sample / individual (may differ from library_id)
    r2_path      — R2 FASTQ for paired-end libraries
    nodes_path   — NCBI nodes.dmp (can also be a global CLI arg)
    names_path   — NCBI names.dmp

  Sample classification:
    sample_age_type    — ancient | modern
    material_type      — bone | tooth | antler | hair | shell | coprolite |
                         calculus | plaque | sediment | water | ice | soil |
                         air | other
    material_category  — discrete | mixed | environmental  (auto-derived if blank)
    library_type       — shotgun | enriched | amplicon
    is_control         — TRUE | FALSE
    control_type       — field_negative | lab_negative_extraction |
                         lab_negative_library | lab_negative_indexing |
                         lab_negative_pcr | field_positive | lab_positive
    udg_treatment      — none | full | partial | unknown (default "none");
                         UDG (uracil-DNA glycosylase) library prep treatment.
                         "unknown" is treated identically to "none" for scoring
                         purposes (conservative default, no signal assumed).
    damage_mode        — auto | ancient | modern (optional; blank = use the
                         run-wide --damage-mode, itself "auto" by default).
                         Per-library setting of the classifier's damage-aware
                         ("ancient") mode: "ancient" forces it on for this
                         library, "modern" forces it off (e.g. a modern control
                         or blank), "auto" lets the classifier decide from the
                         library's own reads. Libraries left blank are scored
                         exactly as before. The mode actually used, and how it
                         was decided, is recorded in the run outputs.
                         NOTE: sample_age_type above is descriptive only and
                         does not change classification.

  Grouping / metadata:
    batch_id           — sequencing batch identifier
    group              — analysis group (MetaMerge compatible)
    age_BP             — estimated age in years before present
                         (age_years_bp also accepted, same meaning)
    age_uncertainty    — ± years
    site_name          — site or locality
    context            — stratigraphic / sampling context
    latitude           — decimal degrees
    longitude          — decimal degrees
    country            — (site_country also accepted, same meaning)
    region
    notes

  Per-sample ecological plausibility (optional -- see FILLET_MANUAL.md Section 13.2):
    eco_precision      — precise | site | local | region (same vocabulary as
                         `fillet plausibility --precision`); default "site" if blank.
                         Ignored if eco_radius_km is also given.
    eco_radius_km      — exact search radius in km, overrides eco_precision.
    eco_taxa           — comma-separated taxa groups (e.g. "animals,plants");
                         default "animals,plants" if blank.
                         When a row has both latitude and longitude, Fillet
                         automatically builds (and caches, so samples sharing a
                         site/age only pay the query cost once) a per-sample
                         ecological-plausibility table from these fields and uses
                         it for that sample's classification -- no need to run
                         `fillet plausibility` by hand per site. A row with no
                         latitude/longitude falls back to the batch's global
                         --regional-taxa (if any). Disable entirely with
                         `fillet batch --no-per-sample-plausibility`.

  Pipeline control:
    include            — TRUE | FALSE (FALSE rows are skipped; default TRUE)
    skip_adapter_trim  — TRUE | FALSE (default FALSE if blank/absent); skip
                         fastp/AdapterRemoval2 adapter-trimming for this
                         FASTQ sample (e.g. already adapter-trimmed
                         externally). No effect for bam_path rows -- BAM
                         input never runs fastp/AdapterRemoval2 regardless
                         of any of these 3 flags.
    skip_merge         — TRUE | FALSE (default FALSE); skip PE read merging
                         (fastp --merge / AdapterRemoval2 --collapse) --
                         reads stay as unmerged R1/R2 pairs. No effect for
                         bam_path rows.
    skip_dedup         — TRUE | FALSE (default FALSE); skip the separate
                         duplicate-read removal step. Independently
                         togglable from the other two. No effect for
                         bam_path rows.
"""
from __future__ import annotations

import csv
import warnings
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple

# ---------------------------------------------------------------------------
# Platform definitions
# ---------------------------------------------------------------------------

# Platforms that use 2-colour chemistry — require poly-G tail trimming
_TWO_COLOR: Set[str] = {
    "nextseq500", "nextseq550", "nextseq1000", "nextseq2000",
    "novaseq6000", "novaseqx", "novaseq x plus",
}

# Canonical platform names (display form)
PLATFORMS = [
    "NextSeq500", "NextSeq550", "NextSeq1000", "NextSeq2000",
    "NovaSeq6000", "NovaSeqX", "NovaSeq X Plus",
    "HiSeq2500", "HiSeq3000", "HiSeq4000",
    "MiSeq", "MiniSeq",
    "iSeq", "Element AVITI",
]

MATERIAL_CATEGORY = {
    "bone": "discrete", "tooth": "discrete", "antler": "discrete",
    "hair": "discrete", "shell": "discrete", "eggshell": "discrete",
    "coprolite": "mixed", "calculus": "mixed", "plaque": "mixed",
    "tissue": "mixed", "skin": "mixed",
    "sediment": "environmental", "water": "environmental",
    "ice": "environmental", "soil": "environmental",
    "air": "environmental", "peat": "environmental",
    "other": "other",
}

# Supported control types
CONTROL_TYPES = [
    "field_negative", "lab_negative_extraction", "lab_negative_library",
    "lab_negative_indexing", "lab_negative_pcr",
    "field_positive", "lab_positive",
]


# ---------------------------------------------------------------------------
# Platform helpers
# ---------------------------------------------------------------------------

def is_two_color_platform(platform: str) -> bool:
    """Return True if platform uses 2-colour chemistry (requires poly-G trimming)."""
    return platform.lower().replace(" ", "").replace("-", "") in {
        p.lower().replace(" ", "").replace("-", "") for p in _TWO_COLOR
    }


def get_adapter_sequences(
    platform: str = "",
    library_type: str = "shotgun",
) -> Tuple[str, str]:
    """Return (adapter1, adapter2) for the given platform/library.

    Currently all standard Illumina platforms use TruSeq adapters.
    Future: custom enrichment adapters could be configured here.
    """
    # Illumina TruSeq Read 1 and Read 2
    return (
        "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA",
        "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT",
    )


def derive_material_category(material_type: str) -> str:
    """Return discrete | mixed | environmental | other from material_type."""
    return MATERIAL_CATEGORY.get(material_type.lower().strip(), "other")


# ---------------------------------------------------------------------------
# Metadata file reader
# ---------------------------------------------------------------------------

def _normalise_bool(val: str) -> bool:
    return str(val).strip().lower() in ("true", "yes", "1", "t", "y")


# Recognized TRUE/FALSE-ish tokens for the skip_adapter_trim/skip_merge/
# skip_dedup columns. Same truthy vocabulary as _normalise_bool's; an
# explicit falsy set is added (rather than reusing _normalise_bool's
# "anything else is False" leniency) because these 3 columns need to tell
# "explicitly FALSE" apart from "absent/blank" -- see _parse_skip_flag().
_SKIP_FLAG_TRUE_TOKENS = frozenset({"true", "yes", "1", "t", "y"})
_SKIP_FLAG_FALSE_TOKENS = frozenset({"false", "no", "0", "f", "n"})
_SKIP_FLAG_COLUMNS = ("skip_adapter_trim", "skip_merge", "skip_dedup")


def _parse_skip_flag(raw: str) -> Any:
    """Tri-state parse for skip_adapter_trim/skip_merge/skip_dedup.

    Returns:
      - None  if raw is blank (column absent from the sheet, or present but
        empty) -- behaves as False everywhere it's consumed downstream.
      - True/False for a recognized TRUE/FALSE-ish token.
      - the original raw string, unchanged, for anything else (garbage) --
        lets validate_batch_metadata() raise a clear error instead of
        silently (and wrongly) defaulting it to False.

    None vs. False is a real, load-bearing distinction (not just an
    implementation detail): validate_batch_metadata()'s BAM guardrail warns
    only when a flag is explicitly FALSE in the source file, never when
    it's simply absent -- collapsing both to plain False at parse time
    (the way is_control/include do) would make that impossible.
    """
    v = str(raw).strip()
    if not v:
        return None
    lv = v.lower()
    if lv in _SKIP_FLAG_TRUE_TOKENS:
        return True
    if lv in _SKIP_FLAG_FALSE_TOKENS:
        return False
    return raw


def _normalise_col(name: str) -> str:
    return name.strip().lower().replace(" ", "_").replace("-", "_")


def _read_csv_rows(path: str | Path, delimiter: str = "\t") -> List[Dict[str, str]]:
    with open(path, "r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter=delimiter)
        # Normalise column names
        rows = []
        for row in reader:
            rows.append({_normalise_col(k): v.strip() for k, v in row.items()})
    return rows


def _read_excel_rows(path: str | Path) -> List[Dict[str, str]]:
    try:
        import openpyxl
    except ImportError:
        raise ImportError(
            "openpyxl is required to read Excel files.\n"
            "Install with: pip install openpyxl\n"
            "Or save your metadata as a .tsv or .csv file."
        )
    wb = openpyxl.load_workbook(str(path), read_only=True, data_only=True)
    ws = wb.active
    rows_raw = list(ws.iter_rows(values_only=True))
    if not rows_raw:
        return []
    headers = [_normalise_col(str(c)) if c else "" for c in rows_raw[0]]
    result = []
    for row in rows_raw[1:]:
        d = {h: (str(v).strip() if v is not None else "") for h, v in zip(headers, row)}
        result.append(d)
    wb.close()
    return result


_CONTROL_TYPE_TO_SAMPLE_TYPE: Dict[str, str] = {
    "field_negative": "field_blank",
    "field_blank": "field_blank",
    "lab_negative_extraction": "extraction_blank",
    "extraction_blank": "extraction_blank",
    "lab_negative_library": "library_blank",
    "library_blank": "library_blank",
    # Indexing and PCR negative controls both guard against contamination
    "lab_negative_indexing": "library_blank",
    "lab_negative_pcr": "library_blank",
    "lab_positive": "positive_ctrl",
    "positive_ctrl": "positive_ctrl",
    "positive_control": "positive_ctrl",
    "field_positive": "positive_ctrl",
}

_VALID_SAMPLE_TYPES = frozenset({
    "sample", "extraction_blank", "library_blank", "field_blank", "positive_ctrl",
    # Specific sample material types (treated as 'sample' for pipeline purposes)
    "coprolite", "sediment", "peat", "dental_calculus", "bone", "permafrost",
})

# UDG (uracil-DNA glycosylase) library-prep treatment. "unknown" is deliberately
# scored identically to "none" -- not recorded is not the same as "confirmed no
# treatment", but this project's default posture is to never silently relax
# damage-based authentication rigor just because treatment wasn't recorded.
_VALID_UDG_TREATMENTS = frozenset({"none", "full", "partial", "unknown"})

# Per-library classifier damage mode (batch metadata column `damage_mode`): same vocabulary as the
# run-wide `--damage-mode` / [damage] damage_mode setting.
VALID_DAMAGE_MODES = ("auto", "ancient", "modern")


def damage_mode_error(value: Any, label: str = "") -> Optional[str]:
    """Clear error text if *value* is not a valid per-library damage mode (blank/None is fine), else None."""
    if value is None or str(value).strip() == "":
        return None
    v = str(value).strip().lower()
    if v in VALID_DAMAGE_MODES:
        return None
    return (f"{label + ': ' if label else ''}unknown damage_mode '{value}' "
            f"(valid: {', '.join(VALID_DAMAGE_MODES)}; leave blank to use the run-wide setting)")


def _infer_sample_type(is_control: str, control_type: str) -> str:
    """Infer sample_type from is_control + control_type when sample_type is not explicit."""
    ct = control_type.strip().lower().replace(" ", "_").replace("-", "_")
    if ct in _CONTROL_TYPE_TO_SAMPLE_TYPE:
        return _CONTROL_TYPE_TO_SAMPLE_TYPE[ct]
    if _normalise_bool(is_control):
        return "extraction_blank"  # safe default for untyped controls
    return "sample"


def load_batch_metadata(path: str | Path) -> List[Dict[str, Any]]:
    """Read a batch metadata file and return a list of sample dicts.

    Supports .xlsx, .tsv, .csv. Rows with include=FALSE are excluded.
    Returns only samples where include is True (or not set).
    """
    path = Path(path)
    suffix = path.suffix.lower()

    if suffix in (".xlsx", ".xlsm", ".xls"):
        raw = _read_excel_rows(path)
    elif suffix == ".csv":
        raw = _read_csv_rows(path, delimiter=",")
    else:
        raw = _read_csv_rows(path, delimiter="\t")

    if not raw:
        raise ValueError(f"No data rows found in {path}")

    samples = []
    for i, row in enumerate(raw, start=2):
        # Skip blank rows
        if not any(row.values()):
            continue
        # Skip excluded rows
        include_val = row.get("include", "TRUE")
        if not _normalise_bool(include_val if include_val else "TRUE"):
            continue

        # Required fields
        lib_id = row.get("library_id", "").strip()
        if not lib_id:
            continue  # skip rows without a library ID

        sample: Dict[str, Any] = {
            # Identity
            "library_id": lib_id,
            "sample_id": row.get("sample_id", lib_id).strip() or lib_id,
            "batch_id": row.get("batch_id", "").strip(),

            # Sequencing
            "platform": row.get("platform", "").strip(),
            "sequencing_type": row.get("sequencing_type", "PE").strip().upper() or "PE",
            "library_type": row.get("library_type", "shotgun").strip().lower() or "shotgun",

            # Input files
            "r1_path": row.get("r1_path", "").strip(),
            "r2_path": row.get("r2_path", "").strip() or None,
            "bam_path": row.get("bam_path", "").strip() or None,

            # Sample classification
            "sample_age_type": row.get("sample_age_type", "").strip().lower() or "ancient",
            "material_type": row.get("material_type", "").strip().lower() or "other",
            "is_control": _normalise_bool(row.get("is_control", "FALSE")),
            "control_type": row.get("control_type", "").strip().lower() or None,
            "udg_treatment": row.get("udg_treatment", "").strip().lower() or "none",
            # Per-library classifier damage mode (auto|ancient|modern). None = not specified: the
            # run-wide --damage-mode (default auto) applies, i.e. identical to before this column existed.
            "damage_mode": row.get("damage_mode", "").strip().lower() or None,

            # Metadata. age_bp/country also accept the site_country/age_years_bp
            # spelling -- a real, established alternate convention (every sheet
            # in at least one production project uses it), not a typo to reject.
            "age_BP": (row.get("age_bp") or row.get("age_years_bp") or "").strip() or None,
            "age_uncertainty": row.get("age_uncertainty", "").strip() or None,
            "site_name": row.get("site_name", "").strip() or None,
            "context": row.get("context", "").strip() or None,
            "latitude": row.get("latitude", "").strip() or None,
            "longitude": row.get("longitude", "").strip() or None,
            "country": (row.get("country") or row.get("site_country") or "").strip() or None,
            "region": row.get("region", "").strip() or None,
            "group": row.get("group", "").strip() or None,
            "notes": row.get("notes", "").strip() or None,

            # Per-sample ecological plausibility (optional). Only latitude/longitude
            # (above) actually gate whether this fires -- these three are just the
            # tuning knobs, each defaulted downstream if blank (eco_precision="site",
            # eco_taxa="animals,plants") rather than here, so a caller inspecting the
            # raw sample dict can still tell "not specified" (None) apart from "the
            # default value was explicitly written in the sheet".
            "eco_precision": row.get("eco_precision", "").strip().lower() or None,
            "eco_radius_km": row.get("eco_radius_km", "").strip() or None,
            "eco_taxa": row.get("eco_taxa", "").strip() or None,

            # Replicate merging
            "merged_sample": row.get("merged_sample", "").strip() or None,
            "sample_type": (row.get("sample_type", "").strip().lower()
                            or _infer_sample_type(
                                row.get("is_control", "FALSE"),
                                row.get("control_type", "")
                            )),

            # Per-sample stage overrides (pipeline/TUI unification Phase C) --
            # let a batch row jump into a later pipeline stage for that one
            # library, e.g. to resume after a partial run or reclassify from
            # an existing MAF without re-screening/re-aligning. All optional;
            # a row with none of these behaves exactly as before this feature.
            "from_stage": row.get("from_stage", "").strip().lower() or None,
            "maf_path": row.get("maf_path", "").strip() or None,
            "taxid_file": row.get("taxid_file", "").strip() or None,
            "last_db_prefix": row.get("last_db_prefix", "").strip() or None,
            "skip_build_db": (
                _normalise_bool(row["skip_build_db"])
                if row.get("skip_build_db", "").strip() else None
            ),

            # Per-step Stage-0 preprocessing skip flags (dataset on-ramps
            # feature) -- each independently togglable, tri-state parsed
            # (None=absent/blank, True/False=explicit) via _parse_skip_flag()
            # rather than plain-bool _normalise_bool() so validate_batch_
            # metadata() can tell "absent" apart from "explicitly FALSE"
            # (needed for its bam_path guardrail) and flag genuine garbage
            # values instead of silently treating them as False. A row with
            # none of these behaves exactly as before this feature.
            "skip_adapter_trim": _parse_skip_flag(row.get("skip_adapter_trim", "")),
            "skip_merge": _parse_skip_flag(row.get("skip_merge", "")),
            "skip_dedup": _parse_skip_flag(row.get("skip_dedup", "")),
        }

        # Derive material_category if not explicit
        mat_cat = row.get("material_category", "").strip()
        sample["material_category"] = mat_cat or derive_material_category(sample["material_type"])

        # Platform flags
        sample["two_color_chemistry"] = is_two_color_platform(sample["platform"])
        a1, a2 = get_adapter_sequences(sample["platform"], sample["library_type"])
        sample["adapter1"] = a1
        sample["adapter2"] = a2

        samples.append(sample)

    return samples


# ---------------------------------------------------------------------------
# Validation
# ---------------------------------------------------------------------------

def sample_id_folder_problem(sample_id: Any) -> Optional[str]:
    """Why *sample_id* cannot be used as a per-sample folder/file name, or
    None if it can. Sample IDs become RunData/<id>/, Analyses/<id>/ and
    Libraries/<id>.fillet, so a separator would nest them, '..' or a leading
    '.' would escape or hide them, and control characters break paths."""
    s = "" if sample_id is None else str(sample_id)
    if not s.strip():
        return "it is empty"
    if "/" in s or "\\" in s:
        return "it contains a path separator ('/' or '\\')"
    if s.startswith("."):
        return "it starts with '.' (would be hidden, or '..' would leave the output folder)"
    if any(ord(c) < 32 or ord(c) == 127 for c in s):
        return "it contains control characters"
    return None


def sample_id_errors(sample_ids: List[Any], label: str = "sample ID") -> List[str]:
    """One error string per sample ID that cannot be used as a folder name."""
    errors = []
    for sid in sample_ids:
        problem = sample_id_folder_problem(sid)
        if problem:
            errors.append(f"{label} {sid!r} cannot be used as a folder name: {problem}")
    return errors


def validate_batch_metadata(samples: List[Dict[str, Any]]) -> List[str]:
    """Validate a list of sample dicts. Returns a list of error strings (empty = OK)."""
    errors: List[str] = []
    seen_ids: Set[str] = set()

    for s in samples:
        lid = s["library_id"]
        errors.extend(sample_id_errors([lid], "library_id"))
        if s.get("merged_sample"):
            errors.extend(sample_id_errors([s["merged_sample"]], "merged_sample"))
        if lid in seen_ids:
            errors.append(f"Duplicate library_id: {lid}")
        seen_ids.add(lid)

        # Require at least one input path
        if not s.get("r1_path") and not s.get("bam_path"):
            errors.append(f"{lid}: r1_path or bam_path is required")

        # Check file existence (warn only — paths may be relative to CWD)
        for field in ("r1_path", "r2_path", "bam_path"):
            p = s.get(field)
            if p and not Path(p).exists():
                errors.append(f"{lid}: {field} not found: {p}")

        # Platform check
        if not s.get("platform"):
            errors.append(f"{lid}: platform is not set (needed for poly-G detection)")

        # Control consistency
        if s["is_control"] and not s.get("control_type"):
            errors.append(f"{lid}: is_control=TRUE but control_type is blank")

        # sample_type must be a known value if explicit
        st = s.get("sample_type", "sample")
        if st and st not in _VALID_SAMPLE_TYPES:
            errors.append(
                f"{lid}: unknown sample_type '{st}' "
                f"(valid: {', '.join(sorted(_VALID_SAMPLE_TYPES))})"
            )

        # udg_treatment must be a known value if explicit (case-insensitive)
        ut_raw = s.get("udg_treatment", "none")
        ut = str(ut_raw).strip().lower() if ut_raw else "none"
        if ut and ut not in _VALID_UDG_TREATMENTS:
            errors.append(
                f"{lid}: unknown udg_treatment '{ut_raw}' "
                f"(valid: {', '.join(sorted(_VALID_UDG_TREATMENTS))})"
            )

        # damage_mode (per-library classifier damage mode) must be auto|ancient|modern if given
        _dm_err = damage_mode_error(s.get("damage_mode"), lid)
        if _dm_err:
            errors.append(_dm_err)

        # skip_adapter_trim/skip_merge/skip_dedup: must coerce to a real
        # bool (or be absent/None) -- a garbage value from _parse_skip_flag()
        # comes through unchanged as the original raw string, not silently
        # defaulted to False, so it's caught here with a clear message.
        _explicit_false_flags = []
        for _col in _SKIP_FLAG_COLUMNS:
            _v = s.get(_col)
            if _v is None:
                continue
            if not isinstance(_v, bool):
                errors.append(
                    f"{lid}: {_col} must be TRUE/FALSE (got {_v!r})"
                )
                continue
            if _v is False:
                _explicit_false_flags.append(_col)

        # BAM guardrail: BAM input never runs fastp/AdapterRemoval2 (see
        # preprocess_reads()), so these 3 flags structurally have no effect
        # for a bam_path row. An explicit FALSE (present in the source file
        # with a real FALSE value, not merely absent) suggests the user
        # believes setting it to FALSE will force re-trimming, which it
        # can't -- worth a warning, not a hard error (absent/blank flags on
        # a BAM row are the normal, expected case and must NOT warn).
        if s.get("bam_path") and _explicit_false_flags:
            warnings.warn(
                f"{lid}: bam_path is set but {', '.join(_explicit_false_flags)} "
                f"{'is' if len(_explicit_false_flags) == 1 else 'are'} explicitly "
                f"FALSE -- BAM input never runs fastp/AdapterRemoval2 regardless "
                f"of these flags; they have no effect for bam_path rows.",
                stacklevel=2,
            )

    # merged_sample: no library can appear in two different groups (impossible
    # since it's a single column per row, but validate for cross-library consistency)
    merged_groups: Dict[str, str] = {}  # lib_id → merged_sample name
    for s in samples:
        mg = s.get("merged_sample")
        if mg:
            merged_groups[s["library_id"]] = mg

    return errors


def get_merged_groups(samples: List[Dict[str, Any]]) -> Dict[str, List[Dict[str, Any]]]:
    """Return a mapping of merged_sample name → list of sample dicts in that group."""
    groups: Dict[str, List[Dict[str, Any]]] = {}
    for s in samples:
        mg = s.get("merged_sample")
        if mg:
            groups.setdefault(mg, []).append(s)
    return groups


# ---------------------------------------------------------------------------
# Template generator
# ---------------------------------------------------------------------------

_TEMPLATE_MANDATORY = {"library_id", "r1_path", "platform"}
_TEMPLATE_RECOMMENDED = {
    "sample_id", "r2_path", "sample_age_type", "material_type",
    "is_control", "control_type", "batch_id", "library_type",
}

_TEMPLATE_DESCRIPTIONS: Dict[str, str] = {
    "library_id":        "Unique ID for this sequencing library (required)",
    "sample_id":         "Biological sample / individual (may share across libraries)",
    "batch_id":          "Sequencing batch identifier for grouping",
    "platform":          "Sequencer model: NextSeq1000, NovaSeqX, MiSeq … (required)",
    "sequencing_type":   "PE (paired-end) or SE (single-end)",
    "library_type":      "shotgun | enriched | amplicon",
    "r1_path":           "Absolute path to R1 FASTQ.gz (required)",
    "r2_path":           "Absolute path to R2 FASTQ.gz (omit for SE)",
    "sample_age_type":   "ancient | modern",
    "material_type":     "bone | tooth | sediment | water | ice | other …",
    "material_category": "discrete | mixed | environmental (auto-derived if blank)",
    "is_control":        "TRUE if this is a control library",
    "control_type":      "field_negative | lab_negative_extraction | lab_positive …",
    "udg_treatment":     "none | full | partial | unknown — UDG library-prep treatment (default none)",
    "damage_mode":       "auto | ancient | modern — per-library damage-aware scoring; blank = run-wide setting (auto). Use modern for blanks / modern controls",
    "sample_type":       "sample | coprolite | sediment | peat | dental_calculus | bone | permafrost | extraction_blank | library_blank | field_blank | positive_ctrl (auto-derived if blank)",
    "merged_sample":     "Name of the merged group this library belongs to (blank = not merged)",
    "age_BP":            "Estimated age in years before present",
    "age_uncertainty":   "± years uncertainty on age_BP",
    "site_name":         "Site or locality name",
    "context":           "Stratigraphic / sampling context (e.g. Layer 3A)",
    "latitude":          "Decimal degrees (WGS84)",
    "longitude":         "Decimal degrees (WGS84)",
    "country":           "Country name",
    "region":            "Region / province / state",
    "group":             "Analysis group label (used by MetaMerge)",
    "notes":             "Free-text notes",
    "eco_precision":     "precise | site | local | region — how well is lat/lon known? (default site)",
    "eco_radius_km":     "Exact search radius in km, overrides eco_precision if set",
    "eco_taxa":          "Comma-separated taxa groups for ecological plausibility (default animals,plants)",
    "skip_adapter_trim": "TRUE/FALSE — skip fastp/AdapterRemoval2 adapter-trimming (already-trimmed FASTQ); no effect for BAM input (default FALSE)",
    "skip_merge":        "TRUE/FALSE — skip PE read merging (already-merged FASTQ); no effect for BAM input (default FALSE)",
    "skip_dedup":        "TRUE/FALSE — skip duplicate-read removal (already-deduped FASTQ); no effect for BAM input (default FALSE)",
    "include":           "TRUE/FALSE — FALSE rows are skipped by the pipeline",
}

_TEMPLATE_HEADERS = [
    "library_id", "sample_id", "batch_id",
    "platform", "sequencing_type", "library_type",
    "r1_path", "r2_path",
    "sample_age_type", "material_type", "material_category",
    "is_control", "control_type", "udg_treatment", "damage_mode", "sample_type", "merged_sample",
    "age_BP", "age_uncertainty", "site_name", "context",
    "latitude", "longitude", "country", "region",
    "eco_precision", "eco_radius_km", "eco_taxa",
    "group", "notes", "skip_adapter_trim", "skip_merge", "skip_dedup", "include",
]

_TEMPLATE_EXAMPLE: Dict[str, str] = {
    "library_id": "NHB-7-Lib1",
    "sample_id": "NHB-7",
    "batch_id": "Batch2026-05",
    "platform": "NextSeq1000",
    "sequencing_type": "PE",
    "library_type": "shotgun",
    "r1_path": "/data/fastq/NHB-7-Lib1_R1_001.fastq.gz",
    "r2_path": "/data/fastq/NHB-7-Lib1_R2_001.fastq.gz",
    "sample_age_type": "ancient",
    "material_type": "sediment",
    "material_category": "environmental",
    "is_control": "FALSE",
    "control_type": "",
    "udg_treatment": "none",
    "damage_mode": "",
    "sample_type": "sample",
    "merged_sample": "",
    "age_BP": "15000",
    "age_uncertainty": "500",
    "site_name": "My Cave Site",
    "context": "Layer 3A",
    "latitude": "54.5",
    "longitude": "-3.2",
    "country": "Canada",
    "region": "BC",
    "eco_precision": "site",
    "eco_radius_km": "",
    "eco_taxa": "animals,plants",
    "group": "Pleistocene",
    "notes": "Example row — delete before use",
    "skip_adapter_trim": "FALSE",
    "skip_merge": "FALSE",
    "skip_dedup": "FALSE",
    "include": "TRUE",
}


def write_metadata_template(path: str | Path, use_excel: bool = True) -> None:
    """Write an empty metadata template file to path.

    Excel output uses color-coded headers:
      - Dark blue / white bold  — mandatory columns
      - Teal / white bold       — recommended columns
      - Light grey / black      — optional columns
    Row 2 contains short inline descriptions of each column.
    Row 3 contains an example data row.
    """
    path = Path(path)
    if use_excel and path.suffix.lower() in (".xlsx", ".xls"):
        try:
            _write_excel_template(path)
            return
        except ImportError:
            pass

    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(_TEMPLATE_HEADERS)
        writer.writerow([_TEMPLATE_DESCRIPTIONS.get(h, "") for h in _TEMPLATE_HEADERS])
        writer.writerow([_TEMPLATE_EXAMPLE.get(h, "") for h in _TEMPLATE_HEADERS])


def _write_excel_template(path: Path) -> None:
    import openpyxl
    from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
    from openpyxl.utils import get_column_letter

    # Colour palette
    FILL_MANDATORY    = PatternFill("solid", fgColor="1F3864")   # dark navy
    FILL_RECOMMENDED  = PatternFill("solid", fgColor="1F6B6B")   # dark teal
    FILL_OPTIONAL     = PatternFill("solid", fgColor="D9D9D9")   # light grey
    FILL_DESC         = PatternFill("solid", fgColor="FFF2CC")   # pale yellow
    FILL_EXAMPLE      = PatternFill("solid", fgColor="EBF3E8")   # pale green

    FONT_MANDATORY    = Font(bold=True, color="FFFFFF", size=10)
    FONT_RECOMMENDED  = Font(bold=True, color="FFFFFF", size=10)
    FONT_OPTIONAL     = Font(bold=True, color="000000", size=10)
    FONT_DESC         = Font(italic=True, color="595959", size=9)
    FONT_EXAMPLE      = Font(color="000000", size=10)

    thin = Side(style="thin", color="AAAAAA")
    BORDER = Border(left=thin, right=thin, top=thin, bottom=thin)

    WRAP = Alignment(wrap_text=True, vertical="top")
    CENTER = Alignment(horizontal="center", vertical="center", wrap_text=True)

    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "Samples"

    # Row 1 — colour-coded headers
    ws.append(_TEMPLATE_HEADERS)
    for col_idx, h in enumerate(_TEMPLATE_HEADERS, start=1):
        cell = ws.cell(row=1, column=col_idx)
        if h in _TEMPLATE_MANDATORY:
            cell.fill = FILL_MANDATORY
            cell.font = FONT_MANDATORY
        elif h in _TEMPLATE_RECOMMENDED:
            cell.fill = FILL_RECOMMENDED
            cell.font = FONT_RECOMMENDED
        else:
            cell.fill = FILL_OPTIONAL
            cell.font = FONT_OPTIONAL
        cell.alignment = CENTER
        cell.border = BORDER

    # Row 2 — descriptions
    ws.append([_TEMPLATE_DESCRIPTIONS.get(h, "") for h in _TEMPLATE_HEADERS])
    for col_idx in range(1, len(_TEMPLATE_HEADERS) + 1):
        cell = ws.cell(row=2, column=col_idx)
        cell.fill = FILL_DESC
        cell.font = FONT_DESC
        cell.alignment = WRAP
        cell.border = BORDER

    # Row 3 — example data
    ws.append([_TEMPLATE_EXAMPLE.get(h, "") for h in _TEMPLATE_HEADERS])
    for col_idx in range(1, len(_TEMPLATE_HEADERS) + 1):
        cell = ws.cell(row=3, column=col_idx)
        cell.fill = FILL_EXAMPLE
        cell.font = FONT_EXAMPLE
        cell.border = BORDER

    # Row heights
    ws.row_dimensions[1].height = 24
    ws.row_dimensions[2].height = 52
    ws.row_dimensions[3].height = 18

    # Column widths — wider for path columns
    _WIDE = {"r1_path", "r2_path"}
    for col_idx, h in enumerate(_TEMPLATE_HEADERS, start=1):
        width = 28 if h in _WIDE else 18
        ws.column_dimensions[get_column_letter(col_idx)].width = width

    # Freeze header + description rows
    ws.freeze_panes = "A3"

    # Legend sheet
    ws_leg = wb.create_sheet("Legend")
    legend_rows = [
        ("Colour", "Meaning"),
        ("Dark blue header", "Mandatory — pipeline will fail without this column"),
        ("Teal header", "Recommended — strongly affects results quality"),
        ("Grey header", "Optional — improves reports and authenticity scoring"),
        ("Yellow row", "Column descriptions (do not edit)"),
        ("Green row", "Example data — replace or delete before running"),
    ]
    for r_idx, (col_a, col_b) in enumerate(legend_rows, start=1):
        ws_leg.cell(r_idx, 1, col_a)
        ws_leg.cell(r_idx, 2, col_b)
        if r_idx == 1:
            for c in (ws_leg.cell(r_idx, 1), ws_leg.cell(r_idx, 2)):
                c.font = Font(bold=True)
    ws_leg.column_dimensions["A"].width = 22
    ws_leg.column_dimensions["B"].width = 55

    wb.save(str(path))
