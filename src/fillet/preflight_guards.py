"""Argument-only guards for ``fillet batch``, ``fillet metagenome`` and ``fillet classify``.

The checks that used to sit at the top of ``cmd_batch`` and ``cmd_metagenome`` live here so the
command line and the launch wizard run the very same code. Each function takes the parsed
``argparse.Namespace`` and returns ``(errors, warnings)``: lists of message texts without the
``Error: `` / ``Warning: `` prefix. The commands print the first error (the checks run in the order
the commands always applied them, so the first one is the one that was always reported) and then
return 1; warnings are printed before the run starts.

Nothing here prints, prompts, or writes. The only file access is the reading of the plausibility
inputs that ``fillet batch`` has always done up front.
"""
from __future__ import annotations

import argparse
from typing import List, Optional, Tuple

from . import palaeo_geo as _palaeo_geo

GuardResult = Tuple[List[str], List[str]]


def plausibility_input_error(args: argparse.Namespace) -> Optional[str]:
    """Load the researcher's plausibility inputs (--plausible-taxa / --plausible-taxon /
    --captive-prone / --never-implausible) once, up front. Returns an error message for the
    first bad input (to be printed as 'Error: ...'), or None when all are fine."""
    try:
        _palaeo_geo.validate_researcher_inputs(
            plausible_taxa_path=getattr(args, "plausible_taxa_path", None),
            plausible_taxa_extra=list(getattr(args, "plausible_taxon", None) or []),
            captive_prone_path=(getattr(args, "captive_prone_path", None)
                                if getattr(args, "captive_prone", True) else None),
            never_implausible_path=(getattr(args, "never_implausible_path", None)
                                    if getattr(args, "never_implausible", True) else None),
        )
    except ValueError as exc:
        return str(exc)
    from .cli import parse_gbif_basis
    try:
        parse_gbif_basis(getattr(args, "gbif_basis", None))
    except ValueError as exc:
        return "--gbif-basis: %s" % exc
    path = getattr(args, "plausibility_region", None)
    if path:
        from .wizard import regionmodel
        try:
            region = regionmodel.region_from_file(path)
        except (OSError, ValueError) as exc:
            return "--plausibility-region %s: %s" % (path, exc)
        if region.problems_blocking():
            return "--plausibility-region %s: %s" % (path, " ".join(region.problems_blocking()))
    return None


def batch_guard_errors(args: argparse.Namespace) -> GuardResult:
    """Guards of ``fillet batch`` (everything after ``--generate-template`` and before the prompt)."""
    errors: List[str] = []
    warnings: List[str] = []

    if not getattr(args, "metadata", None):
        errors.append("--metadata is required")
    if not getattr(args, "outdir", None):
        errors.append("--outdir is required")
    if not getattr(args, "nodes", None):
        errors.append("--nodes (NCBI nodes.dmp) is required")
    if (err := plausibility_input_error(args)) is not None:
        errors.append(err)

    _rlc = getattr(args, "refking_locus_cap", None)
    if _rlc is not None:
        if not getattr(args, "refking_locus_fix", False):
            errors.append("--refking-locus-cap requires --refking-locus-fix")
        elif _rlc < 1:
            errors.append("--refking-locus-cap must be >= 1")

    # These four are consumed only by _build_shared_db() in batch.py; the
    # --no-shared-db per-sample path never reaches it, so they would be
    # silently ignored -- same hard-error treatment as cmd_metagenome.
    if not getattr(args, "use_shared_db", True):
        _shared_db_only = [
            flag for flag, dest in (
                ("--anchor-pull", "anchor_pull"),
                ("--organelle-cap", "organelle_cap_override"),
                ("--organelle-diversity-n", "organelle_diversity_n_override"),
                ("--barcode-per-locus-cap", "barcode_per_locus_cap_override"),
                ("--refking-locus-fix", "refking_locus_fix"),
                ("--refking-locus-cap", "refking_locus_cap"),
            )
            if getattr(args, dest, None) not in (None, False)
        ]
        if _shared_db_only:
            errors.append(
                f"{', '.join(_shared_db_only)} only "
                f"{'works' if len(_shared_db_only) == 1 else 'work'} when 'fillet batch' "
                f"builds a shared LAST DB; with --no-shared-db "
                f"{'it' if len(_shared_db_only) == 1 else 'they'} would be silently "
                f"ignored. Drop --no-shared-db or remove "
                f"{'this flag' if len(_shared_db_only) == 1 else 'these flags'}."
            )

    # --threads-per-sample is accepted but 'fillet batch' runs every sample
    # sequentially with the full --threads count, so a value that implies
    # several parallel samples is warned about (defaults to None, so the
    # warning only fires for a flag the user actually typed).
    _tps = getattr(args, "threads_per_sample", None)
    if _tps is not None and _tps > 0 and args.threads // _tps > 1:
        warnings.append(
            f"--threads-per-sample {_tps} implies "
            f"{args.threads // _tps} parallel samples, but 'fillet batch' has no "
            f"concurrency support -- every sample runs sequentially using the "
            f"full --threads {args.threads}. --threads-per-sample has NO effect "
            f"here. Use 'fillet batch-metagenome' for real per-sample "
            f"concurrency."
        )
    return errors, warnings


def metagenome_guard_errors(args: argparse.Namespace) -> GuardResult:
    """Guards of ``fillet metagenome`` that only look at the arguments."""
    from .batchmeta import sample_id_errors

    errors: List[str] = []
    warnings: List[str] = []

    errors.extend(sample_id_errors([args.sample_id], "--sample-id"))

    # Validate input: need exactly one of --query, --fastq-r1, or --bam
    # (unless --from-stage is used, in which case --query may be auto-discovered)
    has_query = bool(getattr(args, "query", None))
    has_fastq = bool(getattr(args, "fastq_r1", None))
    has_bam = bool(getattr(args, "bam", None))
    has_from_stage = bool(getattr(args, "from_stage", None))
    if sum([has_query, has_fastq, has_bam]) == 0 and not has_from_stage:
        errors.append("provide one of --query, --fastq-r1, or --bam")
    if sum([has_query, has_fastq, has_bam]) > 1:
        errors.append("--query, --fastq-r1, and --bam are mutually exclusive")

    # --anchor-pull lives entirely inside the shared-DB build path of batch.py, which
    # 'fillet metagenome' never takes, so it would be silently ignored: hard error.
    if bool(getattr(args, "anchor_pull", False)):
        errors.append(
            "--anchor-pull is not supported by 'fillet metagenome' -- it only "
            "works on the shared-DB build path used by 'fillet batch'. Passing it "
            "here would be silently ignored (no anchor-pull would run), so this is "
            "a hard error instead. Use 'fillet batch' if you need anchor-pull -- "
            "'fillet batch-metagenome' does not support it either."
        )

    # Same root cause for the three per-library overrides below.
    _shared_db_only_flags = [
        ("--organelle-cap", "organelle_cap_override"),
        ("--organelle-diversity-n", "organelle_diversity_n_override"),
        ("--barcode-per-locus-cap", "barcode_per_locus_cap_override"),
    ]
    _passed_shared_db_only = [
        flag for flag, dest in _shared_db_only_flags
        if getattr(args, dest, None) is not None
    ]
    if _passed_shared_db_only:
        errors.append(
            f"{', '.join(_passed_shared_db_only)} {'is' if len(_passed_shared_db_only) == 1 else 'are'} "
            f"not supported by 'fillet metagenome' -- {'it' if len(_passed_shared_db_only) == 1 else 'they'} only "
            f"work on the shared-DB build path used by 'fillet batch'. Passing "
            f"{'it' if len(_passed_shared_db_only) == 1 else 'them'} here would be silently ignored, so this is "
            f"a hard error instead. Use 'fillet batch' if you need this."
        )
    return errors, warnings


def classify_guard_errors(args: argparse.Namespace) -> GuardResult:
    """Guards of ``fillet classify`` that only look at the arguments.

    ``cmd_classify`` has none of its own: argparse already requires ``--input`` and ``--outdir``,
    and every other problem surfaces while the inputs are read. The function exists so the three
    workflows can be validated through one interface.
    """
    return [], []
