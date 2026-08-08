"""read_ledger — read-fate ledger: per-read pipeline history and sequence.

This module is being built incrementally across the read-fate ledger plan's
phases (see FILLET_READ_FATE_LEDGER_PLAN.md). Currently implements only the
Phase 3 retroactive-recovery helper for preprocessing-stage drops; the ledger
builder itself (LedgerRow, build_ledger(), write_ledger()) lands in Phase 5.
"""
from __future__ import annotations

from pathlib import Path
from typing import Dict, Iterator, Tuple


def _iter_fasta(path: Path) -> Iterator[Tuple[str, str]]:
    """Yield (read_id, sequence) pairs from a FASTA file, in file order,
    O(1) memory (one record buffered at a time)."""
    name = None
    seq_parts: list = []
    with path.open("r", encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq_parts)
                name = line[1:]
                seq_parts = []
            else:
                seq_parts.append(line)
        if name is not None:
            yield name, "".join(seq_parts)


def _iter_dropped_by_coiteration(parent_path: Path, child_path: Path) -> Iterator[Tuple[str, str]]:
    """Yield (read_id, sequence) for every record present in *parent_path*
    but absent from *child_path*, assuming *child_path* is an ORDER-
    PRESERVING subsequence of *parent_path* (true for every Fillet
    preprocessing stage -- each stage streams its input in order and writes
    kept records in the same order, never reordering or re-inserting).

    O(1) memory: two-pointer co-iteration, never buffers more than one
    record from each file at a time. This is the retroactive-recovery path
    for runs made before Phase 3's dropped_path/dropped_tsv_path tracking
    existed -- reconstructs the same information from files already on
    disk, no re-run required (read-fate ledger plan Part 1.2(c), Gap C6).
    """
    child_iter = _iter_fasta(child_path)
    next_child = next(child_iter, None)
    for read_id, seq in _iter_fasta(parent_path):
        if next_child is not None and next_child[0] == read_id:
            next_child = next(child_iter, None)
        else:
            yield read_id, seq
    if next_child is not None:
        # child had a record the parent didn't -- child is not actually an
        # order-preserving subsequence of parent (a real precondition
        # violation), surfaced rather than silently miscounting.
        raise ValueError(
            f"{child_path} is not an order-preserving subsequence of {parent_path} "
            f"(unexpected extra record: {next_child[0]!r})"
        )


def reconstruct_preprocess_drops(
    prep_dir: str | Path,
    sample_id: str,
) -> Iterator[Dict[str, str]]:
    """Retroactively recover adapter-remnant and dedup drops (read_id +
    sequence) for a sample preprocessed BEFORE Phase 3's live tracking
    (``track_read_fate``) existed, from files ``preprocess_reads()`` already
    leaves on disk: ``{sample_id}.trimmed.fasta`` (or ``.from_bam.fasta`` for
    BAM input) -> ``{sample_id}.adapter-checked.fasta`` ->
    ``{sample_id}.dedup.fasta``.

    Yields one dict per dropped read: ``{"read_id", "sequence",
    "dropped_at"}`` where ``dropped_at`` is ``"adapter_remnant"`` or
    ``"dedup"``. O(1) memory throughout (streaming generator, no full-file
    loads) -- suitable for tens-of-millions-of-reads samples.

    Handles the case where ``filter_adapters_fasta()`` removed zero reads: in
    that case ``adapter-checked.fasta`` is byte-identical in content to
    ``trimmed.fasta`` (``preprocess_reads()`` only advances its own internal
    ``work_fasta`` pointer past it when something was actually removed), so
    co-iterating still correctly yields zero drops rather than requiring
    special-casing which file was "really" used downstream.

    Missing files are handled gracefully: if ``adapter-checked.fasta``
    doesn't exist (``adapter_check`` was off for that run), that stage is
    skipped and dedup drops are recovered directly against the root FASTA
    instead. Only recovers read_id + sequence -- the richer detail live
    tracking captures (adapter pattern/offset/mismatches, duplicate_of) is
    not recoverable retroactively and is left blank by callers that need it.
    """
    prep_dir = Path(prep_dir)
    root = prep_dir / f"{sample_id}.trimmed.fasta"
    if not root.exists():
        root = prep_dir / f"{sample_id}.from_bam.fasta"
    checked = prep_dir / f"{sample_id}.adapter-checked.fasta"
    deduped = prep_dir / f"{sample_id}.dedup.fasta"

    if not deduped.exists():
        raise FileNotFoundError(f"dedup.fasta not found for {sample_id!r} under {prep_dir}")

    dedup_predecessor = checked if checked.exists() else root
    if not dedup_predecessor.exists():
        raise FileNotFoundError(
            f"neither adapter-checked.fasta nor a root (trimmed/from_bam) fasta "
            f"found for {sample_id!r} under {prep_dir}"
        )

    if checked.exists() and root.exists():
        for read_id, seq in _iter_dropped_by_coiteration(root, checked):
            yield {"read_id": read_id, "sequence": seq, "dropped_at": "adapter_remnant"}

    for read_id, seq in _iter_dropped_by_coiteration(dedup_predecessor, deduped):
        yield {"read_id": read_id, "sequence": seq, "dropped_at": "dedup"}
