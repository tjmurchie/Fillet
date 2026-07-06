#!/usr/bin/env python3
"""Build an order-diversity UniqWeight uniqueness index from a reference FASTA.

Standalone builder for the SQLite uniqueness index that ``fillet classify
--uniqweight`` / ``--uniqueness-index PATH`` consume. Normally the batch and
metagenome pipelines auto-build this at ``<last_db_prefix>.uniqueness.db`` when
``--uniqweight`` is passed; this script lets you build/rebuild/inspect one by hand.

The build is OOM-safe: Pass 1 is hash-sharded to fit ``--max-ram-gb`` (more
passes = slower, never OOM, never subsampled). Input is scoped to references
<= ``--scope-max-len`` bp by default (organellar genomes, rRNA, single-gene
fragments — the cross-order conserved-motif carriers), which keeps the distinct
k-mer key count (the one term sharding cannot shrink) within reach.

Example:
    python tools/build_uniweight_index.py \
        --fasta shared_last_db/batch_shared.combined.fa \
        --nodes /path/to/nodes.dmp \
        --output shared_last_db/batch_shared.uniqueness.db \
        --max-ram-gb 800
"""
import argparse
import sys
import tempfile
from pathlib import Path

# Allow running from a source checkout without an editable install.
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

from fillet.builddb import (  # noqa: E402
    build_uniqueness_index,
    extract_uniweight_scope,
    load_uniqueness_index,
    read_uniqueness_meta,
    _available_ram_gb,
)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", required=True, type=Path, help="Reference FASTA (headers '>ACC|taxid:NNN ...').")
    ap.add_argument("--output", required=True, type=Path, help="Destination .uniqueness.db SQLite path.")
    ap.add_argument("--nodes", type=Path, default=None,
                    help="NCBI nodes.dmp. Required for order-diversity mode (omit for legacy taxid-count).")
    ap.add_argument("--diversity-rank", default="order",
                    help="Taxonomic rank for the uniqueness denominator (default: order). "
                         "Use '' with --nodes omitted for legacy taxid-count.")
    ap.add_argument("--scope-max-len", type=int, default=300_000,
                    help="Only index references <= this many bp (default 300000; 0 = no scoping).")
    ap.add_argument("--max-ram-gb", type=float, default=None,
                    help="RAM budget for the sharded build (default: 60%% of available).")
    ap.add_argument("--k", type=int, default=21)
    ap.add_argument("--window", type=int, default=50)
    args = ap.parse_args()

    if not args.fasta.exists():
        sys.exit(f"FASTA not found: {args.fasta}")
    diversity_rank = args.diversity_rank or None
    if diversity_rank and not args.nodes:
        sys.exit("--diversity-rank requires --nodes (taxonomy for rank-ancestor mapping). "
                 "Pass --diversity-rank '' to build a legacy taxid-count index instead.")

    max_ram_gb = args.max_ram_gb if args.max_ram_gb is not None else max(1.0, _available_ram_gb() * 0.60)

    build_fasta = args.fasta
    scope_tmp: Path | None = None
    if args.scope_max_len and args.scope_max_len > 0:
        scope_tmp = Path(tempfile.mkdtemp()) / "uq_scope.fa"
        n_in, n_out, nb = extract_uniweight_scope(args.fasta, scope_tmp, max_len=args.scope_max_len)
        print(f"[scope] kept {n_out:,}/{n_in:,} refs <= {args.scope_max_len:,} bp "
              f"({nb / (1024 ** 3):.2f} GB)", flush=True)
        if n_out == 0:
            sys.exit("Scope is empty — no references under the length cutoff. "
                     "Raise --scope-max-len or pass --scope-max-len 0.")
        build_fasta = scope_tmp

    print(f"[build] rank={diversity_rank or 'taxid-count'} k={args.k} window={args.window} "
          f"max_ram_gb={max_ram_gb:.0f}", flush=True)
    n_rows = build_uniqueness_index(
        build_fasta, args.output,
        nodes_path=args.nodes, diversity_rank=diversity_rank,
        k=args.k, window_size=args.window, max_ram_gb=max_ram_gb, verbose=True,
    )
    if scope_tmp is not None:
        scope_tmp.unlink(missing_ok=True)

    con = load_uniqueness_index(args.output)
    if con is None:
        sys.exit(f"Built index at {args.output} failed to load back as a valid SQLite uniqueness DB.")
    meta = read_uniqueness_meta(con)
    con.close()
    print(f"[done] {args.output}  rows={n_rows:,}  meta={meta}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
