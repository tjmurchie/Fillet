"""Post-hoc soft-clip recovery for aDNA damage ASSESSMENT ONLY.

RELIC-LCA holistic-fix engagement, "Cluster 3 — LAST terminal-trimming" fix. See
``/tmp/cluster3_last_trimming_investigation.md`` (Opus) and
``/tmp/cluster3_last_trimming_review_fable.md`` (Fable, adversarial review) for the full
investigation this module implements Option 1 of.

SCOPE: the problem below exists only under LOCAL alignment. Fillet's default is whole-read
alignment (``lastal -T 1``), which does not clip read termini, so this recovery is opt-in
(off by default) and relevant only for ``--no-last-whole-read`` (``-T 0``) runs. All
magnitudes in this module were measured on local alignments.

THE PROBLEM (settled, not re-derived here): LAST's local alignment (``-T 0``) combined
with Fillet's own ``nt_adna.train`` scoring matrix makes it near-impossible for the
FIRST 1-3 aligned positions of a hit to contain a mismatch -- a structural property of
Smith-Waterman local alignment, confirmed on millions of real alignment blocks (aligned
position-1 any-mismatch rate ~0.00004, a hard zero for ACGT-vs-ACGT pairs). Every real
deamination-driven mismatch at those positions is therefore soft-clipped OUT of the
alignment before Fillet ever sees it, so every consumer of ``Hit.qseq``/``Hit.sseq``
under-reports terminal damage -- sometimes by a large factor (1.7-1.9x on real production
data in both investigations' measurements).

THE FIX (Option 1, endorsed by both the investigation and its adversarial review):
reconstruct the clipped columns post-hoc from information already available --
- the ORIGINAL read sequence (already in memory via ``ReadAssignment.read_sequence`` /
  ``classify_read(sequence=...)``  -- no new I/O), and
- the flanking REFERENCE bases (fetched via ``blastdbcmd -entry_batch ... range strand``
  against the real NT BLAST DB Fillet already depends on -- NOT MAF-self-reference
  reconstruction, which both investigations found leaves 23-25% of flanks unrecoverable).

...and feed the RECOVERED (extended) qseq/sseq into damage-ASSESSMENT functions only
(``compute_read_damage``, ``_terminal_and_interior_counts``, ``compute_damage_pattern``,
and their downstream reporting consumers). Production alignment (``lastal -T 1`` whole-read by default,
or ``-T 0`` local with ``--no-last-whole-read``; ``nt_adna.train``) and every classification/scoring/candidate-selection code path's OWN
LOGIC are completely untouched by this module (verified independently by two adversarial
reviews at the AST/function-body level) -- the alignment used to decide `assigned_taxid`
never changes, and neither does the candidate-widening/damage-corrected-pident mechanism's
own code.

NOT "zero classification risk" overall, though -- that claim (an earlier draft of this
docstring) is overstated and has been corrected. What IS true: this module cannot change
classification for a sample that stays non-ancient (``is_ancient=False`` both before and
after recovery is enabled), because the damage-aware candidate-widening/pident-correction
code paths this module feeds are only ever reached when ``is_ancient=True``. What is NOT
true is that nothing downstream of this module ever changes on a genuinely ancient/damaged
sample:

- Recovering previously-invisible terminal damage signal can correctly flip a sample's
  own ``is_ancient`` decision (comparing its whole-sample ``mean_damage_score`` against
  ``ancient_damage_threshold``, default 0.05) from False to True. This is the INTENDED
  effect of fixing an under-reporting bug, not a side effect to be avoided -- but once it
  happens, the pre-existing (untouched) antiquity-aware candidate-widening/damage-adjusted-
  bitscore mechanism activates for the FIRST time on that sample, and measurably reassigns
  a real minority of reads -- ~1.6-1.7% on the original validation's own head-of-file
  slice (independently reproduced by two adversarial reviews), and 1.5-3.0% across
  additional independently-tested real slices from other regions of the same production
  file -- a real, correct, classification-affecting consequence of correctly detecting
  antiquity, not a bug in this module or in the candidate-widening code it activates.
- Independently of ``is_ancient``, a taxon's ``composite_authenticity`` score can cross the
  CLI's ``min_composite_authenticity`` output floor once its damage evidence is correctly
  recovered -- causing a previously-filtered/invisible taxon to newly appear in the final
  report. This has been observed on real data even with candidate-widening held OFF
  (``damage_mode="modern"``, so ``is_ancient`` can never fire): a taxon's composite score
  moved from just below the default 0.20 floor to just above it, and it appeared in the ON
  run's output but not the OFF run's. Also intended and correct, but real, and worth
  stating plainly rather than leaving implied as purely cosmetic/reporting-only.

Whether either of the above actually happens for a given real sample depends entirely on
how close that sample's TRUE damage level sits to the relevant threshold (the antiquity
gate, the composite-authenticity floor, or an authenticity-tier evidence-line boundary --
see ``summarize_assignments``' tiering logic) -- this can be knife-edge-close for real data.
An earlier validation pass characterized this module's real-data effect as an
"is_ancient flips in every case" / "ALL taxa move up exactly one tier" behavior; that
characterization does NOT generalize -- it was a property of the specific validation
slices tested, not a general property of the fix. Independent re-testing on additional
real slices of the SAME production file found mean-damage-score increases ranging from
roughly 1.3x to 5x depending on which reads were sampled, with the post-recovery value
landing anywhere from just below to a few percent above the antiquity threshold --
including cases where the SAME file region flipped ``is_ancient`` at one sample size and
did not flip at a smaller sub-sample of that same region. Deliberately NOT cited here: an
exact multiplier or crossing-margin tied to one specific named slice/byte-offset/sample-
size combination as if it were a fixed, reproducible fact -- during this module's own
review process, two independent, careful adversarial re-derivations that each believed
they were testing the identical shipped code against the identical slice reached opposite
``is_ancient`` conclusions (investigated; most consistent with a transient measurement/
environment artifact from concurrent review activity on a shared, non-isolated checkout,
not a real code-behavior or configuration difference -- see
``/tmp/cluster3_polish_round_log.md`` item 4 for the investigation). Regardless of that
mystery's exact cause, the disagreement itself is the right lesson: a single named data
point this close to a knife-edge threshold is fragile enough that citing its exact number
invites false confidence. The correct, general, robust characterization: recovery
correctly restores previously-lost damage signal; whether that signal crosses any
downstream decision threshold depends on how close the specific sample already was to that
threshold and exactly which reads / how much of the file were sampled -- not on a fixed
multiplier or guaranteed direction for a given region of a given file.

Two REQUIRED safety mechanisms (Fable's review found these; they are not optional):

1. Length cap. Fable measured that clips of 1-3bp are 2-4x damage-enriched (real
   deamination trimming) but clips >=6bp are NOT more enriched than background (3.5% vs
   3.15% on real data). CORRECTION (an earlier draft of this docstring said long clips
   are therefore "more likely adapter/chimeric/divergence artifacts than damage" -- a
   follow-up real-data measurement did not support that specific framing): the actual
   reference-flank content behind real >=6bp clips on damaged production data has a LOW
   non-damage mismatch rate (0.00-0.036), not the ~0.5-0.6 rate genuine adapter/chimeric
   contamination would show -- i.e. on this data, long clips mostly carry genuine
   homology/real damage signal, not junk. Splicing them back in anyway is still not
   done, because the cap is kept as the CONSERVATIVE choice (protects against the cases,
   such as residual library adapter, where a long clip genuinely ISN'T real homology) at
   the cost of discarding some real signal on the cases where it is -- not because long
   clips are predominantly junk on this data. This module recovers a side's clip IN FULL
   when its length is within ``max_clip`` (config-driven, defaults to the same
   ``n_term`` damage-assessment functions already use), or NOT AT ALL when it exceeds
   the cap -- a binary per-side decision, not a partial window, trading away some real
   signal for safety on the whole clip, not just its distal end.

2. Identity sanity check. Even within the length cap, a recovered flank is only trusted
   when it doesn't contain more than ``max_other_mismatches`` non-damage-explained
   substitutions (i.e. mismatches other than ref-C/query-T at the 5' end or ref-G/query-A
   at the 3' end) -- otherwise it is more likely a chimeric/adapter tail than real
   homology, and is dropped (falling back to aligned-only for that side of that read).

KNOWN LIMITATION (real, documented, matches known field practice for other post-hoc aDNA
damage tools -- not unique to this implementation): neither safety mechanism above
reliably catches a 1-3bp adapter/library remnant that survived upstream trimming. The
identity check is PROVABLY VACUOUS at a 1bp recovered clip (a single base can have at
most 1 mismatch, so ``other_mismatches <= max_other_mismatches`` (default 1) is always
true there), and 1bp is also the single most common recovered clip length (~30% of
recovered sides on real data). The length cap doesn't help at such short lengths either.
This means upstream adapter trimming (fastp or equivalent) is load-bearing for this
feature's damage-estimate accuracy on REAL (non-simulated) data -- gargammel-simulated
validation data has no adapters at all, so it never exercises or reveals this failure
mode.

A further, explicitly accepted limitation (both investigations agree this is fine, not to
be "fixed"): the recovery is provably EXACT only when the true end-to-end alignment has
no indel within the recovered region -- always true for pure deamination-driven
substitutions, not guaranteed for a read with a genuine terminal indel. Not handled here.

Coordinate math (verified by hand against both investigations' independently-verified
recovery scripts -- ``/tmp/c3trim/real_recover.py`` and
``/tmp/c3trim_review/real_check.py`` -- and re-confirmed empirically against the real
production NT BLAST DB's own blastdbcmd batch-range/strand behavior; see
``compute_flank_requests`` for the derivation): letting ``L = qstart-1`` (5' clip length)
and ``R = qlen-qend`` (3' clip length), both from :class:`fillet.io.Hit`'s own 1-based,
already-original-read-oriented fields --

- ``query_strand == "+"``: 5' flank ref range = ``(sstart-L)..(sstart-1)``, strand=plus.
                            3' flank ref range = ``(send+1)..(send+R)``,  strand=plus.
- ``query_strand == "-"``: 5' flank ref range = ``(send+1)..(send+L)``,  strand=minus.
                            3' flank ref range = ``(sstart-R)..(sstart-1)``, strand=minus.

In BOTH cases blastdbcmd's own ``-strand minus`` output (read left-to-right) zips
directly, IN ORDER, with ``read[0:L]`` (5') / ``read[qlen-R:qlen]`` (3') -- letting
blastdbcmd do the reverse-complementation removes an entire class of potential bugs from
this module (both investigations flag prior history of exactly this kind of minus-strand
bug in ``io.py``).

IMPORTANT blastdbcmd footgun discovered while building this module (not documented in
either prior investigation, confirmed by direct testing against the real production NT
BLAST DB): an out-of-range ``-range``/entry_batch request does NOT error or get skipped
-- it silently returns the ENTIRE unranged sequence instead, with a defline that lacks
the range suffix. If unguarded, this could splice a multi-kilobase "flank" onto a 2bp
clip. This module defends against it twice: (a) every request is bounds-checked against
``Hit.slen`` before being issued at all, and (b) every returned FASTA record's defline is
required to EXACTLY match the requested ``accession:start-stop`` (or
``accession:cstop-start`` for minus strand) token, and its sequence length must exactly
equal the requested range length, before it is trusted -- a record failing either check
is treated as "not recoverable", never as a large accidental flank.
"""

from __future__ import annotations

import logging
import os
import re
import subprocess
import tempfile
from dataclasses import dataclass, field
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

from .io import Hit, _bare_accession

log = logging.getLogger(__name__)

# Default per-call blastdbcmd timeout. Generous but bounded -- a batch that times out is
# treated exactly like a batch that returned nothing (safe, silent fallback to
# aligned-only for every request in it), never as a hard failure of classification.
DEFAULT_BLASTDBCMD_TIMEOUT_SEC = 180.0

# Default number of flank requests per blastdbcmd -entry_batch call. Keeps the entry
# file and subprocess I/O bounded regardless of how large the caller's read buffer is.
DEFAULT_BATCH_SIZE = 20_000


@dataclass(frozen=True)
class FlankRequest:
    """One (accession, forward-strand range, strand) flank to fetch via blastdbcmd."""

    accession: str
    start: int  # 1-based inclusive, forward-strand reference coordinate
    stop: int  # 1-based inclusive, forward-strand reference coordinate, >= start
    strand: str  # "plus" | "minus"

    @property
    def key(self) -> Tuple[str, int, int, str]:
        return (self.accession, self.start, self.stop, self.strand)

    def entry_batch_line(self) -> str:
        return f"{self.accession} {self.start}-{self.stop} {self.strand}"

    def expected_header_token(self) -> str:
        """The exact ``id:range`` token blastdbcmd's FASTA defline carries for this
        request (empirically confirmed against the real production NT BLAST DB -- plus
        strand: ``ACC:START-STOP``; minus strand: ``ACC:cSTOP-START``, "c" for
        "complement", stop/start swapped)."""
        if self.strand == "minus":
            return f"{self.accession}:c{self.stop}-{self.start}"
        return f"{self.accession}:{self.start}-{self.stop}"


def compute_flank_requests(
    h: Hit, max_clip: int
) -> Tuple[Optional[FlankRequest], Optional[FlankRequest]]:
    """Compute the (5' flank request, 3' flank request) needed to recover *h*'s clips.

    Returns ``(None, None)`` (or ``None`` for just one side) whenever that side isn't
    recoverable at all: no ``query_strand`` (non-LAST-sourced hit), missing coordinate
    fields, a zero clip, a clip exceeding ``max_clip`` (safety mechanism #1), or a range
    that would run outside ``[1, h.slen]`` (short reference / contig-end case -- the
    gapless-termini/short-contig limitation both investigations flag as accepted, not
    fixed; also the guard against blastdbcmd's out-of-range fallback behavior, see
    module docstring).
    """
    if h.query_strand not in ("+", "-"):
        return None, None
    if h.qstart is None or h.qend is None or h.qlen is None:
        return None, None
    if h.sstart is None or h.send is None:
        return None, None
    left = h.qstart - 1
    right = h.qlen - h.qend
    slen = h.slen
    acc = _bare_accession(h.subject_id)

    def _bounded(start: int, stop: int) -> bool:
        if start < 1 or stop < start:
            return False
        if slen is not None and slen > 0 and stop > slen:
            return False
        return True

    req5: Optional[FlankRequest] = None
    if 0 < left <= max_clip:
        if h.query_strand == "+":
            start, stop, strand = h.sstart - left, h.sstart - 1, "plus"
        else:
            start, stop, strand = h.send + 1, h.send + left, "minus"
        if _bounded(start, stop):
            req5 = FlankRequest(acc, start, stop, strand)

    req3: Optional[FlankRequest] = None
    if 0 < right <= max_clip:
        if h.query_strand == "+":
            start, stop, strand = h.send + 1, h.send + right, "plus"
        else:
            start, stop, strand = h.sstart - right, h.sstart - 1, "minus"
        if _bounded(start, stop):
            req3 = FlankRequest(acc, start, stop, strand)

    return req5, req3


def _parse_fasta_records(text: str) -> Iterable[Tuple[str, str]]:
    """Yield (defline_without_leading_gt, sequence) pairs from FASTA text."""
    header: Optional[str] = None
    buf: List[str] = []
    for line in text.splitlines():
        if line.startswith(">"):
            if header is not None:
                yield header, "".join(buf)
            header = line[1:]
            buf = []
        elif header is not None:
            buf.append(line.strip())
    if header is not None:
        yield header, "".join(buf)


def _split_multi_defline(defline: str) -> List[str]:
    """Split a (possibly NT-merged-identical-sequence) FASTA defline into its
    constituent per-accession sub-deflines.

    NCBI's NT database deduplicates identical sequences: when several accessions share
    byte-identical underlying bases, they are stored under ONE OID with multiple
    deflines. ``blastdbcmd -outfmt %f`` renders every one of those accessions'
    deflines concatenated onto a SINGLE header line (confirmed against the real
    production NT BLAST DB, real accession KX278580.1), e.g.::

        JF314428.1:10-15 Spermophilus parryii ... >JF314429.1 Spermophilus parryii ...
        >JF314430.1 Spermophilus parryii ... >KX278580.1 Urocitellus parryii ...

    -- only the FIRST ("primary") accession's sub-defline carries the requested
    ``:range`` token; every other ("secondary") accession's sub-defline is bare (no
    range suffix), even though the returned bases are that record's own flank too
    (the whole point of the merge is that the sequence is identical). Splitting on
    ``" >"`` recovers each sub-defline (the leading ``>`` of the record itself has
    already been stripped by :func:`_parse_fasta_records`).
    """
    return defline.split(" >")


# Matches a blastdbcmd ``id:range`` header token -- plus strand ``ACC:START-STOP`` or
# minus strand ``ACC:cSTOP-START`` (``c`` for "complement") -- see
# :meth:`FlankRequest.expected_header_token`. Deliberately requires the WHOLE token to
# match (``$`` anchor): a bare accession with no range suffix at all (a secondary
# sub-defline, or blastdbcmd's out-of-range whole-sequence fallback) correctly fails to
# parse rather than silently matching part of itself.
_RANGE_TOKEN_RE = re.compile(r"^([^:\s]+):(c?)(\d+)-(\d+)$")


def _parse_range_token(token: str) -> Optional[Tuple[str, int, int, str]]:
    """Parse a blastdbcmd ``id:range`` header token into the ``(accession, start, stop,
    strand)`` it actually names, on a FORWARD-strand coordinate basis (``start <=
    stop`` always, even for a minus-strand ``cSTOP-START`` token).

    Returns ``None`` when *token* has no range suffix at all -- there is then nothing
    to validate a secondary-defline match against, so the caller must not guess.
    """
    m = _RANGE_TOKEN_RE.match(token)
    if not m:
        return None
    accession, comp, a, b = m.group(1), m.group(2), int(m.group(3)), int(m.group(4))
    if comp:
        return accession, b, a, "minus"
    return accession, a, b, "plus"


def fetch_flanks(
    blastdbcmd_bin: str,
    db_name: str,
    requests: Sequence[FlankRequest],
    env: Dict[str, str],
    timeout: float = DEFAULT_BLASTDBCMD_TIMEOUT_SEC,
) -> Dict[Tuple[str, int, int, str], str]:
    """Run ONE batched ``blastdbcmd -entry_batch`` call for *requests*.

    Returns ``{request.key: flank_sequence}`` for every request blastdbcmd resolved
    AND that passed the defensive defline/length check (see module docstring for why
    that check exists -- it is not optional). Missing/rejected requests are simply
    absent from the returned dict; callers must treat an absent key as "not
    recoverable, fall back to aligned-only", never as an error.

    A timeout, a missing binary, or any I/O failure returns an empty dict rather than
    raising -- damage recovery is a reporting-accuracy enhancement, never allowed to
    take down a production classification run.
    """
    if not requests:
        return {}
    # Dedupe -- many reads can legitimately request the identical (accession, range,
    # strand) flank (dense read tiling over one reference locus).
    unique: Dict[Tuple[str, int, int, str], FlankRequest] = {r.key: r for r in requests}
    expected: Dict[str, FlankRequest] = {
        r.expected_header_token(): r for r in unique.values()
    }
    entry_file = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="w", suffix=".txt", delete=False
        ) as fh:
            entry_file = fh.name
            for r in unique.values():
                fh.write(r.entry_batch_line() + "\n")
        try:
            result = subprocess.run(
                [blastdbcmd_bin, "-db", db_name, "-entry_batch", entry_file, "-outfmt", "%f"],
                env=env, capture_output=True, text=True, timeout=timeout,
            )
        except subprocess.TimeoutExpired:
            log.warning(
                "damage_recovery.fetch_flanks: blastdbcmd -entry_batch timed out after "
                "%ss on a batch of %d flank requests -- recovery skipped for this batch "
                "(falls back to aligned-only, identical to pre-recovery behavior).",
                timeout, len(unique),
            )
            return {}
        except OSError as exc:
            log.warning(
                "damage_recovery.fetch_flanks: failed to run blastdbcmd (%s) -- "
                "recovery skipped for this batch.", exc,
            )
            return {}

        # Secondary-defline fallback index (module docstring "completeness" note /
        # _split_multi_defline): bare accession -> pending requests with that
        # accession, so a record whose PRIMARY token doesn't match any request can
        # still be matched via an NT-merged-identical-sequence SECONDARY defline.
        by_accession: Dict[str, List[FlankRequest]] = {}
        for r in unique.values():
            by_accession.setdefault(r.accession, []).append(r)

        out: Dict[Tuple[str, int, int, str], str] = {}
        for defline, seq in _parse_fasta_records(result.stdout):
            if not defline:
                continue
            sub_deflines = _split_multi_defline(defline)
            token = sub_deflines[0].split(None, 1)[0]
            req = expected.get(token)
            if req is not None:
                expected_len = req.stop - req.start + 1
                if len(seq) != expected_len:
                    log.debug(
                        "damage_recovery.fetch_flanks: length mismatch for %s "
                        "(expected %d, got %d) -- dropping, not recovering.",
                        token, expected_len, len(seq),
                    )
                    continue
                out[req.key] = seq.upper()
                continue
            # Primary token didn't match any pending request by its OWN accession.
            # Includes blastdbcmd's out-of-range fallback (whole, un-ranged
            # sequence -- defline has no recognizable range suffix at all) -- but
            # before giving up, check whether one of the requested accessions
            # appears as a SECONDARY defline instead (NT merged-identical-sequence
            # record; only the primary accession's sub-defline gets the range
            # token, even though the bases are, by construction of the merge,
            # identical for every accession sharing the OID).
            #
            # Parse the ACTUAL (accession, start, stop, strand) the primary token
            # says this record's bases were fetched for, and accept a pending
            # SECONDARY-accession request only when its OWN requested (start, stop,
            # strand) is EXACTLY EQUAL to that -- not merely same-LENGTH. This is
            # strictly more precise than a same-length uniqueness guard: two
            # pending requests for the same secondary accession can never both
            # equal the one actual range/strand on the token (FlankRequest.key
            # already makes (accession, start, stop, strand) unique per request),
            # so this can never be ambiguous the way length-only matching was, and
            # it also structurally closes a cross-request hole a length-only guard
            # could not: a request for one accession that happens to share a
            # SECONDARY's length but NOT its range/strand is now correctly
            # rejected even when it would have been the sole same-length
            # candidate under the old guard (e.g. a wrong-OID mis-resolution that
            # happens to return a merged record carrying one of the requester's
            # OTHER pending secondaries as a coincidental same-length sibling).
            parsed = _parse_range_token(token)
            if parsed is not None:
                _primary_acc, start, stop, strand = parsed
                if len(seq) == stop - start + 1:
                    for part in sub_deflines[1:]:
                        sub_token = part.split(None, 1)[0] if part else ""
                        acc = sub_token.split(":", 1)[0]
                        if not acc:
                            continue
                        for r in by_accession.get(acc, ()):
                            if r.key in out:
                                continue
                            if (r.start, r.stop, r.strand) == (start, stop, strand):
                                out[r.key] = seq.upper()
                                log.debug(
                                    "damage_recovery.fetch_flanks: resolved %s "
                                    "via a SECONDARY defline on a merged-"
                                    "identical-sequence record (primary "
                                    "accession was %s; requested range/strand "
                                    "matched exactly).", r.accession, _primary_acc,
                                )
        if result.returncode != 0 and not out:
            log.debug(
                "damage_recovery.fetch_flanks: blastdbcmd exited %s with zero usable "
                "records for a batch of %d requests (stderr: %s).",
                result.returncode, len(unique), (result.stderr or "").strip()[:500],
            )
        return out
    except Exception as exc:  # pragma: no cover - defensive, never fatal
        log.warning("damage_recovery.fetch_flanks: unexpected error (%s) -- recovery "
                    "skipped for this batch.", exc)
        return {}
    finally:
        if entry_file is not None:
            try:
                os.unlink(entry_file)
            except OSError:
                pass


# Damage-permitted substitutions, keyed by which terminus the flank belongs to --
# these do NOT count against the identity sanity check (safety mechanism #2).
_DAMAGE_PERMITTED = {
    "5p": ("C", "T"),  # ref C -> query T
    "3p": ("G", "A"),  # ref G -> query A
}


def _other_mismatches(read_bases: str, ref_bases: str, terminus: str) -> int:
    permitted_ref, permitted_q = _DAMAGE_PERMITTED[terminus]
    n = 0
    for qb, rb in zip(read_bases.upper(), ref_bases.upper()):
        if qb not in "ACGT" or rb not in "ACGT":
            continue  # ambiguous base -- neither a match nor a countable mismatch
        if qb == rb:
            continue
        if rb == permitted_ref and qb == permitted_q:
            continue  # damage-explained substitution -- exempt from the sanity check
        n += 1
    return n


@dataclass
class RecoveryResult:
    """The recovered/extended alignment columns for one hit's damage assessment."""

    qseq_ext: str
    sseq_ext: str
    recovered_left: int = 0
    recovered_right: int = 0

    @property
    def changed(self) -> bool:
        return self.recovered_left > 0 or self.recovered_right > 0


def recover_columns(
    h: Hit,
    read_sequence: str,
    flank_cache: Dict[Tuple[str, int, int, str], str],
    max_clip: int,
    max_other_mismatches: int = 1,
) -> RecoveryResult:
    """Splice recovered flank columns onto *h*'s aligned qseq/sseq, when available and
    plausible.

    ``read_sequence`` must be the FULL original (untrimmed) read for this exact
    physical read -- callers already have this for free via
    ``ReadAssignment.read_sequence`` / ``classify_read(sequence=...)``, so no
    re-parsing or ID-collision disambiguation is needed here (unlike ad hoc validation
    scripts working from a raw FASTA).

    Falls back to the ORIGINAL (unmodified) ``h.qseq``/``h.sseq`` -- i.e.
    ``RecoveryResult.changed == False`` -- for any side that isn't requestable
    (`compute_flank_requests` returned None), wasn't in *flank_cache* (blastdbcmd
    didn't resolve it / batch timed out / out-of-range), or fails the identity sanity
    check (safety mechanism #2). This function performs NO subprocess calls itself --
    it only consumes an already-populated cache, so it's cheap enough to call per read.
    """
    qseq = h.qseq or ""
    sseq = h.sseq or ""
    if not qseq or not sseq or h.qlen is None or h.qstart is None or h.qend is None:
        return RecoveryResult(qseq_ext=qseq, sseq_ext=sseq)

    req5, req3 = compute_flank_requests(h, max_clip)
    left_prefix = ""
    left_ref_prefix = ""
    recovered_left = 0
    if req5 is not None:
        flank = flank_cache.get(req5.key)
        left = h.qstart - 1
        if flank is not None and len(flank) == left:
            read_bases = read_sequence[:left]
            if len(read_bases) == left and _other_mismatches(read_bases, flank, "5p") <= max_other_mismatches:
                left_prefix = read_bases
                left_ref_prefix = flank
                recovered_left = left

    right_suffix = ""
    right_ref_suffix = ""
    recovered_right = 0
    if req3 is not None:
        flank = flank_cache.get(req3.key)
        right = h.qlen - h.qend
        if flank is not None and len(flank) == right:
            read_bases = read_sequence[len(read_sequence) - right:] if right else ""
            if len(read_bases) == right and _other_mismatches(read_bases, flank, "3p") <= max_other_mismatches:
                right_suffix = read_bases
                right_ref_suffix = flank
                recovered_right = right

    if recovered_left == 0 and recovered_right == 0:
        return RecoveryResult(qseq_ext=qseq, sseq_ext=sseq)

    return RecoveryResult(
        qseq_ext=left_prefix + qseq + right_suffix,
        sseq_ext=left_ref_prefix + sseq + right_ref_suffix,
        recovered_left=recovered_left,
        recovered_right=recovered_right,
    )


@dataclass
class FlankRecoverer:
    """Batched flank fetcher + splicer, wired into a RelicLCAClassifier instance.

    Owns the blastdbcmd binary/db configuration and a per-batch cache. Callers
    (`RelicLCAClassifier`'s streaming loops) are responsible for calling
    :meth:`prefetch_batch` on a bounded window of reads BEFORE calling
    :meth:`recover` for any read in that window -- `recover` itself performs no I/O, so
    calling it without a prior `prefetch_batch` simply yields no recovery for that read
    (safe, silent fallback), never a slow per-read subprocess call. This split is what
    keeps blastdbcmd usage batched ("-entry_batch ... for performance rather than one
    blastdbcmd call per read") at production scale (millions of reads).
    """

    blastdbcmd_bin: str
    db_name: str
    blast_db_dir: str
    max_clip: int = 5
    max_other_mismatches: int = 1
    timeout: float = DEFAULT_BLASTDBCMD_TIMEOUT_SEC
    batch_size: int = DEFAULT_BATCH_SIZE
    _cache: Dict[Tuple[str, int, int, str], str] = field(default_factory=dict)
    n_batches: int = field(default=0, init=False)
    n_requests: int = field(default=0, init=False)
    n_resolved: int = field(default=0, init=False)

    def _env(self) -> Dict[str, str]:
        env = os.environ.copy()
        env["BLASTDB"] = str(self.blast_db_dir)
        return env

    def best_bitscore_hit(self, hits: Sequence[Hit]) -> Optional[Hit]:
        """Cheap proxy for whichever hit `_best_hit_damage` will actually pick.

        `_best_hit_damage` walks bitscore-sorted CANDIDATES and returns the first with
        qseq/sseq -- in practice this is (candidates or hits)[0] since LAST-MAF hits
        always carry qseq/sseq. Using the read's raw best-bitscore hit here (before
        candidate filtering, which this prefetch step deliberately does not
        replicate) is a proxy, not a guarantee: on the rare read where candidate
        filtering drops the single best raw hit, that read's damage assessment simply
        gets no recovery (falls back to aligned-only, i.e. today's pre-fix behavior for
        that one read) -- a missed opportunity, not a correctness bug.
        """
        best: Optional[Hit] = None
        for h in hits:
            if h.qseq and h.sseq and (best is None or h.bitscore > best.bitscore):
                best = h
        return best

    def prefetch_batch(self, batch: Sequence[Tuple[str, List[Hit], str]]) -> None:
        """Fetch flanks for a bounded batch of (read_id, hits, sequence) triples.

        Clears any previously-cached entries not needed by this batch (bounded memory
        -- the cache never grows past one batch's worth of distinct flank requests).
        """
        requests: List[FlankRequest] = []
        for _rid, hits, _seq in batch:
            h = self.best_bitscore_hit(hits)
            if h is None:
                continue
            req5, req3 = compute_flank_requests(h, self.max_clip)
            if req5 is not None:
                requests.append(req5)
            if req3 is not None:
                requests.append(req3)
        self.n_batches += 1
        # Dedupe by request key before counting -- n_resolved (below) counts UNIQUE
        # resolved keys (fetch_flanks itself dedupes), so counting raw pre-dedup
        # request EVENTS here would systematically understate the printed
        # resolution percentage on any batch with duplicate flank requests (dense
        # read tiling over one reference locus routinely produces exactly this).
        self.n_requests += len({r.key for r in requests})
        new_cache: Dict[Tuple[str, int, int, str], str] = {}
        # Sub-chunk in case the caller's batch is larger than batch_size.
        for i in range(0, len(requests), self.batch_size):
            chunk = requests[i:i + self.batch_size]
            new_cache.update(
                fetch_flanks(
                    self.blastdbcmd_bin, self.db_name, chunk, self._env(),
                    timeout=self.timeout,
                )
            )
        self.n_resolved += len(new_cache)
        self._cache = new_cache

    def recover(self, h: Hit, read_sequence: str) -> RecoveryResult:
        """Splice recovered columns for *h* using whatever is already cached.

        Pure/cheap -- no I/O. Reads must have had their batch prefetched first via
        :meth:`prefetch_batch` for recovery to have any effect; otherwise this is a
        no-op that returns *h*'s original qseq/sseq unchanged.
        """
        return recover_columns(
            h, read_sequence, self._cache, self.max_clip, self.max_other_mismatches,
        )


def build_recoverer_from_config(cfg: Dict, default_n_term: int = 5) -> Optional[FlankRecoverer]:
    """Construct a :class:`FlankRecoverer` from a Fillet config dict's
    ``[damage.recovery]`` section, or return ``None`` when disabled.

    The single place every CLI entry point should call to wire up damage recovery --
    keeps the "off by default, safe fallback when unavailable" policy in one place
    instead of duplicated per subcommand. Returns ``None`` (feature disabled, byte-
    identical to not having this module at all) whenever:

    - ``[damage.recovery].blastdb_dir`` is unset (the shipped default) -- this is the
      ordinary "feature not turned on" case, not a warning-worthy one;
    - the ``blastdbcmd`` binary isn't found in ``PATH`` even though a db dir WAS
      configured -- logs a warning (a real misconfiguration, but never fatal: damage
      recovery is a reporting-accuracy enhancement, not required for classification).
    """
    import shutil

    damage_cfg = cfg.get("damage", {}) or {}
    rec_cfg = damage_cfg.get("recovery", {}) or {}
    blast_db_dir = rec_cfg.get("blastdb_dir")
    if not blast_db_dir:
        return None
    blastdbcmd_bin = shutil.which("blastdbcmd")
    if blastdbcmd_bin is None:
        log.warning(
            "damage_recovery.build_recoverer_from_config: [damage.recovery].blastdb_dir "
            "is set (%s) but the blastdbcmd binary was not found in PATH -- damage "
            "recovery disabled for this run, falling back to aligned-only damage "
            "assessment (identical to pre-recovery behavior).", blast_db_dir,
        )
        return None
    n_term = int(damage_cfg.get("n_terminal_bases", default_n_term))
    max_clip = int(rec_cfg.get("max_clip_recover", n_term))
    return FlankRecoverer(
        blastdbcmd_bin=blastdbcmd_bin,
        db_name=str(rec_cfg.get("db_name", "nt")),
        blast_db_dir=str(blast_db_dir),
        max_clip=max_clip,
        max_other_mismatches=int(rec_cfg.get("max_other_mismatches", 1)),
        timeout=float(rec_cfg.get("blastdbcmd_timeout_sec", DEFAULT_BLASTDBCMD_TIMEOUT_SEC)),
        batch_size=int(rec_cfg.get("batch_size", DEFAULT_BATCH_SIZE)),
    )
