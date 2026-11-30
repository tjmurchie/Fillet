"""Progress model of a plausibility-table build (Qt-free, so it can be tested without a display).

The build prints structured lines when ``FILLET_PROGRESS_EVENTS=1`` is in its environment::

    @@fillet-progress {"event": "query", "state": "start", "group": "animals", "tier": 0, "n": 1, "total": 6, ...}

``BuildProgress.feed_line`` folds those lines into a stage list with weights, items done of total, the taxon group being
pulled, counters, a ring buffer of recent activity and the final result. A build whose lines are not structured (older
logs, a run started elsewhere) is still followed through the plain log lines it prints (``GBIF query: taxon=...``,
``Plausibility: N rows (...)``, ``[fillet plausibility] N taxa written``).

Per-sample pre-builds are driven by :mod:`fillet.wizard.prebuild`, which prints the same lines plus ``sample`` events; the
model then shows "site k of n" over the stage list of the site in progress.
"""
from __future__ import annotations

import json
import re
import time
from collections import deque
from dataclasses import dataclass, field
from typing import Any, Deque, Dict, List, Optional, Tuple

from . import monitor

PROGRESS_PREFIX = "@@fillet-progress "
RING_SIZE = 200
CACHED_SECONDS = 1.0            # a query that finishes faster than this was answered from the local cache

# (key, label, weight). The weights are shares of the time of a typical build; skipped stages are left out and the rest
# are renormalised.
STAGES: Tuple[Tuple[str, str, float], ...] = (
    ("gbif", "Modern records (GBIF)", 0.70),
    ("palaeo", "Fossil and pollen records", 0.10),
    ("merge", "Combining the evidence", 0.15),
    ("write", "Writing the table", 0.05),
)
TIER_NAMES = {0: "closest area", 1: "nearby area", 2: "broad area"}

_RE_LOG_QUERY = re.compile(r"GBIF query: taxon=(?P<taxon>\S+)\s+bbox=(?P<bbox>\S+)")
_RE_LOG_ROWS = re.compile(r"Plausibility: (?P<rows>\d+) rows \((?P<census>[^)]*)\)")
_RE_LOG_DONE = re.compile(r"^\s*\[fillet plausibility\]\s+(?P<taxa>\d+)\s+taxa written\s+(?:→|->)\s+(?P<out>.+?)\s*$")
_RE_LOG_CACHED = re.compile(r"reusing cached table .*?(?:→|->)\s*(?P<out>.+?)\s*$")
_RE_LOG_WARN = re.compile(r"^(?:\s*)(?:WARNING|Warning)[:\s]\s*(?P<msg>.+)$")
_RE_LOG_ERROR = re.compile(r"^(?:\s*)(?:Error|ERROR)[:\s]\s*(?P<msg>.+)$")


@dataclass
class BuildSpec:
    """Everything the progress screen needs to run one build (Qt-free).

    *argv* is the command (its environment gets ``FILLET_PROGRESS_EVENTS=1``). *log_path* receives its output and
    *state_dir* the small ``started`` / ``pid`` / ``exit_code`` files the run monitor reads. For a regional build *table*,
    *registry_id* and *registry_note* say what to register when it finishes cleanly; *use_table* is called with the table
    path when the user chooses to use it in the run (None hides that button)."""

    kind: str = "regional"                       # "regional" | "samples"
    title: str = "Building the plausibility table"
    site_name: str = ""
    header_lines: Tuple[str, ...] = ()
    confirm_lines: Tuple[str, ...] = ()
    argv: Tuple[str, ...] = ()
    env: Dict[str, str] = field(default_factory=dict)
    cwd: Optional[str] = None
    log_path: str = ""
    state_dir: str = ""
    folder: str = ""
    table: str = ""
    registry_id: str = ""
    registry_note: str = ""
    use_table: Any = None
    stop_text: str = ("The build stops now. Records that were already fetched stay in the cache, nothing is registered, and "
                      "building again continues from the cache. Stop now?")


def expected_queries(groups: List[str], tier_bboxes: List[Any]) -> int:
    """How many GBIF queries a build makes for *groups* over *tier_bboxes* (the build's own counting rule)."""
    from fillet import plausibility
    lowered = {g.lower() for g in groups}
    distinct = len(dict.fromkeys(tuple(b) for b in tier_bboxes))
    fine = [g for g in plausibility._ECO_DENSITY_BREAKDOWN_GROUPS if g not in lowered] if "animals" in lowered else []
    return distinct * len(groups) + len(fine)


def confirmation_lines(*, groups: List[str], use_gbif: bool, use_palaeo: bool, queries: Optional[int] = None,
                       sites: Optional[int] = None) -> Tuple[str, ...]:
    """The lines that say what pressing Start will query (shown before anything touches the network)."""
    lines: List[str] = []
    if use_gbif:
        what = ", ".join(groups) if groups else "animals, plants"
        count = (" (about %d queries)" % queries) if queries else ""
        per = " for each of %d sites" % sites if sites and sites > 1 else ""
        lines.append("Modern records: GBIF will be asked about %s%s%s. This needs a network connection; answers already "
                     "in the local cache are reused." % (what, per, count))
    else:
        lines.append("Modern records (GBIF) are switched off: nothing is fetched from the network.")
    lines.append("Fossil and pollen records: %s." % (
        "read from the database that comes with Fillet (no network)" if use_palaeo else "switched off"))
    return tuple(lines)


@dataclass
class Stage:
    key: str
    label: str
    weight: float
    state: str = "pending"          # pending | active | done | skipped
    done: int = 0
    total: int = 0

    @property
    def fraction(self) -> float:
        if self.state in ("done", "skipped"):
            return 1.0
        if self.total > 0:
            return max(0.0, min(1.0, self.done / float(self.total)))
        return 0.0


@dataclass
class Activity:
    """One row of the activity table."""

    taxon: str
    source: str = "GBIF"
    tier: Optional[int] = None
    records: Optional[int] = None
    species: Optional[int] = None
    status: str = "running"         # running | done | cached | failed | note
    seconds: Optional[float] = None
    note: str = ""

    @property
    def area(self) -> str:
        return TIER_NAMES.get(self.tier, "") if self.tier is not None else ""


@dataclass
class BuildResult:
    rows: int = 0
    taxa: int = 0
    output: str = ""
    census: Dict[str, int] = field(default_factory=dict)

    def census_text(self) -> str:
        return ", ".join("%s: %d" % (k.replace("_", " "), v) for k, v in sorted(self.census.items()))


class BuildProgress:
    """Folds build output lines into the state the progress screen shows."""

    def __init__(self, *, kind: str = "regional", clock: Any = None) -> None:
        self.kind = kind                                   # "regional" or "samples"
        self._clock = clock or time.monotonic
        self.stages: List[Stage] = [Stage(k, label, w) for k, label, w in STAGES]
        self.current: str = ""
        self.now_text: str = ""
        self.activity: Deque[Activity] = deque(maxlen=RING_SIZE)
        self.queries_done = 0
        self.queries_total = 0
        self.records = 0
        self.species = 0
        self.cache_hits = 0
        self.errors = 0
        self.warnings: List[str] = []
        self.error_text = ""
        self.result: Optional[BuildResult] = None
        self.started_at: Optional[float] = None
        self.finished_at: Optional[float] = None
        self.exit_code: Optional[int] = None
        self.age_years: Optional[float] = None
        self.period: str = ""
        self.has_plan = False
        self.structured = False                            # at least one structured event was seen
        self.sample_total = 0
        self.sample_done = 0
        self.sample_label = ""
        self.sample_built: List[str] = []
        self.sample_failed: List[Tuple[str, str]] = []
        self._open_query: Optional[Activity] = None
        self._site_cached = False
        self.user_stopped = False

    # ------------------------------------------------------------------ clock

    def start(self, now: Optional[float] = None) -> None:
        self.started_at = self._clock() if now is None else now
        self.finished_at = None

    def finish(self, exit_code: int, now: Optional[float] = None) -> None:
        self.exit_code = int(exit_code)
        self.finished_at = self._clock() if now is None else now
        if self.exit_code == 0 and self.result is not None:
            for st in self.stages:
                if st.state != "skipped":
                    st.state = "done"
        if self.exit_code != 0 and not self.error_text and not self.stopped:
            self.error_text = "The build ended with exit code %d." % self.exit_code
        self.current = ""

    @property
    def finished(self) -> bool:
        return self.exit_code is not None

    @property
    def stopped(self) -> bool:
        return self.user_stopped or self.exit_code in (130, 143, -2, -15)

    @property
    def succeeded(self) -> bool:
        if self.exit_code != 0:
            return False
        if self.kind == "samples":
            return not self.sample_failed
        return self.result is not None

    def elapsed(self, now: Optional[float] = None) -> Optional[float]:
        if self.started_at is None:
            return None
        end = self.finished_at if self.finished_at is not None else (self._clock() if now is None else now)
        return max(0.0, end - self.started_at)

    # ------------------------------------------------------------------ progress numbers

    def active_stages(self) -> List[Stage]:
        return [s for s in self.stages if s.state != "skipped"]

    def stage_fraction(self) -> float:
        """Progress of the one site (or the whole regional build) through the stage list, 0..1."""
        stages = self.active_stages()
        total = sum(s.weight for s in stages)
        if total <= 0:
            return 0.0
        return max(0.0, min(1.0, sum(s.weight * s.fraction for s in stages) / total))

    def fraction(self) -> Optional[float]:
        """Overall progress 0..1, or None while nothing is known yet."""
        if self.finished and self.succeeded:
            return 1.0
        if self.kind == "samples":
            if not self.sample_total:
                return None
            return max(0.0, min(1.0, (self.sample_done + self.stage_fraction()) / float(self.sample_total)))
        if not self.has_plan and not self.structured and self.queries_done == 0 and self.result is None:
            return None
        return self.stage_fraction()

    def eta_seconds(self, now: Optional[float] = None) -> Optional[float]:
        if self.finished:
            return None
        return monitor.eta_seconds(self.elapsed(now), self.fraction())

    def eta_text(self, now: Optional[float] = None) -> str:
        secs = self.eta_seconds(now)
        return monitor.format_remaining(secs) if secs is not None else "estimating ..."

    # ------------------------------------------------------------------ feeding

    def feed_line(self, line: str) -> bool:
        """Fold one output line in. Returns True when the line was a progress event or a recognised log line."""
        text = line.rstrip("\r\n")
        idx = text.find(PROGRESS_PREFIX)
        if idx >= 0:
            try:
                event = json.loads(text[idx + len(PROGRESS_PREFIX):])
            except ValueError:
                return False
            if not isinstance(event, dict):
                return False
            self.structured = True
            self.feed_event(event)
            return True
        return self._feed_log(text)

    def feed_event(self, event: Dict[str, Any]) -> None:
        kind = str(event.get("event") or "")
        handler = getattr(self, "_on_" + kind, None)
        if handler is not None:
            handler(event)

    def _stage(self, key: str) -> Optional[Stage]:
        for st in self.stages:
            if st.key == key:
                return st
        return None

    def _reset_site(self) -> None:
        """A new site starts (per-sample mode): the stage list begins again."""
        self.stages = [Stage(k, label, w) for k, label, w in STAGES]
        self.has_plan = False
        self.queries_done = self.queries_total = 0
        self._open_query = None
        self._site_cached = False

    def _on_plan(self, ev: Dict[str, Any]) -> None:
        self.has_plan = True
        self.age_years = ev.get("age_years", self.age_years)
        self.period = str(ev.get("period") or self.period)
        gbif, palaeo = self._stage("gbif"), self._stage("palaeo")
        if gbif is not None and not ev.get("gbif", True):
            gbif.state = "skipped"
        if palaeo is not None and not ev.get("palaeo", True):
            palaeo.state = "skipped"
        self.now_text = "Planning the search"

    def _on_stage(self, ev: Dict[str, Any]) -> None:
        st = self._stage(str(ev.get("stage") or ""))
        if st is None:
            return
        state = str(ev.get("state") or "")
        if state == "start":
            st.state = "active"
            self.current = st.key
            if st.key == "gbif":
                self.queries_total = int(ev.get("total") or 0)
                st.total = self.queries_total
                st.done = 0
            else:
                self.now_text = st.label
        elif state == "done":
            st.state = "done"
            if st.key == "gbif":
                st.done = st.total = max(st.total, self.queries_done)
            if st.key == "palaeo":
                recs = int(ev.get("records") or 0)
                self.records += recs
                self.activity.append(Activity("Bundled fossil and pollen database", "Palaeo", None, recs, None, "done",
                                              note="%d point%s" % (int(ev.get("points") or 0), "" if ev.get("points") == 1 else "s")))
        # an earlier stage that was never reported as finished is finished once a later one starts
        if state == "start":
            order = [s.key for s in self.stages]
            for prev in self.stages[:order.index(st.key)]:
                if prev.state == "active":
                    prev.state = "done"

    def _on_query(self, ev: Dict[str, Any]) -> None:
        group = str(ev.get("group") or "?")
        tier = ev.get("tier")
        if ev.get("state") == "start":
            row = Activity(group, str(ev.get("source") or "GBIF"), tier if isinstance(tier, int) else None)
            self.activity.append(row)
            self._open_query = row
            self.now_text = "Pulling %s (%s)" % (group, TIER_NAMES.get(tier, "area")) if tier is not None else "Pulling %s" % group
            if ev.get("total"):
                self.queries_total = int(ev["total"])
                st = self._stage("gbif")
                if st is not None:
                    st.total = self.queries_total
            return
        row = self._open_query if (self._open_query is not None and self._open_query.taxon == group) else None
        if row is None:
            row = Activity(group, str(ev.get("source") or "GBIF"), tier if isinstance(tier, int) else None)
            self.activity.append(row)
        self._open_query = None
        ok = bool(ev.get("ok", True))
        row.seconds = ev.get("seconds")
        row.species = ev.get("species")
        row.records = ev.get("records")
        if not ok:
            row.status = "failed"
            row.note = "no records returned"
            self.errors += 1
        elif row.seconds is not None and float(row.seconds) < CACHED_SECONDS:
            row.status = "cached"
            self.cache_hits += 1
        else:
            row.status = "done"
        self.queries_done += 1
        self.records += int(row.records or 0)
        self.species += int(row.species or 0)
        st = self._stage("gbif")
        if st is not None:
            st.done = min(self.queries_done, st.total) if st.total else self.queries_done

    def _on_cached(self, ev: Dict[str, Any]) -> None:
        self.cache_hits += 1
        self._site_cached = True
        if self.kind != "samples":
            self.activity.append(Activity("Table reused from the cache", "Cache", None, None, None, "cached",
                                          note=str(ev.get("output") or "")))
        for st in self.stages:
            if st.state != "skipped":
                st.state = "done"

    def _on_warning(self, ev: Dict[str, Any]) -> None:
        msg = str(ev.get("message") or "").strip()
        if msg:
            self.warnings.append(msg)
            self.activity.append(Activity(msg, "Note", None, None, None, "note"))

    def _on_result(self, ev: Dict[str, Any]) -> None:
        census = {str(k): int(v) for k, v in dict(ev.get("census") or {}).items()}
        self.result = BuildResult(int(ev.get("rows") or 0), int(ev.get("taxa") or 0), str(ev.get("output") or ""), census)
        for st in self.stages:
            if st.state != "skipped":
                st.state = "done"

    # ---- per-sample events (from fillet.wizard.prebuild)

    def _on_samples(self, ev: Dict[str, Any]) -> None:
        self.kind = "samples"
        self.sample_total = int(ev.get("total") or 0)

    def _on_sample(self, ev: Dict[str, Any]) -> None:
        self.kind = "samples"
        self.sample_total = int(ev.get("total") or self.sample_total)
        label = str(ev.get("label") or "")
        state = str(ev.get("state") or "")
        if state == "start":
            self._reset_site()
            self.sample_label = label
            self.now_text = "Site %d of %d: %s" % (int(ev.get("k") or 0), self.sample_total, label)
            return
        if state == "done":
            self.sample_done += 1
            self.sample_built.append(label)
            cached = bool(ev.get("cached")) or self._site_cached
            self.activity.append(Activity(label, "Site", None, None, None, "cached" if cached else "done",
                                          note="already in the cache" if cached else "table written"))
        elif state == "failed":
            self.sample_done += 1
            why = str(ev.get("error") or "failed")
            self.sample_failed.append((label, why))
            self.errors += 1
            self.activity.append(Activity(label, "Site", None, None, None, "failed", note=why))

    # ---- plain log lines

    def _feed_log(self, text: str) -> bool:
        m = _RE_LOG_QUERY.search(text)
        if m:
            row = Activity(m.group("taxon"), "GBIF", None)
            self.activity.append(row)
            self.now_text = "Pulling %s" % m.group("taxon")
            self.current = "gbif"
            st = self._stage("gbif")
            if st is not None and st.state == "pending":
                st.state = "active"
            return True
        m = _RE_LOG_ROWS.search(text)
        if m:
            census: Dict[str, int] = {}
            for part in m.group("census").split(","):
                if "=" in part:
                    k, v = part.split("=", 1)
                    if v.strip().isdigit():
                        census[k.strip()] = int(v)
            self.result = BuildResult(int(m.group("rows")), self.result.taxa if self.result else 0,
                                      self.result.output if self.result else "", census)
            return True
        m = _RE_LOG_DONE.match(text)
        if m:
            prev = self.result or BuildResult()
            self.result = BuildResult(prev.rows or int(m.group("taxa")), int(m.group("taxa")), m.group("out"), prev.census)
            for st in self.stages:
                if st.state != "skipped":
                    st.state = "done"
            return True
        m = _RE_LOG_CACHED.search(text)
        if m:
            self._on_cached({"output": m.group("out")})
            return True
        m = _RE_LOG_ERROR.match(text)
        if m:
            self.error_text = m.group("msg").strip()
            self.errors += 1
            return True
        m = _RE_LOG_WARN.match(text)
        if m:
            self._on_warning({"message": m.group("msg")})
            return True
        return False

    # ------------------------------------------------------------------ text for the screen

    def counters_text(self) -> str:
        parts = ["%d of %d queries" % (self.queries_done, self.queries_total) if self.queries_total else
                 "%d queries" % self.queries_done,
                 "%s records" % format(self.records, ","), "%d from the cache" % self.cache_hits,
                 "%d problem%s" % (self.errors, "" if self.errors == 1 else "s"),
                 "%d note%s" % (len(self.warnings), "" if len(self.warnings) == 1 else "s")]
        return "   ".join(parts)

    def summary_lines(self) -> List[str]:
        """Lines for the result page."""
        out: List[str] = []
        if self.kind == "samples":
            n = self.sample_total or (len(self.sample_built) + len(self.sample_failed))
            out.append("Built %d of %d site%s." % (len(self.sample_built), n, "" if n == 1 else "s"))
            out.extend("%s: %s" % (label, why) for label, why in self.sample_failed)
            return out
        if self.result is not None:
            out.append("%s rows written." % format(self.result.rows or self.result.taxa, ","))
            if self.result.output:
                out.append("Table: %s" % self.result.output)
            if self.result.census:
                out.append("Evidence: %s" % self.result.census_text())
        return out
