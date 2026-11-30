"""Plausibility setup checks and trouble helpers of the launch wizard (no Qt).

Ecological plausibility is ON by default for a new run (the per-sample mode). This module answers the questions a user has
when it does not just work: is FlyGuide there, can GBIF be reached (a fast probe with a hard timeout, never a hang), is the
palaeo database that ships with Fillet present, is there room on the disk, how long will it take, and, when something is
wrong, which safe alternative to take. The same checks feed the Review page, the Plausibility page button "Check plausibility
setup", the terminal wizard (--text) and ``fillet run --profile ... --check``.

Nothing here touches the network unless a *probe* is passed in: :func:`default_network_probe` is the real one (a single
bounded HTTP request); tests pass their own. The three fallbacks (:func:`apply_fallback`) are written to the profile (in the
wizard's own memory table, which ``fillet run`` ignores) and to the run manifest (:func:`manifest_entry`).
"""
from __future__ import annotations

import datetime as _dt
import os
import socket
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

from . import plausmodel as pm
from .readiness import BLOCKER, NOTE, OK, WARN, Check

FALLBACK_KEY = "plausibility_fallback"
FB_REGIONAL = "regional-table"
FB_PALAEO = "palaeo-only"
FB_SKIP = "skip"
FALLBACKS: Tuple[str, ...] = (FB_REGIONAL, FB_PALAEO, FB_SKIP)

FALLBACK_TITLES: Dict[str, str] = {
    FB_REGIONAL: "Use a curated regional table",
    FB_PALAEO: "Continue with the bundled palaeo database only",
    FB_SKIP: "Skip plausibility for this run",
}
FALLBACK_CONSEQUENCES: Dict[str, str] = {
    FB_REGIONAL: ("Switches to the curated regional table: one table of the taxa expected in the region is used for every library "
                  "and no network is needed once it is built (the route the validated runs used). You build it from a box, or "
                  "choose a table file you already have. Until a table is chosen the run has no plausibility check."),
    FB_PALAEO: ("Builds a regional table from the fossil and pollen records that ship with Fillet only, with no modern (GBIF) "
                "records and no network. What is lost: the modern organisms of the place, so a young sample (younger than about "
                "500 years) gets nothing from this database and modern taxa are not recognised as plausible."),
    FB_SKIP: ("Turns plausibility off for this run. WARNING: the results then have no ecological line at all: organisms that "
              "could not have lived at the site are not down-weighted, so more of them can remain in the results."),
}
FALLBACK_SHORT: Dict[str, str] = {
    FB_REGIONAL: "regional table (fallback)",
    FB_PALAEO: "bundled palaeo database only, no modern records (fallback)",
    FB_SKIP: "plausibility skipped (fallback): the results have no ecological line",
}

PROBE_URL = "https://api.gbif.org/v1/"
PROBE_TIMEOUT_S = 4.0
PALAEO_MIN_AGE_YEARS = 500
MIN_CACHE_FREE_GB = 1.0                 # the same figure the site-table check uses
SITE_TIME_TEXT = "a few minutes per distinct site (our measure; most of it is the GBIF queries)"

RECOMMENDATION = ("Recommendation: per-sample is on by default and follows every site in your sheet, but it needs FlyGuide and "
                  "network access to GBIF when the run starts. The curated regional table is the validated route and works "
                  "offline once it is built. Use per-sample when the network and FlyGuide are available; build the regional "
                  "table once when they are not, or when you want to repeat the run later without the network.")
TWO_MODES_TEXT = (
    "Per-sample (on by default): each library is checked against the organisms that live, or lived, near its own coordinates and "
    "age. Needs FlyGuide and network access to GBIF while the run starts (tables are cached afterwards). "
    "Curated regional table: one table of regional taxa serves the whole batch; reproducible, and works offline once built. "
    + RECOMMENDATION)


# ----------------------------------------------------------------------------------------- failures and what to do

FAILURE_HELP: Dict[str, Tuple[str, str]] = {
    "no-network": ("No network connection to GBIF.",
                   "check the connection (proxy, VPN, firewall), or take a fallback below: a curated regional table built "
                   "elsewhere, the bundled palaeo database only, or skip plausibility."),
    "timeout": ("GBIF did not answer in time.",
                "try again later; for a slow link build the table with the terminal hand-off (it can be resumed with "
                "fillet wizard --resume), or take a fallback below."),
    "rate-limit": ("GBIF refused the request because too many were sent (rate limit).",
                   "wait a few minutes and run the check again; a build that stopped can be resumed (fillet wizard --resume), "
                   "and answers already fetched are kept in the cache."),
    "empty-bbox": ("The query for this box returned no records.",
                   "make the box larger or the margin bigger on the Plausibility page, check that latitude and longitude are "
                   "not swapped, or choose a table file you already have."),
    "no-flyguide": ("FlyGuide was not found, so no modern GBIF records can be fetched.",
                    "set the FLYGUIDE_DIR environment variable to the FlyGuide folder (the one holding gbif_query.py), or take "
                    "a fallback below."),
    "disk-full": ("There is not enough free disk space for the plausibility tables.",
                  "free some space or point the cache folder (Advanced: eco-cache-dir) at a larger disk, then build again; "
                  "finished sites are kept."),
    "palaeo-missing": ("The palaeo database that ships with Fillet is missing.",
                       "see the message above: reinstall or update Fillet, copy the file from another install, or rebuild it."),
    "other": ("The plausibility step failed.", "read the message above; a resumable build can be continued with "
                                                "fillet wizard --resume, or take a fallback below."),
}

_ERROR_WORDS: Tuple[Tuple[str, Tuple[str, ...]], ...] = (
    ("disk-full", ("no space left", "disk quota", "disk full", "not enough space")),
    ("rate-limit", ("429", "rate limit", "rate-limit", "too many requests")),
    ("timeout", ("timed out", "timeout", "time out")),
    ("no-network", ("name or service not known", "temporary failure in name resolution", "network is unreachable",
                    "connection refused", "no route to host", "urlopen error", "max retries exceeded", "connection reset",
                    "no network", "nodename nor servname")),
    ("no-flyguide", ("flyguide not found", "flyguide was not found", "gbif_query.py")),
    ("empty-bbox", ("no records", "returned nothing", "empty result", "0 records", "no occurrences", "no taxa")),
)


def classify_error(text: str) -> str:
    """The failure kind of an error message (``other`` when nothing matches)."""
    low = (text or "").lower()
    for kind, words in _ERROR_WORDS:
        if any(w in low for w in words):
            return kind
    return "other"


def what_to_do(kind: str) -> str:
    return FAILURE_HELP.get(kind, FAILURE_HELP["other"])[1]


def explain_error(text: str) -> str:
    """A plain sentence for an error message, with a 'What to do' line."""
    kind = classify_error(text)
    what, todo = FAILURE_HELP[kind]
    detail = (text or "").strip()
    return "%s%s\nWhat to do: %s" % (what, (" (%s)" % detail[:200]) if detail else "", todo)


# ------------------------------------------------------------------------------------------------------ network probe

@dataclass(frozen=True)
class ProbeResult:
    ok: bool
    kind: str = ""              # "" when ok, else a key of FAILURE_HELP
    detail: str = ""
    seconds: float = 0.0


def classify_exception(exc: BaseException) -> str:
    text = "%s %s" % (type(exc).__name__, exc)
    if isinstance(exc, (socket.timeout, TimeoutError)):
        return "timeout"
    code = getattr(exc, "code", None)
    if code == 429:
        return "rate-limit"
    kind = classify_error(text)
    return "no-network" if kind == "other" else kind


def default_network_probe(timeout: float = PROBE_TIMEOUT_S, url: str = PROBE_URL, opener: Optional[Callable[..., Any]] = None) -> ProbeResult:
    """One bounded HTTP request to the GBIF API root. Never raises and never waits longer than *timeout* seconds.

    Set FILLET_WIZARD_NO_NETWORK_PROBE=1 to skip it (the result then says so and counts as ok-unknown: not a failure)."""
    import time
    if os.environ.get("FILLET_WIZARD_NO_NETWORK_PROBE", "") not in ("", "0"):
        return ProbeResult(True, "", "network probe switched off (FILLET_WIZARD_NO_NETWORK_PROBE)", 0.0)
    start = time.monotonic()
    try:
        if opener is None:
            import urllib.request
            opener = urllib.request.urlopen
        with opener(url, timeout=timeout) as resp:
            code = int(getattr(resp, "status", 200) or 200)
        if code == 429:
            return ProbeResult(False, "rate-limit", "HTTP 429", time.monotonic() - start)
        return ProbeResult(True, "", "HTTP %d" % code, time.monotonic() - start)
    except Exception as exc:                                   # noqa: BLE001 - every failure is reported, none escapes
        return ProbeResult(False, classify_exception(exc), "%s: %s" % (type(exc).__name__, exc), time.monotonic() - start)


# --------------------------------------------------------------------------------------------- the bundled palaeo DB

def palaeo_db_path() -> Path:
    return Path(__file__).resolve().parents[1] / "data" / "palaeo_db" / "builtin_palaeo.sqlite"


SQLITE_MAGIC = b"SQLite format 3\x00"
PALAEO_MISSING_MESSAGE = (
    "THE BUNDLED PALAEO DATABASE IS MISSING (%s). Without it, samples older than %d years get no offline fossil and pollen "
    "layer. HOW TO GET IT: reinstall or update Fillet (the file ships inside the package, in data/palaeo_db/), or copy "
    "builtin_palaeo.sqlite from another Fillet install into that folder, or rebuild it with: fillet build-palaeo-db "
    "(needs the internet and is slow).")


def palaeo_db_problem(path: Optional[Path] = None) -> Optional[str]:
    """None when the database file looks usable, else why not (missing, empty, not an SQLite file)."""
    p = Path(path) if path is not None else palaeo_db_path()
    if not p.is_file():
        return "missing"
    try:
        with open(p, "rb") as fh:
            head = fh.read(len(SQLITE_MAGIC))
    except OSError as exc:
        return "cannot be read (%s)" % (exc.strerror or exc)
    if not head:
        return "empty"
    if head != SQLITE_MAGIC:
        return "not an SQLite file"
    return None


def check_palaeo_db(path: Optional[Path] = None, *, required: bool = False) -> Check:
    p = Path(path) if path is not None else palaeo_db_path()
    problem = palaeo_db_problem(p)
    if problem is None:
        return Check("palaeo_db", OK, "Bundled palaeo database found", str(p))
    return Check("palaeo_db", BLOCKER if required else WARN, "BUNDLED PALAEO DATABASE %s" % problem.upper(),
                 PALAEO_MISSING_MESSAGE % (p, PALAEO_MIN_AGE_YEARS),
                 "reinstall or update Fillet, or run: fillet build-palaeo-db")


# ------------------------------------------------------------------------------------------------------ the checks

def fallback_of(state: Any) -> Optional[Dict[str, Any]]:
    """The fallback recorded in the profile, while the mode still matches it (a later manual mode change makes it stale)."""
    raw = getattr(state, "wizard_ui", {}).get(FALLBACK_KEY)
    if not isinstance(raw, dict) or raw.get("kind") not in FALLBACKS:
        return None
    mode = pm.mode_of(state)
    if raw["kind"] == FB_SKIP and mode != pm.MODE_NONE:
        return None
    if raw["kind"] in (FB_REGIONAL, FB_PALAEO) and mode != pm.MODE_REGIONAL:
        return None
    return dict(raw)


def _cache_dir(state: Any) -> str:
    value = state.options.get("eco-cache-dir")
    return os.path.expanduser(str(value)) if value else os.path.join(os.path.expanduser("~"), ".cache", "fillet", "plausibility")


def _fallback_hint() -> str:
    return "; ".join("%s: %s" % (FALLBACK_TITLES[k], FALLBACK_SHORT[k].split(" (")[0]) for k in FALLBACKS)


def checks_for(state: Any, *, probe: Optional[Callable[[], ProbeResult]] = None, flyguide: Optional[Callable[[], Any]] = None,
               palaeo_path: Optional[Path] = None, free_gb: Optional[Callable[[str], Optional[float]]] = None,
               n_sites: Optional[int] = None) -> List[Check]:
    """Every plausibility check that applies to *state* (never raises, never touches the network without *probe*).

    *probe* is called once, only in the per-sample mode; pass :func:`default_network_probe` for the real thing."""
    from . import readiness
    out: List[Check] = []
    mode = pm.mode_of(state)
    fb = fallback_of(state)
    if fb is not None:
        out.append(Check("plausibility_fallback", WARN if fb["kind"] == FB_SKIP else NOTE,
                         "Plausibility fallback in use: " + FALLBACK_TITLES[fb["kind"]],
                         "%s Reason recorded: %s" % (FALLBACK_CONSEQUENCES[fb["kind"]], fb.get("reason") or "not stated"),
                         "change the mode on the Plausibility page to leave the fallback."))
    if mode == pm.MODE_NONE:
        if fb is None:
            out.append(Check("plausibility_off", WARN, "Plausibility is OFF for this run",
                             "Classification is blind to geography: organisms that could not have lived at the site are not "
                             "down-weighted.", "choose the per-sample or regional mode on the Plausibility page. " + RECOMMENDATION))
        return out
    if mode == pm.MODE_REGIONAL:
        table = state.options.get(pm.REGIONAL_ID)
        if table:
            path = os.path.expanduser(str(table))
            if os.path.isfile(path):
                out.append(Check("plausibility_mode", OK, "Plausibility: curated regional table", path +
                                 " (works offline; no network needed at run start)."))
            else:
                out.append(Check("plausibility_mode", WARN, "The regional table file is missing", path,
                                 "choose the table again on the Plausibility page, or build one from a box."))
        return out
    # per-sample
    out.append(Check("plausibility_mode", NOTE, "Plausibility: per-sample (on by default)", RECOMMENDATION))
    try:
        if flyguide is None:
            from . import sitegeo
            flyguide = sitegeo.flyguide_dir
        found = flyguide()
    except Exception:                                          # noqa: BLE001
        found = None
    if found:
        out.append(Check("flyguide", OK, "FlyGuide found", str(found)))
    else:
        what, todo = FAILURE_HELP["no-flyguide"]
        out.append(Check("flyguide", WARN, "FlyGuide not found",
                         what + " Without it the tables use fossil and pollen records only, which is empty for samples "
                         "younger than about %d years." % PALAEO_MIN_AGE_YEARS, todo + " " + _fallback_hint()))
    if probe is None:
        out.append(readiness.check_network("Per-sample plausibility tables"))
    else:
        try:
            res = probe()
        except Exception as exc:                               # noqa: BLE001
            res = ProbeResult(False, classify_exception(exc), "%s: %s" % (type(exc).__name__, exc))
        if res.ok:
            out.append(Check("network", OK, "GBIF reachable", "%s (%.1f s)." % (res.detail or "answered", res.seconds)
                             if not res.detail.startswith("network probe switched off") else res.detail))
        else:
            what, todo = FAILURE_HELP.get(res.kind, FAILURE_HELP["other"])
            out.append(Check("network", WARN, "GBIF cannot be reached", "%s %s" % (what, res.detail), todo + " " + _fallback_hint()))
    out.append(check_palaeo_db(palaeo_path))
    free = (free_gb or _free_gb)(_cache_dir(state))
    out.append(readiness.check_disk(_cache_dir(state), MIN_CACHE_FREE_GB, free, "the plausibility cache folder", key="disk_plausibility"))
    sites = "" if not n_sites else " For %d site%s: about %s." % (n_sites, "" if n_sites == 1 else "s", SITE_TIME_TEXT)
    out.append(Check("plausibility_time", NOTE, "Time and space for the per-sample tables",
                     "Building takes %s; the tables are small text files, kept in the cache and reused by later runs.%s"
                     % (SITE_TIME_TEXT, sites)))
    return out


def _free_gb(path: str) -> Optional[float]:
    from . import preflight
    return preflight.free_gb(path)


def status_text(state: Any) -> str:
    """One offline line for the top of the Plausibility page: is plausibility on for this run, and in which form."""
    mode = pm.mode_of(state)
    fb = fallback_of(state)
    if mode == pm.MODE_PER_SAMPLE:
        text = "Plausibility is ON for this run: per-sample, from the coordinates and ages in the sheet (the default)."
    elif mode == pm.MODE_REGIONAL and state.options.get(pm.REGIONAL_ID):
        text = "Plausibility is ON for this run: curated regional table."
    elif mode == pm.MODE_REGIONAL:
        text = "Plausibility is OFF until a regional table is chosen or built: the run has no ecological check yet."
    else:
        text = "Plausibility is OFF for this run: the results will have no ecological line."
    if fb is not None:
        text += " Fallback recorded: %s." % FALLBACK_SHORT[fb["kind"]]
    return text


def trouble(checks: Sequence[Check]) -> bool:
    """True when a check shows the per-sample route is likely to fail (the helpers should be offered)."""
    return any(c.key in ("flyguide", "network", "palaeo_db", "plausibility_off") and c.status in (WARN, BLOCKER) for c in checks)


def report_text(checks: Sequence[Check]) -> str:
    """The checks as plain lines (the terminal wizard and ``fillet run --check`` print this)."""
    from .readiness import sort_checks
    tag = {BLOCKER: "BLOCKER", WARN: "warning", NOTE: "note", OK: "ok"}
    lines = ["Plausibility setup:"]
    for c in sort_checks(list(checks)):
        lines.append("  [%s] %s" % (tag.get(c.status, c.status), c.text))
    if trouble(checks):
        lines.append("  Safe alternatives (Plausibility page, or edit the profile):")
        for k in FALLBACKS:
            lines.append("    - %s: %s" % (FALLBACK_TITLES[k], FALLBACK_CONSEQUENCES[k]))
    return "\n".join(lines)


# ------------------------------------------------------------------------------------------------------- fallbacks

def apply_fallback(state: Any, kind: str, *, reason: str = "", table: Optional[str] = None,
                   now: Optional[_dt.datetime] = None) -> Dict[str, Any]:
    """Apply a fallback: set the mode, optionally the table, and write the record into ``state.wizard_ui`` (so into the profile).

    Returns the record. ``regional-table`` and ``palaeo-only`` select the regional mode (the table is set when *table* is given;
    until then the page's own warning says the run has no check); ``skip`` selects none."""
    if kind not in FALLBACKS:
        raise ValueError("unknown plausibility fallback %r" % (kind,))
    if kind == FB_SKIP:
        pm.apply_mode(state, pm.MODE_NONE)
    elif table:
        pm.use_site_table(state, table)
    else:
        pm.apply_mode(state, pm.MODE_REGIONAL)
    stamp = (now or _dt.datetime.now(_dt.timezone.utc)).strftime("%Y-%m-%dT%H:%M:%SZ")
    record: Dict[str, Any] = {"kind": kind, "reason": reason or "", "consequence": FALLBACK_SHORT[kind], "set_utc": stamp,
                              "version": 1}
    if table:
        record["table"] = str(table)
    state.wizard_ui[FALLBACK_KEY] = record
    return record


def clear_fallback(state: Any) -> None:
    state.wizard_ui.pop(FALLBACK_KEY, None)


def manifest_entry(state: Any) -> Dict[str, Any]:
    """What the run manifest records about plausibility: the mode, and the fallback when one is in use."""
    mode = pm.mode_of(state)
    entry: Dict[str, Any] = {"mode": mode, "default_mode_for_new_runs": pm.NEW_RUN_DEFAULT_MODE}
    if mode == pm.MODE_REGIONAL and state.options.get(pm.REGIONAL_ID):
        entry["regional_table"] = str(state.options.get(pm.REGIONAL_ID))
    fb = fallback_of(state)
    if fb is not None:
        entry["fallback"] = fb
        if fb["kind"] == FB_SKIP:
            entry["warning"] = "plausibility was skipped for this run: the results have no ecological line"
    return entry
