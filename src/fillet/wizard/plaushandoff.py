"""Hand a plausibility table build to the terminal (no Qt).

``write_script`` turns a :class:`~fillet.wizard.buildprogress.BuildSpec` (the same one the progress screen runs) into a
launch script with the modes every wizard script has (``--print``, ``--foreground``, ``--screen``, ``--nohup``). The script
keeps the ``pid`` / ``started`` / ``exit_code`` / ``finished`` files the run monitor reads, tees the build output into the
log, and when the build ends calls ``python -m fillet.wizard.plaushandoff finish``. That step

* writes ``completion.json`` (kind ``plausibility``: the table, the site, how the registration went and a *resume* record
  that names the saved profile or draft and the page to return to);
* registers a finished regional table in the database registry (a problem there is only a note);
* prints how to reopen the wizard: ``fillet wizard --resume <marker>``;
* and, only when asked at launch, a display exists, standard input is a terminal and the answer is yes within the time
  limit, opens the wizard itself. It never starts a Fillet run.

The wizard window is never opened without that one yes.
"""
from __future__ import annotations

import argparse
import json
import os
import shlex
import subprocess
import sys
from pathlib import Path
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, TextIO

from . import completion
from .buildprogress import BuildSpec

PROMPT_TEXT = "Plausibility build complete - reopen the Fillet setup wizard? [y/N] "
PROMPT_TIMEOUT_S = 60
RESUME_PAGE = "plausibility"
PRINT_END = "FILLET_COMMAND_END"
RESUME_DIR = "resume"


def script_path(spec: BuildSpec) -> str:
    base = os.path.basename(spec.state_dir.rstrip("/"))
    if base.endswith(".build_state"):
        base = base[:-len(".build_state")]
    return os.path.join(spec.folder or os.path.dirname(spec.state_dir), "plausibility_build_%s.sh" % (base or "table"))


def session_name(spec: BuildSpec) -> str:
    from .sitegeo import slug
    return "fillet_plaus_%s" % slug(spec.site_name or os.path.basename(spec.state_dir))[:40]


def resume_record(profile: str = "", draft: str = "") -> Dict[str, str]:
    """The record a marker keeps so the wizard can come back to where the build was started."""
    return {"profile": profile or "", "draft": draft or "", "page": RESUME_PAGE}


def reopen_command(marker_path: str) -> str:
    return "fillet wizard --resume %s" % shlex.quote(marker_path)


def _q(value: Any) -> str:
    return shlex.quote(str(value))


_BODY = """\
#!/usr/bin/env bash
# Plausibility table build "@LABEL@", written by the Fillet launch wizard. Regenerate it from the wizard instead of editing it.
set -u -o pipefail

NAME=@NAME@
SESSION=@SESSION@
STATE_DIR=@STATE_DIR@
LOG=@LOG@
PYTHON=@PYTHON@
SCRIPT="$(readlink -f "$0")"

print_command() {
  cat <<'@END@'
@COMMAND@
@END@
}
if [ "${1:-}" = "--print" ]; then
  print_command
  exit 0
fi

die() {
  echo "$1" >&2
  exit "${2:-1}"
}

# The start time of a process (field 22 of /proc/PID/stat); it tells a live build from a reused process id.
record_start_time() {
  local stat
  stat="$(cat "/proc/$1/stat" 2>/dev/null)" || return 0
  stat="${stat##*) }"
  set -- ${stat}
  echo "${20:-}"
}

already_running() {
  [ -f "${STATE_DIR}/pid" ] || return 1
  local pid
  pid="$(cat "${STATE_DIR}/pid" 2>/dev/null)"
  [ -n "${pid}" ] || return 1
  kill -0 "${pid}" 2>/dev/null || return 1
  [ "$(cat "${STATE_DIR}/exit_code" 2>/dev/null)" = "running" ]
}

session_in_use() {
  command -v screen >/dev/null 2>&1 || return 1
  screen -ls 2>/dev/null | grep -Eq "[0-9]+\\.${SESSION}[[:space:]]"
}

check_ready() {
  [ -x "${PYTHON}" ] || die "Python was not found or is not executable: ${PYTHON}" 2
  mkdir -p "${STATE_DIR}" "$(dirname "${LOG}")" || die "Cannot create ${STATE_DIR}" 2
  if already_running; then
    die "This build is already running (process $(cat "${STATE_DIR}/pid")); nothing was started." 3
  fi
}

run_build() {
  mkdir -p "${STATE_DIR}" || die "Cannot create ${STATE_DIR}" 2
@ENV_EXPORTS@  echo "$$" > "${STATE_DIR}/pid"
  record_start_time "$$" > "${STATE_DIR}/starttime"
  echo running > "${STATE_DIR}/exit_code"
  date '+%Y-%m-%dT%H:%M:%S' > "${STATE_DIR}/started"
  rm -f "${STATE_DIR}/finished" "${STATE_DIR}/completion.json"
  # An interrupt or termination signal must not end this script before the exit code is written.
  trap ':' INT TERM
  {
    local rc=0
    trap 'rc=130' INT
    trap 'rc=143' TERM
@COMMAND_ARRAY@
    "${CMD[@]}" || rc=$?
    # The monitor reads these two files, so write them before the completion step (which may wait for an answer).
    echo "${rc}" > "${STATE_DIR}/exit_code"
    date '+%Y-%m-%dT%H:%M:%S' > "${STATE_DIR}/finished"
@FINISH@
    exit "${rc}"
  } 2>&1 | tee -i -a "${LOG}"
  exit "${PIPESTATUS[0]}"
}

start_screen() {
  if ! command -v screen >/dev/null 2>&1; then
    echo "screen is not installed; starting with nohup instead." >&2
    start_nohup
    return
  fi
  if session_in_use; then
    die "A screen session named ${SESSION} already exists, so nothing was started. Attach to it with: screen -r ${SESSION}" 3
  fi
  check_ready
  screen -dmS "${SESSION}" bash "${SCRIPT}" --run || die "screen could not start the session ${SESSION}" 4
  echo "Started in the screen session ${SESSION}."
  echo "  Watch it:   screen -r ${SESSION}   (leave it running with Ctrl+A then D)"
  echo "  Follow log: tail -f ${LOG}"
}

start_nohup() {
  check_ready
  command -v setsid >/dev/null 2>&1 || die "setsid is not installed, so the build cannot be started in the background. Use --foreground or --screen instead." 4
  setsid -f nohup bash "${SCRIPT}" --run </dev/null >/dev/null 2>&1 || die "The background start failed" 4
  echo "Started in the background with nohup."
  echo "  Follow log: tail -f ${LOG}"
}

case "${1:-}" in
  "") MODE=@DEFAULT_MODE@ ;;
  --screen) MODE=screen ;;
  --nohup) MODE=nohup ;;
  --foreground) MODE=foreground ;;
  --run) MODE=run ;;
  -h|--help) echo "Usage: bash $0 [--print | --foreground | --screen | --nohup]"; exit 0 ;;
  *) echo "Unknown option: $1" >&2; exit 2 ;;
esac

case "${MODE}" in
  screen) start_screen ;;
  nohup) start_nohup ;;
  foreground) check_ready; run_build ;;
  run) run_build ;;
esac
"""


def _fill(template: str, **tokens: str) -> str:
    import re
    return re.sub(r"@([A-Z_]+)@", lambda m: tokens[m.group(1)] if m.group(1) in tokens else m.group(0), template)


_ARGV_HEAD = 5          # python -m fillet.cli plausibility --verbose


def spec_fingerprint(spec: BuildSpec) -> str:
    """The digest the prepare-site script records beside a finished table (``launch.site_fingerprint``): a later chain
    for the same site description then reuses the table instead of moving it aside. '' for other build kinds."""
    if spec.kind != "regional" or len(spec.argv) <= _ARGV_HEAD or tuple(spec.argv[3:5]) != ("plausibility", "--verbose"):
        return ""
    import hashlib
    return hashlib.sha256("\0".join(spec.argv[_ARGV_HEAD:]).encode("utf-8")).hexdigest()[:16]


def spec_file(table: str) -> str:
    return (table[:-len(".tsv")] if table.endswith(".tsv") else table) + ".spec_sha"


def finish_argv(spec: BuildSpec, *, python: str, resume: Optional[Mapping[str, str]] = None, offer_reopen: bool = False,
                build_kind: Optional[str] = None) -> List[str]:
    argv = [python, "-m", "fillet.wizard.plaushandoff", "finish", "--state-dir", spec.state_dir, "--name",
            spec.site_name or os.path.basename(spec.state_dir), "--build-kind", build_kind or spec.kind,
            "--folder", spec.folder]
    if spec.table:
        argv += ["--table", spec.table]
    if spec.registry_id:
        argv += ["--registry-id", spec.registry_id]
    if spec.registry_note:
        argv += ["--registry-note", spec.registry_note]
    rec = dict(resume or {})
    if rec.get("profile"):
        argv += ["--profile", rec["profile"]]
    if rec.get("draft"):
        argv += ["--resume-draft", rec["draft"]]
    sha = spec_fingerprint(spec)
    if sha:
        argv += ["--spec-sha", sha]
    argv += ["--resume-page", rec.get("page") or RESUME_PAGE]
    if offer_reopen:
        argv.append("--offer-reopen")
    return argv


def build_script(spec: BuildSpec, *, python: Optional[str] = None, resume: Optional[Mapping[str, str]] = None,
                 offer_reopen: bool = False, default_mode: str = "screen") -> str:
    python = python or sys.executable
    command = " ".join(_q(t) for t in spec.argv)
    array = "    CMD=(%s)" % " ".join(_q(t) for t in spec.argv)
    env = "".join("  export %s=%s\n" % (k, _q(v)) for k, v in sorted(spec.env.items()))
    fin = finish_argv(spec, python=python, resume=resume, offer_reopen=offer_reopen)
    finish = "    %s --exit-code \"${rc}\" \\\n      || echo \"Note: the completion marker was not written.\" >&2" % " ".join(
        _q(t) for t in fin)
    end = PRINT_END
    while end in command:
        end += "_X"
    label = " ".join((spec.site_name or "table").split())
    return _fill(_BODY, LABEL=label, NAME=_q(spec.site_name or "table"),
                 SESSION=_q(session_name(spec)), STATE_DIR=_q(spec.state_dir), LOG=_q(spec.log_path), PYTHON=_q(python),
                 END=end, COMMAND=command, ENV_EXPORTS=env, COMMAND_ARRAY=array, FINISH=finish,
                 DEFAULT_MODE=default_mode)


def write_script(spec: BuildSpec, *, python: Optional[str] = None, resume: Optional[Mapping[str, str]] = None,
                 offer_reopen: bool = False, default_mode: str = "screen") -> str:
    """Write the script next to the build's folder (mode 0755) and return its path."""
    path = script_path(spec)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    text = build_script(spec, python=python, resume=resume, offer_reopen=offer_reopen, default_mode=default_mode)
    Path(path).write_text(text, encoding="utf-8")
    os.chmod(path, 0o755)
    return path


def launch_command(script: str, method: str) -> str:
    """The command line that starts the script the way *method* says."""
    flag = {"screen": "--screen", "nohup": "--nohup", "terminal": "--foreground"}.get(method, "--screen")
    return "bash %s %s" % (_q(script), flag)


# ------------------------------------------------------------------------------------------------ the finishing step

def display_available(environ: Mapping[str, str]) -> bool:
    return bool((environ.get("DISPLAY") or "").strip() or (environ.get("WAYLAND_DISPLAY") or "").strip())


def should_prompt(environ: Mapping[str, str], stdin_isatty: bool, offer: bool) -> bool:
    """Ask only when the user ticked the offer, a display exists and standard input is a terminal."""
    return bool(offer and stdin_isatty and display_available(environ))


def ask_reopen(stdin: TextIO, err: TextIO, timeout: float = PROMPT_TIMEOUT_S,
               wait: Optional[Callable[[TextIO, float], bool]] = None) -> bool:
    """Ask the yes/no question; no answer within *timeout* seconds, an empty line or anything but y/yes is No."""
    try:
        err.write(PROMPT_TEXT)
        err.flush()
    except (OSError, ValueError):
        return False
    if wait is None:
        def wait(stream: TextIO, seconds: float) -> bool:
            import select
            try:
                ready, _w, _x = select.select([stream], [], [], seconds)
            except (OSError, ValueError):
                return False
            return bool(ready)
    if not wait(stdin, timeout):
        err.write("\n(no answer, the wizard stays closed)\n")
        return False
    try:
        answer = stdin.readline()
    except (OSError, ValueError):
        return False
    return answer.strip().lower() in ("y", "yes")


def finish(args: argparse.Namespace, *, environ: Optional[Mapping[str, str]] = None, stdin: Optional[TextIO] = None,
           out: Optional[TextIO] = None, err: Optional[TextIO] = None, register: Optional[Callable[..., Any]] = None,
           opener: Optional[Callable[[str], Any]] = None, wait: Optional[Callable[[TextIO, float], bool]] = None) -> int:
    """Write the marker, register the table, print how to reopen the wizard, and maybe ask to reopen it. Returns 0."""
    environ = os.environ if environ is None else environ
    stdin = stdin if stdin is not None else sys.stdin
    out = out if out is not None else sys.stdout
    err = err if err is not None else sys.stderr
    code = int(args.exit_code)
    status = completion.status_for_exit(code)
    table = args.table or ""
    regional = args.build_kind == "regional"
    built: List[Dict[str, str]] = []
    extra: Dict[str, Any] = {"build_kind": args.build_kind, "output": table if regional else "", "folder": args.folder or "",
                             "profile": args.profile or "",
                             "resume": resume_record(args.profile or "", args.resume_draft or ""),
                             "site": {"name": args.name, "registry_id": args.registry_id or "", "note": args.registry_note or ""},
                             "registered": ""}
    extra["resume"]["page"] = args.resume_page or RESUME_PAGE
    if code == 0 and regional and table and os.path.isfile(table):
        built.append({"part": "site", "kind": "site_table", "path": table})
        if getattr(args, "spec_sha", ""):
            try:                                        # only for a usable table, so an empty result is built again
                from . import pagecore
                if pagecore.count_table_rows(table) > 0:
                    Path(spec_file(table)).write_text(args.spec_sha + "\n", encoding="utf-8")
            except Exception:                           # noqa: BLE001 - a convenience record only
                pass
        if args.registry_id:
            try:
                if register is None:
                    from . import pagecore
                    register = pagecore.register_site_table
                taxa, entry_id, problem = register(table, args.registry_id, args.registry_note or "")
                extra["site"]["taxa"] = taxa
                extra["registered"] = entry_id or ""
                if not entry_id:
                    extra["site"]["registration_problem"] = problem
                    print("Note: the table was not registered (%s)." % (problem or "unknown reason"), file=err)
            except Exception as exc:                    # noqa: BLE001 - registering is a convenience only
                extra["site"]["registration_problem"] = str(exc)
                print("Note: the table was not registered (%s)." % exc, file=err)
    marker = completion.write_marker(args.state_dir, kind=completion.KIND_PLAUSIBILITY, status=status, exit_code=code,
                                     name=args.name or "", built=built, remember=False, extra=extra)
    marker_file = str(completion.marker_path(args.state_dir))
    if status != completion.STATUS_OK:
        print("Plausibility build did not finish (exit code %d). Marker: %s" % (code, marker_file), file=out)
        return 0
    print("Plausibility build complete. Reopen the Fillet setup wizard with: %s" % reopen_command(marker_file), file=out)
    out.flush()
    ask = should_prompt(environ, bool(getattr(stdin, "isatty", lambda: False)()), bool(args.offer_reopen))
    if ask and ask_reopen(stdin, err, wait=wait):
        try:
            (opener or open_wizard)(marker_file)
        except Exception as exc:                        # noqa: BLE001
            print("The wizard could not be opened: %s" % exc, file=err)
    return 0


def open_wizard(marker_file: str) -> None:
    """Start ``fillet wizard --resume`` detached from this terminal session (the build script is ending)."""
    subprocess.Popen([sys.executable, "-m", "fillet.cli", "wizard", "--resume", marker_file], stdin=subprocess.DEVNULL,
                     stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, start_new_session=True)


def main(argv: Optional[Sequence[str]] = None, **kwargs: Any) -> int:
    ap = argparse.ArgumentParser(prog="python -m fillet.wizard.plaushandoff",
                                 description="Finish a plausibility table build that was handed to the terminal.")
    sub = ap.add_subparsers(dest="cmd", required=True)
    f = sub.add_parser("finish", help="write the completion marker and say how to reopen the wizard")
    f.add_argument("--state-dir", required=True)
    f.add_argument("--exit-code", type=int, default=0)
    f.add_argument("--name", default="")
    f.add_argument("--build-kind", default="regional", choices=("regional", "samples"))
    f.add_argument("--folder", default="")
    f.add_argument("--table", default="")
    f.add_argument("--registry-id", default="")
    f.add_argument("--registry-note", default="")
    f.add_argument("--profile", default="")
    f.add_argument("--resume-draft", default="")
    f.add_argument("--spec-sha", default="")
    f.add_argument("--resume-page", default=RESUME_PAGE)
    f.add_argument("--offer-reopen", action="store_true")
    args = ap.parse_args(list(argv) if argv is not None else None)
    return finish(args, **kwargs)


if __name__ == "__main__":
    sys.exit(main())
