"""Turn a site description or a sample sheet into a :class:`~fillet.wizard.buildprogress.BuildSpec` (Qt-free)."""
from __future__ import annotations

import os
import sys
import time
from typing import Any, List, Optional, Sequence

from . import buildprogress as bp
from . import prebuild, sitegeo


def _area_text(site: "sitegeo.SiteSpec") -> str:
    if site.mode == "bbox" and site.bbox is not None:
        w, s, e, n = site.bbox
        return "box from %.3f to %.3f east, %.3f to %.3f north" % (w, e, s, n)
    if site.lat is None or site.lon is None:
        return "no place given"
    return "point %.4f, %.4f with a radius of %.0f km" % (site.lat, site.lon, sitegeo.radius_km(site))


def age_text(age_years: float) -> str:
    if not age_years:
        return "present day"
    return "%s years (%s)" % (format(int(round(age_years)), ","), sitegeo.age_label(age_years))


def sources_text(site: "sitegeo.SiteSpec", flyguide_found: bool) -> str:
    parts = []
    if site.use_gbif:
        parts.append("modern records (GBIF)" if flyguide_found else "modern records (GBIF; FlyGuide not found, skipped)")
    if site.use_palaeo:
        parts.append("fossil and pollen records" if site.age_years > sitegeo.PALAEO_MIN_AGE_YEARS
                     else "fossil and pollen records (not used: sample is too young)")
    return ", ".join(parts) or "none"


def regional_spec(site: "sitegeo.SiteSpec", folder: str, *, groups: Optional[Sequence[Sequence[str]]] = None,
                  python: Optional[str] = None, env: Optional[dict] = None, flyguide_found: bool = True,
                  use_table: Any = None, title: str = "Building the plausibility table") -> bp.BuildSpec:
    """The build of one regional table for *site* into *folder* (the command is the one the saved script runs)."""
    paths = sitegeo.output_paths(folder, site.name)
    slug = sitegeo.slug(site.name)
    tokens: List[str] = [python or sys.executable, "-m", "fillet.cli", "plausibility", "--verbose"]
    for group in (groups if groups is not None else sitegeo.plausibility_groups(site, paths["table"])):
        tokens.extend(group)
    try:
        queries = bp.expected_queries(list(site.taxa_groups or sitegeo.DEFAULT_TAXA), sitegeo.tier_bboxes(site))
    except Exception:                                    # noqa: BLE001 - only a hint for the confirmation line
        queries = None
    gbif_on = site.use_gbif and flyguide_found
    return bp.BuildSpec(
        kind="regional", title=title, site_name=site.name,
        header_lines=("Site: %s" % site.name, "Area: %s" % _area_text(site), "Age: %s" % age_text(site.age_years),
                      "Sources: %s" % sources_text(site, flyguide_found)),
        confirm_lines=bp.confirmation_lines(groups=list(site.taxa_groups or sitegeo.DEFAULT_TAXA), use_gbif=gbif_on,
                                            use_palaeo=site.use_palaeo and site.age_years > sitegeo.PALAEO_MIN_AGE_YEARS,
                                            queries=queries),
        argv=tuple(tokens), env=dict(env or {}),
        log_path=os.path.join(os.path.abspath(folder), "plausibility_build_%s.log" % slug),
        state_dir=os.path.join(os.path.abspath(folder), "%s.build_state" % slug),
        folder=os.path.abspath(folder), table=paths["table"], registry_id=sitegeo.registry_id(site.name),
        registry_note=sitegeo.registry_note(site), use_table=use_table)


def samples_spec(jobs: Sequence[Any], folder: str, *, name: str = "per_sample", cache_text: str = "",
                 groups: Optional[List[str]] = None, use_gbif: bool = True, use_palaeo: bool = True,
                 python: Optional[str] = None, env: Optional[dict] = None) -> bp.BuildSpec:
    """The combined pre-build of the per-sample tables of *jobs* (``plausmodel.PrefetchJob`` items)."""
    os.makedirs(folder, exist_ok=True)
    stamp = time.strftime("%Y%m%d_%H%M%S")
    jobs_path = prebuild.write_jobs(os.path.join(folder, "%s_%s.jobs.json" % (name, stamp)), jobs)
    sites = len(jobs)
    header = ["%d site%s from the sample sheet" % (sites, "" if sites == 1 else "s")]
    header.extend(j.label for j in list(jobs)[:6])
    if sites > 6:
        header.append("and %d more" % (sites - 6))
    if cache_text:
        header.append(cache_text)
    return bp.BuildSpec(
        kind="samples", title="Building the per-sample plausibility tables", site_name=name,
        header_lines=tuple(header),
        confirm_lines=bp.confirmation_lines(groups=groups or list(sitegeo.DEFAULT_TAXA), use_gbif=use_gbif,
                                            use_palaeo=use_palaeo, sites=sites),
        argv=tuple(prebuild.runner_argv(jobs_path, python)), env=dict(env or {}),
        log_path=os.path.join(folder, "%s_%s.log" % (name, stamp)),
        state_dir=os.path.join(folder, "%s_%s.build_state" % (name, stamp)), folder=folder,
        stop_text=("The pre-build stops now. Tables that are finished stay in the cache and the run will use them; the "
                   "rest are built when the run needs them. Stop now?"))
