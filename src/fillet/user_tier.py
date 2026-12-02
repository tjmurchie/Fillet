"""User-assigned evidence tier T6 (a reversible "user contaminant" override).  Pure functions, no Qt.

The computed evidence tier is never changed on disk: the ``authenticity_tier`` columns of the .fillet are read-only here.
The override lives in a separate user layer (the browser stores it with the other user marks, keyed by file, in the
viewer settings) and is applied to the IN-MEMORY tree the views read:

* ``metrics["authenticity_tier"]``  becomes the EFFECTIVE tier (``USER_TIER`` = 6) for a marked taxon, so the tree, the Top
  Taxa list, the evidence-tier filter, the badges, the legend counts and the exports all agree;
* ``metrics["authenticity_tier_computed"]`` keeps the computed tier (``None`` when the file had none);
* ``metrics["authenticity_tier_user"]`` is True while the override is applied.

Restoring puts the computed tier back from ``authenticity_tier_computed``.  The same is done for the per-sample metrics
inside ``metrics["by_sample"]`` so a multi-sample file shows one consistent tier for the taxon.
"""
from __future__ import annotations

from typing import Any, Dict, Iterable, List, Optional, Set, Tuple

USER_TIER = 6
KEY_USER = "authenticity_tier_user"
KEY_COMPUTED = "authenticity_tier_computed"
KEY_BADGE_COMPUTED = "authenticity_badge_computed"
_BADGE_T6 = "✕"        # same character as evidence_tier.BADGES[6]


def subtree_taxids(node: Dict[str, Any]) -> List[str]:
    """Taxids of ``node`` and all its descendants as the tree is NOW (the subtree at the time of marking)."""
    out: List[str] = []
    stack = [node]
    while stack:
        n = stack.pop()
        tid = str(n.get("taxid") or "")
        if tid and not n.get("is_virtual_node"):
            out.append(tid)
        stack.extend(n.get("children") or [])
    return out


def _set(m: Dict[str, Any]) -> None:
    if m.get(KEY_USER):
        return
    m[KEY_COMPUTED] = m.get("authenticity_tier")
    m[KEY_BADGE_COMPUTED] = m.get("authenticity_badge")
    m["authenticity_tier"] = USER_TIER
    m["authenticity_badge"] = _BADGE_T6
    m[KEY_USER] = True


def _restore(m: Dict[str, Any]) -> None:
    if not m.get(KEY_USER):
        return
    computed = m.pop(KEY_COMPUTED, None)
    badge = m.pop(KEY_BADGE_COMPUTED, None)
    if computed is None:
        m.pop("authenticity_tier", None)
    else:
        m["authenticity_tier"] = computed
    if badge is None:
        m.pop("authenticity_badge", None)
    else:
        m["authenticity_badge"] = badge
    m.pop(KEY_USER, None)


def _apply_metrics(m: Dict[str, Any], want: bool) -> None:
    (_set if want else _restore)(m)
    for sm in (m.get("by_sample") or {}).values():
        if isinstance(sm, dict):
            (_set if want else _restore)(sm)


def apply_overrides(tree: Optional[Dict[str, Any]], overrides: Iterable[str]) -> int:
    """Make the in-memory tree match ``overrides`` (taxids set to T6): apply the missing ones, restore the ones no longer
    listed.  Idempotent.  Returns how many nodes carry the override afterwards."""
    if not tree:
        return 0
    wanted: Set[str] = {str(t) for t in overrides}
    count = 0
    stack = [tree]
    while stack:
        n = stack.pop()
        m = n.get("metrics")
        if isinstance(m, dict) and not n.get("is_virtual_node"):
            want = str(n.get("taxid") or "") in wanted
            _apply_metrics(m, want)
            if want:
                count += 1
        stack.extend(n.get("children") or [])
    return count


def tier_info(metrics: Optional[Dict[str, Any]]) -> Tuple[Optional[int], Optional[int], bool]:
    """(effective tier, computed tier, user_set) of one metrics mapping."""
    m = metrics or {}
    eff = m.get("authenticity_tier")
    user = bool(m.get(KEY_USER))
    comp = m.get(KEY_COMPUTED) if user else eff
    return (None if eff is None else int(eff)), (None if comp is None else int(comp)), user


def is_user_set(metrics: Optional[Dict[str, Any]]) -> bool:
    return bool((metrics or {}).get(KEY_USER))


def user_tier_text(metrics: Optional[Dict[str, Any]]) -> str:
    """'computed T2, user-set T6' for a user-set taxon, '' otherwise."""
    eff, comp, user = tier_info(metrics)
    if not user:
        return ""
    return f"computed {'T' + str(comp) if comp is not None else 'no tier'}, user-set T{eff}"


def effective_tier(metrics: Optional[Dict[str, Any]]) -> Optional[int]:
    return tier_info(metrics)[0]


def computed_tier(metrics: Optional[Dict[str, Any]]) -> Optional[int]:
    return tier_info(metrics)[1]


# ---- persistence (QSettings-like object: setValue / remove / value / childKeys / beginGroup / endGroup) -------------
# Same store and key style as the other user marks (``reviewMarks/<file hash>/<taxid>``): ``userTier/<file hash>/<taxid>``.
def settings_group(db_hash: str) -> str:
    return f"userTier/{db_hash}"


def content_key(path: str, created_at: str = "", size: Optional[int] = None) -> str:
    """The store key of one .fillet file. It follows the file's CONTENT identity, not the path string: the file name plus the
    ``created_at`` stamp the build wrote into it (so a rerun that rewrites the same path starts with no stale marks, and the same
    file seen through another mount path keeps its marks). Without a stamp it falls back to the resolved path and the size.
    Starts with ``c`` so it never collides with a legacy path hash (12 hex digits)."""
    import hashlib
    import os
    if created_at:
        ident = f"{os.path.basename(path)}|{created_at}"
    else:
        ident = f"{os.path.realpath(path)}|{size if size is not None else ''}"
    return "c" + hashlib.md5(ident.encode("utf-8")).hexdigest()[:11]


def migrate_legacy(settings: Any, db_hash: str, legacy_hash: str) -> int:
    """Copy the marks saved under the old path-string key into the new content key (once: only when the new group is empty).
    The old keys are left in place. Returns how many marks were copied."""
    if not db_hash or not legacy_hash or db_hash == legacy_hash:
        return 0
    marker = f"{settings_group(db_hash)}/_migrated"
    if settings.value(marker, "") == "1" or load_overrides(settings, db_hash):
        return 0
    old = load_overrides(settings, legacy_hash)
    if old:
        store_overrides(settings, db_hash, old, True)
    settings.setValue(marker, "1")                    # the value is not "6", so load_overrides never reads it as a mark
    return len(old)


def load_overrides(settings: Any, db_hash: str) -> Set[str]:
    if not db_hash:
        return set()
    settings.beginGroup(settings_group(db_hash))
    try:
        return {str(k) for k in settings.childKeys() if str(settings.value(k, "")) == str(USER_TIER)}
    finally:
        settings.endGroup()


def store_overrides(settings: Any, db_hash: str, taxids: Iterable[str], mark: bool) -> None:
    """Add (``mark``) or remove the override of ``taxids`` in the store."""
    if not db_hash:
        return
    for t in taxids:
        key = f"{settings_group(db_hash)}/{t}"
        if mark:
            settings.setValue(key, str(USER_TIER))
        else:
            settings.remove(key)


def count_user_set(tree: Optional[Dict[str, Any]]) -> int:
    if not tree:
        return 0
    n_user = 0
    stack = [tree]
    while stack:
        n = stack.pop()
        if is_user_set(n.get("metrics")):
            n_user += 1
        stack.extend(n.get("children") or [])
    return n_user
