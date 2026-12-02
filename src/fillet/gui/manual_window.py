"""The Fillet Manual window: one non-modal window with a table of contents, search, back/forward and anchors.

Content comes from :mod:`fillet.manual` (Qt-free).  Every ``?`` button, "Learn more" link and Help-menu entry opens a page of
this window (``ExplainerHub.show`` forwards here).  Badges, tier symbols, colour zones and simulation-truth colours appear as
IMAGES painted with the real painters (``fillet.badges``, ``fillet.tier_symbols``), so they always match the tree and the
Legend.  Colours follow the active application palette, so every theme works.

Keys: F1 (opened from the main window), Esc (close), Alt+Left / Alt+Right (back / forward), Ctrl+F (search), Backspace (back).
"""
from __future__ import annotations

from typing import Dict, List, Optional, Tuple

from qtpy.QtCore import QEvent, QObject, QRectF, QSize, Qt, QUrl
from qtpy.QtGui import QColor, QDesktopServices, QImage, QKeySequence, QPainter, QPalette, QPen, QTextDocument
from qtpy.QtWidgets import (
    QApplication, QDialog, QHBoxLayout, QLabel, QLineEdit, QShortcut, QSplitter, QTextBrowser, QToolButton,
    QTreeWidget, QTreeWidgetItem, QVBoxLayout, QWidget,
)

from .. import manual as _man
from . import placement

MANUAL_WIDTH, MANUAL_HEIGHT = 1040, 720
_IMG_CACHE: Dict[str, QImage] = {}


# ── images painted with the real painters ──────────────────────────────────────────────────────────────────────────

def make_image(token: str) -> Optional[QImage]:
    """The QImage for a ``fillet-img:KIND/...`` token (``None`` if unknown). Needs a QGuiApplication."""
    img = _IMG_CACHE.get(token)
    if img is not None:
        return img
    spec = token[len(_man.IMG_PREFIX):] if token.startswith(_man.IMG_PREFIX) else token
    kind, _, rest = spec.partition("/")
    try:
        if kind == "badge":
            from .. import badges as bd
            fam, _, st = rest.partition("/")
            state = int(st) if fam == "tier" else st
            img = bd.badge_image(fam, state, 20, 2.0)
        elif kind == "tier":
            from .. import tier_symbols as ts
            img = ts.tier_pixmap(int(rest), 20, None, 2.0).toImage()
        elif kind in ("dot", "swatch"):
            img = _colour_image(kind, "#" + rest)
    except Exception:
        img = None
    if img is not None:
        _IMG_CACHE[token] = img
    return img


def _colour_image(kind: str, hex_colour: str) -> QImage:
    dpr = 2.0
    w, h = (28, 14) if kind == "swatch" else (14, 14)
    img = QImage(int(w * dpr), int(h * dpr), QImage.Format_ARGB32_Premultiplied)
    img.setDevicePixelRatio(dpr)
    img.fill(Qt.transparent)
    p = QPainter(img)
    p.setRenderHint(QPainter.Antialiasing, True)
    p.setPen(QPen(QColor("#05080C"), 1.0))
    p.setBrush(QColor(hex_colour))
    r = QRectF(1, 1, w - 2, h - 2)
    if kind == "dot":
        p.drawEllipse(r)
    else:
        p.drawRoundedRect(r, 2, 2)
    p.end()
    return img


def _mix(a: QColor, b: QColor, t: float) -> QColor:
    return QColor(int(a.red() * (1 - t) + b.red() * t), int(a.green() * (1 - t) + b.green() * t),
                  int(a.blue() * (1 - t) + b.blue() * t))


def palette_colours(pal: Optional[QPalette] = None) -> Dict[str, str]:
    """The colour tokens of the manual for the active palette."""
    pal = pal or QApplication.palette()
    base, text = pal.color(QPalette.Base), pal.color(QPalette.Text)
    link = pal.color(QPalette.Link)
    if abs(link.lightness() - base.lightness()) < 60:      # an unreadable default link colour: fall back to a contrast one
        link = _mix(text, QColor("#3d8bd8"), 0.6)
    head = _mix(text, link, 0.55)
    return {"@FG@": text.name(), "@HEAD@": head.name(), "@LINK@": link.name(), "@DIM@": _mix(text, base, 0.4).name(),
            "@BAND@": _mix(base, link, 0.22).name(), "@BANDFG@": text.name(), "@RULE@": _mix(text, base, 0.7).name()}


class ManualBrowser(QTextBrowser):
    """QTextBrowser that resolves ``fillet-img:`` image tokens with the real painters."""

    def loadResource(self, rtype, url):      # noqa: N802
        if rtype == QTextDocument.ImageResource and url.scheme() == "fillet-img":
            img = make_image(url.toString())
            if img is not None:
                return img
        return super().loadResource(rtype, url)


# ── the window ─────────────────────────────────────────────────────────────────────────────────────────────────────

class ManualWindow(QDialog):
    """Non-modal "Fillet Manual" window."""

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.setObjectName("FilletManualWindow")
        self.setWindowTitle("Fillet Manual")
        self.setModal(False)
        self.setWindowFlag(Qt.WindowMinMaxButtonsHint, True)
        self.setWindowFlag(Qt.WindowCloseButtonHint, True)
        self.resize(MANUAL_WIDTH, MANUAL_HEIGHT)
        self.setMinimumSize(560, 360)
        self._history: List[Tuple[str, str]] = []
        self._pos = -1
        self._current: Optional[str] = None
        self._items: Dict[str, QTreeWidgetItem] = {}
        self._build()
        self._fill_toc()
        self.open_page("start.welcome", push=True)

    # -- construction --------------------------------------------------------------------------------------------
    def _build(self) -> None:
        self._back = self._tool("<", "Back", "Back to the previous page (Alt+Left)", self.go_back)
        self._fwd = self._tool(">", "Forward", "Forward (Alt+Right)", self.go_forward)
        self._home = self._tool("Home", "Home", "Go to the first page", lambda: self.open_page("start.welcome"))
        self._gloss = self._tool("Glossary", "Glossary", "Jump to the glossary", lambda: self.open_page("glossary"))
        self._title = QLabel("")
        self._title.setStyleSheet("font-weight:bold;")
        top = QHBoxLayout()
        for w in (self._back, self._fwd, self._home, self._gloss):
            top.addWidget(w)
        top.addWidget(self._title, 1)

        self._search = QLineEdit()
        self._search.setObjectName("manual_search")
        self._search.setPlaceholderText("Search the manual…")
        self._search.setClearButtonEnabled(True)
        self._search.setAccessibleName("Search the manual")
        self._search.textChanged.connect(self._on_search)
        self._search.returnPressed.connect(self._open_first_hit)
        self._hits = QLabel("")
        self._hits.setVisible(False)
        self._toc = QTreeWidget()
        self._toc.setWordWrap(True)
        self._toc.setObjectName("manual_toc")
        self._toc.setHeaderHidden(True)
        self._toc.setAccessibleName("Manual contents")
        self._toc.currentItemChanged.connect(self._on_toc_current)
        self._toc.itemActivated.connect(lambda it, _c=0: self._on_toc_current(it, None))
        left = QWidget()
        ll = QVBoxLayout(left)
        ll.setContentsMargins(0, 0, 0, 0)
        ll.addWidget(self._search)
        ll.addWidget(self._hits)
        ll.addWidget(self._toc, 1)

        self._browser = ManualBrowser()
        self._browser.setObjectName("manual_browser")
        self._browser.setOpenLinks(False)
        self._browser.setOpenExternalLinks(False)
        self._browser.anchorClicked.connect(self._on_anchor)
        self._browser.setAccessibleName("Manual page")
        self._split = QSplitter(Qt.Horizontal)
        self._split.addWidget(left)
        self._split.addWidget(self._browser)
        self._split.setStretchFactor(1, 1)
        self._split.setSizes([330, MANUAL_WIDTH - 350])
        lay = QVBoxLayout(self)
        lay.addLayout(top)
        lay.addWidget(self._split, 1)
        foot = QLabel("F1 opens this manual from anywhere. Esc closes it; Alt+Left and Alt+Right go back and forward.")
        foot.setStyleSheet("font-size:8pt;")
        foot.setWordWrap(True)
        lay.addWidget(foot)
        for seq, fn in (("Alt+Left", self.go_back), ("Alt+Right", self.go_forward), ("Ctrl+F", self._focus_search)):
            sc = QShortcut(QKeySequence(seq), self)
            sc.activated.connect(fn)
        self._update_nav()

    def _tool(self, text: str, name: str, tip: str, fn) -> QToolButton:
        b = QToolButton()
        b.setText(text)
        b.setToolTip(tip)
        b.setAccessibleName(name)
        b.setAutoRaise(True)
        b.clicked.connect(lambda _=False: fn())
        return b

    def _fill_toc(self) -> None:
        self._toc.clear()
        self._items = {}
        for sec, ps in _man.sections():
            top = QTreeWidgetItem([sec.title])
            f = top.font(0)
            f.setBold(True)
            top.setFont(0, f)
            top.setFlags(top.flags() & ~Qt.ItemIsSelectable)
            top.setData(0, Qt.UserRole, "")
            self._toc.addTopLevelItem(top)
            for p in ps:
                it = QTreeWidgetItem([p.title])
                it.setData(0, Qt.UserRole, p.id)
                it.setToolTip(0, p.title)
                top.addChild(it)
                self._items[p.id] = it
            top.setExpanded(True)

    # -- public API ----------------------------------------------------------------------------------------------
    def current_page_id(self) -> Optional[str]:
        return self._current

    def current_id(self) -> Optional[str]:
        """The explainer id of the current page when it is an explainer page, else the page id."""
        p = _man.page(self._current or "")
        return (p.explainer or p.id) if p is not None else None

    def history(self) -> List[Tuple[str, str]]:
        return list(self._history)

    def can_go_back(self) -> bool:
        return self._pos > 0

    def can_go_forward(self) -> bool:
        return 0 <= self._pos < len(self._history) - 1

    def toc_page_ids(self) -> List[str]:
        return list(self._items)

    def visible_page_ids(self) -> List[str]:
        return [pid for pid, it in self._items.items() if not it.isHidden()]

    def plain_text(self) -> str:
        return self._browser.toPlainText()

    def open_target(self, target: str) -> bool:
        """Open an explainer id / ``expl:`` / ``page:`` / ``gloss:`` / ``spoke:`` target; False if it does not exist."""
        r = _man.resolve(target)
        if r is None:
            return False
        self.open_page(r[0], r[1])
        return True

    def open_page(self, page_id: str, anchor: str = "", push: bool = True) -> bool:
        p = _man.page(page_id)
        if p is None:
            return False
        if push:
            del self._history[self._pos + 1:]
            if not self._history or self._history[-1] != (page_id, anchor):
                self._history.append((page_id, anchor))
            self._pos = len(self._history) - 1
        self._render(p, anchor)
        self._current = page_id
        self._title.setText(p.title)
        self.setWindowTitle(f"Fillet Manual: {p.title}")
        it = self._items.get(page_id)
        if it is not None:
            self._toc.blockSignals(True)
            self._toc.setCurrentItem(it)
            self._toc.blockSignals(False)
            self._toc.scrollToItem(it)
        self._update_nav()
        return True

    def go_back(self) -> None:
        if self.can_go_back():
            self._pos -= 1
            pid, anc = self._history[self._pos]
            self.open_page(pid, anc, push=False)

    def go_forward(self) -> None:
        if self.can_go_forward():
            self._pos += 1
            pid, anc = self._history[self._pos]
            self.open_page(pid, anc, push=False)

    def show_manual(self, target: Optional[str] = None, near: Optional[QWidget] = None) -> "ManualWindow":
        """Open (and raise) the window, optionally at ``target``; always placed fully on the visible screen."""
        if target:
            self.open_target(target)
        first = not self.isVisible()
        self.show()
        if first:
            ref = self.parentWidget() or (near.window() if near is not None else None)
            placement.center_on_screen_of(self, ref=ref, fraction=0.70, preferred=QSize(MANUAL_WIDTH, MANUAL_HEIGHT))
        self.raise_()
        self.activateWindow()
        return self

    def refresh_theme(self) -> None:
        """Re-render the page when the palette changed since it was drawn (keeps the scroll anchor)."""
        if self._current and getattr(self, "_rendered_colours", None) != palette_colours():
            p = _man.page(self._current)
            if p is not None:
                self._render(p, getattr(self, "_last_anchor", ""))

    def showEvent(self, e) -> None:      # noqa: N802
        self.refresh_theme()
        super().showEvent(e)

    # -- rendering -----------------------------------------------------------------------------------------------
    def _render(self, p: "_man.Page", anchor: str) -> None:
        self._last_anchor = anchor
        self._rendered_colours = palette_colours()
        if p.kind == "md":
            self._browser.setMarkdown(p.html)
        else:
            self._browser.setHtml(_man.apply_colours(p.html, palette_colours()))      # images: ManualBrowser.loadResource
        if anchor:
            self._browser.scrollToAnchor(anchor)
        else:
            self._browser.verticalScrollBar().setValue(0)
        words = self._search.text().strip().split()
        if words:
            self._browser.find(words[0])

    def _update_nav(self) -> None:
        self._back.setEnabled(self.can_go_back())
        self._fwd.setEnabled(self.can_go_forward())

    # -- interaction ---------------------------------------------------------------------------------------------
    def _on_toc_current(self, item, _prev=None) -> None:
        if item is None:
            return
        pid = item.data(0, Qt.UserRole)
        if pid and pid != self._current:
            self.open_page(pid)

    def _on_anchor(self, url: QUrl) -> None:
        s = url.toString()
        if s.startswith("#"):
            self._browser.scrollToAnchor(s[1:])
            return
        if s.startswith(("http://", "https://", "mailto:")):
            QDesktopServices.openUrl(url)
            return
        self.open_target(s)

    def _focus_search(self) -> None:
        self._search.setFocus()
        self._search.selectAll()

    def _on_search(self, text: str) -> None:
        q = text.strip()
        if not q:
            for it in self._items.values():
                it.setHidden(False)
            for i in range(self._toc.topLevelItemCount()):
                self._toc.topLevelItem(i).setHidden(False)
            self._hits.setText("")
            self._hits.setVisible(False)
            return
        hits = [p.id for p, _s in _man.search(q)]
        ok = set(hits)
        for pid, it in self._items.items():
            it.setHidden(pid not in ok)
        for i in range(self._toc.topLevelItemCount()):
            top = self._toc.topLevelItem(i)
            top.setHidden(all(top.child(j).isHidden() for j in range(top.childCount())))
        self._hits.setText(f"{len(hits)} page{'s' if len(hits) != 1 else ''} match" if hits else "No page matches")
        self._hits.setVisible(True)
        self._first_hit = hits[0] if hits else None

    def _open_first_hit(self) -> None:
        hit = getattr(self, "_first_hit", None)
        if hit and self._search.text().strip():
            self.open_page(hit)

    def keyPressEvent(self, e) -> None:      # noqa: N802
        if e.key() == Qt.Key_Escape:
            self.close()
            e.accept()
            return
        if e.key() == Qt.Key_Backspace and not self._search.hasFocus() and self.can_go_back():
            self.go_back()
            e.accept()
            return
        super().keyPressEvent(e)

    def sizeHint(self) -> QSize:      # noqa: N802
        return QSize(MANUAL_WIDTH, MANUAL_HEIGHT)


# ── module-level access ────────────────────────────────────────────────────────────────────────────────────────────

_WINDOW: Optional[ManualWindow] = None


def manual_window(parent: Optional[QWidget] = None, create: bool = True) -> Optional[ManualWindow]:
    """The one Fillet Manual window of the process (created on first use, parented to ``parent`` = the main window)."""
    global _WINDOW
    if _WINDOW is not None:
        try:
            _WINDOW.objectName()
        except RuntimeError:          # the C++ object was deleted (e.g. test teardown)
            _WINDOW = None
    if _WINDOW is None and create:
        _WINDOW = ManualWindow(parent)
    return _WINDOW


def reset_manual_window() -> None:
    global _WINDOW
    if _WINDOW is not None:
        try:
            _WINDOW.close()
            _WINDOW.deleteLater()
        except RuntimeError:
            pass
    _WINDOW = None


def open_manual(target: Optional[str] = None, near: Optional[QWidget] = None,
                parent: Optional[QWidget] = None) -> ManualWindow:
    """Open the manual (at ``target``: an explainer id, ``page:ID``, ``gloss:ID`` ...) next to the main window."""
    if parent is None and near is not None:
        parent = near.window()
    win = manual_window(parent)
    return win.show_manual(target, near=near)


# ── F1 ─────────────────────────────────────────────────────────────────────────────────────────────────────────────

_F1_ATTR = "_fillet_manual_f1"


def context_topic(widget: Optional[QWidget]) -> Optional[str]:
    """Explainer id attached (``attach_explainer``) to ``widget`` or the nearest parent that has one, else None."""
    w = widget
    while w is not None:
        eid = w.property("explainer_id")
        if eid and _man.has_page(str(eid)):
            return str(eid)
        mt = w.property("manual_target")
        if mt and _man.resolve(str(mt)) is not None:
            return str(mt)
        w = w.parentWidget()
    return None


def _default_parent() -> Optional[QWidget]:
    from qtpy.QtWidgets import QMainWindow
    act = QApplication.activeWindow()
    if isinstance(act, QMainWindow):
        return act
    for w in QApplication.topLevelWidgets():
        if isinstance(w, QMainWindow) and w.isVisible():
            return w
    return act


class _F1Filter(QObject):
    """F1 anywhere opens the manual (at the focused widget's topic when it has one).  A per-widget F1 QShortcut (see
    ``attach_explainer``) wins first because Qt consumes the key for it; this filter sees only the F1 presses left over, so
    there is never an 'ambiguous shortcut'."""

    def eventFilter(self, obj, ev):      # noqa: N802
        try:
            if ev.type() == QEvent.KeyPress and ev.key() == Qt.Key_F1 and not ev.isAutoRepeat() \
                    and ev.modifiers() == Qt.NoModifier:
                win = manual_window(None, create=False)
                active = QApplication.activeWindow()
                if win is not None and active is win:
                    return True                        # already in the manual
                open_manual(context_topic(QApplication.focusWidget()), parent=_default_parent())
                return True
        except Exception:     # pragma: no cover
            pass
        return False


def install_manual_hotkey(app: Optional[QApplication] = None) -> Optional[QObject]:
    """Install the F1 handler once per QApplication (idempotent)."""
    app = app or QApplication.instance()
    if app is None:
        return None
    f = getattr(app, _F1_ATTR, None)
    if f is None:
        f = _F1Filter(app)
        app.installEventFilter(f)
        setattr(app, _F1_ATTR, f)
    return f
