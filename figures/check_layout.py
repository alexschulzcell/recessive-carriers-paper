"""Automatic layout check of a figure before it is saved: text overlapping text, text on markers or lines, text reaching
into a neighbouring panel, font sizes below the journal minimum, thousands without a separator, and figure width and
height. The check complements, and does not replace, looking at the figure.

Used by style.save(); can also be called directly: check(fig, name="fig1")."""
import re

import numpy as np
from matplotlib.collections import LineCollection, PathCollection
from matplotlib.text import Text

from style import FONT_MIN, HEIGHT_MAX, WIDTH_MM

TOL = 0.5  # pixels of the 72-dpi renderer (about 0.18 mm)


def _hidden_tick_labels(fig):
    """Tick labels outside the visible axis range are not drawn."""
    hidden = set()
    for ax in fig.axes:
        for axis, (lo, hi) in ((ax.xaxis, sorted(ax.get_xlim())), (ax.yaxis, sorted(ax.get_ylim()))):
            eps = (hi - lo) * 1e-9
            for tick in axis.get_major_ticks() + axis.get_minor_ticks():
                if not (lo - eps <= tick.get_loc() <= hi + eps):
                    hidden.update({tick.label1, tick.label2})
    return hidden


def _texts(fig):
    hidden = _hidden_tick_labels(fig)
    out = []
    for t in fig.findobj(Text):
        if t in hidden or not (t.get_visible() and t.get_text().strip() and t.get_alpha() != 0):
            continue
        if t.axes is not None and not t.axes.get_visible():
            continue
        out.append(t)
    return out


def _bbox(t, renderer):
    try:
        return Text.get_window_extent(t, renderer)  # for annotations: the text only, without the leader line
    except Exception:
        return None


def _rotated(t):
    return t.get_rotation() % 180 not in (0.0, 90.0)


def _overlap(a, b, tol=TOL):
    return a.x0 + tol < b.x1 and b.x0 + tol < a.x1 and a.y0 + tol < b.y1 and b.y0 + tol < a.y1


def _rotated_overlap(t1, t2, renderer):
    """Parallel rotated texts: distance perpendicular to the writing direction against the line height."""
    if abs(t1.get_rotation() - t2.get_rotation()) > 1:
        return _overlap(_bbox(t1, renderer), _bbox(t2, renderer))
    a = np.deg2rad(t1.get_rotation())
    u = np.array([np.cos(a), np.sin(a)])
    n = np.array([-u[1], u[0]])
    p1 = t1.get_transform().transform(t1.get_position())
    p2 = t2.get_transform().transform(t2.get_position())
    line_height = max(t1.get_fontsize(), t2.get_fontsize()) * renderer.points_to_pixels(1) * 0.85
    if abs((p2 - p1) @ n) >= line_height:
        return False
    l1 = _bbox(t1, renderer).width / max(abs(u[0]), 1e-3) if abs(u[0]) > 0.3 else _bbox(t1, renderer).height
    l2 = _bbox(t2, renderer).width / max(abs(u[0]), 1e-3) if abs(u[0]) > 0.3 else _bbox(t2, renderer).height
    d = (p2 - p1) @ u
    return d < l1 and -d < l2


def _segment_in_bbox(p0, p1, bb, n=24):
    xs = np.linspace(p0[0], p1[0], n)
    ys = np.linspace(p0[1], p1[1], n)
    return np.any((xs > bb.x0 + TOL) & (xs < bb.x1 - TOL) & (ys > bb.y0 + TOL) & (ys < bb.y1 - TOL))


def check(fig, width_mm=None, name="", ignore=(), crops=None):
    """Print and return the list of findings. ignore: texts (strings) that deliberately lie on plot elements.
    crops: path of a PNG file to which crops around every finding are written."""
    width_mm = width_mm or WIDTH_MM
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    findings, places = [], []
    texts = [(t, _bbox(t, r)) for t in _texts(fig)]
    texts = [(t, b) for t, b in texts if b is not None and b.width > 0]
    for t, b in texts:
        for number in re.findall(r"(?<![\d.,{^])\d{4,}(?![\d}])", t.get_text().replace("−", "-")):
            if not 1900 <= int(number) <= 2030:  # years are allowed
                findings.append(f"thousands without separator: {t.get_text()[:40]!r}")
        if t.get_fontsize() < FONT_MIN - 0.05:
            findings.append(f"font {t.get_fontsize():.1f} pt: {t.get_text()[:40]!r}")
    # text against text
    for i in range(len(texts)):
        for j in range(i + 1, len(texts)):
            (t1, b1), (t2, b2) = texts[i], texts[j]
            if _rotated_overlap(t1, t2, r) if (_rotated(t1) or _rotated(t2)) else _overlap(b1, b2):
                findings.append(f"text/text: {t1.get_text()[:35]!r} <> {t2.get_text()[:35]!r}")
                places.append((findings[-1], b1))
    # text against markers and lines (data elements of the axes, not legend handles)
    for ax in fig.axes:
        if not ax.get_visible():
            continue
        legend = ax.get_legend()
        legend_artists = set(legend.get_children()) if legend else set()
        points, segments = [], []
        for ln in ax.get_lines():
            if not ln.get_visible() or ln in legend_artists:
                continue
            xy = ln.get_transform().transform(np.column_stack(ln.get_data()).astype(float))
            xy = xy[np.isfinite(xy).all(1)]
            if ln.get_marker() not in (None, "", "None", " ") and len(xy):
                points.append(xy)
            if ln.get_linestyle() not in ("None", "", " ") and len(xy) > 1:
                segments += [(xy[k], xy[k + 1], ln.get_zorder()) for k in range(len(xy) - 1)]
        for c in ax.collections:
            if not c.get_visible():
                continue
            if isinstance(c, PathCollection):
                off = c.get_offsets()
                if len(off):
                    xy = c.get_offset_transform().transform(np.asarray(off, float))
                    points.append(xy[np.isfinite(xy).all(1)])
            elif isinstance(c, LineCollection):
                tr = c.get_transform()
                for s in c.get_segments():
                    s = tr.transform(np.asarray(s, float))
                    segments += [(s[k], s[k + 1], c.get_zorder()) for k in range(len(s) - 1)]
        P = np.vstack(points) if points else np.empty((0, 2))
        for t, b in texts:
            if t.get_text() in ignore or t in legend_artists:
                continue
            if t.axes is not ax and not _overlap(b, ax.bbox, 0):
                continue
            if len(P):
                inside = (P[:, 0] > b.x0 + TOL) & (P[:, 0] < b.x1 - TOL) & (P[:, 1] > b.y0 + TOL) & (P[:, 1] < b.y1 - TOL)
                if inside.any():
                    findings.append(f"text/marker ({inside.sum()}): {t.get_text()[:40]!r}")
                    places.append((findings[-1], b))
            patch = t.get_bbox_patch()
            opaque = patch is not None and patch.get_facecolor()[3] >= 0.8
            if any(_segment_in_bbox(p0, p1, b) and not (opaque and t.get_zorder() > z) for p0, p1, z in segments):
                findings.append(f"text/line: {t.get_text()[:40]!r}")
                places.append((findings[-1], b))
    # text reaching into the area of another panel
    for t, b in texts:
        for ax in fig.axes:
            if ax is t.axes or not ax.get_visible() or not ax.axison:
                continue
            if t.axes is not None and (t.axes in ax.child_axes or ax in t.axes.child_axes or _overlap(t.axes.bbox, ax.bbox, 0)):
                continue  # inset or twin axis: overlap intended
            if _overlap(b, ax.bbox, 1.0):
                findings.append(f"text in another panel: {t.get_text()[:40]!r}")
                places.append((findings[-1], b))
    tb = fig.get_tightbbox(r)
    w, h = tb.width * 25.4, tb.height * 25.4  # inch -> mm
    if not (width_mm[0] <= w <= width_mm[1]):
        findings.append(f"width {w:.1f} mm")
    if h > HEIGHT_MAX * 25.4 - 1:
        findings.append(f"height {h:.1f} mm")
    findings = list(dict.fromkeys(findings))
    print(f"[layout check {name}] size {w:.1f} x {h:.1f} mm, {len(findings)} findings" + (":" if findings else ""))
    for x in findings:
        print("  -", x)
    if crops and places:
        contact_sheet(fig, places, crops)
    return findings


def contact_sheet(fig, places, target, dpi=400, margin=40):
    """Save crops around every finding (outlined in red) one below the other in one PNG."""
    import io

    from PIL import Image, ImageDraw
    buf = io.BytesIO()
    fig.savefig(buf, dpi=dpi, format="png")
    buf.seek(0)
    im = Image.open(buf).convert("RGB")
    k = dpi / fig.dpi
    parts, seen = [], set()
    for _, b in places:
        box = (int(b.x0 * k), int(im.height - b.y1 * k), int(b.x1 * k), int(im.height - b.y0 * k))
        if box in seen:
            continue
        seen.add(box)
        ox, oy = max(box[0] - margin * 4, 0), max(box[1] - margin, 0)
        c = im.crop((ox, oy, min(box[2] + margin * 4, im.width), min(box[3] + margin, im.height))).copy()
        ImageDraw.Draw(c).rectangle((box[0] - ox, box[1] - oy, box[2] - ox, box[3] - oy), outline=(255, 0, 0))
        parts.append(c)
    if not parts:
        return
    sheet = Image.new("RGB", (max(p.width for p in parts), sum(p.height + 6 for p in parts)), "white")
    y = 0
    for p in parts:
        sheet.paste(p, (0, y))
        y += p.height + 6
    sheet.save(target)
    print("  contact sheet:", target)
