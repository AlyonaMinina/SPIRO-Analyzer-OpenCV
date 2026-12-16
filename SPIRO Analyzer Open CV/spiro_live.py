"""Live chart: the plate image beside a chart that follows the frame slider.

The germination tab shows germination curves; the root and shoot tabs show growth curves of one
measurement. One rendering path serves the GUI and the GIF / MP4 export, so an export shows
exactly what the viewer shows.
"""

import threading
from collections import OrderedDict
from functools import lru_cache
from pathlib import Path
import tkinter as tk
from tkinter import filedialog, ttk

import cv2
import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.lines import Line2D
from PIL import Image, ImageDraw, ImageFont

from spiro_assays_v2 import SELECTED_FRAME, growth_rate, metric_name, rate_tracks
from spiro_base import BG, FG, GREEN, UI_FONT, UI_FONT_SM, playback_delay, plate_labels, rounded_piltk
from spiro_charts import (CHART_BG, CHART_EDGE, CHART_LEGEND, COLORS, LATERAL_ROOT_COUNT, _chart_foreground, _figure,
                          file_name, germination_curves, group_colors, night_patch, night_spans, shade_nights,
                          value_text)
from spiro_combine import ASSAY_FOLDERS, stamped_saves
from spiro_data import DISPLAY_SCALE
from spiro_drift import night_grayscale_bgr
from spiro_growth import SHOOT_COLOUR_METRICS
from spiro_style import HINT


LIVE_CHART_VIEW = 'Live chart'
# Scale bar lengths, longest first: (cm, label).
SCALE_BARS = ((1, '1 cm'), (.5, '5 mm'), (.2, '2 mm'), (.1, '1 mm'), (.05, '0.5 mm'), (.02, '0.2 mm'), (.01, '0.1 mm'))
ALL_GROUPS = 'All groups on this plate'
CURSOR, DRAW = 'Cursor', 'Draw over time'
NOT_GERMINATED = '#e5534b'   # seed rings before germination; germinated seeds turn GREEN
SURFACE = CHART_BG           # the dark chart background, also used around the plate image
HEIGHT = 672                 # pixel height of one rendered frame (chart and image)
PAD, FOOTER = 14, 46         # margin around the plate image and the strip under it
IMAGE_CACHE = 48
MAX_ZOOM = 12.0
HINT_TEXT = 'Scroll: zoom · Drag: move · Double-click: reset · Click the chart: open that frame'


@lru_cache(maxsize=8)
def _font(size):
    for name in ('arial.ttf', 'Arial.ttf', 'DejaVuSans.ttf'):
        try:
            return ImageFont.truetype(name, size)
        except OSError:
            continue
    try:
        return ImageFont.load_default(size=size)
    except TypeError:
        return ImageFont.load_default()


class _LivePlateBase:
    """The plate image, chart and cursor shared by every live chart.

    A subclass reads its data on the Tk thread when it is made, so an export can render from its own copy
    in a worker thread. It sets pid, frames, span, rois, seeds, palette and the chart texts, then calls
    _start, and implements has_data, time_of, _data_range, _draw_overlay, _plot and _values_at.
    """
    title = ylabel = xlabel = ''
    empty_text = ''

    def _start(self, app, group, cropped, trimmed, night_grey):
        """The settings and image source every live chart shares; called once the subclass has its data."""
        self.group, self.cropped, self.trimmed, self.night_grey = group, cropped, trimmed, bool(night_grey)
        self._load = app._analysis_image
        self.drift = app._analysis_drift(self.pid)
        scale = app.px_per_cm
        # A scale bar needs a calibration.
        self.px_per_cm = float(scale) if scale and np.isfinite(scale) and scale > 0 else None
        self.crop = self._group_box() if group != ALL_GROUPS and cropped else None
        # The whole plate is shown within the experiment's crop (Preparation tab), when one is set.
        self.plate_crop = app._crop_roi() if self.crop is None else None
        self.view = 1.0, (0.5, 0.5)       # zoom, and the centre of the view as fractions of the image
        self.box = None                   # where the plate image sits in a rendered frame
        self._images = OrderedDict()
        self._chart = None

    def set_view(self, zoom, center):
        view = float(zoom), tuple(center)
        if view != self.view:
            self.view = view
            self._images.clear()

    @staticmethod
    def _group_of(seed):
        return seed.get('genotype') or 'Unassigned'

    def _group_box(self):
        """The group's ROIs (or its seeds) in preview coordinates, with a small margin."""
        rects = [roi['rect'] for roi in self.rois if roi.get('name') == self.group]
        if rects:
            x0 = min(x for x, _, _, _ in rects)
            y0 = min(y for _, y, _, _ in rects)
            x1 = max(x + w for x, _, w, _ in rects)
            y1 = max(y + h for _, y, _, h in rects)
        elif self.seeds:
            xs = [float(s['cx']) for s in self.seeds]
            ys = [float(s['cy']) for s in self.seeds]
            x0, y0, x1, y1 = min(xs) - 15, min(ys) - 15, max(xs) + 15, max(ys) + 15
        else:
            return None
        margin = max(8.0, 0.08 * max(x1 - x0, y1 - y0))
        return x0 - margin, y0 - margin, x1 + margin, y1 + margin

    # ── plate image ───────────────────────────────────────────────────
    def image(self, idx):
        cached = self._images.get(idx)
        if cached is not None:
            self._images.move_to_end(idx)
            return cached
        image = self._render_image(idx)
        self._images[idx] = image
        while len(self._images) > IMAGE_CACHE:
            self._images.popitem(last=False)
        return image

    def _render_image(self, idx):
        frame = self.frames[idx]
        zoom, (cx, cy) = self.view
        # A cropped group or a zoomed view is cut from the full-resolution image so it stays sharp.
        full = self.crop is not None or zoom > 1
        try:
            source = self._load(frame, self.drift, full=full)
        except (FileNotFoundError, cv2.error, OSError):
            source = None
        inner_h = HEIGHT - PAD - FOOTER
        if source is None:
            canvas = Image.new('RGB', (round(inner_h * 0.75) + 2 * PAD, HEIGHT), SURFACE)
            ImageDraw.Draw(canvas).text((PAD, HEIGHT // 2), 'Frame unavailable for analysis',
                                        fill=FG, font=_font(16))
            self._footer(canvas, frame, None, PAD, PAD + inner_h, canvas.width - PAD)
            return canvas
        if self.night_grey and frame.mode == 'night':
            source = night_grayscale_bgr(source)
        per_preview = 1 / DISPLAY_SCALE if full else 1.0     # source pixels per preview pixel
        height, width = source.shape[:2]
        x0, y0, x1, y1 = 0, 0, width, height
        if self.crop is not None:
            x0, y0, x1, y1 = (v * per_preview for v in self.crop)
            x0, y0 = max(0, x0), max(0, y0)
            x1, y1 = min(width, max(x0 + 1, x1)), min(height, max(y0 + 1, y1))
        elif self.plate_crop is not None:
            fx0, fy0, fx1, fy1 = self.plate_crop
            x0, y0, x1, y1 = fx0 * width, fy0 * height, max(fx0 * width + 1, fx1 * width), \
                max(fy0 * height + 1, fy1 * height)
        if zoom > 1:
            w, h = (x1 - x0) / zoom, (y1 - y0) / zoom
            x0, y0 = x0 + cx * (x1 - x0) - w / 2, y0 + cy * (y1 - y0) - h / 2
            x1, y1 = x0 + w, y0 + h
        x0, y0 = max(0, round(x0)), max(0, round(y0))
        x1, y1 = min(width, max(x0 + 1, round(x1))), min(height, max(y0 + 1, round(y1)))
        source = source[y0:y1, x0:x1]
        ox, oy = x0, y0
        pil = Image.fromarray(cv2.cvtColor(source, cv2.COLOR_BGR2RGB))
        # Fit the image into the frame height, without letting a wide group get too wide.
        scale = min(inner_h / pil.height, 1.6 * HEIGHT / pil.width)
        size = max(1, round(pil.width * scale)), max(1, round(pil.height * scale))
        pil = pil.resize(size, Image.LANCZOS)

        def point(x, y):
            return (x * per_preview - ox) * scale, (y * per_preview - oy) * scale

        self._draw_overlay(pil, idx, point, per_preview * scale)
        canvas = Image.new('RGB', (pil.width + 2 * PAD, HEIGHT), SURFACE)
        top = PAD + (inner_h - pil.height) // 2
        canvas.paste(pil, (PAD, top))
        self.box = PAD, top, PAD + pil.width, top + pil.height
        bar = None
        if (self.crop is not None or self.plate_crop is not None or zoom > 1) and self.px_per_cm:
            bar = self.px_per_cm * scale * (1.0 if full else DISPLAY_SCALE)
        self._footer(canvas, frame, bar, PAD, top + pil.height, PAD + pil.width)
        return canvas

    def _draw_rois(self, draw, point):
        """The group outlines, when the whole plate is shown."""
        if self.crop is not None:
            return
        for roi in self.rois:
            if self.group != ALL_GROUPS and roi.get('name') != self.group:
                continue
            x, y, w, h = roi['rect']
            color = self.palette.get(roi.get('name'), roi.get('color', '#cccccc'))
            (x0, y0), (x1, y1) = point(x, y), point(x + w, y + h)
            draw.rectangle((x0, y0, x1, y1), outline=color, width=1)
            draw.text((x0 + 4, y0 + 3), str(roi.get('name', '')), fill=color, font=_font(13),
                      stroke_width=2, stroke_fill='#000000')

    @staticmethod
    def _seed_marker(draw, pil, point, preview_scale, seed, radius, ring, number_color, width):
        """A seed's ring with its number above it, the same in every live chart."""
        x, y = point(float(seed['cx']), float(seed['cy']))
        if not (0 <= x < pil.width and 0 <= y < pil.height):
            return
        draw.ellipse((x - radius, y - radius, x + radius, y + radius), outline=ring, width=width)
        draw.text((x, y - radius - 3), str(seed.get('group_num', seed['id'])), fill=number_color,
                  font=_font(max(11, min(18, round(9 * preview_scale)))), anchor='ms',
                  stroke_width=2, stroke_fill='#000000')

    def _footer(self, canvas, frame, cm_px, left, image_bottom, right):
        """Frame time on the left and, for a cropped or zoomed group, a scale bar on the right, under the image.

        The bar takes the longest round length (1 cm, 5 mm, 2 mm, 1 mm …) that fits beside the frame
        time and spans at most a third of the image, so it stays short at any zoom.
        """
        draw = ImageDraw.Draw(canvas)
        font = _font(15)
        middle = image_bottom + (HEIGHT - image_bottom) // 2
        text = f'Frame {frame.frame_idx + 1} · {frame.elapsed_h:.1f} h'
        draw.text((left, middle), text, fill='#dddddd', font=font, anchor='lm')
        if not cm_px:
            return
        room = right - (left + draw.textlength(text, font=font) + 24)
        for cm, label in SCALE_BARS:
            bar = cm * cm_px
            if bar <= min(room - draw.textlength(label, font=font) - 8, (right - left) / 3):
                break
        else:
            return
        if bar >= 4:
            draw.rectangle((right - bar, middle - 2, right, middle + 2), fill='#ffffff')
            draw.text((right - bar - 8, middle), label, fill='#ffffff', font=font, anchor='rm')

    # ── chart ─────────────────────────────────────────────────────────
    def _limits(self):
        first, last = self.span
        lo, hi = self.time_of(first), self.time_of(last)
        if not self.trimmed:
            starts, ends = self._data_range()
            lo, hi = min([lo, *starts]), max([hi, *ends])
        return lo, max(lo + 0.01, hi)

    def chart_layers(self):
        """The chart with its curves and without them, plus the plot area in pixels and the axis limits."""
        if self._chart is not None:
            return self._chart
        fig, ax = _figure(self.title, self.ylabel, self.xlabel)
        fig.set_size_inches(7.2, HEIGHT / 120)
        fig.set_dpi(120)
        xlim = self._limits()
        # Grey bands mark the nights, explained in the legend.
        nights = night_spans((self.time_of(i), frame.mode) for i, frame in enumerate(self.frames))
        shade_nights(ax, nights)
        lines, handles = self._plot(ax)
        if nights:
            handles.append(night_patch())
        ax.set_xlim(xlim)
        if len(handles) > 1:
            # Outside the plot, so the drawing curves never pass under it.
            foreground = _chart_foreground()
            legend = ax.legend(handles=handles, loc='upper left', bbox_to_anchor=(1.02, 1), borderaxespad=0,
                               facecolor=CHART_LEGEND, labelcolor=foreground, edgecolor=CHART_EDGE,
                               framealpha=0.95, fontsize=9)
            legend.get_title().set_color(foreground)
        if not lines:
            ax.text(0.5, 0.5, self.empty_text, transform=ax.transAxes, ha='center', va='center', color=FG)
        ylim = tuple(float(v) for v in ax.get_ylim())
        canvas = FigureCanvasAgg(fig)
        canvas.draw()
        full = Image.fromarray(np.asarray(canvas.buffer_rgba())[..., :3].copy())
        for line in lines:
            line.set_visible(False)
        canvas.draw()
        empty = Image.fromarray(np.asarray(canvas.buffer_rgba())[..., :3].copy())
        x, y, w, h = ax.bbox.bounds
        top = full.height - y - h
        box = (round(x), round(top), round(x + w), round(top + h))
        self._chart = full, empty, box, xlim, ylim
        return self._chart

    def chart(self, idx, style):
        full, empty, (left, top, right, bottom), (lo, hi), (ylo, yhi) = self.chart_layers()
        time = self.time_of(idx)
        cx = left + (min(max(time, lo), hi) - lo) / (hi - lo) * (right - left)
        if style == DRAW:
            image = empty.copy()
            edge = int(np.ceil(cx)) + 1
            if edge > left:
                image.paste(full.crop((left, top, min(right, edge), bottom)), (left, top))
        else:
            image = full.copy()
        draw = ImageDraw.Draw(image)
        for y in range(top, bottom, 9):
            draw.line((cx, y, cx, min(bottom, y + 4)), fill='#dedede', width=1)
        values = self._values_at(time)
        for color, value, text in values:
            py = bottom - (value - ylo) / (yhi - ylo) * (bottom - top)
            if not top - 6 <= py <= bottom + 6:
                continue
            draw.ellipse((cx - 4, py - 4, cx + 4, py + 4), fill=color, outline='#ffffff', width=1)
            if len(values) == 1 and text:
                draw.text((cx + 9, py - 6), text, fill='#ffffff', font=_font(14), anchor='lb')
        return image

    def time_at(self, x_fraction):
        """The time under a horizontal position in the chart image (0..1 of its width)."""
        full, _, (left, _, right, _), (lo, hi), _ = self.chart_layers()
        px = x_fraction * full.width
        if not left <= px <= right:
            return None
        return lo + (px - left) / (right - left) * (hi - lo)

    def nearest_frame(self, time):
        first, last = self.span
        return min(range(first, last + 1), key=lambda i: abs(self.time_of(i) - time))

    # ── combined frame ────────────────────────────────────────────────
    def composite(self, idx, style):
        image, chart = self.image(idx), self.chart(idx, style)
        width = image.width + chart.width
        width += width % 2      # video encoders need even sizes
        frame = Image.new('RGB', (width, HEIGHT), SURFACE)
        frame.paste(image, (0, 0))
        frame.paste(chart, (image.width, 0))
        return frame, image.width


class LivePlate(_LivePlateBase):
    """The germination live chart of one plate and group."""

    def __init__(self, app, pid, group, cropped=True, trimmed=True, night_grey=False):
        self.pid = pid
        self.frames = list(app.experiment.plates[pid].frames)
        # The frames shown on the x axis and exported: the frame range used for tracking, or all of them.
        self.span = 0, len(self.frames) - 1
        if trimmed:
            try:
                tracked = app._tracking_frames(pid)
            except ValueError:
                tracked = []
            if tracked and tracked[0] in self.frames and tracked[-1] in self.frames:
                self.span = self.frames.index(tracked[0]), self.frames.index(tracked[-1])
        self.germ = dict(app.plate_germ.get(pid, {}))
        self.rois = [dict(roi) for roi in app.plate_rois.get(pid, [])]
        seeds = [dict(seed) for seed in app.plate_seeds.get(pid, [])]
        self.seeds = seeds if group == ALL_GROUPS else [s for s in seeds if self._group_of(s) == group]
        # The same colours as the static germination charts.
        self.palette = group_colors(self._group_of(seed) for plate in app.plate_seeds.values() for seed in plate)
        curves = germination_curves(app.plate_seeds, app.plate_germ, app.plate_meas, pid)
        self.curves = curves if group == ALL_GROUPS else {g: c for g, c in curves.items() if g == group}
        self.title = (f'Germination on {pid}' if group == ALL_GROUPS else f'Germination · {group} ({pid})')
        self.ylabel, self.xlabel = 'Germinated (%)', 'Elapsed time (h)'
        self.empty_text = 'Run germination tracking to see the curves'
        self._start(app, group, cropped, trimmed, night_grey)

    @property
    def has_data(self):
        return bool(self.curves)

    def time_of(self, idx):
        return self.frames[idx].elapsed_h

    def _data_range(self):
        return [x[0] for x, _, _ in self.curves.values()], [x[-1] for x, _, _ in self.curves.values()]

    def germinated(self, seed, idx):
        g = self.germ.get(seed['id'])
        return g is not None and g.germinated and g.frame_reported is not None and idx >= g.frame_reported

    def _draw_overlay(self, pil, idx, point, preview_scale):
        draw = ImageDraw.Draw(pil)
        self._draw_rois(draw, point)
        radius = min(28.0, max(5.0, 10 * preview_scale))
        for seed in self.seeds:
            done = self.germinated(seed, idx)
            # Red until the seed germinates, then green, whatever its group's colour.
            self._seed_marker(draw, pil, point, preview_scale, seed, radius, GREEN if done else NOT_GERMINATED,
                              '#ffffff', 2 if done else 1)

    def _plot(self, ax):
        lines, handles = [], []
        single = len(self.curves) == 1
        for group, (x, y, _) in self.curves.items():
            color = self.palette.get(group, '#cccccc')
            lines += ax.step(x, y, where='post', color=color, linewidth=1.8 if single else 1.3)
            handles.append(Line2D([], [], color=color, linewidth=1.5, label=group))
        ax.set_ylim(-2, 102)
        return lines, handles

    def _values_at(self, time):
        values = []
        for group, (x, y, _) in self.curves.items():
            if time < x[0]:
                continue
            value = y[max(i for i, start in enumerate(x) if start <= time)]
            values.append((self.palette.get(group, '#cccccc'), value, f'{value:.0f}%'))
        return values


class GrowthLivePlate(_LivePlateBase):
    """The root or shoot live chart of one plate, group and measurement.

    The x axis is the time-lapse clock (hours since the plate's selected frame), so one cursor marks the
    frame for every seedling; the other charts can align seedlings to their own germination instead.
    With all groups the chart shows group means; with one group, each seedling.
    """

    def __init__(self, pane, pid, group, cropped, trimmed, night_grey, metric, as_rate=False, show_masks=True):
        self.pid, self.metric = pid, metric
        # A length or area can be shown as its growth rate (see growth_rate); other measurements cannot.
        rate = growth_rate(metric, pane.metrics[metric]) if as_rate else None
        self.frames = list(pane.frames(pid))
        result = pane.results.get(pid) if pane.current(pid) else None
        tracked = sorted({row.frame_idx for row in result['rows']}) if result else []
        self.span = 0, len(self.frames) - 1
        if trimmed and tracked and tracked[-1] < len(self.frames):
            self.span = tracked[0], tracked[-1]
        self.overlays = result['overlays'] if result else {}
        self.layers = ({layer: color for layer, (_, color) in pane.layers.items() if pane.visible[layer].get()}
                       if show_masks else {})
        self.rois = [dict(roi) for roi in pane.get_groups(pid)]
        seeds = pane._assign_seeds(pane.seeds(pid), self.rois)
        self.seeds = seeds if group == ALL_GROUPS else [s for s in seeds if self._group_of(s) == group]
        self.palette = group_colors(roi['name'] for roi in self.rois)
        reference = pane._time_settings(pid)[1]
        inside = 1 <= reference <= len(self.frames)
        self.zero = self.frames[reference - 1].elapsed_h if inside else 0.0
        label = self.label = rate[1] if rate else pane.metrics[metric]
        name = metric_name(label)
        self.rate = rate is not None
        # The same title as the germination live chart; the y axis says when the lines are group means.
        self.title = f'{name} on {pid}' if group == ALL_GROUPS else f'{name} · {group} ({pid})'
        if metric == LATERAL_ROOT_COUNT and group == ALL_GROUPS:
            label = 'Mean lateral roots per seedling'
        elif group == ALL_GROUPS:
            label = f'{label}, group mean'
        self.ylabel = label
        self.xlabel = f'Hours since frame {reference}' if inside else 'Elapsed time (h)'
        self.empty_text = 'Track this plate to see the curves'
        self.lines = self._series(pane.records(SELECTED_FRAME) if result else [], group, metric, rate)
        self.ring = {}      # seed id -> colour of its marker, matching its line
        for seed in self.seeds:
            self.ring[seed['id']] = (self.palette.get(self._group_of(seed), '#cccccc') if group == ALL_GROUPS
                                     else self._seedling_colors.get(seed['id'], '#cccccc'))
        self._start(pane.app, group, cropped, trimmed, night_grey)

    @property
    def has_data(self):
        return bool(self.lines)

    def time_of(self, idx):
        return self.frames[idx].elapsed_h - self.zero

    def _data_range(self):
        return [x[0] for _, _, x, _ in self.lines], [x[-1] for _, _, x, _ in self.lines]

    def _series(self, records, group, metric, rate=None):
        """[(label, colour, hours, values)]: group means, or one line per seedling of the group. With rate
        (from growth_rate), each seedling's growth rate, and group means of those rates."""
        daylight = metric in SHOOT_COLOUR_METRICS
        rows = [r for r in records if r['plate_id'] == self.pid and r.get(metric) is not None
                and (group == ALL_GROUPS or r['group'] == group) and not (daylight and r.get('mode') == 'night')]
        self._seedling_colors = {}
        points = {}
        for r in rows:
            points.setdefault((r['group'], r['seed_number'], r['seed_id']), {})[r['elapsed_h'] - self.zero] = \
                float(r[metric])
        seedlings = {}
        for key, values in points.items():
            hours = np.array(sorted(values))
            steps = np.diff(hours)
            # The longest step a rate may span, as in the other charts (_seed_series).
            gap = min(6.0, 2.5 * np.median(steps)) if steps.size else 0
            seedlings[key] = hours, np.array([values[h] for h in hours]), gap
        if rate is not None:
            seedlings = rate_tracks(seedlings, rate[2])
        if group == ALL_GROUPS:
            lines = []
            for name in sorted({key[0] for key in seedlings}):
                by_hour = {}
                for (grp, _, _), (hours, values, _) in seedlings.items():
                    if grp == name:
                        for hour, value in zip(hours, values):
                            if np.isfinite(value):
                                by_hour.setdefault(hour, []).append(value)
                hours = np.array(sorted(by_hour))
                lines.append((name, self.palette.get(name, '#cccccc'), hours,
                              np.array([np.mean(by_hour[h]) for h in hours])))
            return [self._broken(line) for line in lines if line[2].size]

        def order(item):
            number = item[0][1]
            return (0, number, '') if isinstance(number, (int, np.integer)) else (1, 0, str(number))

        lines = []
        for index, ((_, number, sid), (hours, values, _)) in enumerate(sorted(seedlings.items(), key=order)):
            color = COLORS[index % len(COLORS)]
            self._seedling_colors[sid] = color
            lines.append((f'Seedling {number}', color, hours, values))
        return [self._broken(line) for line in lines]

    @staticmethod
    def _broken(line):
        """The line with a break wherever the time-lapse has a long gap, so it is not drawn across it."""
        label, color, x, y = line
        if len(x) > 2:
            steps = np.diff(x)
            gaps = np.flatnonzero(steps > 3 * np.median(steps)) + 1
            x, y = np.insert(x, gaps, np.nan), np.insert(y, gaps, np.nan)
        return label, color, x, y

    def _draw_overlay(self, pil, idx, point, preview_scale):
        draw = ImageDraw.Draw(pil)
        self._draw_rois(draw, point)
        width = max(1, min(3, round(.6 * preview_scale)))
        frame = self.overlays.get(self.frames[idx].frame_idx, {})
        ids = {seed['id'] for seed in self.seeds}
        for sid, overlay in frame.items():
            if sid not in ids:
                continue
            paths = {'primary': (overlay.primary,), 'laterals': overlay.laterals,
                     'adventitious': overlay.adventitious, 'shoot': overlay.shoot}
            for layer, color in self.layers.items():
                for path in paths.get(layer, ()):
                    if path is None or len(path) < 2:
                        continue
                    points = [point(float(x), float(y)) for x, y in path]
                    if layer == 'shoot':
                        points.append(points[0])
                    draw.line(points, fill=color, width=width, joint='curve')
        # A small ring, so it does not hide the start of the root; its colour matches the seedling's line.
        radius = max(3.0, min(8.0, 3 * preview_scale))
        for seed in self.seeds:
            color = self.ring.get(seed['id'], '#cccccc')
            self._seed_marker(draw, pil, point, preview_scale, seed, radius, color, color, 1)

    def _plot(self, ax):
        lines, handles = [], []
        discrete = self.metric == LATERAL_ROOT_COUNT and self.group != ALL_GROUPS
        for label, color, x, y in self.lines:
            lines += ax.plot(x, y, color=color, linewidth=1.8 if len(self.lines) == 1 else 1.2,
                             drawstyle='steps-post' if discrete else 'default')
            handles.append(Line2D([], [], color=color, linewidth=1.5, label=label))
        finite = [y[np.isfinite(y)] for _, _, _, y in self.lines]
        finite = np.concatenate(finite) if finite else np.array([])
        if finite.size:
            top = max(0.0, float(finite.max()))
            # A growth rate can fall below zero; a size cannot.
            bottom = min(0.0, float(finite.min())) if self.rate else 0.0
            margin = .08 * (top - bottom) or 1
            ax.set_ylim(bottom - margin if bottom < 0 else 0, top + margin)
            if self.rate:
                ax.axhline(0, color='#787878', linewidth=1)
        return lines, handles

    def _values_at(self, time):
        values = []
        for _, color, x, y in self.lines:
            finite = np.isfinite(x) & np.isfinite(y)
            before = np.flatnonzero(finite & (x <= time + 1e-9))
            # Nothing before the line starts or after it ends.
            if not before.size or time > np.nanmax(x) + 1e-9:
                continue
            last = before[-1]
            # Nor inside a gap of the time-lapse, where _broken put a break.
            if last + 1 < len(x) and np.isnan(x[last + 1]) and time > x[last] + 1e-9:
                continue
            value = float(y[last])
            values.append((color, value, value_text(value)))
        return values


class _Host:
    """What a LivePanel needs from its tab. Subclasses set slider and implement index, set_index and refresh."""

    def limit(self, first, last):
        """Keep the tab's frame slider, frame box and playback within frames first..last.

        Returns True if the current frame was outside and moved to the nearest end.
        """
        slider = self.slider
        if (int(slider.from_), int(slider.to)) != (first, last):
            slider.configure(from_=first, to=last)
        index = self.index()
        if first <= index <= last:
            return False
        index = min(max(index, first), last)
        self.set_index(index)
        slider.set(index)
        # The tab's own frame text follows on its next render.
        self.app.after_idle(self.refresh)
        return True

    def release(self, frame_count):
        """The whole time-lapse again, when the live chart is left."""
        self.slider.configure(from_=0, to=max(0, frame_count - 1))


class GerminationHost(_Host):
    """Connects a LivePanel to the germination tab."""
    assay, metrics, masks, rate = 'germination', None, None, None

    def __init__(self, app):
        self.app = app

    @property
    def slider(self):
        return self.app._seed_slider

    def set_index(self, idx):
        self.app._seed_idx = idx

    def refresh(self):
        self.app._seed_render()

    def active(self):
        return self.app._germ_view.get() == LIVE_CHART_VIEW

    def pid(self):
        return self.app._seed_plate_var.get()

    def index(self):
        return self.app._seed_idx

    def playing(self):
        return self.app._seed_playing

    def go_to(self, idx):
        app = self.app
        if app._seed_playing:
            app._seed_toggle_play()
        app._seed_idx = idx
        app._seed_slider.set(idx)
        app._seed_render()

    def speed(self):
        return self.app._seed_speed.get()

    def night(self):
        return self.app._germ_night_greyscale

    def groups(self, pid):
        return [roi.get('name') for roi in self.app.plate_rois.get(pid, [])]

    def extra(self):
        return ()

    def plate(self, pid, group, cropped, trimmed, night, _metric, *_extra):
        return LivePlate(self.app, pid, group, cropped, trimmed, night)

    def empty_note(self):
        return 'Run germination tracking on this plate to see the curves.'


class GrowthHost(_Host):
    """Connects a LivePanel to a root or shoot tab (a SystemAssay)."""

    def __init__(self, pane):
        self.pane, self.app = pane, pane.app
        self.assay = 'shoot' if pane.is_shoot else 'root'
        self.metrics = pane.metrics
        # The traces on the live chart: the mask layers ticked in the Plate view, or none.
        # The tab's own setting, so the plate preview and the live chart agree.
        self.masks = pane.show_masks
        # Growth rate instead of size: also the tab's setting, shared with its curve and bar charts.
        self.rate = pane.as_rate

    @property
    def slider(self):
        return self.pane.slider

    def set_index(self, idx):
        self.pane.frame_idx = idx

    def refresh(self):
        self.pane.render()

    def active(self):
        return self.pane.view.get() == LIVE_CHART_VIEW

    def pid(self):
        return self.pane.pid

    def index(self):
        return self.pane.frame_idx

    def playing(self):
        return self.pane.playing

    def go_to(self, idx):
        pane = self.pane
        pane.pause_playback()
        pane.frame_idx = idx
        pane.slider.set(idx)
        pane.render()

    def speed(self):
        return self.pane.speed.get()

    def night(self):
        return self.pane.night_greyscale

    def groups(self, pid):
        return [roi.get('name') for roi in self.pane.get_groups(pid)]

    def extra(self):
        # Size or growth rate, which mask layers are shown, and the time reference: a change makes a new chart.
        pane = self.pane
        return (bool(self.rate.get()), bool(self.masks.get()),
                tuple(sorted(layer for layer, shown in pane.visible.items() if shown.get())),
                pane._time_settings(pane.pid)[1] if pane.pid else None)

    def plate(self, pid, group, cropped, trimmed, night, metric, as_rate, masks, *_extra):
        return GrowthLivePlate(self.pane, pid, group, cropped, trimmed, night, metric, as_rate, masks)

    def empty_note(self):
        return f'Track the {self.assay} system on this plate to see the curves.'


class LivePanel(ttk.Frame):
    """The Live chart view of a tab. The tab's frame slider drives it; host connects it to the tab."""

    def __init__(self, parent, app, host=None, top=None, options=None):
        """top and options are the tab's frames for the chart's settings: top beside the tab's Show menu,
        options beside its frame player. The export button sits under the image, at its right edge."""
        super().__init__(parent)
        self.app = app
        self.host = host or GerminationHost(app)
        self.plate = None
        self._layout = None
        self.zoom, self.center = 1.0, (0.5, 0.5)
        self._pan = self._pending = self._framed = None
        if top is None:
            top = ttk.Frame(self)
            top.pack(anchor='center', pady=(0, 2))
        if options is None:
            options = ttk.Frame(self)
            options.pack(anchor='center', pady=(0, 4))
        self.group = tk.StringVar(value=ALL_GROUPS)
        self.group_combo = self._choice(top, 'Group', self.group, (ALL_GROUPS,), 24)
        self.metric = tk.StringVar()
        if self.host.metrics:
            labels = tuple(self.host.metrics.values())
            self.metric.set(labels[0])
            self._choice(top, 'Measurement', self.metric, labels, 24)
        self.rate_check = None
        if self.host.rate is not None:
            self.rate_check = ttk.Checkbutton(top, text='Growth rate', variable=self.host.rate, command=self.render)
            self.rate_check.pack(side='left', padx=(8, 0))
        self.style = tk.StringVar(value=CURSOR)
        self._choice(top, 'Style', self.style, (CURSOR, DRAW), 14)
        if self.host.masks is not None:
            ttk.Checkbutton(options, text='Show masks', variable=self.host.masks,
                            command=self.render).pack(side='left', padx=(12, 0))
        # The tab's own setting, so the plate preview and the live chart agree.
        ttk.Checkbutton(options, text='Night in greyscale', variable=self.host.night(),
                        command=self.render).pack(side='left', padx=(12, 0))
        self.note = tk.StringVar()
        ttk.Label(self, textvariable=self.note, foreground=FG, font=UI_FONT).pack(side='bottom', anchor='center')
        self.canvas = tk.Canvas(self, bg=BG, highlightthickness=0)
        self.canvas.pack(fill='both', expand=True)
        self.export_button = ttk.Button(self.canvas, text='Export GIF / MP4…', command=self.export)
        self.canvas.bind('<Configure>', lambda _e: self.render())
        self.canvas.bind('<ButtonPress-1>', self._press)
        self.canvas.bind('<B1-Motion>', self._drag)
        self.canvas.bind('<ButtonRelease-1>', self._release)
        self.canvas.bind('<Double-Button-1>', self._reset_zoom)
        for event in ('<MouseWheel>', '<Button-4>', '<Button-5>'):
            self.canvas.bind(event, self._scroll)
        self._exporting = False

    def _choice(self, parent, label, variable, values, width):
        ttk.Label(parent, text=label).pack(side='left', padx=(12, 4))
        combo = ttk.Combobox(parent, textvariable=variable, state='readonly', width=width, values=values,
                             font=UI_FONT)
        combo.pack(side='left')
        combo.bind('<<ComboboxSelected>>', lambda _e: self.render())
        return combo

    def invalidate(self):
        """Read the plate again on the next render, after its seeds, groups or results changed."""
        self.plate = None

    def leave(self):
        """The tab shows another view: its frame slider covers the whole time-lapse again."""
        self.host.release(len(self.app._plate_frames(self.host.pid())))

    def _groups(self, pid):
        names = []
        for name in self.host.groups(pid):
            if name and name not in names:
                names.append(name)
        return names

    def _metric_key(self):
        metrics = self.host.metrics
        if not metrics:
            return None
        return next((key for key, label in metrics.items() if label == self.metric.get()), next(iter(metrics)))

    def _settings(self):
        """What the next live plate is made with: the viewer and the export use the same."""
        # One group is shown cropped to it; all groups within the experiment's crop, which ends the tuple.
        group = self.group.get()
        # The chart covers the analysed range only.
        return (self.host.pid(), group, group != ALL_GROUPS,
                True, bool(self.host.night().get()), self._metric_key(),
                *self.host.extra(), self.app._crop_roi())

    def render(self):
        canvas = self.canvas
        # The tab may stack its views, so a hidden view can still be mapped: check the selection instead.
        if not self.host.active():
            return
        pid = self.host.pid()
        if not self.app._plate_frames(pid):
            self.plate = None
            canvas.delete('all')
            canvas.create_text(max(1, canvas.winfo_width()) / 2, max(1, canvas.winfo_height()) / 2,
                               text='No frames on this plate', fill=FG, font=UI_FONT)
            return
        groups = self._groups(pid)
        self.group_combo.configure(values=(ALL_GROUPS, *groups))
        if self.group.get() not in groups:
            self.group.set(ALL_GROUPS)
        if self.rate_check is not None:
            # Counts and colour ratios have no growth rate.
            metric = self._metric_key()
            self.rate_check.configure(state='normal' if growth_rate(metric, self.host.metrics[metric]) else 'disabled')
        settings = self._settings()
        if settings[:3] != self._framed:
            # Another plate, group or image: start from all of it.
            self._framed = settings[:3]
            self.zoom, self.center = 1.0, (0.5, 0.5)
        plate = self.plate
        if plate is None or plate.key != settings:
            plate = self.plate = self.host.plate(*settings)
            plate.key = settings
            self.note.set('' if plate.has_data else self.host.empty_note())
        plate.set_view(self.zoom, self.center)
        # The frame slider covers the frames the chart shows: the analysed range or the whole time-lapse.
        self.host.limit(*plate.span)
        idx = min(self.host.index(), len(plate.frames) - 1)
        frame, image_width = plate.composite(idx, self.style.get())
        # Room below the image for the export button.
        button_height = self.export_button.winfo_reqheight() + 8
        cw, ch = max(1, canvas.winfo_width()), max(1, canvas.winfo_height() - button_height)
        factor = min(cw / frame.width, ch / frame.height)
        size = max(1, round(frame.width * factor)), max(1, round(frame.height * factor))
        # A quicker resize keeps playback and dragging smooth; a still frame gets the sharp one.
        quick = self.host.playing() or self._pan is not None
        frame = frame.resize(size, Image.BILINEAR if quick else Image.LANCZOS)
        x, y = (cw - size[0]) // 2, (ch - size[1]) // 2
        canvas.delete('all')
        canvas._live_photo = rounded_piltk(frame, canvas)
        canvas.create_image(x, y, anchor='nw', image=canvas._live_photo)
        # Under the image: how to move around it at the left, the export at the right.
        canvas.create_window(x + size[0], y + size[1] + 6, anchor='ne', window=self.export_button)
        if plate.has_data:
            canvas.create_text(x + 4, y + size[1] + 6 + self.export_button.winfo_reqheight() / 2, anchor='w',
                               text=HINT_TEXT, fill=HINT, font=UI_FONT_SM)
        self._layout = x, y, factor, image_width, plate.chart_layers()[0].width

    def _render_soon(self):
        """Render once after a burst of wheel or drag events."""
        if self._pending is None:
            self._pending = self.after(30, self._render_pending)

    def _render_pending(self):
        self._pending = None
        self.render()

    # ── zoom and pan on the plate image ───────────────────────────────
    def _image_point(self, event):
        """The pointer as fractions (0..1) of the displayed plate image, or None outside it."""
        if self.plate is None or self.plate.box is None or self._layout is None:
            return None
        x, y, factor = self._layout[:3]
        left, top, right, bottom = self.plate.box
        u = ((event.x - x) / factor - left) / (right - left)
        v = ((event.y - y) / factor - top) / (bottom - top)
        return (u, v) if 0 <= u <= 1 and 0 <= v <= 1 else None

    def _clamped(self, cx, cy):
        half = 0.5 / self.zoom
        return min(max(cx, half), 1 - half), min(max(cy, half), 1 - half)

    def _scroll(self, event):
        point = self._image_point(event)
        if point is None:
            return
        closer = event.num == 4 or event.delta > 0
        zoom = min(MAX_ZOOM, max(1.0, self.zoom * (1.25 if closer else 0.8)))
        if zoom == self.zoom:
            return
        # Keep the spot under the pointer in place.
        (u, v), (cx, cy) = point, self.center
        sx, sy = cx + (u - 0.5) / self.zoom, cy + (v - 0.5) / self.zoom
        self.zoom = zoom
        self.center = self._clamped(sx - (u - 0.5) / zoom, sy - (v - 0.5) / zoom)
        self._render_soon()

    def _press(self, event):
        self._pan = None
        if self._image_point(event) is None:
            self._click(event)
        elif self.zoom > 1:
            self._pan = event.x, event.y, self.center

    def _drag(self, event):
        if self._pan is None or self.plate is None or self.plate.box is None:
            return
        x0, y0, (cx, cy) = self._pan
        factor = self._layout[2]
        left, top, right, bottom = self.plate.box
        du = (event.x - x0) / factor / (right - left) / self.zoom
        dv = (event.y - y0) / factor / (bottom - top) / self.zoom
        self.center = self._clamped(cx - du, cy - dv)
        self._render_soon()

    def _release(self, _event):
        if self._pan is not None:
            self._pan = None
            self.render()

    def _reset_zoom(self, event):
        if self._image_point(event) is not None and self.zoom != 1.0:
            self.zoom, self.center = 1.0, (0.5, 0.5)
            self.render()

    def _click(self, event):
        """Clicking the chart opens the frame at that time."""
        if self.plate is None or self._layout is None:
            return
        x, y, factor, image_width, chart_width = self._layout
        left, width = x + image_width * factor, chart_width * factor
        if not (left <= event.x <= left + width and y <= event.y <= y + HEIGHT * factor):
            return
        time = self.plate.time_at((event.x - left) / width)
        if time is None:
            return
        self.host.go_to(self.plate.nearest_frame(time))

    # ── export ────────────────────────────────────────────────────────
    def _file_name(self, plate):
        """Named as the view and the saved charts are: 'Live chart for all groups on Plate 1 - Germination',
        'Live chart for group Col-0 on Plate 1 - Total root length', …"""
        where = dict(plate_labels(self.app.experiment.plates)).get(plate.pid, plate.pid)
        name = f'{LIVE_CHART_VIEW} for ' + ('all groups' if plate.group == ALL_GROUPS else f'group {plate.group}')
        name += f' on {where}'
        if plate.group != ALL_GROUPS and not plate.cropped:
            name += ' (whole plate)'
        name += ' - ' + (metric_name(plate.label) if self.host.metrics else 'Germination')
        return file_name(name)

    def export(self):
        app = self.app
        if self._exporting or self.plate is None:
            return
        viewed = self.plate
        # Beside the results it shows: the newest save of the tab, if there is one.
        saves = stamped_saves(app._analysis_dir() / ASSAY_FOLDERS[self.host.assay]) if app.experiment else []
        folder = saves[0] if saves else Path(app.experiment.folder) if app.experiment else None
        path = filedialog.asksaveasfilename(
            parent=self, title='Export live chart', defaultextension='.mp4',
            initialdir=str(folder) if folder else None, initialfile=self._file_name(viewed),
            filetypes=[('MP4 video', '*.mp4'), ('Animated GIF', '*.gif')])
        if not path:
            return
        path = Path(path)
        if path.suffix.lower() not in ('.mp4', '.gif'):
            path = path.with_suffix('.mp4')
        # A separate copy, so the viewer and the export never share caches across threads; it shows what the
        # viewer shows: the same image, zoom, x axis and night colours.
        plate = self.host.plate(*viewed.key)
        plate.set_view(*viewed.view)
        style = self.style.get()
        interval = playback_delay(self.host.speed())
        self._exporting = True
        self.export_button.configure(state='disabled')
        first, last = plate.span
        total = last - first + 1

        def progress(done):
            self.note.set(f'Exporting {path.name}: frame {done} of {total}…')

        def finish(error):
            self._exporting = False
            self.export_button.configure(state='normal')
            self.note.set(f'Export failed: {error}' if error else f'Saved {path}')

        def worker():
            try:
                writer = _gif_writer if path.suffix.lower() == '.gif' else _mp4_writer
                writer(path, (plate.composite(i, style)[0] for i in range(first, last + 1)), interval,
                       lambda done: self.after(0, progress, done))
                error = None
            except Exception as exc:     # reported in the panel; the GUI must keep running
                error = str(exc) or type(exc).__name__
            self.after(0, finish, error)

        progress(0)
        threading.Thread(target=worker, daemon=True).start()


def _mp4_writer(path, frames, interval_ms, progress):
    fps = 1000 / interval_ms
    writer = None
    try:
        for done, frame in enumerate(frames, 1):
            if writer is None:
                size = frame.size
                for codec in ('avc1', 'mp4v'):
                    writer = cv2.VideoWriter(str(path), cv2.VideoWriter_fourcc(*codec), fps, size)
                    if writer.isOpened():
                        break
                    writer.release()
                    writer = None
                if writer is None:
                    raise OSError('No MP4 encoder is available. Export as GIF instead.')
            writer.write(cv2.cvtColor(np.asarray(frame), cv2.COLOR_RGB2BGR))
            if done % 5 == 0:
                progress(done)
    finally:
        if writer is not None:
            writer.release()


def _gif_writer(path, frames, interval_ms, progress, max_width=1200):
    images = []
    for done, frame in enumerate(frames, 1):
        if frame.width > max_width:
            frame = frame.resize((max_width, round(frame.height * max_width / frame.width)), Image.LANCZOS)
        # Palette images keep a long animation small in memory and on disk.
        images.append(frame.convert('P', palette=Image.ADAPTIVE, colors=255))
        if done % 5 == 0:
            progress(done)
    if not images:
        raise ValueError('There are no frames to export.')
    images[0].save(path, save_all=True, append_images=images[1:], duration=interval_ms, loop=0, optimize=False)
