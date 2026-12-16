"""The Root system growth and Shoot system growth tabs (SystemAssay): groups, seedling anchors,
tracking, measurements, the sample list and charts, and their saved results."""

import cv2
import math
import numpy as np
import threading
import tkinter as tk
from PIL import Image
from pathlib import Path
from spiro_assays_v2 import (GERMINATION, LATERAL_ROOT_COUNT, RATE_INTERVAL_H, ROOT_TOTAL_COMPONENTS, SELECTED_FRAME,
                             assay_chart, assay_crossing_estimates, assay_endpoint_values, assay_endpoints,
                             assay_night_fills, assay_rate_statistics, assay_statistics, assay_tracks, growth_rate,
                             metric_name, rate_tracks, selected_system_total, track_identities)
from spiro_base import (BAR_CHART_VIEW, BG, CURVE_CHART_VIEW, FG, PANEL, PLATE_VIEW, ROI_OUTLINE,
                        RoundedButton, SAMPLE_LIST_VIEW, ScopeChooser, UI_FONT, UI_FONT_SM, YELLOW,
                        _preview_geometry, _preview_zoom, piltk, plate_labels, playback_delay, rounded_piltk)
from spiro_charts import condition_panels, endpoint_figure, file_name, night_spans, white_chart_exports
from spiro_combine import PARAMETERS, TIME_FOLDERS
from spiro_drift import night_grayscale_bgr
from spiro_growth import (GROWTH_SEGMENTATION_DEFAULTS, ROOT_SEGMENTATION_DEFAULTS, THIN_LINE_SAMPLES, THIN_LINES_ON,
                          _foreground, _length_in_cm, night_gap_fills, resolve_thin_lines, traced_root_pixels,
                          track_growth)
from spiro_growth_debug import growth_debug_steps, write_growth_debug
from spiro_live import GrowthHost, LIVE_CHART_VIEW, LivePanel
from spiro_seeds import GerminationResult, detect_seedlings_in_roi, number_in_groups
from spiro_storage import GrowthCache, TRACKING_CACHE_VERSION
from spiro_style import HEADING, HINT, MASK_CASING, mask_swatch
from spiro_widgets import (GroupEditor, ROOT_SETTINGS, SHOOT_SETTINGS, SaveIndicator, SegmentationSettings,
                           StepSidebar)
from tkinter import messagebox, ttk


ROOT_ANCHOR_DETECTOR_VERSION = 11  # 11: bare seeds kept while they outnumber seedlings with stems; 10: found in a day frame; 9: seed colour judged against the plate around it; 8: no stemless seed blobs away from the seedling row; 7: no anchors beside pen marks; 6: shoot specks on a root don't pull the anchor down


def _full_resolution_view(full, display_shape, interior, scale, crop, size):
    """Render the view that _preview_geometry produced from the preview, from the full-resolution image."""
    rows, cols = interior
    zx, zy = scale * display_shape[1] / full.shape[1], scale * display_shape[0] / full.shape[0]
    ox, oy = cols.start * scale + crop[0], rows.start * scale + crop[1]
    width, height = size
    if zx < 1 and zy < 1:
        # Shrinking: average the source pixels instead of sampling them.
        x0, y0 = int(ox / zx), int(oy / zy)
        x1, y1 = math.ceil((ox + width) / zx), math.ceil((oy + height) / zy)
        region = full[max(0, y0):y1, max(0, x0):x1]
        if region.size:
            return cv2.resize(region, (width, height), interpolation=cv2.INTER_AREA)
    matrix = np.float32([[zx, 0, -ox], [0, zy, -oy]])
    return cv2.warpAffine(full, matrix, (width, height), flags=cv2.INTER_LINEAR,
                          borderMode=cv2.BORDER_REPLICATE)


def _write_debug_bundle(path, rows, plates, image_loader, scale, progress=None):
    """progress() is called growth_debug_steps(rows, plates) times, unless writing fails."""
    try:
        write_growth_debug(path, rows, plates, image_loader, scale, progress)
    except (OSError, ValueError, cv2.error) as error:
        path.unlink(missing_ok=True)
        path.with_name(f'{path.stem}_error.txt').write_text(str(error), encoding='utf-8')


class SystemAssay(GrowthCache):
    """One independently configured and processed root or shoot assay."""

    def __init__(self, app, name, metrics, layers):
        self.app, self.name, self.metrics, self.layers = app, name, metrics, layers
        self.is_shoot = name.startswith('Shoot')
        self.total_metric = 'shoot_area_um2' if self.is_shoot else 'total_root_length_cm'
        self.total_components = {} if self.is_shoot else ROOT_TOTAL_COMPONENTS
        self.total_selections = {}
        self.ranges, self.groups, self.anchors = {}, {}, {}
        self.inherited_group_edits = set()
        self.results = {}
        self.exclusions = {}              # single values of one frame, from earlier versions
        self.seedling_exclusions = {}     # {plate: {seed id: (x, y)}}: seedlings left out of the analysis
        self._review_target = None
        self.trial = None
        self._previewing = None
        self._chart = None
        self._updating = False
        self.zoom, self.pan = 1.0, (0.0, 0.0)
        self.geometry = None
        self.frame_idx, self.playing = 0, False
        self.tab = ttk.Frame(app.nb)
        app.nb.add(self.tab, text=f'  {name}  ')
        self.status, self.progress_text, self.frame_text = tk.StringVar(), tk.StringVar(), tk.StringVar()
        footer, self.progress = app._progress_footer(self.tab, self.progress_text)
        ttk.Label(footer, textvariable=self.status, font=UI_FONT_SM).pack(side='left', padx=(0, 10))
        ttk.Label(footer, textvariable=self.frame_text, font=UI_FONT_SM).pack(side='left')
        self.saving = SaveIndicator(footer)
        self.pane = pane = ttk.PanedWindow(self.tab, orient='horizontal')
        pane.pack(fill='both', expand=True)
        sidebar = StepSidebar(pane)
        picker = sidebar.step('Select plate')
        self.plate = tk.StringVar()
        self.plate_combo = app._plate_picker(picker, self.plate, self.plate_chosen)
        groups = sidebar.step('Select groups')
        self.group_editor = GroupEditor(app, groups, self.get_groups, self.set_groups,
                                        lambda: not self.inherited(), lambda: self.canvas, show=self.edit_groups,
                                        redraw=lambda: self.render(), apply=self.export,
                                        has_results=lambda: any(self.current(pid) for pid in self.results))
        self.group_editor.edit.set(True)

        timing = sidebar.step('Adjust time-lapse')
        controls, self.subset, self.first, self.last, self.range_fields, self.range_toggle = (
            app._build_frame_range(timing, self.range_changed))
        controls.pack(fill='x')

        # Where tracking starts on each seedling: the seed, or where the root meets the shoot. Detected on the
        # first day frame of the range, taken over from the other growth tab when it starts at the same frame,
        # and corrected by hand in the Plate view.
        review = sidebar.step('Detect and review seedlings')
        self.detect_button = RoundedButton(review, text='Detect seedlings', primary=True, bg=PANEL,
                                           command=self.detect_seedlings)
        self.detect_button.pack(fill='x')
        self.seedling_note = tk.StringVar()
        ttk.Label(review, textvariable=self.seedling_note, style='Sidebar.TLabel', wraplength=255,
                  justify='left').pack(anchor='w', pady=(8, 0))
        self._press, self._dragged = None, False

        normalization = sidebar.step('Normalize growth to')
        self.mode = tk.StringVar(value=SELECTED_FRAME)
        self.since_germ = ttk.Radiobutton(normalization, text='Germination event', variable=self.mode,
                                         value=GERMINATION, command=self.time_changed, style='Panel.TRadiobutton')
        self.since_germ.pack(anchor='w')
        self.since_frame = ttk.Radiobutton(normalization, text='User-defined time point', variable=self.mode,
                                          value=SELECTED_FRAME, command=self.time_changed, style='Panel.TRadiobutton')
        self.since_frame.pack(anchor='w')
        zero_row = ttk.Frame(normalization, style='Panel.TFrame')
        zero_row.pack(fill='x', pady=(4, 0))
        self.zero = tk.StringVar(value='1')
        ttk.Label(zero_row, text='Frame at t = 0', style='Sidebar.TLabel').pack(side='left')
        self.zero_field = ttk.Spinbox(zero_row, from_=1, to=1, width=5, textvariable=self.zero,
                                      command=self.time_changed)
        self.zero_field.pack(side='left', padx=4)
        self.zero_field.bind('<Return>', self.time_changed)
        self.zero_field.bind('<FocusOut>', self.time_changed)
        self.use_here = ttk.Button(zero_row, text='Use current', command=self.use_current_frame)
        self.use_here.pack(side='right')
        self.time_override = tk.BooleanVar()
        self.time_override_button = ttk.Checkbutton(normalization, text='Override for this plate',
                                                   variable=self.time_override, command=self.normalization_override_changed,
                                                   style='Panel.TCheckbutton')
        self.time_override_button.pack(anchor='w', pady=(6, 0))
        self.time_note = tk.StringVar()
        ttk.Label(normalization, textvariable=self.time_note, style='Sidebar.TLabel',
                  wraplength=255, justify='left').pack(anchor='w')
        title ='Track shoot systems' if self.is_shoot else 'Track root systems'
        tracking = sidebar.step(title)
        self.save_masks = tk.BooleanVar(value=False)
        ttk.Checkbutton(tracking, text='Save masks for debugging', variable=self.save_masks,
                        style='Panel.TCheckbutton').pack(anchor='w')
        self.run_button = RoundedButton(tracking, text=title, primary=True, bg=PANEL, command=self.run)
        self.run_button.pack(fill='x', pady=8)
        self.total_checks, self.total_options = {}, []
        if self.total_components:
            ttk.Label(tracking, text='Include in total', style='Sidebar.TLabel').pack(anchor='w')
            for component, label in self.total_components.items():
                variable = tk.BooleanVar(value=True)
                self.total_checks[component] = variable
                checkbox = ttk.Checkbutton(tracking, text=label, variable=variable,
                                           style='Panel.TCheckbutton', state='disabled')
                checkbox.pack(anchor='w')
                self.total_options.append(checkbox)
            recalculate = ttk.Button(tracking, text='Recalculate total length',
                                     command=self.recalculate_total, state='disabled')
            recalculate.pack(fill='x', pady=(4, 8))
            self.total_options.append(recalculate)
        # Filling uses the measured rows only, so switching it needs no new tracking.
        self.fill_nights = tk.BooleanVar(value=False)
        if not self.is_shoot:
            fill = ttk.Checkbutton(tracking, text='Fill night gaps between measured frames',
                                   variable=self.fill_nights, command=self.fill_nights_changed,
                                   style='Panel.TCheckbutton')
            fill.pack(anchor='w', pady=(0, 6))
            self.total_options.append(fill)
        self.save_button = ttk.Button(tracking, text='Save results', command=self.export)
        self.save_button.pack(anchor='w')
        # Last: the defaults suit most plates, so these are for when a result looks wrong.
        self.segmentation = SegmentationSettings(
            sidebar.step('Segmentation settings (optional)'), SHOOT_SETTINGS if self.is_shoot else ROOT_SETTINGS,
            GROWTH_SEGMENTATION_DEFAULTS if self.is_shoot else ROOT_SEGMENTATION_DEFAULTS,
            self.segmentation_changed, self.preview_segmentation,
            on_load=self.load_settings)

        preview = ttk.Frame(pane, padding=(4, 4))
        pane.add(preview, weight=1)
        self.hint = tk.StringVar()
        # Below the image, so the controls above it stay uncluttered.
        ttk.Label(preview, textvariable=self.hint, foreground=HINT, font=UI_FONT_SM).pack(side='bottom', pady=(4, 0))
        # Two centred rows: what is shown (with the chart's or live chart's choices), then the frame player.
        bar = ttk.Frame(preview)
        bar.pack(pady=(4, 0))
        top = ttk.Frame(bar)
        top.pack(anchor='center')
        player = ttk.Frame(bar)
        player.pack(anchor='center', pady=(4, 0))
        self.playback = ttk.Frame(player)
        self.playback.pack(side='left')
        self.frame_number = tk.StringVar(value='—')
        self.play, self.slider, self.speed = app._build_playback(
            self.playback, self.toggle_play, self.slide, frame_number=self.frame_number,
            frame_width=150, speed_width=53)
        self.view = tk.StringVar(value=PLATE_VIEW)
        views = (PLATE_VIEW, SAMPLE_LIST_VIEW, CURVE_CHART_VIEW, BAR_CHART_VIEW, LIVE_CHART_VIEW)
        ttk.Label(top, text='Show').pack(side='left', padx=(0, 4))
        self.view_combo = ttk.Combobox(top, textvariable=self.view, width=18, state='readonly',
                                       values=views, font=UI_FONT)
        self.view_combo.pack(side='left', padx=(0, 6))
        self.view_combo.bind('<<ComboboxSelected>>', self.view_changed)
        # What the sample list and charts cover: the experiment, one plate, or one group on a plate.
        self.scope_box = ttk.Frame(top)
        ttk.Label(self.scope_box, text='for').pack(side='left', padx=(0, 4))
        self.scope = ScopeChooser(self.scope_box, self._scope_plates, self.render)
        self.scope.pack(side='left', padx=(0, 6))
        labels = tuple(metrics.values())
        self.metric = tk.StringVar(value=labels[0])
        self.metric_combo = ttk.Combobox(top, textvariable=self.metric, values=labels, width=28,
                                         state='readonly', font=UI_FONT)
        # Charts of a length or area can show its growth rate instead; the live chart shares the setting.
        self.as_rate = tk.BooleanVar(value=False)
        self.rate_check = ttk.Checkbutton(top, text='Growth rate', variable=self.as_rate, command=self.render)
        # Filled by the live chart; shown with it.
        self.live_top, self.live_options = ttk.Frame(top), ttk.Frame(player)
        self.metric_combo.bind('<<ComboboxSelected>>', lambda _e: self.render())
        self.legend = ttk.Frame(preview)
        self.legend.pack(anchor='center', pady=4)
        # Shared with the live chart, so both views agree.
        self.show_masks = tk.BooleanVar(value=True)
        ttk.Checkbutton(self.legend, text='Show masks', variable=self.show_masks,
                        command=self.render).pack(side='left', padx=(2, 8))
        self.visible = {}
        self._swatches = []
        for key, (title, color) in layers.items():
            var = self.visible[key] = tk.BooleanVar(value=True)
            # Neutral text; the swatch beside it shows the mask colour as drawn on the plate.
            self._swatches.append(piltk(mask_swatch(color, BG)))
            ttk.Checkbutton(self.legend, text=title, variable=var, image=self._swatches[-1], compound='right',
                            command=self.render).pack(side='left', padx=(2, 8))
        self.night_greyscale = tk.BooleanVar(value=False)
        ttk.Checkbutton(self.legend, text='Night in greyscale', variable=self.night_greyscale,
                        command=self.render).pack(side='left', padx=(6, 2))
        self.full_resolution = tk.BooleanVar(value=False)
        ttk.Checkbutton(self.legend, text='Full resolution', variable=self.full_resolution,
                        command=self.render).pack(side='left', padx=(6, 2))
        self.interior = tk.BooleanVar(value=False)
        self.interior_btn = ttk.Checkbutton(self.legend, text='Cropped view', variable=self.interior,
                                            command=self.reset_zoom)
        self.interior_btn.pack(side='left', padx=(6, 2))
        self.canvas = tk.Canvas(preview, bg=BG, highlightthickness=0)
        self.canvas.pack(fill='both', expand=True)
        self.canvas.bind('<Configure>', lambda _e: self.render())
        self.canvas.bind('<ButtonPress-1>', self.press)
        self.canvas.bind('<B1-Motion>', self.drag)
        self.canvas.bind('<ButtonRelease-1>', self.release)
        self.canvas.bind('<Button-3>', self.add_seedling)
        for event in ('<MouseWheel>', '<Button-4>', '<Button-5>'):
            self.canvas.bind(event, self.scroll)
        # Shown in place of the canvas for the Live chart view.
        self.live = LivePanel(preview, app, GrowthHost(self), top=self.live_top, options=self.live_options)
        self._build_measurement_review(preview)

    def _build_measurement_review(self, parent):
        """The seedlings of the plate, one row each. A seedling left out is left out of every
        measurement, chart, statistic and saved file of this assay."""
        panel = self.review_panel = ttk.Frame(parent)
        self.review_note = tk.StringVar()
        ttk.Label(panel, textvariable=self.review_note, font=UI_FONT_SM).pack(anchor='w', pady=(4, 6))
        columns = (('include', 'Include', 90), ('plate', 'Plate', 90), ('group', 'Group', 220),
                   ('condition', 'Condition', 160), ('seed', 'Seedling', 110))
        self.review_table = table = ttk.Treeview(panel, columns=[key for key, _, _ in columns],
                                                  show='headings', selectmode='browse')
        for key, label, width in columns:
            table.heading(key, text=label)
            table.column(key, width=width, minwidth=width, stretch=key in ('group', 'condition'),
                         anchor='w' if key in ('group', 'condition') else 'center')
        scroll = ttk.Scrollbar(panel, orient='vertical', command=table.yview)
        table.configure(yscrollcommand=scroll.set)
        scroll.pack(side='right', fill='y')
        table.pack(fill='both', expand=True)
        table.tag_configure('excluded', foreground='#909090')
        table.bind('<Configure>', lambda _e: self._fit_review_columns())
        table.bind('<Button-1>', self._measurement_click)
        table.bind('<space>', self._toggle_selected_measurement)
        self.review_rows = {}

    def _scope_plates(self):
        """[(plate id, [group names])] for the scope list."""
        if not self.app.experiment:
            return []
        return [(pid, list(dict.fromkeys(roi['name'] for roi in self.get_groups(pid))))
                for pid in self.app.experiment.plates]

    def _refresh_measurements(self):
        """The seedlings of the chosen experiment, plate or group, one row each."""
        table = self.review_table
        self.scope.show()
        pid_chosen, group_chosen = self.scope.chosen()
        plates = [pid_chosen] if pid_chosen else [pid for pid, _ in self._scope_plates()]
        columns = ['include', 'plate', 'group', 'condition', 'seed']
        if pid_chosen or len(plates) < 2:
            columns.remove('plate')
        if not self.app.separate_conditions.get():
            columns.remove('condition')
        table.configure(displaycolumns=columns)
        self._fit_review_columns()
        selected, top = table.selection(), table.yview()[0]
        table.delete(*table.get_children())
        self.review_rows.clear()
        for pid, _ in plate_labels(plates):
            groups = self.get_groups(pid)
            order = {roi['id']: index for index, roi in enumerate(groups)}
            for seed in sorted(self._assign_seeds(self.seeds(pid), groups),
                               key=lambda s: (order.get(s['roi_id'], len(order)), s['group_num'])):
                if group_chosen is not None and seed['genotype'] != group_chosen:
                    continue
                iid = f'{pid}|{seed["id"]}'
                self.review_rows[iid] = pid, seed
                table.insert('', 'end', iid=iid)
                self._draw_measurement_row(iid)
        if selected and table.exists(selected[0]):
            table.selection_set(selected[0])
            table.yview_moveto(top)
        if not self.review_rows:
            self.review_note.set('Draw groups and find the seedlings to list them here.')
            return
        note = 'Click Include to leave a seedling out of all measurements, charts and statistics of this assay.'
        earlier = sum(len(self.exclusions.get(pid, {})) for pid in plates)
        if earlier:
            note += f' {earlier} single measurement{"s" if earlier > 1 else ""} excluded earlier still apply.'
        self.review_note.set(note)

    def _fit_review_columns(self):
        """Share the table's width between the group and condition columns, so every shown column
        fits whichever columns the chosen scope shows."""
        table = self.review_table
        shown = [c for c in table['displaycolumns'] if c != '#all'] or list(table['columns'])
        wide = [c for c in shown if c in ('group', 'condition')]
        fixed = sum(table.column(c, 'minwidth') for c in shown if c not in wide)
        room = max(0, table.winfo_width() - fixed - 4)
        for c in wide:
            table.column(c, width=max(table.column(c, 'minwidth'), room // len(wide)))

    def _draw_measurement_row(self, iid):
        pid, seed = self.review_rows[iid]
        included = seed['id'] not in self._excluded_seedlings(pid)
        self.review_table.item(iid, values=('☑' if included else '☐', self.scope.plate_name(pid), seed['genotype'],
                                            seed.get('condition') or '—', seed['group_num']),
                               tags=() if included else ('excluded',))

    def _measurement_click(self, event):
        table = self.review_table
        if table.identify_region(event.x, event.y) != 'cell':
            return None
        if table.column(table.identify_column(event.x), 'id') != 'include':
            return None
        iid = table.identify_row(event.y)
        if iid:
            table.focus_set()
            table.focus(iid)
            table.selection_set(iid)
            self._set_seedling_excluded(iid)
        return 'break'

    def _toggle_selected_measurement(self, _event):
        selected = self.review_table.selection()
        if selected:
            self._set_seedling_excluded(selected[0])
        return 'break'

    def _excluded_seedlings(self, pid):
        """Ids of the seedlings left out of the analysis. One is left out only while its anchor stays where it was
        when it was left out: re-detected anchors may number the plants differently."""
        saved = self.seedling_exclusions.get(pid, {})
        if not saved:
            return set()
        return {seed['id'] for seed in self.seeds(pid) if seed['id'] in saved
                and np.hypot(float(seed['cx']) - saved[seed['id']][0], float(seed['cy']) - saved[seed['id']][1]) <= 4}

    def _set_seedling_excluded(self, iid):
        if self.app.inputs_locked() or iid not in self.review_rows:
            return
        pid, seed = self.review_rows[iid]
        sid = seed['id']
        plate = self.seedling_exclusions.setdefault(pid, {})
        if sid in self._excluded_seedlings(pid):
            plate.pop(sid, None)
        else:
            plate[sid] = (float(seed['cx']), float(seed['cy']))
        if not plate:
            del self.seedling_exclusions[pid]
        self._data_changed()
        self._draw_measurement_row(iid)
        self.app._autosave_soon()
        self.status.set('Seedling selection updated. Use Save results to export your changes.')

    @property
    def pid(self):
        return self.plate.get()

    def frames(self, pid=None):
        return self.app._plate_frames(pid or self.pid)

    def inherited(self, pid=None):
        return bool(self.app.plate_germ.get(pid or self.pid))

    def get_groups(self, pid=None):
        pid = pid or self.pid
        if self.inherited(pid):
            inherited = self.app.plate_rois.get(pid, [])
            if pid not in self.inherited_group_edits:
                return inherited
            names = {r['id']: (r['name'], r.get('condition', '')) for r in inherited}
            return [dict(r, name=names[r['id']][0], condition=names[r['id']][1])
                    for r in self.groups.get(pid, []) if r['id'] in names]
        if pid in self.groups:
            return self.groups[pid]
        # Not drawn here yet: the groups drawn in the other growth tab, else the germination groups.
        drawn = self.app._drawn_growth_groups(pid, exclude=self)
        return drawn if drawn is not None else self.app.plate_rois.get(pid, [])

    def set_groups(self, rois):
        self.app._groups_last_drawn[self.pid] = next(k for k, s in self.app.systems.items() if s is self)
        if self.app._only_labels_differ(self.app._copy_rois(self.get_groups()), self.app._copy_rois(rois)):
            if self.inherited():
                # Groups taken over from germination carry its names: rename them there, for every assay.
                self.app._relabel_plate(self.pid, rois)
            self.groups[self.pid] = self.app._copy_rois(rois)
            self.app._conditions_changed()
            return
        if self.inherited():
            self.inherited_group_edits.add(self.pid)
        else:
            # Seedlings are found automatically inside the groups, so new
            # groups need a fresh detection on the next run.
            self.anchors.pop(self.pid, None)
        self.groups[self.pid] = self.app._copy_rois(rois)
        self.invalidate([self.pid])
        self.app._autosave_session()
        self.render()

    def seeds(self, pid=None):
        pid = pid or self.pid
        if not self.inherited(pid) and pid in self.anchors:
            return self.anchors[pid]
        return self.app.plate_seeds.get(pid, [])

    def assigned(self):
        return self._assign_seeds(self.seeds(), self.get_groups())

    def _assign_seeds(self, anchors, rois):
        """Assign seedlings to groups and number them within each group as the germination tab
        does: rows top to bottom, each row left to right."""
        seeds = []
        for seed in anchors:
            roi = self.app._roi_for(rois, (float(seed['cx']), float(seed['cy'])), seed.get('roi_id'))
            if roi:
                seeds.append(dict(seed, roi_id=roi['id'], genotype=roi['name'], color=roi['color'],
                                  condition=roi.get('condition', '')))
        return number_in_groups(seeds)

    def germination_available(self, pid=None):
        pid = pid or self.pid
        return (bool(self.app.experiment) and self.app._tracking_is_current(pid)
                and any(g.germinated and g.frame_reported is not None
                        for g in self.app.plate_germ.get(pid, {}).values()))

    def switch(self):
        if self.app.experiment:
            plates = sorted(self.app.experiment.plates)
            self.plate_combo.set_plates(plates)
            if self.pid not in plates and plates:
                preferred = self.app._seed_plate_var.get()
                self.plate.set(preferred if preferred in plates else plates[0])
        frames = self.frames()
        if self.trial is not None and self.trial['pid'] != self.pid:
            self.trial = None
            self.refresh_progress()
        self._updating = True
        first, last, subset = self.app._frame_range_values(self.ranges, self.pid, len(frames))
        self.first.set(first)
        self.last.set(last)
        self.subset.set(subset)
        self._show_normalization()
        included = self._included_components(self.pid)
        for component, variable in self.total_checks.items():
            variable.set(component in included)
        self._updating = False
        self.frame_idx = 0
        self.slider.configure(from_=0, to=max(0, len(frames)-1))
        self.slider.set(0)
        self.frame_number.set('1' if frames else '—')
        self.group_editor.refresh()
        self.update_state()
        self.reset_zoom()
        self.refresh_progress()

    def plate_chosen(self):
        """The user picked a plate: show its plate preview. A plate without groups is offered the groups of the
        first plate that has some. Changes made while reviewing the previous plate are saved now, in the
        background, so quick edits stay quick and moving on keeps the saved files up to date."""
        if getattr(self, 'unsaved', False) and not self.app.inputs_locked():
            self.export()
        if self.view.get() != PLATE_VIEW:
            self.view.set(PLATE_VIEW)
            self.view_changed()
        self.switch()
        pid = self.pid
        if not pid or self.inherited(pid) or self.get_groups(pid) or self.app.inputs_locked():
            return
        candidates = [*self.groups, *(other for other in self.app.plate_rois if other not in self.groups)]
        source = next((other for other in candidates if other != pid and self.get_groups(other)), None)
        rois = source and self.app._ask_copied_groups(pid, source, self.get_groups(source))
        if rois and self.pid == pid:
            self.set_groups(rois)
            self.group_editor.refresh()

    def _time_settings(self, pid):
        default = self.app.growth_normalization_default
        if default is None:
            mode = GERMINATION if self.germination_available(pid) else SELECTED_FRAME
            default = (mode, 1)
        return self.app.growth_normalization_overrides.get(pid, default)

    def _show_normalization(self):
        mode, reference = self._time_settings(self.pid)
        self.time_override.set(self.pid in self.app.growth_normalization_overrides)
        self.mode.set(mode)
        self.zero.set(str(reference))

    def _normalization_issue(self, pid):
        mode, reference = self._time_settings(pid)
        if mode == GERMINATION and not self.germination_available(pid):
            return 'No germination timings for this plate.'
        if mode == SELECTED_FRAME and reference > len(self.frames(pid)):
            return f'Frame {reference} is outside this plate’s time-lapse.'
        return ''

    def update_state(self):
        busy = self.app.inputs_locked()
        frame_count = len(self.frames())
        maximum = max(1, frame_count)
        self.plate_combo.configure(state='disabled' if busy else 'readonly')
        self.run_button.configure(command=None if busy else self.run)
        self.detect_button.configure(command=None if busy else self.detect_seedlings)
        self.range_toggle.configure(state='disabled' if busy else 'normal')
        for field in self.range_fields:
            field.configure(to=maximum, state='normal' if self.subset.get() and not busy else 'disabled')
        self.since_germ.configure(state='normal' if not busy and self.germination_available() else 'disabled')
        self.since_frame.configure(state='normal' if frame_count and not busy else 'disabled')
        self.time_override_button.configure(state='normal' if frame_count > 0 and not busy else 'disabled')
        zero_enabled = self.mode.get() == SELECTED_FRAME and frame_count and not busy
        self.zero_field.configure(to=maximum, state='normal' if zero_enabled else 'disabled')
        self.use_here.configure(state='normal' if zero_enabled else 'disabled')
        note = self._normalization_issue(self.pid) if frame_count else ''
        if note and not self.time_override.get():
            note += ' Enable the plate override to choose a reference here.'
        elif not note and frame_count:
            note = ('Used for this plate in both growth tabs.' if self.time_override.get()
                    else 'Shared across growth tabs and plates without an override.')
        self.time_note.set(note)
        self.segmentation.set_enabled(not busy)
        total_state = 'normal' if not busy and self.current(self.pid) else 'disabled'
        for widget in self.total_options:
            widget.configure(state=total_state)
        self.group_editor.update_state()

    def _included_components(self, pid):
        return self.total_selections.get(pid, tuple(self.total_components))

    def _total_scope(self, pid):
        if self.is_shoot:
            return 'All projected shoot tissue'
        selected = self._included_components(pid)
        return ', '.join(self.total_components[component] for component in selected) or 'No components selected'

    def recalculate_total(self):
        if not self.total_components or self.app.inputs_locked() or not self.current(self.pid):
            return
        selected = tuple(component for component, variable in self.total_checks.items() if variable.get())
        self.total_selections[self.pid] = selected
        self._data_changed()
        self.metric.set(self.metrics[self.total_metric])
        self.render()
        self.app._autosave_session()
        self._note_unsaved('Total recalculated.')

    def fill_nights_changed(self):
        if self.app.inputs_locked():
            return
        self._data_changed()
        self.render()
        self.app._autosave_session()
        self._note_unsaved('Night gaps ' + ('filled.' if self.fill_nights.get() else 'left empty.'))

    def _note_unsaved(self, what):
        """Quick changes during review redraw the charts only; writing every chart and table waits for Save."""
        if self.results:
            self.status.set(f'{what} Charts are updated; click Save results to update the saved files.')

    def range_changed(self, *_):
        if not self.pid or self._updating or self.app.inputs_locked():
            return
        self.ranges[self.pid] = (self.first.get(), self.last.get(), self.subset.get())
        if not self.is_shoot:
            self.trial = None
        self._data_changed()
        self.update_state()
        self.refresh_progress()
        self.render()

    def preview_segmentation(self):
        """Preview the current segmentation settings on the displayed frame."""
        frames = self.frames()
        if not frames or self.app.inputs_locked() or self._previewing is not None:
            return
        app, pid = self.app, self.pid
        frame = frames[min(len(frames)-1, self.frame_idx)]
        drift = app._analysis_drift(pid)
        settings = dict(self.segmentation.current)
        if not self.is_shoot:
            groups = app._copy_rois(self.get_groups())
            if not groups:
                self.segmentation.note.set('Draw at least one group to preview its root systems.')
                return
            try:
                tracking_frames = app._frames_in_range(pid, self.ranges)
            except ValueError as error:
                self.segmentation.note.set(str(error))
                return
            seeds = [dict(seed) for seed in self.seeds()]
            auto_detect = not self.inherited(pid) and not self._assign_seeds(seeds, groups)
            actual, measurements = self._growth_history(pid)
            px_per_cm = app.px_per_cm if np.isfinite(app.px_per_cm) and app.px_per_cm > 0 else 1.0
            previous_overlays = self.results.get(pid, {}).get('overlays', {})
            tracked = self.results[pid] if self.current(pid) else None
            if tracked is not None and not tracked['range'][0] <= frame.frame_idx <= tracked['range'][1]:
                tracked = None
        token = object()
        # The part of the preview image on screen, in preview pixels: only that part is tinted.
        region = None
        if self.geometry is not None and self.view.get() == PLATE_VIEW:
            scale, pad, _, (width, height) = self.geometry
            x0, y0 = (pad[0] - self.origin[0]) / scale, (pad[1] - self.origin[1]) / scale
            region = (x0, y0, x0 + width / scale, y0 + height / scale)
        self.trial = dict(token=token, pid=self.pid, frame=frame.frame_idx, mask=None, region=region)
        if self.view.get() != PLATE_VIEW:
            self.view.set(PLATE_VIEW)
            self.view_changed()
        self.segmentation.note.set(f'Applying to frame {frame.frame_idx + 1}…')
        self.status.set(f'Applying the segmentation settings to frame {frame.frame_idx + 1}…')
        self.segmentation.preview_button.configure(state='disabled', text='Applying…')
        self.canvas.configure(cursor='watch')
        self._previewing = token

        def done(mask, error):
            if self._previewing is token:
                self._previewing = None
                self.segmentation.preview_button.configure(
                    state='disabled' if app.inputs_locked() else 'normal', text='Apply to current frame')
                self.canvas.configure(cursor='')
                self.status.set('')
            if self.trial is None or self.trial['token'] is not token:
                return
            if error is not None:
                self.trial = None
                self.segmentation.note.set(error)
                return
            self.trial['mask'] = mask
            if self.is_shoot:
                note = ('Tinted: what these settings count as plant in the area shown when you applied them. '
                        'Run tracking to apply them to every frame.')
            elif mask.any():
                note = ('Tinted pixels belong to the tracked roots.' if tracked is not None else
                        'Tinted pixels show the root mask for this preview. Run tracking to review it across frames.')
            else:
                note = 'No root system was resolved in the previewed area of this frame.'
            self.segmentation.note.set(note)
            self.render()

        def worker():
            try:
                full = app._full_cache.get((frame.path, id(drift)))
                if full is None:
                    full = app._analysis_image(frame, drift, full=True)
                display = app._analysis_image(frame, drift)
                if full is None or display is None:
                    raise ValueError('This frame is unavailable for analysis.')
                scale = max(full.shape[1] / display.shape[1], full.shape[0] / display.shape[0])
                if self.is_shoot:
                    mask = _foreground(full, frame.mode, scale, settings)[0] * np.uint8(255)
                else:
                    anchors = self._find_anchors(tracking_frames, groups, drift) if auto_detect else seeds
                    assigned = self._assign_seeds(anchors, groups)
                    if not assigned:
                        raise ValueError('No seedlings were detected in the selected groups.')
                    mask = self._preview_root_mask(pid, frame, full, display.shape, drift, tracking_frames,
                                                   anchors, assigned, actual, {} if auto_detect else measurements,
                                                   px_per_cm, settings, tracked, previous_overlays)
                if region is not None:
                    fx, fy = full.shape[1] / display.shape[1], full.shape[0] / display.shape[0]
                    x0, x1 = (min(full.shape[1], max(0, round(value * fx))) for value in region[0::2])
                    y0, y1 = (min(full.shape[0], max(0, round(value * fy))) for value in region[1::2])
                    kept = np.zeros_like(mask)
                    kept[y0:y1, x0:x1] = mask[y0:y1, x0:x1]
                    mask = kept
            except (ValueError, OSError, cv2.error) as error:
                app.after(0, done, None, str(error))
            else:
                app.after(0, done, mask, None)

        threading.Thread(target=worker, daemon=True).start()

    def _preview_root_mask(self, pid, frame, full, display_shape, drift, tracking_frames,
                           anchors, assigned, actual, measurements, px_per_cm, settings, tracked=None,
                           previous_overlays=None):
        if tracked is not None:
            height, width = full.shape[:2]
            sx, sy = width / display_shape[1], height / display_shape[0]
            mask = np.zeros((height, width), np.uint8)
            for sid, overlay in tracked['overlays'].get(frame.frame_idx, {}).items():
                candidate = tracked['root_candidates'].get((frame.frame_idx, sid))
                if candidate is not None:
                    x, y, root = traced_root_pixels(candidate, overlay, sx, sy)
                    h, w = root.shape
                    mask[y:y+h, x:x+w][root] = 255
            return mask
        frames, images = [frame], [full]
        if frame.mode == 'night':
            # Use recent daylight to exclude the shoot, as tracking does.
            for earlier in reversed(tracking_frames):
                if earlier.frame_idx >= frame.frame_idx or earlier.mode != 'day':
                    continue
                if frame.elapsed_h - earlier.elapsed_h > 18:
                    break
                try:
                    daylight = self.app._analysis_image(earlier, drift, full=True)
                except (OSError, cv2.error):
                    continue
                if daylight is not None:
                    frames.insert(0, earlier)
                    images.insert(0, daylight)
                    break
        first = frames[0]
        onsets = self._growth_onsets(assigned, actual, first)
        guides = {}
        if previous_overlays:
            native_scale = (full.shape[1] / display_shape[1], full.shape[0] / display_shape[0])
            for earlier in reversed(tracking_frames):
                if earlier.frame_idx >= first.frame_idx:
                    continue
                if first.elapsed_h - earlier.elapsed_h > 6:
                    break
                for sid, overlay in previous_overlays.get(earlier.frame_idx, {}).items():
                    if sid not in guides and len(overlay.primary) >= 2:
                        length = _length_in_cm(overlay.primary * native_scale, px_per_cm)
                        guides[sid] = overlay, length
        root_pixels = {}
        track_growth(pid, anchors, onsets, measurements, frames, images, display_shape, px_per_cm,
                     root_pixels=root_pixels, segmentation=settings, initial_root_guides=guides)
        mask = np.zeros(full.shape[:2], np.uint8)
        for (frame_idx, _), (x, y, root) in root_pixels.items():
            if frame_idx == frame.frame_idx:
                h, w = root.shape
                mask[y:y+h, x:x+w][root] = 255
        return mask

    def _tint_trial(self, pic, frame, image_shape, interior, scale, crop):
        trial = self.trial
        if not (trial and trial['mask'] is not None and trial['pid'] == self.pid
                and trial['frame'] == frame.frame_idx):
            return pic
        mask = _full_resolution_view(trial['mask'], image_shape, interior, scale, crop, pic.size) >= 128
        pixels = np.asarray(pic.convert('RGB')).copy()
        pixels[mask] = (pixels[mask] * .4 + np.array((255, 0, 220)) * .6).astype(np.uint8)
        return Image.fromarray(pixels)

    def load_settings(self):
        key = 'shoot' if self.is_shoot else 'root'
        settings = self.app._ask_saved_settings(key)
        if settings is None:
            return
        values, source = settings
        before = dict(self.segmentation.current)
        self.segmentation.set(values['segmentation'])
        if self.segmentation.current != before:
            self.segmentation_changed()
        self.status.set(f'Segmentation settings loaded from {source}.')

    def segmentation_changed(self):
        self.trial = None
        self._data_changed()
        self.update_state()
        self.refresh_progress()
        self.render()
        # Saving the session takes about half a second; dragging a slider changes it many times.
        self.app._autosave_soon()

    def use_current_frame(self):
        self.zero.set(str(self.frame_idx + 1))
        self.time_changed()

    def normalization_override_changed(self):
        if self.time_override.get():
            settings = self._time_settings(self.pid)
            if self.app.growth_normalization_default is None:
                self.app.growth_normalization_default = settings
            self.app.growth_normalization_overrides[self.pid] = settings
        else:
            self.app.growth_normalization_overrides.pop(self.pid, None)
        self._normalization_changed()

    def time_changed(self, _event=None):
        if not self.pid or self._updating or self.app.inputs_locked():
            return
        old_mode, old_reference = self._time_settings(self.pid)
        try:
            value = int(self.zero.get())
        except ValueError:
            value = 0
        if not 1 <= value <= len(self.frames()):
            value = old_reference
        self.zero.set(str(value))
        mode = self.mode.get()
        if (mode, value) == (old_mode, old_reference):
            return
        if self.time_override.get():
            self.app.growth_normalization_overrides[self.pid] = (mode, value)
        else:
            self.app.growth_normalization_default = (mode, value)
        self._normalization_changed()

    def _normalization_changed(self):
        for system in self.app.systems.values():
            system._data_changed()
            system._show_normalization()
            system.update_state()
        self.render()
        self.app._autosave_session()

    def _find_anchors(self, frames, groups, drift, existing=()):
        # Seedlings are told apart from the plate by colour as well as shape. Night frames have no colour, and in
        # them the plate rim, the agar edge and the group borders were taken for seedlings, so the first day frame
        # is searched (tracking still starts at the first frame); night frames only when the range has no day.
        ordered = [f for f in frames if f.mode != 'night'] + [f for f in frames if f.mode == 'night']
        for frame in ordered:
            try:
                image = self.app._analysis_image(frame, drift)
            except (OSError, cv2.error):
                continue
            if image is not None:
                break
        else:
            return []
        found = []
        remaining = {s['id']: s for s in existing}
        next_id = max(remaining, default=0) + 1
        # A plant at the edge of an overlapping group is detected from there too. It belongs to the group
        # it lies deeper inside, and that group's own detection of it, which sees the whole plant, comes first.
        candidates = []
        for roi in groups:
            for seed in detect_seedlings_in_roi(image, roi['rect'], frame.mode):
                owner = self.app._roi_for(groups, (seed['cx'], seed['cy']))
                if owner is not None:
                    candidates.append((owner is not roi, owner, seed))
        candidates.sort(key=lambda c: c[0])
        for _, roi, seed in candidates:
            point = (seed['cx'], seed['cy'])
            if any(np.hypot(s['cx']-point[0], s['cy']-point[1]) <= 4 for s in found):
                continue
            same = min(remaining.values(), key=lambda s: np.hypot(s['cx']-point[0], s['cy']-point[1]),
                       default=None)
            if same is not None and np.hypot(same['cx']-point[0], same['cy']-point[1]) <= 3:
                anchor = remaining.pop(same['id'])
            else:
                anchor = dict(seed, id=next_id)
                next_id += 1
            found.append(dict(anchor, roi_id=roi['id'], detector_version=ROOT_ANCHOR_DETECTOR_VERSION))
        return found

    def _growth_history(self, pid):
        actual = self.app.plate_germ.get(pid, {}).copy() if self.germination_available(pid) else {}
        independent = not self.inherited(pid) and pid in self.anchors
        measurements = {} if independent else self.app.plate_meas.get(pid, {}).copy()
        return actual, measurements

    @staticmethod
    def _growth_onsets(assigned, actual, first):
        onsets = {}
        for seed in assigned:
            sid = seed['id']
            germ = actual.get(sid)
            if germ and germ.germinated and germ.frame_reported is not None:
                onsets[sid] = germ
            else:
                onsets[sid] = GerminationResult(sid, seed['genotype'], t_confirmed_h=first.elapsed_h,
                                                frame_confirmed=first.frame_idx, germinated=True)
        return onsets

    def edit_groups(self):
        self.view.set(PLATE_VIEW)
        self.view_changed()

    def point(self, event, clamp=False):
        if self.geometry is None:
            return None
        scale, pad, _, size = self.geometry
        if not clamp and not (pad[0] <= event.x < pad[0]+size[0] and pad[1] <= event.y < pad[1]+size[1]):
            return None
        return ((np.clip(event.x, pad[0], pad[0]+size[0])-self.origin[0])/scale,
                (np.clip(event.y, pad[1], pad[1]+size[1])-self.origin[1])/scale)

    def press(self, event):
        if self.app.inputs_locked() or self.geometry is None:
            return
        # A drag edits the groups; a click without moving removes the seedling under it (on release).
        self._press, self._dragged = (event.x, event.y), False
        if self.group_editor.edit.get():
            self.group_editor.begin(self.point(event), self.geometry[0])

    def _moved(self, event):
        return max(abs(event.x - self._press[0]), abs(event.y - self._press[1])) >= 3

    def drag(self, event):
        if self.geometry and self._press is not None:
            self._dragged |= self._moved(event)
            if self._dragged:
                self.group_editor.move(self.point(event, True), self.image_size, self.to_canvas)

    def release(self, event):
        if self._press is None:
            return
        dragged = self._dragged or self._moved(event)
        self._press = None
        if not self.geometry:
            return
        if dragged or not self.seedlings_editable():
            self.group_editor.finish(self.point(event, True), self.geometry[0], self.image_size, self.to_canvas)
        else:
            self.group_editor.drag = None
            self.canvas.delete('group_drag')
            self.remove_seedling(event)

    # ── Starting points (seedling anchors) ──────────────────────────────
    def _other(self):
        return next(system for system in self.app.systems.values() if system is not self)

    def seedlings_editable(self, pid=None):
        """Starting points are edited here on plates with their own groups; germination seeds are edited there."""
        return not self.inherited(pid) and not self.app.inputs_locked() and self.view.get() == PLATE_VIEW

    def _reviewed(self, pid):
        return any(seed.get('reviewed') for seed in self.anchors.get(pid, ()))

    def _first_frame(self, system, pid):
        try:
            frames = self.app._frames_in_range(pid, system.ranges, keep=True)
        except ValueError:
            return None
        return frames[0].frame_idx if frames else None

    def _starting_points(self, pid, frames, groups, drift, redetect=False):
        """The plate's starting points and where they came from: the other growth tab's, when it starts at the
        same frame (plants move as they grow, so another start needs its own), else detected here."""
        other = self._other()
        if not redetect and not other.inherited(pid) and other.anchors.get(pid) \
                and self._first_frame(other, pid) == frames[0].frame_idx:
            return [dict(seed) for seed in other.anchors[pid]], other.name
        return self._find_anchors(frames, groups, drift, self.anchors.get(pid, ())), None

    def _set_anchors(self, pid, anchors, reviewed):
        if reviewed:
            anchors = [dict(seed, reviewed=True) for seed in anchors]
        self.anchors[pid] = anchors
        self.invalidate([pid])
        self.app._autosave_soon()
        self.render()

    def _show_seedling_note(self):
        pid = self.pid
        if not pid:
            text = ''
        elif self.inherited(pid):
            text = ('This plate has germination results: its seeds, reviewed in Seed germination, are the starting '
                    'points. Leave a seedling out in the Sample list.')
        elif not self.assigned():
            text = ('Detect the seedlings to review where tracking starts on each (else tracking detects them). '
                    'They are found in the first day frame of the range.')
        else:
            text = (f'{len(self.assigned())} seedlings{", reviewed" if self._reviewed(pid) else ""}. In the Plate '
                    'view, click one to remove it; right-click to add one on the seed or where the root meets '
                    'the shoot.')
        self.seedling_note.set(text)

    def detect_seedlings(self):
        app, pid = self.app, self.pid
        if not pid or app.inputs_locked():
            return
        if self.inherited(pid):
            self._show_seedling_note()
            return
        groups = self.get_groups()
        if not groups:
            messagebox.showinfo('Select groups', 'Draw at least one group in the Plate view.', parent=app)
            return
        try:
            frames = app._frames_in_range(pid, self.ranges, keep=True)
        except ValueError as error:
            messagebox.showwarning('Frame range', str(error), parent=app)
            return
        if not frames:
            return
        if self._reviewed(pid) and not messagebox.askyesno(
                'Detect seedlings', 'Replace the starting points you reviewed on this plate with newly detected '
                'ones?', parent=app):
            return
        app.configure(cursor='watch')
        app.update_idletasks()
        try:
            # Detect again when there are points already; else take the other tab's when they fit.
            found, source = self._starting_points(pid, frames, groups, app._analysis_drift(pid),
                                                  redetect=bool(self.anchors.get(pid)))
        except (ValueError, OSError, cv2.error) as error:
            messagebox.showwarning('Detect seedlings', str(error), parent=app)
            return
        finally:
            app.configure(cursor='')
        if not found:
            self.status.set('No seedlings found: check the groups, or start the frame range at a clearer image.')
            return
        self._set_anchors(pid, found, reviewed=False)
        self.status.set(f'Seedlings taken over from {source}: check them on this frame range.' if source
                        else f'{len(found)} seedlings detected. Review them in the Plate view.')
        if self.view.get() != PLATE_VIEW:
            self.view.set(PLATE_VIEW)
            self.view_changed()

    def remove_seedling(self, event):
        point = self.point(event)
        if point is None or not self.seedlings_editable():
            return
        seeds = self.assigned()
        hit = min(seeds, key=lambda s: np.hypot(s['cx'] - point[0], s['cy'] - point[1]), default=None)
        if hit is None or np.hypot(hit['cx'] - point[0], hit['cy'] - point[1]) * self.geometry[0] > 10:
            return
        self._set_anchors(self.pid, [dict(s) for s in self.seeds() if s['id'] != hit['id']], reviewed=True)
        self.status.set(f'Removed seedling {hit["group_num"]} of {hit["genotype"]}. Track again to update results.')

    def add_seedling(self, event):
        if not self.seedlings_editable():
            return
        point = self.point(event)
        if point is None:
            return
        roi = self.app._roi_for(self.get_groups(), point)
        if roi is None:
            self.status.set('Right-click inside a group to add a seedling there.')
            return
        anchors = [dict(s) for s in self.seeds()]
        anchors.append({'id': max((s['id'] for s in anchors), default=0) + 1, 'cx': float(point[0]),
                        'cy': float(point[1]), 'diameter_px': 4.0, 'area_px': 0.0, 'roi_id': roi['id'],
                        'detector_version': ROOT_ANCHOR_DETECTOR_VERSION})
        self._set_anchors(self.pid, anchors, reviewed=True)
        self.status.set(f'Added a seedling to {roi["name"]}. Track again to update results.')

    def to_canvas(self, x, y):
        scale = self.geometry[0]
        return x*scale+self.origin[0], y*scale+self.origin[1]

    def reset_zoom(self):
        self.zoom, self.pan = 1.0, (0.0, 0.0)
        self.render()

    def scroll(self, event):
        if self.geometry and self.group_editor.drag is None:
            updated = _preview_zoom(event, self.canvas, self.zoom, *self.geometry)
            if updated:
                self.zoom, self.pan = updated
                self.render()

    def slide(self, frame):
        self.frame_idx = int(float(frame))
        self.render()

    def pause_playback(self):
        self.playing = False
        self.play.configure(text='▶')

    def toggle_play(self):
        self.playing = not self.playing
        self.play.configure(text='⏸' if self.playing else '▶')
        if self.playing:
            self.tick()

    def tick(self):
        if self.playing and self.frames():
            # Loop within the slider's range, which the live chart can limit to the analysed frames.
            first, last = int(self.slider.from_), min(len(self.frames()) - 1, int(self.slider.to))
            self.frame_idx = self.frame_idx + 1 if first <= self.frame_idx < last else first
            self.slider.set(self.frame_idx)
            self.render()
            self.app.after(playback_delay(self.speed.get()), self.tick)

    def view_changed(self, _event=None):
        view = self.view.get()
        live = view == LIVE_CHART_VIEW
        if not live:
            self.live.leave()
        for widget in (self.legend, self.canvas, self.live, self.review_panel, self.live_top, self.live_options):
            widget.pack_forget()
        if view == PLATE_VIEW:
            # The live chart has its own row of settings, as in germination; it draws the layers ticked here.
            self.legend.pack(anchor='center', pady=4)
        content = self.review_panel if view == SAMPLE_LIST_VIEW else self.live if live else self.canvas
        content.pack(fill='both', expand=True)
        self.rate_check.pack_forget()
        if view in (PLATE_VIEW, LIVE_CHART_VIEW):
            self.metric_combo.pack_forget()
            self.scope_box.pack_forget()
            self.playback.pack(side='left')
            if live:
                self.live_top.pack(side='left', after=self.view_combo)
                self.live_options.pack(side='left', after=self.playback)
                self.hint.set('')
                self.live.invalidate()
        else:
            self.pause_playback()
            self.playback.pack_forget()
            self.legend.pack_forget()
            self.scope.show()
            self.scope_box.pack(side='left', after=self.view_combo)
            if view == SAMPLE_LIST_VIEW:
                self.metric_combo.pack_forget()
                self.hint.set('')
            else:
                self.metric_combo.pack(side='left')
                self.rate_check.pack(side='left', padx=(8, 0))
                self.hint.set('Point at the chart: identify data')
        self.render()

    def render(self):
        self.geometry = None
        kind = self.view.get()
        if kind == SAMPLE_LIST_VIEW:
            self.frame_text.set('')
            self._refresh_measurements()
            return
        frames = self.frames()
        self.canvas.delete('all')
        if not frames or self.app._loading_experiment:
            return
        frame = frames[min(len(frames)-1, self.frame_idx)]
        self.frame_text.set(f'Frame {frame.frame_idx+1}/{len(frames)} · {frame.datetime:%Y-%m-%d %H:%M} '
                            f'[{frame.mode}] · {frame.elapsed_h:.1f} h')
        if kind == LIVE_CHART_VIEW:
            self.live.render()
            return
        if kind != PLATE_VIEW:
            self.scope.show()
            plate, group = self.scope.chosen()
            mode, _ = self._time_settings(plate or self.pid)
            metric = next(k for k, label in self.metrics.items() if label == self.metric.get())
            # Counts and colour ratios have no growth rate.
            rate = growth_rate(metric, self.metrics[metric])
            self.rate_check.configure(state='normal' if rate else 'disabled')
            if not self.as_rate.get():
                rate = None
            key = (kind, self.pid, self.metric.get(), mode, plate, group, rate)
            if self._chart is None or self._chart[0] != key:
                data = [r for r in self.records(mode, use_plate_normalization=True)
                        if plate in (None, r['plate_id']) and group in (None, r['group'])]
                groups = {r['group'] for r in data}
                place = self.scope.plate_name(plate) if plate else ''
                scope = ''
                if metric == self.total_metric:
                    scope = self._total_scope(plate or self.pid)
                    if data:
                        available = {r['total_components'] for r in data}
                        if scope not in available:
                            scope = min(available)
                        data = [r for r in data if r['total_components'] == scope]

                def draw(data):
                    # Group means and statistics include filled nights.
                    tracks = assay_tracks(data, metric, night_fills=True)
                    if rate:
                        return _rate_chart(kind, data, tracks, metric, rate, mode, groups, scope, place, group)
                    if kind == BAR_CHART_VIEW:
                        endpoints = assay_endpoints(tracks, metric, sorted(groups))
                        return endpoint_figure(endpoints, metric, 'hours_from_reference', self.metrics,
                                               f'Hours {mode.lower()}', sorted(groups),
                                               scope=' · '.join(filter(None, (scope, place))),
                                               points=assay_endpoint_values(tracks, metric) if group else None)
                    if group is not None:
                        # One group on one plate: each seedling, its filled nights and crossing estimates
                        # dashed, and the group mean.
                        return assay_chart(assay_tracks(data, metric), self.metrics[metric], mode, groups,
                                           scope, metric=metric, group=group, on=place,
                                           identities=track_identities(data),
                                           estimates=assay_crossing_estimates(data, metric),
                                           fills=assay_night_fills(data, metric), mean=tracks,
                                           nights=_chart_nights(data))
                    return assay_chart(tracks, self.metrics[metric], mode, groups, scope, metric=metric,
                                       on=place, nights=_chart_nights(data))

                chart = _by_condition(draw, data, share_x=kind != BAR_CHART_VIEW)
                self._chart = key, self.app._raster_chart(chart)
            self.app._draw_chart_canvas(self.canvas, self._chart[1], '')
            return
        drift = self.app._analysis_drift(self.pid)
        try:
            image = self.app._analysis_image(frame, drift)
        except (OSError, cv2.error):
            image = None
        if image is None:
            self.canvas.create_text(15, 15, anchor='nw', text='Frame unavailable for analysis', fill=FG)
            return
        greyscale = self.night_greyscale.get() and frame.mode == 'night'
        if greyscale:
            image = night_grayscale_bgr(image)
        self._show_seedling_note()
        parts = []
        if self.group_editor.edit.get():
            parts.append('Drag: draw or resize a group' if not self.inherited() else 'Drag: resize a group')
        if self.seedlings_editable():
            parts.append('Click: remove seedling · Right-click: add')
        self.hint.set(' · '.join(parts + ['Scroll: zoom']))
        pic, scale, pad, crop, self.pan, (rows, cols) = _preview_geometry(
            image, self.canvas, self.zoom, self.pan, self.interior.get() and self.app._view_crop())
        if self.full_resolution.get():
            pic = self.app._full_resolution_pic(pic, frame, drift, image.shape, (rows, cols), scale, crop,
                                                greyscale, self.render,
                                                lambda text: self.hint.set(f'{self.hint.get()} · {text}'))
        pic = self._tint_trial(pic, frame, image.shape, (rows, cols), scale, crop)
        self.geometry = scale, pad, crop, pic.size
        self.image_size = image.shape[1], image.shape[0]
        self.origin = pad[0]-crop[0]-cols.start*scale, pad[1]-crop[1]-rows.start*scale
        self.canvas._photo = rounded_piltk(pic, self.canvas)
        self.canvas.create_image(*pad, image=self.canvas._photo, anchor='nw')
        for roi in self.get_groups():
            x, y, w, h = roi['rect']
            polygon = roi.get('corners', ((x, y), (x+w, y), (x+w, y+h), (x, y+h)))
            self.canvas.create_polygon(*(self.to_canvas(*p) for p in polygon), fill='', outline=ROI_OUTLINE)
        # Under the seedlings and traces, so they stay readable.
        self.group_editor.highlight(self.to_canvas, pad, pic.size)
        highlight = None
        for seed in self.assigned():
            x, y = self.to_canvas(seed['cx'], seed['cy'])
            if pad[0] <= x < pad[0]+pic.width and pad[1] <= y < pad[1]+pic.height:
                self.canvas.create_oval(x-3, y-3, x+3, y+3, outline=seed['color'])
                # Seedling number above the seed, as in the germination tab, with a dark edge for contrast.
                for dx, dy in ((-1, 0), (1, 0), (0, -1), (0, 1)):
                    self.canvas.create_text(x + dx, y - 6 + dy, anchor='s', text=str(seed['group_num']),
                                            fill=MASK_CASING, font=UI_FONT_SM)
                self.canvas.create_text(x, y - 6, anchor='s', text=str(seed['group_num']), fill=HEADING,
                                        font=UI_FONT_SM)
                if self._review_target == (self.pid, frame.frame_idx, seed['id']):
                    highlight = x, y, seed['group_num']
        if self.show_masks.get() and self.current(self.pid):
            result = self.results[self.pid]
            for overlay in result['overlays'].get(frame.frame_idx, {}).values():
                if self.is_shoot:
                    items = {'shoot': overlay.shoot}
                else:
                    items = {'primary': (overlay.primary,), 'laterals': overlay.laterals,
                             'adventitious': overlay.adventitious}
                for layer, paths in items.items():
                    if self.visible[layer].get():
                        self.draw_paths(layer, paths)
        if highlight:
            x, y, number = highlight
            self.canvas.create_oval(x-10, y-10, x+10, y+10, outline=YELLOW, width=3)
            self.canvas.create_text(x, y-13, anchor='s', fill=YELLOW, text=f'Seedling {number}', font=UI_FONT_SM)
        self._outline_trial(frame, pad, pic.size)
        self.group_editor.handles(self.to_canvas, pad, pic.size)

    def _outline_trial(self, frame, pad, size):
        """Outline the area the settings were applied to when the view shows more than that."""
        trial = self.trial
        if not (trial and trial['mask'] is not None and trial.get('region') and trial['pid'] == self.pid
                and trial['frame'] == frame.frame_idx):
            return
        x0, y0 = self.to_canvas(*trial['region'][:2])
        x1, y1 = self.to_canvas(*trial['region'][2:])
        if x0 > pad[0] + 2 or y0 > pad[1] + 2 or x1 < pad[0] + size[0] - 2 or y1 < pad[1] + size[1] - 2:
            self.canvas.create_rectangle(x0, y0, x1, y1, outline='#ff00dc', dash=(6, 4), width=1.5)

    def draw_paths(self, layer, paths):
        color = self.layers[layer][1]
        _, pad, _, size = self.geometry
        closed = layer == 'shoot'
        for path in paths:
            if len(path) < 2:
                continue
            vertices = [self.to_canvas(x, y) for x, y in path]
            if closed:
                vertices.append(vertices[0])
            if all(pad[0] <= x < pad[0]+size[0] and pad[1] <= y < pad[1]+size[1] for x, y in vertices):
                segments = [vertices]
            else:
                segments = []
                for a, b in zip(vertices, vertices[1:]):
                    inside, start, end = cv2.clipLine((*pad, *size), tuple(map(round, a)), tuple(map(round, b)))
                    if inside:
                        segments.append([start, end])
            for segment in segments:
                self.canvas.create_line(*segment, fill=color, width=1, capstyle='round', joinstyle='round')

    def reset(self):
        for state in (self.ranges, self.groups, self.anchors, self.results, self.total_selections, self.exclusions,
                      self.seedling_exclusions):
            state.clear()
        self._review_target = None
        self.inherited_group_edits.clear()
        self.segmentation.set(self.segmentation.defaults)
        self.trial = None
        self._data_changed()
        self.plate.set('')
        self.pause_playback()
        self.group_editor.edit.set(True)
        self.status.set('')
        self.saving.finish()
        self.view.set(PLATE_VIEW)
        self.view_changed()
        self.switch()

    def setup(self):
        return {'ranges': self.ranges.copy(),
                'inherited_group_edits': sorted(self.inherited_group_edits),
                'total_selections': self.total_selections.copy(),
                'fill_night_gaps': bool(self.fill_nights.get()),
                'measurement_exclusions': {pid: [[*identity, sorted(metrics)] for identity, metrics in rows.items()]
                                           for pid, rows in self.exclusions.items()},
                'seedling_exclusions': {pid: [[sid, x, y] for sid, (x, y) in sorted(seeds.items())]
                                        for pid, seeds in self.seedling_exclusions.items()},
                'segmentation': dict(self.segmentation.current),
                'groups': {pid: self.app._copy_rois(rois) for pid, rois in self.groups.items()},
                'anchors': {pid: [dict(s) for s in seeds] for pid, seeds in self.anchors.items()}}

    def restore(self, setup, plates):
        if not isinstance(setup, dict):
            return
        self.segmentation.set(setup.get('segmentation'))
        self.fill_nights.set(setup.get('fill_night_gaps') is True and not self.is_shoot)
        self.app._restore_frame_ranges(self.ranges, setup.get('ranges'), plates)
        self.inherited_group_edits.update(pid for pid in setup.get('inherited_group_edits', [])
                                          if pid in plates)
        selections = setup.get('total_selections', {})
        if self.total_components and isinstance(selections, dict):
            for pid, saved in selections.items():
                if pid in plates and isinstance(saved, (list, tuple)) and all(
                        isinstance(component, str) and component in self.total_components for component in saved):
                    self.total_selections[pid] = tuple(component for component in self.total_components
                                                       if component in saved)
        self.groups.update({pid: self.app._copy_rois(rois) for pid, rois in setup.get('groups', {}).items()
                            if pid in plates and isinstance(rois, list) and all(
                                isinstance(r, dict) and {'id', 'rect', 'name', 'color'} <= r.keys()
                                and len(r['rect']) == 4 for r in rois)})
        self.anchors.update({pid: [dict(s) for s in seeds] for pid, seeds in setup.get('anchors', {}).items()
                             if pid in plates and isinstance(seeds, list) and all(
                                 isinstance(s, dict) and isinstance(s.get('id'), int)
                                 and all(isinstance(s.get(k), (int, float)) for k in ('cx', 'cy'))
                                 for s in seeds)})
        exclusions = setup.get('measurement_exclusions', {})
        if isinstance(exclusions, dict):
            known = {'all', *self.metrics}
            for pid, entries in exclusions.items():
                if pid not in plates or not isinstance(entries, list):
                    continue
                for entry in entries:
                    if not isinstance(entry, list) or len(entry) != 5:
                        continue
                    name, seed, x, y, metrics = entry
                    if (isinstance(name, str) and type(seed) is int and isinstance(x, (int, float))
                            and isinstance(y, (int, float)) and isinstance(metrics, list)):
                        accepted = {metric for metric in metrics if isinstance(metric, str) and metric in known}
                        if accepted:
                            self.exclusions.setdefault(pid, {})[(name, seed, x, y)] = accepted
        left_out = setup.get('seedling_exclusions', {})
        if isinstance(left_out, dict):
            for pid, entries in left_out.items():
                if pid in plates and isinstance(entries, list):
                    for entry in entries:
                        if (isinstance(entry, list) and len(entry) == 3 and type(entry[0]) is int
                                and all(isinstance(v, (int, float)) for v in entry[1:])):
                            self.seedling_exclusions.setdefault(pid, {})[entry[0]] = (float(entry[1]), float(entry[2]))

    def _data_changed(self):
        """Results, groups, exclusions or time settings changed: every chart is drawn again when next shown."""
        self._chart = None
        self.unsaved = bool(getattr(self, 'results', None))     # asked about on closing (see _unsaved_assays)
        live = getattr(self, 'live', None)      # not made yet while the tab is being built
        if live is not None:
            live.invalidate()

    def invalidate(self, plates=None):
        for pid in list(self.results) if plates is None else plates:
            self.results.pop(pid, None)
        if not self.is_shoot and self.trial and (plates is None or self.trial['pid'] in plates):
            self.trial = None
        if self.view.get() == SAMPLE_LIST_VIEW:
            self._refresh_measurements()
        self._data_changed()
        self.refresh_progress()

    def current(self, pid):
        if pid not in self.results or not self.app.experiment:
            return False
        try:
            frames = self.app._frames_in_range(pid, self.ranges)
        except ValueError:
            return False
        return bool(frames and self.results[pid]['range'] == (frames[0].frame_idx, frames[-1].frame_idx)
                    and self.results[pid].get('segmentation') == self.segmentation.current)

    def refresh_progress(self):
        total = len(self.app.experiment.plates) if self.app.experiment else 0
        complete = sum(self.current(pid) for pid in self.results)
        outdated = any(result.get('segmentation') != self.segmentation.current for result in self.results.values())
        self.segmentation.note.set('Rerun tracking to apply these settings.' if outdated else '')
        self.progress['value'] = 100 if complete else 0
        self.progress_text.set(f'{complete} out of {total} plates processed' if total else '')

    def run(self):
        if not self.pid or self.app.inputs_locked():
            return
        app, pid = self.app, self.pid
        if not np.isfinite(app.px_per_cm) or app.px_per_cm <= 0:
            messagebox.showwarning('Scale needed', 'Set the scale bar in Image preparation first.', parent=app)
            return
        groups = self.get_groups()
        if not groups:
            messagebox.showinfo('Select groups', 'Draw at least one group in the Plate view.', parent=app)
            return
        try:
            frames = app._frames_in_range(pid, self.ranges, keep=True)
        except ValueError as error:
            messagebox.showwarning('Frame range', str(error), parent=app)
            return
        if not frames:
            return
        self.time_changed()
        issue = self._normalization_issue(pid)
        if issue:
            messagebox.showwarning('Choose a time reference',
                                   issue + ' Choose an available reference or set an override for this plate.',
                                   parent=app)
            return
        drift = app._analysis_drift(pid)
        assigned = self.assigned()
        existing = self.anchors.get(pid, ())
        # Points from an older detector are found again, unless the user has reviewed them.
        needs_update = not self.is_shoot and not self._reviewed(pid) and any(
            s.get('detector_version') != ROOT_ANCHOR_DETECTOR_VERSION for s in existing)
        if not self.inherited() and (not assigned or needs_update):
            try:
                found, _ = self._starting_points(pid, frames, groups, drift)
            except (ValueError, OSError, cv2.error) as error:
                messagebox.showwarning('Root tracking', str(error), parent=app)
                return
            if found:
                self.anchors[pid] = found
                self.invalidate([pid])
                assigned = self.assigned()
        if not assigned:
            messagebox.showinfo('Seedling anchors', 'Draw groups around the seedlings, including where the roots '
                                'meet the shoots, or start the frame range at a clearer image.', parent=app)
            return
        if not app._groups_look_right(pid, groups, assigned):
            return
        if self.app.growth_normalization_default is None:
            self.app.growth_normalization_default = self._time_settings(pid)
        seeds, onsets, measurements, scale, segmentation, key = self._tracking_inputs(pid, frames, assigned, drift)
        full_frames = self.frames()
        job = app._system_job = object()
        app._system_job_pane = self
        app._assay_controls_changed()
        app._drift_set_running(False)
        app._show_assay_plate(self.progress, self.progress_text, pid)
        self.status.set('')

        def finish(result=None, error=None):
            if app._system_job is not job:
                return
            app._system_job = None
            app._assay_controls_changed()
            app._drift_set_running(False)
            if error is not None:
                self.refresh_progress()
                messagebox.showerror('Growth tracking failed', error, parent=app)
                return
            if not result['rows']:
                self.refresh_progress()
                self.status.set('No seedlings reached the selected frame range')
                return
            self.results[pid] = result
            self.segmentation.note.set('Thin slanted lines in the background (such as lid ridges) were ignored '
                                       'on this plate.' if result.get('thin_lines_removed') else '')
            self._cache_result(pid, result, key)
            self._data_changed()
            self.update_state()
            self.refresh_progress()
            self.slide(result['rows'][0].frame_idx)
            self.slider.set(self.frame_idx)
            app._autosave_session()
            self.export()

        def progress(i, n):
            def update():
                if app._system_job is job:
                    self.progress['value'] = 95*i/n
            if i == n or i % 4 == 0:
                app.after(0, update)

        def images():
            for frame in frames:
                try:
                    yield app._analysis_image(frame, drift, full=True)
                except (OSError, cv2.error):
                    yield None

        def thin_line_samples():
            """A few frames across the run, for deciding once whether this plate shows thin background lines."""
            picks = sorted({round(i * (len(frames) - 1) / max(1, THIN_LINE_SAMPLES - 1))
                            for i in range(THIN_LINE_SAMPLES)})
            for i in picks:
                try:
                    image = app._analysis_image(frames[i], drift, full=True)
                except (OSError, cv2.error):
                    continue
                if image is not None:
                    yield image, frames[i].mode

        def worker():
            try:
                reference = full_frames[drift.reference_idx] if drift is not None else frames[0]
                for candidate in (reference, *frames):
                    try:
                        display = app._analysis_image(candidate, drift)
                        native = app._analysis_image(candidate, drift, full=True)
                    except (OSError, cv2.error):
                        continue
                    if display is not None and native is not None:
                        break
                else:
                    raise ValueError('The selected frames contain no usable images.')
                candidates = None if self.is_shoot else {}
                used = segmentation
                if not self.is_shoot:
                    native_scale = max(native.shape[1] / display.shape[1], native.shape[0] / display.shape[0])
                    used = resolve_thin_lines(segmentation, thin_line_samples(), native_scale)
                rows, overlays = track_growth(pid, seeds, onsets, measurements, frames, images(), display.shape,
                                              scale, progress, root_candidates=candidates, segmentation=used)
                result = dict(rows=rows, overlays=overlays,
                              root_candidates=candidates,
                              range=(frames[0].frame_idx, frames[-1].frame_idx), segmentation=segmentation,
                              thin_lines_removed=used.get('thin_lines') == THIN_LINES_ON)
            except Exception as error:
                app.after(0, finish, None, str(error))
            else:
                app.after(0, finish, result)

        threading.Thread(target=worker, daemon=True).start()

    def _tracking_inputs(self, pid, frames, assigned, drift):
        """What tracking a plate uses, and a key that changes whenever any of it does: frames, seedlings,
        germination onsets, scale, drift correction and segmentation settings. The tracking code is kept apart
        (see load_cached), so an update of the Analyzer does not discard results tracked before it."""
        # All existing anchors help reject merged components. Only seedlings
        # selected by a group receive an onset and generate measurements.
        included = {s['id']: s for s in assigned}
        seeds = [dict(included.get(s['id'], s)) for s in self.seeds(pid)]
        actual, measurements = self._growth_history(pid)
        onsets = self._growth_onsets(assigned, actual, frames[0])
        scale = self.app.px_per_cm
        segmentation = dict(self.segmentation.current)
        # Rounded summaries, identical whether the inputs were just computed or reloaded from the session.
        # Group names and conditions only label results, so they stay out of the key.
        r = lambda value: None if value is None else round(float(value), 3)
        key = self.app._fingerprint({
            'cache': TRACKING_CACHE_VERSION, 'plate': pid,
            'frames': [Path(frame.path).name for frame in frames],
            'seeds': sorted((int(s['id']), r(s['cx']), r(s['cy']), s.get('roi_id'), s['id'] in included)
                            for s in seeds),
            'onsets': sorted((int(sid), o.frame_reported, r(o.t_confirmed_h), bool(o.germinated))
                             for sid, o in onsets.items()),
            'measurements': sorted((int(sid), [(m.frame_idx, r(m.area_px), bool(m.excluded)) for m in rows])
                                   for sid, rows in measurements.items()),
            'scale': r(scale), 'segmentation': segmentation,
            'drift': None if drift is None else (drift.reference_idx, bool(drift.enabled), list(drift.frame_status),
                                                 [np.round(w, 4).tolist() for w in drift.warps])})
        return seeds, onsets, measurements, scale, segmentation, key





    def _measurement_values(self, row, components):
        values = {metric: getattr(row, metric) for metric in self.metrics}
        if components != tuple(self.total_components):
            values[self.total_metric] = selected_system_total(values, components)
        return values

    def _unmeasured_values(self, row, values, components):
        """Estimated or filled values per root category (values); the total adds them to the
        measured categories, and is given only when one of them stands in for a missing measurement."""
        values = {metric: values.get(metric) for metric in self.total_components}
        combined = {metric: getattr(row, metric) if getattr(row, metric) is not None else value
                    for metric, value in values.items()}
        values[self.total_metric] = (selected_system_total(combined, components)
                                     if any(values[metric] is not None for metric in components) else None)
        return values

    def _crossing_values(self, row, components):
        if self.is_shoot:
            return {}
        return self._unmeasured_values(
            row, {metric: getattr(row, f'estimated_{metric}') for metric in self.total_components}, components)

    def _measurement_exclusions(self, pid, identity, components):
        manual = self.exclusions.get(pid, {}).get(identity, set())
        if 'all' in manual:
            return manual, self.metrics.keys()
        if manual.intersection(components):
            return manual, manual | {self.total_metric}
        return manual, manual

    def records(self, normalization, *, use_plate_normalization=False):
        records = []
        time_from_frame = normalization == SELECTED_FRAME
        for pid, result in self.results.items():
            if not self.current(pid):
                continue
            plate_mode, reference = self._time_settings(pid)
            if use_plate_normalization and plate_mode != normalization:
                continue
            selected = self._included_components(pid)
            scope = self._total_scope(pid)
            frames = self.frames(pid)
            zero = frames[reference - 1].elapsed_h if time_from_frame and reference <= len(frames) else None
            names = [Path(frame.path).name for frame in frames] if pid in self.exclusions else []
            positions = ({seed['id']: (float(seed['cx']), float(seed['cy'])) for seed in self.seeds(pid)}
                         if names else {})
            actual = (self.app.plate_germ.get(pid, {})
                      if not time_from_frame and self.germination_available(pid) else {})
            # Today's group names, conditions and seedling numbers: editing them needs no new run.
            current = {seed['id']: seed for seed in self._assign_seeds(self.seeds(pid), self.get_groups(pid))}
            numbers = {sid: seed['group_num'] for sid, seed in current.items()}
            conditions = ({sid: seed['condition'] for sid, seed in current.items()}
                          if self.app.separate_conditions.get() else None)
            left_out = self._excluded_seedlings(pid)
            filling = not self.is_shoot and self.fill_nights.get()
            fills = night_gap_fills(result['rows']) if filling else {}
            for row in result['rows']:
                onset = actual.get(row.seed_id)
                germ_h = (onset.t_reported_h if onset and onset.germinated and onset.frame_reported is not None
                          else None)
                if time_from_frame:
                    relative = row.elapsed_h - zero if zero is not None else None
                    zero_frame = reference if zero is not None else None
                else:
                    relative = row.elapsed_h - germ_h if germ_h is not None and row.elapsed_h >= germ_h else None
                    zero_frame = onset.frame_reported + 1 if germ_h is not None else None
                record = dict(plate_id=pid, group=current[row.seed_id]['genotype'] if row.seed_id in current
                              else row.group,
                              **({} if conditions is None else {'condition': conditions.get(row.seed_id, '')}),
                              seed_id=row.seed_id,
                              seed_number=numbers.get(row.seed_id, row.group_num),
                              frame_number=row.frame_idx+1, elapsed_h=row.elapsed_h, mode=row.mode,
                              normalization=normalization, hours_from_reference=relative,
                              time_zero_frame=zero_frame, selected_normalization=plate_mode)
                raw = self._measurement_values(row, selected)
                point = positions.get(row.seed_id)
                identity = (names[row.frame_idx], row.seed_id, *point) if point is not None else None
                if row.seed_id in left_out:
                    manual, excluded = {'all'}, self.metrics.keys()
                else:
                    manual, excluded = self._measurement_exclusions(pid, identity, selected)
                record.update({metric: None if metric in excluded else value for metric, value in raw.items()})
                record.update(total_components=scope, measurement_excluded='all' in manual,
                              excluded_metrics=','.join(metric for metric in self.metrics if metric in excluded))
                record.update({f'raw_{metric}': value if metric in excluded else None
                               for metric, value in raw.items()})
                full_total = getattr(row, self.total_metric)
                omit_full = self.total_metric in excluded or bool(manual.intersection(self.total_components))
                if self.is_shoot:
                    record.update(full_projected_shoot_area_um2=None if omit_full else full_total,
                                  shoot_status=row.shoot_status)
                else:
                    record.update(full_root_system_length_cm=None if omit_full else full_total,
                                  raw_full_root_system_length_cm=full_total if omit_full else None,
                                  root_status=row.root_status, root_quality=row.root_quality,
                                  unconfirmed_primary_cm=row.unconfirmed_primary_cm,
                                  unconfirmed_lateral_cm=row.unconfirmed_lateral_cm,
                                  unconfirmed_adventitious_cm=row.unconfirmed_adventitious_cm,
                                  root_overlap=row.root_overlap,
                                  visible_lateral_root_count=None if LATERAL_ROOT_COUNT in excluded
                                  else row.visible_lateral_root_count,
                                  hidden_lateral_root_count=None if LATERAL_ROOT_COUNT in excluded
                                  else row.hidden_lateral_root_count)
                    record.update({f'estimated_{metric}': None if metric in excluded else value
                                   for metric, value in self._crossing_values(row, selected).items()})
                    if filling:
                        filled = self._unmeasured_values(row, fills.get((row.frame_idx, row.seed_id), {}), selected)
                        record.update({f'night_filled_{metric}': None if metric in excluded else value
                                       for metric, value in filled.items()})
                records.append(record)
        return records

    def export(self):
        if self.app._system_job is not None:
            return
        self.time_changed()
        valid = {pid: result for pid, result in self.results.items() if self.current(pid)}
        # Only the time references the plates use; with plates on different ones, every plate is saved under each.
        chosen = {self._time_settings(pid)[0] for pid in valid}
        aligned = {}
        for mode, suffix in ((SELECTED_FRAME, 'since_selected_frame'), (GERMINATION, 'since_germination')):
            if mode in chosen:
                records = [r for r in self.records(mode) if mode == SELECTED_FRAME
                           or r['hours_from_reference'] is not None]
                if records:
                    aligned[mode] = suffix, records
        self.unsaved = False
        if not aligned:
            return
        self.status.set('')
        self.group_editor.pending.pack_forget()
        app = self.app
        snapshot = app._collect_session_data()
        debug = self.save_masks.get()
        scale = app.px_per_cm
        plates = {pid: (app.experiment.plates[pid].frames, app._analysis_drift(pid), result['overlays'])
                  for pid, result in valid.items()}
        slug = 'shoot' if self.is_shoot else 'root'

        raw_rows = [row for result in valid.values() for row in result['rows']] if debug else []

        def write(out, report):
            # One step for the session, one per metric and time reference, and one per frame of the optional
            # masks, which take far longer than the rest.
            total = (1 + len(self.metrics) * len(aligned)
                     + (growth_debug_steps(raw_rows, plates) if debug else 0))
            done = 0

            def tick():
                nonlocal done
                done += 1
                report(min(done, total), total)

            app._write_session(out/PARAMETERS/'session.json', snapshot)
            tick()
            for mode, (suffix, records) in aligned.items():
                self._write_aligned_results(out, slug, mode, suffix, records, tick)
            if debug:
                _write_debug_bundle(out/PARAMETERS/f'{slug}_masks.zip', raw_rows, plates, app._analysis_image,
                                    scale, tick)

        fingerprints = {pid: app._fingerprint({mode: [r for r in records if r['plate_id'] == pid]
                                               for mode, (_, records) in aligned.items()})
                        for pid in valid}
        settings = {**app._assay_settings(self.name), 'px_per_cm': scale, 'masks_saved': debug}
        app._save_assay_snapshot(self.name, write, fingerprints, progress=True, settings=settings)

    @white_chart_exports()
    def _write_aligned_results(self, out, slug, mode, suffix, records, tick=None):
        """Write one time reference's CSVs and charts into its own folder of the save (see TIME_FOLDERS)."""
        out = out / TIME_FOLDERS[suffix]
        out.mkdir(exist_ok=True)
        groups = {r['group'] for r in records}
        total_cohorts = {}
        for row in records:
            total_cohorts.setdefault(row['total_components'], []).append(row)
        self.app._write_rows(out/f'{slug}_measurements_{suffix}.csv', _named_groups(records))
        all_curves, all_endpoints = [], []
        rate_curves, rate_endpoints = [], []
        for metric, label in self.metrics.items():
            rate = growth_rate(metric, label)
            # Totals summed from different root parts are kept apart.
            cohorts = sorted(total_cohorts.items()) if metric == self.total_metric else [('', records)]
            # Charts go in a folder per measurement, named as the views are: Curve chart for all groups, …
            charts = out / file_name(metric_name(label))
            charts.mkdir(exist_ok=True)
            for index, (scope, cohort) in enumerate(cohorts, 1):
                selection = f' (selection {index})' if len(cohorts) > 1 else ''
                # Group means and statistics include filled nights (when filling is on); seedling charts
                # draw them dashed beside the measured values. With conditions, each gets its own panel.
                chart = _by_condition(lambda part: assay_chart(
                    assay_tracks(part, metric, night_fills=True), label, mode, groups=groups, scope=scope,
                    metric=metric, nights=_chart_nights(part)), cohort)
                chart.savefig(charts/f'{CURVE_CHART_VIEW} for all groups{selection}.png')
                for group in sorted({r['group'] for r in cohort}):
                    chart = _by_condition(lambda part: assay_chart(
                        assay_tracks(part, metric), label, mode, groups=groups, scope=scope, metric=metric,
                        estimates=assay_crossing_estimates(part, metric), fills=assay_night_fills(part, metric),
                        group=group, mean=assay_tracks(part, metric, night_fills=True),
                        nights=_chart_nights(part)),
                        [r for r in cohort if r['group'] == group])
                    chart.savefig(charts/f'{CURVE_CHART_VIEW} for group {file_name(group)}{selection}.png')
                if rate:
                    # Growth-rate charts beside the size charts: Growth rate curve chart for all groups, …
                    for kind in (CURVE_CHART_VIEW, BAR_CHART_VIEW):
                        chart = _by_condition(lambda part: _rate_chart(
                            kind, part, assay_tracks(part, metric, night_fills=True), metric, rate, mode, groups,
                            scope), cohort, share_x=kind != BAR_CHART_VIEW)
                        chart.savefig(charts/f'Growth rate {kind.lower()} for all groups{selection}.png')
                    for group in sorted({r['group'] for r in cohort}):
                        chart = _by_condition(lambda part: _rate_chart(
                            CURVE_CHART_VIEW, part, assay_tracks(part, metric, night_fills=True), metric, rate,
                            mode, groups, scope, group=group), [r for r in cohort if r['group'] == group])
                        chart.savefig(charts/f'Growth rate {CURVE_CHART_VIEW.lower()} for group '
                                             f'{file_name(group)}{selection}.png')
                # Groups are compared within each condition.
                endpoints = []
                for condition, part in _condition_parts(cohort):
                    within = {} if condition is None else {'condition': condition}
                    tracks = assay_tracks(part, metric, night_fills=True)
                    part_groups = {r['group'] for r in part}
                    curves, ends = assay_statistics(tracks, metric, part_groups)
                    all_curves.extend({**within, **row, 'total_components': scope} for row in curves)
                    endpoints.extend({**within, **row} for row in ends)
                    if rate:
                        curves, ends = assay_rate_statistics(tracks, rate, part_groups)
                        rate_curves.extend({**within, **row, 'total_components': scope} for row in curves)
                        rate_endpoints.extend({**within, **row, 'total_components': scope} for row in ends)
                all_endpoints.extend(dict(row, total_components=scope) for row in endpoints)
                if endpoints:
                    chart = _by_condition(lambda rows: endpoint_figure(
                        rows, metric, 'hours_from_reference', self.metrics, f'Hours {mode.lower()}', sorted(groups),
                        scope=scope), endpoints, share_x=False)
                    chart.savefig(charts/f'{BAR_CHART_VIEW} for all groups{selection}.png')
            if tick is not None:
                tick()
        if LATERAL_ROOT_COUNT in self.metrics:
            for row in all_curves:
                row.setdefault('total_lateral_roots', None)
        for rows, name in ((all_curves, 'curve_statistics'), (all_endpoints, 'endpoint_statistics'),
                           (rate_curves, 'growth_rate_curve_statistics'),
                           (rate_endpoints, 'growth_rate_interval_statistics')):
            if rows:
                self.app._write_rows(out/f'{slug}_{name}_{suffix}.csv', _named_groups(rows))


def _condition_parts(records):
    """[(condition, its records)] when the records carry conditions, else [(None, records)]."""
    if not records or 'condition' not in records[0]:
        return [(None, records)]
    return [(condition, [r for r in records if r['condition'] == condition])
            for condition in sorted({r['condition'] for r in records})]


def _by_condition(draw, records, *, share_x=True):
    """The chart draw(records) makes; with conditions in the records, one panel of it per condition."""
    parts = dict(_condition_parts(records))
    if None in parts:
        return draw(records)
    return condition_panels(parts, lambda condition: draw(parts[condition]), share_x=share_x)


def _rate_chart(kind, data, tracks, metric, rate, mode, groups, scope='', place='', group=None):
    """The growth-rate chart of metric: its curve chart (the seedlings of group, if given) or its bar chart of
    24-hour intervals. rate is from growth_rate; tracks are the metric's values with filled nights, which group
    means and statistics use. Seedling lines leave filled nights and crossing estimates out."""
    key, label, factor = rate
    if kind == BAR_CHART_VIEW:
        return endpoint_figure(assay_endpoints(tracks, key, sorted(groups), rate), key, 'hours_from_reference',
                               {key: label}, f'Hours {mode.lower()}', sorted(groups),
                               scope=' · '.join(filter(None, (scope, place))), interval=RATE_INTERVAL_H,
                               points=assay_endpoint_values(tracks, metric, rate) if group else None)
    if group is not None:
        return assay_chart(rate_tracks(assay_tracks(data, metric), factor), label, mode, groups, scope, metric=key,
                           group=group, on=place, identities=track_identities(data), mean=rate_tracks(tracks, factor),
                           nights=_chart_nights(data), rate=True)
    return assay_chart(rate_tracks(tracks, factor), label, mode, groups, scope, metric=key, on=place,
                       nights=_chart_nights(data), rate=True)


def _chart_nights(records):
    """Night spans to shade on a curve chart.

    Since germination each seedling has its own time zero, so only the hours when all of them were in
    the dark are shaded (see night_spans).
    """
    return night_spans((r['hours_from_reference'], r.get('mode')) for r in records)


def _named_groups(rows):
    """rows for a CSV, with the group column called group_name as in the germination files."""
    return [{('group_name' if key == 'group' else key): value for key, value in row.items()} for row in rows]
