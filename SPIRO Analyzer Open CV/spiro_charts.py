"""Charts and group statistics for the two SPIRO assays."""

import re
from collections import defaultdict
from contextlib import contextmanager
from contextvars import ContextVar
from itertools import combinations
from string import ascii_lowercase

import numpy as np
from matplotlib import colormaps
from matplotlib.collections import Collection
from matplotlib.colors import to_hex, to_rgba
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.text import Text
from scipy.stats import t, tukey_hsd

from spiro_growth import SHOOT_COLOUR_METRICS


# Soft colours that stay calm on the dark backgrounds; number 9 is a neutral grey.
COLORS = ('#f0a9a1', '#8cc5f0', '#a4cb95', '#e2b482', '#ccb0e9',
          '#7ed0be', '#eba7be', '#c6c180', '#bebebe', '#7dcbe4')
# The same colours, deeper, for charts saved with a white background, where pale colours wash out.
PRINT_COLORS = ('#ee6960', '#55a7e1', '#79c754', '#efa343', '#b48adb',
                '#27bba3', '#ed7da8', '#cdc669', '#8f8f8f', '#71bad2')
_DEEPER = dict(zip(COLORS, PRINT_COLORS))
# Dark charts sit on a card, like the controls card of the SPIRO imager.
CHART_BG = '#2a2a2a'
CHART_AXES = '#303030'
CHART_LEGEND = '#3a3a3a'
CHART_EDGE = '#555555'
GROWTH_METRICS = {
    'root_length_cm': 'Primary root length (cm)',
    'lateral_root_length_cm': 'Lateral root length (cm)',
    'adventitious_root_length_cm': 'Adventitious root length (cm)',
    'total_root_length_cm': 'Total root length (cm)',
    'shoot_area_um2': 'Shoot area (µm²)',
}
LATERAL_ROOT_COUNT = 'lateral_root_count'
NO_CONDITION = 'No condition'
_WHITE_EXPORT = ContextVar('white_chart_export', default=False)
# The panel a chart draws into while condition_panels() builds a figure of several.
_PANEL = ContextVar('chart_panel', default=None)


def group_colors(names):
    return {name: COLORS[i % len(COLORS)] for i, name in enumerate(sorted(set(names)))}


def file_name(text):
    """text made safe as a file name on every system; a slash becomes a dash ('Green/red' -> 'Green-red')."""
    text = re.sub(r'[/\\]', '-', str(text))
    return re.sub(r'[<>:"|?*\x00-\x1f]', '_', text).strip(' .') or '_'


@contextmanager
def white_chart_exports():
    """Use a white chart theme in the current export worker only."""
    token = _WHITE_EXPORT.set(True)
    try:
        yield
    finally:
        _WHITE_EXPORT.reset(token)


def _chart_foreground():
    return '#222222' if _WHITE_EXPORT.get() else '#eeeeee'


def add_hover(ax, x, y, labels, *, boxes=False):
    """Attach labels that the GUI shows when the pointer is over chart data.

    Points are (x, y) pairs. With boxes=True, x and y hold (start, end) pairs
    and each label covers that data rectangle, such as a bar.
    """
    if _WHITE_EXPORT.get():
        return
    labels = list(labels)
    if labels:
        xy = np.column_stack((np.ravel(np.asarray(x, float)), np.ravel(np.asarray(y, float))))
        ax.figure.__dict__.setdefault('spiro_hover', []).append((ax, xy, labels, boxes))


def value_text(value):
    return f'{value:.4g}'


def _deeper(color):
    """color with a soft palette colour swapped for its deeper print version, keeping its transparency."""
    rgba = to_rgba(color)
    deeper = _DEEPER.get(to_hex(rgba))
    return to_rgba(deeper, rgba[3]) if deeper else color


class _PrintFigure(Figure):
    """A white-background figure that draws the palette in its deeper colours when saved."""

    def savefig(self, *args, **kwargs):
        for artist in self.findobj():
            if isinstance(artist, Line2D):
                pairs = [(artist.get_color, artist.set_color),
                         (artist.get_markerfacecolor, artist.set_markerfacecolor),
                         (artist.get_markeredgecolor, artist.set_markeredgecolor)]
            elif isinstance(artist, (Patch, Collection)):
                pairs = [(artist.get_facecolor, artist.set_facecolor), (artist.get_edgecolor, artist.set_edgecolor)]
            elif isinstance(artist, Text):
                pairs = [(artist.get_color, artist.set_color)]
            else:
                continue
            for get, put in pairs:
                color = get()
                if isinstance(artist, Collection):
                    if any(to_hex(c) in _DEEPER for c in color):
                        put([_deeper(c) for c in color])
                elif not (isinstance(color, str) and color in ('none', 'auto')) and _deeper(color) is not color:
                    put(_deeper(color))
        return super().savefig(*args, **kwargs)


def _new_figure(size):
    white = _WHITE_EXPORT.get()
    return (_PrintFigure if white else Figure)(figsize=size, dpi=110, facecolor='white' if white else CHART_BG,
                                               constrained_layout=True)


def _figure(title, ylabel, xlabel):
    white = _WHITE_EXPORT.get()
    foreground = _chart_foreground()
    ax = _PANEL.get()
    if ax is None:
        fig = _new_figure((10.5, 6))
        ax = fig.subplots()
    else:
        fig = ax.figure
    ax.set_facecolor('white' if white else CHART_AXES)
    ax.set(title=title, xlabel=xlabel, ylabel=ylabel)
    ax.tick_params(colors=foreground)
    for label in (ax.title, ax.xaxis.label, ax.yaxis.label):
        label.set_color(foreground)
    for spine in ax.spines.values():
        spine.set_color('#b6b6b6' if white else CHART_EDGE)
    ax.set_axisbelow(True)
    ax.grid(color=foreground, alpha=0.15)
    return fig, ax


def _legend(ax, **options):
    handles, labels = ax.get_legend_handles_labels()
    if handles:
        white = _WHITE_EXPORT.get()
        legend = ax.legend(handles, labels, facecolor='white' if white else CHART_LEGEND,
                           labelcolor=_chart_foreground(), framealpha=0.95,
                           edgecolor='#b6b6b6' if white else CHART_EDGE, fontsize=9, **options)
        legend.get_title().set_color(_chart_foreground())
        return legend


# Nights are darker than day on the dark chart, and light grey on white exports.
NIGHT_SHADE = dict(color='#000000', alpha=.35, linewidth=0, zorder=0)
NIGHT_SHADE_PRINT = dict(color='#8c8c8c', alpha=.16, linewidth=0, zorder=0)
NIGHT_BIN_H = .25
NIGHT_LABEL = 'Night'


def night_spans(samples):
    """(start, end) hours of the nights, from (hour, 'day' or 'night') samples of one time axis.

    Samples within the same quarter hour count as one moment, so plates imaged seconds apart and
    seedlings timed from their own germination line up. A moment is night only when every sample there
    is a night frame: on a since-germination axis, only where all the seedlings shown were in the dark.
    Each span reaches halfway to the neighbouring day moments.
    """
    modes = {}
    for hour, mode in samples:
        if hour is not None and np.isfinite(hour):
            modes.setdefault(round(float(hour) / NIGHT_BIN_H) * NIGHT_BIN_H, set()).add(mode)
    hours = sorted(modes)
    night = [modes[h] == {'night'} for h in hours]
    spans, start = [], None
    for i, hour in enumerate(hours):
        if night[i] and start is None:
            start = (hours[i - 1] + hour) / 2 if i else hour
        if start is not None and (i + 1 == len(hours) or not night[i + 1]):
            spans.append((start, (hour + hours[i + 1]) / 2 if i + 1 < len(hours) else hour))
            start = None
    return spans


def night_patch():
    """The legend entry for the shaded nights, for legends built from their own handles."""
    shade = NIGHT_SHADE_PRINT if _WHITE_EXPORT.get() else NIGHT_SHADE
    return Patch(facecolor=shade['color'], alpha=shade['alpha'], edgecolor='none', label=NIGHT_LABEL)


def shade_nights(ax, spans):
    """Shade the nights; the first band carries the legend entry, so legends drawn from the plot list it."""
    shade = NIGHT_SHADE_PRINT if _WHITE_EXPORT.get() else NIGHT_SHADE
    for index, (start, end) in enumerate(spans):
        ax.axvspan(start, end, label=None if index else NIGHT_LABEL, **shade)


def condition_name(condition):
    return condition or NO_CONDITION


def condition_panels(conditions, draw, *, share_x=True):
    """One figure with a panel per condition, sharing the value axis so the conditions compare at a glance.

    draw(condition) draws that condition's chart as it would on its own; the chart titles become the figure
    title, each panel is titled with its condition and the panels' legends merge into one below them.
    """
    conditions = list(conditions)
    columns = min(2, len(conditions))
    rows = -(-len(conditions) // columns)
    fig = _new_figure((10.5 if columns == 1 else 15, 6 if rows == 1 else 1.6 + 4.4 * rows))
    axes = list(fig.subplots(rows, columns, squeeze=False, sharex=share_x, sharey=True).ravel())
    for spare in axes[len(conditions):]:
        spare.set_visible(False)
    axes = axes[:len(conditions)]
    foreground = _chart_foreground()
    titles, limits = [], []
    for condition, ax in zip(conditions, axes):
        # Shared limits that an earlier panel fixed would otherwise clip this one.
        ax.set_autoscale_on(True)
        token = _PANEL.set(ax)
        try:
            drawn = draw(condition)
        finally:
            _PANEL.reset(token)
        if drawn is None:
            _figure('', '', '')
            ax.text(.5, .5, 'No usable data', transform=ax.transAxes, ha='center', color=foreground)
        titles.append(ax.get_title())
        # A panel fixes its limits from the data drawn so far; the union below covers every panel.
        limits.append((ax.get_xlim(), ax.get_ylim()))
        ax.set_title(condition_name(condition), color=foreground, fontweight='bold')
    if any(drawn_axis.has_data() for drawn_axis in axes):
        lows, highs = zip(*(y for _, y in limits))
        axes[0].set_ylim(min(lows), max(highs))
        if share_x:
            lows, highs = zip(*(x for x, _ in limits))
            axes[0].set_xlim(min(lows), max(highs))
    fig.suptitle(next((title for title in titles if title), ''), color=foreground)
    handles, legend_title = {}, None
    for index, ax in enumerate(axes):
        legend = ax.get_legend()
        if legend is not None:
            legend_title = legend_title or legend.get_title().get_text()
            legend.remove()
        for handle, label in zip(*ax.get_legend_handles_labels()):
            handles.setdefault(label, handle)
        if index < len(axes) - columns and share_x:
            ax.set_xlabel('')
        elif share_x:
            # The lowest panel of its column, also above an empty place, keeps its time axis.
            ax.xaxis.set_tick_params(labelbottom=True)
        if index % columns:
            ax.set_ylabel('')
    # The panels drew the chart at its single size; set the size for all of them again.
    fig.set_size_inches(10.5 if columns == 1 else 15, 6 if rows == 1 else 1.6 + 4.4 * rows)
    if handles:
        white = _WHITE_EXPORT.get()
        legend = fig.legend(handles.values(), handles.keys(), loc='outside lower center', title=legend_title or None,
                            ncol=min(6, len(handles)), facecolor='white' if white else CHART_LEGEND,
                            labelcolor=foreground, framealpha=0.95, edgecolor='#b6b6b6' if white else CHART_EDGE,
                            fontsize=9)
        legend.get_title().set_color(foreground)
    return fig


def germination_events(seeds_by_plate, germination, measurements, plate_id=None):
    """Per group, (first usable hour, germination or last usable hour, germinated) of every tracked seed."""
    return _germination_events(seeds_by_plate, germination, measurements, plate_id)[0]


def germination_curves(seeds_by_plate, germination, measurements, plate_id=None):
    """Observed germination (%) by group, censored at each seed's last usable frame.

    Returns {group: (x, y, seeds_at)} for a post-step curve; seeds_at lists the seeds
    behind each rise in the curve by its time.
    """
    events, seeds_at = _germination_events(seeds_by_plate, germination, measurements, plate_id)
    curves = {}
    for group, series in sorted(events.items()):
        survival = 1.0
        x, y = [min(start for start, _, _ in series)], [0.0]
        for time in sorted({end for _, end, detected in series if detected}):
            at_risk = sum(start <= time <= end for start, end, _ in series)
            detected = sum(end == time and happened for _, end, happened in series)
            survival *= 1 - detected / at_risk
            x.append(time)
            y.append(100 * (1 - survival))
        x.append(max(end for _, end, _ in series))
        y.append(y[-1])
        curves[group] = x, y, seeds_at[group]
    return curves


def _germination_events(seeds_by_plate, germination, measurements, plate_id):
    events = defaultdict(list)
    seeds_at = defaultdict(lambda: defaultdict(list))
    for pid, seeds in seeds_by_plate.items():
        if plate_id is not None and pid != plate_id:
            continue
        for seed in seeds:
            if seed.get('excluded'):        # left out of the analysis in the seed table
                continue
            sid = seed['id']
            result = germination.get(pid, {}).get(sid)
            series = measurements.get(pid, {}).get(sid, [])
            usable = [m for m in series if not m.excluded]
            if result is None or not usable:
                continue
            start = usable[0].elapsed_h
            observed = result.t_reported_h if result.germinated else None
            group = seed.get('genotype') or 'Unassigned'
            events[group].append(
                (start, usable[-1].elapsed_h if observed is None else observed, observed is not None))
            if observed is not None:
                frame = result.frame_reported
                seeds_at[group][observed].append(
                    ('' if plate_id else f'{pid} · ') + f'{group} · seed {seed.get("group_num", sid)}'
                    + (f' · frame {frame + 1}' if frame is not None else ''))
    return events, seeds_at


def _time_to(start, end, germinated, picks, of_germinated=True):
    """Hours until each row of seed indices in picks reaches half germination; nan where it never does.

    The curve is the Kaplan–Meier one of germination_curves: seeds enter at start and leave at end,
    germinated or censored. With of_germinated (Coolbear T50) half means half of the curve's final level,
    that is half of the seeds that germinate; otherwise half of all seeds.
    """
    grid = np.unique(np.concatenate([start, end]))
    rounds, size = picks.shape
    rows = np.repeat(np.arange(rounds), size)
    entering, leaving, events = (np.zeros((rounds, len(grid))) for _ in range(3))
    first, last = np.searchsorted(grid, start)[picks].ravel(), np.searchsorted(grid, end)[picks].ravel()
    happened = germinated[picks].ravel()
    np.add.at(entering, (rows, first), 1)
    np.add.at(leaving, (rows, last), 1)
    np.add.at(events, (rows[happened], last[happened]), 1)
    at_risk = np.cumsum(entering, axis=1) - (np.cumsum(leaving, axis=1) - leaving)
    hazard = np.divide(events, at_risk, out=np.zeros_like(events), where=at_risk > 0)
    percent = 100 * (1 - np.cumprod(1 - hazard, axis=1))
    final = percent[:, -1:]
    target = final / 2 if of_germinated else np.full_like(final, 50.0)
    reached = (percent >= target - 1e-9) & (final > 0)
    return np.where(reached.any(axis=1), grid[reached.argmax(axis=1)], np.nan)


def _holm(pvalues):
    """Holm-adjusted p-values, in the given order."""
    order = np.argsort(pvalues)
    adjusted, running = np.empty(len(pvalues)), 0.0
    for rank, index in enumerate(order):
        running = max(running, min(1.0, (len(pvalues) - rank) * pvalues[index]))
        adjusted[index] = running
    return adjusted


def germination_t50_table(events, rounds=2000, seed=0):
    """One row per group: seed counts, final germination, Coolbear T50 with a bootstrap 95% CI, and T50 comparisons.

    T50 (Coolbear et al. 1984) is the time to half of the seeds that germinate, read from the Kaplan–Meier
    curve, so it measures speed apart from how many seeds germinate. Every pair of groups is compared with a
    two-sided bootstrap test of the T50 difference (seeds resampled within each group, Holm-adjusted across
    pairs); groups sharing a letter do not differ at alpha = 0.05. Groups without germination are not compared.
    The time to 50% of all seeds is given too, for comparison with studies that use it.
    """
    rng = np.random.default_rng(seed)
    estimates, boots, rows = {}, {}, []
    for group in sorted(events):
        start, end, germinated = (np.asarray(values) for values in zip(*events[group]))
        start, end, germinated = start.astype(float), end.astype(float), germinated.astype(bool)
        size, count = len(start), int(germinated.sum())
        everyone = np.arange(size)[None]
        estimates[group] = _time_to(start, end, germinated, everyone)[0]
        boots[group] = _time_to(start, end, germinated, rng.integers(0, size, (rounds, size)))
        # Resamples without a germinated seed have no T50 and are left out.
        usable = boots[group][np.isfinite(boots[group])]
        low, high = (np.quantile(usable, (.025, .975), method='inverted_cdf') if usable.size
                     else (np.nan, np.nan))
        rows.append({'group_name': group, 'seeds_analyzed': size, 'germinated': count,
                     'ungerminated': size - count, 'final_germination_pct': round(100 * count / size, 1),
                     't50_h': _hours(estimates[group]), 't50_95ci_low_h': _hours(low),
                     't50_95ci_high_h': _hours(high),
                     'time_to_50pct_of_all_seeds_h': _hours(
                         _time_to(start, end, germinated, everyone, of_germinated=False)[0], 'not reached')})
    compared = sorted(group for group in estimates if np.isfinite(estimates[group]))
    pairs = list(combinations(compared, 2))
    raw = []
    for a, b in pairs:
        difference = boots[a] - boots[b]
        difference = difference[np.isfinite(difference)]
        later, earlier = np.sum(difference > 0), np.sum(difference < 0)
        ties = difference.size - later - earlier
        raw.append(min(1.0, 2 * (min(later, earlier) + ties / 2 + 1) / (difference.size + 1)))
    adjusted = dict(zip(pairs, _holm(np.asarray(raw)))) if pairs else {}
    # Letters follow T50, so the earliest group gets 'a'.
    ranked = sorted(compared, key=lambda group: (estimates[group], group))
    letters = _compact_letters(ranked, [pair for pair, p in adjusted.items() if p < .05]) if pairs else {}
    for row in rows:
        group = row['group_name']
        row['significance_letters'] = letters.get(group, '')
        for other in sorted(events):
            p = adjusted.get((group, other), adjusted.get((other, group)))
            row[f'p_vs_{other}'] = '' if p is None else round(float(p), 4)
    return rows


def _hours(value, missing='no germination'):
    return round(float(value), 2) if np.isfinite(value) else missing


def seeds_in_condition(seeds_by_plate, condition):
    """seeds_by_plate limited to the seeds whose group has this condition (seeds carry it as 'condition')."""
    return {pid: [seed for seed in seeds if seed.get('condition', '') == condition]
            for pid, seeds in seeds_by_plate.items()}


def germination_figure(seeds_by_plate, germination, measurements, plate_id=None, group=None, colors=None):
    """Plot observed germination probability with censoring at each seed's last usable frame.

    plate_id limits it to one plate, group to one group (on every plate). colors (group -> colour) keeps
    the colours of panels drawn from parts of the seeds alike.
    """
    curves = germination_curves(seeds_by_plate, germination, measurements, plate_id)
    if group is not None:
        curves = {name: curve for name, curve in curves.items() if name == group}
    if not curves:
        return None

    if group is not None:
        title = f'Germination for {group}'
    else:
        title = f'Germination on {plate_id}' if plate_id else 'Germination for all groups'
    fig, ax = _figure(title, 'Germinated (%)', 'Elapsed time (h)')
    shade_nights(ax, night_spans((m.elapsed_h, m.mode)
                                 for pid, series in measurements.items() if plate_id is None or pid == plate_id
                                 for seed_series in series.values() for m in seed_series))
    palette = colors or group_colors(seed.get('genotype') or 'Unassigned'
                                     for seeds in seeds_by_plate.values() for seed in seeds)
    first = min(x[0] for x, _, _ in curves.values())
    last = max(x[-1] for x, _, _ in curves.values())
    for group, (x, y, seeds_at) in curves.items():
        ax.step(x, y, where='post', label=group, color=palette[group], linewidth=2)
        # Each rise in the curve lists the seeds that germinated at that time.
        rises, labels = [], []
        for i in range(1, len(x) - 1):
            names = seeds_at[x[i]]
            shown = names[:8] + ([f'… and {len(names) - 8} more'] if len(names) > 8 else [])
            rises.append(i)
            labels.append('\n'.join([f'{group} · {x[i]:.1f} h · {y[i]:.0f}% germinated', *shown]))
        add_hover(ax, [(x[i], x[i]) for i in rises], [(y[i - 1], y[i]) for i in rises], labels, boxes=True)
    ax.set(xlim=(first, max(first + 0.01, last)), ylim=(-2, 102))
    _legend(ax)
    return fig


def _growth_measurement_excluded(row, metric):
    return metric in str(row.get('excluded_metrics', '')).split(',')


class _DaylightTracks(dict):
    """Keep the image schedule alongside the ratios for endpoint sampling."""

    def __init__(self, tracks, nights):
        super().__init__(tracks)
        self.nights = nights
        self.days = {key: times[~np.isin(times, list(nights[key]))]
                     for key, (times, _, _) in tracks.items() if key in nights}

    def endpoint_hour(self, key, hour):
        times = self[key][0]
        if key in self.nights and times[0] <= hour <= times[-1]:
            if _nearest_time(times, hour) in self.nights[key]:
                return _nearest_time(self.days[key], hour)
        return hour


def _nearest_time(times, hour):
    i = times.searchsorted(hour)
    return min(times[max(0, i - 1):i + 1], key=lambda time: abs(time - hour), default=None)


def _seed_series(items, value, time, key, *, excluded=None, keep_missing=False, daylight_only=False):
    """Per-seed sorted (time, value) arrays and the largest gap that may be interpolated."""
    tracks = defaultdict(list)
    timelines = defaultdict(set)
    barriers = defaultdict(set)
    nights = defaultdict(set) if daylight_only else None
    keep_missing = keep_missing or daylight_only
    for item in items:
        seed = key(item)
        moment = time(item)
        timelines[seed].add(moment)
        night = daylight_only and item.get('mode') == 'night'
        if night:
            nights[seed].add(moment)
        if night or (excluded is not None and excluded(item)):
            barriers[seed].add(moment)
        else:
            measured = value(item)
            if measured is not None:
                tracks[seed].append((moment, measured))
            elif keep_missing:
                barriers[seed].add(moment)
    output = {}
    for seed, series in tracks.items():
        times = np.asarray(sorted(timelines[seed]))
        steps = np.diff(times)
        gap = min(6.0, 2.5 * np.median(steps)) if steps.size else 0
        # If timestamps are tied, use the last measurement at that time.
        measured = {moment: value for moment, value in series if moment not in barriers[seed]}
        if measured:
            # NaN separates measurements on either side of a manual exclusion.
            first, last = min(measured), max(measured)
            measured.update((moment, np.nan) for moment in barriers[seed] if keep_missing or first < moment < last)
            xy = np.asarray(sorted(measured.items()))
            output[seed] = (xy[:, 0], xy[:, 1], gap)
    return _DaylightTracks(output, nights) if daylight_only else output


def _sample(times, values, gap, target, *, discrete=False):
    i = int(np.searchsorted(times, target))
    if discrete:
        # Use the nearest recorded frame within half the typical frame interval
        # and half-hour grid bin. A missing nearest frame stays missing.
        nearest = min(range(max(0, i - 1), min(len(times), i + 1)),
                      key=lambda j: abs(times[j] - target), default=None)
        tolerance = max(1 / 3600, min(.5, gap / 5))
        if nearest is not None and abs(times[nearest] - target) <= tolerance and np.isfinite(values[nearest]):
            return float(values[nearest])
        return None
    for j in (i, i - 1):
        if 0 <= j < len(times) and abs(times[j] - target) <= 1 / 3600:
            return float(values[j]) if np.isfinite(values[j]) else None
    if 0 < i < len(times) and times[i] - times[i - 1] <= gap and np.isfinite(values[i-1:i+1]).all():
        return float(np.interp(target, times, values))
    return None


def _group_samples(tracks, group, time, *, discrete=False):
    values = [_sample(x, y, gap, time, discrete=discrete) for (_, name, _), (x, y, gap) in tracks.items()
              if name == group]
    return np.asarray([value for value in values if value is not None])


def _endpoint_observations(tracks, hour, *, discrete=False):
    for key, (times, values, gap) in tracks.items():
        sample_hour = tracks.endpoint_hour(key, hour) if isinstance(tracks, _DaylightTracks) else hour
        if sample_hour is not None:
            value = _sample(times, values, gap, sample_hour, discrete=discrete)
            if value is not None:
                yield key, value


def _change_grid(tracks, *, discrete=False):
    """Align growth to the time reference at 0 h."""
    first = min(x[0] for x, _, _ in tracks.values())
    last = max(x[-1] for x, _, _ in tracks.values())
    if discrete:
        gaps = [gap for _, _, gap in tracks.values() if gap > 0]
        if not gaps:
            return np.unique([hour for x, _, _ in tracks.values() for hour in x])
        interval = min(1.0, max(1 / 3600, round(np.median(gaps) / 2.5 * 3600) / 3600))
        step = interval * max(1, int(np.ceil((last - first) / (500 * interval))))
        return step * np.arange(min(0, round(first / step)), round(last / step) + 1)
    step = max(1, int(np.ceil((last - first) / 500)))
    start = -step * np.floor(max(0.0, -first) / step)
    return np.arange(start, last + 1e-6, step)


def _group_curve(tracks, group, grid, floor=0.0, *, discrete=False):
    samples = [_group_samples(tracks, group, hour, discrete=discrete) for hour in grid]
    count = np.array([len(values) for values in samples])
    mean = np.array([values.mean() if len(values) else np.nan for values in samples])
    spread = np.array([values.std(ddof=1) / np.sqrt(len(values)) if len(values) >= 2 else np.nan
                       for values in samples])
    half_width = t.ppf(.975, count - 1) * spread
    lower = mean - half_width
    return count, mean, lower if floor is None else np.maximum(floor, lower), mean + half_width


def _group_curve_records(tracks, metric, groups):
    if not tracks:
        return []
    discrete = metric == LATERAL_ROOT_COUNT
    grid = _change_grid(tracks, discrete=discrete)
    records = []
    for group in groups:
        count, mean, lower, upper = _group_curve(tracks, group, grid, discrete=discrete)
        for hour, n, avg, lo, hi in zip(grid, count, mean, lower, upper):
            record = dict(metric=metric, group=group, hours_from_reference=float(hour), n=int(n),
                          mean=float(avg) if n else None, ci95_lower=float(lo) if n >= 2 else None,
                          ci95_upper=float(hi) if n >= 2 else None)
            if discrete:
                record['total_lateral_roots'] = round(n * avg) if n else None
            records.append(record)
    return records


def _compact_letters(names, rejected):
    """Insert and absorb letters so every nonsignificant pair shares a letter."""
    columns = [frozenset(names)]
    for a, b in rejected:
        split = set()
        for column in columns:
            if a in column and b in column:
                split.update((column - {a}, column - {b}))
            else:
                split.add(column)
        columns = [column for column in split if not any(column < other for other in split)]
    order = {name: i for i, name in enumerate(names)}
    columns.sort(key=lambda col: tuple(sorted(order[name] for name in col)))

    def label(index):
        prefix, remainder = divmod(index, len(ascii_lowercase))
        return (label(prefix - 1) if prefix else '') + ascii_lowercase[remainder]

    return {name: ' '.join(label(i) for i, column in enumerate(columns) if name in column)
            for name in names}


def tukey_letters(samples):
    """Compare groups with at least two observations using Tukey HSD at alpha = 0.05."""
    testable = [group for group, values in samples.items() if len(values) >= 2]
    if len(testable) < 2 or not any(np.var(samples[group]) > 0 for group in testable):
        return {}
    pvalues = tukey_hsd(*(samples[group] for group in testable)).pvalue
    pairs = list(combinations(range(len(testable)), 2))
    if not all(np.isfinite(pvalues[i, j]) for i, j in pairs):
        return {}
    return _compact_letters(testable, [(testable[i], testable[j]) for i, j in pairs if pvalues[i, j] < .05])


def _endpoint_hours(tracks, *, discrete=False):
    """Candidate 24-hour endpoints after the time reference."""
    last = max((x[-1] for x, _, _ in tracks.values()), default=0)
    margin = .5 if discrete else 1 / 3600
    return range(24, int(last + margin) + 1, 24)




def endpoint_figure(stats, metric, time_key='hours_since_germination', labels=GROWTH_METRICS,
                    time_label='Hours since germination', order=None, *, unit='seedlings', scope='', points=None,
                    interval=None):
    """Bars of the group means ± SD at each endpoint; points ((group, hour) -> values) adds a dot per seedling.
    interval (hours): each bar is the interval of that length ending at its endpoint, as growth rates are."""
    within = f'each {interval:g}-hour interval' if interval else 'each time point'
    title = f'{labels[metric]} · Mean ± SD of {unit}\nTukey HSD within {within} (α = 0.05)'
    if metric in SHOOT_COLOUR_METRICS:
        title += '\nNight endpoints use the closest daylight frame'
    if scope:
        title += f'\n{scope}'
    fig, ax = _figure(title, labels[metric], 'Test group')
    lookup = {(r['group'], r[time_key]): r for r in stats if r['metric'] == metric and r['n']}
    present = {group for group, _ in lookup}
    groups = [group for group in order if group in present] if order is not None else sorted(present)
    hours = sorted({hour for group, hour in lookup if group in groups})
    fig.set_size_inches(max(10.5, min(22, 2.5 + .32 * len(groups) * len(hours))), 6)
    palette = colormaps['Blues'](np.linspace(.40, .84, len(hours)))
    spacing = 0.84 / max(1, len(hours))
    foreground = _chart_foreground()
    for index, (hour, color) in enumerate(zip(hours, palette)):
        when = label = f'{hour - interval:g}–{hour:g} h' if interval else f'{hour:g} h'
        for pos, group in enumerate(groups):
            row = lookup.get((group, hour))
            if row is None:
                continue
            x = pos + (index - (len(hours) - 1) / 2) * spacing
            error = row['std_dev'] or 0
            ax.bar(x, row['mean'], width=spacing * .9, yerr=error if error else None,
                   color=color, capsize=2, label=label, error_kw=dict(ecolor=foreground, linewidth=1))
            label = None
            values = (points or {}).get((group, hour))
            if values:
                jitter = (np.random.default_rng(index * 1000 + pos).random(len(values)) - .5) * spacing * .5
                ax.scatter(x + jitter, values, s=16, color=foreground, alpha=.8, linewidths=0, zorder=3)
            spread = f' ± {value_text(error)} SD' if row['std_dev'] is not None else ''
            letters = f'\nTukey group: {row["tukey_hsd_cld"]}' if row['tukey_hsd_cld'] else ''
            add_hover(ax, [(x - spacing * .45, x + spacing * .45)], [(0, row['mean'])],
                      [f'{group} · {when}\nMean {value_text(row["mean"])}{spread} (n = {row["n"]})'
                       f'{letters}'], boxes=True)
            if row['tukey_hsd_cld']:
                below = row['mean'] < 0
                ax.annotate(row['tukey_hsd_cld'], (x, row['mean'] + (-error if below else error)),
                            xytext=(0, -5 if below else 5), textcoords='offset points', ha='center',
                            va='top' if below else 'bottom', color=foreground, fontsize=8)
    if not ax.patches:
        ax.text(.5, .5, 'No usable observations at 24-hour intervals', transform=ax.transAxes,
                ha='center', color=foreground)
    ax.set_xticks(range(len(groups)), labels=groups)
    if any(len(group) > 18 for group in groups):
        for label in ax.get_xticklabels():
            label.set_rotation(20)
            label.set_ha('right')
    ax.xaxis.grid(False)
    ax.margins(y=.20)
    if all(r['mean'] >= 0 for r in lookup.values()):
        ax.set_ylim(bottom=0)
    else:
        ax.axhline(0, color='#6a6a6a', linewidth=1)
    _legend(ax, title=time_label, ncol=min(8, max(1, len(hours))), loc='upper center', bbox_to_anchor=(.5, -.11))
    return fig
