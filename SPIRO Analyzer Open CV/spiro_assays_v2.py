"""Analysis and chart helpers for the separate SPIRO v2 growth assays."""

import re

import numpy as np
from matplotlib.ticker import MaxNLocator

from spiro_charts import (GROWTH_METRICS, LATERAL_ROOT_COUNT, _change_grid, _chart_foreground, _endpoint_hours,
                          _endpoint_observations, _figure, _group_curve, _group_curve_records, _growth_measurement_excluded,
                          _legend, _sample, _seed_series, add_hover, group_colors, shade_nights, tukey_letters,
                          value_text)
from spiro_growth import SHOOT_GREEN_RED, SHOOT_GREEN_BLUE, SHOOT_COLOUR_METRICS


ROOT_METRICS = {key: GROWTH_METRICS[key] for key in
                ('total_root_length_cm', 'root_length_cm', 'lateral_root_length_cm', 'adventitious_root_length_cm')}
ROOT_METRICS[LATERAL_ROOT_COUNT] = 'Lateral root count'
SHOOT_METRICS = {
    'shoot_area_um2': 'Total projected shoot area (µm²)',
    # Neutral names: a lower ratio can mean chlorosis, anthocyanins or senescence (see the Info tab).
    SHOOT_GREEN_RED: 'Green/red ratio',
    SHOOT_GREEN_BLUE: 'Green/blue ratio',
}
ROOT_TOTAL_COMPONENTS = {
    'root_length_cm': 'Primary roots',
    'lateral_root_length_cm': 'Lateral roots',
    'adventitious_root_length_cm': 'Adventitious roots',
}
# Mask colours: pale pastels (OKLCH lightness 0.84, chroma 0.065) that sit quietly on the dark plate
# image. The hues stay blue, amber and pink, so the root types remain distinct (OKLab ΔE ≥ 8). Laterals
# are a deeper amber, so they stand apart from the pale primary and from the white roots themselves.
ROOT_LAYERS = {'primary': ('Primary', '#a5d1f1'), 'laterals': ('Lateral', '#c8862b'),
               'adventitious': ('Adventitious', '#efb9c9')}
SHOOT_LAYERS = {'shoot': ('Shoot outline', '#efb9c9')}
GERMINATION = 'Since germination'
SELECTED_FRAME = 'Since selected frame'
# Growth rates. Curves: each seedling's slope over a sliding window, then the group mean of those slopes
# (the slope of a group mean would jump whenever a seedling joins or leaves the group). Bars: each seedling's
# growth over each 24-hour interval. Lengths in cm become mm/h, areas in µm² become mm²/h.
RATE_WINDOW_H = 6.0
# A 24-hour interval whose start is not measured starts at the seedling's first value, if it comes this soon.
RATE_LATE_START_H = 6.0
RATE_INTERVAL_H = 24
_RATE_UNITS = (('_length_cm', ' length (cm)', '_growth_rate_mm_per_h', ' growth rate (mm/h)', 10.0),
               ('_area_um2', ' area (µm²)', '_area_growth_rate_mm2_per_h', ' area growth rate (mm²/h)', 1e-6))


def growth_rate(metric, label):
    """(rate metric, its label, factor from the metric's unit per hour) for a length or area, else None:
    'root_length_cm', 'Primary root length (cm)' -> 'root_growth_rate_mm_per_h', 'Primary root growth rate
    (mm/h)', 10."""
    for key_end, label_end, rate_key, rate_label, factor in _RATE_UNITS:
        if metric.endswith(key_end) and label.endswith(label_end):
            return (metric[:-len(key_end)] + rate_key, label[:-len(label_end)] + rate_label, factor)
    return None


def rate_tracks(tracks, factor, window=RATE_WINDOW_H):
    """Seedling series of growth rates: at each measured frame, the least-squares slope of the frames within
    ±window/2 h, times factor. A slope needs 3 frames spanning at least window/4 h, and never reaches across a
    gap, an exclusion or a missing value."""
    half = window / 2
    rates = {}
    for key, (x, y, gap) in tracks.items():
        rate = np.full(len(x), np.nan)
        measured = np.isfinite(y)
        breaks = np.flatnonzero((np.diff(x) > gap) | ~measured[:-1] | ~measured[1:]) + 1
        for run in np.split(np.arange(len(x)), breaks):
            run = run[measured[run]]
            if len(run) < 3:
                continue
            xs, ys = x[run], y[run]
            for index, centre in zip(run, xs):
                inside = np.abs(xs - centre) <= half + 1e-6
                if inside.sum() >= 3 and np.ptp(xs[inside]) >= half / 2:
                    rate[index] = np.polyfit(xs[inside], ys[inside], 1)[0] * factor
        if np.isfinite(rate).any():
            rates[key] = (x, rate, gap)
    return rates


def _interval_rates(tracks, hour, factor):
    """(seedling, growth rate) over the 24 hours ending at hour: the change between the values at both ends
    per hour. An unmeasured start is replaced by the seedling's first value if it comes within
    RATE_LATE_START_H (a root since germination is often first traced an hour or two later)."""
    start = hour - RATE_INTERVAL_H
    for key, (times, values, gap) in tracks.items():
        end = _sample(times, values, gap, hour)
        if end is None:
            continue
        begin, first = start, _sample(times, values, gap, start)
        if first is None:
            late = np.flatnonzero(np.isfinite(values) & (times > start) & (times <= start + RATE_LATE_START_H))
            if not late.size:
                continue
            begin, first = times[late[0]], values[late[0]]
        yield key, (end - first) / (hour - begin) * factor


def load_growth_normalization(saved, plates):
    """Restore a shared time reference, migrating older per-assay settings."""
    def valid(settings):
        return (isinstance(settings, (list, tuple)) and len(settings) == 2
                and settings[0] in (GERMINATION, SELECTED_FRAME)
                and type(settings[1]) is int and settings[1] >= 1)

    shared = saved.get('normalization')
    if isinstance(shared, dict):
        default = shared.get('default')
        overrides = shared.get('overrides', {})
        return (tuple(default) if valid(default) else None), {
            pid: tuple(value) for pid, value in overrides.items() if pid in plates and valid(value)
        }

    default, overrides = None, {}
    assays = saved.get('v2_assays', {})
    for key in ('root', 'shoot'):
        setup = assays.get(key, {})
        if not isinstance(setup, dict):
            continue
        modes, references = setup.get('modes', {}), setup.get('references', {})
        old_default = setup.get('normalization_default')
        baseline = old_default if valid(old_default) else (SELECTED_FRAME, 1)
        values = {pid: (modes.get(pid, baseline[0]), references.get(pid, baseline[1]))
                  for pid in dict.fromkeys((*modes, *references)) if pid in plates}
        values = {pid: value for pid, value in values.items() if valid(value)}
        if not valid(old_default):
            old_default = next(iter(values.values()), None)
        if old_default is None:
            continue
        if default is None:
            default = tuple(old_default)
        for pid, value in values.items():
            if 'normalization_default' in setup or value != tuple(old_default):
                overrides.setdefault(pid, value)
    return default, overrides


def selected_system_total(measurements, selected):
    """Sum measured components. An unresolved selected component makes the total unknown."""
    values = [measurements.get(key) for key in selected]
    if not values or any(value is None for value in values):
        return None
    return sum(values)


def track_identities(records):
    """Seedling numbers and frame numbers for chart hover labels, keyed like assay_tracks."""
    identities = {}
    for record in records:
        _, frames = identities.setdefault((record['plate_id'], record['seed_id']), (record['seed_number'], {}))
        if record['hours_from_reference'] is not None:
            frames[record['hours_from_reference']] = record['frame_number']
    return identities


def metric_name(label):
    """A metric label without its unit, for titles and file names: 'Total root length (cm)' -> 'Total root length'."""
    return re.sub(r' \((?:cm|mm|µm²|cm²|px|mm/h|mm²/h)\)$', '', label)


def assay_chart(tracks, label, normalization, groups=(), scope='', *,
                metric=None, identities=None, estimates=None, group=None, colors=None, nights=(), fills=None,
                on='', mean=None, rate=False):
    """Individual seedlings of one group (group), else group means.

    rate: the tracks are growth rates (from rate_tracks), which may fall below zero.

    identities from track_identities() adds seedling and frame hover labels to seedling charts. colors
    (group -> colour) fixes the group colours and keeps groups in the order given, as Combined analysis does.
    nights (from night_spans) are shaded. Seedling charts draw crossing estimates (estimates) and
    filled night values (fills, from assay_night_fills) dashed. A group chart given mean (tracks, with
    filled nights) adds the group mean in bold. on names the plate the chart is limited to.
    """
    estimates = estimates or {}
    fills = fills or {}
    if colors is None:
        groups = sorted(set(groups) | {group for _, group, _ in tracks}
                        | {group for _, group, _ in (*estimates, *fills)})
    else:
        groups = [group for group in groups if group in colors]
    chosen = colors
    name = metric_name(label)
    discrete = metric == LATERAL_ROOT_COUNT
    seedlings = group is not None
    where = f' on {on}' if on else ''
    if seedlings:
        title = f'{name} for {group}{where} · Individual seedlings'
        colors = group_colors({pid for pid, grp, _ in (*tracks, *estimates, *fills) if grp == group})

        def shown(pid, grp):
            return grp == group

        def series(pid, grp):       # the line colour and legend entry: one per plate
            return pid
    elif discrete:
        title = f'{name} for all groups{where} · Totals among seedlings with usable counts'
        label = 'Lateral roots per group'
        colors = chosen or group_colors(groups)
    else:
        title = f'{name} for all groups{where} · Mean and 95% CI (band for n ≥ 3)'
        colors = chosen or group_colors(groups)
    if rate:
        title += f'\nEach seedling\'s rate is its slope over {RATE_WINDOW_H:g}-hour windows'
    if scope:
        title += f'\n{scope}'
    figure, ax = _figure(title, label, f'Hours {normalization.lower()}')
    shade_nights(ax, nights)
    if seedlings:
        labeled = set()
        for (pid, grp, sid), (x, y, gap) in sorted(tracks.items()):
            if not shown(pid, grp):
                continue
            key = series(pid, grp)
            who = f'{grp} · {pid}'
            measured = np.isfinite(y)
            if identities is not None:
                number, frames = identities.get((pid, sid), (sid, {}))
                add_hover(ax, x[measured], y[measured],
                          (f'{who} · seedling {number} · frame {frames.get(hour, "?")}\n'
                           f'{hour + 0:.1f} h · {label}: {value_text(value)}'
                           for hour, value in zip(x[measured], y[measured])))
            breaks = np.flatnonzero((np.diff(x) > gap) | ~measured[:-1] | ~measured[1:]) + 1
            for xs, ys in zip(np.split(x, breaks), np.split(y, breaks)):
                if not np.isfinite(ys[0]):
                    continue
                # On one plate the lines are just the group's seedlings; across plates, each plate is named.
                ax.plot(xs, ys, color=colors[key], label=None if key in labeled else 'Seedlings' if on else key,
                        marker='.' if len(xs) == 1 else None, linewidth=1.5,
                        drawstyle='steps-post' if discrete else 'default')
                labeled.add(key)
        # A filled night runs on to the next measured frame as well; a crossing estimate only
        # continues from the last one.
        for dashed, kind, both_ends in ((estimates, 'Estimated crossing', False), (fills, 'Filled night', True)):
            labeled_kind = False
            for key, (x, y, gap) in sorted(dashed.items()):
                pid, grp, _ = key
                if not shown(pid, grp):
                    continue
                points = np.flatnonzero(np.isfinite(y))
                breaks = np.flatnonzero((np.diff(points) > 1) | (np.diff(x[points]) > gap)) + 1
                for indices in np.split(points, breaks):
                    if not indices.size:
                        continue
                    xs, ys = x[indices], y[indices]
                    plot_x, plot_y = xs, ys
                    lead = 0
                    if key in tracks:
                        measured_x, measured_y, _ = tracks[key]
                        reach = gap if not both_ends else np.inf
                        previous = np.searchsorted(measured_x, xs[0]) - 1
                        if (previous >= 0 and np.isfinite(measured_y[previous])
                                and xs[0] - measured_x[previous] <= reach):
                            plot_x, plot_y = np.r_[measured_x[previous], plot_x], np.r_[measured_y[previous], plot_y]
                            lead = 1
                        following = np.searchsorted(measured_x, xs[-1], side='right')
                        if (both_ends and following < len(measured_x)
                                and np.isfinite(measured_y[following])):
                            plot_x, plot_y = np.r_[plot_x, measured_x[following]], np.r_[plot_y, measured_y[following]]
                    ax.plot(plot_x, plot_y, '--', color=colors[series(pid, grp)], linewidth=1.5, marker='o',
                            markevery=range(lead, lead + len(xs)), markersize=4, markerfacecolor='none',
                            label=kind if not labeled_kind else None)
                    add_hover(ax, xs, ys, (f'{grp} · {pid} · {hour + 0:.1f} h\n'
                                           f'{kind} · {label}: {value_text(value)}'
                                           for hour, value in zip(xs, ys)))
                    labeled_kind = True
        if group is not None and mean:
            grid = _change_grid(mean, discrete=discrete)
            count, average, _, _ = _group_curve(mean, group, grid, discrete=discrete)
            shown = count >= 2      # a mean of one seedling would only hide that seedling's line
            if shown.any():
                ax.plot(grid, np.where(shown, average, np.nan), color=_chart_foreground(), linewidth=2.6,
                        label='Group mean', zorder=3, drawstyle='steps-post' if discrete else 'default')
                add_hover(ax, grid[shown], average[shown], (
                    f'{group} · {hour + 0:.1f} h\nMean {value_text(value)} (n = {n})'
                    for hour, value, n in zip(grid[shown], average[shown], count[shown])))
    elif tracks:
        grid = _change_grid(tracks, discrete=discrete)
        for group in groups:
            count, mean, lower, upper = _group_curve(tracks, group, grid, None if rate else 0.0, discrete=discrete)
            if count.any():
                values = np.rint(count * mean) if discrete else mean
                ax.plot(grid, values, color=colors[group], label=group,
                        marker='.' if (count > 0).sum() == 1 or discrete else None,
                        drawstyle='steps-post' if discrete else 'default')
                if not discrete:
                    ax.fill_between(grid, lower, upper, where=count >= 3, color=colors[group], alpha=.2)
                shown = count > 0
                add_hover(ax, grid[shown], values[shown], (
                    f'{group} · {hour + 0:.1f} h\n'
                    + (f'{value:.0f} lateral roots in {n} seedlings' if discrete else
                       f'Mean {value_text(value)} (n = {n})'
                       + (f' · 95% CI {value_text(low)}–{value_text(high)}' if n >= 2 else ''))
                    for hour, value, n, low, high in zip(grid[shown], values[shown], count[shown],
                                                         lower[shown], upper[shown])))
    if not ax.lines:
        ax.text(.5, .5, 'No usable measurements', transform=ax.transAxes,
                ha='center', color=_chart_foreground())
    elif normalization == SELECTED_FRAME and ax.get_xlim()[0] < 0 < ax.get_xlim()[1]:
        ax.axvline(0, color='#787878', linewidth=1)
    if rate:
        ax.axhline(0, color='#787878', linewidth=1)
    else:
        ax.set_ylim(bottom=0)
    if discrete:
        ax.yaxis.set_major_locator(MaxNLocator(integer=True))
    _legend(ax)
    return figure


def assay_tracks(records, metric, night_fills=False):
    """Seedling series of one metric; night_fills adds filled night values (records carry them only
    when filling is switched on), as group means and statistics use them."""
    filled = f'night_filled_{metric}'
    value = ((lambda r: r[metric] if r[metric] is not None else r.get(filled)) if night_fills
             else (lambda r: r[metric]))
    return _seed_series((r for r in records if r['hours_from_reference'] is not None),
                        value, lambda r: r['hours_from_reference'],
                        lambda r: (r['plate_id'], r['group'], r['seed_id']),
                        excluded=lambda r: _growth_measurement_excluded(r, metric)
                        or (metric in ROOT_METRICS and r.get('root_overlap') is True and r[metric] is None),
                        keep_missing=metric == LATERAL_ROOT_COUNT, daylight_only=metric in SHOOT_COLOUR_METRICS)


def _unmeasured_series(records, metric, prefix):
    """Seedling series of the values listed beside a root length in the `prefix`_ columns."""
    if metric not in ROOT_TOTAL_COMPONENTS and metric != 'total_root_length_cm':
        return {}
    column = f'{prefix}_{metric}'
    return _seed_series((r for r in records if r['hours_from_reference'] is not None),
                        lambda r: r.get(column), lambda r: r['hours_from_reference'],
                        lambda r: (r['plate_id'], r['group'], r['seed_id']),
                        excluded=lambda r: _growth_measurement_excluded(r, metric), keep_missing=True)


def assay_crossing_estimates(records, metric):
    """Lengths estimated after a root crossing, drawn dashed on seedling charts."""
    return _unmeasured_series(records, metric, 'estimated')


def assay_night_fills(records, metric):
    """Filled night values, drawn dashed on seedling charts."""
    return _unmeasured_series(records, metric, 'night_filled')


def assay_statistics(tracks, metric, groups=()):
    groups = sorted(set(groups) | {group for _, group, _ in tracks})
    return _group_curve_records(tracks, metric, groups), assay_endpoints(tracks, metric, groups)


def assay_rate_statistics(tracks, rate, groups=()):
    """Curve and 24-hour interval statistics of the growth rate (rate from growth_rate) of size tracks."""
    key, _, factor = rate
    groups = sorted(set(groups) | {group for _, group, _ in tracks})
    return _group_curve_records(rate_tracks(tracks, factor), key, groups), assay_endpoints(tracks, key, groups, rate)


def _observations(tracks, hour, discrete, rate):
    if rate is None:
        return _endpoint_observations(tracks, hour, discrete=discrete)
    return _interval_rates(tracks, hour, rate[2])


def assay_endpoint_values(tracks, metric, rate=None):
    """(group, hour) -> each seedling's value at the 24-hour endpoints, drawn as dots on bar charts; with rate
    (from growth_rate), its growth rate over the 24 hours before."""
    discrete = metric == LATERAL_ROOT_COUNT
    values = {}
    for hour in _endpoint_hours(tracks, discrete=discrete):
        for (_, group, _), value in _observations(tracks, hour, discrete, rate):
            values.setdefault((group, hour), []).append(value)
    return values


def assay_endpoints(tracks, metric, groups, rate=None):
    """Group means and Tukey letters at the 24-hour endpoints. With rate (from growth_rate), of the growth rate
    over the 24 hours before each endpoint; the rows then name the rate as their metric."""
    discrete = metric == LATERAL_ROOT_COUNT
    endpoints = []
    for hour in _endpoint_hours(tracks, discrete=discrete):
        values_by_group = {group: [] for group in groups}
        for (_, group, _), value in _observations(tracks, hour, discrete, rate):
            if group in values_by_group:
                values_by_group[group].append(value)
        samples = {group: np.asarray(values) for group, values in values_by_group.items()}
        if not any(values.size for values in samples.values()):
            continue
        letters = tukey_letters(samples)
        for group, values in samples.items():
            n = len(values)
            interval = {} if rate is None else {'interval_start_hours': hour - RATE_INTERVAL_H}
            endpoints.append(dict(metric=metric, group=group, **interval, hours_from_reference=hour, n=n,
                                  mean=float(values.mean()) if n else None,
                                  std_dev=float(values.std(ddof=1)) if n >= 2 else None,
                                  tukey_hsd_cld=letters.get(group, '')))
    return endpoints
