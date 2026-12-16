"""
spiro_seeds.py  —  Seed Detection & Germination Tracking
==========================================================
All seed-related image processing:
  - Auto-detect seeds within a genotype ROI (display-res)
  - Per-seed measurement per frame (area, perimeter, convexity, eccentricity)
  - Rolling-mean smoothing
  - Germination detection from sustained growth of the seed-connected contour
"""

import cv2
import numpy as np
from typing import Dict, Iterable, List, Optional, Tuple
from dataclasses import dataclass
from collections import deque

DEFAULT_PERIM_THRESH = 1.10
DEFAULT_PERSIST_N = 3
# Seed mask settings. sensitivity is in [-1, 1]: positive values lower the
# contrast needed to count as seed or radicle. smoothing is the Gaussian sigma,
# in outline points, applied to the seed outline (0 keeps the raw outline).
# halo ignores pixels fainter than this fraction of the seed's own contrast,
# which removes the diffuse glow of moisture around a seed (0 keeps it).
SEED_SEGMENTATION_DEFAULTS = {'sensitivity': 0.0, 'smoothing': 0.0, 'halo': 0.3}
# The settings of results tracked before these options existed.
SEED_SEGMENTATION_LEGACY = {'sensitivity': 0.0, 'smoothing': 0.0, 'halo': 0.0}


def sensitivity_factor(sensitivity):
    """Threshold multiplier for a sensitivity in [-1, 1]: 0 → 1, 1 → 0.71, -1 → 1.41."""
    return 2.0 ** (-0.5 * float(sensitivity))


def _smooth_contour(contour, sigma):
    """Smooth a closed contour with a circular Gaussian on its point coordinates."""
    points = contour.reshape(-1, 2).astype(np.float32)
    radius = min(int(np.ceil(3 * sigma)), (len(points) - 1) // 2)
    if sigma <= 0 or radius < 1:
        return contour
    offsets = np.arange(-radius, radius + 1, dtype=np.float32)
    kernel = np.exp(-0.5 * (offsets / sigma) ** 2)
    kernel /= kernel.sum()
    padded = np.concatenate((points[-radius:], points, points[:radius]))
    smooth = np.column_stack([np.convolve(padded[:, axis], kernel, mode='valid') for axis in (0, 1)])
    return smooth.reshape(-1, 1, 2).astype(np.float32)


# ══════════════════════════════════════════════════════════════════════
# DATA STRUCTURES
# ══════════════════════════════════════════════════════════════════════

@dataclass
class SeedMeasurement:
    frame_idx:   int
    elapsed_h:   float
    mode:        str
    area_px:     float
    perim_px:    float
    convexity:   float
    eccentricity: float
    white_frac:  float   # white/cream fraction in annulus
    # Rolling-mean versions (filled in post)
    area_rm:     float = 0.0
    perim_rm:    float = 0.0
    conv_rm:     float = 0.0
    excluded:    bool = False
    extent_px:   Optional[np.ndarray] = None  # contour extent from the seed center in eight directions


@dataclass
class GerminationResult:
    seed_id:       int
    genotype:      str
    t_earliest_h:  Optional[float] = None   # geometry signal crossed threshold
    t_confirmed_h: Optional[float] = None   # first frame of the confirmed growth sequence
    frame_earliest: Optional[int]  = None
    frame_confirmed: Optional[int] = None
    germinated:    bool = False

    @property
    def t_reported_h(self):
        """Best single estimate: confirmed if available, else earliest."""
        return self.t_confirmed_h if self.t_confirmed_h is not None else self.t_earliest_h

    @property
    def frame_reported(self):
        return self.frame_confirmed if self.frame_confirmed is not None else self.frame_earliest


# ══════════════════════════════════════════════════════════════════════
# SEED DETECTION (frame 0)
# ══════════════════════════════════════════════════════════════════════

def _local_contrast(crop, mode):
    """Brightness above the local background, its median and robust noise level, and the LAB warmth.

    Night frames use the green channel; day frames lightness plus warmth (LAB b), which brings out seeds.
    warm is None at night.
    """
    warm = None
    if mode == 'night':
        intensity = crop[:, :, 1].astype(np.float32)
    else:
        lightness, _, warm = cv2.split(cv2.cvtColor(crop, cv2.COLOR_BGR2LAB).astype(np.float32))
        intensity = lightness + 0.7 * warm
    smooth = cv2.GaussianBlur(intensity, (0, 0), 0.6)
    contrast = smooth - cv2.GaussianBlur(smooth, (0, 0), 6.0)
    center = np.median(contrast)
    noise = 1.4826 * np.median(np.abs(contrast - center))
    return contrast, center, noise, warm


def reading_order(seeds: List[dict]) -> List[dict]:
    """Seeds in reading order: rows top to bottom, each row left to right.

    A new row starts where the next seed down is farther below the previous one
    than half the usual spacing between neighbouring seeds, so a row sown slightly
    tilted or uneven stays one row.
    """
    seeds = sorted(seeds, key=lambda s: float(s['cy']))
    if len(seeds) < 2:
        return seeds
    points = np.array([(float(s['cx']), float(s['cy'])) for s in seeds])
    distances = np.hypot(*(points[:, None] - points[None]).transpose(2, 0, 1))
    np.fill_diagonal(distances, np.inf)
    row_gap = max(10.0, 0.5 * float(np.median(distances.min(axis=1))))
    rows = [[seeds[0]]]
    for previous, seed in zip(seeds, seeds[1:]):
        if float(seed['cy']) - float(previous['cy']) > row_gap:
            rows.append([])
        rows[-1].append(seed)
    return [seed for row in rows for seed in sorted(row, key=lambda s: float(s['cx']))]


def number_in_groups(seeds: List[dict]) -> List[dict]:
    """Number the seeds of every group (roi_id) from 1 in reading order, as group_num."""
    for rid in dict.fromkeys(s.get('roi_id') for s in seeds):
        for number, seed in enumerate(reading_order([s for s in seeds if s.get('roi_id') == rid]), 1):
            seed['group_num'] = number
    return seeds


def detect_seeds_in_roi(img: np.ndarray, roi: Tuple,
                         mode: str = 'day') -> List[dict]:
    """
    Detect seed blobs within a genotype ROI on display-res image.
    roi: (x, y, w, h) in display-res image coords.
    Returns list of dicts sorted left→right, top→bottom.
    """
    x, y, w, h = [int(v) for v in roi]
    crop = img[max(0, y):max(0, y+h), max(0, x):max(0, x+w)]
    if not crop.size:
        return []
    x, y = max(0, x), max(0, y)
    contrast, center, noise, _ = _local_contrast(crop, mode)
    threshold = center + max(5.0, 5 * noise)
    mask = (contrast > threshold).astype(np.uint8)
    count, _, stats, centers = cv2.connectedComponentsWithStats(mask)

    seeds = []
    for i in range(1, count):
        _, _, width, height, area = stats[i]
        if not 9 <= area <= 3000 or max(width, height) > 3 * min(width, height):
            continue
        if area < 0.35 * width * height:
            continue
        cx, cy = centers[i]
        seeds.append({
            'cx': float(x + cx), 'cy': float(y + cy),
            'diameter_px': float(2 * np.sqrt(area / np.pi)),
            'area_px': float(area),
        })

    seeds = reading_order(seeds)
    for i, s in enumerate(seeds):
        s['id'] = i + 1

    return seeds


# Display pixels: a shoot-less anchor this far above or below every plant with a shoot or seed is not a seedling.
BARE_ANCHOR_ROW = 12
# Display pixels: shoot-coloured specks smaller than this are not shoot tissue.
SHOOT_SPECK_PX = 4
# LAB lightness: marks this much darker than the plate around them are ink (plants and seeds: at most ~10 darker).
INK_DARKNESS = 40
# LAB b (warmth): seed and leaf colour. A seed blob also counts as seed-coloured this much warmer than the plate
# around it, so seeds in a cooler-lit part of the image (warmest pixels ~133-138 on a 116 plate) are kept.
# Lid ridges and scratches there stay below +8.
TISSUE_WARMTH = 134
SEED_WARMER_THAN_PLATE = 12


def _stem_tops(plant, green, rows, cols, depth=6, widest=8, apart=4):
    """Where each stem (hypocotyl or root) leaves a band of green tissue, in crop coordinates.

    A row depth pixels below the band crosses the stem of every seedling whose leaves are in the band,
    also when the leaves of neighbouring seedlings touch. Each thin crossing is followed up the plant
    to the first row beside green tissue. Crossings wider than widest are leaves or roots running
    sideways, not stems. Stems that lead to the same place (a root and its branch) are one seedling.
    """
    row = int(rows.max()) + depth
    if row >= plant.shape[0]:
        return []
    left, right = max(0, int(cols.min()) - 3), min(plant.shape[1], int(cols.max()) + 4)
    xs = np.flatnonzero(plant[row, left:right] & ~green[row, left:right]) + left
    if not xs.size:
        return []
    tops = []
    for run in np.split(xs, np.flatnonzero(np.diff(xs) > 2) + 1):
        if len(run) > widest:
            continue
        x, y = float(run.mean()), row
        while y > 0:
            window = slice(max(0, int(round(x)) - 2), int(round(x)) + 3)
            if green[y - 1, window].any():
                break
            above = np.flatnonzero(plant[y - 1, window])
            if not above.size:
                break
            x, y = window.start + float(above.mean()), y - 1
        if _passes_above(plant & ~green, x, y, int(rows.min()) - 2):
            continue
        if not cols.min() <= x <= cols.max():
            # The root leaves the shoot sideways: anchor at the lowest shoot tissue nearest to it.
            low = cols[rows >= rows.max() - 1]
            nearest = low[np.argmin(np.abs(low - x))]
            x, y = float(low[np.abs(low - nearest) <= 3].mean()), int(rows.max())
        if not any(abs(x - tx) <= apart and abs(y - ty) <= apart for tx, ty in tops):
            tops.append((x, y))
    return tops


def _passes_above(stem, x, y, top):
    """True when the stem pixels lead on up from (x, y) beside the shoot to above row top: a root from a
    plant farther up passing the leaves, not a stem that ends in them."""
    while y > top:
        window = slice(max(0, int(round(x)) - 2), int(round(x)) + 3)
        above = np.flatnonzero(stem[y - 1, window])
        if not above.size:
            return False
        x, y = window.start + float(above.mean()), y - 1
    return True


def detect_seedlings_in_roi(img: np.ndarray, roi: Tuple, mode: str = 'day') -> List[dict]:
    """Anchor points for seedlings that may already have roots and shoots.

    Seed blobs are used where they are still visible. Every other plant structure in
    the ROI is anchored where its shoot meets the root (the lowest green tissue) or,
    without green tissue, at its top end, which is where growth tracking starts.
    """
    x, y, w, h = [int(v) for v in roi]
    # Keep background on both sides of the group boundary when estimating
    # contrast, then return only anchors inside the original group.
    padding = 18
    x0, y0 = max(0, x - padding), max(0, y - padding)
    x1, y1 = min(img.shape[1], x + w + padding), min(img.shape[0], y + h + padding)
    crop = img[y0:y1, x0:x1]
    if not crop.size:
        return []
    seeds = detect_seeds_in_roi(img, (x0, y0, x1 - x0, y1 - y0), mode)
    contrast, center, noise, warm = _local_contrast(crop, mode)
    plant = contrast > center + max(4.0, 4 * noise)
    green = np.zeros_like(plant)
    tissue = np.zeros_like(plant)
    seed_tissue = np.zeros_like(plant)
    if mode != 'night':
        blue, grn, red = [c.astype(np.int16) for c in cv2.split(crop)]
        green = (grn - red >= 3) & (grn - blue >= 9)
        tissue = green | (warm >= TISSUE_WARMTH)
        seed_tissue = tissue | (warm >= float(np.median(warm)) + SEED_WARMER_THAN_PLATE)
        plant |= green
    plant = cv2.morphologyEx(plant.astype(np.uint8), cv2.MORPH_CLOSE, np.ones((3, 3), np.uint8))
    count, labels, stats, _ = cv2.connectedComponentsWithStats(plant)
    colored = np.bincount(labels[tissue], minlength=count) >= 4
    seed_colored = np.bincount(labels[seed_tissue], minlength=count) >= 4
    leaves = cv2.morphologyEx(tissue.astype(np.uint8), cv2.MORPH_OPEN, np.ones((3, 3), np.uint8)).astype(bool)
    lefts, tops_, widths, heights, areas = stats.T
    root_like = (heights >= 12) & (widths <= heights) & (areas >= 1.3 * heights)
    # The plate rim, the holder or a label reflection reaches out of the padded group on two sides or more;
    # a plant at most on one (a root growing past the bottom of a group).
    sides = ((lefts == 0).astype(int) + (tops_ == 0) + (lefts + widths == plant.shape[1])
             + (tops_ + heights == plant.shape[0]))
    colored &= sides < 2
    seed_colored &= sides < 2
    root_like &= sides < 2
    # Pen marks on the plate: the clear plate between dark strokes stands out against a background darkened by
    # the ink and looks like a pale upright structure. Plants are at most slightly darker than the plate nearby.
    gray = cv2.cvtColor(crop, cv2.COLOR_BGR2LAB)[:, :, 0]
    ink = gray.astype(np.int16) < cv2.medianBlur(gray, 31).astype(np.int16) - INK_DARKNESS
    near_ink = cv2.dilate(ink.astype(np.uint8), np.ones((5, 5), np.uint8)).astype(bool)
    inked = np.bincount(labels[near_ink], minlength=count) >= 4
    inked[0] = False
    colored &= ~inked
    seed_colored &= ~inked
    root_like &= ~inked
    # A compact daytime anchor needs seed or shoot colour. Pale seedlings can
    # still be located by a substantial descending root.
    shoots = green | leaves
    # A speck of shoot colour on a pale root (root hairs, a bend catching the light) is not a leaf. Left in,
    # it extends the shoot band down the root, and the anchor lands there instead of at the hypocotyl.
    _, pieces, sizes, _ = cv2.connectedComponentsWithStats(shoots.astype(np.uint8), connectivity=8)
    speck = sizes[:, cv2.CC_STAT_AREA] < SHOOT_SPECK_PX
    speck[0] = False
    shoots &= ~speck[pieces]
    stems = {}

    def stems_of(index):
        """Stem tops below the upper shoot tissue of one plant component."""
        if index not in stems:
            component = labels == index
            ys, xs = np.nonzero(component & shoots)
            edges = np.flatnonzero(np.diff(ys) > 18) + 1
            stems[index] = (_stem_tops(component, shoots, np.split(ys, edges)[0], np.split(xs, edges)[0])
                            if len(ys) >= 4 else [])
        return stems[index]

    anchors, bare = [], []
    claimed, near = {}, {}
    for seed in seeds:
        sx, sy = round(seed['cx']) - x0, round(seed['cy']) - y0
        if not (0 <= sy < plant.shape[0] and 0 <= sx < plant.shape[1]):
            continue
        index = labels[sy, sx]
        if index and (seed_colored[index] or root_like[index]
                      or (mode == 'night' and seed['area_px'] >= 12)):
            # A seed sits on its own root, so a stem leads up to it. A compact blob that no stem
            # leads to, in a plant with stems, is a cotyledon: the stems anchor that plant.
            tops = stems_of(index) if mode != 'night' else []
            if tops and not any(np.hypot(tx - sx, ty - sy) <= 6 for tx, ty in tops):
                continue
            anchors.append(seed)
            claimed.setdefault(index, []).append(seed['cy'] - y0)
            near.setdefault(index, []).append((sx, sy))
    seeds, from_seeds = anchors, list(anchors)
    for i in range(1, count):
        _, _, width, height, area = stats[i]
        if area < 12 or max(width, height) < 8 or area > 0.25 * plant.size:
            continue
        if not (colored[i] or root_like[i]):
            continue
        if i in near:
            # Seeds anchor this plant; a stem that leads to none of them is a touching neighbour.
            for tx, ty in (stems_of(i) if mode != 'night' else []):
                if not any(np.hypot(tx - sx, ty - sy) <= 6 for sx, sy in near[i]):
                    seeds.append({'cx': float(x0 + tx), 'cy': float(y0 + ty), 'diameter_px': 4.0,
                                  'area_px': float(area)})
        component = labels == i
        # Shoot tissue: green, or in pale and hazy images the leaf colour. A root from farther above
        # can pass a lower crown and close the gap between the plants at preview resolution. Keep
        # widely separated bands of shoot tissue as distinct crown candidates.
        ys, xs = np.nonzero(component & shoots)
        edges = np.flatnonzero(np.diff(ys) > 18) + 1
        bands = [(rows, cols) for rows, cols in zip(np.split(ys, edges), np.split(xs, edges)) if len(rows) >= 4]
        if not bands:
            if i in claimed:
                continue
            ys, xs = np.nonzero(component)
            row = ys.min()
            ax, ay = xs[ys <= row + 1].mean(), row + 1
            bare.append({'cx': float(x0 + ax), 'cy': float(y0 + ay), 'diameter_px': 4.0, 'area_px': float(area)})
            continue

        if len(bands) == 1 and i in claimed:
            continue
        for rows, cols in bands:
            if any(rows[0] - 9 <= sy <= rows[-1] + 9 for sy in claimed.get(i, ())):
                continue
            # One anchor per stem: the leaves of neighbouring seedlings can touch and form one band.
            tops = _stem_tops(component, shoots, rows, cols)
            if not tops:
                ay = rows[-1]
                tops = [(cols[rows >= ay - 1].mean(), ay)]
            for ax, ay in tops:
                seeds.append({'cx': float(x0 + ax), 'cy': float(y0 + ay), 'diameter_px': 4.0,
                              'area_px': float(area)})
    # A pale structure without seed or shoot, or a seed-sized blob without a stem, is a seedling while the
    # group shows no shoots (germinating seeds), or when it lies level with the plants that have them.
    # Elsewhere it is a scratch, a rim reflection or a stray root.
    def stemmed(s):
        """A stem leads down from this plant's shoot tissue (a seed alone has none)."""
        return mode != 'night' and bool(stems_of(
            labels[min(round(s['cy']) - y0, plant.shape[0] - 1), min(round(s['cx']) - x0, plant.shape[1] - 1)]))

    rows = [s['cy'] for s in seeds if stemmed(s)]
    # Mostly bare seeds: the group is still germinating, and a stray structure with a stem (a rim reflection)
    # must not set the row that every seed is then judged against.
    if len(rows) < sum(not stemmed(s) for s in from_seeds):
        rows = []

    def in_row(s):
        return mode == 'night' or not rows or any(abs(s['cy'] - cy) <= BARE_ANCHOR_ROW for cy in rows)

    seeds = [s for s in seeds if in_row(s) or not any(s is f for f in from_seeds) or stemmed(s)]
    seeds += [b for b in bare if in_row(b)]
    seeds = reading_order([s for s in seeds if x <= s['cx'] < x + w and y <= s['cy'] < y + h])
    for i, s in enumerate(seeds):
        s['id'] = i + 1
    return seeds


# ══════════════════════════════════════════════════════════════════════
# PER-FRAME SEED MEASUREMENT
# ══════════════════════════════════════════════════════════════════════


# ══════════════════════════════════════════════════════════════════════
# ROLLING MEAN
# ══════════════════════════════════════════════════════════════════════

def apply_rolling_mean(measurements: List[SeedMeasurement],
                        window: int = 3) -> List[SeedMeasurement]:
    """Apply rolling mean to area, perim, convexity in-place."""
    for key, target in [('area_px', 'area_rm'), ('perim_px', 'perim_rm'),
                        ('convexity', 'conv_rm')]:
        values = deque(maxlen=max(1, window))
        for m in measurements:
            if not m.excluded:
                values.append(getattr(m, key))
                setattr(m, target, float(np.mean(values)))
    return measurements


# ══════════════════════════════════════════════════════════════════════
# GERMINATION DETECTION
# ══════════════════════════════════════════════════════════════════════

def _detect_radicle(measurements, valid, perim_thresh, persist_n, result):
    """Find persistent contour growth beyond the early seed shape."""
    baseline_count = min(8, max(3, len(valid) // 3))
    initial = valid[:baseline_count]

    def baseline(series):
        extent = np.stack([m.extent_px for m in series])
        center = np.median(extent, axis=0)
        spread = 1.4826 * np.median(np.abs(extent - center), axis=0)
        margin = np.maximum(2.5, np.maximum(0.18 * center, 2 * spread))
        perimeter = float(np.median([m.perim_px for m in series]))
        return center + margin, perimeter * perim_thresh

    initial_mode = initial[0].mode
    default_extent, default_perim = baseline([m for m in initial if m.mode == initial_mode])
    baselines = {initial_mode: (default_extent, default_perim)}
    for mode in {m.mode for m in valid} - baselines.keys():
        alternate = [m for m in valid if m.mode == mode][:baseline_count]
        if len(alternate) < 3:
            continue
        # A first appearance after emergence must not become the seed baseline.
        already_growing = sum(m.perim_px >= default_perim and np.any(m.extent_px >= default_extent)
                              for m in alternate)
        if already_growing <= len(alternate) // 2:
            baselines[mode] = baseline(alternate)

    window = deque(maxlen=persist_n)
    for m in measurements:
        if m.frame_idx <= initial[-1].frame_idx:
            continue
        if window and window[-1][0].frame_idx + 1 != m.frame_idx:
            window.clear()
        extent, perimeter = baselines.get(m.mode, (default_extent, default_perim))
        if m.excluded or m.extent_px is None or m.perim_px < perimeter:
            window.clear()
            continue
        window.append((m, m.extent_px >= extent))
        if len(window) == persist_n and np.logical_and.reduce([d for _, d in window]).any():
            onset = window[0][0]
            result.t_earliest_h = result.t_confirmed_h = onset.elapsed_h
            result.frame_earliest = result.frame_confirmed = onset.frame_idx
            result.germinated = True
            break
    return result


def detect_germination(measurements: List[SeedMeasurement],
                        perim_thresh:  float = DEFAULT_PERIM_THRESH,
                        conv_thresh:   float = 0.90,
                        white_thresh:  float = 0.05,
                        persist_n:     int   = DEFAULT_PERSIST_N) -> GerminationResult:
    """
    Detect germination from per-frame measurements.

    Full-resolution measurements use attached growth. Older measurements
    without contours use perimeter, convexity and color.
    """
    result = GerminationResult(seed_id=0, genotype='')
    valid = [m for m in measurements if not m.excluded]
    if not valid:
        return result
    persist_n = max(1, persist_n)
    with_extent = [m for m in valid if m.extent_px is not None]
    if with_extent:
        return _detect_radicle(measurements, with_extent, perim_thresh, persist_n, result)

    # Establish baseline from first 3 frames (or fewer)
    n_base = min(3, len(valid))
    base_perim = np.mean([m.perim_rm for m in valid[:n_base]])
    base_conv  = np.mean([m.conv_rm  for m in valid[:n_base]])
    if base_perim < 1: base_perim = 1.0
    if base_conv  < 0.01: base_conv = 1.0

    # Geometry signal: t_earliest
    for m in valid[n_base:]:
        geom_ok = (m.perim_rm > base_perim * perim_thresh and
                   m.conv_rm  < base_conv  * conv_thresh)
        if geom_ok and result.t_earliest_h is None:
            result.t_earliest_h  = m.elapsed_h
            result.frame_earliest = m.frame_idx

    # Color + persistence signal: t_confirmed
    window = deque(maxlen=persist_n)
    for m in measurements:
        if window and window[-1].frame_idx + 1 != m.frame_idx:
            window.clear()
        if m.excluded or m.white_frac <= white_thresh:
            window.clear()
            continue
        window.append(m)
        if len(window) == persist_n:
            result.t_confirmed_h = window[0].elapsed_h
            result.frame_confirmed = window[0].frame_idx
            break

    result.germinated = (result.t_earliest_h is not None or
                         result.t_confirmed_h is not None)
    return result


# ══════════════════════════════════════════════════════════════════════
# TRACK ALL SEEDS THROUGH TIMELAPSE
# ══════════════════════════════════════════════════════════════════════


def detect_all_germinations(
        seeds: List[dict],
        all_meas: Dict[int, List[SeedMeasurement]],
        perim_thresh: float = DEFAULT_PERIM_THRESH,
        conv_thresh:  float = 0.90,
        white_thresh: float = 0.05,
        persist_n:    int   = DEFAULT_PERSIST_N,
) -> Dict[int, GerminationResult]:
    """Detect germination for all seeds. Returns {seed_id: GerminationResult}."""
    results = {}
    for s in seeds:
        sid   = s['id']
        meas  = all_meas.get(sid, [])
        r     = detect_germination(meas, perim_thresh, conv_thresh,
                                    white_thresh, persist_n)
        r.seed_id  = sid
        r.genotype = s.get('genotype','')
        results[sid] = r
    return results

# ══════════════════════════════════════════════════════════════════════
# FULL-RESOLUTION GERMINATION TRACKING (Tab 4 v2)
# ══════════════════════════════════════════════════════════════════════

_ANGLES = np.arange(8) * (np.pi / 4)
_CONTOUR_DIRECTIONS = np.vstack((np.cos(_ANGLES), np.sin(_ANGLES)))


def _mask_seed_radicle_full(crop, cx, cy, radius, mode, sensitivity=0.0, halo=0.0):
    """Fit local agar brightness and color, then retain a seed-connected mask."""
    factor = sensitivity_factor(sensitivity)
    if mode == 'night':
        features = crop[:, :, 1:2].astype(np.float32)
        floor = np.float32([0.65])
    else:
        features = cv2.cvtColor(crop, cv2.COLOR_BGR2LAB).astype(np.float32)
        floor = np.float32([1.5, 1.2, 1.2])

    y, x = np.indices(crop.shape[:2], dtype=np.float32)
    x, y = (x - cx) / radius, (y - cy) / radius
    distance = x * x + y * y
    stride = max(2, radius // 24)
    ring = (distance[::stride, ::stride] >= 0.48**2) & (distance[::stride, ::stride] <= 0.90**2)
    if ring.sum() < 12:
        return None
    sx, sy = x[::stride, ::stride][ring], y[::stride, ::stride][ring]
    samples = np.column_stack((np.ones_like(sx), sx, sy))
    intensities = features[::stride, ::stride][ring]
    fit = np.linalg.lstsq(samples, intensities, rcond=None)[0]
    for _ in range(2):
        delta = intensities - samples @ fit
        median = np.median(delta, axis=0)
        noise = np.maximum(1.4826 * np.median(np.abs(delta - median), axis=0), floor)
        keep = (np.abs(delta - median) < 3.5 * noise).all(axis=1)
        if keep.sum() < 12:
            break
        fit = np.linalg.lstsq(samples[keep], intensities[keep], rcond=None)[0]
    background = fit[0] + x[:, :, None] * fit[1] + y[:, :, None] * fit[2]
    delta = (features - background) / noise
    # Bright roots and color changes are foreground cues. Dark contrast can
    # help locate the seed itself, inside the small anchor around its center.
    core = distance <= min(0.24, max(0.13, 17 / radius))**2
    score = delta[:, :, 0].copy()
    score[core] = np.abs(score[core])
    if mode != 'night':
        score = np.maximum(score, np.abs(delta[:, :, 1:]).max(axis=2))

    cutoff = 3.2 * factor
    if halo > 0 and core.any():
        # Moisture glow is far fainter than the seed and the radicle, so a
        # cutoff relative to the seed's contrast removes it from the mask.
        # The core disc can be much larger than a small seed, so use the
        # seed's peak contrast rather than a typical value in the disc.
        cutoff = max(cutoff, halo * float(np.percentile(score[core], 95)))
    candidate = (score >= cutoff).astype(np.uint8)
    kernel = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (3, 3))
    candidate = cv2.morphologyEx(candidate, cv2.MORPH_CLOSE, kernel)
    count, labels, stats, _ = cv2.connectedComponentsWithStats(candidate)
    votes = np.bincount(labels[core & (score >= max(4.5 * factor, cutoff))], minlength=count)
    votes[0] = 0
    votes[stats[:, cv2.CC_STAT_AREA] < 16] = 0
    if not votes.any():
        return None

    component = labels == votes.argmax()
    frame_edges = np.concatenate((component[0], component[-1], component[:, 0], component[:, -1]))
    if component.mean() > 0.24 or frame_edges.mean() > 0.10:
        return None
    return component.astype(np.uint8) * 255


def measure_seed_full(img_full: np.ndarray, cx_disp: float, cy_disp: float,
                      display_shape: tuple, r_disp: int = 22,
                      px_per_cm_full: float = 0.0, mode: str = 'day', *,
                      sensitivity: float = 0.0, smoothing: float = 0.0,
                      halo: float = 0.0) -> Optional[SeedMeasurement]:
    """Measure a seed on the original image while receiving preview coordinates."""
    if img_full is None or display_shape is None:
        return None
    dh, dw = display_shape[:2]
    fh, fw = img_full.shape[:2]
    sx = fw / max(1, dw)
    sy = fh / max(1, dh)
    cx = int(round(cx_disp * sx)); cy = int(round(cy_disp * sy))
    r = int(round(r_disp * max(sx, sy)))
    r = max(12, r)
    x1, y1 = max(0, cx-r), max(0, cy-r)
    x2, y2 = min(fw, cx+r), min(fh, cy+r)
    if x2-x1 < 8 or y2-y1 < 8:
        return None

    crop = img_full[y1:y2, x1:x2]
    comp = _mask_seed_radicle_full(crop, cx - x1, cy - y1, r, mode, sensitivity, halo)
    if comp is None:
        return None

    cnts, _ = cv2.findContours(comp, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_NONE)
    if not cnts:
        return None
    c = _smooth_contour(max(cnts, key=cv2.contourArea), smoothing)
    projection = (c[:, 0] - (cx - x1, cy - y1)) @ _CONTOUR_DIRECTIONS
    extent_px = np.percentile(projection, 98, axis=0)
    area = float(cv2.contourArea(c))
    perim = float(cv2.arcLength(c, True))
    hull = cv2.convexHull(c)
    h_a = float(cv2.contourArea(hull))
    convexity = area / h_a if h_a > 1 else 1.0
    ecc = 0.0
    if len(c) >= 5:
        ell = cv2.fitEllipse(c)
        a, b = ell[1][0] / 2, ell[1][1] / 2
        if max(a, b) > 0:
            ecc = float(np.sqrt(abs(1 - (min(a, b) / max(a, b)) ** 2)))

    comp_px = crop[comp > 0]
    white_frac = 0.0
    if len(comp_px) > 0:
        hsv_comp = cv2.cvtColor(comp_px.reshape(-1, 1, 3), cv2.COLOR_BGR2HSV).reshape(-1, 3)
        white_mask = (hsv_comp[:, 2] > 150) & (hsv_comp[:, 1] < 85)
        white_frac = float(white_mask.sum()) / len(comp_px)

    # Convert the contour back to preview/display coordinates for Tab 4 mask overlay.
    contour_disp = []
    for p in c.reshape(-1, 2):
        xd = (x1 + float(p[0])) / sx
        yd = (y1 + float(p[1])) / sy
        contour_disp.append((xd, yd))

    m = SeedMeasurement(frame_idx=0, elapsed_h=0.0, mode='',
                        area_px=area, perim_px=perim,
                        convexity=convexity, eccentricity=ecc,
                        white_frac=white_frac, extent_px=extent_px)
    m.area_cm2 = area / (px_per_cm_full ** 2) if px_per_cm_full and px_per_cm_full > 0 else 0.0
    m.perim_cm = perim / px_per_cm_full if px_per_cm_full and px_per_cm_full > 0 else 0.0
    m.contour_disp = contour_disp
    return m


def track_seeds_fullres(seeds: List[dict], frames_info: list,
                        full_imgs: Iterable[Optional[np.ndarray]], display_shape: tuple,
                        search_r_display: int = 22,
                        roll_window: int = 3,
                        px_per_cm_display: float = 0.0,
                        progress_cb=None, *,
                        px_per_cm_full: Optional[float] = None,
                        segmentation: Optional[dict] = None) -> Dict[int, List[SeedMeasurement]]:
    """Track seeds through full-resolution images using preview coordinates."""
    settings = {**SEED_SEGMENTATION_DEFAULTS, **(segmentation or {})}
    n = len(frames_info)
    all_meas = {s['id']: [] for s in seeds}
    if display_shape is None:
        return all_meas
    dw = display_shape[1]

    for i, (f, img) in enumerate(zip(frames_info, full_imgs), 1):
        scale = px_per_cm_full
        if scale is None:
            scale = float(px_per_cm_display or 0.0) * (img.shape[1] / dw) if img is not None else 0.0
        for sdict in seeds:
            # Use seed diameter to adapt search area when available; otherwise keep default.
            r_disp = max(search_r_display, int(float(sdict.get('diameter_px', 22.0)) * 1.35))
            m = measure_seed_full(img, sdict['cx'], sdict['cy'], display_shape,
                                  r_disp=r_disp, px_per_cm_full=scale, mode=f.mode,
                                  **settings)
            if m is None:
                m = SeedMeasurement(frame_idx=f.frame_idx, elapsed_h=f.elapsed_h, mode=f.mode,
                                    area_px=0, perim_px=0, convexity=1.0,
                                    eccentricity=0.0, white_frac=0.0, excluded=True)
                m.area_cm2 = 0.0; m.perim_cm = 0.0; m.contour_disp = []
            else:
                m.frame_idx = f.frame_idx
                m.elapsed_h = f.elapsed_h
                m.mode = f.mode
            all_meas[sdict['id']].append(m)
        if progress_cb:
            progress_cb(i, n, f'Measured full-resolution frame {i}/{n}')

    for sid in all_meas:
        apply_rolling_mean(all_meas[sid], roll_window)
    return all_meas
