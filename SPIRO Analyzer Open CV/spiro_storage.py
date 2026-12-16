"""Everything the Analyzer writes to disk: what is saved where, and when.

All of it goes into the experiment's Analysis folder:

    Analysis/
      Working session/latest_session.json   the GUI state (scale, ROIs, seeds, settings, drift, germination calls)
      Working session/session_<time>.json   a copy of it, made each time the Analyzer closes
      Germination/ · Root system/ · Shoot system/ · Time-lapse stacks/
          <time> (plates …)/                one save of a tab's results: CSVs, charts, and in Session parameters/
                                            the settings.json (and session) it was made with
      .tracking cache/{root|shoot}_<plate>.pkl.gz   each tracked plate, so reopening needs no re-tracking

The working session (Storage._autosave_session) is rewritten 1.5 s after the user stops changing something
(_autosave_soon), and once more on closing, with a timestamped copy. Sessions from older versions, in
SPIRO_sessions_v2 or SPIRO_sessions next to the experiment, are still read.

Results are saved (_save_assay_snapshot, or the preparation tab's own save of corrected stacks):
  · after every tracking run, and with each tab's Save results button;
  · on choosing another plate in the root or shoot tab, when the previous plate changed since its save;
  · on closing, when the user answers yes to "Save results before closing?" (_unsaved_assays).
Each save is written in the background into a hidden .<time>.partial folder and renamed into place only when
complete (_assay_output), so a crash never leaves half a save. A save that holds the newest earlier save
unchanged replaces it (_superseded_save): analysing plate after plate grows one save instead of piling them up.
A save waits while tracking runs, and a second save of the same tab waits for the first.

The tracking cache (GrowthCache) is written as soon as a plate is tracked and used again only when everything
tracking depended on (images, seedlings, settings) is unchanged. Results tracked by an earlier version of the
tracking code are restored too, with a note that tracking again would update them.
"""

import csv
import gzip
import hashlib
import json
import numpy as np
import pickle
import shutil
import threading
import time
import uuid
from contextlib import contextmanager
from datetime import datetime
from pathlib import Path
from spiro_assays_v2 import load_growth_normalization
from spiro_base import LIVE_CHART_SUFFIXES
from spiro_combine import (ANALYSIS, ASSAYS, ASSAY_FOLDERS, LEGACY_SESSION_FOLDERS, PARAMETERS, SESSION_FOLDER,
                           growth_plate_coverage, saved_file, stamped_saves)
from spiro_data import load_experiment
from spiro_drift import DriftResult, STACK_FORMATS
from spiro_growth import track_growth
from spiro_seeds import (DEFAULT_PERIM_THRESH, DEFAULT_PERSIST_N, GerminationResult, SeedMeasurement,
                         number_in_groups)
from tempfile import NamedTemporaryFile
from tkinter import filedialog, messagebox


# Tracking results kept on disk per plate (in the experiment's analysis folder), so a crash or closing the
# Analyzer costs no re-tracking. Raise the version when the cached result's layout changes.
TRACKING_CACHE_FOLDER = '.tracking cache'


# 2: the tracking code is stored beside the key, not in it.
TRACKING_CACHE_VERSION = 2


_CODE_VERSION = []


def tracking_code_version():
    """A digest of the tracking code, stored with each cached result: results tracked by older code are
    restored, with a note that tracking again would update them."""
    if not _CODE_VERSION:
        _CODE_VERSION.append(hashlib.sha1(Path(track_growth.__code__.co_filename).read_bytes()).hexdigest())
    return _CODE_VERSION[0]


def _plates(pids):
    return f'plate{"s" if len(pids) > 1 else ""} {", ".join(pids)}'


class GrowthCache:
    """The tracking cache of a growth tab: each tracked plate is kept on disk with a key of everything
    tracking used, so a closed or crashed session needs no re-tracking."""

    def _cache_path(self, pid):
        folder = self.app._analysis_dir()
        if folder is None:
            return None
        return folder / TRACKING_CACHE_FOLDER / f'{"shoot" if self.is_shoot else "root"}_{pid}.pkl.gz'

    def _cache_result(self, pid, result, key):
        """Write a plate's tracking result to disk at once, in the background: a few seconds instead of the
        minutes the charts take, so a crash before the next save costs no re-tracking."""
        path = self._cache_path(pid)
        if path is None:
            return

        def write():
            try:
                path.parent.mkdir(parents=True, exist_ok=True)
                partial = path.with_suffix('.partial')
                with gzip.open(partial, 'wb', compresslevel=3) as file:
                    pickle.dump({'key': key, 'code': tracking_code_version(), 'result': result}, file,
                                protocol=pickle.HIGHEST_PROTOCOL)
                partial.replace(path)
            except Exception as error:      # the cache only saves time; tracking and saving go on without it
                print(f'[Tracking cache] {path.name}: {error}')

        threading.Thread(target=write, daemon=True).start()

    def load_cached(self):
        """On opening an experiment: take each plate's cached tracking result whose inputs all still match,
        so plates tracked before need no re-tracking, also after an update of the Analyzer (the status says so).
        A plate whose groups, seedlings, settings or images changed since is tracked again as usual."""
        if not self.app.experiment:
            return
        loaded, older = [], []
        for pid in sorted(self.app.experiment.plates):
            path = self._cache_path(pid)
            if pid in self.results or path is None or not path.is_file():
                continue
            try:
                frames = self.app._frames_in_range(pid, self.ranges, keep=True)
                assigned = self._assign_seeds(self.seeds(pid), self.get_groups(pid))
                if not frames or not assigned:
                    continue
                *_, key = self._tracking_inputs(pid, frames, assigned, self.app._analysis_drift(pid))
                with gzip.open(path, 'rb') as file:
                    cached = pickle.load(file)
            except Exception as error:
                print(f'[Tracking cache] {path.name} not used: {error}')
                continue
            if cached.get('key') == key:
                self.results[pid] = cached['result']
                loaded.append(pid)
                if cached.get('code') != tracking_code_version():
                    older.append(pid)
        if loaded:
            self._data_changed()
            # Saved already, unless the Analyzer stopped between tracking and saving: then closing asks.
            self.unsaved = not set(loaded) <= self._saved_plates()
            self.update_state()
            self.refresh_progress()
            self.render()
            note = f'Tracking results restored for {_plates(loaded)}.'
            if older:
                note += (f' {_plates(older).capitalize()} {"were" if len(older) > 1 else "was"} tracked by an '
                         f'earlier version of SPIRO Analyzer; track again to update.')
            self.status.set(note)

    def _saved_plates(self):
        """The plates in this assay's newest save."""
        slug = next((key for key, name in ASSAYS.items() if name == self.name), None)
        saves = stamped_saves(self.app._analysis_dir() / ASSAY_FOLDERS[slug]) if slug else []
        try:
            settings = json.loads(saved_file(saves[0], 'settings.json').read_text(encoding='utf-8-sig'))
            return set(settings.get('processed_plates', []))
        except (IndexError, OSError, ValueError, AttributeError):
            return set()


class StorageBase:
    """Sessions and saved results: the original tools, mixed into SpiroBase."""

    # ══════════════════════════════════════════════════════════════════
    # ASSAY EXPORTS
    # ══════════════════════════════════════════════════════════════════
    def _analysis_dir(self):
        return Path(self.experiment.folder) / ANALYSIS

    @contextmanager
    def _assay_output(self, results, replacement=None, coverage=''):
        """Write a save into a new timestamped folder in results; replacement=(folder, identity) swaps an older save
        for it."""
        results = results.resolve()
        name = datetime.now().strftime('%Y-%m-%d_%H-%M-%S_%f')
        out = results / (f'{name} ({coverage})' if coverage else name)
        staging = results / f'.{name}.partial'
        staging.mkdir(parents=True, exist_ok=False)
        try:
            yield staging, out
            if replacement is None:
                staging.rename(out)
            else:
                previous, identity = replacement
                backup = results / f'.{name}.previous'
                if (previous.parent != results or previous.resolve() != previous or previous.is_symlink()
                        or backup.exists()):
                    raise OSError('The previous results folder changed during the save. Save again to review it.')
                previous.rename(backup)
                try:
                    original = backup.stat()
                    if (original.st_dev, original.st_ino, original.st_mtime_ns) != identity:
                        raise OSError('The previous results folder changed during the save. Save again to review it.')
                    staging.rename(out)
                except OSError:
                    backup.rename(previous)
                    raise
                # Live charts exported into the older save move along; the save itself never writes them.
                for path in backup.iterdir():
                    if path.is_file() and path.suffix.lower() in LIVE_CHART_SUFFIXES and not (out / path.name).exists():
                        path.replace(out / path.name)
                shutil.rmtree(backup, ignore_errors=True)
        finally:
            shutil.rmtree(staging, ignore_errors=True)

    @staticmethod
    def _write_rows(path, rows):
        with path.open('w', newline='', encoding='utf-8-sig') as file:
            writer = csv.DictWriter(file, fieldnames=rows[0].keys())
            writer.writeheader()
            writer.writerows(rows)

    def _collect_session_data(self, inline_germination=True):
        """Collect the current GUI state into one JSON-serializable session dict; without inline_germination,
        the germination results are left out (the working session keeps them in files of their own)."""
        if not self.experiment:
            return None
        perim_thresh, persist_n = self._track_parameters() or (DEFAULT_PERIM_THRESH, DEFAULT_PERSIST_N)
        drift_payload = {}
        for pid, result in self.drift_results.items():
            drift_payload[pid] = {
                'frames': [Path(f.path).name for f in self.experiment.plates[pid].frames],
                'tx_full': list(result.tx_full),
                'ty_full': list(result.ty_full),
                'warps': [w.tolist() for w in result.warps],
                'frame_status': list(result.frame_status),
                'frame_model': list(result.frame_model),
                'reference_idx': result.reference_idx,
                'cc': list(result.cc),
            }

        return {
            'format': 'SPIRO_session_v1',
            'folder': self.experiment.folder,
            'experiment': {
                'folder': self.experiment.folder,
                'name': self.experiment.name,
                'px_per_cm': self.px_per_cm,
                'scale_p1': list(self._scale_p1) if self._scale_p1 else None,
                'scale_p2': list(self._scale_p2) if self._scale_p2 else None,
            },
            'px_per_cm': self.px_per_cm,
            'scale_p1': list(self._scale_p1) if self._scale_p1 else None,
            'scale_p2': list(self._scale_p2) if self._scale_p2 else None,
            'plate_rois': {
                pid: [
                    {
                        'id': r['id'],
                        'name': r['name'],
                        'rect': list(r['rect']),
                        'color': r['color'],
                        'condition': r.get('condition', ''),
                        **({'corners': r['corners']} if 'corners' in r else {}),
                    }
                    for r in rois
                ]
                for pid, rois in self.plate_rois.items()
            },
            'plate_seeds': {
                pid: [
                    {
                        'id': s.get('id'),
                        'cx': s.get('cx'),
                        'cy': s.get('cy'),
                        'genotype': s.get('genotype', ''),
                        'label': s.get('label', ''),
                        'group_num': s.get('group_num', 0),
                        'color': s.get('color', ''),
                        'roi_id': s.get('roi_id', 0),
                        'diameter_px': s.get('diameter_px', 22.0),
                        'area_px': s.get('area_px', 380.0),
                        'excluded': bool(s.get('excluded')),
                    }
                    for s in seeds
                ]
                for pid, seeds in self.plate_seeds.items()
            },
            # The root and shoot assays keep their setup here; the key predates them.
            'growth_change': {},
            'drift_results': drift_payload,
            'use_drift_corrected_by_plate': {
                pid: self._use_drift_by_plate.get(pid, True) for pid in self.experiment.plates
            },
            'drift_references': self._drift_references.copy(),
            'germination_params': {
                'method': 'attached_growth',
                'persist_n': persist_n,
                'perim_thresh': perim_thresh,
                'frame_ranges': self._track_ranges.copy(),
            },
            'germination_results': self._collect_germination_results() if inline_germination else {},
            'separate_conditions': self.separate_conditions.get(),
            'saved_at': datetime.now().isoformat(),
        }

    def _collect_germination_results(self):
        return {
            pid: self._germination_payload([Path(frame.path).name for frame in self._tracking_frames(pid)],
                                           self._track_settings.get(pid, {}).copy(), self.plate_germ[pid],
                                           self.plate_meas[pid])
            for pid in self.plate_germ if self._tracking_is_current(pid)
        }

    @staticmethod
    def _germination_payload(frames, settings, germ, measurements):
        return {
            'frames': frames,
            'settings': settings,
            'seeds': {sid: vars(result).copy() for sid, result in germ.items()},
            'measurements': {sid: [vars(m).copy() for m in series] for sid, series in measurements.items()},
        }

    # Germination results hold every seed outline of every frame: for a few hundred seeds they take a minute or
    # more to write, which froze the window at each autosave. The working session keeps them in a file of their
    # own beside it instead, written once, in the background, each time the results change. Saved results
    # (the Germination folder) keep them inside their session, so they stay complete when copied elsewhere.
    def _germination_files(self, folder):
        """The germination results file of each plate, as {plate: file name}, starting to write the ones not yet
        written."""
        folder = folder.resolve()
        files = {}
        for pid in self.plate_germ:
            if not self._tracking_is_current(pid):
                continue
            germ, measurements = self.plate_germ[pid], self.plate_meas.get(pid, {})
            frames = [Path(frame.path).name for frame in self._tracking_frames(pid)]
            settings = self._track_settings.get(pid, {}).copy()
            key = self._fingerprint(settings, frames)
            saved = self._germ_files.get(pid)
            if not (saved and saved['germ'] is germ and saved['measurements'] is measurements
                    and saved['key'] == key and saved['path'].parent == folder):
                path = folder / f'germination_{pid}_{uuid.uuid4().hex[:8]}.json'
                saved = self._germ_files[pid] = {'germ': germ, 'measurements': measurements, 'key': key,
                                                 'path': path}
                self._germ_file_writes.add(path)
                threading.Thread(target=self._write_germination_file,
                                 args=(path, frames, settings, germ, measurements), daemon=True).start()
            files[pid] = saved['path'].name
        return files

    def _write_germination_file(self, path, frames, settings, germ, measurements):
        """Runs in the background; germ and measurements are replaced, never changed, when results change."""
        error = None
        try:
            self._write_session(path, self._germination_payload(frames, settings, germ, measurements))
        except Exception as e:
            error = e
        try:
            self.after(0, self._germination_file_written, path, error)
        except RuntimeError:    # the window is gone
            pass

    def _germination_file_written(self, path, error):
        self._germ_file_writes.discard(path)
        if error is None:
            self._prune_germination_files(path.parent)
            return
        print(f'[Session autosave] {path.name}: {error}')
        for pid, saved in list(self._germ_files.items()):
            if saved['path'] == path:
                del self._germ_files[pid]   # written again at the next autosave

    def _prune_germination_files(self, folder):
        """Delete the germination results files in folder that no session there refers to any more."""
        if self._germ_file_writes:
            return
        keep = {saved['path'].name for saved in self._germ_files.values()}
        for session in folder.glob('*session*.json'):
            try:
                if session.stat().st_size > 20_000_000:
                    continue    # from before: it holds its germination results itself
                files = json.loads(session.read_text(encoding='utf-8')).get('germination_files')
            except (OSError, ValueError, AttributeError):
                return          # never delete what an unreadable session might need
            if isinstance(files, dict):
                keep.update(str(name) for name in files.values())
        for file in folder.glob('germination_*.json'):
            if file.name not in keep:
                file.unlink(missing_ok=True)

    @staticmethod
    def _read_germination_files(session, folder):
        """Put the results from the session's germination files into session['germination_results']."""
        files = session.get('germination_files')
        if not isinstance(files, dict):
            return
        results = session.get('germination_results')
        if not isinstance(results, dict):
            results = session['germination_results'] = {}
        for pid, name in files.items():
            path = Path(folder) / Path(str(name)).name
            try:
                with open(path, encoding='utf-8') as file:
                    result = json.load(file)
            except (OSError, ValueError) as e:
                print(f'[Session germination] {pid}: {e}')
                continue
            if isinstance(result, dict):
                result['_file'] = str(path.resolve())
                results[pid] = result

    def _restore_germination_results(self, saved):
        if not isinstance(saved, dict):
            return
        measurement_fields = SeedMeasurement.__dataclass_fields__
        for pid, result in saved.items():
            if pid not in self.experiment.plates or not self.plate_seeds.get(pid):
                continue
            try:
                frames = self._tracking_frames(pid)
                if result['frames'] != [Path(frame.path).name for frame in frames]:
                    continue
                germ = {int(sid): GerminationResult(**row) for sid, row in result['seeds'].items()}
                seeds = {s['id'] for s in self.plate_seeds[pid]}
                if germ.keys() != seeds or {int(sid) for sid in result['measurements']} != seeds:
                    continue
                series = {}
                for sid, rows in result['measurements'].items():
                    if [row['frame_idx'] for row in rows] != [frame.frame_idx for frame in frames]:
                        break
                    series[int(sid)] = []
                    for row in rows:
                        m = SeedMeasurement(**{key: value for key, value in row.items()
                                               if key in measurement_fields})
                        if m.extent_px is not None:
                            m.extent_px = np.asarray(m.extent_px)
                        for attribute in ('contour_disp', 'area_cm2', 'perim_cm', 'measurement_source'):
                            if attribute in row:
                                setattr(m, attribute, row[attribute])
                        series[int(sid)].append(m)
                else:
                    self.plate_germ[pid] = germ
                    self.plate_meas[pid] = series
                    settings = result.get('settings')
                    if isinstance(settings, dict):
                        self._track_settings[pid] = settings
                    if result.get('_file'):
                        # Read from a germination results file: the next autosaves refer to it again.
                        self._germ_files[pid] = {
                            'germ': germ, 'measurements': series, 'path': Path(result['_file']),
                            'key': self._fingerprint(self._track_settings.get(pid, {}).copy(), result['frames'])}
            except (AttributeError, TypeError, ValueError, KeyError) as exc:
                print(f'[Session germination] {pid}: {exc}')

    @staticmethod
    def _write_session(path, session):
        temp = None
        try:
            with NamedTemporaryFile(mode='w', encoding='utf-8', dir=path.parent, delete=False) as file:
                temp = Path(file.name)
                json.dump(session, file, default=lambda value: value.tolist())
            temp.replace(path)
        finally:
            if temp is not None:
                temp.unlink(missing_ok=True)

    def _autosave_session(self, make_snapshot=False):
        """Save latest_session.json continuously and optional timestamped snapshots."""
        try:
            session_dir = self._session_dir()
            if session_dir is None:
                return
            session = self._collect_session_data(inline_germination=False)
            if session is None:
                return
            session['germination_files'] = self._germination_files(session_dir)
            latest_path = session_dir / 'latest_session.json'
            self._write_session(latest_path, session)

            if make_snapshot:
                stamp = datetime.now().strftime('%Y-%m-%d_%H-%M-%S_%f')
                self._write_session(session_dir / f'session_{stamp}.json', session)

        except Exception as e:
            print(f'[Session autosave] {e}')

    def _unsaved_assays(self):
        """Assays whose charts and tables changed since they were last saved; the subclass knows them."""
        return {}

    def _on_window_close(self):
        """Save latest session and timestamped snapshot before closing the GUI."""
        unsaved = self._unsaved_assays()
        if unsaved and not self._closing:
            answer = messagebox.askyesnocancel(
                'Unsaved results', f'{", ".join(unsaved)} changed since the last save.\n\n'
                'Save results before closing?', parent=self)
            if answer is None:
                return
            if answer:
                for save in unsaved.values():
                    save()
        if self._assay_inputs_locked() or self._assay_save_jobs:
            if not self._closing:
                self._closing = True
                self.after(200, self._finish_close)
            return
        self._finish_close()

    def _finish_close(self):
        if self._assay_inputs_locked() or self._assay_save_jobs:
            self.after(200, self._finish_close)
            return
        if not getattr(self, '_close_saved', False):
            self._close_saved = True
            self._autosave_session(make_snapshot=True)
        if self._germ_file_writes:
            # Germination results still being written: closing now would lose them.
            if not getattr(self, '_close_title', None):
                self._close_title = self.title()
                self.title(f'{self._close_title} - saving germination results before closing…')
            self.after(200, self._finish_close)
            return
        if self.experiment:
            self._prune_germination_files((self._analysis_dir() / SESSION_FOLDER).resolve())
        self.destroy()

    # ══════════════════════════════════════════════════════════════════
    # SESSION SAVE / LOAD
    # ══════════════════════════════════════════════════════════════════
    def _restore_drift_session(self, session):
        settings = session.get('use_drift_corrected_by_plate')
        legacy = session.get('use_drift_corrected', True)
        self._use_drift_by_plate = {
            pid: (settings.get(pid, True) if isinstance(settings, dict) else legacy) is not False
            for pid in self.experiment.plates
        }
        completed = set()
        for pid, saved in session.get('drift_results', {}).items():
            plate = self.experiment.plates.get(pid)
            saved_frames = saved.get('frames')
            if not plate or not saved_frames:
                continue
            try:
                indices = {Path(f.path).name: f.frame_idx for f in plate.frames}
                frame_map = [indices[name] for name in saved_frames]
                n = len(frame_map)
                warps = [np.asarray(w, dtype=np.float64) for w in saved['warps']]
                if len(warps) != n or any(w.shape not in ((2, 3), (3, 3))
                                          or not np.isfinite(w).all() for w in warps):
                    continue
                result = DriftResult(len(plate.frames))
                for idx, warp in zip(frame_map, warps):
                    result.warps[idx] = warp
                for key in ('frame_status', 'frame_model', 'cc', 'tx_full', 'ty_full'):
                    values = list(saved[key])
                    if len(values) != n:
                        raise ValueError(f'Invalid registration data for {pid}')
                    series = getattr(result, key)
                    for idx, value in zip(frame_map, values):
                        series[idx] = value
                ref = saved['reference_idx']
                if ref is not None and (not isinstance(ref, int) or not 0 <= ref < n
                                        or result.frame_status[frame_map[ref]] != 'Reference'):
                    continue
                result.reference_idx = frame_map[ref] if ref is not None else None
            except (TypeError, ValueError, KeyError):
                continue
            self.drift_results[pid] = result
            plate.warps = result.warps
            plate.drift_ok = 'Registered' in result.frame_status
            if len(set(frame_map)) == len(plate.frames):
                completed.add(pid)
            chosen = session.get('drift_references', {}).get(pid)
            if isinstance(chosen, int) and 0 <= chosen < n:
                self._drift_references[pid] = frame_map[chosen]
        if completed and completed == {pid for pid, plate in self.experiment.plates.items()
                                       if plate.frames}:
            self._drift_progress['value'] = 100
            self._drift_progress_text.set('Drift-correction is complete')
        self._drift_load_plate()

    def _load_session(self):
        if self._loading_experiment or self._assay_inputs_locked():
            return
        path = filedialog.askopenfilename(
            title='Load session',
            filetypes=[('JSON', '*.json')]
        )
        if not path:
            return
        self._load_session_file(Path(path))

    def _load_session_file(self, path):
        path = Path(path)
        try:
            with open(path) as f:
                session = json.load(f)
        except Exception as e:
            messagebox.showerror('Session load error', str(e))
            return

        # Support both older sessions:
        #   {'folder': ...}
        # and exported/newer sessions:
        #   {'experiment': {'folder': ...}}
        exp_info = session.get('experiment', {}) if isinstance(session.get('experiment', {}), dict) else {}
        folder = session.get('folder') or exp_info.get('folder') or ''

        folder_path = Path(folder) if folder else None

        # If the experiment folder moved, recover it from where the session file sits in it.
        if not folder_path or not folder_path.exists():
            if path.parent.name == SESSION_FOLDER and path.parent.parent.name == ANALYSIS:
                candidate = path.parent.parent.parent
            elif path.parent.name in LEGACY_SESSION_FOLDERS:
                candidate = path.parent.parent
            else:
                candidate = None
            if candidate is not None and candidate.exists():
                folder_path = candidate

        if not folder_path or not folder_path.exists():
            selected = filedialog.askdirectory(
                title='Experiment folder moved — select the original experiment folder'
            )
            if not selected:
                return
            folder_path = Path(selected)

        self._begin_experiment_load()

        def worker():
            self._read_germination_files(session, path.parent)
            try:
                exp = load_experiment(str(folder_path))
            except Exception as e:
                self.after(0, self._load_failed, str(e))
                return

            self.experiment = exp

            # Restore scale
            self.px_per_cm = session.get('px_per_cm', exp_info.get('px_per_cm', 0.0))
            p1 = session.get('scale_p1', exp_info.get('scale_p1'))
            p2 = session.get('scale_p2', exp_info.get('scale_p2'))
            self._scale_p1 = tuple(p1) if p1 else None
            self._scale_p2 = tuple(p2) if p2 else None

            # Restore ROIs
            self.plate_rois = {}
            for pid, rois in session.get('plate_rois', {}).items():
                self.plate_rois[pid] = [
                    {
                        'id': r['id'],
                        'name': r['name'],
                        'rect': tuple(r['rect']),
                        'color': r['color'],
                        'condition': str(r.get('condition') or ''),
                        **({'corners': r['corners']} if 'corners' in r else {}),
                    }
                    for r in rois
                ]

            # Restore seeds if present
            self.plate_seeds = {}
            for pid, seeds in session.get('plate_seeds', {}).items():
                # Renumbered on load: sessions from earlier versions may hold another order.
                self.plate_seeds[pid] = number_in_groups([
                    {
                        'id': s.get('id'),
                        'cx': s.get('cx'),
                        'cy': s.get('cy'),
                        'genotype': s.get('genotype', ''),
                        'label': s.get('label', ''),
                        'color': s.get('color', ''),
                        'plate_id': pid,
                        'roi_id': s.get('roi_id', 0),
                        'diameter_px': s.get('diameter_px', 22.0),
                        'area_px': s.get('area_px', 380.0),
                        'excluded': s.get('excluded') is True,
                    }
                    for s in seeds
                ])

            def finish_load():
                self.separate_conditions.set(session.get('separate_conditions') is True)
                self._on_exp_loaded()
                self._restore_drift_session(session)
                self._restore_growth_session(session.get('growth_change'), exp.plates)
                germination_params = session.get('germination_params', {})
                if not isinstance(germination_params, dict):
                    germination_params = {}
                if germination_params.get('method') == 'attached_growth':
                    self._persist_var.set(germination_params.get('persist_n', DEFAULT_PERSIST_N))
                    self._perim_var.set(germination_params.get('perim_thresh', DEFAULT_PERIM_THRESH))
                    if self._track_parameters() is None:
                        self._persist_var.set(DEFAULT_PERSIST_N)
                        self._perim_var.set(DEFAULT_PERIM_THRESH)
                saved_results = session.get('germination_results')
                self._restore_frame_ranges(self._track_ranges, germination_params.get('frame_ranges'), exp.plates,
                                           saved_results if isinstance(saved_results, dict) else ())
                self._restore_germination_results(saved_results)
                self._refresh_track_progress()

                plates = sorted(exp.plates.keys())

                self._drift_plate_combo.set_plates(plates)
                self._seed_plate_combo.set_plates(plates)
                if plates:
                    self._seed_plate_var.set(next((pid for pid in plates if self.plate_seeds.get(pid)), plates[0]))
                self._show_track_range()

                self._autosave_session()

            self.after(0, finish_load)
            self._preload_experiment(exp)

        threading.Thread(target=worker, daemon=True).start()


class Storage:
    """Sessions and saved results of SpiroApp."""

    def _unsaved_assays(self):
        return {system.name: system.export for system in self.systems.values()
                if getattr(system, 'unsaved', False) and system.results}

    def _autosave_soon(self, delay=1500):
        """Save the session once the user has stopped changing settings for a moment."""
        if self._autosave_job is not None:
            self.after_cancel(self._autosave_job)
        self._autosave_job = self.after(delay, self._autosave_pending)

    def _autosave_pending(self):
        self._autosave_job = None
        self._autosave_session()

    def _load_session(self):
        if not self.inputs_locked():
            super()._load_session()

    def _load_session_file(self, path):
        self._restored_session = Path(path)
        super()._load_session_file(path)

    def _show_restored_session(self, path):
        """Say what a loaded session brought back, and show the drift-corrected view with the crop."""
        exp = self.experiment
        if exp is None:
            return
        parts = [f'scale {self.px_per_cm:.1f} px/cm' if self.px_per_cm else 'no scale']
        drifted = [pid for pid, result in self.drift_results.items() if result.reference_idx is not None]
        parts.append(f'drift correction for {len(drifted)} of {len(exp.plates)} plates' if drifted
                     else 'no drift correction')
        if self._stack_crop_state and self._stack_crop_state.get('enabled'):
            parts.append('crop')
        seeds = sum(len(seeds) for seeds in self.plate_seeds.values())
        if seeds:
            parts.append(f'{seeds} seeds')
        if self.plate_germ:
            parts.append(f'germination results for {len(self.plate_germ)} plates')
        for system in self.systems.values():
            if system.results:
                parts.append(f'{system.name.lower()} for {len(system.results)} plates')
        self._load_var.set(f'Session restored ({path.name}): {", ".join(parts)}.')
        if drifted:
            self._drift_progress_text.set(f'Session restored: {", ".join(parts)}')
            self._setup_sidebar._set_open(self._drift_step, True)
            self._setup_preview(True)
        self._show_setup_footer()

    def _session_dir(self):
        if self.experiment:
            folder = self._analysis_dir() / SESSION_FOLDER
            folder.mkdir(parents=True, exist_ok=True)
            return folder

    def _collect_session_data(self, inline_germination=True):
        snapshot = super()._collect_session_data(inline_germination)
        if snapshot is not None:
            snapshot['growth_change']['v2_assays'] = {key: assay.setup() for key, assay in self.systems.items()}
            snapshot['growth_change']['normalization'] = {'default': self.growth_normalization_default,
                                                          'overrides': self.growth_normalization_overrides.copy()}
            snapshot['setup_edits'] = {'grayscale_night': self._night_grayscale.get(),
                                       'save_corrected_stacks': self._export_corrected_stacks.get(),
                                       'stack_format': self._stack_format.get(),
                                       'crop': dict(self._stack_crop_state) if self._stack_crop_state else None}
            snapshot['seed_segmentation'] = dict(self._germ_segmentation.current)
        return snapshot

    def _restore_drift_session(self, session):
        # Restored before the germination results, which are current only with these settings.
        self._germ_segmentation.set(session.get('seed_segmentation'))
        edits = session.get('setup_edits', {})
        if isinstance(edits, dict):
            self._night_grayscale.set(edits.get('grayscale_night') is True)
            self._export_corrected_stacks.set(edits.get('save_corrected_stacks') is True)
            self._stack_format.set(edits.get('stack_format') if edits.get('stack_format') in STACK_FORMATS
                                   else 'TIFF')
            crop = edits.get('crop')
            if not isinstance(crop, dict):
                # Older sessions stored one crop per plate; use the first as the experiment crop.
                older = edits.get('crop_rois')
                crop = next((saved for saved in older.values() if isinstance(saved, dict)), None) \
                    if isinstance(older, dict) else None
            if isinstance(crop, dict):
                try:
                    x0, y0, x1, y1 = map(float, crop['roi'])
                except (KeyError, TypeError, ValueError):
                    pass
                else:
                    if 0 <= x0 < x1 <= 1 and 0 <= y0 < y1 <= 1:
                        self._stack_crop_state = {'roi': (x0, y0, x1, y1), 'enabled': crop.get('enabled') is not False}
        super()._restore_drift_session(session)
        self._update_crop_controls()
        self._crop_changed()

    def _restore_growth_session(self, saved, plates):
        if isinstance(saved, dict):
            default, overrides = load_growth_normalization(saved, plates)
            self.growth_normalization_default = default
            self.growth_normalization_overrides = overrides
            settings = saved.get('v2_assays', {})
            for key, system in self.systems.items():
                system.restore(settings.get(key), plates)
                system.switch()
                # After the rest of the session (germination, drift) is restored: the cache key depends on it.
                self.after_idle(system.load_cached)

    def _restore_germination_results(self, saved):
        super()._restore_germination_results(saved)
        self._show_germ_segmentation_note()
        self.after_idle(self._seed_switch_plate)

    @staticmethod
    def _superseded_save(folder, settings):
        """The newest save in folder when the new save holds all of it unchanged, as (folder, identity); else None.

        Analysing plate after plate then grows one save instead of piling up overlapping ones, while a save
        whose settings or plate results differ from the new one stays as history.
        """
        saves = stamped_saves(folder)
        if not saves:
            return None
        previous = saves[0]
        if previous.is_symlink() or previous.resolve() != Path(folder).resolve() / previous.name:
            return None
        try:
            original = previous.stat()
            saved = json.loads(saved_file(previous, 'settings.json').read_text(encoding='utf-8-sig'))
        except (OSError, ValueError):
            return None
        if not isinstance(saved, dict) or not isinstance(saved.get('plate_fingerprints'), dict):
            return None
        per_plate = ('processed_plates', 'plate_fingerprints')
        same_settings = ({k: v for k, v in saved.items() if k not in per_plate}
                         == json.loads(json.dumps({k: v for k, v in settings.items() if k not in per_plate})))
        new = settings['plate_fingerprints']
        if same_settings and all(new.get(pid) == value for pid, value in saved['plate_fingerprints'].items()):
            return previous.resolve(), (original.st_dev, original.st_ino, original.st_mtime_ns)
        return None

    @staticmethod
    def _fingerprint(*data):
        """A short digest of a plate's saved results, to tell whether a later save changed them."""
        text = json.dumps(data, sort_keys=True, default=str)
        return hashlib.sha1(text.encode('utf-8')).hexdigest()

    def _save_assay_snapshot(self, assay, write, fingerprints, progress=False, settings=None):
        """Run write(stage) in the background into a new timestamped folder of the assay's tab folder;
        with progress, write(stage, report) reports (done, total).

        fingerprints maps each saved plate to _fingerprint() of its results.
        """
        info = next((pane.saving for pane in self.systems.values() if pane.name == assay), self._germ_save)
        exp = self.experiment
        if settings is None:
            settings = self._assay_settings(assay)
        settings['processed_plates'] = sorted(fingerprints)
        settings['plate_fingerprints'] = dict(fingerprints)
        if assay in self._assay_save_jobs:
            self._assay_save_queue[assay] = exp, write, fingerprints, progress, settings
            return
        slug = next(key for key, name in ASSAYS.items() if name == assay)
        folder = self._analysis_dir() / ASSAY_FOLDERS[slug]
        replacement = self._superseded_save(folder, settings)
        try:
            coverage = growth_plate_coverage(fingerprints, len(exp.plates)) if fingerprints else ''
        except ValueError:      # plate folders not named plate1, plate2, …
            coverage = ''
        self._assay_save_jobs[assay] = exp
        info.start('Saving results…')
        inner = write

        def write(stage, *report):
            # The settings go with the session and masks into Session parameters.
            parameters = stage / PARAMETERS
            parameters.mkdir(exist_ok=True)
            (parameters / 'settings.json').write_text(json.dumps(settings, indent=2), encoding='utf-8')
            inner(stage, *report)

        def report(done, total):
            # Called from the saving thread between steps. While tracking runs, saving waits here, so tracking
            # gets the whole computer and the save carries on where it stopped once tracking is done.
            if self._tracking_running():
                self.after(0, info.paused)
                while self._tracking_running() and not self._closing:
                    time.sleep(0.5)
            self.after(0, info.update, done, total)

        def finish(error, name=''):
            self._assay_save_jobs.pop(assay, None)
            if self.experiment is exp:
                info.finish('Saving failed' if error else f'Results saved in {folder.name}/{name}')
                if error:
                    messagebox.showerror('Export failed', error, parent=self)
            else:
                info.finish()
            queued = self._assay_save_queue.pop(assay, None)
            if queued and queued[0] is self.experiment:
                self._save_assay_snapshot(assay, *queued[1:])

        def worker():
            try:
                with self._assay_output(folder, replacement, coverage) as (stage, out):
                    if progress:
                        write(stage, report)
                    else:
                        write(stage)
            except Exception as error:
                self.after(0, finish, str(error))
            else:
                self.after(0, finish, None, out.name)

        threading.Thread(target=worker, daemon=True).start()

    def _tracking_running(self):
        return self._system_job is not None or self._track_job is not None

    def _finish_close(self):
        if self.inputs_locked():
            self.after(200, self._finish_close)
            return
        if self._autosave_job is not None:
            # The final save below includes the pending one.
            self.after_cancel(self._autosave_job)
            self._autosave_job = None
        super()._finish_close()
