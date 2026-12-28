"""Zero-copy ctypes bindings for libzams ABI 2. Set ZAMS_LIB before import."""

import ctypes as _ct
from concurrent import futures as _futures
from contextlib import ExitStack as _ExitStack, contextmanager as _contextmanager
from dataclasses import dataclass as _dataclass, field as _field
import json as _json
import math as _math
import os as _os
import queue as _queue
import sys as _sys
import threading as _threading
import typing as _typing
import weakref as _weakref

try:
    from numpy import frombuffer as _frombuffer
except ImportError:
    _frombuffer = None

ZAMS_ABI_VERSION = 2
ZAMS_OK = 0
ZAMS_E_INVALID_ARG = 1
ZAMS_E_UNSUPPORTED = 2
ZAMS_E_PARSE = 3
ZAMS_E_SOLVE = 4
ZAMS_E_PANIC = 5
ZAMS_E_NOT_FOUND = 6

_ANALYSES = {"op": 1, "dc": 2, "ac": 3, "tran": 4, "sp": 5, "noise": 6}


class ZamsError(RuntimeError):
    """Native failure with the int32 status from zams.h."""

    def __init__(self, status, message):
        self.status = status
        super().__init__(message)

    def __reduce__(self):
        # Exception.args holds just the message so str(error) stays readable.
        return type(self), (self.status, *self.args), self.__dict__


_double_p = _ct.POINTER(_ct.c_double)


_u32, _u64, _size = _ct.c_uint32, _ct.c_uint64, _ct.c_size_t
_f64, _text = _ct.c_double, _ct.c_char_p
ZAMS_GROUND = _size(-1).value


class _Noise(_ct.Structure):
    _fields_ = [("struct_size", _size), ("noise_fmax", _f64), ("noise_seed", _u64),
                ("noise_scale", _f64), ("noise_flicker", _u32)]


class _Watch(_ct.Structure):
    _fields_ = [("struct_size", _size), ("probe", _text), ("kind", _u32),
                ("rising", _u32), ("level", _f64), ("after_t", _f64),
                ("deadline", _f64), ("band", _f64), ("hold_duration", _f64)]


class _Edit(_ct.Structure):
    _fields_ = [("name", _text), ("value", _f64)]


class _Mfmc(_ct.Structure):
    _fields_ = [("struct_size", _size), ("seed", _u64), ("n_pilot", _size),
                ("budget", _f64), ("rho_min", _f64), ("sigma", _double_p),
                ("dimension", _size), ("tiers", _u32), ("threads", _u32)]


class _Mpp(_ct.Structure):
    _fields_ = [("struct_size", _size), ("design", _double_p), ("design_len", _size),
                ("dimension", _size), ("start_radius", _f64), ("delta_beta_tol", _f64),
                ("threads", _u32)]


class _Device(_ct.Structure):
    _fields_ = [("block", _size), ("p", _size), ("n", _size), ("kind", _u32),
                ("values", _f64 * 7)]


class _Port(_ct.Structure):
    _fields_ = [("from_block", _size), ("from_node", _size), ("to_block", _size),
                ("to_node", _size), ("value", _f64), ("reciprocal", _u32)]


class _Graph(_ct.Structure):
    _fields_ = [("struct_size", _size), ("nodes", _ct.POINTER(_size)),
                ("block_count", _size), ("devices", _ct.POINTER(_Device)),
                ("device_count", _size), ("ports", _ct.POINTER(_Port)),
                ("port_count", _size)]


_Measure = _ct.CFUNCTYPE(_ct.c_int32, _ct.c_void_p, _u32, _u64, _double_p, _size,
                         _double_p, _double_p)
_Margin = _ct.CFUNCTYPE(_ct.c_int32, _ct.c_void_p, _double_p, _size, _double_p, _size,
                        _double_p, _double_p, _double_p)


def _load():
    default = {"win32": "zams.dll", "darwin": "libzams.dylib"}.get(
        _sys.platform, "libzams.so"
    )
    lib = _ct.CDLL(_os.environ.get("ZAMS_LIB", default))

    def bind(name, result, *args):
        f = getattr(lib, "zams_" + name)
        f.argtypes = args
        f.restype = result
        return f

    version = bind("abi_version", _ct.c_uint32)()
    if version != ZAMS_ABI_VERSION:
        raise ImportError(f"libzams ABI {version}, expected {ZAMS_ABI_VERSION}")

    status, handle, size = _ct.c_int32, _ct.c_void_p, _ct.c_size_t
    out, text = _ct.POINTER(handle), _ct.c_char_p
    bind("session_open", status, _ct.c_uint32, out)
    bind("session_clone", status, handle, size, out)
    bind("session_close", status, handle)
    bind("last_error", text, handle)
    bind("session_source_text", status, handle, text, size)
    bind("session_source_file", status, handle, text)
    bind("session_set_param", status, handle, text, _ct.c_double)
    bind("session_set_temp", status, handle, _ct.c_double)
    for mode in _ANALYSES:
        bind("session_run_" + mode, status, handle, out)
    bind("result_vector_count", size, handle)
    bind("result_vector_name", text, handle, size)
    bind("result_vector_view", status, handle, text, _ct.POINTER(_double_p),
         _ct.POINTER(size))
    bind("result_free", status, handle)
    if bind("ground", size)() != ZAMS_GROUND:
        raise ImportError("libzams ground sentinel mismatch")
    sizeof = bind("abi_sizeof", size, _u32)
    layouts = (_Noise, _Watch, _Edit, _Mfmc, _Mpp, _Graph, _Device, _Port)
    for index, layout in enumerate(layouts, 1):
        if sizeof(index) != _ct.sizeof(layout):
            raise ImportError(f"libzams size mismatch for {layout.__name__}")
    noise, watch = _ct.POINTER(_Noise), _ct.POINTER(_Watch)
    # Older ABI 2 builds can still serve the original methods.
    if hasattr(lib, "zams_session_eval"):
        bind("session_eval", status, handle, _u32, _u32, noise, out)
        bind("session_patch_param", status, handle, text, _f64)
        bind("session_patch_params", status, handle, _ct.POINTER(_Edit), size)
    if hasattr(lib, "zams_session_op_sens"):
        bind("session_op_sens", status, handle, text, _ct.POINTER(text), size, out)
    bind("result_json", text, handle)
    bind("session_run_tran_noise", status, handle, noise, out)
    bind("session_run_watch", status, handle, watch, noise, out)
    bind("session_snapshot", status, handle, _f64, _ct.POINTER(text), size, noise,
         _ct.POINTER(_u64))
    bind("snapshot_free", status, _u64)
    outputs = (out, _ct.POINTER(_ct.c_char), size)
    bind("snapshot_fork", status, _u64, _ct.POINTER(_Edit), size, watch, *outputs)
    bind("mfmc", status, _ct.POINTER(_Mfmc), _Measure, handle, *outputs)
    bind("danskin_mpp", status, _ct.POINTER(_Mpp), _Margin, handle, *outputs)
    bind("delta_eco", status, _ct.POINTER(_Graph), _ct.POINTER(_Graph),
         _f64, size, _u32, *outputs)
    return lib


_lib = _load()
_solver_thread = _threading.local()


def _parallel_call(func, *args):
    # Native worker pools are cached on the calling thread. After fork that
    # thread retains the cache but none of its workers. New threads start clean.
    pid = _os.getpid()
    if not hasattr(_solver_thread, "pid"):
        _solver_thread.pid = pid
    if _solver_thread.pid == pid:
        return func(*args)
    # Join before releasing the session lock, even on a Python interruption.
    with _futures.ThreadPoolExecutor(1) as worker:
        return worker.submit(func, *args).result()


def _extension(name):
    func = getattr(_lib, "zams_session_" + name, None)
    if func is None:
        raise ZamsError(ZAMS_E_UNSUPPORTED, f"libzams lacks session {name} support")
    return func


def _string(s):
    if not isinstance(s, str) or not s or "\0" in s:
        raise ZamsError(ZAMS_E_INVALID_ARG, "expected a nonempty string without NUL")
    try:
        return s.encode("utf-8")
    except UnicodeError as exc:
        raise ZamsError(ZAMS_E_INVALID_ARG, "expected UTF-8 text") from exc


def _number(value):
    try:
        return float(value)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ZamsError(ZAMS_E_INVALID_ARG, "expected a number") from exc


def _release_if_set(release, handle):
    if handle:
        return release(handle)


class _Owner:
    def _init_handle(self, release, kind=_ct.c_void_p):
        # Arm cleanup before C writes the pointer, even if Python is interrupted
        # as the call returns. A failed call leaves this slot null.
        self._handle = kind()
        self._finalizer = _weakref.finalize(self, _release_if_set, release, self._handle)
        # Daemon threads may still be in C and exit handlers may read views.
        self._finalizer.atexit = False

    def __copy__(self):
        raise TypeError("native handles cannot be copied")

    def __deepcopy__(self, memo):
        raise TypeError("native handles cannot be copied")


class ZamsResult(_Owner):
    """Immutable numeric columns, independent of the session that ran them."""

    def __init__(self):
        raise TypeError("use a session run method to create a result")

    @classmethod
    def _empty(cls):
        self = object.__new__(cls)
        self._init_handle(_lib.zams_result_free)
        return self

    @property
    def names(self):
        """Column names in CLI order, including axes and real/imag pairs."""
        h = self._handle
        return tuple(_lib.zams_result_vector_name(h, i).decode("utf-8")
                     for i in range(_lib.zams_result_vector_count(h)))

    @property
    def report(self):
        """Return a detached dictionary, or None for an ordinary plot."""
        raw = _lib.zams_result_json(self._handle)
        if raw is None:
            return None
        return _json.loads(raw, parse_float=_finite, parse_constant=_finite)

    def vector(self, name):
        """Return a read-only float64 ndarray or a native double memoryview."""
        ptr, count = _double_p(), _ct.c_size_t()
        status = _lib.zams_result_vector_view(
            self._handle, _string(name), _ct.byref(ptr), _ct.byref(count)
        )
        if status:
            raise ZamsError(status, f"cannot read vector {name!r}")

        # Pin the result on the buffer exporter. A slice can outlive the
        # original view, but still keeps the exporter (and its owner) alive.
        buffer = (_ct.c_double * count.value).from_address(_ct.addressof(ptr.contents))
        buffer._result = self
        view = memoryview(buffer).cast("B").cast("d").toreadonly()
        return view if _frombuffer is None else _frombuffer(view, dtype="float64")


class ZamsSession(_Owner):
    """A reusable SPICE deck with its own 1..20 worker budget."""

    def __init__(self, threads=1, *, verify_cold=False):
        self._prepare(threads, verify_cold)
        status = _lib.zams_session_open(threads, _ct.byref(self._handle))
        if status:
            raise ZamsError(status, "cannot open session")

    def _prepare(self, threads, verify_cold):
        if type(threads) is not int or not 1 <= threads <= 20:
            raise ZamsError(ZAMS_E_INVALID_ARG, "expected 1..20 workers")
        self._threads = threads
        self._verify_cold = bool(_flag(verify_cold))
        if self._verify_cold:
            _extension("eval")
        self._lock = _threading.Lock()
        self._init_handle(_lib.zams_session_close)

    def clone(self, threads=1):
        """Share the loaded deck and copy current overrides into a new session."""
        child = object.__new__(ZamsSession)
        child._prepare(threads, self._verify_cold)
        try:
            self._call(_lib.zams_session_clone, threads, _ct.byref(child._handle))
            return child
        except BaseException:
            child._finalizer()
            raise

    def __enter__(self):
        self._require_open()
        return self

    def __exit__(self, exc_type, exc, tb):
        self.close()

    def _require_open(self):
        if not self._finalizer.alive:
            raise ZamsError(ZAMS_E_INVALID_ARG, "session is closed")

    def close(self):
        """Release this session. Existing results and views remain valid."""
        with self._lock:
            status = self._finalizer()
            if status:
                raise ZamsError(status, "cannot close session")

    def _call(self, func, *args):
        # CDLL releases the GIL. Serialize access to this handle and its
        # borrowed error message, while allowing independent sessions to run.
        with self._lock:
            self._require_open()
            if self._threads > 1:
                status = _parallel_call(func, self._handle, *args)
            else:
                status = func(self._handle, *args)
            if status:
                detail = _lib.zams_last_error(self._handle) or b"libzams error"
                raise ZamsError(status, detail.decode("utf-8"))

    def source_text(self, spice_text):
        """Load a self-contained SPICE string, clearing edits on success."""
        data = _string(spice_text)
        self._call(_lib.zams_session_source_text, data, len(data))

    def source_file(self, path):
        """Load a SPICE file and its eager includes once."""
        try:
            path = _os.fspath(path)
        except TypeError as exc:
            raise ZamsError(ZAMS_E_INVALID_ARG, "expected a file path") from exc
        self._call(_lib.zams_session_source_file, _string(path))

    def set_param(self, name, value):
        self._call(_lib.zams_session_set_param, _string(name), _number(value))

    def set_temp(self, temp_c):
        self._call(_lib.zams_session_set_temp, _number(temp_c))

    def patch_param(self, name, value):
        """Validate and commit one absolute root parameter or temperature."""
        self._call(_extension("patch_param"), _string(name), _finite(value))

    def patch_params(self, params):
        """Commit a mapping of root parameters and optional temp atomically."""
        edits = _edits(params)
        self._call(_extension("patch_params"), edits, len(edits))

    def _run(self, func, *args):
        result = ZamsResult._empty()
        try:
            self._call(func, *args, _ct.byref(result._handle))
            return result
        except BaseException:
            # A traceback may retain the wrapper indefinitely.
            result._finalizer()
            raise

    def eval(self, analysis, *, verify_cold=False, noise=None):
        """Run an analysis, optionally certifying every vector against a fresh parse."""
        if analysis not in _ANALYSES:
            raise ValueError(f"unknown analysis {analysis!r}")
        if noise is not None and analysis != "tran":
            raise ZamsError(ZAMS_E_INVALID_ARG, "transient noise requires tran")
        if _flag(verify_cold) or self._verify_cold:
            return self._run(_extension("eval"), _ANALYSES[analysis], 1, _noise(noise))
        if noise is not None:
            return self._run(_lib.zams_session_run_tran_noise, _noise(noise))
        return self._run(getattr(_lib, "zams_session_run_" + analysis))

    def run_op(self, *, verify_cold=False):
        return self.eval("op", verify_cold=verify_cold)

    def op_sens(self, probe, params=None):
        """Return signed OP derivatives in request order, or all flattened axes.

        Use a node name, v(node) or v(node,ref). Each entry holds the nominal
        parameter, dV/dp and (p/V)*dV/dp (None when V is zero).
        """
        names = None
        if params is not None:
            keys = _bounded(params, 1024)
            if not keys:
                raise ZamsError(ZAMS_E_INVALID_ARG, "expected at least one parameter")
            names = (_text * len(keys))(*map(_string, keys))
        result = self._run(_extension("op_sens"), _string(probe), names,
                           0 if names is None else len(names))
        rows = {}
        for name in result.names:
            values = tuple(map(float, result.vector(name)))
            if len(values) not in (2, 3) or not all(map(_math.isfinite, values)):
                raise ZamsError(ZAMS_E_SOLVE, "invalid OP sensitivity result")
            rows[name] = {"nominal": values[0], "sensitivity": values[1],
                          "normalized": values[2] if len(values) == 3 else None}
        return rows

    def run_dc(self, *, verify_cold=False):
        return self.eval("dc", verify_cold=verify_cold)

    def run_tran(self, *, noise_fmax=None, noise_seed=0, noise_scale=1.0,
                 noise_flicker=False, verify_cold=False):
        """Use the print grid by default. Typed noise returns accepted samples."""
        if noise_fmax is None:
            if (_uint(noise_seed) or _finite(noise_scale) != 1.0
                    or _flag(noise_flicker)):
                raise ZamsError(ZAMS_E_INVALID_ARG, "noise options require noise_fmax")
            return self.eval("tran", verify_cold=verify_cold)
        cfg = TransientNoise(noise_fmax, noise_seed, noise_scale, noise_flicker)
        return self.eval("tran", verify_cold=verify_cold, noise=cfg)

    def run_watch(self, watch, *, noise=None):
        """Run from bias until irreversible failure or the transient stop."""
        return self._run(_lib.zams_session_run_watch, _watch(watch), _noise(noise)).report

    def snapshot(self, t_fork, editable=(), *, noise=None):
        """Capture a COW prefix with optional editable R or DC I elements."""
        names = _bounded(editable, 1024)
        inputs = (_text * len(names))(*map(_string, names))
        mark = object.__new__(ZamsSnapshot)
        mark._init_handle(_lib.zams_snapshot_free, _u64)
        try:
            self._call(_lib.zams_session_snapshot, _finite(t_fork), inputs, len(inputs),
                       _noise(noise), _ct.byref(mark._handle))
            return mark
        except BaseException:
            mark._finalizer()
            raise

    def run_ac(self, *, verify_cold=False):
        return self.eval("ac", verify_cold=verify_cold)

    def run_sp(self, *, verify_cold=False):
        """Return the .sp frequency grid and complex S/Y/Z matrix columns."""
        return self.eval("sp", verify_cold=verify_cold)

    def run_noise(self, *, verify_cold=False):
        """Return .noise input/output PSDs and cumulative RMS noise."""
        return self.eval("noise", verify_cold=verify_cold)

    sp = run_sp
    noise = run_noise


@_dataclass(frozen=True)
class ZamsTask:
    """One analysis with absolute edits relative to the original deck."""

    analysis: str = "op"
    params: _typing.Mapping[str, float] = _field(default_factory=dict)
    temp: _typing.Optional[float] = None


_T = _typing.TypeVar("_T")


@_dataclass(frozen=True)
class ZamsTaskResult(_typing.Generic[_T]):
    """The zero-based input position and its independently owned result."""

    index: int
    result: _T


def _sweep_task(task, analysis):
    # Snapshot mappings on the submitting thread. A producer may reuse a dict.
    if isinstance(task, ZamsTask):
        return ZamsTask(task.analysis, dict(task.params), task.temp)
    if not isinstance(task, _typing.Mapping):
        raise TypeError("expected a ZamsTask or a parameter mapping")
    fields = dict(task)
    analysis = fields.pop("analysis", analysis)
    temp = fields.pop("temp", None)
    if "params" in fields:
        params = dict(fields.pop("params"))
        if fields:
            raise ValueError(f"unknown task fields: {list(fields)}")
    else:
        params = fields
    return ZamsTask(analysis, params, temp)


class _PoolWorker:
    def __init__(self, template, threads):
        self.template = template
        self.threads = threads
        self.session = template.clone(threads)
        self.edits = set()

    def close(self):
        self.session.close()

    def run(self, index, func, item):
        if func is None:
            if item.analysis not in _ANALYSES:
                raise ValueError(f"unknown analysis {item.analysis!r}")
            keys = set(item.params)
            if item.temp is not None:
                keys.add("temp")
        else:
            # A user callback may even replace its deck.
            keys = None

        # Reuse a handle only when this task overwrites every previous edit.
        # Remember possible edits before calling C, including partial failures.
        if self.edits is None or not self.edits.issubset(keys or ()):
            previous, self.session = self.session, self.template.clone(self.threads)
            previous.close()
        self.edits = keys
        if func is not None:
            value = func(self.session, item)
        else:
            if keys and hasattr(_lib, "zams_session_patch_params"):
                params = dict(item.params)
                if item.temp is not None:
                    if "temp" in params:
                        raise ZamsError(ZAMS_E_INVALID_ARG, "duplicate parameter temp")
                    params["temp"] = item.temp
                self.session.patch_params(params)
            elif keys:  # Original ABI 2 library
                for name, value in item.params.items():
                    self.session.set_param(name, value)
                if item.temp is not None:
                    self.session.set_temp(item.temp)
            value = self.session.eval(item.analysis)
        return ZamsTaskResult(index, value)


class ZamsSessionPool:
    """Bounded, ordered sweeps over one SPICE string or file path.

    Each task starts with the original deck settings. Results and their views
    outlive the pool. Use a context manager or close() to join the workers.
    """

    def __init__(self, deck_source, workers=1, threads_per_worker=1,
                 isolation="thread", max_in_flight=None, *, verify_cold=False):
        if isolation == "process":
            raise NotImplementedError(
                "process isolation over zams rpc --stdio is deferred to V13-3b")
        if isolation != "thread":
            raise ValueError("isolation must be 'thread' or 'process'")
        if type(workers) is not int or workers < 1:
            raise ValueError("workers must be a positive integer")
        if type(threads_per_worker) is not int or not 1 <= threads_per_worker <= 20:
            raise ValueError("threads_per_worker must be an integer in 1..20")
        if workers * threads_per_worker > (_os.cpu_count() or 1):
            raise ValueError("workers * threads_per_worker exceeds os.cpu_count()")
        if max_in_flight is None:
            max_in_flight = 2 * workers
        if type(max_in_flight) is not int or max_in_flight < 1:
            raise ValueError("max_in_flight must be a positive integer")
        self._limit = max_in_flight
        self._lock = _threading.Lock()
        self._active = _threading.local()
        self._available = _queue.SimpleQueue()
        with _ExitStack() as stack:
            template = stack.enter_context(ZamsSession(threads_per_worker, verify_cold=verify_cold))
            if isinstance(deck_source, str) and ("\n" in deck_source or "\r" in deck_source):
                template.source_text(deck_source)
            else:
                template.source_file(deck_source)
            for _ in range(workers):
                worker = _PoolWorker(template, threads_per_worker)
                stack.callback(worker.close)
                self._available.put(worker)
            self._executor = stack.enter_context(_futures.ThreadPoolExecutor(workers))
            self._resources = stack.pop_all()

    def _require_open(self):
        if self._resources is None:
            raise RuntimeError("session pool is closed")

    def __enter__(self):
        self._require_open()
        return self

    def __exit__(self, exc_type, exc, tb):
        self.close()

    @_contextmanager
    def _guard(self):
        # A submitting iterator owns the lock, and the submitter waits for
        # every worker callback. Neither may wait for this same pool again.
        if getattr(self._active, "busy", False):
            raise RuntimeError("re-entrant call to the same session pool")
        self._active.busy = True
        try:
            yield
        finally:
            self._active.busy = False

    def close(self):
        """Join outstanding calls before releasing any session handles."""
        with self._guard(), self._lock:
            if self._resources is not None:
                self._resources.close()
                self._resources = None

    def run_sweep(self, tasks, analysis="op") -> _typing.List[ZamsTaskResult[ZamsResult]]:
        """Run ZamsTask objects or mappings of params, temp and analysis in order."""
        return self._collect(None, tasks, analysis)

    def sweep_params(self, param_sets, analysis="op", *, verify_cold=False) -> _typing.List[ZamsResult]:
        """Run absolute parameter mappings and return independent plots in input order.

        Each point uses an isolated clone of the original deck. Parameter
        names are literal, including temp in Celsius. Cold checking is additive
        to the pool setting. Errors abort the batch after outstanding work drains.
        """
        if not isinstance(analysis, str) or analysis not in _ANALYSES:
            raise ValueError(f"unknown analysis {analysis!r}")
        _flag(verify_cold)
        patch = _extension("patch_params")

        def points():
            # Snapshot keys and numeric values before advancing a generator
            # that may reuse the same mapping for its next point.
            for index, params in enumerate(param_sets):
                try:
                    edits = _edits(params)
                    if not edits:
                        raise ZamsError(ZAMS_E_INVALID_ARG, "empty parameter set")
                except ZamsError as exc:
                    raise ZamsError(exc.status, f"point {index}: {exc}") from exc
                yield index, edits

        def run(session, point):
            index, edits = point
            # _PoolWorker gives callbacks a clean session and replaces it on
            # next use. Release it here even if patching or solving fails.
            with session:
                try:
                    session._call(patch, edits, len(edits))
                    return session.eval(analysis, verify_cold=verify_cold)
                except ZamsError as exc:
                    raise ZamsError(exc.status, f"point {index}: {exc}") from exc

        return [row.result for row in self.map(run, points())]

    def sweep_op(self, param_sets, *, verify_cold=False):
        return self.sweep_params(param_sets, "op", verify_cold=verify_cold)

    def sweep_dc(self, param_sets, *, verify_cold=False):
        return self.sweep_params(param_sets, "dc", verify_cold=verify_cold)

    def sweep_ac(self, param_sets, *, verify_cold=False):
        return self.sweep_params(param_sets, "ac", verify_cold=verify_cold)

    def sweep_tran(self, param_sets, *, verify_cold=False):
        return self.sweep_params(param_sets, "tran", verify_cold=verify_cold)

    def sweep_sp(self, param_sets, *, verify_cold=False):
        return self.sweep_params(param_sets, "sp", verify_cold=verify_cold)

    def sweep_noise(self, param_sets, *, verify_cold=False):
        return self.sweep_params(param_sets, "noise", verify_cold=verify_cold)

    def map(self, func, iterable=None) -> _typing.List[ZamsTaskResult]:
        """Return ordered results for func(session, item), or pass tasks as in run_sweep."""
        if iterable is None:
            return self.run_sweep(func)
        if not callable(func):
            raise TypeError("expected a function of (session, item)")
        return self._collect(func, iterable)

    def _run(self, index, func, item):
        with self._guard():
            worker = self._available.get()
            try:
                return worker.run(index, func, item)
            finally:
                self._available.put(worker)

    def _collect(self, func, items, analysis=None):
        # Serialize callers so the submission bound applies across the pool.
        with self._guard(), self._lock:
            self._require_open()
            pending = set()
            results = []

            def collect_ready():
                done, _ = _futures.wait(pending, return_when=_futures.FIRST_COMPLETED)
                pending.difference_update(done)
                for future in done:
                    row = future.result()
                    results[row.index] = row

            try:
                for index, item in enumerate(items):
                    if func is None:
                        item = _sweep_task(item, analysis)
                    results.append(None)
                    pending.add(self._executor.submit(self._run, index, func, item))
                    if len(pending) == self._limit:
                        collect_ready()
                while pending:
                    collect_ready()
            finally:
                for future in pending:
                    future.cancel()
                if pending:
                    _futures.wait(pending)
            return results


def _finite(value):
    v = _number(value)
    if not _math.isfinite(v):
        raise ZamsError(ZAMS_E_INVALID_ARG, "expected a finite number")
    return v


def _uint(value, maximum=2**64 - 1):
    if type(value) is not int or not 0 <= value <= maximum:
        raise ZamsError(ZAMS_E_INVALID_ARG, f"expected integer in [0, {maximum}]")
    return value


def _flag(value):
    if type(value) is not bool:
        raise ZamsError(ZAMS_E_INVALID_ARG, "expected a boolean")
    return int(value)


def _bounded(values, limit):
    from itertools import islice
    try:
        if isinstance(values, (str, bytes)):
            raise TypeError
        items = tuple(islice(values, limit + 1))
    except TypeError as exc:
        raise ZamsError(ZAMS_E_INVALID_ARG, "expected a sequence") from exc
    if len(items) > limit:
        raise ZamsError(ZAMS_E_INVALID_ARG, f"sequence exceeds {limit} elements")
    return items


def _array(values):
    items = _bounded(values, 4096)
    return (_f64 * len(items))(*map(_finite, items))


def _edits(params):
    if not hasattr(params, "items"):
        raise ZamsError(ZAMS_E_INVALID_ARG, "expected a parameter mapping")
    pairs = _bounded(params.items(), 1024)
    return (_Edit * len(pairs))(*(_Edit(_string(k), _finite(v)) for k, v in pairs))


@_dataclass(frozen=True)
class TransientNoise:
    noise_fmax: float
    noise_seed: int = 0
    noise_scale: float = 1.0
    noise_flicker: bool = False


def _noise(cfg):
    if cfg is None:
        return None
    if not isinstance(cfg, TransientNoise):
        raise ZamsError(ZAMS_E_INVALID_ARG, "expected TransientNoise")
    return _Noise(_ct.sizeof(_Noise), _finite(cfg.noise_fmax), _uint(cfg.noise_seed),
                  _finite(cfg.noise_scale), _flag(cfg.noise_flicker))


@_dataclass(frozen=True)
class NoRailCollapse:
    probe: str
    min_voltage: float
    after_t: float = 0.0


@_dataclass(frozen=True)
class MustCrossBy:
    probe: str
    threshold: float
    deadline: float
    rising: bool = True


@_dataclass(frozen=True)
class SettleWithinBy:
    probe: str
    target: float
    band: float
    hold_duration: float
    deadline: float


def _watch(spec):
    size = _ct.sizeof(_Watch)
    if isinstance(spec, NoRailCollapse):
        return _Watch(size, _string(spec.probe), 1, 0, _finite(spec.min_voltage),
                      after_t=_finite(spec.after_t))
    if isinstance(spec, MustCrossBy):
        return _Watch(size, _string(spec.probe), 2, _flag(spec.rising),
                      _finite(spec.threshold), deadline=_finite(spec.deadline))
    if isinstance(spec, SettleWithinBy):
        return _Watch(size, _string(spec.probe), 3, 0, _finite(spec.target),
                      deadline=_finite(spec.deadline), band=_finite(spec.band),
                      hold_duration=_finite(spec.hold_duration))
    raise ZamsError(ZAMS_E_INVALID_ARG, "expected a transient watch")


def _result(func, *args):
    # No borrowed session error. Even simultaneous calls on one snapshot
    # own distinct output buffers for the entire time the GIL is released.
    error = _ct.create_string_buffer(1024)
    result = ZamsResult._empty()
    try:
        status = func(*args, _ct.byref(result._handle), error, len(error))
        if status:
            raise ZamsError(status, error.value.decode("utf-8"))
        return result
    except BaseException:
        result._finalizer()
        raise


class ZamsSnapshot(_Owner):
    """Reusable accepted prefix. Each branch has private solver storage."""

    def __init__(self):
        raise TypeError("use session.snapshot()")

    def __enter__(self):
        self._require_open()
        return self

    def __exit__(self, exc_type, exc, tb):
        self.close()

    def _require_open(self):
        if not self._finalizer.alive:
            raise ZamsError(ZAMS_E_INVALID_ARG, "snapshot is closed")

    def close(self):
        status = self._finalizer()
        if status:
            raise ZamsError(status, "cannot close snapshot")

    def fork_result(self, params=None, *, watch=None):
        """Return accepted time and voltage vectors with a .report dictionary."""
        self._require_open()
        edits = _edits({} if params is None else params)
        predicate = None if watch is None else _watch(watch)
        return _result(_lib.zams_snapshot_fork, self._handle, edits, len(edits), predicate)

    def fork(self, params=None, *, watch=None):
        """Apply absolute .param edits and return the suffix report."""
        return self.fork_result(params, watch=watch).report

    def fork_many(self, branches, *, watch=None, threads=1):
        """Run independent edit mappings from this snapshot in input order."""
        from concurrent.futures import ThreadPoolExecutor
        self._require_open()
        if not _uint(threads, 20):
            raise ZamsError(ZAMS_E_INVALID_ARG, "expected 1..20 workers")
        if threads == 1:
            return [self.fork(p, watch=watch) for p in branches]
        with ThreadPoolExecutor(threads) as pool:
            return list(pool.map(lambda p: self.fork(p, watch=watch), branches))


def _evaluate(native, config, signature, callback):
    # ctypes would otherwise print a traceback and return an unspecified
    # status. Keep the exception until every scoped native worker has joined.
    errors = []

    @signature
    def invoke(_user, *args):
        try:
            callback(*args)
            return 0
        except BaseException as exc:
            errors.append(exc)
            return 1

    try:
        return _result(native, config, invoke, None).report
    except ZamsError:
        if errors:
            raise errors[0] from None
        raise


def mfmc(evaluate, sigma, *, tiers=2, seed=0, n_pilot=32, budget=10000,
         rho_min=0.9, threads=1):
    """Estimate the oracle mean. evaluate(tier, sample_id, x) returns (value, cost)."""
    if not callable(evaluate):
        raise ZamsError(ZAMS_E_INVALID_ARG, "expected a measurement callback")
    sigmas = _array(sigma)
    cfg = _Mfmc(_ct.sizeof(_Mfmc), _uint(seed), _uint(n_pilot, 1_000_000),
                _finite(budget), _finite(rho_min), sigmas, len(sigmas),
                _uint(tiers, 16), _uint(threads, 20))

    def measure(tier, sample, x, n, value, cost):
        y, work = evaluate(tier, sample, tuple(x[:n]))
        value[0], cost[0] = _finite(y), _finite(work)

    return _evaluate(_lib.zams_mfmc, cfg, _Measure, measure)


def danskin_mpp(limit_state, design, dimension, *, start_radius=6.0,
                delta_beta_tol=1e-5, threads=1):
    """Find the nearest failure. limit_state(u, p) returns (g, grad_u, grad_p)."""
    if not callable(limit_state):
        raise ZamsError(ZAMS_E_INVALID_ARG, "expected a limit-state callback")
    params = _array(design)
    cfg = _Mpp(_ct.sizeof(_Mpp), params, len(params), _uint(dimension, 128),
               _finite(start_radius), _finite(delta_beta_tol), _uint(threads, 20))

    def margin(u, nu, p, np, g, grad_u, grad_p):
        value, du, dp = limit_state(tuple(u[:nu]), tuple(p[:np]))
        g[0] = _finite(value)
        for out, seq, n in ((grad_u, du, nu), (grad_p, dp, np)):
            values = _bounded(seq, n)
            if len(values) != n:
                raise ZamsError(ZAMS_E_INVALID_ARG, "wrong gradient length")
            for i, x in enumerate(values):
                out[i] = _finite(x)

    return _evaluate(_lib.zams_danskin_mpp, cfg, _Margin, margin)


@_dataclass(frozen=True)
class EcoGraph:
    """Node counts, (kind, block, p, n, *values) and (src, pin, dst, pin, value, reciprocal)."""

    nodes: tuple
    devices: tuple
    ports: tuple = ()


def _device(row):
    fields = _bounded(row, 11)
    kinds = ("R", "C", "D", "I", "V", "IPULSE", "VPULSE")
    if len(fields) < 5 or fields[0] not in kinds:
        raise ZamsError(ZAMS_E_INVALID_ARG, "invalid ECO device")
    name, block, p, n, *values = fields
    kind = kinds.index(name) + 1
    if len(values) != (1, 1, 2, 1, 1, 7, 7)[kind - 1]:
        raise ZamsError(ZAMS_E_INVALID_ARG, f"wrong number of values for {name}")
    return _Device(_uint(block, ZAMS_GROUND), _uint(p, ZAMS_GROUND),
                   _uint(n, ZAMS_GROUND), kind, (_f64 * 7)(*map(_finite, values)))


def _port(row):
    fields = _bounded(row, 6)
    if len(fields) != 6:
        raise ZamsError(ZAMS_E_INVALID_ARG, "invalid ECO port")
    return _Port(*(_uint(v, ZAMS_GROUND) for v in fields[:4]),
                 _finite(fields[4]), _flag(fields[5]))


def _graph(graph):
    if not isinstance(graph, EcoGraph):
        raise ZamsError(ZAMS_E_INVALID_ARG, "expected EcoGraph")
    nodes = _bounded(graph.nodes, 2048)
    devices = _bounded(graph.devices, 16384)
    ports = _bounded(graph.ports, 16384)
    # ctypes retains the backing arrays via the structure's pointer fields.
    return _Graph(_ct.sizeof(_Graph),
                  (_size * len(nodes))(*(_uint(n, 2048) for n in nodes)), len(nodes),
                  (_Device * len(devices))(*map(_device, devices)), len(devices),
                  (_Port * len(ports))(*map(_port, ports)), len(ports))


def delta_eco(original, edited, *, step_s, steps, threads=1):
    """Certify a Merkle delta run and compare it with a joined cold solve."""
    return _result(_lib.zams_delta_eco, _graph(original), _graph(edited),
                   _finite(step_s), _uint(steps, 1_000_000), _uint(threads, 20)).report
