"""Zero-copy ctypes bindings for libzams ABI 1. Set ZAMS_LIB before import."""

import ctypes as _ct
import os as _os
import sys as _sys
import threading as _threading
import weakref as _weakref

try:
    from numpy import frombuffer as _frombuffer
except ImportError:
    _frombuffer = None

ZAMS_ABI_VERSION = 1
ZAMS_OK = 0
ZAMS_E_INVALID_ARG = 1
ZAMS_E_UNSUPPORTED = 2
ZAMS_E_PARSE = 3
ZAMS_E_SOLVE = 4
ZAMS_E_PANIC = 5
ZAMS_E_NOT_FOUND = 6


class ZamsError(RuntimeError):
    """Native failure with the int32 status from zams.h."""

    def __init__(self, status, message):
        self.status = status
        super().__init__(message)


_double_p = _ct.POINTER(_ct.c_double)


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
    bind("session_close", status, handle)
    bind("last_error", text, handle)
    bind("session_source_text", status, handle, text, size)
    bind("session_source_file", status, handle, text)
    bind("session_set_param", status, handle, text, _ct.c_double)
    bind("session_set_temp", status, handle, _ct.c_double)
    for mode in ("op", "dc", "tran", "ac"):
        bind("session_run_" + mode, status, handle, out)
    bind("result_vector_count", size, handle)
    bind("result_vector_name", text, handle, size)
    bind("result_vector_view", status, handle, text, _ct.POINTER(_double_p),
         _ct.POINTER(size))
    bind("result_free", status, handle)
    return lib


_lib = _load()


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
    def _init_handle(self, release):
        # Arm cleanup before C writes the pointer, even if Python is interrupted
        # as the call returns. A failed call leaves this slot null.
        self._handle = _ct.c_void_p()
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

    def __init__(self, threads=1):
        if type(threads) is not int or not 1 <= threads <= 20:
            raise ZamsError(ZAMS_E_INVALID_ARG, "expected 1..20 workers")
        self._lock = _threading.Lock()
        self._init_handle(_lib.zams_session_close)
        status = _lib.zams_session_open(threads, _ct.byref(self._handle))
        if status:
            raise ZamsError(status, "cannot open session")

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

    def _run(self, func):
        result = ZamsResult._empty()
        try:
            self._call(func, _ct.byref(result._handle))
            return result
        except BaseException:
            # A traceback may retain the wrapper indefinitely.
            result._finalizer()
            raise

    def run_op(self):
        return self._run(_lib.zams_session_run_op)

    def run_dc(self):
        return self._run(_lib.zams_session_run_dc)

    def run_tran(self):
        return self._run(_lib.zams_session_run_tran)

    def run_ac(self):
        return self._run(_lib.zams_session_run_ac)
