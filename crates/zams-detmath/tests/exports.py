"""Resolve C names on the library handle, independently of CRT math imports."""
import ctypes
import struct
import sys
from concurrent.futures import ThreadPoolExecutor
from threading import Barrier


def check(path, counted):
    lib = ctypes.CDLL(path)
    names = ("exp", "exp2", "floor", "log", "pow", "atan", "log1p")
    for name in names:
        fn = getattr(lib, name)
        fn.argtypes = [ctypes.c_double] * (2 if name == "pow" else 1)
        fn.restype = ctypes.c_double
    calls = getattr(lib, "zams_detmath_calls", None)
    assert (calls is not None) == counted
    if counted:
        calls.argtypes = [ctypes.c_uint32]
        calls.restype = ctypes.c_uint64

    def sample(barrier):
        barrier.wait(timeout=30)
        return struct.pack("7d", lib.exp(0.0), lib.exp2(-1074.0), lib.floor(-0.0),
                           lib.log(1.0), lib.pow(-0.0, 3.0),
                           lib.atan(-0.0), lib.log1p(-0.0))

    expected = struct.pack("7d", 1.0, float.fromhex("0x1p-1074"), -0.0, 0.0, -0.0,
                           -0.0, -0.0)
    for workers in (1, 20):
        barrier = Barrier(workers)
        with ThreadPoolExecutor(max_workers=workers) as pool:
            results = list(pool.map(sample, [barrier] * workers))
        assert results == [expected] * workers, results
    if counted:
        assert [calls(i) for i in range(7)] == [21] * 7


if __name__ == "__main__":
    check(sys.argv[1], sys.argv[2] == "true")
