
import numpy as np
import numpy.typing as npt

from _matrix_cffi import ffi, lib

def _from_np(A):
    A_ptr = ffi.cast("mtype *", ffi.from_buffer(A))
    A_matrix = lib.matrix_new(A_ptr, A.shape[0], A.shape[1])
    return A_matrix

def profiler_cpu_time():
    return lib.profiler_cpu_time

def matrix_mul(A: npt.ArrayLike, B: npt.ArrayLike):
    S0 = np.ascontiguousarray(A, dtype=np.int32)
    S1 = np.ascontiguousarray(B, dtype=np.int32)
    if len(S0.shape) != 2 or len(S1.shape) != 2:
        raise ValueError("Both inputs must be 2D matrices")
    if S0.shape[1] != S1.shape[0]:
        raise ValueError("Matrix dimensions mismatch")
    if 0 in S0.shape or 0 in S1.shape:
        raise ValueError("Empty matrices are not supported")
    D = np.zeros((S0.shape[0], S1.shape[1]), dtype=np.int32)
    lib.matrix_mul(_from_np(D), _from_np(S0), _from_np(S1))
    return D

def matrix_strassen(A: npt.ArrayLike, B: npt.ArrayLike):
    S0 = np.ascontiguousarray(A, dtype=np.int32)
    S1 = np.ascontiguousarray(B, dtype=np.int32)
    if len(S0.shape) != 2 or len(S1.shape) != 2:
        raise ValueError("Both inputs must be 2D matrices")
    if S0.shape[1] != S1.shape[0]:
        raise ValueError("Matrix dimensions mismatch")
    if 0 in S0.shape or 0 in S1.shape:
        raise ValueError("Empty matrices are not supported")
    D = np.zeros((S0.shape[0], S1.shape[1]), dtype=np.int32)
    lib.matrix_strassen(_from_np(D), _from_np(S0), _from_np(S1))
    return D

