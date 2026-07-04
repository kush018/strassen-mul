#!/usr/bin/env python3

import numpy as np
import time
import sys

from _matrix_cffi import ffi, lib

def np_to_matrix(np_arr):
    if np_arr.dtype != np.int32:
        raise ValueError("Array must be of type np.int32")
    if not np_arr.flags["C_CONTIGUOUS"]:
        raise ValueError("Array is not contiguous")
    np_arr_ptr = ffi.cast("mtype *", ffi.from_buffer(np_arr))
    matrix_struct = lib.matrix_new(np_arr_ptr, np_arr.shape[0], np_arr.shape[1])
    return matrix_struct

def testcase(A, B):
    C_expected = A @ B
    C = np.zeros_like(C_expected) 
    A_matrix = np_to_matrix(A)
    B_matrix = np_to_matrix(B)
    C_matrix = np_to_matrix(C)
    
    start = time.thread_time_ns()
    lib.matrix_strassen(C_matrix, A_matrix, B_matrix)
    end = time.thread_time_ns()
    msg = f"""
        MATRIX A
{str(A)}
        MATRIX B
{str(B)}
    CORRECT VALUE OF A * B
{str(C_expected)}
    RETURNED VALUE OF A * B
{str(C)}
SIZE: {C_expected.shape}
TIME TAKEN: {(end-start)/1000/1000}ms
"""
    return (np.array_equal(C, C_expected), msg)

n_tests = 50
rng = np.random.default_rng(seed=42)
def testcase_generator(i):
    p = i+77
    q = i+99
    r = i+32
    A = rng.integers(low=-10**4, high=10**4, size=(p, q), dtype=np.int32)
    B = rng.integers(low=-10**4, high=10**4, size=(q, r), dtype=np.int32)
    return (A, B)

logfile = "test.log"
log_is_present = True
log_passed_tests = True

test_after_fail = False
print_passed_tests = False
print_failed_tests = True

if log_is_present:
    file = open(logfile, "w")
else:
    file = None

n_failed = 0
n_passed = 0
for i in range(n_tests):
    case = testcase_generator(i)
    (passed, msg) = testcase(*case)
    if passed:
        n_passed += 1
    else:
        n_failed += 1
    status   =  "PASSED" if passed else "FAILED"
    toprint  =  "================================================\n"
    toprint += f"Test case: {i}/{n_tests}    Result: {status}\n"
    toprint += msg
    toprint += "\n"
    if passed and print_passed_tests or not passed and print_failed_tests:
        print(toprint, file=sys.stderr)
    if passed and log_passed_tests or not passed:
        if file is not None:
            file.write(toprint)
    if not passed and not test_after_fail:
        break

test_summary = f'''===========================================
     TEST SUMMARY
Passed: {n_passed}
Failed: {n_failed}
Total: {n_passed + n_failed}/{n_tests}
=========================================
'''

print(test_summary, file=sys.stderr)

if file is not None:
    file.write(test_summary)
    file.close()

print("Testing complete\n", file=sys.stderr)

