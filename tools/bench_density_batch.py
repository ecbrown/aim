#!/usr/bin/env python3
# Copyright (C) 2026 Eric Brown
"""Compare native density batches from a reference and a candidate AIM library."""

import argparse
from array import array
import ctypes as ct
from itertools import product
import json
import math
import os
from pathlib import Path
from statistics import median
from time import perf_counter


class Evaluator:
    def __init__(self, path, threads):
        lib = ct.CDLL(str(path.resolve()))
        ptr, integer = ct.c_void_p, ct.c_int32
        lib.aim_ctx_create.argtypes = [integer, integer]
        lib.aim_ctx_create.restype = ptr
        lib.aim_ctx_destroy.argtypes = [ptr]
        lib.aim_ctx_destroy.restype = None
        lib.aim_ctx_backend.argtypes = [ptr]
        lib.aim_ctx_backend.restype = integer
        lib.aim_ctx_num_threads.argtypes = [ptr]
        lib.aim_ctx_num_threads.restype = integer
        lib.aim_wfn_load_file.argtypes = [
            ct.c_char_p, ct.POINTER(integer), ct.POINTER(ct.c_double),
            ct.POINTER(integer), ct.POINTER(integer),
        ]
        lib.aim_wfn_load_file.restype = ptr
        lib.aim_wfn_destroy.argtypes = [ptr]
        lib.aim_wfn_destroy.restype = None
        lib.aim_eval_density_batch.argtypes = [
            ptr, ptr, ct.c_int64, ptr, integer, integer, *([ptr] * 6),
        ]
        lib.aim_eval_density_batch.restype = integer
        self.lib = lib
        self.ctx = lib.aim_ctx_create(1, threads)
        if not self.ctx:
            raise RuntimeError(f"{path}: could not create an OpenMP context")
        self.backend = lib.aim_ctx_backend(self.ctx)
        self.threads = lib.aim_ctx_num_threads(self.ctx)

    def close(self):
        self.lib.aim_ctx_destroy(self.ctx)

    def load(self, fixture):
        status = ct.c_int32()
        wfn = self.lib.aim_wfn_load_file(os.fsencode(fixture), None, None, None, ct.byref(status))
        if not wfn or status.value != 0:
            raise RuntimeError(f"{fixture}: loader status {status.value}")
        return wfn

    def evaluate(self, wavefunction, points, order, outputs):
        before = perf_counter()
        status = self.lib.aim_eval_density_batch(
            self.ctx, wavefunction, len(points) // 3, array_address(points),
            order, int(order == 2), *(array_address(a) for a in outputs),
        )
        elapsed = perf_counter() - before
        if status:
            raise RuntimeError(f"density batch returned {status}")
        return elapsed


def array_address(values):
    return values.buffer_info()[0] if values is not None else None


def compare(reference, candidate, fixture, points, order, repeats):
    count = len(points) // 3
    components = (1, 3 if order else 0, 9 if order == 2 else 0,
                  int(order == 2), int(order == 2), int(order == 2))
    outputs = [
        [array("d", [math.nan]) * (count * n) if n else None for n in components]
        for _ in range(2)
    ]
    sides = (reference, candidate)
    handles = []
    try:
        for evaluator in sides:
            handles.append(evaluator.load(fixture))
        for index, evaluator in enumerate(sides):
            evaluator.evaluate(handles[index], points, order, outputs[index])
        times = [[], []]
        for repeat in range(repeats):
            for index in ((0, 1) if repeat % 2 == 0 else (1, 0)):
                times[index].append(sides[index].evaluate(handles[index], points, order, outputs[index]))
    finally:
        for evaluator, handle in zip(sides, handles):
            evaluator.lib.aim_wfn_destroy(handle)
    names = ("density", "gradient", "hessian", "laplacian", "G", "K")
    errors, equal = {}, {}
    for name, left, right in zip(names, *outputs, strict=True):
        if left is None:
            continue
        if not all(math.isfinite(v) for v in left) or not all(math.isfinite(v) for v in right):
            raise ArithmeticError(f"{fixture}: nonfinite or unwritten {name} output")
        errors[name] = max(abs(a - b) for a, b in zip(left, right, strict=True))
        equal[name] = left.tobytes() == right.tobytes()
    return {
        "fixture": str(fixture), "order": order, "points": count,
        "reference_median_ms": 1000 * median(times[0]),
        "candidate_median_ms": 1000 * median(times[1]),
        "reference_samples_ms": [1000 * sample for sample in times[0]],
        "candidate_samples_ms": [1000 * sample for sample in times[1]],
        "maximum_absolute_differences": errors, "bitwise_agreement": equal,
    }


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("reference", type=Path)
    cli.add_argument("candidate", type=Path)
    cli.add_argument("fixtures", type=Path, nargs="+")
    cli.add_argument("--threads", type=int, default=os.cpu_count() or 1)
    cli.add_argument("--grid-side", type=int, default=32)
    cli.add_argument("--repeats", type=int, default=5)
    args = cli.parse_args()
    if args.threads < 1 or args.grid_side < 2 or args.repeats < 1:
        cli.error("use positive thread and repeat counts and at least two points along each grid axis")

    coords = tuple(-6 + 12 * i / (args.grid_side - 1) for i in range(args.grid_side))
    points = array("d", (v for point in product(coords, repeat=3) for v in point))
    points.extend((0, 0, 0, 1e-6, 0, 0, 19.629909, 19.629909, 19.629909, 100, 100, 100))
    reference = Evaluator(args.reference, args.threads)
    try:
        candidate = Evaluator(args.candidate, args.threads)
        try:
            results = [compare(reference, candidate, f, points, order, args.repeats)
                       for f in args.fixtures for order in range(3)]
            print(json.dumps({
                "reference": {"library": str(args.reference), "backend": reference.backend, "threads": reference.threads},
                "candidate": {"library": str(args.candidate), "backend": candidate.backend, "threads": candidate.threads},
                "samples_per_case": args.repeats, "cases": results,
            }, indent=2))
        finally:
            candidate.close()
    finally:
        reference.close()


if __name__ == "__main__":
    main()
