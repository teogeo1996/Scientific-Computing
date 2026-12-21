"""Independent diagnostics for ABM2. Run from the repository root."""
import csv
import math
import os
from pathlib import Path
import subprocess
import tempfile
from itertools import combinations, groupby


def run(mode, threads):
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run([str(Path("abm2").resolve()), mode], cwd=tmp, check=True,
                       stdout=subprocess.DEVNULL,
                       env=dict(os.environ, OMP_NUM_THREADS=str(threads)))
        with open(Path(tmp) / (mode + ".csv")) as stream:
            rows = csv.reader(stream)
            assert next(rows) == "step,time,body,x,y,z,vx,vy,vz".split(",")
            return [tuple(map(float, row)) for row in rows]


def energy(frame):
    kinetic = sum(sum(u*u for u in row[6:]) for row in frame) / 2
    potential = -sum(1/math.dist(a[3:6], b[3:6]) for a,b in combinations(frame, 2))
    return kinetic, potential


def check(mode, threads):
    binary = mode == "binary"
    n, stride, steps = (2, 128, 2048) if binary else (75, 250, 5000)
    times, drift, errors = [], [], []
    rows = run(mode, threads)
    assert all(len(r) == 9 and all(map(math.isfinite, r)) for r in rows)
    for index, group in groupby(rows, key=lambda r: r[0]):
        frame = list(group)
        assert index == stride * len(times)
        assert [r[2] for r in frame] == list(range(1, n+1))
        t = frame[0][1]
        assert all(r[1] == t for r in frame)
        assert t > times[-1] if times else t == 0
        times.append(t)
        for j in range(3, 9):
            assert abs(math.fsum(r[j] for r in frame)/n) < 1e-10
        k, u = energy(frame)
        if index == 0:
            assert abs(k/abs(u) - 0.5) < 1e-12
            initial = k + u
        drift.append(abs((k+u-initial)/initial))
        if binary:
            phase = math.sqrt(2)*t
            x, y = math.cos(phase)/2, math.sin(phase)/2
            errors.append(math.dist(frame[0][3:6], (x, y, 0)))
            errors.append(math.dist(frame[0][6:], (-math.sqrt(2)*y, math.sqrt(2)*x, 0)))
    assert len(times) == steps//stride + 1
    assert max(drift) < (1e-9 if binary else 1e-6)
    if binary:
        assert abs(times[-1] - math.sqrt(2)*math.pi) < 1e-10
        assert max(errors) < 1e-6
    print(f"{mode:7} {threads} thread(s)  {len(times)} frames  max |dE/E0| {max(drift):.3g}"
          + (f"  max orbital error {max(errors):.3g}" if binary else ""))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to enable assertions")
    for case in ("binary", "cluster"):
        for count in (1, 2):
            check(case, count)
