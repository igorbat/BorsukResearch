"""Regression of an engine build on small cubes: the least C for which the engine closes all roots of diameter^2 = k is compared with the full
enumeration (brute_gmax.py, brute_tern.py), for open and closed balls and for several sets of options; all certificates are checked by verify_iso.py.

usage: python3 test_gmax.py WORKDIR BOOL_BUILD TERN_BUILD [CHECK_TERN_BUILD]      e.g. ... build/gbool build/gtern build/check_tern
WORKDIR must not exist; it keeps the certificates (nothing is deleted).
"""
import re
import subprocess
import sys
from collections.abc import Iterator, Mapping, Sequence
from concurrent.futures import ThreadPoolExecutor
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
SMALL = ["rsteps=5000", "rmin=10", "rmax=200", "threads=1", "quiet"]
TERN = [*SMALL, "first=100000000", "pass2=0", "order=max"]
SOLVER = ["learn=3000", "rpolish=0", "ring=3000", "ext=10", "wb=16", "kpow=1", "prior=3", "effort=0.05", "tmin=0.001", "tmax=2", "slice=20", "cstart=500",
          "cstock=5000", "cpre=0.1", "ksub=20", "cphase=1", "cbal=0.2", "kshare=0.3", "kfirst=0.06", "cuse=1000", "cspare=6", "images=64", "icap=3000"]
OPTIONS: Mapping[str, Mapping[str, Sequence[str]]] = {
    "bool": {"plain": SMALL, "iso5": [*SMALL, "iso=5"], "full": [*SMALL, "iso=5", "full=1"]},
    "tern": {"plain": TERN, "iso5": [*TERN, "iso=5"], "solver": [*TERN, "iso=7", "maxorb=5e3", *SOLVER]},
}
CASES = [("bool", n, k) for n in (3, 4, 5) for k in range(1, n + 1)] + [("bool", 6, 2), ("bool", 6, 3)] + [("tern", n, k) for n in (2, 3) for k in sorted({sum(t) for t in product((0, 1, 4), repeat=n)} - {0})]  # squared distances only


def run(*cmd: object) -> str:
    return (p := subprocess.run([*map(str, cmd)], capture_output=True, text=True, cwd=HERE)).stdout + p.stderr


def truth(cube: str, n: int, k: int) -> Mapping[str, int]:
    out = run(sys.executable, "brute_gmax.py" if cube == "bool" else "brute_tern.py", n, k)
    return {mode: int(c) for mode, c in re.findall(r"(open|closed)=(\d+)", out.split("g_max:")[1].split("(")[0])} if "g_max:" in out else {}


def least(cube: str, n: int, k: int, mode: str, name: str) -> tuple[int, int, int]:
    """(C, verified roots, roots) for the least C with which the engine closes everything"""
    for C in range(1, 3 * n + 4):
        d = WORK / f"{cube}_{n}_{k}_{mode}_{name}_{C}"
        if "ALL PROCESSED ROOTS CLOSED" in run(BUILD[cube], d, n, C, mode, f"k={k}", *OPTIONS[cube][name]):
            out = run(sys.executable, "verify_iso.py", d, n, C, mode, *(["bool"] if cube == "bool" else []), f"check={CHECK}", k, k)
            return C, len(re.findall(r"^PROVED", out, re.M)), len(list(d.glob("*.cert")))
    return -1, 0, 0


def results(case: tuple[str, int, int]) -> Iterator[tuple[bool, str]]:
    want = truth(*case)
    for name in OPTIONS[case[0]]:
        for mode in ("open", "closed"):
            C, ok, roots = least(*case, mode, name)
            good = C == want.get(mode) and ok > 0
            yield good, f"{'ok ' if good else 'BAD'} {case[0]} n={case[1]} k={case[2]} {mode} {name}: engine {C}, enumeration {want.get(mode)}, PROVED lines {ok}, certificates {roots}"


if __name__ == "__main__":
    WORK = Path(sys.argv[1]).resolve()
    BUILD = {"bool": Path(sys.argv[2]).resolve(), "tern": Path(sys.argv[3]).resolve()}
    CHECK = Path(sys.argv[4] if len(sys.argv) > 4 else HERE / "build/check_tern").resolve()
    WORK.mkdir(parents=True)
    with ThreadPoolExecutor(6) as pool:
        lines = [r for rs in pool.map(lambda c: list(results(c)), CASES) for r in rs]
    print(*(text for good, text in lines if not good), sep="\n")
    print(f"{sum(good for good, _ in lines)} of {len(lines)} comparisons agree")
