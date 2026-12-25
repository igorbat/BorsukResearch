"""verify_iso.py for a single root of {-1,0,1}^8, 9 closed balls. The records of kind 's' are checked by build/check_tern.

usage: python3 one_root.py DIR k m z [jobs]
"""
import multiprocessing
import os
import sys
import time

import verify_iso as v

PROGRAM = os.path.join(os.path.dirname(os.path.abspath(__file__)), "build", "check_tern")


def main():
    d, k, m, z, jobs = sys.argv[1], *map(int, (*sys.argv[2:6], 1)[:4])
    t0, cube, work = time.time(), v.Cube(8, 3), []
    for name, m0, S0, A0, need, sw in v.ternary_roots(cube, k, "max"):
        if name.endswith(f"_k{k}_m{m}_z{z}"):
            f = os.path.join(d, name + ".cert")
            expect = dict(n="8", amax=str(cube.q - 1), k=str(k), m=str(m0), C="9", mode="closed", sw=str(sw), S0=",".join(map(str, S0)), order="max")
            work += [(name, (8, cube.q), (f, S0, A0, need, k, 9, "closed", expect, sw, PROGRAM), i, jobs) for i in range(jobs)]
    assert len(work) == jobs, "no such root"
    with multiprocessing.Pool(jobs) as pool:
        res = pool.map(v.check, work, chunksize=1)
    bad = sorted({r for r in res if len(r) == 2})
    for b in bad[:10]:
        print("BAD", *b)
    good = [r for r in res if len(r) > 2]
    print(f"({k},{m},{z}):", "INVALID" if bad else "VALID", f"nodes {sum(r[1] for r in good)}, depth {max([0, *(r[2] for r in good)])}, {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
