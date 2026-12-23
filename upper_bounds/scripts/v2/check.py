"""Check the v2 paper and regenerate bounds_v2.csv. Python 3.10+, no packages."""

import csv
import re
import subprocess
import sys
from math import comb
from pathlib import Path

import cover12
import verify_spectral

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SOURCE = ROOT / "main_upper_bounds_borsuk_v2.tex"


def check(test, label):
    if not test:
        raise ArithmeticError(label)


def products(blocks, limit):
    costs = [1]
    for i in range(1, limit + 1):
        costs.append(min(count * costs[i-j] for j, count in blocks.items() if j <= i))
    return costs


def check_intervals(text):
    data = {g: cover12.build(g, 20000) for g in (2, 3, 4)}
    check([len(data[g]) for g in (2, 3, 4)] == [1408, 638, 19], 'interval counts')
    for neg, label in [(True, 'Minority'), (False, 'Majority')]:
        group = data[2] + data[3] if neg else data[3] + data[4]
        val = min(cover12.cost(z, w, neg) for i, z in enumerate(group) for w in group[i:])
        check(val > 0, label)
        size = len(group)
        count = size*(size+1)//2
        exact = f'{val//cover12.S**2}.{val%cover12.S**2:012d}'
        check(f'{label} principal&{size}&{count}&{exact}' in text, label+' certificate')
        print(f'{label} principal, {count} pairs, lower bound {exact}', flush=True)


def values(table, label):
    nums = []
    for line in table.splitlines():
        if line.startswith(label + '&'):
            nums.extend(map(int, line.removesuffix('\\\\').split('&')[1:]))
    return nums


def main():
    text = SOURCE.read_text(encoding='utf-8')
    check_intervals(text)
    subprocess.run([sys.executable, '-B', HERE / 'audit.py'], check=True)
    section = text.split(r'\label{th:finite}', 1)[1].split(r'\end{tabular}', 1)[0]
    rows = [tuple(map(int, m)) for m in re.findall(
        r'(?m)^(\d+)&(\d+)&(\d+)&(\d+)&(\d+)\\\\', section)]
    check(rows == [verify_spectral.verify(n, k) for n, k in enumerate(verify_spectral.PAIRS, 16)],
          'spectral certificate')
    subprocess.run([sys.executable, '-B', HERE / 'crosscheck.py'], check=True)
    polar = {row[0]: row[-1] for row in rows}

    earlier = dict(enumerate([2, 4, 8, 15, 28, 44, 88, 156], 1))
    old = products(earlier, 14)
    blocks = dict(earlier)
    for k in range(7, 12):
        blocks[k] = 2**(k-1) + 2*k
    for k, residue, extra in [(12, 0, 24+24*8), (13, 2, 26*4), (14, 1, 28*2)]:
        blocks[k] = sum(comb(k, i) for i in range(residue, k+1, 3)) + 2*k*k + extra
        check('N_{'+str(k)+r'}\le'+str(blocks[k]) in text, f'N_{k}')
    covers = products(blocks, 30)
    bounds = {n: min(covers[n-2]+2, polar.get(n, 10**12)) for n in range(9, 33)}
    theorem = text.split(r'\label{th:main}', 1)[1].split(r'\end{theorem}', 1)[0]
    check(values(theorem, '$n$') == list(bounds), 'Theorem 1 dimensions')
    check(values(theorem, r'$b(n)\le$') == list(bounds.values()), 'Theorem 1 values')
    comparison = text.split(r'\subsection{Comparison with earlier constructions}',1)[1]
    check(values(comparison, r'Theorem~\ref{th:main}') == list(bounds.values())[:16],
          'Section 7.1 bounds')
    check(values(comparison, 'Earlier blocks $+2$') == [x+2 for x in old[7:]],
          'Section 7.1 earlier products')
    # Pullagurla v2, Section 7, as transcribed in the comparison table.
    reported = [10623, 14493, 19499, 26117, 34991, 46761, 61447, 80257]
    check(values(comparison, r'Ref.~\cite{Pull}, \S7') == reported, 'Section 7.1 comparison')
    with (ROOT / 'bounds_v2.csv').open('w', newline='', encoding='utf-8') as f:
        out = csv.writer(f)
        out.writerow(['n','k','N_k_upper','b_via_cones','b_via_polar','b_upper'])
        for n, bound in bounds.items():
            out.writerow([n, n-2, covers[n-2], covers[n-2]+2, polar.get(n,''), bound])
    print('Verified 24 bounds, 17 polar certificates and the comparison table.')


if __name__ == '__main__':
    main()
