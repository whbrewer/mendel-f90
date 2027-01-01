#!/usr/bin/env python3
"""End-to-end checks for population growth and tribal fission.

1. Diversity: neutral designed alleles pass through 2 -> 32 -> 6 -> 200 people.
   Mean heterozygosity must match the pedigree expectation (0.265) for the
   population sizes reported.  Code that reuses culled or duplicated
   individuals as parents retains about 0.32.
2. Fission doubling and radial divergence with 8 tribes: no crash, no meltdown,
   and every tribe reaches its carrying capacity.

Usage: test_growth_fission.py [path/to/mendel]
"""
import os, re, statistics, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
EXE = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else HERE + '/../src/mendel')
BASE = open(HERE + '/scenarios/growth_fission.in').read()
EXPECTED, TOLERANCE, SEEDS = 0.265, 0.010, 100


def namelist(**kw):
    text = BASE
    for key, val in kw.items():
        text, n = re.subn(rf'(?m)^{key} = .*$', f'{key} = {val},', text)
        assert n == 1, key
    return text


def run(text, ranks=1):
    d = tempfile.mkdtemp(prefix='mendel_')
    open(d + '/mendel.in', 'w').write(text)
    cmd = [EXE, '-f', 'mendel.in']
    if ranks > 1:
        cmd = ['mpirun', '--oversubscribe', '-np', str(ranks)] + cmd
    p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=120)
    out = p.stdout + p.stderr
    bad = [w for w in ('MELTDOWN', 'OUT OF MEMORY', 'MPI_ERR', 'runtime error') if w in out]
    assert p.returncode == 0 and not bad, f'exit {p.returncode} {bad} in {d}'
    return d


def rows(path):
    return [l.split() for l in open(path) if l.strip() and l.split()[0].isdigit()]


def heterozygosity(seed):
    # bottleneck_yes must not change the result in growth model 3.
    d = run(namelist(bottleneck_yes='T' if seed % 2 else 'F',
                     random_number_seed=seed, max_total_fitness_increase=0.001,
                     recombination_model=3, haploid_chromosome_number=500))
    p = [float(r[2]) for r in rows(d + '/x01e36.000.ica')]
    assert len(p) == 1000, d
    return statistics.mean(2 * x * (1 - x) for x in p)


def fission(kind, threshold, bottleneck, size, cap):
    d = run(namelist(is_parallel='T', fission_tribes='T', fission_type=kind,
                     fission_threshold=threshold, bottleneck_generation=bottleneck,
                     bottleneck_pop_size=size, carrying_capacity=cap, num_generations=30,
                     num_contrasting_alleles=0, mutn_rate=10.0), ranks=8)
    sizes = [int(rows(f'{d}/x01e36.{t:03d}.hst')[-1][6]) for t in range(1, 9)]
    assert all(0.98 * cap <= s <= cap for s in sizes), sizes
    return sizes


with ThreadPoolExecutor(max(1, min(16, (os.cpu_count() or 2) // 2))) as ex:
    h = list(ex.map(heterozygosity, (101 * s for s in range(1, SEEDS + 1))))
mean = statistics.mean(h)
print(f'diversity retained: {mean:.4f} (expected {EXPECTED} +/- {TOLERANCE})')
assert abs(mean - EXPECTED) < TOLERANCE, 'growth model does not match theory'
print('fission doubling sizes:', fission(2, 200, 1, 2, 500))
print('radial divergence sizes:', fission(3, 15, 8, 6, 500))

# Starting favorable mutations are really added, and exponential growth runs.
d = run(namelist(num_initial_fav_mutn=200, bottleneck_generation=0, pop_growth_model=0, pop_size=100,
                 num_contrasting_alleles=0, num_generations=3))
fav = float(rows(d + '/x01e36.000.hst')[0][4])
print('favorable mutations per person from 200 in 100 people:', fav)
assert 1.0 < fav < 3.0
d = run(namelist(pop_growth_model=1, pop_growth_rate=1.1, pop_size=100, num_contrasting_alleles=0,
                 carrying_capacity=1000, num_generations=20))
size = int(rows(d + '/x01e36.000.hst')[-1][6])
print('exponential growth, 100 people for 20 generations:', size)
assert 550 <= size <= 720
print('PASS')
