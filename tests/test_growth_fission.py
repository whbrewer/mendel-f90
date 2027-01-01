#!/usr/bin/env python3
"""End-to-end checks for population growth and tribal fission.

1. Diversity: neutral designed alleles pass through 2 -> 32 -> 6 -> 200 people.
   Mean heterozygosity must match the pedigree expectation (0.265) for the
   population sizes reported.  Code that reuses culled or duplicated
   individuals as parents retains about 0.32.
2. Fission doubling and radial divergence with 8 tribes: no crash, no meltdown,
   and every tribe reaches its carrying capacity.
3. Inheritance: after a split, daughter tribes carry the parent's alleles.
4. Tribal competition: a dead tribe is refilled with healthy survivors.
5. Starting favorable mutations are added; exponential growth runs.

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


def run(text, ranks=1, allow_death=False):
    d = tempfile.mkdtemp(prefix='mendel_')
    open(d + '/mendel.in', 'w').write(text)
    cmd = [EXE, '-f', 'mendel.in']
    if ranks > 1:
        cmd = ['mpirun', '--oversubscribe', '-np', str(ranks)] + cmd
    p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=40)
    out = p.stdout + p.stderr
    open(d + '/log', 'w').write(out)
    bad = [w for w in (() if allow_death else ('MELTDOWN',)) + ('OUT OF MEMORY', 'MPI_ERR', 'runtime error') if w in out]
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

def allele_freqs(d, tribe):
    return [float(r[2]) for r in rows(f'{d}/x01e36.{tribe:03d}.ica')]


def inheritance(name, kind, threshold, split_gen):
    """Daughter tribes must carry the parent tribe's alleles.  Compare tribe 1
    just before the split with all 8 tribes just after it."""
    common = dict(is_parallel='T', fission_tribes='T', fission_type=kind, fission_threshold=threshold,
                  bottleneck_generation=5, bottleneck_pop_size=6, carrying_capacity=800,
                  max_total_fitness_increase=0.001, recombination_model=3, haploid_chromosome_number=500)
    parent = allele_freqs(run(namelist(num_generations=split_gen - 1, **common), ranks=8), 1)
    d = run(namelist(num_generations=split_gen + 3, **common), ranks=8)
    tribes = [allele_freqs(d, t) for t in range(1, 9)]
    gone = [i for i, p in enumerate(parent) if p in (0.0, 1.0)]
    assert len(gone) > 50, 'too few lost or fixed alleles to test with'
    for n, f in enumerate(tribes, 1):
        assert all(f[i] == parent[i] for i in gone), f'{name}: tribe {n} has alleles its parent lacked'
    pooled = [statistics.mean(f[i] for f in tribes) for i in range(len(parent))]
    shift = statistics.mean(abs(a - b) for a, b in zip(pooled, parent))
    spread = statistics.mean(statistics.pstdev([f[i] for f in tribes]) for i in range(len(parent)))
    print(f'{name}: {len(gone)} lost/fixed alleles all inherited; '
          f'mean pooled shift {shift:.3f}, spread between tribes {spread:.3f}')
    assert shift < 0.03 and spread > 0.005


inheritance('doubling inheritance', 2, 100, 10)   # the first split ends generation 10
inheritance('radial inheritance', 3, 12, 12)


def spread_after_split(seed):
    """Fst among 8 tribes of 96 one generation after three rounds of doubling."""
    d = run(namelist(is_parallel='T', fission_tribes='T', fission_type=2, fission_threshold=95,
                     carrying_capacity=100, bottleneck_generation=5, bottleneck_pop_size=6,
                     max_total_fitness_increase=0.001, recombination_model=3, haploid_chromosome_number=500,
                     random_number_seed=seed, num_generations=13), ranks=8)
    tribes = [allele_freqs(d, t) for t in range(1, 9)]
    hs = statistics.mean(2 * p * (1 - p) for f in tribes for p in f)
    ht = statistics.mean(2 * p * (1 - p) for p in (statistics.mean(c) for c in zip(*tribes)))
    return 1 - hs / ht


# People must be assigned to daughter tribes at random.  Dividing every family
# evenly between them, as an unshuffled split does, gives a clearly lower Fst.
with ThreadPoolExecutor(3) as ex:
    fst = list(ex.map(spread_after_split, (101 * s for s in range(1, 25))))
print(f'Fst after three doublings: {statistics.mean(fst):.4f} (expected 0.0442)')
assert abs(statistics.mean(fst) - 0.0442) < 0.005, 'split is not random'


def refill(seed):
    """Two competing tribes: when one dies, half the survivors replace it."""
    d = run(namelist(is_parallel='T', tribal_competition='T', fission_tribes='T', fission_type=1,
                     pop_growth_model=0, bottleneck_generation=0, num_contrasting_alleles=0,
                     pop_size=60, mutn_rate=20.0, num_generations=60, extinction_threshold=0.3,
                     tc_scaling_factor=2.0, group_heritability=0.2, random_number_seed=seed),
            ranks=2, allow_death=True)
    log = open(d + '/log').read()
    m = re.search(r'migrating +(\d+) +from tribe +(\d+) +to +(\d+)', log)
    if not m:
        return None                        # both tribes died together
    loser, winner = rows(f'{d}/x01e36.00{m[3]}.hst'), rows(f'{d}/x01e36.00{m[2]}.hst')
    gen = int(re.search(r'SHUTDOWN TRIBE +' + m[3] + r' +DUE TO [A-Z ]+AT GEN: +(\d+)', log)[1])
    after = [[float(r[1]) for r in t if int(r[0]) == gen + 1] for t in (loser, winner)]
    if not all(after):
        return None
    assert abs(after[0][-1] - after[1][-1]) < 0.1, (seed, gen, after, d)
    return after[0][-1], after[1][-1]


with ThreadPoolExecutor(5) as ex:
    pairs = [p for p in ex.map(refill, range(1, 6)) if p]
assert len(pairs) >= 3, pairs
print('refilled tribe vs winner, fitness next generation:', ' '.join('%.3f/%.3f' % p for p in pairs))

# Three competing tribes, none of which dies, must shut down cleanly.
run(namelist(is_parallel='T', tribal_competition='T', pop_growth_model=0, bottleneck_generation=0,
             num_contrasting_alleles=0, pop_size=100, mutn_rate=10.0, num_generations=10), ranks=3)
print('three-tribe competition: clean exit')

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
