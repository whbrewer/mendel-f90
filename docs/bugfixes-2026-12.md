# Bug fixes, December 2026

## Which results can change

| Kind of run | Expected change |
|---|---|
| Constant population, including ordinary bottlenecks and migration | None; test runs were identical |
| Growing population: fitness decline and mutation counts | No significant change in our tests |
| Growing population: **genetic diversity, allele frequencies, alleles lost or fixed** | **Can be large**, especially with fast growth from a few people |
| Tribal fission | Treat earlier results as unreliable and rerun |
| `num_initial_fav_mutn` above 0 | Crashed in our tests; rerun any earlier results |

Tests of fitness and mutation counts used 16 seeds per case, 100 generations
and up to about 320 people. Larger or longer runs may differ.

Example: 1,000 neutral designed alleles passing through a 6-person bottleneck
(growth model 3, 300 seeds). Theory assumes the population sizes reported.

| Growth | Before | After | Theory |
|---|---|---|---|
| 2x | 0.321 | 0.267 | 0.265 |
| 3x, then 1.5x | 0.336 | 0.269 | 0.267 |

Values are mean heterozygosity. Earlier versions kept too much diversity.

## What was fixed

- **Growth (`pop_growth_model` 1-4):** individuals removed by selection, and
  duplicate copies of survivors, could be reused as parents.
- **Fission:** genomes were garbled in transfer; radial fission grew one step
  too far; daughter tribes had the wrong designed-allele effect table; tribes
  could exceed carrying capacity after doubling. Doubling now needs a
  power-of-two number of tribes.
- **Favorable mutations:** `favorable_mutn` read arguments that were never passed.
- **Growth model 1:** stopped almost at once with an out-of-memory message.
- **Growth model 3:** arrays could be too small for the fertility used.
- **Other:** a possible divide by zero at startup and in the polygenic summary,
  and out-of-bounds reads when filling empty slots or sorting one item.

Run `make test-growth` to check growth and fission.
