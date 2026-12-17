# BCSDiel regression tests

```
tests/run_tests.sh               # ~30 s on 14 threads, ELK runs included
FORCE_ELK=1 tests/run_tests.sh   # rerun ELK even if its outputs exist
```

Needs the ELK port built (`elk-11.2.3_mod/src/elk`), BCSDiel built (`src/BCSdiel`), and Python 3 with numpy.
`ELK`, `BCSDIEL` and `WORK` override the binaries and the work directory (default `tests/work`, gitignored).
The script prints PASS/FAIL per check, writes `work/run_tests.log`, and exits with status 1 if a check fails.

## Systems
- `si444`: Si 4×4×4, window states 3–6, 9 G. `elk_mod` runs the ground state and task 181. `ref_modfull`
  (task 181 with an empty window: full ε from ELK) and `ref_orig` (stock tasks 180/320) start from its ground state.
- `al444`: Al 4×4×4, a metal, window states 4–9, for the q = 0 head/wings and the Drude term.
  `ref_121`/`ref_121d` are stock task 121 without/with the intraband term.

## Checks
| check | what it tests | expected |
|---|---|---|
| `validate_part1.py` | Part 1 against ELK: ε_int + ε_ext, total ε, stock ELK, histogram | 14/14 |
| `validate_q0.py` (Si, Al) | q = 0 head and wings against Python and ELK, Drude term against task 121 | 9/9, 29/29 |
| random = grid | the grid points as random points (`mkrand_grid.py`, shuffled, shifted by lattice vectors) reproduce Part 1, `q0mode` 1 and 0 | ~1e-12 |
| jittered grid points | k displaced by up to 0.1/4 per component: the q ≠ 0 blocks are unchanged | ~1e-14 |
| Python reference | random points, energies and weights in Ry with a band offset, and signed gaps for the BCS kernel cases I and II (`validate_part2.py gen/check`) | ~1e-15 |
| Δ = 0 | the BCS kernel with `bcs_gap_scale 0`, T = 0 against the normal state | ~1e-9 (rounding) |
| `rand_split` | `rand_split 2 1` equals a file with the odd lines | identical |
| task 11 | the band interpolation is exact at the grid points | < 1e-10 Ha |
| task 12 energy check | grid energies pass; random energies are flagged | — |

## Other tools
- `validate/cmp_runs.py a b [files]`: the largest relative difference between two BCSDiel runs.
- `../tools/mc_error.py`: the statistical error of a Part 2 run from `rand_split` subsets.
