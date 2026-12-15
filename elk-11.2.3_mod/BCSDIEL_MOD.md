# ELK 11.2.3 with the BCSDiel modification (task 181)

Port of `elk-9.5.14_mod` to ELK 11.2.3 (2026-12-14). It lives inside the BCS_Dielectric repository; the unmodified download is `../../elk-11.2.3` (outside the repository).

## Build
```bash
source /opt/intel/oneapi/setvars.sh
cd src && make F90=ifx F90_OPTS="-O3 -xHost -qopenmp -qmkl=parallel -assume buffered_io" \
               AR=ar SRC_MPI=mpi_stub.f90 SRC_MKL= elk
```
`make.inc` is untouched. The build takes about 2 minutes.

## Task 181 input
| keyword | default | meaning |
|---|---|---|
| `nstminrf`, `nstmaxrf` | 1, 0 (= nstsv) | state window; `nstminrf > nstmaxrf` = empty window (full eps with `write_eps`) |
| `write_vzz` | .false. | write `VZZQ_<iq>.OUT` (pairs inside the window) and `PMATQ0.OUT` |
| `write_eps` | .false. | write `EPSQ_<iq>_exp.OUT` (all pairs except those inside the window) and `EPSQ0_exp.OUT` |
| `bare_coul` | .false. | use the bare 4π/\|q+G\|² for q+G ≠ 0 instead of ELK's regularised `gclq` (written to VARIABLES.OUT as 0/1) |

Also needed for BCSDiel: `wrtvars .true.`.

`bare_coul`: ELK's regularised value (average of 4π/q'² over a grid cell around q) is not
invariant under the point group, so ε at q of the same star differs by up to 16% (doc P1-14). With
the bare value the star members agree to ~1e-3 (the residual of ELK's χ0), and BCSDiel's star
unfolding is consistent. It applies to VZZ and to ε_ext alike; q = 0 is unchanged (head and wings come
from PMAT, the body is 4π/G² in both cases). Stock tasks 180/320 always use the regularised value.

Grids, frequencies and broadening work as for task 320:
- ngridq is set equal to ngridk;
- frequencies come from `wplot`;
- the broadening is `swidth`.

## q = 0 output for BCSDiel (q0mode 1, Drude term)
- `PMATQ0.OUT` (written by `vzz`, with `write_vzz`): for every window pair (i,j), including i = j, at every k:
  - the raw momentum matrix element p_ij(1:3), as returned by `getpmat`;
  - s_ij(G) = v^½(G) ρ_ij(G) at q = 0.

  From these BCSDiel builds the 3×3 head, the Cartesian wings and the Drude term.
- `EPSQ0_exp.OUT` (written by `epsext`, with `write_eps`): ε_ext at q = 0 in tensor form, with a 3×3 head and wings for x, y and z. The formulas are those of `genvchi0` with `t3hw=.true.` (task 320), in double precision.

ELK's own response tasks have no intraband (Drude) term at q = 0. Only task 121 adds one, with `intraband`, using the diagonal p_ii. See the BCSDiel documentation, section "The q=0 point".

## Binary per-q output (since 2026-12-14)
Task 181 computes and writes one irreducible q-point at a time, so memory holds a single q-point.
- `VZZQ_<iq>.OUT`: a header (version, ngrf, nstates, nkptnr, iq, nqpt, window state indices, q, G-vectors, k-points), then the complex(8) array `vzz(ngrf,ngrf,nstates,nstates,nkptnr)`.
- `EPSQ_<iq>_exp.OUT`: a header (version, ngrf, nwrf, iq, nqpt, q, G-vectors, wrf), then `eps(ngrf,ngrf,nwrf)`.

Both are Fortran stream files in native byte order. The exact layouts are in the headers of `putvzzq.f90` and `putepsq.f90`.

They replace the text files `VZZ_<G>_<G'>.OUT` and `EPS_<G>_<G'>_exp.OUT` of the 9.5.14 mod. The binary files:
- are 5× smaller and keep full precision;
- avoid the ambiguous file names for G components with two digits.

BCSDiel still reads the old text files.

`genvchi0ext` sums the pairs of a k-point as one `zgemm`, using B(GG', pair) × Z(pair, ω). The old code did one `zaxpy` per pair and frequency under locks, as stock `genvchi0` still does. The result is the same to 5e-15.

New files:
- `writevzz.f90` — the task 181 driver.
- `vzz.f90`, `genvzz.f90`, `putvzzq.f90` — the VZZ matrices, binary, one file per q-point.
- `epsext.f90`, `genvchi0ext.f90`, `putepsq.f90` — ε_ext, binary, one file per q-point.
- `putpmatq0.f90`, `putepsq0.f90` — the q = 0 files above.

Edited files (every edit is marked `! BCSDiel modification`):
- `elk.f90` — task 181 added to the task list and dispatched.
- `modmain.f90`, `readinput.f90` — the 4 new input variables.
- `init1.f90`:
  - task 181 added to the list of tasks that use single-precision radial functions (needed in ELK 11);
  - `ivkiknr` and `scissor` written to VARIABLES.OUT.
- `init2.f90`:
  - task 181 added to the tasks that force equal k and q grids and that compute `gclq`;
  - `ivqiqnr` written to VARIABLES.OUT.
- `init3.f90`:
  - task 181 gets the `wplot` frequencies;
  - `nstminrf` and `nstmaxrf` written to VARIABLES.OUT.
- `Makefile` — the new files.

Rebuilding after editing a module: make's built-in Modula-2 rule (`%.o: %.mod`) makes it treat
`modmain.o` as up to date because `modmain.mod` exists. Delete `modmain.o modmain.mod` (or run
`make -r`) and touch the files that use the module.

## Differences from elk-9.5.14_mod
**Precision.** VZZ and ε_ext are accumulated in double precision. Stock ELK 11 accumulates χ0 in single precision in tasks 180/320. The wavefunction products themselves are single precision, as in every ELK version (`genwfsvp_sp`).

**Stock code untouched.** `genvchi0` and `epsinv` are not changed, so tasks 180/320 behave exactly as in stock ELK 11. The old mod edited both.

**Fixes (doc issue P1-9 and others):**
- `EPS_*_exp.OUT` is written once, after the q loop. Before, it was rewritten at every q.
- Task 181 no longer writes an `EPSINV.OUT`. Before, that file held the inverse of ε_ext only.
- The VZZ matrices are summed over MPI processes. Before, only the master's k-points were written.
- In the VZZ header, the G' Cartesian line now really contains G'.
- The header integers are written in I0 format, so large values no longer overflow.

## Validation
In `tests/Si_444_elk11`, `validate_part1.py` passes 14/14. Comparing BCSDiel with ELK:
- ε_int + ε_ext − 1 vs the full ε: 3.7e-15;
- 1/[ε⁻¹]_GG: 5.9e-15;
- against stock tasks 180/320: about 1e-6, limited by their single-precision χ0.
