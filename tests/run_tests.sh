#!/bin/bash
# BCSDiel regression tests: Si and Al 4x4x4 (minutes on a workstation).
#
#   tests/run_tests.sh            run ELK (if its outputs are missing), BCSDiel and all checks
#   FORCE_ELK=1 tests/run_tests.sh  rerun ELK as well
#
# Environment: ELK (default: elk-11.2.3_mod/src/elk of this repo), BCSDIEL (src/BCSdiel),
# WORK (tests/work, gitignored), OMP_NUM_THREADS. Python 3 with numpy is needed.
# Exit status 0 if every check passes. See tests/README.md.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(dirname "$HERE")
ELK=${ELK:-$REPO/elk-11.2.3_mod/src/elk}
BCSDIEL=${BCSDIEL:-$REPO/src/BCSdiel}
WORK=${WORK:-$HERE/work}
SPPATH=$REPO/elk-11.2.3_mod/species/
V=$HERE/validate
PY="python3 -I"
ulimit -s unlimited 2>/dev/null
[ -x "$ELK" ] || { echo "ELK binary not found: $ELK (build elk-11.2.3_mod or set ELK)"; exit 2; }
[ -x "$BCSDIEL" ] || { echo "BCSDiel binary not found: $BCSDIEL (make in src or set BCSDIEL)"; exit 2; }
mkdir -p "$WORK"
LOG=$WORK/run_tests.log
: > "$LOG"
NPASS=0; NFAIL=0; FAILED=""
ok()   { NPASS=$((NPASS+1)); printf "  PASS  %s\n" "$1" | tee -a "$LOG"; }
bad()  { NFAIL=$((NFAIL+1)); FAILED="$FAILED\n    $1"; printf "  FAIL  %s\n" "$1" | tee -a "$LOG"; }
say()  { printf "%s\n" "$1" | tee -a "$LOG"; }

# ---------------------------------------------------------------- ELK
# elk_mod: ground state + task 181; the reference runs start from its STATE.OUT
elk_run() {   # system dir
  local s=$1 d=$WORK/$1/$2
  mkdir -p "$d"
  sed "s|@SPPATH@|$SPPATH|" "$HERE/$s/$2/elk.in" > "$d/elk.in"
  if [ "$2" != elk_mod ]; then   # ground state of elk_mod (not its task 181 output)
    for f in "$WORK/$s/elk_mod/"*.OUT; do
      case $(basename "$f") in VZZQ_*|EPSQ*|PMATQ0.OUT|INFO.OUT) ;; *) cp "$f" "$d/";; esac
    done
  fi
  (cd "$d" && "$ELK" > elk.log 2>&1) || { bad "ELK $s/$2 (see $d/elk.log)"; return 1; }
  say "  ELK $s/$2 done"
}
elk_system() {   # system, reference runs...
  local s=$1; shift
  if [ -n "${FORCE_ELK:-}" ] || [ ! -e "$WORK/$s/elk_mod/VZZQ_1.OUT" ]; then
    elk_run "$s" elk_mod || return 1
    for r in "$@"; do elk_run "$s" "$r"; done
  else
    say "  ELK $s: outputs present in $WORK/$s (FORCE_ELK=1 to rerun)"
  fi
}

# ---------------------------------------------------------------- BCSDiel
# bcs <system> <run> [input dir]: links the ELK outputs, copies input.in and runs
bcs() {
  local s=$1 r=$2 src=${3:-$HERE/$1/$2} d=$WORK/$1/$2
  mkdir -p "$d/VZZ" "$d/EPSELK" "$d/EPS"
  [ "$src" -ef "$d" ] || cp "$src/input.in" "$d/"
  for f in VARIABLES.OUT EFERMI.OUT EVALSV.OUT OCCSV.OUT GAP.OUT; do ln -sf ../elk_mod/$f "$d/$f"; done
  (cd "$d/VZZ" && rm -f VZZQ_*.OUT PMATQ0.OUT && ln -sf ../../elk_mod/VZZQ_*.OUT . && ln -sf ../../elk_mod/PMATQ0.OUT .)
  (cd "$d/EPSELK" && rm -f EPSQ_*_exp.OUT EPSQ0_exp.OUT && ln -sf ../../elk_mod/EPSQ_*_exp.OUT . && ln -sf ../../elk_mod/EPSQ0_exp.OUT .)
  (cd "$d" && "$BCSDIEL" > bcsdiel.log 2>&1) || { bad "BCSDiel $s/$r (see $d/bcsdiel.log)"; return 1; }
}
# cmp <name> <dir a> <dir b> <tol> [files...]: cmp_runs.py worst relative difference
cmp() {
  local n=$1 a=$2 b=$3 tol=$4; shift 4
  local w; w=$($PY "$V/cmp_runs.py" "$a" "$b" "$@" 2>&1 | tee -a "$LOG" | awk '/^worst/{print $3}')
  if [ -n "$w" ] && $PY -c "import sys; sys.exit(0 if float('$w') <= $tol else 1)"; then ok "$n (worst $w)"; else bad "$n (worst ${w:-?}, tol $tol)"; fi
}
# validator whose last line is 'summary: n / m passed'
summary() {
  local n=$1; shift
  local out; out=$("$@" 2>&1); echo "$out" >> "$LOG"
  local s; s=$(echo "$out" | awk '/summary:/{print $(NF-3), $(NF-1)}' | tail -1)
  set -- $s
  if [ $# -eq 2 ] && [ "$1" = "$2" ]; then ok "$n ($1/$2)"; else bad "$n (${1:-?}/${2:-?}, details in $LOG)"; fi
}
grepcheck() {   # name file pattern(expected present: 1, absent: 0)
  if grep -q "$3" "$2"; then [ "$4" = 1 ] && ok "$1" || bad "$1"; else [ "$4" = 0 ] && ok "$1" || bad "$1"; fi
}

say "BCSDiel tests: ELK=$ELK BCSDIEL=$BCSDIEL WORK=$WORK"
T0=$(date +%s)

# ================================================================= Si 4x4x4
say ""; say "=== Si 4x4x4 (window 3..6)"
elk_system si444 ref_modfull ref_orig
S=$WORK/si444
say "--- Part 1"
bcs si444 bcsdiel; bcs si444 bcsdiel_q0
summary "Part 1 vs ELK (validate_part1.py)" $PY "$V/validate_part1.py" "$S"
summary "q = 0 head/wings (validate_q0.py)" $PY "$V/validate_q0.py" "$S"
say "--- Part 2: grid points as random points (must equal Part 1)"
$PY "$V/mkrand_grid.py" "$S/elk_mod" "$S/kp_grid.dat" 1 >> "$LOG" 2>&1
$PY "$V/mkrand_grid.py" "$S/elk_mod" "$S/kp_jit.dat" 1 0.1 >> "$LOG" 2>&1
for r in bcsdiel_rand_grid bcsdiel_rand_grid0; do mkdir -p "$S/$r"; cp "$S/kp_grid.dat" "$S/$r/kp_random.dat"; bcs si444 $r; done
mkdir -p "$S/bcsdiel_rand_jit"; cp "$S/kp_jit.dat" "$S/bcsdiel_rand_jit/kp_random.dat"; bcs si444 bcsdiel_rand_jit
cmp "random = grid, q0mode 1" "$S/bcsdiel_rand_grid" "$S/bcsdiel_q0" 1e-11
cmp "random = grid, q0mode 0" "$S/bcsdiel_rand_grid0" "$S/bcsdiel" 1e-11
# q != 0 blocks of eps00_q.dat only: at q = 0 the vertex corrects a dispersion the
# jittered points (grid energies kept) do not have
w=$($PY "$V/cmp_blocks.py" "$S/bcsdiel_rand_jit/eps00_q.dat" "$S/bcsdiel_q0/eps00_q.dat")
$PY -c "import sys; sys.exit(0 if float('${w:-1}') < 1e-11 else 1)" && ok "jittered grid points, q != 0 ($w)" || bad "jittered grid points, q != 0 (${w:-?})"
grepcheck "input-energy check: grid points pass" "$S/bcsdiel_rand_grid/bcsdiel.log" "Warning(read_random)" 0
say "--- Part 2: independent Python reference (random points, energies, signed gaps)"
mkdir -p "$S/bcsdiel_rand_ref"
$PY "$V/validate_part2.py" gen "$S" bcsdiel_rand_ref >> "$LOG" 2>&1
for r in bcsdiel_rand_bcs1 bcsdiel_rand_bcs2; do mkdir -p "$S/$r"; cp "$S/bcsdiel_rand_ref/"{kp_random.dat,gap_of_k.dat} "$S/$r/"; done
for r in bcsdiel_rand_ref bcsdiel_rand_bcs1 bcsdiel_rand_bcs2; do
  bcs si444 $r && { $PY "$V/validate_part2.py" check "$S" $r >> "$LOG" 2>&1 && ok "Python reference $r" || bad "Python reference $r"; }
done
grepcheck "input-energy check: random energies flagged" "$S/bcsdiel_rand_ref/bcsdiel.log" "median |e_input - e_ELK| > rand_echeck_tol" 1
say "--- Part 2: BCS kernel with Delta = 0 equals the normal state"
d=$S/bcsdiel_rand_d0; mkdir -p "$d"; cp "$S/kp_grid.dat" "$d/kp_random.dat"
$PY - "$d" <<'EOF' >> "$LOG" 2>&1
import sys, numpy as np
d = sys.argv[1]; a = np.loadtxt(d + "/kp_random.dat", comments="#")
with open(d + "/gap_of_k.dat", "w") as f:
    f.write("# test gaps (scaled to 0 by bcs_gap_scale)\n")
    for e in a[:, 3]: f.write(f"{e:.16e} 1.0e-3\n")
EOF
cp "$HERE/si444/bcsdiel_rand_grid/input.in" "$d/"
printf "\nrand_gap_file\ngap_of_k.dat\n\nbcs_temp\n0.0\n\nbcs_gap_scale\n0.0\n" >> "$d/input.in"
# Si: rounding-level agreement (~1e-10 of the peak values; small eps_gg1 elements amplify it);
# with Fermi-Dirac occupations at T = swidth/k_B (Nb) the two are identical bit for bit
bcs si444 bcsdiel_rand_d0 "$d" && cmp "Delta = 0, T = 0 vs normal state" "$d" "$S/bcsdiel_rand_grid" 1e-8 \
  eps00_Gamma.dat eps00_q.dat eps_iso_lfe.dat loss_iso_lfe.dat
say "--- Part 2: rand_split selects the same points as a split file"
d=$S/bcsdiel_rand_split; mkdir -p "$d" "$S/bcsdiel_rand_odd"
cp "$S/bcsdiel_rand_ref/kp_random.dat" "$d/"
$PY - "$S/bcsdiel_rand_ref/kp_random.dat" "$S/bcsdiel_rand_odd/kp_random.dat" <<'EOF'
import sys
L = [l for l in open(sys.argv[1]).read().splitlines() if l.strip()]
body = L[1:][0::2]
h = L[0].split(); h[1] = str(len(body))
open(sys.argv[2], "w").write(" ".join(h) + "\n" + "\n".join(body) + "\n")
EOF
cp "$HERE/si444/bcsdiel_rand_ref/input.in" "$d/"; printf "\nrand_split\n2 1\n" >> "$d/input.in"
bcs si444 bcsdiel_rand_split "$d"; bcs si444 bcsdiel_rand_odd "$HERE/si444/bcsdiel_rand_ref"
cmp "rand_split 2 1 = odd lines of the file" "$d" "$S/bcsdiel_rand_odd" 0
say "--- Part 2: band interpolation (task 11) exact at the grid points"
d=$S/bcsdiel_sample; mkdir -p "$d"
printf "tasks\n0\n1\n11\n13\n2\n\nq0mode\n1\n\nq0dir\n1.0 0.0 0.0\n\nrand_npts\n200\n\neta_rand\n0.005\n" > "$d/input.in"
if bcs si444 bcsdiel_sample "$d"; then
  e=$(awk '/max \|e - e_grid\|/{print $(NF-1)}' "$d/bcsdiel.log" | head -1)
  $PY -c "import sys; sys.exit(0 if float('${e:-1}') < 1e-10 else 1)" && ok "interpolation exact at the grid points ($e Ha)" || bad "interpolation at the grid points (${e:-?} Ha)"
fi

# ================================================================= Al 4x4x4 (metal: Drude)
say ""; say "=== Al 4x4x4 (metal, window 4..9)"
elk_system al444 ref_modfull ref_orig ref_121 ref_121d
for r in bcsdiel bcsdiel_q0 bcsdiel_drude bcsdiel_drude_elk; do bcs al444 $r; done
summary "q = 0 head/wings and Drude vs ELK (validate_q0.py)" $PY "$V/validate_q0.py" "$WORK/al444"

say ""
say "$NPASS passed, $NFAIL failed ($(( $(date +%s) - T0 )) s); log: $LOG"
[ $NFAIL -eq 0 ] || { printf "failed:$FAILED\n"; exit 1; }
