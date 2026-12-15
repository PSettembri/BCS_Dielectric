
! Copyright (C) 2010 J. K. Dewhurst, S. Sharma and E. K. U. Gross.
! This file is distributed under the terms of the GNU General Public License.
! See the file COPYING for license details.

! Task 181 (BCSDiel modification, ported from elk-9.5.14_mod to elk-11.2.3).
! Input for BCSDiel, states nstminrf..nstmaxrf (the "window"):
!   write_vzz = .true. : B^{ij}_{GG'}(k,q) = v^1/2 rho_ij(q+G) rho_ij(q+G')* v^1/2
!                        for all i,j in the window, all non-reduced k, irreducible q
!                        -> VZZ_<G>_<G'>.OUT                       (vzz, genvzz, putvzz)
!   write_eps = .true. : eps_ext(G,G',q,w) = delta - v^1/2 chi0 v^1/2 with all pairs
!                        EXCEPT those with both states in the window
!                        -> EPS_<G>_<G'>_exp.OUT              (epsext, genvchi0ext, putepsexp)
! Both are accumulated in double precision (stock ELK 11 uses single precision for
! chi0), so that eps_int(BCSDiel) + eps_ext - 1 reproduces the full eps to ~1e-14.
subroutine writevzz
use modmain
use modmpi
implicit none
! initialise global variables
call init0
call init1
call init2
call init3
! read density and potentials from file
call readstate
! find the new linearisation energies
call linengy
! generate the APW radial functions
call genapwfr
! generate the local-orbital radial functions
call genlofr
! read the eigenvalues and occupation numbers from file
call readevalsv
call readoccsv
! state window: nstmaxrf = 0 means up to the last state
if (nstmaxrf < 1) nstmaxrf=nstsv
if ((nstminrf < 1).or.(nstmaxrf > nstsv)) then
  write(*,*)
  write(*,'("Error(writevzz): invalid state window nstminrf, nstmaxrf :",2(X,I0))') &
   nstminrf,nstmaxrf
  write(*,'(" nstsv : ",I0)') nstsv
  write(*,*)
  stop
end if
if (write_vzz) then
  if (nstminrf > nstmaxrf) then
    write(*,*)
    write(*,'("Error(writevzz): empty state window with write_vzz :",2(X,I0))') &
     nstminrf,nstmaxrf
    write(*,*)
    stop
  end if
  call vzz
  if (mp_mpi) then
    write(*,*)
    write(*,'("Info(writevzz):")')
    write(*,'(" v^1/2 Z(G) Z(G'')* v^1/2 for the states ",I0," to ",I0, &
     &", all k and q, written to VZZQ_<iq>.OUT (binary)")') nstminrf,nstmaxrf
  end if
end if
if (write_eps) then
  call epsext
  if (mp_mpi) then
    write(*,*)
    write(*,'("Info(writevzz):")')
    write(*,'(" RPA eps(G,G'',q,w) without the pairs inside the window, &
     &written to EPSQ_<iq>_exp.OUT (binary)")')
  end if
end if
end subroutine
