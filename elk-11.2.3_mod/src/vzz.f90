
! Copyright (C) 2010 J. K. Dewhurst, S. Sharma and E. K. U. Gross.
! This file is distributed under the terms of the GNU General Public License.
! See the file COPYING for license details.

! BCSDiel modification (task 181, write_vzz): computes
!   vzzkq(G,G',i,j,iq,ik) = v^1/2(q+G) rho_ij(k,q+G) rho_ij(k,q+G')* v^1/2(q+G')
! for the states nstminrf..nstmaxrf, all non-reduced k and irreducible q, in double
! precision. Computed and written one q-point at a time (putvzzq: binary VZZQ_<iq>.OUT),
! so that the memory is that of one q-point.
subroutine vzz
use modmain
use modmpi
use modomp
implicit none
! local variables
integer iq,ik,ig,ist,nstates,nthd,n
integer idx(nstsv)
! automatic arrays
real(8) vgqc(3,ngrf),gqc(ngrf),gclgq(ngrf)
! allocatable arrays
real(8), allocatable :: jlgqr(:,:,:)
complex(8), allocatable :: ylmgq(:,:),sfacgq(:,:),vzzq(:,:,:,:,:)
! q = 0: raw p_ij and v^1/2 rho_ij(G) of the window pairs (written to PMATQ0.OUT)
complex(8), allocatable :: pq0(:,:,:,:),sq0(:,:,:,:)
logical tq0
nstates=nstmaxrf-nstminrf+1
do ist=1,nstates
  idx(ist)=nstminrf+ist-1
end do
allocate(jlgqr(njcmax,nspecies,ngrf))
allocate(ylmgq(lmmaxo,ngrf),sfacgq(ngrf,natmtot))
allocate(vzzq(ngrf,ngrf,nstates,nstates,nkptnr))
allocate(pq0(3,nstates,nstates,nkptnr),sq0(ngrf,nstates,nstates,nkptnr))
pq0(:,:,:,:)=0.d0
sq0(:,:,:,:)=0.d0
tq0=.false.
if (mp_mpi) write(*,*)
! synchronise MPI processes
call mpi_barrier(mpicom,ierror)
! loop over q-points
do iq=1,nqpt
  if (mp_mpi) write(*,'("Info(vzz): ",I0," of ",I0," q-points")') iq,nqpt
! generate the G+q-vectors and related functions
  call gengqf(ngrf,vqc(:,iq),vgqc,gqc,jlgqr,ylmgq,sfacgq)
! generate the regularised Coulomb Green's function in G+q-space
  call gengclgq(.true.,iq,ngrf,gqc,gclgq)
! bare Coulomb potential: depends only on |q+G|, hence symmetric over each star of q
! (the regularised gclq is an average over a grid cell and is not); the value for
! q+G = 0 is unused (q = 0 head and wings come from the momentum matrix elements)
  if (bare_coul) then
    do ig=1,ngrf
      if (gqc(ig) > epslat) gclgq(ig)=fourpi/gqc(ig)**2
    end do
  end if
! use the symmetric form
  gclgq(1:ngrf)=sqrt(gclgq(1:ngrf))
  if (sum(abs(vql(:,iq))) < epslat) tq0=.true.
  vzzq(:,:,:,:,:)=0.d0
  call holdthd(nkptnr/np_mpi,nthd)
!$OMP PARALLEL DO DEFAULT(SHARED) &
!$OMP SCHEDULE(DYNAMIC) &
!$OMP NUM_THREADS(nthd)
  do ik=1,nkptnr
! distribute among MPI processes
    if (mod(ik-1,np_mpi) /= lp_mpi) cycle
    call genvzz(ik,iq,vql(:,iq),gclgq,jlgqr,ylmgq,sfacgq,nstates,idx, &
     vzzq(:,:,:,:,ik),pq0(:,:,:,ik),sq0(:,:,:,ik))
  end do
!$OMP END PARALLEL DO
  call freethd(nthd)
! each k-point is computed by one process only: sum over processes
  if (np_mpi > 1) then
    n=ngrf*ngrf*nstates*nstates*nkptnr
    call mpi_allreduce(mpi_in_place,vzzq,n,mpi_double_complex,mpi_sum,mpicom, &
     ierror)
  end if
  if (mp_mpi) call putvzzq(iq,nstates,idx,vzzq)
end do
if (np_mpi > 1) then
  n=3*nstates*nstates*nkptnr
  call mpi_allreduce(mpi_in_place,pq0,n,mpi_double_complex,mpi_sum,mpicom, &
   ierror)
  n=ngrf*nstates*nstates*nkptnr
  call mpi_allreduce(mpi_in_place,sq0,n,mpi_double_complex,mpi_sum,mpicom, &
   ierror)
end if
if (mp_mpi.and.tq0) call putpmatq0(nstates,idx,pq0,sq0)
deallocate(jlgqr,ylmgq,sfacgq,vzzq,pq0,sq0)
! synchronise MPI processes
call mpi_barrier(mpicom,ierror)
end subroutine
