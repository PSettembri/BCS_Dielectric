
! Copyright (C) 2010 J. K. Dewhurst, S. Sharma and E. K. U. Gross.
! This file is distributed under the terms of the GNU General Public License.
! See the file COPYING for license details.

! BCSDiel modification (task 181, write_eps): RPA
!   eps_ext(G,G',q,w) = delta(G,G') - v^1/2 chi0_ext v^1/2
! where chi0_ext contains all pairs except those with both states in the window
! nstminrf..nstmaxrf (an empty window, nstminrf > nstmaxrf, gives the full eps).
! Same steps as epsinv but in double precision, without the inversion and without
! writing EPSINV.OUT; eps_ext is written one q-point at a time (putepsq: binary
! EPSQ_<iq>_exp.OUT), so that the memory is that of one q-point.
subroutine epsext
use modmain
use modmpi
use modomp
implicit none
! local variables
integer iq,ik,ig,iw,n,nthd
! automatic arrays
integer(omp_lock_kind) lock(nwrf)
real(8) vgqc(3,ngrf),gqc(ngrf),gclgq(ngrf)
! allocatable arrays
real(8), allocatable :: jlgqr(:,:,:)
complex(8), allocatable :: ylmgq(:,:),sfacgq(:,:),vchi0(:,:,:)
! q = 0: 3 x 3 head and Cartesian wings (written to EPSQ0_exp.OUT)
complex(8), allocatable :: vchi0h(:,:,:),vchi0wu(:,:,:),vchi0wl(:,:,:)
allocate(jlgqr(njcmax,nspecies,ngrf))
allocate(ylmgq(lmmaxo,ngrf),sfacgq(ngrf,natmtot))
allocate(vchi0(ngrf,ngrf,nwrf))
allocate(vchi0h(3,3,nwrf),vchi0wu(3,ngrf,nwrf),vchi0wl(ngrf,3,nwrf))
! initialise the OpenMP locks
do iw=1,nwrf
  call omp_init_lock(lock(iw))
end do
if (mp_mpi) write(*,*)
! synchronise MPI processes
call mpi_barrier(mpicom,ierror)
! loop over q-points
do iq=1,nqpt
  if (mp_mpi) write(*,'("Info(epsext): ",I0," of ",I0," q-points")') iq,nqpt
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
! zero the response function
  vchi0(:,:,:)=0.d0
  vchi0h(:,:,:)=0.d0
  vchi0wu(:,:,:)=0.d0
  vchi0wl(:,:,:)=0.d0
  call holdthd(nkptnr/np_mpi,nthd)
!$OMP PARALLEL DO DEFAULT(SHARED) &
!$OMP SCHEDULE(DYNAMIC) &
!$OMP NUM_THREADS(nthd)
  do ik=1,nkptnr
! distribute among MPI processes
    if (mod(ik-1,np_mpi) /= lp_mpi) cycle
    call genvchi0ext(ik,lock,vql(:,iq),gclgq,jlgqr,ylmgq,sfacgq,vchi0,vchi0h, &
     vchi0wu,vchi0wl)
  end do
!$OMP END PARALLEL DO
  call freethd(nthd)
! add vchi0 from each process and redistribute
  if (np_mpi > 1) then
    n=ngrf*ngrf*nwrf
    call mpi_allreduce(mpi_in_place,vchi0,n,mpi_double_complex,mpi_sum,mpicom, &
     ierror)
    n=9*nwrf
    call mpi_allreduce(mpi_in_place,vchi0h,n,mpi_double_complex,mpi_sum,mpicom, &
     ierror)
    n=3*ngrf*nwrf
    call mpi_allreduce(mpi_in_place,vchi0wu,n,mpi_double_complex,mpi_sum, &
     mpicom,ierror)
    call mpi_allreduce(mpi_in_place,vchi0wl,n,mpi_double_complex,mpi_sum, &
     mpicom,ierror)
  end if
! q = 0: write the tensor form of eps_ext
  if (mp_mpi.and.(sum(abs(vql(:,iq))) < epslat)) call putepsq0(vchi0h,vchi0wu,vchi0wl)
! negate and add delta(G,G'), write this q-point
  vchi0(:,:,:)=-vchi0(:,:,:)
  do ig=1,ngrf
    vchi0(ig,ig,:)=vchi0(ig,ig,:)+1.d0
  end do
  if (mp_mpi) call putepsq(iq,vchi0)
end do
! destroy the OpenMP locks
do iw=1,nwrf
  call omp_destroy_lock(lock(iw))
end do
deallocate(jlgqr,ylmgq,sfacgq,vchi0,vchi0h,vchi0wu,vchi0wl)
! synchronise MPI processes
call mpi_barrier(mpicom,ierror)
end subroutine
