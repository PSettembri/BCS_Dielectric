
! Copyright (C) 2010 S. Sharma, J. K. Dewhurst and E. K. U. Gross.
! This file is distributed under the terms of the GNU General Public License.
! See the file COPYING for license details.

! BCSDiel modification (task 181). Same matrix as genvchi0 for one k-point,
! but kept separately for every pair (i,j) of states in the window and without the
! occupation and frequency factors, in double precision:
!   b(G,G',i,j) = v^1/2(q+G) rho_ij(q+G) rho_ij(q+G')* v^1/2(q+G')
! At q = 0 the head and wings are those of genvchi0 with t3hw = .false. (trace of
! the 3 x 3 head and (px+py+pz)/3 wings); they are infinite for e_i = e_j, which is
! harmless because those pairs have zero occupation difference.
! At q = 0 it also returns, for BCSDiel's own 3 x 3 head and Cartesian wings and the
! Drude term, the raw momentum matrix elements pq(1:3,i,j) (as getpmat, not divided by
! Omega) and sq(G,i,j) = v^1/2(G) rho_ij(G), for all window pairs including i = j.
subroutine genvzz(ik,iq,vqpl,gclgq,jlgqr,ylmgq,sfacgq,nstates,idx,b,pq,sq)
use modmain
use modomp
implicit none
! arguments
integer, intent(in) :: ik,iq
real(8), intent(in) :: vqpl(3),gclgq(ngrf),jlgqr(njcmax,nspecies,ngrf)
complex(8), intent(in) :: ylmgq(lmmaxo,ngrf),sfacgq(ngrf,natmtot)
integer, intent(in) :: nstates,idx(nstates)
complex(8), intent(out) :: b(ngrf,ngrf,nstates,nstates)
complex(8), intent(inout) :: pq(3,nstates,nstates),sq(ngrf,nstates,nstates)
! local variables
logical tq0
integer isym,jk,jkq,nthd
integer ist,jst,kst,lst,jg
real(8) vkql(3),eij,t1
complex(8) z1
! automatic arrays
integer ngp(nspnfv),ngpq(nspnfv)
! allocatable arrays
integer, allocatable :: igpig(:,:),igpqig(:,:)
complex(4), allocatable :: wfmt(:,:,:,:),wfir(:,:,:)
complex(4), allocatable :: wfmtq(:,:,:,:),wfirq(:,:,:)
complex(4), allocatable :: crhomt(:,:),crhoir(:)
complex(8), allocatable :: zrhoig(:),pmat(:,:,:)
! check if q = 0
tq0=(sum(abs(vqpl(:))) < epslat)
! k+q-vector in lattice coordinates (not folded: the wavefunctions are generated
! at the actual vector, only eigenvalues are taken from the equivalent point)
vkql(1:3)=vkl(1:3,ik)+vqpl(1:3)
! equivalent reduced k-points for k and k+q
jk=ivkik(ivk(1,ik),ivk(2,ik),ivk(3,ik))
call findkpt(vkql,isym,jkq)
! generate the wavefunctions for the window states at k and k+q
allocate(igpig(ngkmax,nspnfv))
allocate(wfmt(npcmtmax,natmtot,nspinor,nstates),wfir(ngtc,nspinor,nstates))
call genwfsvp_sp(.false.,.false.,nstates,idx,ngdgc,igfc,vkl(:,ik),ngp,igpig, &
 wfmt,ngtc,wfir)
deallocate(igpig)
allocate(igpqig(ngkmax,nspnfv))
allocate(wfmtq(npcmtmax,natmtot,nspinor,nstates),wfirq(ngtc,nspinor,nstates))
call genwfsvp_sp(.false.,.false.,nstates,idx,ngdgc,igfc,vkql,ngpq,igpqig, &
 wfmtq,ngtc,wfirq)
deallocate(igpqig)
! read the momentum matrix elements from file for q = 0
if (tq0) then
  allocate(pmat(nstsv,nstsv,3))
  call getpmat(vkl(:,ik),pmat)
  do jst=1,nstates
    do ist=1,nstates
      pq(1:3,ist,jst)=pmat(idx(ist),idx(jst),1:3)
    end do
  end do
! divide by unit cell volume
  t1=1.d0/omega
  pmat(1:nstsv,1:nstsv,1:3)=t1*pmat(1:nstsv,1:nstsv,1:3)
end if
call holdthd(nstates,nthd)
!$OMP PARALLEL DEFAULT(SHARED) &
!$OMP PRIVATE(crhomt,crhoir,zrhoig) &
!$OMP PRIVATE(jst,kst,lst,eij,t1,jg,z1) &
!$OMP NUM_THREADS(nthd)
allocate(crhomt(npcmtmax,natmtot),crhoir(ngtc),zrhoig(ngrf))
!$OMP DO SCHEDULE(DYNAMIC)
do ist=1,nstates
  kst=idx(ist)
  do jst=1,nstates
    lst=idx(jst)
    eij=evalsv(kst,jk)-evalsv(lst,jkq)
! compute the complex density in G+q-space
    call gencrho(.true.,.true.,ngtc,wfmt(:,:,:,ist),wfir(:,:,ist), &
     wfmtq(:,:,:,jst),wfirq(:,:,jst),crhomt,crhoir)
    call zftcf(ngrf,jlgqr,ylmgq,ngrf,sfacgq,crhomt,crhoir,zrhoig)
    if (tq0) sq(1:ngrf,ist,jst)=gclgq(1:ngrf)*zrhoig(1:ngrf)
! body (Hermitian in G,G')
    do jg=1,ngrf
      z1=gclgq(jg)*conjg(zrhoig(jg))
      b(1:ngrf,jg,ist,jst)=gclgq(1:ngrf)*zrhoig(1:ngrf)*z1
    end do
! q = 0: head and wings from the momentum matrix elements (as genvchi0, t3hw=F)
    if (tq0) then
      t1=sum(dble(pmat(kst,lst,1:3))**2+aimag(pmat(kst,lst,1:3))**2)/3.d0
      b(1,1,ist,jst)=(fourpi/eij**2)*t1
      t1=-sqrt(fourpi)/eij
      z1=(t1/3.d0)*(pmat(kst,lst,1)+pmat(kst,lst,2)+pmat(kst,lst,3))
      b(1,2:ngrf,ist,jst)=z1*conjg(zrhoig(2:ngrf))*gclgq(2:ngrf)
      b(2:ngrf,1,ist,jst)=conjg(b(1,2:ngrf,ist,jst))
    end if
  end do
end do
!$OMP END DO
deallocate(crhomt,crhoir,zrhoig)
!$OMP END PARALLEL
call freethd(nthd)
deallocate(wfmt,wfir,wfmtq,wfirq)
if (tq0) deallocate(pmat)
end subroutine
