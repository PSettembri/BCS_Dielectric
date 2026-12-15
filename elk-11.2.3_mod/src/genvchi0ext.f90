
! Copyright (C) 2008 J. K. Dewhurst, S. Sharma and C. Ambrosch-Draxl.
! This file is distributed under the terms of the GNU General Public License.
! See the file COPYING for license details.

! BCSDiel modification (task 181, write_eps): double-precision copy of genvchi0
! (elk-11.2.3, t3hw = .false., full matrix) that skips the pairs with BOTH states
! inside the window nstminrf..nstmaxrf. Accumulates v^1/2 chi0_ext v^1/2.
! At q = 0 it also accumulates the 3 x 3 head vchi0h and the Cartesian wings vchi0wu
! (row: head index a, column G) and vchi0wl (row G, column a) exactly as genvchi0 with
! t3hw = .true. (task 320), so that BCSDiel can project them on any direction.
subroutine genvchi0ext(ik,lock,vqpl,gclgq,jlgqr,ylmgq,sfacgq,vchi0,vchi0h, &
 vchi0wu,vchi0wl)
use modmain
use modomp
implicit none
! arguments
integer, intent(in) :: ik
integer(omp_lock_kind), intent(inout) :: lock(nwrf)
real(8), intent(in) :: vqpl(3),gclgq(ngrf),jlgqr(njcmax,nspecies,ngrf)
complex(8), intent(in) :: ylmgq(lmmaxo,ngrf),sfacgq(ngrf,natmtot)
complex(8), intent(inout) :: vchi0(ngrf,ngrf,nwrf)
complex(8), intent(inout) :: vchi0h(3,3,nwrf),vchi0wu(3,ngrf,nwrf)
complex(8), intent(inout) :: vchi0wl(ngrf,3,nwrf)
! local variables
logical tq0
integer isym,jk,jkq,iw,nthd
integer nst,nstq,ist,jst,kst,lst
integer nm2,jg,i,j,np,ipr
real(8) vkql(3),ei,ej,eij,t1
complex(8) z1
! automatic arrays
integer idx(nstsv),idxq(nstsv)
integer ngp(nspnfv),ngpq(nspnfv)
! allocatable arrays
integer, allocatable :: igpig(:,:),igpqig(:,:)
complex(4), allocatable :: wfmt(:,:,:,:),wfir(:,:,:)
complex(4), allocatable :: wfmtq(:,:,:,:),wfirq(:,:,:)
complex(4), allocatable :: crhomt(:,:),crhoir(:)
complex(8), allocatable :: zrhoig(:),pmat(:,:,:),b(:,:)
complex(8), allocatable :: bm(:,:),zm(:,:),vk(:,:)
integer, allocatable :: ip(:,:)
real(8), allocatable :: tp(:)
complex(8), allocatable :: a3(:,:),bwu(:,:),bwl(:,:)
! check if q = 0
tq0=(sum(abs(vqpl(:))) < epslat)
! k+q-vector in lattice coordinates
vkql(1:3)=vkl(1:3,ik)+vqpl(1:3)
! equivalent reduced k-points for k and k+q
jk=ivkik(ivk(1,ik),ivk(2,ik),ivk(3,ik))
call findkpt(vkql,isym,jkq)
! count and index states at k and k+q in energy window
nst=0
do ist=1,nstsv
  if (abs(evalsv(ist,jk)-efermi) > emaxrf) cycle
  nst=nst+1
  idx(nst)=ist
end do
nstq=0
do ist=1,nstsv
  if (abs(evalsv(ist,jkq)-efermi) > emaxrf) cycle
  nstq=nstq+1
  idxq(nstq)=ist
end do
! generate the wavefunctions for all states at k and k+q in energy window
allocate(igpig(ngkmax,nspnfv))
allocate(wfmt(npcmtmax,natmtot,nspinor,nst),wfir(ngtc,nspinor,nst))
call genwfsvp_sp(.false.,.false.,nst,idx,ngdgc,igfc,vkl(:,ik),ngp,igpig,wfmt, &
 ngtc,wfir)
deallocate(igpig)
allocate(igpqig(ngkmax,nspnfv))
allocate(wfmtq(npcmtmax,natmtot,nspinor,nstq),wfirq(ngtc,nspinor,nstq))
call genwfsvp_sp(.false.,.false.,nstq,idxq,ngdgc,igfc,vkql,ngpq,igpqig,wfmtq, &
 ngtc,wfirq)
deallocate(igpqig)
! read the momentum matrix elements from file for q = 0
if (tq0) then
  allocate(pmat(nstsv,nstsv,3))
  call getpmat(vkl(:,ik),pmat)
! divide by unit cell volume
  t1=1.d0/omega
  pmat(1:nstsv,1:nstsv,1:3)=t1*pmat(1:nstsv,1:nstsv,1:3)
end if
nm2=ngrf**2
! list of the contributing pairs (both states in the window: computed by BCSDiel)
allocate(ip(2,nst*nstq),tp(nst*nstq))
np=0
do ist=1,nst
  kst=idx(ist)
  do jst=1,nstq
    lst=idxq(jst)
    if ((kst >= nstminrf).and.(kst <= nstmaxrf).and. &
        (lst >= nstminrf).and.(lst <= nstmaxrf)) cycle
    t1=wkptnr*omega*(occsv(kst,jk)-occsv(lst,jkq))
    if (abs(t1) < 1.d-8) cycle
    np=np+1
    ip(1,np)=ist; ip(2,np)=jst
    tp(np)=t1
  end do
end do
if (np == 0) goto 10
! each pair contributes a rank-1 matrix b_p(G,G') = s_p(G) s_p(G')* (with the q = 0
! head and wings of t3hw = .false.) times zw_p(w): v chi0 = B Z, one matrix product
! per k-point (BLAS 3) instead of one zaxpy per pair and frequency
allocate(bm(nm2,np),zm(np,nwrf))
call holdthd(np,nthd)
!$OMP PARALLEL DEFAULT(SHARED) &
!$OMP PRIVATE(crhomt,crhoir,zrhoig,b,ist,jst) &
!$OMP PRIVATE(kst,lst,ei,ej,eij,t1) &
!$OMP PRIVATE(iw,jg,z1,i,j,a3,bwu,bwl) &
!$OMP NUM_THREADS(nthd)
allocate(crhomt(npcmtmax,natmtot),crhoir(ngtc))
allocate(zrhoig(ngrf),b(ngrf,ngrf))
allocate(a3(3,3),bwu(3,ngrf),bwl(ngrf,3))
!$OMP DO SCHEDULE(DYNAMIC)
do ipr=1,np
  ist=ip(1,ipr); jst=ip(2,ipr)
  kst=idx(ist); lst=idxq(jst)
  ei=evalsv(kst,jk)
  ej=evalsv(lst,jkq)
  eij=ei-ej
! frequency-dependent part in response function formula for all frequencies
  zm(ipr,1:nwrf)=tp(ipr)/(eij+wrf(1:nwrf))
! compute the complex density in G+q-space
  call gencrho(.true.,.true.,ngtc,wfmt(:,:,:,ist),wfir(:,:,ist), &
   wfmtq(:,:,:,jst),wfirq(:,:,jst),crhomt,crhoir)
  call zftcf(ngrf,jlgqr,ylmgq,ngrf,sfacgq,crhomt,crhoir,zrhoig)
! body (Hermitian)
  do jg=1,ngrf
    z1=gclgq(jg)*conjg(zrhoig(jg))
    b(1:ngrf,jg)=gclgq(1:ngrf)*zrhoig(1:ngrf)*z1
  end do
! case of q = 0: trace of 3 x 3 head and (px+py+pz)/3 wings (t3hw = .false.)
  if (tq0) then
    t1=sum(dble(pmat(kst,lst,1:3))**2+aimag(pmat(kst,lst,1:3))**2)/3.d0
    b(1,1)=(fourpi/eij**2)*t1
    t1=-sqrt(fourpi)/eij
    z1=(t1/3.d0)*(pmat(kst,lst,1)+pmat(kst,lst,2)+pmat(kst,lst,3))
    b(1,2:ngrf)=z1*conjg(zrhoig(2:ngrf))*gclgq(2:ngrf)
    b(2:ngrf,1)=conjg(b(1,2:ngrf))
! 3 x ngrf Cartesian wings (genvchi0, t3hw = .true.)
    bwu(:,:)=0.d0
    bwl(:,:)=0.d0
    t1=-sqrt(fourpi)/eij
    do i=1,3
      z1=t1*pmat(kst,lst,i)
      bwu(i,2:ngrf)=z1*conjg(zrhoig(2:ngrf))*gclgq(2:ngrf)
      bwl(2:ngrf,i)=conjg(bwu(i,2:ngrf))
    end do
! 3 x 3 head with the alternative formula of genvchi0 (multiplied by zw/wrf)
    t1=-fourpi/eij
    do j=1,3
      z1=t1*conjg(pmat(kst,lst,j))
      a3(1:3,j)=z1*pmat(kst,lst,1:3)
    end do
    do iw=1,nwrf
      call omp_set_lock(lock(iw))
      vchi0wu(:,:,iw)=vchi0wu(:,:,iw)+zm(ipr,iw)*bwu(:,:)
      vchi0wl(:,:,iw)=vchi0wl(:,:,iw)+zm(ipr,iw)*bwl(:,:)
      vchi0h(:,:,iw)=vchi0h(:,:,iw)+(zm(ipr,iw)/wrf(iw))*a3(:,:)
      call omp_unset_lock(lock(iw))
    end do
  end if
  bm(:,ipr)=reshape(b,[nm2])
end do
!$OMP END DO
deallocate(crhomt,crhoir,zrhoig,b,a3,bwu,bwl)
!$OMP END PARALLEL
call freethd(nthd)
! v chi0(G G', w) of this k-point, then add to the total
allocate(vk(nm2,nwrf))
call zgemm('N','N',nm2,nwrf,np,zone,bm,nm2,zm,np,zzero,vk,nm2)
do iw=1,nwrf
  call omp_set_lock(lock(iw))
  call zaxpy(nm2,zone,vk(:,iw),1,vchi0(:,:,iw),1)
  call omp_unset_lock(lock(iw))
end do
deallocate(bm,zm,vk)
10 continue
deallocate(ip,tp)
deallocate(wfmt,wfir,wfmtq,wfirq)
if (tq0) deallocate(pmat)
end subroutine
