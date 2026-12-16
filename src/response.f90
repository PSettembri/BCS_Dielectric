!----------------------------------------------------------------------
! m_response: Part 1, RPA dielectric matrix on the ELK grid.
!
!   eps_int_GG'(q,w) = delta_GG' - (Omega/N_k) sum_k sum_ij
!        (f_ik - f_jk+q) / (w + e_ik - e_jk+q + i eta) * VZZ_GG'(ij,k,q)
!
! over the state window (exactly ELK genvchi0 restricted to the window).
! It is computed once (compute_epsint) and reused by all tasks:
!   2  eps00_Gamma.dat          head, q = 0
!   3  eps00_q.dat              head, all irreducible q
!   4  eps_GG (no LFE) + histogram, writes EPS/eps_gg_*.dat
!   5  same without writing files
!   6  histogram from EPS/eps_gg_*.dat
!   7  writes EPS/eps_gg1_*.dat; unless combination: LFE + histogram
!   8  same without writing files
!   9  LFE + histogram from EPS/eps_gg1_*.dat
!   10 eps = eps_ext(ELK, EPSELK/) + eps_int - 1, LFE + histogram
!----------------------------------------------------------------------
module m_response
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
use modmain
use m_utils
use m_elkio
use m_histogram
use m_q0
implicit none
private
public :: task_eps00_gamma, task_eps00_q, task_eps_gg, task_eps_gg_file
public :: task_eps_gg1, task_eps_gg1_file, task_combine
public :: epsint_alloc, epsint_q, epsint_q0, epsint_done, col2ijk

! eps_int(ngrf,ngrf,nw,nqpt) and where it came from
complex(8), allocatable :: epsint(:,:,:,:)
logical :: have_epsint=.false.

contains

!======================================================================
! Part 1: eps_int on the ELK grid
!======================================================================
subroutine compute_epsint
integer iq,iq0,ncol
complex(8), allocatable :: z(:,:),z0(:,:)
logical, allocatable :: act(:),act0(:)
if (have_epsint) return
if ((.not.vzz_bin).and.(.not.allocated(vzzkq))) call errstop('compute_epsint', &
 'VZZ matrix elements not read: add task 1 before this task')
ncol=nstates*nstates*nkptnr
call epsint_alloc()
iq0=iq_gamma()
if ((q0mode == 1).and.(iq0 == 0)) call errstop('compute_epsint','q = 0 not in the q-point set')
allocate(z(nw,ncol),act(ncol))
do iq=1,nqpt
  call grid_weights(iq,z,act)
! q = 0: the same weights divided by e_ij, for the head and wings (q0mode 1)
  if ((iq == iq0).and.(q0mode == 1)) then
    allocate(z0(nw,ncol),act0(ncol))
    call grid_weights(iq,z0,act0,.true.)
  end if
  call epsint_q(iq,z,act)
end do
deallocate(z,act)
if (q0mode == 1) then
  call epsint_q0(z0,act0,eta)
  deallocate(z0,act0)
end if
call epsint_done('eps_int computed (ELK grid)')
end subroutine

!----------------------------------------------------------------------
! pair weights of the grid, column ic = (i,j,k) (i fastest):
!   z(w,ic) = Omega (f_ik - f_jk+q)/N_k / (w + e_ik - e_jk+q + i eta)   [ / e_ij if ldiv ]
! act(ic) = .true. for the pairs with |Omega (f_i - f_j)/N_k| >= 1e-8
!----------------------------------------------------------------------
subroutine grid_weights(iq,z,act,ldiv)
integer, intent(in) :: iq
complex(8), intent(out) :: z(nw,nstates*nstates*nkptnr)
logical, intent(out) :: act(nstates*nstates*nkptnr)
logical, intent(in), optional :: ldiv
integer ik,jkq,isym,ist,jst,ic
real(8) t1,eij
logical div
div=.false.
if (present(ldiv)) div=ldiv
ic=0
do ik=1,nkptnr
! irreducible k+q (elkeig/elkocc(:,ik) already hold the values at k)
  call findkpt(vkl(:,ik)+vql(:,iq),isym,jkq)
  do jst=1,nstates
    do ist=1,nstates
      ic=ic+1
      t1=omega*(elkocc(ist,ik)-elkocc(jst,jkq))/dble(nkptnr)
      act(ic)=(abs(t1) >= 1.d-8)
      if (.not.act(ic)) cycle
      eij=elkeig(ist,ik)-elkeig(jst,jkq)
      z(:,ic)=t1/cmplx(w(:)+eij,eta,8)
      if (div) z(:,ic)=z(:,ic)/eij
    end do
  end do
end do
end subroutine

!======================================================================
! eps_int from pair weights (shared by Part 1 and Part 2)
!======================================================================
subroutine epsint_alloc
if (allocated(epsint)) deallocate(epsint)
allocate(epsint(ngrf,ngrf,nw,nqpt))
epsint(:,:,:,:)=0.d0
have_epsint=.false.
end subroutine

!----------------------------------------------------------------------
! eps_GG'(q,w) = delta_GG' - sum_ic VZZ_GG'(ic,q) z(w,ic) over the active columns
! ic = (i,j,k): one matrix product per q-point (BLAS 3, threaded if BCSDiel is
! linked to a threaded BLAS). z is compacted in place (destroyed).
!----------------------------------------------------------------------
subroutine epsint_q(iq,z,act)
integer, intent(in) :: iq
complex(8), intent(inout) :: z(nw,nstates*nstates*nkptnr)
logical, intent(in) :: act(nstates*nstates*nkptnr)
integer ng2,ncol,np,ic,iw,ig,ist,jst,ik,nbad
logical lq0
character(256) msg
complex(8), allocatable, save :: b(:,:,:,:,:)
ng2=ngrf*ngrf
ncol=nstates*nstates*nkptnr
if (.not.allocated(b)) allocate(b(ngrf,ngrf,nstates,nstates,nkptnr))
call get_vzzq(iq,b)
lq0=(iq == iq_gamma())
nbad=0
np=0
do ic=1,ncol
  if (.not.act(ic)) cycle
  call col2ijk(ic,ist,jst,ik)
  if (.not.all(ieee_is_finite(dble(b(:,:,ist,jst,ik))))) then
! q = 0: ELK's G = 0 row and column of a pair with e_i = e_j (same state, or degenerate
! states) is |p|^2/e_ij^2, not finite. Random points give such pairs (intraband, f_n /= f_m
! at different k of the q = 0 cell); their G = 0 part is dropped (q0mode 1 replaces that
! row and column by the head and wings from p; the intraband part is the Drude term)
    if (lq0.and.all(ieee_is_finite(dble(b(2:,2:,ist,jst,ik))))) then
      do ig=1,ngrf
        if (.not.ieee_is_finite(dble(b(ig,1,ist,jst,ik)))) b(ig,1,ist,jst,ik)=0.d0
        if (.not.ieee_is_finite(dble(b(1,ig,ist,jst,ik)))) b(1,ig,ist,jst,ik)=0.d0
      end do
      nbad=nbad+1
    else
      write(msg,'("non-finite VZZ for a contributing pair: iq=",I0," ik=",I0, &
       &" ist=",I0," jst=",I0," (degenerate states with different occupancies?)")') &
       iq,ik,ist,jst
      call errstop('epsint_q',trim(msg))
    end if
  end if
  np=np+1
  if (np /= ic) then
    call copycol(b,ic,np)
    z(:,np)=z(:,ic)
  end if
end do
if (nbad > 0) then
  write(msg,'(I0," pairs with e_i = e_j at q = 0: their non-finite G = 0 row/column of ", &
   &"VZZ is set to zero")') nbad
  if (q0mode == 1) then
    write(*,'("  ",A," (replaced by the head and wings, q0mode 1)")') trim(msg)
  else
    call warning('epsint_q',trim(msg)//': with q0mode 0 their q = 0 head is missing, '// &
     'use q0mode 1')
  end if
end if
if (np > 0) call zgemm('N','T',ng2,nw,np,(-1.d0,0.d0),b,ng2,z,nw,(0.d0,0.d0), &
 epsint(1,1,1,iq),ng2)
do iw=1,nw
  do ig=1,ngrf
    epsint(ig,ig,iw,iq)=epsint(ig,ig,iw,iq)+1.d0
  end do
end do
end subroutine

! column ic -> (ist,jst,ik), ist fastest
pure subroutine col2ijk(ic,ist,jst,ik)
integer, intent(in) :: ic
integer, intent(out) :: ist,jst,ik
ist=mod(ic-1,nstates)+1
jst=mod((ic-1)/nstates,nstates)+1
ik=(ic-1)/(nstates*nstates)+1
end subroutine

! b(:,np) = b(:,ic) with b seen as (ngrf^2, ncol)
subroutine copycol(b,ic,np)
complex(8), intent(inout) :: b(ngrf*ngrf,*)
integer, intent(in) :: ic,np
b(:,np)=b(:,ic)
end subroutine

! q = 0: 3 x 3 head and Cartesian wings projected on q0dir, Drude term (q0mode 1)
subroutine epsint_q0(z0,act0,etah,zh)
complex(8), intent(in) :: z0(nw,nstates*nstates*nkptnr)
logical, intent(in) :: act0(nstates*nstates*nkptnr)
real(8), intent(in) :: etah
complex(8), intent(in), optional :: zh(nw,nstates*nstates*nkptnr)
integer iq
iq=iq_gamma()
if (iq == 0) call errstop('epsint_q0','q = 0 not in the q-point set')
call q0_int(epsint(:,:,:,iq),z0,act0,etah,zh)
end subroutine

subroutine epsint_done(label)
character(*), intent(in) :: label
have_epsint=.true.
write(*,'("  ",A,": ",I0," q-points x ",I0," k-points x ",I0, &
 &" state pairs x ",I0," G,G'' x ",I0," frequencies")') label,nqpt,nkptnr, &
 nstates**2,ngrf*ngrf,nw
end subroutine

!======================================================================
! tasks 2, 3: head eps_00(q,w)
!======================================================================
subroutine task_eps00_gamma
integer iq0
call compute_epsint()
iq0=iq_gamma()
if (iq0 == 0) call errstop('task_eps00_gamma','q = 0 not in the q-point set')
call write_epsfile_q('eps00_Gamma.dat',iq0,epsint(1,1,:,iq0))
end subroutine

subroutine task_eps00_q
call compute_epsint()
call write_epsfile('eps00_q.dat',nqpt,epsint(1,1,:,:))
end subroutine

subroutine write_epsfile_q(fname,iq,eps)
character(*), intent(in) :: fname
integer, intent(in) :: iq
complex(8), intent(in) :: eps(:)        ! (nw)
integer u,iw
open(newunit=u,file=fname,action='write',status='replace')
write(u,*) '#',iq,vql(:,iq)
do iw=1,nw
  write(u,*) wplt(iw),dble(eps(iw)),aimag(eps(iw)),aimag(eps(iw))/abs(eps(iw))**2
end do
write(u,*)
close(u)
end subroutine

!======================================================================
! tasks 4, 5, 6: diagonal eps_GG(q,w) without local fields
!======================================================================
subroutine task_eps_gg(lwrite)
logical, intent(in) :: lwrite
complex(8), allocatable :: epsd(:,:,:)
integer ig
call compute_epsint()
allocate(epsd(ngrf,nw,nqpt))
if (lwrite) call ensure_dir('EPS')
do ig=1,ngrf
  epsd(ig,:,:)=epsint(ig,ig,:,:)
  if (lwrite) call write_epsfile(fname_eps('eps_gg',ig,ig),nqpt,epsint(ig,ig,:,:))
end do
call histogram(epsd,.false.)
end subroutine

subroutine task_eps_gg_file
complex(8), allocatable :: epsd(:,:,:),e(:,:)
integer ig
allocate(epsd(ngrf,nw,nqpt),e(nw,nqpt))
do ig=1,ngrf
  call read_epsfile(fname_eps('eps_gg',ig,ig),nqpt,1.d0/ha_ev,e)
  epsd(ig,:,:)=e(:,:)
end do
call histogram(epsd,.false.)
end subroutine

!======================================================================
! tasks 7, 8, 9: full eps_GG'(q,w) and local-field effects
!======================================================================
subroutine task_eps_gg1(lwrite)
logical, intent(in) :: lwrite
integer ig,jg
call compute_epsint()
if (lwrite) then
  call ensure_dir('EPS')
  do ig=1,ngrf
    do jg=1,ngrf
      call write_epsfile(fname_eps('eps_gg1',ig,jg),nqpt,epsint(ig,jg,:,:))
    end do
  end do
end if
if (.not.combination) call lfe_output(epsint,'epsgg_frominverse.dat')
end subroutine

subroutine task_eps_gg1_file
call read_epsint_files()
call lfe_output(epsint,'epsgg_frominverse.dat')
end subroutine

subroutine read_epsint_files
complex(8), allocatable :: e(:,:)
integer ig,jg
if (have_epsint) return
allocate(epsint(ngrf,ngrf,nw,nqpt),e(nw,nqpt))
do ig=1,ngrf
  do jg=1,ngrf
    call read_epsfile(fname_eps('eps_gg1',ig,jg),nqpt,1.d0/ha_ev,e)
    epsint(ig,jg,:,:)=e(:,:)
  end do
end do
have_epsint=.true.
write(*,'("  eps_int read from EPS/eps_gg1_*.dat")')
end subroutine

!======================================================================
! task 10: eps = eps_ext (ELK_mod, pairs outside the window) + eps_int - 1
!======================================================================
subroutine task_combine
complex(8), allocatable :: epstot(:,:,:,:)
integer ig,iq
if (.not.have_epsint) call read_epsint_files()
allocate(epstot(ngrf,ngrf,nw,nqpt))
do iq=1,nqpt
  call get_epsext_q(iq,epstot(:,:,:,iq))
end do
! q = 0: ELK's head and wings in tensor form, projected on q0dir
if (q0mode == 1) then
  iq=iq_gamma()
  call q0_ext(epstot(:,:,:,iq))
end if
epstot(:,:,:,:)=epstot(:,:,:,:)+epsint(:,:,:,:)
do ig=1,ngrf
  epstot(ig,ig,:,:)=epstot(ig,ig,:,:)-1.d0
end do
call lfe_output(epstot,'epsgg_total_frominverse.dat')
end subroutine

!======================================================================
! eps(q+G,w) = 1/[eps^-1(q,w)]_GG, written to fname and histogrammed
! fname: blocks '# ig G iq q' with rows w [eV], Re, Im, loss
!======================================================================
subroutine lfe_output(eps,fname)
complex(8), intent(in) :: eps(ngrf,ngrf,nw,nqpt)
character(*), intent(in) :: fname
complex(8), allocatable :: a(:,:),epsd(:,:,:)
integer iq,iw,ig,u
allocate(a(ngrf,ngrf),epsd(ngrf,nw,nqpt))
do iq=1,nqpt
  do iw=1,nw
    a(:,:)=eps(:,:,iw,iq)
    call inv_lfe(ngrf,a)
    do ig=1,ngrf
      epsd(ig,iw,iq)=1.d0/a(ig,ig)
    end do
  end do
end do
open(newunit=u,file=fname,action='write',status='replace')
do ig=1,ngrf
  do iq=1,nqpt
    write(u,*) '#',ig,ivg(:,ig),iq,vql(:,iq)
    do iw=1,nw
      write(u,*) wplt(iw),dble(epsd(ig,iw,iq)),aimag(epsd(ig,iw,iq)), &
       aimag(epsd(ig,iw,iq))/abs(epsd(ig,iw,iq))**2
    end do
    write(u,*)
  end do
end do
close(u)
write(*,'("  local-field effects: 1/[eps^-1]_GG written to ",A)') fname
call histogram(epsd,.true.)
end subroutine

function fname_eps(stem,ig,jg) result(s)
character(*), intent(in) :: stem
integer, intent(in) :: ig,jg
character(256) s
s='EPS/'//stem//'_'//trim(gname(ivg(:,ig)))//'_'//trim(gname(ivg(:,jg)))//'.dat'
end function

end module
