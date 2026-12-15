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

! eps_int(ngrf,ngrf,nw,nqpt) and where it came from
complex(8), allocatable :: epsint(:,:,:,:)
logical :: have_epsint=.false.

contains

!======================================================================
subroutine compute_epsint
integer iq,iw,ig,ng2,ncol,np
complex(8), allocatable :: b(:,:,:,:,:),zc(:,:)
if (have_epsint) return
if ((.not.vzz_bin).and.(.not.allocated(vzzkq))) call errstop('compute_epsint', &
 'VZZ matrix elements not read: add task 1 before this task')
ng2=ngrf*ngrf
ncol=nstates*nstates*nkptnr
allocate(epsint(ngrf,ngrf,nw,nqpt))
! one q-point at a time: VZZ of this q only (ngrf^2 x nstates^2 x nkptnr)
allocate(b(ngrf,ngrf,nstates,nstates,nkptnr),zc(ncol,nw))
epsint(:,:,:,:)=0.d0
do iq=1,nqpt
  call get_vzzq(iq,b)
! pack the contributing (i,j,k) columns and their frequency factors
  call pack_pairs(iq,b,ng2,ncol,zc,np)
! eps(G G', w) = - sum_p B(G G', p) Z(p, w): one matrix product per q-point (BLAS 3,
! threaded if BCSDiel is linked to a threaded BLAS)
  if (np > 0) call zgemm('N','N',ng2,nw,np,(-1.d0,0.d0),b,ng2,zc,ncol,(0.d0,0.d0), &
   epsint(1,1,1,iq),ng2)
  do iw=1,nw
    do ig=1,ngrf
      epsint(ig,ig,iw,iq)=epsint(ig,ig,iw,iq)+1.d0
    end do
  end do
end do
deallocate(b,zc)
! q = 0: 3 x 3 head and Cartesian wings projected on q0dir, Drude term
if (q0mode == 1) then
  iq=iq_gamma()
  if (iq == 0) call errstop('compute_epsint','q = 0 not in the q-point set')
  call q0_int(epsint(:,:,:,iq))
end if
have_epsint=.true.
write(*,'("  eps_int computed: ",I0," q-points x ",I0," k-points x ",I0, &
 &" state pairs x ",I0," G,G'' x ",I0," frequencies")') nqpt,nkptnr,nstates**2,ng2,nw
end subroutine

!----------------------------------------------------------------------
! b(ng2,ncol), columns (i,j,k) in this order: move the columns of the pairs with
! |Omega (f_i - f_jk+q)/N_k| >= 1e-8 to the front (in place, order kept) and set
! zc(p,w) = Omega (f_i - f_j)/N_k / (w + e_i - e_j + i eta) for them
!----------------------------------------------------------------------
subroutine pack_pairs(iq,b,ng2,ncol,zc,np)
integer, intent(in) :: iq,ng2,ncol
complex(8), intent(inout) :: b(ng2,ncol)
complex(8), intent(out) :: zc(ncol,nw)
integer, intent(out) :: np
integer ik,jkq,isym,ist,jst,ic
real(8) t1,eij
character(256) msg
np=0
ic=0
do ik=1,nkptnr
! irreducible k+q (elkeig/elkocc(:,ik) already hold the values at k)
  call findkpt(vkl(:,ik)+vql(:,iq),isym,jkq)
  do jst=1,nstates
    do ist=1,nstates
      ic=ic+1
      t1=omega*(elkocc(ist,ik)-elkocc(jst,jkq))/dble(nkptnr)
      if (abs(t1) < 1.d-8) cycle
      if (.not.all(ieee_is_finite(dble(b(:,ic))))) then
        write(msg,'("non-finite VZZ for a contributing pair: iq=",I0," ik=",I0, &
         &" ist=",I0," jst=",I0," (degenerate states with different occupancies?)")') &
         iq,ik,ist,jst
        call errstop('compute_epsint',trim(msg))
      end if
      np=np+1
      if (np /= ic) b(:,np)=b(:,ic)
      eij=elkeig(ist,ik)-elkeig(jst,jkq)
      zc(np,:)=t1/cmplx(w(:)+eij,eta,8)
    end do
  end do
end do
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
