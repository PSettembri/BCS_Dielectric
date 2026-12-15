!----------------------------------------------------------------------
! m_histogram: isotropic histogram of eps(q+G,w) in |q+G| (DarkELF input).
!
! Each irreducible pair (q,G) represents the star {S^T(q+G)} of the full
! grid; all its members have the same |q+G| and, by symmetry, the same
! diagonal eps_GG (also with local fields), so the pair enters with weight
! m_q = wqpt(q)*nqptnr = number of full-grid points equivalent to q.
! Bins: [ (i-1)*dbin, i*dbin ), i = 1..nbin, nbin = ceiling(kisto/dbin) (the last bin
! also takes |q+G| = kisto),
! only |q+G| <= kisto (kisto = 0: all).  |q+G| in keV.
!----------------------------------------------------------------------
module m_histogram
use modmain
use m_utils
implicit none
private
public :: histogram

contains

! epsd(ngrf,nw,nqpt): eps(q+G,w) on the irreducible q-points
! lfe: .true. if epsd contains local-field effects (selects the file names)
subroutine histogram(epsd,lfe)
complex(8), intent(in) :: epsd(ngrf,nw,nqpt)
logical, intent(in) :: lfe
integer iq,ig,ib,iw,nbin,u,mq
real(8) vgqc(3),kmax,kmx
real(8), allocatable :: veclen(:,:),wbin(:)
complex(8), allocatable :: epsisto(:,:)
real(8) loss
character(64) fe,fl
! |q+G| in keV
allocate(veclen(ngrf,nqpt))
do iq=1,nqpt
  do ig=1,ngrf
    vgqc(:)=matmul(bvec(:,:),dble(ivg(:,ig))+vql(:,iq))
    veclen(ig,iq)=sqrt(sum(vgqc(:)**2))*(hbarc_ev/br_ang)
  end do
end do
kmax=maxval(veclen)
kmx=kisto
if (kmx <= 0.d0) kmx=kmax
if (kmx > kmax) then
  write(*,'("  histogram: kisto reduced to the largest |q+G| =",F12.6," keV")') kmax
  kmx=kmax
end if
nbin=max(1,ceiling(kmx/dbin*(1.d0-1.d-12)))
allocate(wbin(nbin),epsisto(nw,nbin))
wbin(:)=0.d0
epsisto(:,:)=0.d0
do iq=1,nqpt
  mq=nint(wqpt(iq)*nqptnr)
  do ig=1,ngrf
    if (veclen(ig,iq) > kmx*(1.d0+1.d-12)) cycle
    ib=min(int(veclen(ig,iq)/dbin)+1,nbin)
    wbin(ib)=wbin(ib)+mq
    epsisto(:,ib)=epsisto(:,ib)+mq*epsd(ig,:,iq)
  end do
end do
do ib=1,nbin
  if (wbin(ib) > 0.d0) epsisto(:,ib)=epsisto(:,ib)/wbin(ib)
end do
if (lfe) then
  fe='eps_iso_lfe.dat'; fl='loss_iso_lfe.dat'
else
  fe='eps_iso.dat'; fl='loss_iso.dat'
end if
! eps file (DarkELF format): w [eV], k [eV], Re eps, Im eps
open(newunit=u,file=trim(fe),action='write',status='replace')
write(u,*) 'P.Settembri et al., ELK code & BCSDiel'
do ib=1,nbin
  do iw=1,nw
    write(u,*) wplt(iw),dbin*(ib-1)*kev_ev,dble(epsisto(iw,ib)),aimag(epsisto(iw,ib))
  end do
end do
close(u)
! loss file: w [eV], k [keV], Im eps/|eps|^2 (0 for empty bins)
open(newunit=u,file=trim(fl),action='write',status='replace')
write(u,*) '#','Max k',kmx,'Number of k',nbin
write(u,*) '#','Max w',wplt(nw),'Number of w',nw
do ib=1,nbin
  do iw=1,nw
    loss=0.d0
    if (wbin(ib) > 0.d0) loss=aimag(epsisto(iw,ib))/abs(epsisto(iw,ib))**2
    write(u,*) wplt(iw),dbin*(ib-1),loss
  end do
end do
close(u)
write(*,'("  histogram: ",I0," bins of ",F8.4," keV up to ",F10.4," keV, ",I0, &
 &" empty -> ",A,", ",A)') nbin,dbin,kmx,count(wbin(:) == 0.d0),trim(fe),trim(fl)
end subroutine

end module
