!----------------------------------------------------------------------
! m_q0: q = 0 head and wings of eps, and the Drude (intraband) term.
!
! At q -> 0 along the unit vector q^ (input q0dir, Cartesian) the scalar
! head and wings of v^1/2 chi0 v^1/2 are q^.H.q^ and q^.W, with the 3 x 3
! head H and the Cartesian wings W of ELK genvchi0 with t3hw = .true. (task 320):
!   cw   = (Omega/N_k) (f_i - f_j) / (w + e_ij + i eta),   e_ij = e_i - e_j (same k)
!   H_ab += cw / (w + i eta) * (-4 pi / e_ij) p_a p_b*              (p = pmat/Omega)
!   Wu_a(G) += cw * (-sqrt(4 pi) / e_ij) p_a s(G)*,  Wl_a(G) += cw * (-sqrt(4 pi)/e_ij) p_a* s(G)
! with s(G) = v^1/2(G) rho_ij(G) (PMATQ0.OUT). Since 1/[eps^-1]_00 for the projected
! scalar matrix is the Schur complement q^.(H - Wu B^-1 Wl).q^, the result equals
! q^.eps_M.q^ with ELK's macroscopic tensor eps_M (EPSM_TDDFT_ab.OUT).
!
! ELK's eps_ext at q = 0 is projected the same way (EPSELK/EPSQ0_exp.OUT).
!
! Drude term (pairs i = j at q = 0 are excluded by f_i - f_j = 0 above):
!   D_ab = (4 pi / Omega) (1/N_k) sum_k occmax sum_i dtilde_i sum_{j in deg(i)} p_ij^a p_ij^b*
!   dtilde_i = sdelta(stype, (e_i - E_F)/sigma) / sigma
!   eps_D(w) = - q^.D.q^ / ((w + i gamma)(w + i eta))
! deg(i) = {i} plus the j /= i with |e_i - e_j| < drude_degtol that the interband sum
! skips (|Omega (f_i - f_j)/N_k| < 1e-8), so that no pair is counted twice (drude_deg),
! or deg(i) = {i} (diagonal p_ii only, basis dependent for degenerate states: ELK task 121, whose
! Drude term is exactly this with gamma = eta = sigma = swidth, wp^2 = D_aa).
! The intraband wings (order 1/w, local-field correction to wp) are neglected, as in ELK.
!----------------------------------------------------------------------
module m_q0
use modmain
use m_utils
implicit none
private
public :: read_pmatq0, q0_int, q0_ext, iq_gamma

contains

integer function iq_gamma()
integer iq
iq_gamma=0
do iq=1,nqpt
  if (sum(abs(vql(:,iq))) < epslat) iq_gamma=iq
end do
end function

!======================================================================
! VZZ/PMATQ0.OUT (ELK_mod putpmatq0)
!======================================================================
subroutine read_pmatq0
character(*), parameter :: fname='VZZ/PMATQ0.OUT'
integer u,ios,ik,ist,jst,ig,n(3),i,j,idum
real(8) v(3),om,x(6)
character(256) msg
if (.not.fexists(fname)) call errstop('read_pmatq0',fname//' not found: '// &
 'run ELK_mod 11.2.3 task 181 with write_vzz, or set q0mode 0 in input.in')
open(newunit=u,file=fname,status='old',action='read')
read(u,*)
read(u,*) n,om
if (any(n /= [nstates,nkptnr,ngrf])) then
  write(msg,'(A,": nstates, nkptnr, ngrf = ",3I6," expected ",3I6)') fname,n, &
   nstates,nkptnr,ngrf
  call errstop('read_pmatq0',trim(msg))
end if
if (abs(om-omega) > 1.d-8*omega) call errstop('read_pmatq0',fname//': omega differs')
allocate(pq0(3,nstates,nstates,nkptnr),sq0(ngrf,nstates,nstates,nkptnr))
do ik=1,nkptnr
  read(u,*) idum,v
  if (sum(abs(v-vkl(:,ik))) > 1.d-6) call errstop('read_pmatq0', &
   fname//': k-point order differs from VARIABLES.OUT')
  do ist=1,nstates
    do jst=1,nstates
      read(u,*) i,j
      if ((i /= ist+nstminrf-1).or.(j /= jst+nstminrf-1)) call errstop('read_pmatq0', &
       fname//': state indices differ from the window')
      read(u,*,iostat=ios) x
      if (ios /= 0) call errstop('read_pmatq0','read error in '//fname)
      pq0(:,ist,jst,ik)=cmplx(x(1:5:2),x(2:6:2),8)
      do ig=1,ngrf
        read(u,*) x(1:2)
        sq0(ig,ist,jst,ik)=cmplx(x(1),x(2),8)
      end do
    end do
  end do
end do
close(u)
write(*,'("  ",A," read (q = 0 momentum matrix elements of the window)")') fname
end subroutine

!======================================================================
! window part: replace row and column G = 0 of eps_int(q=0) by the projected
! 3 x 3 head and Cartesian wings, and add the Drude term
!======================================================================
subroutine q0_int(eps,z0,act,etah,zh)
complex(8), intent(inout) :: eps(ngrf,ngrf,nw)
! z0(iw,ic) = sum over the pairs of column ic = (i,j,k) of
!   (Omega/N_k) (f_i - f_j) / (w + e_ij + i eta) / e_ij
! (one pair per column on the grid; several, with their own e_ij, for random points)
complex(8), intent(in) :: z0(nw,nstates*nstates*nkptnr)
logical, intent(in) :: act(nstates*nstates*nkptnr)
! broadening of the 1/(w + i eta) factor of the head (that of z0)
real(8), intent(in) :: etah
! optional head weights replacing z0/(w + i eta): the density form
! -(Omega/N_k) K_ij(w) / e_ij^2, for kernels other than the normal-state one (BCS);
! both forms agree once (i,j) and (j,i) are summed
complex(8), intent(in), optional :: zh(nw,nstates*nstates*nkptnr)
integer ik,ist,jst,iw,ic
real(8) fp,sfp
complex(8) qp,z1
complex(8), allocatable :: h(:),wu(:,:),wl(:,:)
if (.not.allocated(pq0)) call errstop('q0_int','PMATQ0 not read: add task 1')
allocate(h(nw),wu(ngrf,nw),wl(ngrf,nw))
h(:)=0.d0
wu(:,:)=0.d0
wl(:,:)=0.d0
fp=4.d0*pi
sfp=sqrt(fp)
ic=0
do ik=1,nkptnr
  do jst=1,nstates
    do ist=1,nstates
      ic=ic+1
      if (.not.act(ic)) cycle
! q^.p with p = pmat/Omega
      qp=dot_product(q0dir,pq0(:,ist,jst,ik))/omega
      z1=-fp*abs(qp)**2
      if (present(zh)) then
        h(:)=h(:)+zh(:,ic)*z1
      else
        h(:)=h(:)+z0(:,ic)/cmplx(w(:),etah,8)*z1
      end if
      do iw=1,nw
        wu(2:,iw)=wu(2:,iw)+z0(iw,ic)*(-sfp)*qp*conjg(sq0(2:,ist,jst,ik))
        wl(2:,iw)=wl(2:,iw)+z0(iw,ic)*(-sfp)*conjg(qp)*sq0(2:,ist,jst,ik)
      end do
    end do
  end do
end do
eps(1,1,:)=1.d0-h(:)
eps(1,2:,:)=-wu(2:,:)
eps(2:,1,:)=-wl(2:,:)
write(*,'("  q = 0: 3 x 3 head and Cartesian wings (ELK t3hw) projected on q0dir =",3F9.5)') &
 q0dir
call drude_term(eps(1,1,:))
end subroutine

!======================================================================
! Drude term: plasma frequency tensor, eps_D added to the head (if drude)
!======================================================================
subroutine drude_term(head)
complex(8), intent(inout) :: head(nw)
integer ik,ist,jst,u,a,b
real(8) d(3,3),dd(3,3),x,t1,wp2,wp2e
complex(8) ed(nw)
d(:,:)=0.d0
dd(:,:)=0.d0
do ik=1,nkptnr
  do ist=1,nstates
    x=(elkeig(ist,ik)-elkfermi)/drude_swidth
    t1=sdelta(drude_stype,x)/drude_swidth
    if (t1 == 0.d0) cycle
    t1=t1*occmax/dble(nkptnr)
    do jst=1,nstates
      if (jst /= ist) then
        if (abs(elkeig(jst,ik)-elkeig(ist,ik)) >= drude_degtol) cycle
! pairs counted by the interband sum are not part of the Drude term
        if (abs(omega*(elkocc(ist,ik)-elkocc(jst,ik))/dble(nkptnr)) >= 1.d-8) cycle
      end if
      do b=1,3
        do a=1,3
          x=dble(pq0(a,ist,jst,ik)*conjg(pq0(b,ist,jst,ik)))
          dd(a,b)=dd(a,b)+t1*x
          if (jst == ist) d(a,b)=d(a,b)+t1*x
        end do
      end do
    end do
  end do
end do
d(:,:)=(4.d0*pi/omega)*d(:,:)
dd(:,:)=(4.d0*pi/omega)*dd(:,:)
wp2e=dot_product(q0dir,matmul(d,q0dir))
wp2=dot_product(q0dir,matmul(dd,q0dir))
if (.not.drude_deg) wp2=wp2e
open(newunit=u,file='plasma.dat',action='write',status='replace')
write(u,'("# Drude plasma frequency tensor wp^2_ab (Ha^2), smearing stype =",I2, &
 &", width =",G14.6," Ha, degeneracy tolerance =",G10.3," Ha")') drude_stype, &
 drude_swidth,drude_degtol
write(u,'("# degenerate subspace (basis independent):")')
write(u,'(3G24.15)') dd
write(u,'("# diagonal p_ii only (ELK task 121, PLASMA_aa.OUT = sqrt(wp^2_aa)):")')
write(u,'(3G24.15)') d
write(u,'("# q0dir, wp (Ha) degenerate / diagonal:")')
write(u,'(3F12.8,2G24.15)') q0dir,sqrt(max(dot_product(q0dir,matmul(dd,q0dir)),0.d0)), &
 sqrt(max(wp2e,0.d0))
close(u)
write(*,'("  Drude: wp(q0dir) =",G16.8," Ha (",G14.6," eV), degenerate subspace; ", &
 &G16.8," Ha with p_ii only -> plasma.dat")') &
 sqrt(max(dot_product(q0dir,matmul(dd,q0dir)),0.d0)), &
 sqrt(max(dot_product(q0dir,matmul(dd,q0dir)),0.d0))*ha_ev,sqrt(max(wp2e,0.d0))
if (fsout > 1.d-6) call warning('drude','states OUTSIDE the window have Fermi-surface '// &
 'weight (sdelta > 1e-6): their Drude contribution is missing, widen the window')
if (.not.drude) then
  if (wp2 > 1.d-10) write(*,'("  Drude term NOT added (drude = .false.)")')
  return
end if
ed(:)=-wp2/(cmplx(w(:),drude_gamma,8)*cmplx(w(:),eta,8))
head(:)=head(:)+ed(:)
open(newunit=u,file='drude.dat',action='write',status='replace')
write(u,'("# eps_D = -wp^2/((w+i gamma)(w+i eta)), wp^2 =",G22.14," Ha^2, gamma =", &
 &G14.6," Ha, eta =",G14.6," Ha; w [eV], Re, Im")') wp2,drude_gamma,eta
do ist=1,nw
  write(u,*) wplt(ist),dble(ed(ist)),aimag(ed(ist))
end do
close(u)
write(*,'("  Drude term added to the q = 0 head (",A,"), gamma =",G12.5," Ha -> drude.dat")') &
 merge('degenerate subspace','p_ii only          ',drude_deg),drude_gamma
end subroutine

!======================================================================
! ELK part: replace row and column G = 0 of eps_ext(q=0) by the projection
! of EPSELK/EPSQ0_exp.OUT
!======================================================================
subroutine q0_ext(eps)
complex(8), intent(inout) :: eps(ngrf,ngrf,nw)
character(*), parameter :: fname='EPSELK/EPSQ0_exp.OUT'
integer u,iw,ig,i,n(2),idum
real(8) x(6),wd
complex(8) h(3,3),wu(3),wl(3)
if (.not.fexists(fname)) call errstop('q0_ext',fname//' not found: '// &
 'run ELK_mod 11.2.3 task 181 with write_eps, or set q0mode 0 in input.in')
open(newunit=u,file=fname,status='old',action='read')
read(u,*)
read(u,*) n
if (any(n /= [ngrf,nw])) call errstop('q0_ext',fname//': ngrf or nwrf differs')
do iw=1,nw
  read(u,*) idum,wd
  if (abs(wd-w(iw)) > 1.d-8*max(1.d0,abs(w(iw)))) call errstop('q0_ext', &
   fname//': frequency grid differs from ELK wrf')
  do i=1,3
    read(u,*) x
    h(i,:)=cmplx(x(1:5:2),x(2:6:2),8)
  end do
  eps(1,1,iw)=dot_product(q0dir,matmul(h,q0dir))
  do ig=1,ngrf
    read(u,*) x
    wu(:)=cmplx(x(1:5:2),x(2:6:2),8)
    if (ig > 1) eps(1,ig,iw)=sum(q0dir(:)*wu(:))
  end do
  do ig=1,ngrf
    read(u,*) x
    wl(:)=cmplx(x(1:5:2),x(2:6:2),8)
    if (ig > 1) eps(ig,1,iw)=sum(wl(:)*q0dir(:))
  end do
end do
close(u)
write(*,'("  q = 0: eps_ext head and wings from ",A," projected on q0dir")') fname
end subroutine

end module
