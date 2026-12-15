!----------------------------------------------------------------------
! m_utils: small general-purpose routines.
!----------------------------------------------------------------------
module m_utils
implicit none
private
public :: errstop, warning, gname, fexists, ensure_dir
public :: r3frac, findkpt, inv_lfe, sdelta, stheta

contains

! stop with an error message
subroutine errstop(routine,msg)
character(*), intent(in) :: routine,msg
write(*,*)
write(*,'("Error(",A,"): ",A)') routine,msg
write(*,*)
stop 1
end subroutine

subroutine warning(routine,msg)
character(*), intent(in) :: routine,msg
write(*,'("Warning(",A,"): ",A)') routine,msg
end subroutine

! G-vector -> file-name fragment, same as the ELK_mod format 3I0: (1,-1,0) -> '1-10'
function gname(iv) result(s)
integer, intent(in) :: iv(3)
character(32) s
write(s,'(3I0)') iv
end function

logical function fexists(fname)
character(*), intent(in) :: fname
inquire(file=trim(fname),exist=fexists)
end function

subroutine ensure_dir(dname)
character(*), intent(in) :: dname
call execute_command_line('mkdir -p '//trim(dname))
end subroutine

! map vector components to [0,1) (ELK r3frac)
pure subroutine r3frac(eps,v)
real(8), intent(in) :: eps
real(8), intent(inout) :: v(3)
integer i
do i=1,3
  v(i)=v(i)-int(v(i))
  if (v(i) < 0.d0) v(i)=v(i)+1.d0
  if ((v(i) < eps).or.(v(i) > 1.d0-eps)) v(i)=0.d0
end do
end subroutine

! find the irreducible k-point ik and the crystal symmetry isym such that
! S^T vpl = vkl(:,ik) (mod G)  (copy of ELK findkpt)
subroutine findkpt(vpl,isym,ik)
use modmain, only: vkloff,ngridk,ivkik,vkl,nsymcrys,symlatspa,epslat
real(8), intent(in) :: vpl(3)
integer, intent(out) :: isym,ik
integer i1,i2,i3
real(8) v1(3),v2(3),t1
v1(:)=vpl(:)-vkloff(:)/dble(ngridk(:))
i1=modulo(nint(v1(1)*ngridk(1)),ngridk(1))
i2=modulo(nint(v1(2)*ngridk(2)),ngridk(2))
i3=modulo(nint(v1(3)*ngridk(3)),ngridk(3))
ik=ivkik(i1,i2,i3)
v1(:)=vkl(:,ik)
do isym=1,nsymcrys
  v2(:)=symlatspa(1,:,isym)*vpl(1)+symlatspa(2,:,isym)*vpl(2) &
       +symlatspa(3,:,isym)*vpl(3)
  call r3frac(epslat,v2)
  t1=abs(v1(1)-v2(1))+abs(v1(2)-v2(2))+abs(v1(3)-v2(3))
  if (t1 < epslat) return
end do
write(*,'(" Requested k-point : ",3G18.10)') vpl
call errstop('findkpt','equivalent k-point not in set')
end subroutine

! in-place inversion of a complex matrix (LAPACK zgetrf + zgetri)
subroutine inv_lfe(n,a)
integer, intent(in) :: n
complex(8), intent(inout) :: a(n,n)
integer info,ipiv(n)
complex(8) work(n)
character(64) msg
call zgetrf(n,n,a,n,ipiv,info)
if (info /= 0) then
  write(msg,'("ZGETRF returned INFO = ",I8)') info
  call errstop('inv_lfe',trim(msg))
end if
call zgetri(n,a,n,ipiv,work,n,info)
if (info /= 0) then
  write(msg,'("ZGETRI returned INFO = ",I8)') info
  call errstop('inv_lfe',trim(msg))
end if
end subroutine

! normalised smooth delta function of ELK (sdelta.f90), int sdelta(x) dx = 1:
! stype 0 Gaussian, 1/2 Methfessel-Paxton order 1/2, 3 Fermi-Dirac,
! 4 square-wave impulse, 5 Lorentzian
real(8) function sdelta(stype,x)
integer, intent(in) :: stype
real(8), intent(in) :: x
real(8), parameter :: sqpi=1.7724538509055160273d0, twopi=6.2831853071795864769d0
real(8) t0,h2,h4
select case(stype)
case(0)
  sdelta=exp(-x**2)/sqpi
case(1,2)
  if (abs(x) > 12.d0) then
    sdelta=0.d0
    return
  end if
  t0=exp(-x**2)/sqpi
  h2=4.d0*x**2-2.d0
! ELK sdelta_mp: sum_i (-1)^i/(i! 4^i) H_2i(x)
  sdelta=t0-t0/4.d0*h2
  if (stype == 2) then
    h4=16.d0*x**4-48.d0*x**2+12.d0
    sdelta=sdelta+t0/(2.d0*16.d0)*h4
  end if
case(3)
  if (abs(x) > 50.d0) then
    sdelta=0.d0
  else
    t0=exp(-x)
    sdelta=t0/((1.d0+t0)**2)
  end if
case(4)
  sdelta=0.d0
  if (abs(x) <= 0.5d0) sdelta=1.d0
case(5)
  sdelta=1.d0/(twopi*(x**2+0.25d0))
case default
  sdelta=0.d0
  call errstop('sdelta','smearing type not defined')
end select
end function

! smooth step function of ELK (stheta.f90), the integral of sdelta: the occupancy
! of a state is occmax*stheta(stype,(E_F - e)/swidth) (ELK occupy)
real(8) function stheta(stype,x)
integer, intent(in) :: stype
real(8), intent(in) :: x
real(8), parameter :: sqpi=1.7724538509055160273d0
real(8) t0
select case(stype)
case(0)
  stheta=0.5d0*(1.d0+erf(x))
case(1,2)
! ELK stheta_mp: erf part plus sum_i (-1)^i/(i! 4^i) H_(2i-1)(x) (-exp(-x^2)/sqrt(pi))
  if (x < -12.d0) then
    stheta=0.d0
  else if (x > 12.d0) then
    stheta=1.d0
  else
    t0=-exp(-x**2)/sqpi
    stheta=0.5d0*(1.d0+erf(x))-t0/4.d0*(2.d0*x)
    if (stype == 2) stheta=stheta+t0/(2.d0*16.d0)*(8.d0*x**3-12.d0*x)
  end if
case(3)
  if (x > 50.d0) then
    stheta=1.d0
  else if (x < -50.d0) then
    stheta=0.d0
  else
    stheta=1.d0/(1.d0+exp(-x))
  end if
case(4)
  if (x <= -0.5d0) then
    stheta=0.d0
  else if (x < 0.5d0) then
    stheta=x+0.5d0
  else
    stheta=1.d0
  end if
case(5)
  stheta=0.5d0+atan(2.d0*x)/3.1415926535897932385d0
case default
  stheta=0.d0
  call errstop('stheta','smearing type not defined')
end select
end function

end module
