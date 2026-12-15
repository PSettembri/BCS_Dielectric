!----------------------------------------------------------------------
! m_random: Part 2, eps_int of the state window from random k-points.
!
! The window states are described by random points n = (k_n, e_n, w_n, band),
! with the importance weights normalised per band (sum_n in band w_n = 1, so that
! sum_n w_n F(k_n) estimates the Brillouin-zone average of F). The matrix elements
! are those of the ELK grid: a pair (n,m) is assigned to the grid q_c nearest to
! q_nm = k_m - k_n, and the grid symmetry S with S^T q_c = q_irr (findkpt) rotates
! the whole pair, k -> S^T k (energies are invariant, Bloch states periodic in k, so
! no G rotation or phase is needed); k_n is then rounded to the grid point ik.
! All pairs with the same (q_irr, ik, i, j) share the matrix element VZZ(q_irr,ik,i,j),
! so only the scalar weights change with respect to Part 1:
!
!   z(w; ik,i,j) = (Omega N_k / m_q) sum_(n,m) -> (q_irr,ik,i,j)  w_n w_m
!                  (f_n - f_m) / (w + e_n - e_m + i eta_rand)
!
! with m_q the number of full-grid q-points in the star of q_irr (the star average
! uses every pair). eps_int(q_irr) = 1 - VZZ.z is then the Part 1 matrix product.
! If the random points are the grid points (w = 1/N_k, ELK energies), z equals the
! Part 1 weights and eps_int is identical.
!
! q = 0 (q0mode 1): the head and wings use z0 = the same sum with an extra 1/e_nm,
! over the pairs of DIFFERENT window states in the q = 0 cell (same-state pairs are
! the intraband part, given by the Drude term of the grid). In the q = 0 cell both
! orderings (n,m), (m,n) use the grid point of min(n,m): the 1/(w + i eta) of the head
! then cancels pairwise, as on the grid (otherwise Im eps(w -> 0) /= 0).
!
! Occupancies: ELK smearing (stype, swidth of VARIABLES.OUT) of the energy relative
! to E_F, before the scissor, as ELK OCCSV. Pairs with |f_n - f_m| < 1e-8 N_k/Omega
! are skipped (the Part 1 cut |Omega (f_i-f_j)/N_k| < 1e-8).
!
! Tasks:  12  read the random points (rand_file)
!         13  eps_int from the random points (replaces task 2-10's grid eps_int)
!----------------------------------------------------------------------
module m_random
use modmain
use m_utils
use m_response, only: epsint_alloc, epsint_q, epsint_q0, epsint_done
use m_q0, only: iq_gamma
use m_elkio, only: read_eig_grid
!$ use omp_lib
implicit none
private
public :: task_sample, task_read_random, task_epsint_random

! random points of the window: lattice coordinates in [0,1), energy (Ha, same zero as
! ELK, scissor applied), occupancy, weight (normalised per state), window state index
integer :: nrand=0
real(8), allocatable :: krand(:,:),erand(:),frand(:),wrand(:)
integer, allocatable :: srand(:)
! Fourier interpolation of the window bands: R-vectors (integer lattice
! coordinates, Wigner-Seitz images included), coefficients, bounds of irv
integer :: nrv=0
integer, allocatable :: irv(:,:)
complex(8), allocatable :: crv(:,:)
integer rmin_(3),rmax_(3)

contains

!======================================================================
! task 12: read rand_file
!======================================================================
subroutine task_read_random
integer u,ios,n,i,j,ib,ist,nskip
real(8) v(3),e,wt,fac
real(8), allocatable :: k0(:,:),e0(:),w0(:)
integer, allocatable :: s0(:)
character(512) line,msg
call check_grids()
open(newunit=u,file=trim(rand_file),status='old',action='read',iostat=ios)
if (ios /= 0) call errstop('read_random','cannot open '//trim(rand_file))
! header: '# N ...'
read(u,'(A)',iostat=ios) line
j=index(line,'#')
if ((ios /= 0).or.(j == 0)) call errstop('read_random',trim(rand_file)// &
 ': the first line must be "# N" (number of points)')
read(line(j+1:),*,iostat=ios) n
if ((ios /= 0).or.(n < 1)) call errstop('read_random',trim(rand_file)// &
 ': cannot read the number of points from the header')
allocate(k0(3,n),e0(n),w0(n),s0(n))
fac=1.d0
if (trim(rand_eunit) == 'ry') fac=0.5d0
nskip=0
j=0
do i=1,n
  read(u,*,iostat=ios) v,e,wt,ib
  if (ios /= 0) then
    write(msg,'(A,": read error at point ",I0," of ",I0)') trim(rand_file),i,n
    call errstop('read_random',trim(msg))
  end if
! window state index
  ist=ib+rand_band_offset-nstminrf+1
  if ((ist < 1).or.(ist > nstates)) then
    nskip=nskip+1
    cycle
  end if
  j=j+1
  k0(:,j)=v(:)
! energy in Ha, same zero as ELK
  e0(j)=fac*e
  if (trim(rand_eref) == 'ef') e0(j)=e0(j)+elkfermi
  w0(j)=wt
  s0(j)=ist
end do
close(u)
write(*,'("  ",A,": ",I0," points read, ",I0," in the window, ",I0," outside skipped")') &
 trim(rand_file),n,j,nskip
write(*,'("  energy unit ",A,", reference ",A,", ELK state = band + ",I0)') &
 trim(rand_eunit),trim(rand_eref),rand_band_offset
call set_points(j,k0,e0,w0,s0)
end subroutine

!----------------------------------------------------------------------
! store the random points of the window: k (lattice coordinates, any cell),
! e (Ha, same zero as ELK, before the scissor), weights, window state index
!----------------------------------------------------------------------
subroutine set_points(n,k0,e0,w0,s0)
integer, intent(in) :: n
real(8), intent(in) :: k0(3,n),e0(n),w0(n)
integer, intent(in) :: s0(n)
integer i,ist
integer, allocatable :: cnt(:)
real(8), allocatable :: wsum(:)
character(256) msg
nrand=n
if (allocated(krand)) deallocate(krand,erand,frand,wrand,srand)
allocate(krand(3,nrand),erand(nrand),frand(nrand),wrand(nrand),srand(nrand))
allocate(cnt(nstates),wsum(nstates))
cnt(:)=0
wsum(:)=0.d0
do i=1,nrand
  krand(:,i)=k0(:,i)-floor(k0(:,i))
! occupancy as ELK occupy, before the scissor
  frand(i)=occmax*stheta(elk_stype,(elkfermi-e0(i))/elk_swidth)
! scissor as in ELK getevalsv (and Part 1): every state above E_F is shifted
  erand(i)=e0(i)
  if ((abs(scissor) > 1.d-8).and.(e0(i) > elkfermi)) erand(i)=e0(i)+scissor
  wrand(i)=w0(i)
  srand(i)=s0(i)
  cnt(s0(i))=cnt(s0(i))+1
  wsum(s0(i))=wsum(s0(i))+w0(i)
end do
do ist=1,nstates
  if (cnt(ist) == 0) then
    write(msg,'("ELK state ",I0," of the window has no random points (rand_band_offset?)")') &
     ist+nstminrf-1
    call errstop('read_random',trim(msg))
  end if
  if (abs(wsum(ist)-1.d0) > 1.d-4) then
    write(msg,'("weights of ELK state ",I0," sum to ",G14.7,": renormalised to 1")') &
     ist+nstminrf-1,wsum(ist)
    call warning('read_random',trim(msg))
  end if
end do
do i=1,nrand
  wrand(i)=wrand(i)/wsum(srand(i))
end do
do ist=1,nstates
  write(*,'("    state ",I4,": ",I8," points, e - E_F = ",F12.6," .. ",F12.6," Ha")') &
   ist+nstminrf-1,cnt(ist),minval(erand,mask=(srand == ist))-elkfermi, &
   maxval(erand,mask=(srand == ist))-elkfermi
end do
end subroutine

!======================================================================
! task 11: sampling of the window bands (gapped materials)
!
! The window bands are Fourier-interpolated from their eigenvalues on a full k-grid
! (the ELK grid, or the denser eigenvalue-only run in eig_dir):
!   e(k) = sum_R c_R exp(2 pi i k.R),  c_R = (1/N) sum_k e(k) exp(-2 pi i k.R),
! with R in the Wigner-Seitz cell of the N1 x N2 x N3 supercell (R shared equally
! among its equivalent images R + N L on the cell boundary), so that the
! interpolation is exact at the grid points and uses the shortest R (smoothest).
! For each window state, k is drawn uniformly in [0,1)^3 and accepted with the
! Saxon-Woods probability P(xi), xi = e(k) - E_F (rand_pmin, rand_width, rand_skin);
! the weight is 1/P, normalised per state. The points are written to rand_file
! (Ha, relative to E_F, band = ELK state index: read back by task 12 with the
! default rand_eunit, rand_eref, rand_band_offset) and kept in memory for task 13.
!======================================================================
subroutine task_sample
integer ng(3),ist,ntrial,nacc,nb,i,u,j,ntot
real(8) gap,width,vbm,cbm,p,pmax_
real(8), allocatable :: eg(:,:,:,:),kb(:,:),ub(:),eb(:)
real(8), allocatable :: k0(:,:),e0(:),w0(:)
integer, allocatable :: s0(:),iseed(:)
character(256) msg
call check_grids()
! eigenvalues on the interpolation grid, relative to E_F, before the scissor
if (len_trim(eig_dir) == 0) then
  ng(:)=ngridk(:)
  allocate(eg(nstates,0:ng(1)-1,0:ng(2)-1,0:ng(3)-1))
  do i=1,nkptnr
    eg(:,ivk(1,i),ivk(2,i),ivk(3,i))=elkeig0(:,i)-elkfermi
  end do
  write(*,'("  eigenvalues for the interpolation: ELK grid ",I0,"x",I0,"x",I0)') ng
else
  call read_eig_grid(eig_dir,ng,eg)
end if
call fourier_setup(ng,eg)
if (any(rand_checkgrid(:) > 0)) call write_interp_grid(rand_checkgrid)
! Saxon-Woods width: at least twice the gap of the window (as the former code)
vbm=-huge(1.d0)
cbm=huge(1.d0)
do ist=1,nstates
  if (maxval(eg(ist,:,:,:)) < 0.d0) vbm=max(vbm,maxval(eg(ist,:,:,:)))
  if (minval(eg(ist,:,:,:)) > 0.d0) cbm=min(cbm,minval(eg(ist,:,:,:)))
end do
gap=0.d0
if ((vbm > -huge(1.d0)).and.(cbm < huge(1.d0))) gap=cbm-vbm
width=rand_width
if (width < gap) then
  width=2.d0*gap
  write(*,'("  Saxon-Woods width raised from ",G12.5," to 2 x gap = ",G12.5," Ha")') &
   rand_width,width
end if
write(*,'("  sampling: ",I0," points per state, pmin =",G11.4,", width =",G11.4, &
 &" Ha, skin =",G11.4," Ha, seed ",I0)') rand_npts,rand_pmin,width,rand_skin,rand_seed
! random numbers: reproducible, independent of the number of threads
call random_seed(size=j)
allocate(iseed(j))
do i=1,j
  iseed(i)=rand_seed*7919+i*104729
end do
call random_seed(put=iseed)
ntot=nstates*rand_npts
allocate(k0(3,ntot),e0(ntot),w0(ntot),s0(ntot))
j=0
do ist=1,nstates
  nacc=0
  ntrial=0
  pmax_=0.d0
  do while (nacc < rand_npts)
    nb=max(1000,2*(rand_npts-nacc))
    allocate(kb(3,nb),ub(nb),eb(nb))
    call random_number(kb)
    call random_number(ub)
!$omp parallel do schedule(static)
    do i=1,nb
      eb(i)=interp_e(kb(:,i),ist)
    end do
!$omp end parallel do
    do i=1,nb
      ntrial=ntrial+1
      p=sw_prob(eb(i),width)
      if (ub(i) >= p) cycle
      nacc=nacc+1
      j=j+1
      k0(:,j)=kb(:,i)
      e0(j)=eb(i)+elkfermi
      w0(j)=1.d0/p
      s0(j)=ist
      if (nacc == rand_npts) exit
    end do
    deallocate(kb,ub,eb)
    if (ntrial > 1000000000) call errstop('sample','more than 1e9 trials: raise rand_pmin')
  end do
  write(*,'("    state ",I4,": ",I0," points accepted out of ",I0," trials")') &
   ist+nstminrf-1,nacc,ntrial
end do
! file: k, e - E_F (Ha), weight (normalised per state), ELK state index
do ist=1,nstates
  p=sum(w0,mask=(s0 == ist))
  where (s0 == ist) w0=w0/p
end do
open(newunit=u,file=trim(rand_file),action='write',status='replace')
write(u,'(" #",I12,"  1   BCSDiel task 11: Ha, relative to E_F, band = ELK state")') ntot
do i=1,ntot
  write(u,'(3F22.16,2ES24.15E3,I6)') k0(:,i),e0(i)-elkfermi,w0(i),s0(i)+nstminrf-1
end do
close(u)
write(msg,'(I0," points written to ",A)') ntot,trim(rand_file)
write(*,'("  ",A)') trim(msg)
call set_points(ntot,k0,e0,w0,s0)
end subroutine

real(8) function sw_prob(xi,width)
real(8), intent(in) :: xi,width
sw_prob=rand_pmin+(1.d0-rand_pmin)*(1.d0+exp(-width/rand_skin)) &
 /(1.d0+exp(min((abs(xi)-width)/rand_skin,700.d0)))
end function

!----------------------------------------------------------------------
! Fourier coefficients of the window bands on the grid ng (see task_sample)
!----------------------------------------------------------------------
subroutine fourier_setup(ng,eg)
integer, intent(in) :: ng(3)
real(8), intent(in) :: eg(nstates,0:ng(1)-1,0:ng(2)-1,0:ng(3)-1)
integer i,j,i1,i2,i3,j1,j2,j3,l1,l2,l3,nd,n,ir,ist
integer, allocatable :: ir_(:,:)
real(8) d,dmin,v(3),err,x
complex(8), allocatable :: c(:,:,:,:)
real(8) rr(125)
integer ii(3,125)
n=ng(1)*ng(2)*ng(3)
! c(R) = (1/N) sum_k e(k) exp(-2 pi i k.R), one axis at a time
allocate(c(nstates,0:ng(1)-1,0:ng(2)-1,0:ng(3)-1))
c(:,:,:,:)=eg(:,:,:,:)
call dft_axis(c,ng,1)
call dft_axis(c,ng,2)
call dft_axis(c,ng,3)
c(:,:,:,:)=c(:,:,:,:)/dble(n)
! Wigner-Seitz images: for each R of the box, the shortest R + N L (L in [-2,2]^3)
if (allocated(irv)) deallocate(irv,crv)
allocate(ir_(3,8*n),crv(nstates,8*n))
nrv=0
do i3=0,ng(3)-1
  do i2=0,ng(2)-1
    do i1=0,ng(1)-1
      nd=0
      dmin=huge(1.d0)
      do l3=-2,2
        do l2=-2,2
          do l1=-2,2
            j1=i1+l1*ng(1)
            j2=i2+l2*ng(2)
            j3=i3+l3*ng(3)
            v(:)=avec(:,1)*j1+avec(:,2)*j2+avec(:,3)*j3
            d=sqrt(sum(v(:)**2))
            nd=nd+1
            rr(nd)=d
            ii(:,nd)=[j1,j2,j3]
            dmin=min(dmin,d)
          end do
        end do
      end do
! all images within a relative tolerance of the shortest one
      j=0
      do ir=1,nd
        if (rr(ir) < dmin*(1.d0+1.d-8)+1.d-10) j=j+1
      end do
      do ir=1,nd
        if (rr(ir) < dmin*(1.d0+1.d-8)+1.d-10) then
          nrv=nrv+1
          if (nrv > size(ir_,2)) call errstop('fourier_setup','too many R vectors')
          ir_(:,nrv)=ii(:,ir)
          crv(:,nrv)=c(:,i1,i2,i3)/dble(j)
        end if
      end do
    end do
  end do
end do
allocate(irv(3,nrv))
irv(:,:)=ir_(:,1:nrv)
rmin_(:)=minval(irv,dim=2)
rmax_(:)=maxval(irv,dim=2)
! exactness at the grid points (all of them up to 4096, else a sample)
err=0.d0
do i=1,min(n,4096)
  j=1+mod((i-1)*max(1,n/4096),n)
  i1=mod(j-1,ng(1))
  i2=mod((j-1)/ng(1),ng(2))
  i3=(j-1)/(ng(1)*ng(2))
  v(:)=dble([i1,i2,i3])/dble(ng(:))
  do ist=1,nstates
    x=interp_e(v,ist)
    err=max(err,abs(x-eg(ist,i1,i2,i3)))
  end do
end do
write(*,'("  Fourier interpolation: ",I0," R-vectors (",I0," with boundary images), ", &
 &"max |e - e_grid| at the grid points =",ES9.2," Ha")') n,nrv,err
if (err > 1.d-8) call warning('fourier_setup','the interpolation is not exact at the grid points')
end subroutine

! in-place discrete Fourier transform exp(-2 pi i k.R) along one axis
subroutine dft_axis(c,ng,ax)
integer, intent(in) :: ng(3),ax
complex(8), intent(inout) :: c(nstates,0:ng(1)-1,0:ng(2)-1,0:ng(3)-1)
integer m,i,j,i1,i2,i3
complex(8), allocatable :: ph(:,:),t(:,:)
real(8) twopi
twopi=8.d0*atan(1.d0)
m=ng(ax)
allocate(ph(0:m-1,0:m-1),t(nstates,0:m-1))
do i=0,m-1
  do j=0,m-1
    ph(j,i)=exp(cmplx(0.d0,-twopi*dble(mod(i*j,m))/dble(m),8))
  end do
end do
select case(ax)
case(1)
  do i3=0,ng(3)-1
    do i2=0,ng(2)-1
      t(:,:)=c(:,:,i2,i3)
      c(:,:,i2,i3)=matmul(t,ph)
    end do
  end do
case(2)
  do i3=0,ng(3)-1
    do i1=0,ng(1)-1
      t(:,:)=c(:,i1,:,i3)
      c(:,i1,:,i3)=matmul(t,ph)
    end do
  end do
case(3)
  do i2=0,ng(2)-1
    do i1=0,ng(1)-1
      t(:,:)=c(:,i1,i2,:)
      c(:,i1,i2,:)=matmul(t,ph)
    end do
  end do
end select
end subroutine

! interpolated energy (relative to E_F, before the scissor) of window state ist at k
real(8) function interp_e(k,ist)
real(8), intent(in) :: k(3)
integer, intent(in) :: ist
integer ir,m
real(8) twopi
complex(8) s
complex(8), allocatable :: p1(:),p2(:),p3(:)
twopi=8.d0*atan(1.d0)
allocate(p1(rmin_(1):rmax_(1)),p2(rmin_(2):rmax_(2)),p3(rmin_(3):rmax_(3)))
do m=rmin_(1),rmax_(1)
  p1(m)=exp(cmplx(0.d0,twopi*k(1)*m,8))
end do
do m=rmin_(2),rmax_(2)
  p2(m)=exp(cmplx(0.d0,twopi*k(2)*m,8))
end do
do m=rmin_(3),rmax_(3)
  p3(m)=exp(cmplx(0.d0,twopi*k(3)*m,8))
end do
s=0.d0
do ir=1,nrv
  s=s+crv(ist,ir)*p1(irv(1,ir))*p2(irv(2,ir))*p3(irv(3,ir))
end do
interp_e=dble(s)
end function

! interpolated bands on a check grid -> interp_grid.dat
subroutine write_interp_grid(nc)
integer, intent(in) :: nc(3)
integer i1,i2,i3,u,ist
real(8) v(3),e(nstates)
open(newunit=u,file='interp_grid.dat',action='write',status='replace')
write(u,'("# interpolated window bands on the ",I0,"x",I0,"x",I0," grid: i1 i2 i3, ", &
 &"e - E_F (Ha, no scissor) of ELK states ",I0," ..",I0)') nc,nstminrf,nstmaxrf
do i3=0,nc(3)-1
  do i2=0,nc(2)-1
    do i1=0,nc(1)-1
      v(:)=dble([i1,i2,i3])/dble(nc(:))
      do ist=1,nstates
        e(ist)=interp_e(v,ist)
      end do
      write(u,'(3I5,100ES24.15E3)') i1,i2,i3,e
    end do
  end do
end do
close(u)
write(*,'("  interpolated bands on the ",I0,"x",I0,"x",I0," grid -> interp_grid.dat")') nc
end subroutine

!----------------------------------------------------------------------
! Part 2 requires the q-grid to be the k-grid, unshifted, with the same
! irreducible points (k_m - k_n is rounded to the k-grid, findkpt returns an
! irreducible k index that is used as the q index)
!----------------------------------------------------------------------
subroutine check_grids
integer iq
real(8) d(3)
if (any(ngridq(:) /= ngridk(:))) call errstop('random','Part 2 requires ngridq = ngridk')
if (any(abs(vkloff(:)) > epslat)) call errstop('random','Part 2 requires vkloff = 0')
if (nkpt /= nqpt) call errstop('random', &
 'Part 2 requires the same irreducible k and q sets (nkpt /= nqpt)')
do iq=1,nqpt
  d(:)=vkl(:,iq)-vql(:,iq)
  if (sum(abs(d(:)-anint(d(:)))) > epslat) call errstop('random', &
   'Part 2 requires the same irreducible k and q sets (vkl /= vql)')
end do
end subroutine

!======================================================================
! task 13: eps_int from the random points
!======================================================================
subroutine task_epsint_random
integer ncol,iq,iq0,iqa,iqb,nqb,i1,i2,i3,isym,n,j
integer, allocatable :: qiq(:,:,:),qsym(:,:,:),mq(:),ikrot(:,:)
real(8) v(3),bytes,dfcut,t1
complex(8), allocatable :: z(:,:,:),z0(:,:)
logical, allocatable :: act(:,:),act0(:)
logical lq0
integer(8) npair,npair0
character(256) msg
if (nrand == 0) call errstop('epsint_random','no random points: add task 12')
if ((.not.vzz_bin).and.(.not.allocated(vzzkq))) call errstop('epsint_random', &
 'VZZ matrix elements not read: add task 1 before this task')
if ((q0mode == 1).and.(.not.allocated(pq0))) call errstop('epsint_random', &
 'PMATQ0 not read (q0mode 1): add task 1 before this task')
ncol=nstates*nstates*nkptnr
iq0=iq_gamma()
if ((q0mode == 1).and.(iq0 == 0)) call errstop('epsint_random','q = 0 not in the q-point set')
! full-grid q -> irreducible q and symmetry (S^T q = q_irr), star sizes
allocate(qiq(0:ngridk(1)-1,0:ngridk(2)-1,0:ngridk(3)-1))
allocate(qsym(0:ngridk(1)-1,0:ngridk(2)-1,0:ngridk(3)-1),mq(nqpt))
mq(:)=0
do i3=0,ngridk(3)-1
  do i2=0,ngridk(2)-1
    do i1=0,ngridk(1)-1
      v(:)=dble([i1,i2,i3])/dble(ngridk(:))
      call findkpt(v,isym,iq)
      qiq(i1,i2,i3)=iq
      qsym(i1,i2,i3)=isym
      mq(iq)=mq(iq)+1
    end do
  end do
end do
! grid point nearest to S^T k_n for every symmetry
allocate(ikrot(nsymcrys,nrand))
do n=1,nrand
  do isym=1,nsymcrys
    v(:)=symlatspa(1,:,isym)*krand(1,n)+symlatspa(2,:,isym)*krand(2,n) &
        +symlatspa(3,:,isym)*krand(3,n)
    i1=modulo(nint(v(1)*ngridk(1)),ngridk(1))
    i2=modulo(nint(v(2)*ngridk(2)),ngridk(2))
    i3=modulo(nint(v(3)*ngridk(3)),ngridk(3))
    ikrot(isym,n)=ivkiknr(i1,i2,i3)
  end do
end do
! same pair cut as Part 1: |Omega (f_i - f_j)/N_k| < 1e-8
dfcut=1.d-8*dble(nkptnr)/omega
! blocks of q-points whose weights fit in rand_mem GB
bytes=16.d0*dble(nw)*dble(ncol)
nqb=max(1,min(nqpt,int(rand_mem*1.d9/bytes)-1))
if (nqb < nqpt) then
  write(msg,'("weights of ",I0," q-points per pass (",F8.2," GB each): ",I0, &
   &" passes over the pairs; raise rand_mem for fewer")') nqb,bytes/1.d9, &
   (nqpt+nqb-1)/nqb
  call warning('epsint_random',trim(msg))
end if
call epsint_alloc()
npair=0
npair0=0
lq0=.false.
do iqa=1,nqpt,nqb
  iqb=min(nqpt,iqa+nqb-1)
  allocate(z(nw,ncol,iqa:iqb),act(ncol,iqa:iqb))
  z(:,:,:)=0.d0
  act(:,:)=.false.
  lq0=(q0mode == 1).and.(iq0 >= iqa).and.(iq0 <= iqb)
  if (lq0) then
    allocate(z0(nw,ncol),act0(ncol))
  else
    allocate(z0(1,1),act0(1))
  end if
  z0(:,:)=0.d0
  act0(:)=.false.
  call accumulate(iqa,iqb,lq0,iq0,qiq,qsym,ikrot,dfcut,z,act,z0,act0,npair,npair0)
  do iq=iqa,iqb
    t1=omega*dble(nkptnr)/dble(mq(iq))
    do j=1,ncol
      if (act(j,iq)) z(:,j,iq)=t1*z(:,j,iq)
    end do
    if (lq0.and.(iq == iq0)) then
      do j=1,ncol
        if (act0(j)) z0(:,j)=t1*z0(:,j)
      end do
    end if
    call epsint_q(iq,z(:,:,iq),act(:,iq))
  end do
  deallocate(z,act)
  if (lq0) call epsint_q0(z0,act0,eta_rand)
  deallocate(z0,act0)
end do
write(*,'("  ",I0," random points, ",I0," contributing pairs (",I0," in the q = 0 head),", &
 &" eta_rand =",G12.5," Ha")') nrand,npair,npair0,eta_rand
call epsint_done('eps_int computed (random points)')
end subroutine

!----------------------------------------------------------------------
! sum over the pairs (n,m) whose q-point lies in [iqa,iqb]. OpenMP: every thread
! scans all pairs and accumulates only the columns it owns (no atomics).
!----------------------------------------------------------------------
subroutine accumulate(iqa,iqb,lq0,iq0,qiq,qsym,ikrot,dfcut,z,act,z0,act0,npair,npair0)
integer, intent(in) :: iqa,iqb,iq0
logical, intent(in) :: lq0
integer, intent(in) :: qiq(0:,0:,0:),qsym(0:,0:,0:),ikrot(:,:)
real(8), intent(in) :: dfcut
complex(8), intent(inout) :: z(nw,nstates*nstates*nkptnr,iqa:iqb)
logical, intent(inout) :: act(nstates*nstates*nkptnr,iqa:iqb)
complex(8), intent(inout) :: z0(:,:)
logical, intent(inout) :: act0(:)
integer(8), intent(inout) :: npair,npair0
integer ithr,nthr,n,m,i1,i2,i3,iq,ik,ic,iw
integer(8) np,np0
real(8) df,t,e,q(3)
complex(8) zk
np=0
np0=0
!$omp parallel default(shared) &
!$omp private(ithr,nthr,n,m,df,q,i1,i2,i3,iq,ik,ic,t,e,iw,zk) reduction(+:np,np0)
ithr=0
nthr=1
!$ ithr=omp_get_thread_num()
!$ nthr=omp_get_num_threads()
do n=1,nrand
  do m=1,nrand
    df=frand(n)-frand(m)
    if (abs(df) < dfcut) cycle
    q(:)=krand(:,m)-krand(:,n)
    i1=modulo(nint(q(1)*ngridk(1)),ngridk(1))
    i2=modulo(nint(q(2)*ngridk(2)),ngridk(2))
    i3=modulo(nint(q(3)*ngridk(3)),ngridk(3))
    iq=qiq(i1,i2,i3)
    if ((iq < iqa).or.(iq > iqb)) cycle
! the q = 0 cell: (n,m) and (m,n) take the grid point of the same member of the pair,
! so that their q -> 0 head terms (1/(w + i eta) times p_ij p_ij*) cancel as on the grid
    if (iq == iq0) then
      ik=ikrot(qsym(i1,i2,i3),min(n,m))
    else
      ik=ikrot(qsym(i1,i2,i3),n)
    end if
    ic=srand(n)+nstates*(srand(m)-1)+nstates*nstates*(ik-1)
    if (mod(ic+7919*iq,nthr) /= ithr) cycle
    t=wrand(n)*wrand(m)*df
    e=erand(n)-erand(m)
    do iw=1,nw
      z(iw,ic,iq)=z(iw,ic,iq)+t/cmplx(w(iw)+e,eta_rand,8)
    end do
    act(ic,iq)=.true.
    np=np+1
! q = 0 head and wings: pairs of different states only (same state: Drude term)
    if (lq0.and.(iq == iq0).and.(srand(n) /= srand(m)).and.(abs(e) > 1.d-8)) then
      do iw=1,nw
        zk=t/cmplx(w(iw)+e,eta_rand,8)
        z0(iw,ic)=z0(iw,ic)+zk/e
      end do
      act0(ic)=.true.
      np0=np0+1
    end if
  end do
end do
!$omp end parallel
npair=npair+np
npair0=npair0+np0
end subroutine

end module
