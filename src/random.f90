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
! q = 0 (q0mode 1): the density vertex is q.p_ij/e_v with p_ij of the grid point ik and
! e_v the VERTICAL energy of the pair: e_n - e_m belongs to two different k (k_n, k_m
! up to half a grid cell apart) and, for bands crossing E_F, can vanish while the
! vertical energy does not (the head then diverges). First order in k.p, with the band
! velocities v = p_ii of the grid (rotated frame of ik):
!   e_v = e_n - e_m - (v_i + v_j)/2 . (k_n - k_m)
! (vertical energy at k_n and at k_m, averaged: antisymmetric in (n,m)). This holds for
! gapped materials; in a metal v.(k_n - k_m) (~0.1 Ha over half a cell) spreads e_v of
! two bands crossing E_F through zero and the 1/e_v^2 head diverges, so there the grid
! e_ij of the column is used (rand_q0vertex: 1, 0, or -1 = automatic). Wings:
! z0 = sum K_nm / e_v; head (density form): zh = -sum K_nm / e_v^2 (e_v or e_ij). Same
! state, or with |e_v| < drude_degtol, are the intraband part (Drude term of the grid,
! as in Part 1). In the q = 0 cell both
! orderings (n,m), (m,n) use the grid point of min(n,m), so that on the grid the head
! is exactly that of Part 1 (whose ELK form K/(e (w + i eta)) equals the density form
! once (n,m) and (m,n) are summed).
!
! Occupancies: ELK smearing (stype, swidth of VARIABLES.OUT) of the energy relative
! to E_F, before the scissor, as ELK OCCSV. Pairs with |f_n - f_m| < 1e-8 N_k/Omega
! are skipped (the Part 1 cut |Omega (f_i-f_j)/N_k| < 1e-8).
!
! Superconducting state (rand_gap_file): xi = e - E_F, E = sqrt(xi^2 + Delta^2),
! u^2, v^2 = (1 +- xi/E)/2, uv = Delta/2E. The Nambu bubble with the density vertex
! gives four branches s,s' = +-1 per pair,
!   K_ss' = (f(s E_n) - f(s' E_m)) / (w + s E_n - s' E_m + i eta)   (f: Fermi-Dirac, T)
! with coherence factor C_ss' = (uu'-vv')^2 (ss' = +1), (uv'+vu')^2 (ss' = -1), signed
! Delta (case I, density); case II: (uu'+vv')^2, (uv'-vu')^2, |Delta|. All branches use
! the matrix element of (n,m) (the Nambu hole states are the time-reversed partners).
! Branch (-s,-s') of (n,m) equals branch (s',s) of the reversed pair (m,n), which lies
! at -q with the complex-conjugate matrix element (VZZ(q)[G,G'] -> VZZ(-q)[-G,-G']*);
! by the reciprocity chi(q,G,G') = chi(-q,-G',-G) of a time-reversal invariant crystal
! (nonmagnetic, no spin-orbit) it can be counted as branch (s,s') of (n,m) itself. With
! sigma = sign(xi), each ordered pair therefore keeps branch (sigma_n,sigma_m), half of
! each mixed branch, and drops (-sigma_n,-sigma_m):
!   K_nm = occmax [ C K_(sn,sm) + C'/2 (K_(sn,-sm) + K_(-sn,sm)) ]
! which is the normal-state term pair by pair when Delta = 0.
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
! superconducting state: gap (Ha, times bcs_gap_scale), quasiparticle energy E, u, v,
! sign of xi, f(+E) and f(-E) per spin (qf(1,:), qf(2,:))
logical :: lbcs=.false.
! q = 0 vertex: velocity-corrected vertical energy (else grid e_ij), see rand_q0vertex
logical :: lvel=.true.
real(8), allocatable :: drand(:),qe(:),qu(:),qv(:),qf(:,:)
integer, allocatable :: qs(:)
! Boltzmann constant (Ha/K, CODATA 2018)
real(8), parameter :: kboltz=3.166811563455546d-6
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
integer u,ug,ios,n,i,j,ib,ist,nskip,nsplit
real(8) v(3),e,wt,fac,eg,dg
real(8), allocatable :: k0(:,:),e0(:),w0(:),d0(:)
integer, allocatable :: s0(:)
logical lgap
character(512) line,msg
call check_grids()
lgap=(len_trim(rand_gap_file) > 0)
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
allocate(k0(3,n),e0(n),w0(n),s0(n),d0(n))
if (lgap) then
  open(newunit=ug,file=trim(rand_gap_file),status='old',action='read',iostat=ios)
  if (ios /= 0) call errstop('read_random','cannot open '//trim(rand_gap_file))
  read(ug,'(A)',iostat=ios) line
  if ((ios /= 0).or.(index(line,'#') == 0)) call errstop('read_random', &
   trim(rand_gap_file)//': the first line must be a "#" header')
  write(*,'("  gap file ",A,", header: ",A)') trim(rand_gap_file),trim(adjustl(line))
end if
fac=1.d0
if (trim(rand_eunit) == 'ry') fac=0.5d0
nskip=0
nsplit=0
j=0
do i=1,n
  read(u,*,iostat=ios) v,e,wt,ib
  if (ios /= 0) then
    write(msg,'(A,": read error at point ",I0," of ",I0)') trim(rand_file),i,n
    call errstop('read_random',trim(msg))
  end if
! gap of the same point: 'energy  Delta', energy checked against rand_file
  if (lgap) then
    read(ug,*,iostat=ios) eg,dg
    if (ios /= 0) then
      write(msg,'(A,": read error at point ",I0," of ",I0)') trim(rand_gap_file),i,n
      call errstop('read_random',trim(msg))
    end if
    if (abs(eg-e) > 1.d-6*max(1.d0,abs(e))) then
      write(msg,'(A,": energy of point ",I0," (",G16.9,") differs from ",A," (",G16.9,")")') &
       trim(rand_gap_file),i,eg,trim(rand_file),e
      call errstop('read_random',trim(msg))
    end if
  end if
! subset of the points (rand_split)
  if (mod(i-1,rand_split(1)) /= rand_split(2)-1) then
    nsplit=nsplit+1
    cycle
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
  if (lgap) d0(j)=fac*dg
end do
close(u)
if (lgap) close(ug)
write(*,'("  ",A,": ",I0," points read, ",I0," in the window, ",I0," outside skipped")') &
 trim(rand_file),n,j,nskip
write(*,'("  energy unit ",A,", reference ",A,", ELK state = band + ",I0)') &
 trim(rand_eunit),trim(rand_eref),rand_band_offset
if (rand_split(1) > 1) write(*,'("  rand_split ",I0," ",I0,": subset of ",I0, &
 &" points (",I0," of the other subsets not used)")') rand_split(:),n-nsplit,nsplit
if (rand_echeck_tol >= 0.d0) call echeck(j,k0,e0,s0)
if (lgap) then
  call set_points(j,k0,e0,w0,s0,d0)
else
  call set_points(j,k0,e0,w0,s0)
end if
end subroutine

!----------------------------------------------------------------------
! store the random points of the window: k (lattice coordinates, any cell),
! e (Ha, same zero as ELK, before the scissor), weights, window state index
!----------------------------------------------------------------------
subroutine set_points(n,k0,e0,w0,s0,d0)
integer, intent(in) :: n
real(8), intent(in) :: k0(3,n),e0(n),w0(n)
integer, intent(in) :: s0(n)
! gap of every point (Ha): superconducting state
real(8), intent(in), optional :: d0(n)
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
! (a subset of rand_split is renormalised by construction: no warning)
  if ((abs(wsum(ist)-1.d0) > 1.d-4).and.(rand_split(1) == 1)) then
    write(msg,'("weights of ELK state ",I0," sum to ",G14.7,": renormalised to 1")') &
     ist+nstminrf-1,wsum(ist)
    call warning('read_random',trim(msg))
  end if
end do
do i=1,nrand
  wrand(i)=wrand(i)/wsum(srand(i))
end do
lbcs=present(d0)
if (allocated(drand)) deallocate(drand,qe,qu,qv,qf,qs)
if (lbcs) call set_bcs(d0)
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
call interp_setup(ng,eg)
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
subroutine interp_setup(ng,eg)
integer, intent(out) :: ng(3)
real(8), allocatable, intent(out) :: eg(:,:,:,:)
integer i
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
end subroutine

!----------------------------------------------------------------------
! task 12: input energies vs the Fourier-interpolated ELK bands at the same k.
! Catches a wrong k basis (lattice), band offset or energy reference/unit: per state,
! points with |e - E_F| < rand_echeck_win, statistics of e_input - e_ELK(k) for the
! state itself and for its neighbours (offset +-1). Different codes and the
! interpolation itself give differences of a few mHa; a wrong basis or offset gives
! differences of the order of the band width.
!----------------------------------------------------------------------
subroutine echeck(n,k0,e0,s0)
integer, intent(in) :: n
real(8), intent(in) :: k0(3,n),e0(n)
integer, intent(in) :: s0(n)
integer ng(3),ist,jst,id,i,m,nbad,nbetter(-1:1)
real(8) med(-1:1),mean,rms,sxy,sxx,x,slope
real(8), allocatable :: eg(:,:,:,:),d(:)
integer, allocatable :: idx(:)
character(256) msg
write(*,'("  check of the input energies against the interpolated ELK bands (|e - E_F| <", &
 &F9.5," Ha):")') rand_echeck_win
call interp_setup(ng,eg)
deallocate(eg)
allocate(idx(n),d(n))
write(*,'("    state  points   mean(Ha)    rms(Ha)  median|d|(Ha)   median|d| offset -1 / +1")')
nbad=0
nbetter(:)=0
! scale of the input energies: least-squares slope of e_input - E_F on e_ELK - E_F
! over all points (the window is too narrow: there the interpolation error is
! comparable to the energies)
sxy=0.d0
sxx=0.d0
!$omp parallel do schedule(static) private(x) reduction(+:sxy,sxx)
do i=1,n
  x=interp_e(k0(:,i),s0(i))
  sxy=sxy+x*(e0(i)-elkfermi)
  sxx=sxx+x*x
end do
!$omp end parallel do
do ist=1,nstates
  m=0
  do i=1,n
    if (s0(i) /= ist) cycle
    if ((rand_echeck_win > 0.d0).and.(abs(e0(i)-elkfermi) >= rand_echeck_win)) cycle
    m=m+1
    idx(m)=i
  end do
  if (m == 0) then
    write(*,'(I9,"       0   (no points within the window)")') ist+nstminrf-1
    cycle
  end if
  med(:)=-1.d0
  do id=-1,1
    jst=ist+id
    if ((jst < 1).or.(jst > nstates)) cycle
!$omp parallel do schedule(static)
    do i=1,m
      d(i)=e0(idx(i))-elkfermi-interp_e(k0(:,idx(i)),jst)
    end do
!$omp end parallel do
    if (id == 0) then
      mean=sum(d(1:m))/dble(m)
      rms=sqrt(sum(d(1:m)**2)/dble(m))
    end if
    d(1:m)=abs(d(1:m))
    call sort_real(d(1:m))
    med(id)=d((m+1)/2)
  end do
  write(*,'(I9,I8,3ES12.3,5X,2ES11.3)') ist+nstminrf-1,m,mean,rms,med(0),med(-1),med(1)
  if (med(0) > rand_echeck_tol) nbad=nbad+1
  do id=-1,1,2
    if ((med(0) > rand_echeck_tol).and.(med(id) >= 0.d0).and.(med(id) < 0.5d0*med(0))) &
     nbetter(id)=nbetter(id)+1
  end do
end do
if (sxx > 0.d0) then
  slope=sxy/sxx
  write(*,'("    slope of e_input - E_F against e_ELK - E_F (all states): ",F8.4)') slope
  if (abs(slope-1.d0) > 0.2d0) then
    write(msg,'("the input energies scale as ",F7.3," x the ELK ones: check rand_eunit (or the other warnings)")') slope
    call warning('read_random',trim(msg))
  end if
end if
if (nbad > 0) then
  write(msg,'(I0," state(s) with median |e_input - e_ELK| > rand_echeck_tol =",ES9.2, &
   &" Ha: check rand_band_offset, rand_eunit, rand_eref and that the k are in the basis", &
   &" of the ELK avec")') nbad,rand_echeck_tol
  call warning('read_random',trim(msg))
end if
do id=-1,1,2
  if (nbetter(id) > 0) then
    write(msg,'(I0," state(s) agree better with the ELK state ",SP,I0,SS, &
     &": try rand_band_offset ",I0)') nbetter(id),id,rand_band_offset+id
    call warning('read_random',trim(msg))
  end if
end do
end subroutine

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

!----------------------------------------------------------------------
! quasiparticles of the random points (superconducting state)
!----------------------------------------------------------------------
subroutine set_bcs(d0)
real(8), intent(in) :: d0(nrand)
integer i,nf
real(8) xi,d,e,kt,dmed
real(8), allocatable :: a(:)
allocate(drand(nrand),qe(nrand),qu(nrand),qv(nrand),qf(2,nrand),qs(nrand))
kt=kboltz*bcs_temp
do i=1,nrand
  drand(i)=bcs_gap_scale*d0(i)
  xi=erand(i)-elkfermi
  d=drand(i)
  if (bcs_coherence == 2) d=abs(d)
  e=sqrt(xi**2+d**2)
  qe(i)=e
  if (e < 1.d-14) then
    qu(i)=1.d0
    qv(i)=0.d0
  else
    qu(i)=sqrt(max(0.d0,0.5d0*(1.d0+xi/e)))
    qv(i)=sign(sqrt(max(0.d0,0.5d0*(1.d0-xi/e))),d)
  end if
  qs(i)=1
  if (xi < 0.d0) qs(i)=-1
  qf(1,i)=fd(e,kt)
  qf(2,i)=fd(-e,kt)
! normal-state occupancy at the same temperature (not used by the BCS kernel)
  frand(i)=occmax*fd(xi,kt)
end do
! gap statistics near E_F
allocate(a(nrand))
nf=0
do i=1,nrand
  if (abs(erand(i)-elkfermi) < 1.d-3) then
    nf=nf+1
    a(nf)=abs(drand(i))
  end if
end do
dmed=0.d0
if (nf > 0) then
  call sort_real(a(1:nf))
  dmed=a((nf+1)/2)
end if
write(*,'("  superconducting state: T = ",G12.5," K (k_B T = ",G12.5," Ha), coherence case ",&
 &I0,", gap scale ",G10.4)') bcs_temp,kt,bcs_coherence,bcs_gap_scale
write(*,'("    Delta (Ha): ",G12.5," .. ",G12.5,"; median |Delta| of the ",I0, &
 &" points with |xi| < 1 mHa: ",G12.5," (2|Delta| = ",G12.5," Ha)")') &
 minval(drand),maxval(drand),nf,dmed,2.d0*dmed
end subroutine

! Fermi-Dirac per spin at k_B T = kt (ELK stheta, stype 3, so that Delta = 0 at
! kt = swidth reproduces the normal-state occupancies exactly); kt = 0: step
real(8) function fd(x,kt)
real(8), intent(in) :: x,kt
if (kt > 0.d0) then
  fd=stheta(3,-x/kt)
else if (x < 0.d0) then
  fd=1.d0
else if (x > 0.d0) then
  fd=0.d0
else
  fd=0.5d0
end if
end function

! heap sort of a real array, ascending
subroutine sort_real(a)
real(8), intent(inout) :: a(:)
integer n,i,j,l,ir
real(8) t
n=size(a)
if (n < 2) return
l=n/2+1
ir=n
do
  if (l > 1) then
    l=l-1
    t=a(l)
  else
    t=a(ir)
    a(ir)=a(1)
    ir=ir-1
    if (ir == 1) then
      a(1)=t
      return
    end if
  end if
  i=l
  j=l+l
  do while (j <= ir)
    if (j < ir) then
      if (a(j) < a(j+1)) j=j+1
    end if
    if (t < a(j)) then
      a(i)=a(j)
      i=j
      j=j+j
    else
      j=ir+1
    end if
  end do
  a(i)=t
end do
end subroutine

!----------------------------------------------------------------------
! BCS kernel of the ordered pair (n,m): nb branches with weight tb (occmax C df,
! times 1/2 for the mixed branches) and energy eb (w + eb + i eta in the denominator);
! branches with |tb| < cut are dropped
!----------------------------------------------------------------------
subroutine bcs_pair(n,m,cut,nb,tb,eb)
integer, intent(in) :: n,m
real(8), intent(in) :: cut
integer, intent(out) :: nb
real(8), intent(out) :: tb(3),eb(3)
real(8) c1,c2,ca,cb
integer sn,sm
if (bcs_coherence == 1) then
  c1=(qu(n)*qu(m)-qv(n)*qv(m))**2
  c2=(qu(n)*qv(m)+qv(n)*qu(m))**2
else
  c1=(qu(n)*qu(m)+qv(n)*qv(m))**2
  c2=(qu(n)*qv(m)-qv(n)*qu(m))**2
end if
sn=qs(n)
sm=qs(m)
! C of branch (sn,sm): c1 if sn sm = +1; the mixed branches have the other one
if (sn*sm > 0) then
  ca=c1
  cb=c2
else
  ca=c2
  cb=c1
end if
nb=0
call branch(sn,sm,ca)
call branch(sn,-sm,0.5d0*cb)
call branch(-sn,sm,0.5d0*cb)
contains
subroutine branch(s,sp,c)
integer, intent(in) :: s,sp
real(8), intent(in) :: c
real(8) t
t=occmax*c*(qf((3-s)/2,n)-qf((3-sp)/2,m))
if (abs(t) < cut) return
nb=nb+1
tb(nb)=t
eb(nb)=dble(s)*qe(n)-dble(sp)*qe(m)
end subroutine
end subroutine

!======================================================================
! task 13: eps_int from the random points
!======================================================================
subroutine task_epsint_random
integer ncol,iq,iq0,iqa,iqb,nqb,i1,i2,i3,isym,n,j
integer, allocatable :: qiq(:,:,:),qsym(:,:,:),mq(:),ikrot(:,:)
real(8) v(3),bytes,dfcut,t1
complex(8), allocatable :: z(:,:,:),z0(:,:),zh(:,:)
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
if (q0mode == 1) call set_q0vertex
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
  if (lq0) then
    allocate(zh(nw,ncol))
  else
    allocate(zh(1,1))
  end if
  z0(:,:)=0.d0
  zh(:,:)=0.d0
  act0(:)=.false.
  call accumulate(iqa,iqb,lq0,iq0,qiq,qsym,ikrot,dfcut,z,act,z0,zh,act0,npair,npair0)
  do iq=iqa,iqb
    t1=omega*dble(nkptnr)/dble(mq(iq))
    do j=1,ncol
      if (act(j,iq)) z(:,j,iq)=t1*z(:,j,iq)
    end do
    if (lq0.and.(iq == iq0)) then
      do j=1,ncol
        if (act0(j)) z0(:,j)=t1*z0(:,j)
      end do
      do j=1,ncol
        if (act0(j)) zh(:,j)=t1*zh(:,j)
      end do
    end if
    call epsint_q(iq,z(:,:,iq),act(:,iq))
  end do
  deallocate(z,act)
  if (lq0) call epsint_q0(z0,act0,eta_rand,zh)
  deallocate(z0,zh,act0)
end do
write(*,'("  ",I0," random points, ",I0," contributing pairs (",I0," in the q = 0 head),", &
 &" eta_rand =",G12.5," Ha")') nrand,npair,npair0,eta_rand
if (lbcs) then
  call epsint_done('eps_int computed (random points, superconducting state)')
else
  call epsint_done('eps_int computed (random points)')
end if
end subroutine

!----------------------------------------------------------------------
! q = 0 vertex choice (rand_q0vertex): auto = velocity-corrected unless a window band
! has grid energies on both sides of E_F (metal: e_v of two bands crossing E_F is
! spread through zero by v.(k_n - k_m) and the 1/e_v^2 head diverges)
!----------------------------------------------------------------------
subroutine set_q0vertex
integer ist
logical metal
real(8), parameter :: etol=1.d-4
metal=.false.
do ist=1,nstates
  if ((minval(elkeig(ist,:)) < elkfermi-etol).and.(maxval(elkeig(ist,:)) > elkfermi+etol)) &
   metal=.true.
end do
select case(rand_q0vertex)
case(0)
  lvel=.false.
case(1)
  lvel=.true.
case default
  lvel=.not.metal
end select
if (lvel) then
  write(*,'("  q = 0 vertex: velocity-corrected vertical energy e_n - e_m - v.(k_n - k_m)")')
else
  write(*,'("  q = 0 vertex: grid vertical energy e_ij of the grid point")')
end if
if (metal.and.lvel) call warning('epsint_random','rand_q0vertex 1 with window bands &
 &crossing E_F: the q = 0 head can diverge (use 0)')
end subroutine

!----------------------------------------------------------------------
! sum over the pairs (n,m) whose q-point lies in [iqa,iqb]. OpenMP: every thread
! scans all pairs and accumulates only the columns it owns (no atomics).
!----------------------------------------------------------------------
subroutine accumulate(iqa,iqb,lq0,iq0,qiq,qsym,ikrot,dfcut,z,act,z0,zh,act0,npair,npair0)
integer, intent(in) :: iqa,iqb,iq0
logical, intent(in) :: lq0
integer, intent(in) :: qiq(0:,0:,0:),qsym(0:,0:,0:),ikrot(:,:)
real(8), intent(in) :: dfcut
complex(8), intent(inout) :: z(nw,nstates*nstates*nkptnr,iqa:iqb)
logical, intent(inout) :: act(nstates*nstates*nkptnr,iqa:iqb)
complex(8), intent(inout) :: z0(:,:),zh(:,:)
logical, intent(inout) :: act0(:)
integer(8), intent(inout) :: npair,npair0
integer ithr,nthr,n,m,i1,i2,i3,iq,ik,ic,iw,nb,ib
integer(8) np,np0
real(8) df,ww,e,q(3),tb(3),eb(3),dk(3),dr(3),vv(3)
integer isym
complex(8) zk
np=0
np0=0
!$omp parallel default(shared) &
!$omp private(ithr,nthr,n,m,df,q,i1,i2,i3,iq,ik,ic,ww,e,iw,zk,nb,ib,tb,eb,dk,dr,vv,isym) &
!$omp reduction(+:np,np0)
ithr=0
nthr=1
!$ ithr=omp_get_thread_num()
!$ nthr=omp_get_num_threads()
do n=1,nrand
  do m=1,nrand
    if (lbcs) then
      call bcs_pair(n,m,dfcut,nb,tb,eb)
      if (nb == 0) cycle
    else
      df=frand(n)-frand(m)
      if (abs(df) < dfcut) cycle
      nb=1
      tb(1)=df
      eb(1)=erand(n)-erand(m)
    end if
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
    ww=wrand(n)*wrand(m)
    do ib=1,nb
      do iw=1,nw
        z(iw,ic,iq)=z(iw,ic,iq)+ww*tb(ib)/cmplx(w(iw)+eb(ib),eta_rand,8)
      end do
    end do
    act(ic,iq)=.true.
    np=np+1
! q = 0 head and wings: vertex q.p_ij/e_v, e_v the vertical energy (k.p, grid band
! velocities at ik); pairs of different, non-degenerate states only (the rest: Drude)
    if (lq0.and.(iq == iq0).and.(srand(n) /= srand(m))) then
! k_n - k_m (lattice coordinates, in the q = 0 cell), rotated by the pair's symmetry
      dk(:)=-(q(:)-dble(nint(q(:)*ngridk(:)))/dble(ngridk(:)))
      isym=qsym(i1,i2,i3)
      dr(:)=symlatspa(1,:,isym)*dk(1)+symlatspa(2,:,isym)*dk(2)+symlatspa(3,:,isym)*dk(3)
      dr(:)=matmul(bvec,dr)
      vv(:)=0.5d0*(dble(pq0(:,srand(n),srand(n),ik))+dble(pq0(:,srand(m),srand(m),ik)))
      if (lvel) then
        e=erand(n)-erand(m)-dot_product(vv,dr)
      else
        e=elkeig(srand(n),ik)-elkeig(srand(m),ik)
      end if
      if (abs(e) >= drude_degtol) then
        do iw=1,nw
          zk=0.d0
          do ib=1,nb
            zk=zk+ww*tb(ib)/cmplx(w(iw)+eb(ib),eta_rand,8)
          end do
          z0(iw,ic)=z0(iw,ic)+zk/e
          zh(iw,ic)=zh(iw,ic)-zk/(e*e)
        end do
        act0(ic)=.true.
        np0=np0+1
      end if
    end if
  end do
end do
!$omp end parallel
npair=npair+np
npair0=npair0+np0
end subroutine

end module
