!----------------------------------------------------------------------
! modmain: global data shared by Part 1 (grid) and Part 2 (random).
! Energies in Hartree, lengths in Bohr, lattice coordinates as in ELK.
!----------------------------------------------------------------------
module modmain
implicit none

!------------------------- timing
real(8) tstart,tend

!------------------------- lattice (from VARIABLES.OUT)
! lattice vectors avec(:,i) = a_i, reciprocal vectors bvec(:,i) = b_i
real(8) avec(3,3),bvec(3,3)
! unit-cell and Brillouin-zone volumes
real(8) omega,omegabz

!------------------------- ELK ground state
! Fermi energy (EFERMI.OUT)
real(8) elkfermi
! scissor shift used by ELK (VARIABLES.OUT)
real(8) scissor
! eigenvalues and occupancies of the window states, non-reduced k index:
! elkeig(ist,ik), ist = 1..nstates (ELK state ist+nstminrf-1), ik = 1..nkptnr
real(8), allocatable :: elkeig(:,:),elkocc(:,:)
! the same eigenvalues before the scissor (Part 2: band interpolation)
real(8), allocatable :: elkeig0(:,:)

!------------------------- k- and q-point sets (ELK genppts ordering:
! the nkpt irreducible points first, the reducible ones after)
integer ngridk(3),ngridq(3)
real(8) vkloff(3)
integer nkpt,nkptnr
integer nqpt,nqptnr
! lattice coordinates; vql are mapped to the first Brillouin zone
real(8), allocatable :: vkl(:,:),vql(:,:)
! weights of the irreducible q-points (sum = 1)
real(8), allocatable :: wqpt(:)
! integer grid coordinates of each point
integer, allocatable :: ivk(:,:),ivq(:,:)
! grid coordinates -> reduced / non-reduced index
integer, allocatable :: ivkik(:,:,:),ivkiknr(:,:,:)
integer, allocatable :: ivqiq(:,:,:),ivqiqnr(:,:,:)
! any vector with length less than epslat is considered zero
real(8) epslat

!------------------------- G-vectors
real(8) gmaxrf
integer ngrf
integer, allocatable :: ivg(:,:)
! rotg(isym,ig): index of S^T G (G transforms like k)
integer, allocatable :: rotg(:,:)

!------------------------- states
! window of states [nstminrf,nstmaxrf] used for VZZ, nstates = its size
integer nstminrf,nstmaxrf,nstsv,nstates

!------------------------- frequencies (taken from ELK wrf)
integer nw
! w in Hartree, wplt in eV
real(8), allocatable :: w(:),wplt(:)
! broadening (ELK swidth unless overridden in input.in)
real(8) eta

!------------------------- Part 2: random k-points (input.in)
! file with the random points: header '# N ...', then one line per point
!   k(1:3) (lattice coordinates)  energy  weight  band
character(256) rand_file
! energy unit of rand_file: 'ha' or 'ry'; reference: 'ef' (relative to the
! Fermi energy) or 'abs' (same zero as ELK)
character(8) rand_eunit,rand_eref
! ELK state index = band of rand_file + rand_band_offset
integer rand_band_offset
! task 12 check of the input energies against the Fourier-interpolated ELK bands
! (the grid, or eig_dir): points with |e - E_F| < rand_echeck_win (Ha; <= 0: all);
! warning if the median |difference| of a state exceeds rand_echeck_tol (Ha; < 0: no check)
real(8) rand_echeck_win,rand_echeck_tol
! use only the points i of rand_file (and rand_gap_file) with mod(i-1,m) = j-1,
! rand_split = m j: independent subsets for an error estimate (default 1 1: all)
integer rand_split(2)
! broadening of the random part (Ha; default: eta)
real(8) eta_rand
! memory for the pair weights Z of a block of q-points (GB)
real(8) rand_mem
! sampling of the window bands (task 11): points per state, Saxon-Woods
! acceptance P(xi) = pmin + (1-pmin)(1+exp(-width/skin))/(1+exp((|xi|-width)/skin)),
! xi = e - E_F (Ha), random seed
integer rand_npts,rand_seed
real(8) rand_pmin,rand_width,rand_skin
! optional directory of a denser ELK eigenvalue-only run used for the interpolation
character(256) eig_dir
! optional grid on which the interpolated bands are written (interp_grid.dat)
integer rand_checkgrid(3)
! superconducting state (BCS kernel of task 13): gap file, one line per point of
! rand_file in the same order, 'energy  Delta' (energy unit rand_eunit, '' = normal
! state); temperature (K); coherence factors 1 = case I (density, signed Delta),
! 2 = case II (|Delta|); factor applied to every Delta (0: normal-state limit)
character(256) rand_gap_file
real(8) bcs_temp
integer bcs_coherence
real(8) bcs_gap_scale
! Part 2, q = 0 head/wings: vertical energy of the vertex q.p_ij/e of a random pair;
! 0 = grid e_ij of the grid point, 1 = velocity-corrected e_n - e_m - v.(k_n - k_m),
! -1 (default) = 1 if no window band crosses E_F on the grid (gapped), else 0 (metal)
integer rand_q0vertex

!------------------------- crystal symmetries (lattice coordinates)
integer nsymcrys
real(8), allocatable :: vtlsymc(:,:)
integer, allocatable :: symlatspa(:,:,:),symlatspin(:,:,:)

!------------------------- matrix elements
! vzzkq(ig,jg,ist,jst,iq,ik): v^1/2 Z Z* v^1/2, iq irreducible, ik non-reduced
! (only for the text files of elk-9.5.14_mod; the binary VZZQ_<iq>.OUT files of the
! ELK 11.2.3 port are read one q-point at a time, vzz_bin = .true.)
complex(8), allocatable :: vzzkq(:,:,:,:,:,:)
logical vzz_bin

!------------------------- q = 0 (head and wings), Drude term
! q0mode 0: head/wings of the VZZ and EPS files (ELK t3hw=.false.: trace/3 head,
!          (px+py+pz)/3 wings; reproduces ELK task 181/180 bit for bit)
! q0mode 1: 3 x 3 head and Cartesian wings from PMATQ0.OUT and EPSQ0_exp.OUT
!          (ELK t3hw=.true., task 320), projected on the direction q0dir
integer q0mode
real(8) q0dir(3)
! raw momentum matrix elements pq0(1:3,i,j,ik) and v^1/2 rho_ij(G) sq0(G,i,j,ik) at q = 0
complex(8), allocatable :: pq0(:,:,:,:),sq0(:,:,:,:)
! Drude (intraband) term added to the q = 0 head, eps_D = -wp^2/((w+i gamma)(w+i eta)):
! drude_deg = .true.: sum over the degenerate subspace |e_i - e_j| < drude_degtol
!             (basis independent); .false.: diagonal p_ii only (as ELK task 121)
logical drude,drude_deg
real(8) drude_gamma,drude_swidth,drude_degtol
integer drude_stype
! ELK smearing (VARIABLES.OUT) and maximum occupancy
integer elk_stype
real(8) elk_swidth,occmax
! largest Fermi-surface weight sdelta of a state OUTSIDE the window (Drude check)
real(8) fsout

!------------------------- histogram / output control
! largest |q+G| in the histogram (keV, 0 = all) and bin width (keV)
real(8) kisto,dbin
! .true. if the histogram contains local-field effects (file names)
logical invers
! .true.: eps_gg1 tasks do not invert (a combination with ELK follows)
logical combination

!------------------------- tasks
integer, parameter :: maxtasks=40
integer ntasks,itask,task
integer tasks(maxtasks)

!------------------------- constants
real(8), parameter :: ha_ev=27.211386245988d0     ! Hartree in eV (CODATA 2018)
real(8), parameter :: hbarc_ev=1.973269631d0      ! hbar*c in keV*Angstrom
real(8), parameter :: br_ang=0.529177210903d0     ! Bohr radius in Angstrom
real(8), parameter :: kev_ev=1000.0d0
real(8), parameter :: pi=3.14159265358979323846d0
complex(8), parameter :: icomp=(0.d0,1.d0)

end module
