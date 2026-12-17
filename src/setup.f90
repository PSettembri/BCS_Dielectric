!----------------------------------------------------------------------
! m_setup: input.in, initialisation (task 0) and consistency checks.
!----------------------------------------------------------------------
module m_setup
use modmain
use m_utils
use m_elkio
implicit none
private
public :: read_input, task_init

! values given in input.in that must be reconciled with ELK (task 0)
real(8) :: eta_in=-1.d0, scissor_in=0.d0

contains

!======================================================================
! input.in: ELK-style blocks (keyword line, value lines); lines starting
! with '!' or '#' are comments; 'tasks' ends with a blank line.
!======================================================================
subroutine read_input
character(256) block,str
integer u,ios,i
real(8) rdum
! defaults
ntasks=0
epslat=1.d-6
kisto=0.d0
dbin=0.5d0
combination=.false.
invers=.false.
q0mode=1
q0dir(:)=[1.d0,0.d0,0.d0]
drude=.false.
drude_deg=.true.
drude_gamma=-1.d0
drude_swidth=-1.d0
drude_stype=-1
drude_degtol=1.d-6
! defaults of Part 2
rand_file='kp_random.dat'
rand_eunit='ha'
rand_eref='ef'
rand_band_offset=0
rand_echeck_win=0.05d0
rand_echeck_tol=0.02d0
rand_split(:)=1
eta_rand=-1.d0
rand_mem=16.d0
rand_npts=2000
rand_seed=1
rand_pmin=0.01d0
rand_width=0.002d0
rand_skin=0.02d0
eig_dir=''
rand_checkgrid(:)=0
rand_gap_file=''
bcs_temp=-1.d0
bcs_coherence=1
bcs_gap_scale=1.d0
rand_q0vertex=-1

open(newunit=u,file='input.in',status='old',action='read',iostat=ios)
if (ios /= 0) call errstop('read_input','cannot open input.in')
do
  read(u,*,iostat=ios) block
  if (ios /= 0) exit
  if ((scan(trim(block),'!') == 1).or.(scan(trim(block),'#') == 1)) cycle
  select case(trim(block))
  case('tasks')
    do i=1,maxtasks+1
      read(u,'(A)',iostat=ios) str
      if ((ios /= 0).or.(trim(str) == '')) exit
      if (i > maxtasks) call errstop('read_input','too many tasks')
      read(str,*,iostat=ios) tasks(i)
      if (ios /= 0) call errstop('read_input', &
       'error reading tasks (blank line required after the tasks block)')
      ntasks=i
    end do
    if (ntasks == 0) call errstop('read_input','no tasks to perform')
  case('wminrf','wmaxrf','dwrf')
    read(u,*,err=20) rdum
    call warning('read_input','"'//trim(block)//'" is obsolete and ignored: '// &
     'the frequencies are taken from ELK (wrf in VARIABLES.OUT)')
  case('eta')
    read(u,*,err=20) eta_in
  case('scissor')
    read(u,*,err=20) scissor_in
  case('epslat')
    read(u,*,err=20) epslat
  case('kisto')
    read(u,*,err=20) kisto
  case('dbin')
    read(u,*,err=20) dbin
  case('combination')
    read(u,*,err=20) combination
  case('q0mode')
    read(u,*,err=20) q0mode
  case('q0dir')
    read(u,*,err=20) q0dir(:)
  case('drude')
    read(u,*,err=20) drude
  case('drude_deg')
    read(u,*,err=20) drude_deg
  case('drude_gamma')
    read(u,*,err=20) drude_gamma
  case('drude_swidth')
    read(u,*,err=20) drude_swidth
  case('drude_stype')
    read(u,*,err=20) drude_stype
  case('drude_degtol')
    read(u,*,err=20) drude_degtol
  ! Part 2
  case('rand_file')
    rand_file=read_str(u)
  case('rand_eunit')
    str=read_str(u)
    rand_eunit=str(1:len(rand_eunit))
  case('rand_eref')
    str=read_str(u)
    rand_eref=str(1:len(rand_eref))
  case('rand_band_offset')
    read(u,*,err=20) rand_band_offset
  case('rand_echeck_win')
    read(u,*,err=20) rand_echeck_win
  case('rand_echeck_tol')
    read(u,*,err=20) rand_echeck_tol
  case('rand_split')
    read(u,*,err=20) rand_split(:)
  case('eta_rand')
    read(u,*,err=20) eta_rand
  case('rand_mem')
    read(u,*,err=20) rand_mem
  case('rand_npts')
    read(u,*,err=20) rand_npts
  case('rand_seed')
    read(u,*,err=20) rand_seed
  case('rand_pmin')
    read(u,*,err=20) rand_pmin
  case('rand_width')
    read(u,*,err=20) rand_width
  case('rand_skin')
    read(u,*,err=20) rand_skin
  case('eig_dir')
    eig_dir=read_str(u)
  case('rand_checkgrid')
    read(u,*,err=20) rand_checkgrid(:)
  case('rand_gap_file')
    rand_gap_file=read_str(u)
  case('bcs_temp')
    read(u,*,err=20) bcs_temp
  case('bcs_coherence')
    read(u,*,err=20) bcs_coherence
  case('bcs_gap_scale')
    read(u,*,err=20) bcs_gap_scale
  case('rand_q0vertex')
    read(u,*,err=20) rand_q0vertex
  case('')
  case default
    call warning('read_input','unknown keyword "'//trim(block)//'" ignored')
  end select
end do
close(u)
return
20 continue
call errstop('read_input','error reading block "'//trim(block)//'" of input.in')
end subroutine

!======================================================================
! task 0: read the ELK output and initialise
!======================================================================
subroutine task_init
call read_elk_variables()
write(*,'("  VARIABLES.OUT read")')
call read_fermi()
call reconcile_input()
call read_eigenvalues()
call init_maps()
call checks()
call summary()
end subroutine

subroutine reconcile_input
character(128) msg
if (eta_in > 0.d0) then
  if (abs(eta_in-eta) > 1.d-12) then
    write(msg,'("eta from input.in (",G12.5,") differs from ELK swidth (",G12.5, &
     &"): the combination with ELK eps_ext is inconsistent")') eta_in,eta
    call warning('init',trim(msg))
  end if
  eta=eta_in
end if
! q = 0 direction and Drude parameters (defaults: the ELK values)
if ((q0mode < 0).or.(q0mode > 1)) call errstop('init','q0mode must be 0 or 1')
if (sqrt(sum(q0dir(:)**2)) < 1.d-8) call errstop('init','q0dir is zero')
q0dir(:)=q0dir(:)/sqrt(sum(q0dir(:)**2))
if (drude.and.(q0mode /= 1)) call errstop('init','drude requires q0mode = 1')
if (drude_gamma < 0.d0) drude_gamma=eta
if (drude_swidth <= 0.d0) drude_swidth=elk_swidth
if (drude_stype < 0) drude_stype=elk_stype
! Part 2
if (eta_rand <= 0.d0) eta_rand=eta
rand_eunit=lower(rand_eunit)
rand_eref=lower(rand_eref)
if ((trim(rand_eunit) /= 'ha').and.(trim(rand_eunit) /= 'ry')) call errstop('init', &
 'rand_eunit must be ha or ry')
if ((rand_pmin <= 0.d0).or.(rand_pmin > 1.d0)) call errstop('init','rand_pmin must be in (0,1]')
if ((rand_skin <= 0.d0).or.(rand_width < 0.d0)) call errstop('init', &
 'rand_skin must be > 0 and rand_width >= 0')
if (rand_npts < 1) call errstop('init','rand_npts must be >= 1')
if ((trim(rand_eref) /= 'ef').and.(trim(rand_eref) /= 'abs')) call errstop('init', &
 'rand_eref must be ef or abs')
if ((rand_split(1) < 1).or.(rand_split(2) < 1).or.(rand_split(2) > rand_split(1))) &
 call errstop('init','rand_split m j needs 1 <= j <= m')
if ((rand_q0vertex < -1).or.(rand_q0vertex > 1)) call errstop('init', &
 'rand_q0vertex must be -1 (auto), 0 (grid e_ij) or 1 (velocity-corrected)')
if (len_trim(rand_gap_file) > 0) then
  if (bcs_temp < 0.d0) call errstop('init','rand_gap_file given: set bcs_temp (K)')
  if ((bcs_coherence /= 1).and.(bcs_coherence /= 2)) call errstop('init', &
   'bcs_coherence must be 1 (case I, density) or 2 (case II)')
  if (abs(scissor) > 1.d-12) call errstop('init','the BCS kernel needs scissor = 0')
end if
if ((scissor_in /= 0.d0).and.(abs(scissor_in-scissor) > 1.d-12)) then
  call warning('init','scissor in input.in ignored: the scissor of the ELK run '// &
   '(VARIABLES.OUT) is used, consistently with the VZZ matrix elements')
end if
end subroutine

!----------------------------------------------------------------------
! rotg (index of S^T G)
!----------------------------------------------------------------------
subroutine init_maps
integer isym,ig,jg
integer rg(3)
allocate(rotg(nsymcrys,ngrf))
rotg(:,:)=0
do ig=1,ngrf
  do isym=1,nsymcrys
    rg(:)=matmul(ivg(:,ig),symlatspa(:,:,isym))
    do jg=1,ngrf
      if (all(ivg(:,jg) == rg(:))) then
        rotg(isym,ig)=jg
        exit
      end if
    end do
    if (rotg(isym,ig) == 0) call errstop('init_maps', &
     'G-vector set not closed under the crystal symmetries')
  end do
end do
end subroutine

!----------------------------------------------------------------------
! requirements of the ELK run (documentation, Section "Requirements")
!----------------------------------------------------------------------
subroutine checks
integer iq
real(8) d(3)
logical same
if (any(ngridq(:) /= ngridk(:))) call warning('checks', &
 'ngridq /= ngridk: Part 2 (random sampling) requires equal grids')
if (any(abs(vkloff(:)) > epslat)) call warning('checks', &
 'vkloff /= 0: Part 2 (random sampling) requires vkloff = 0')
same=(nkpt == nqpt)
if (same) then
  do iq=1,nqpt
    d(:)=vkl(:,iq)-vql(:,iq)
    if (sum(abs(d(:)-anint(d(:)))) > epslat) same=.false.
  end do
end if
if (.not.same) call warning('checks', &
 'irreducible k and q sets differ (reducek/reduceq?): Part 2 requires them equal')
if (abs(sum(wqpt(:))-1.d0) > 1.d-8) call errstop('checks','q-point weights do not sum to 1')
if (any(elkocc(:,:) > 2.d0+1.d-8)) call warning('checks','occupancies > 2')
end subroutine

subroutine summary
write(*,'("  lattice: omega =",F12.6," bohr^3, nsymcrys =",I3)') omega,nsymcrys
write(*,'("  k-grid ",3I4," (nkpt =",I5,", nkptnr =",I6,"),  q-grid ",3I4, &
 &" (nqpt =",I5,")")') ngridk,nkpt,nkptnr,ngridq,nqpt
write(*,'("  ngrf =",I4,"  states ",I4," ..",I4," (nstates =",I3,", nstsv =",I4,")")') &
 ngrf,nstminrf,nstmaxrf,nstates,nstsv
write(*,'("  frequencies: nw =",I5,", w =",F10.6," ..",F10.6," Ha, eta =",G12.5," Ha")') &
 nw,w(1),w(nw),eta
write(*,'("  E_F =",F14.10," Ha, scissor =",G12.5," Ha")') elkfermi,scissor
end subroutine

! next line of unit u as a string (list-directed input would stop at '/'):
! leading blanks and surrounding quotes removed
function read_str(u) result(r)
integer, intent(in) :: u
character(256) r
integer ios,n
read(u,'(A)',iostat=ios) r
if (ios /= 0) call errstop('read_input','error reading a string value')
r=adjustl(r)
n=len_trim(r)
if (n >= 2) then
  if (((r(1:1) == "'").and.(r(n:n) == "'")).or.((r(1:1) == '"').and.(r(n:n) == '"'))) &
   r=r(2:n-1)
end if
end function

! lower case copy of a string
function lower(str) result(r)
character(*), intent(in) :: str
character(len(str)) r
integer i,c
r=str
do i=1,len(str)
  c=iachar(str(i:i))
  if ((c >= 65).and.(c <= 90)) r(i:i)=achar(c+32)
end do
end function

end module
