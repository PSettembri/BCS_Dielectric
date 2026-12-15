!----------------------------------------------------------------------
! m_elkio: everything read from (or written in the format of) ELK files.
!
!   VARIABLES.OUT   lattice, symmetries, k/q sets, G-vectors, state window,
!                   frequencies, swidth, scissor      (read_elk_variables)
!   EFERMI.OUT      Fermi energy                       (read_fermi)
!   EVALSV.OUT, OCCSV.OUT (binary, full precision) or EIGVAL.OUT (10 digits)
!                                                      (read_eigenvalues)
!   VZZ/VZZ_<G>_<G'>.OUT                               (read_vzz)
!   eps files, blocks '# iq ...' + rows 'w re im [loss]' (read_epsfile,
!                                                       write_epsfile)
!----------------------------------------------------------------------
module m_elkio
use modmain
use m_utils
implicit none
private
public :: read_elk_variables, read_fermi, read_eigenvalues, read_eig_grid
public :: read_vzz, read_epsfile, write_epsfile, get_vzzq, get_epsext_q

! Fermi energy of VARIABLES.OUT (huge if absent)
real(8) :: efermi_vars=huge(1.d0)
! VARIABLES.OUT kept in memory
character(len=200), allocatable :: vl(:)
integer :: nvl=0

contains

!======================================================================
! VARIABLES.OUT parser. ELK writevars writes each variable as
!   <blank line> / name [n1 ...] / type nv / nv value lines
! (type 1 integer, 2 real, 3 complex, 4 string). ELK appends to the file
! on every run, so the LAST occurrence of a name is used.
!======================================================================
subroutine vars_load(fname)
character(*), intent(in) :: fname
character(len=200) line
integer u,ios,n
open(newunit=u,file=fname,status='old',action='read',iostat=ios)
if (ios /= 0) call errstop('vars_load','cannot open '//trim(fname)// &
 ' (set wrtvars = .true. in elk.in)')
n=0
do
  read(u,'(A)',iostat=ios) line
  if (ios /= 0) exit
  n=n+1
end do
rewind(u)
if (allocated(vl)) deallocate(vl)
allocate(vl(n))
do nvl=1,n
  read(u,'(A)') vl(nvl)
end do
nvl=n
close(u)
end subroutine

! index of the header line of the last occurrence of name (0 if absent)
integer function vars_find(name)
character(*), intent(in) :: name
character(len=200) s
integer i,j,ios,t,n
vars_find=0
do i=nvl-1,1,-1
  s=adjustl(vl(i))
  j=index(s,' ')
  if (s(1:j-1) /= name) cycle
  read(vl(i+1),*,iostat=ios) t,n
  if (ios == 0) then
    vars_find=i
    return
  end if
end do
end function

logical function vars_has(name)
character(*), intent(in) :: name
vars_has=(vars_find(name) > 0)
end function

! first value line and number of values of name; error if absent
subroutine vars_locate(name,nmin,i0,nv)
character(*), intent(in) :: name
integer, intent(in) :: nmin
integer, intent(out) :: i0,nv
integer i,t
character(128) msg
i=vars_find(name)
if (i == 0) call errstop('VARIABLES.OUT','variable "'//name//'" not found')
read(vl(i+1),*) t,nv
if (nv < nmin) then
  write(msg,'("variable ",A," has ",I0," values, ",I0," needed")') name,nv,nmin
  call errstop('VARIABLES.OUT',trim(msg))
end if
i0=i+2
end subroutine

integer function var_int(name)
character(*), intent(in) :: name
integer i0,nv
call vars_locate(name,1,i0,nv)
read(vl(i0),*) var_int
end function

real(8) function var_real(name)
character(*), intent(in) :: name
integer i0,nv
call vars_locate(name,1,i0,nv)
read(vl(i0),*) var_real
end function

! first n values of an array variable
function var_iarr(name,n) result(a)
character(*), intent(in) :: name
integer, intent(in) :: n
integer a(n),i0,nv,i
call vars_locate(name,n,i0,nv)
do i=1,n
  read(vl(i0+i-1),*) a(i)
end do
end function

function var_rarr(name,n) result(a)
character(*), intent(in) :: name
integer, intent(in) :: n
real(8) a(n)
integer i0,nv,i
call vars_locate(name,n,i0,nv)
do i=1,n
  read(vl(i0+i-1),*) a(i)
end do
end function

function var_zarr(name,n) result(a)
character(*), intent(in) :: name
integer, intent(in) :: n
complex(8) a(n)
real(8) x,y
integer i0,nv,i
call vars_locate(name,n,i0,nv)
do i=1,n
  read(vl(i0+i-1),*) x,y
  a(i)=cmplx(x,y,8)
end do
end function

!======================================================================
subroutine read_elk_variables
integer nsymlat,isym
integer, allocatable :: symlat(:,:,:),lspl(:),lspn(:)
complex(8), allocatable :: wrf(:)
call vars_load('VARIABLES.OUT')
! lattice
avec=reshape(var_rarr('avec',9),[3,3])
bvec=reshape(var_rarr('bvec',9),[3,3])
omega=var_real('omega')
omegabz=abs(bvec(1,1)*(bvec(2,2)*bvec(3,3)-bvec(3,2)*bvec(2,3)) &
           -bvec(1,2)*(bvec(2,1)*bvec(3,3)-bvec(3,1)*bvec(2,3)) &
           +bvec(1,3)*(bvec(2,1)*bvec(3,2)-bvec(3,1)*bvec(2,2)))
! crystal symmetries: spatial rotation of symmetry isym = symlat(:,:,lsplsymc(isym))
nsymcrys=var_int('nsymcrys')
nsymlat=var_int('nsymlat')
symlat=reshape(var_iarr('symlat',9*nsymlat),[3,3,nsymlat])
lspl=var_iarr('lsplsymc',nsymcrys)
lspn=var_iarr('lspnsymc',nsymcrys)
allocate(symlatspa(3,3,nsymcrys),symlatspin(3,3,nsymcrys))
do isym=1,nsymcrys
  symlatspa(:,:,isym)=symlat(:,:,lspl(isym))
  symlatspin(:,:,isym)=symlat(:,:,lspn(isym))
end do
vtlsymc=reshape(var_rarr('vtlsymc',3*nsymcrys),[3,nsymcrys])
! k-point set
ngridk=var_iarr('ngridk',3)
vkloff=var_rarr('vkloff',3)
nkpt=var_int('nkpt')
nkptnr=product(ngridk)
allocate(ivkik(0:ngridk(1)-1,0:ngridk(2)-1,0:ngridk(3)-1))
allocate(ivkiknr(0:ngridk(1)-1,0:ngridk(2)-1,0:ngridk(3)-1))
ivkik=reshape(var_iarr('ivkik',nkptnr),ngridk)
ivkiknr=reshape(var_iarr('ivkiknr',nkptnr),ngridk)
ivk=reshape(var_iarr('ivk',3*nkptnr),[3,nkptnr])
vkl=reshape(var_rarr('vkl',3*nkptnr),[3,nkptnr])
! q-point set
ngridq=var_iarr('ngridq',3)
nqpt=var_int('nqpt')
nqptnr=product(ngridq)
allocate(ivqiq(0:ngridq(1)-1,0:ngridq(2)-1,0:ngridq(3)-1))
allocate(ivqiqnr(0:ngridq(1)-1,0:ngridq(2)-1,0:ngridq(3)-1))
ivqiq=reshape(var_iarr('ivqiq',nqptnr),ngridq)
ivqiqnr=reshape(var_iarr('ivqiqnr',nqptnr),ngridq)
ivq=reshape(var_iarr('ivq',3*nqptnr),[3,nqptnr])
vql=reshape(var_rarr('vql',3*nqptnr),[3,nqptnr])
wqpt=var_rarr('wqpt',nqpt)
! G-vectors for response functions: the first ngrf of ELK's sorted list
gmaxrf=var_real('gmaxrf')
ngrf=var_int('ngrf')
ivg=reshape(var_iarr('ivg',3*ngrf),[3,ngrf])
! states
nstsv=var_int('nstsv')
if (.not.vars_has('nstminrf')) call errstop('read_elk_variables', &
 'nstminrf not in VARIABLES.OUT: run the modified ELK (task 181)')
nstminrf=var_int('nstminrf')
nstmaxrf=var_int('nstmaxrf')
if (nstminrf < 1) nstminrf=1
if (nstmaxrf == 0) nstmaxrf=nstsv
nstates=nstmaxrf-nstminrf+1
if (nstates < 1) call errstop('read_elk_variables','empty state window')
! frequencies: ELK wrf(iw) = w(iw) + i*swidth
nw=var_int('nwrf')
wrf=var_zarr('wrf',nw)
allocate(w(nw),wplt(nw))
w(:)=dble(wrf(:))
wplt(:)=w(:)*ha_ev
if (vars_has('swidth')) then
  eta=var_real('swidth')
else
  eta=aimag(wrf(1))
end if
elk_swidth=eta
elk_stype=0
if (vars_has('stype')) elk_stype=var_int('stype')
! occmax = 2 without spin polarisation (nspinor = 1), 1 otherwise (as ELK)
occmax=2.d0
if (vars_has('nspinor')) occmax=2.d0/dble(var_int('nspinor'))
! scissor used by ELK (applied to eigenvalues above E_F, as in ELK getevalsv)
scissor=0.d0
if (vars_has('scissor')) scissor=var_real('scissor')
! Fermi energy with 14 digits (EFERMI.OUT has 10)
if (vars_has('efermi')) efermi_vars=var_real('efermi')
deallocate(vl)
nvl=0
end subroutine

!======================================================================
subroutine read_fermi
integer u,ios
open(newunit=u,file='EFERMI.OUT',status='old',action='read',iostat=ios)
if (ios /= 0) call errstop('read_fermi','cannot open EFERMI.OUT')
read(u,*) elkfermi
close(u)
! the VARIABLES.OUT value is more precise; it must be the same Fermi energy
if (efermi_vars /= huge(1.d0)) then
  if (abs(efermi_vars-elkfermi) > 1.d-8) call errstop('read_fermi', &
   'efermi of VARIABLES.OUT and EFERMI.OUT differ (files from different runs?)')
  elkfermi=efermi_vars
end if
end subroutine

!======================================================================
! Eigenvalues and occupancies of the window states on the non-reduced set.
! Preferred source: binary EVALSV.OUT / OCCSV.OUT (ELK direct-access files,
! record = vkl(3) real8, nstsv int4, values(nstsv) real8, no markers),
! read as a byte stream so that any compiler can read them.
!======================================================================
subroutine read_eigenvalues
real(8), allocatable :: e(:,:),o(:,:)
integer ik,jk
allocate(e(nstsv,nkpt),o(nstsv,nkpt))
if (fexists('EVALSV.OUT').and.fexists('OCCSV.OUT')) then
  call read_svbin('EVALSV.OUT',e)
  call read_svbin('OCCSV.OUT',o)
  write(*,'("  eigenvalues: EVALSV.OUT, OCCSV.OUT (binary, full precision)")')
else
  call read_eigval_txt(e,o)
  call warning('read_eigenvalues','EVALSV.OUT/OCCSV.OUT not found, using '// &
   'EIGVAL.OUT (10 digits: ~1e-8 relative agreement with ELK)')
end if
! eigenvalues before the scissor (Part 2: band interpolation)
allocate(elkeig0(nstates,nkptnr))
do ik=1,nkptnr
  elkeig0(:,ik)=e(nstminrf:nstmaxrf,ivkik(ivk(1,ik),ivk(2,ik),ivk(3,ik)))
end do
! scissor as in ELK getevalsv: every state above E_F is shifted
if (abs(scissor) > 1.d-8) then
  where (e(:,:) > elkfermi) e(:,:)=e(:,:)+scissor
end if
! largest Fermi-surface weight of a state outside the window (Drude check)
fsout=0.d0
do jk=1,nkpt
  do ik=1,nstsv
    if ((ik >= nstminrf).and.(ik <= nstmaxrf)) cycle
    fsout=max(fsout,sdelta(drude_stype,(e(ik,jk)-elkfermi)/drude_swidth))
  end do
end do
allocate(elkeig(nstates,nkptnr),elkocc(nstates,nkptnr))
do ik=1,nkptnr
  jk=ivkik(ivk(1,ik),ivk(2,ik),ivk(3,ik))
  elkeig(:,ik)=e(nstminrf:nstmaxrf,jk)
  elkocc(:,ik)=o(nstminrf:nstmaxrf,jk)
end do
call check_multiplets(e)
end subroutine

!----------------------------------------------------------------------
! warn if the window splits a degenerate multiplet (a state just outside the
! window degenerate with the first or last window state at some k)
!----------------------------------------------------------------------
subroutine check_multiplets(e)
real(8), intent(in) :: e(nstsv,nkpt)
real(8), parameter :: tol=1.d-6
real(8) dlo,dhi
character(256) msg
dlo=huge(1.d0)
dhi=huge(1.d0)
if (nstminrf > 1) dlo=minval(abs(e(nstminrf,:)-e(nstminrf-1,:)))
if (nstmaxrf < nstsv) dhi=minval(abs(e(nstmaxrf+1,:)-e(nstmaxrf,:)))
if (dlo < tol) then
  write(msg,'("states ",I0," and ",I0," are degenerate (",ES9.2," Ha) at some k: the window ", &
   &"splits a multiplet (fine for eps on the grid; Part 2 replaces the window energies, so the ", &
   &"window should contain whole multiplets)")') nstminrf-1,nstminrf,dlo
  call warning('check_multiplets',trim(msg))
end if
if (dhi < tol) then
  write(msg,'("states ",I0," and ",I0," are degenerate (",ES9.2," Ha) at some k: the window ", &
   &"splits a multiplet (fine for eps on the grid; Part 2 replaces the window energies, so the ", &
   &"window should contain whole multiplets)")') nstmaxrf,nstmaxrf+1,dhi
  call warning('check_multiplets',trim(msg))
end if
end subroutine

!======================================================================
! Part 2 (eig_dir): eigenvalues of the window states on the full k-grid of another
! ELK run (a denser eigenvalue-only run of the same crystal) in directory dir:
! eg(ist,i1,i2,i3), ist = 1..nstates (ELK states nstminrf..nstmaxrf), relative to
! that run's Fermi energy, before any scissor
!======================================================================
subroutine read_eig_grid(dir,ng,eg)
character(*), intent(in) :: dir
integer, intent(out) :: ng(3)
real(8), allocatable, intent(out) :: eg(:,:,:,:)
integer nk,nst,i1,i2,i3,ik,u,ios,n,ntot
integer, allocatable :: ivkik_(:,:,:)
real(8) av(3,3),ef,v(3),off(3)
real(8), allocatable :: e(:,:),vkl_(:,:)
integer(8) rl,fsize
character(256) msg
call vars_load(trim(dir)//'/VARIABLES.OUT')
ng=var_iarr('ngridk',3)
ntot=ng(1)*ng(2)*ng(3)
av=reshape(var_rarr('avec',9),[3,3])
if (maxval(abs(av-avec)) > 1.d-8) call errstop('read_eig_grid', &
 trim(dir)//': lattice vectors differ from the main ELK run')
off=var_rarr('vkloff',3)
if (any(abs(off) > 1.d-8)) call errstop('read_eig_grid',trim(dir)//': vkloff must be 0')
nk=var_int('nkpt')
nst=var_int('nstsv')
if (nst < nstmaxrf) call errstop('read_eig_grid',trim(dir)//': nstsv < nstmaxrf')
allocate(ivkik_(0:ng(1)-1,0:ng(2)-1,0:ng(3)-1),vkl_(3,nk))
ivkik_=reshape(var_iarr('ivkik',ntot),ng)
vkl_=reshape(var_rarr('vkl',3*nk),[3,nk])
ef=huge(1.d0)
if (vars_has('efermi')) ef=var_real('efermi')
deallocate(vl)
nvl=0
if (ef == huge(1.d0)) then
  open(newunit=u,file=trim(dir)//'/EFERMI.OUT',status='old',action='read',iostat=ios)
  if (ios /= 0) call errstop('read_eig_grid','cannot open '//trim(dir)//'/EFERMI.OUT')
  read(u,*) ef
  close(u)
end if
! EVALSV.OUT: record = vkl(3) real8, nstsv int4, values(nstsv) real8
allocate(e(nst,nk))
rl=28+8*int(nst,8)
open(newunit=u,file=trim(dir)//'/EVALSV.OUT',access='stream',form='unformatted', &
 status='old',action='read',iostat=ios)
if (ios /= 0) call errstop('read_eig_grid','cannot open '//trim(dir)//'/EVALSV.OUT')
inquire(unit=u,size=fsize)
if (fsize /= rl*nk) call errstop('read_eig_grid',trim(dir)//'/EVALSV.OUT: wrong size')
do ik=1,nk
  read(u,pos=(ik-1)*rl+1) v,n,e(:,ik)
  if ((n /= nst).or.(sum(abs(v-vkl_(:,ik))) > 1.d-6)) call errstop('read_eig_grid', &
   trim(dir)//'/EVALSV.OUT does not match its VARIABLES.OUT')
end do
close(u)
allocate(eg(nstates,0:ng(1)-1,0:ng(2)-1,0:ng(3)-1))
do i3=0,ng(3)-1
  do i2=0,ng(2)-1
    do i1=0,ng(1)-1
      eg(:,i1,i2,i3)=e(nstminrf:nstmaxrf,ivkik_(i1,i2,i3))-ef
    end do
  end do
end do
write(msg,'(A,": ",I0,"x",I0,"x",I0," grid, E_F =",F14.10," Ha (main run:",F14.10,")")') &
 trim(dir),ng,ef,elkfermi
write(*,'("  eigenvalues for the interpolation: ",A)') trim(msg)
if (abs(ef-elkfermi) > 1.d-3) call warning('read_eig_grid', &
 'E_F of '//trim(dir)//' differs by more than 1 mHa from the main run (energies are '// &
 'taken relative to each run''s E_F)')
end subroutine

subroutine read_svbin(fname,a)
character(*), intent(in) :: fname
real(8), intent(out) :: a(nstsv,nkpt)
integer u,ik,n,ios
integer(8) rl,fsize
real(8) v(3)
character(256) msg
rl=28+8*int(nstsv,8)
open(newunit=u,file=fname,access='stream',form='unformatted',status='old', &
 action='read',iostat=ios)
if (ios /= 0) call errstop('read_svbin','cannot open '//fname)
inquire(unit=u,size=fsize)
if (fsize /= rl*nkpt) then
  write(msg,'(A," has ",I0," bytes, expected ",I0," (nkpt=",I0,", nstsv=",I0,")")') &
   fname,fsize,rl*nkpt,nkpt,nstsv
  call errstop('read_svbin',trim(msg))
end if
do ik=1,nkpt
  read(u,pos=(ik-1)*rl+1) v,n,a(:,ik)
  if ((n /= nstsv).or.(sum(abs(v(:)-vkl(:,ik))) > epslat)) then
    write(msg,'(A,": record ",I0," does not match the k-point set")') fname,ik
    call errstop('read_svbin',trim(msg))
  end if
end do
close(u)
end subroutine

subroutine read_eigval_txt(e,o)
real(8), intent(out) :: e(nstsv,nkpt),o(nstsv,nkpt)
character(256) line
integer u,ios,ik,ist,idum
open(newunit=u,file='EIGVAL.OUT',status='old',action='read',iostat=ios)
if (ios /= 0) call errstop('read_eigenvalues','no EVALSV.OUT/OCCSV.OUT nor EIGVAL.OUT')
do ik=1,nkpt
  do
    read(u,'(A)',iostat=ios) line
    if (ios /= 0) call errstop('read_eigenvalues','EIGVAL.OUT ended too early')
    if (index(line,'k-point') > 0) exit
  end do
  read(u,*)
  do ist=1,nstsv
    read(u,*) idum,e(ist,ik),o(ist,ik)
  end do
end do
close(u)
end subroutine

!======================================================================
! VZZ/VZZ_<G>_<G'>.OUT written by ELK_mod putvzz. The header and the q and
! k vectors of every block are checked against VARIABLES.OUT.
!======================================================================
subroutine read_vzz
integer ig,jg,iq,u
! binary files of the ELK 11.2.3 port: check the headers now, read the data per q-point
vzz_bin=fexists('VZZ/VZZQ_1.OUT')
if (vzz_bin) then
  do iq=1,nqpt
    call open_vzzq(iq,u)
    close(u)
  end do
  write(*,'("  VZZ/VZZQ_<iq>.OUT (binary): ",I0," q-point files checked, read one at a time")') nqpt
  return
end if
allocate(vzzkq(ngrf,ngrf,nstates,nstates,nqpt,nkptnr))
do ig=1,ngrf
  do jg=1,ngrf
    call read_vzz_file('VZZ/VZZ_'//trim(gname(ivg(:,ig)))//'_'// &
     trim(gname(ivg(:,jg)))//'.OUT',ig,jg)
  end do
end do
end subroutine

subroutine read_vzz_file(fname,ig,jg)
character(*), intent(in) :: fname
integer, intent(in) :: ig,jg
character(256) line,msg
integer u,ios,i,iq,ik,ist,jst,idum,nh(4)
real(8) v(3)
open(newunit=u,file=fname,status='old',action='read',iostat=ios)
if (ios /= 0) call errstop('read_vzz','cannot open '//fname)
! line 1: Number of G,G': n  Number of states: n  Number of q-points: n  ...
read(u,'(A)') line
call header_ints(line,nh,ios)
if (ios == 0) then
  if (any(nh /= [ngrf,nstates,nqpt,nkptnr])) then
    write(msg,'(A,": header (ngrf,nst,nq,nk) = ",4I6," expected ",4I6)') &
     fname,nh,ngrf,nstates,nqpt,nkptnr
    call errstop('read_vzz',trim(msg))
  end if
end if
do i=2,11
  read(u,*)
end do
do iq=1,nqpt
  read(u,*); read(u,*)
  read(u,*) v
  if (sum(abs(v-vql(:,iq))) > 1.d-6) call errstop('read_vzz', &
   fname//': q-point order differs from VARIABLES.OUT')
  do i=1,3
    read(u,*)
  end do
  do ik=1,nkptnr
    read(u,*); read(u,*)
    read(u,*) v
    if (sum(abs(v-vkl(:,ik))) > 1.d-6) call errstop('read_vzz', &
     fname//': k-point order differs from VARIABLES.OUT')
    do i=1,3
      read(u,*)
    end do
    do ist=1,nstates
      read(u,*)
      do jst=1,nstates
        read(u,*,iostat=ios) idum,vzzkq(ig,jg,ist,jst,iq,ik)
        if (ios /= 0) call errstop('read_vzz','read error in '//fname)
      end do
      read(u,*)
    end do
  end do
end do
close(u)
end subroutine

! open VZZ/VZZQ_<iq>.OUT and check the header; on return the unit is positioned at the data
subroutine open_vzzq(iq,u)
integer, intent(in) :: iq
integer, intent(out) :: u
integer h(6),ios,i
integer, allocatable :: idx(:),iv(:,:)
real(8) v(3)
real(8), allocatable :: vk(:,:)
character(256) fname,msg
write(fname,'("VZZ/VZZQ_",I0,".OUT")') iq
open(newunit=u,file=trim(fname),form='unformatted',access='stream',status='old', &
 action='read',iostat=ios)
if (ios /= 0) call errstop('read_vzz','cannot open '//trim(fname))
read(u) h
if (any(h /= [1,ngrf,nstates,nkptnr,iq,nqpt])) then
  write(msg,'(A,": header (version,ngrf,nst,nk,iq,nq) = ",6I6)') trim(fname),h
  call errstop('read_vzz',trim(msg))
end if
allocate(idx(nstates),iv(3,ngrf),vk(3,nkptnr))
read(u) idx
if (any(idx /= [(nstminrf+i-1,i=1,nstates)])) call errstop('read_vzz', &
 trim(fname)//': state window differs from VARIABLES.OUT')
read(u) v
if (sum(abs(v-vql(:,iq))) > 1.d-6) call errstop('read_vzz',trim(fname)//': q-point differs')
read(u) iv
if (any(iv /= ivg)) call errstop('read_vzz',trim(fname)//': G-vectors differ')
read(u) vk
if (maxval(abs(vk-vkl(:,1:nkptnr))) > 1.d-6) call errstop('read_vzz', &
 trim(fname)//': k-point order differs from VARIABLES.OUT')
end subroutine

! VZZ of one q-point: b(G,G',i,j,ik)
subroutine get_vzzq(iq,b)
integer, intent(in) :: iq
complex(8), intent(out) :: b(ngrf,ngrf,nstates,nstates,nkptnr)
integer u,ik
if (vzz_bin) then
  call open_vzzq(iq,u)
  read(u) b
  close(u)
else
  if (.not.allocated(vzzkq)) call errstop('get_vzzq','VZZ not read: add task 1')
  do ik=1,nkptnr
    b(:,:,:,:,ik)=vzzkq(:,:,:,:,iq,ik)
  end do
end if
end subroutine

! eps_ext of one q-point from ELK: binary EPSELK/EPSQ_<iq>_exp.OUT (ELK 11.2.3 port)
! or the text files EPSELK/EPS_<G>_<G'>_exp.OUT (elk-9.5.14_mod; all q are read at the
! first call and kept)
subroutine get_epsext_q(iq,e)
integer, intent(in) :: iq
complex(8), intent(out) :: e(ngrf,ngrf,nw)
integer u,h(5),ios,ig,jg
integer, allocatable :: iv(:,:)
real(8) v(3)
complex(8), allocatable :: wz(:)
complex(8), allocatable, save :: etxt(:,:,:,:)
character(256) fname,msg
write(fname,'("EPSELK/EPSQ_",I0,"_exp.OUT")') iq
if (fexists(trim(fname))) then
  open(newunit=u,file=trim(fname),form='unformatted',access='stream',status='old', &
   action='read',iostat=ios)
  read(u) h
  if (any(h /= [1,ngrf,nw,iq,nqpt])) then
    write(msg,'(A,": header (version,ngrf,nw,iq,nq) = ",5I6)') trim(fname),h
    call errstop('get_epsext_q',trim(msg))
  end if
  allocate(iv(3,ngrf),wz(nw))
  read(u) v
  if (sum(abs(v-vql(:,iq))) > 1.d-6) call errstop('get_epsext_q',trim(fname)//': q differs')
  read(u) iv
  if (any(iv /= ivg)) call errstop('get_epsext_q',trim(fname)//': G-vectors differ')
  read(u) wz
  if (maxval(abs(dble(wz)-w)) > 1.d-8) call errstop('get_epsext_q', &
   trim(fname)//': frequency grid differs from ELK wrf')
  read(u) e
  close(u)
  return
end if
if (.not.allocated(etxt)) then
  allocate(etxt(nw,nqpt,ngrf,ngrf))
  do ig=1,ngrf
    do jg=1,ngrf
      call read_epsfile('EPSELK/EPS_'//trim(gname(ivg(:,ig)))//'_'// &
       trim(gname(ivg(:,jg)))//'_exp.OUT',nqpt,1.d0,etxt(:,:,ig,jg))
    end do
  end do
end if
do ig=1,ngrf
  do jg=1,ngrf
    e(ig,jg,:)=etxt(:,iq,ig,jg)
  end do
end do
end subroutine

! extract the integers that follow each ':' in a line
subroutine header_ints(line,n,ios)
character(*), intent(in) :: line
integer, intent(out) :: n(4),ios
integer i,p,q
p=0
ios=0
do i=1,4
  q=index(line(p+1:),':')
  if (q == 0) then
    ios=1
    return
  end if
  p=p+q
  read(line(p+1:),*,iostat=ios) n(i)
  if (ios /= 0) return
end do
end subroutine

!======================================================================
! eps files: for each q a header line starting with '#', nw rows
! 'w re im [...]' and a blank line. wfac converts the file w to Hartree
! (1 for ELK files, 1/ha_ev for BCSDiel files); the grid is checked.
!======================================================================
subroutine read_epsfile(fname,nq,wfac,eps)
character(*), intent(in) :: fname
integer, intent(in) :: nq
real(8), intent(in) :: wfac
complex(8), intent(out) :: eps(nw,nq)
character(256) line
integer u,ios,iq,iw
real(8) x,re,im
open(newunit=u,file=fname,status='old',action='read',iostat=ios)
if (ios /= 0) call errstop('read_epsfile','cannot open '//fname)
iq=0
iw=0
do
  read(u,'(A)',iostat=ios) line
  if (ios /= 0) exit
  if (len_trim(line) == 0) cycle
  if (index(adjustl(line),'#') == 1) then
    if ((iq > 0).and.(iw /= nw)) call errstop('read_epsfile', &
     trim(fname)//': wrong number of frequencies in a block')
    iq=iq+1
    iw=0
    if (iq > nq) call errstop('read_epsfile',trim(fname)//': too many q blocks')
    cycle
  end if
  iw=iw+1
  if (iw > nw) call errstop('read_epsfile',trim(fname)//': too many frequencies')
  read(line,*) x,re,im
  if (abs(x*wfac-w(iw)) > 1.d-8*max(1.d0,abs(w(iw)))) call errstop('read_epsfile', &
   trim(fname)//': frequency grid differs from ELK wrf')
  eps(iw,iq)=cmplx(re,im,8)
end do
close(u)
if ((iq /= nq).or.(iw /= nw)) call errstop('read_epsfile',trim(fname)//': incomplete file')
end subroutine

! write eps(nw,nq) on the irreducible q-points: w [eV], Re, Im, loss
subroutine write_epsfile(fname,nq,eps)
character(*), intent(in) :: fname
integer, intent(in) :: nq
complex(8), intent(in) :: eps(:,:)      ! (nw,nq)
integer u,iq,iw
open(newunit=u,file=fname,action='write',status='replace')
do iq=1,nq
  write(u,*) '#',iq,vql(:,iq)
  do iw=1,nw
    write(u,*) wplt(iw),dble(eps(iw,iq)),aimag(eps(iw,iq)), &
     aimag(eps(iw,iq))/abs(eps(iw,iq))**2
  end do
  write(u,*)
end do
close(u)
end subroutine

end module
