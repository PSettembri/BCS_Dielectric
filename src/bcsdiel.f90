!----------------------------------------------------------------------
! BCSDiel: RPA dielectric function from the output of the modified ELK.
!
! Part 1 (grid, tasks 0-10)   : modules m_setup, m_elkio, m_response,
!                               m_histogram (validated against ELK)
! Part 2 (random, tasks 11-19): sampling.f90, eps_rand.f90 (in development)
!----------------------------------------------------------------------
program bcsdiel
use modmain
use m_utils, only: errstop
use m_setup, only: read_input, task_init
use m_elkio, only: read_vzz
use m_q0, only: read_pmatq0
use m_response
implicit none
integer(8) c0,c1,crate
character(64) msg

write(*,'(" ### BCSDiel start ###")')
call cpu_time(tstart)
call system_clock(c0,crate)
call read_input()

do itask=1,ntasks
  task=tasks(itask)
  write(*,*)
  write(*,'(" ### task ",I3," ###")') task
  if ((task /= 0).and.(.not.allocated(w))) call errstop('bcsdiel', &
   'task 0 (read ELK output) must be the first task')
  select case(task)
! ------------------------------------------------ Part 1: ELK grid
  case(0)
    call task_init()
  case(1)
    call read_vzz()
    if (.not.vzz_bin) write(*,'("  VZZ/VZZ_*.OUT read (text)")')
    if (q0mode == 1) call read_pmatq0()
  case(2)
    call task_eps00_gamma()
    write(*,'("  eps00_Gamma.dat written")')
  case(3)
    call task_eps00_q()
    write(*,'("  eps00_q.dat written")')
  case(4,5)
    call task_eps_gg(task == 4)
    if (task == 4) write(*,'("  EPS/eps_gg_*.dat written")')
  case(6)
    call task_eps_gg_file()
  case(7,8)
    call task_eps_gg1(task == 7)
    if (task == 7) write(*,'("  EPS/eps_gg1_*.dat written")')
  case(9)
    call task_eps_gg1_file()
  case(10)
    call task_combine()
! ------------------------------------------------ Part 2: random k-points
  case(11)
    call montecarlo
    write(*,'("  kp_random.dat written")')
  case(12)
    call read_rand
    write(*,'("  kp_random.dat read")')
  case(13,14)
    call eps_gg_rand
  case(15)
    call eps_gg_file_rand
  case(16,17)
    call eps_gg1_rand
  case(18)
    call grid
    call eps_gg1_file_rand
  case(19)
    call combine_rand
  case default
    write(msg,'("task not defined : ",I0)') task
    call errstop('bcsdiel',trim(msg))
  end select
end do

call cpu_time(tend)
call system_clock(c1)
write(*,*)
write(*,'(" CPU time ",F12.3," s,  wall time ",F12.3," s")') tend-tstart, &
 dble(c1-c0)/dble(crate)
write(*,'(" ### BCSDiel end ###")')
end program
