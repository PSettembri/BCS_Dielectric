
! Copyright (C) 2026 BCSDiel modification. This file is distributed under the terms of
! the GNU General Public License. See the file COPYING for license details.

! BCSDiel modification (task 181, write_eps): writes EPSQ0_exp.OUT, eps_ext at q = 0 in
! the tensor form of genvchi0 with t3hw = .true. (task 320):
!   head(a,b)  = delta_ab - v^1/2 chi0_ext v^1/2 (3 x 3, Cartesian a,b)
!   wu(a,G)    = -v^1/2 chi0_ext v^1/2 (row a, column G), G = 1..ngrf (G = 1 unused, 0)
!   wl(G,a)    = -v^1/2 chi0_ext v^1/2 (row G, column a)
! For a direction q^ the scalar head is q^.head.q^ and the wings are q^.wu, wl.q^.
! Layout: 2 header lines; for each frequency a line 'iw w', then 3 lines of the head
! (Re/Im of b = 1..3), ngrf lines wu(1:3,G), ngrf lines wl(G,1:3).
subroutine putepsq0(vchi0h,vchi0wu,vchi0wl)
use modmain
implicit none
! arguments
complex(8), intent(in) :: vchi0h(3,3,nwrf),vchi0wu(3,ngrf,nwrf)
complex(8), intent(in) :: vchi0wl(ngrf,3,nwrf)
! local variables
integer iw,ig,i
complex(8) h(3,3)
open(50,file='EPSQ0_exp.OUT',form='FORMATTED',action='WRITE')
write(50,'("# q = 0 eps_ext: 3 x 3 head, wings wu(1:3,G), wl(G,1:3); ngrf nwrf below")')
write(50,'(2I8)') ngrf,nwrf
do iw=1,nwrf
  write(50,'(I8,G26.17)') iw,dble(wrf(iw))
  h(:,:)=-vchi0h(:,:,iw)
  do i=1,3
    h(i,i)=h(i,i)+1.d0
  end do
  do i=1,3
    write(50,'(6G26.17)') h(i,1:3)
  end do
  do ig=1,ngrf
    write(50,'(6G26.17)') -vchi0wu(1:3,ig,iw)
  end do
  do ig=1,ngrf
    write(50,'(6G26.17)') -vchi0wl(ig,1:3,iw)
  end do
end do
close(50)
end subroutine
