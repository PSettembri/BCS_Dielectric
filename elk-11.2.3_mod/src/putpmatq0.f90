
! Copyright (C) 2026 BCSDiel modification. This file is distributed under the terms of
! the GNU General Public License. See the file COPYING for license details.

! BCSDiel modification (task 181, write_vzz): writes PMATQ0.OUT, the q = 0 data from
! which BCSDiel builds the 3 x 3 head, the Cartesian wings and the Drude term of the
! window pairs (same formulas as genvchi0 with t3hw = .true., i.e. task 320):
!   p_ij(1:3)  momentum matrix elements as returned by getpmat (NOT divided by Omega)
!   s_ij(G)    = v^1/2(G) rho_ij(G), the factors of the VZZ body at q = 0
! for all window pairs (i,j) including i = j, all non-reduced k-points. Layout:
!   2 header lines; then for each k: 'ik vkl(1:3)', and for each pair (i,j):
!   'i j' (ELK state indices), one line with Re/Im p(1:3), ngrf lines Re/Im s(G).
subroutine putpmatq0(nstates,idx,pq0,sq0)
use modmain
implicit none
! arguments
integer, intent(in) :: nstates,idx(nstates)
complex(8), intent(in) :: pq0(3,nstates,nstates,nkptnr)
complex(8), intent(in) :: sq0(ngrf,nstates,nstates,nkptnr)
! local variables
integer ik,ist,jst,ig
open(50,file='PMATQ0.OUT',form='FORMATTED',action='WRITE')
write(50,'("# q = 0: p_ij(1:3) raw (getpmat) and s_ij(G) = v^1/2(G) rho_ij(G); &
 &nstates nkptnr ngrf omega below")')
write(50,'(3I8,G26.17)') nstates,nkptnr,ngrf,omega
do ik=1,nkptnr
  write(50,'(I8,3G26.17)') ik,vkl(:,ik)
  do ist=1,nstates
    do jst=1,nstates
      write(50,'(2I8)') idx(ist),idx(jst)
      write(50,'(6G26.17)') pq0(1:3,ist,jst,ik)
      do ig=1,ngrf
        write(50,'(2G26.17)') sq0(ig,ist,jst,ik)
      end do
    end do
  end do
end do
close(50)
end subroutine
