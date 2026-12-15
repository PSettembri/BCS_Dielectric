
! Copyright (C) 2022 J. K. Dewhurst and S. Sharma.
! This file is distributed under the terms of the GNU General Public License.
! See the file COPYING for license details.

pure subroutine cfcmtwr(nr,nri,wr,cfmt)
use modmain
implicit none
! arguments
integer, intent(in) :: nr,nri
real(8), intent(in) :: wr(nr)
complex(4), intent(inout) :: cfmt(*)
! local variables
integer ir,i
real(8) t1
i=1
if (lmaxi == 1) then
  do ir=1,nri
    cfmt(i:i+3)=(pi*wr(ir))*cfmt(i:i+3)
    i=i+4
  end do
else
  t1=fourpi/dble(lmmaxi)
  do ir=1,nri
    cfmt(i:i+lmmaxi-1)=(t1*wr(ir))*cfmt(i:i+lmmaxi-1)
    i=i+lmmaxi
  end do
end if
t1=fourpi/dble(lmmaxo)
do ir=nri+1,nr
  cfmt(i:i+lmmaxo-1)=(t1*wr(ir))*cfmt(i:i+lmmaxo-1)
  i=i+lmmaxo
end do
end subroutine

