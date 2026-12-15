
! Copyright (C) 2023 J. K. Dewhurst and S. Sharma.
! This file is distributed under the terms of the GNU General Public License.
! See the file COPYING for license details.

pure complex(8) function zcfmtinp(nr,nri,wr,cfmt1,cfmt2)
use modmain
implicit none
! arguments
integer, intent(in) :: nr,nri
real(8), intent(in) :: wr(nr)
complex(4), intent(in) :: cfmt1(*),cfmt2(*)
! local variables
integer ir,i
! compute the dot-products for each radial point and integrate over r
zcfmtinp=0.d0
i=1
if (lmaxi == 1) then
  do ir=1,nri
    zcfmtinp=zcfmtinp+wr(ir) &
     *(conjg(cfmt1(i))*cfmt2(i) &
      +conjg(cfmt1(i+1))*cfmt2(i+1) &
      +conjg(cfmt1(i+2))*cfmt2(i+2) &
      +conjg(cfmt1(i+3))*cfmt2(i+3))
    i=i+4
  end do
else
  do ir=1,nri
    zcfmtinp=zcfmtinp+wr(ir)*dot_product(cfmt1(i:i+lmmaxi-1), &
     cfmt2(i:i+lmmaxi-1))
    i=i+lmmaxi
  end do
end if
do ir=nri+1,nr
  zcfmtinp=zcfmtinp+wr(ir)*dot_product(cfmt1(i:i+lmmaxo-1),cfmt2(i:i+lmmaxo-1))
  i=i+lmmaxo
end do
end function

