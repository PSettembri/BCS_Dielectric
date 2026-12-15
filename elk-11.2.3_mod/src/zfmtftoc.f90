
! Copyright (C) 2016 J. K. Dewhurst, S. Sharma and E. K. U. Gross.
! This file is distributed under the terms of the GNU General Public License.
! See the file COPYING for license details.

pure subroutine zfmtftoc(nrc,nrci,zfmt,zfcmt)
use modmain
implicit none
! arguments
integer, intent(in) :: nrc,nrci
complex(8), intent(in) :: zfmt(*)
complex(8), intent(out) :: zfcmt(*)
! local variables
integer irc,i,j,k
i=1
j=1
k=lmmaxi*lradstp
do irc=1,nrci
  zfcmt(i:i+lmmaxi-1)=zfmt(j:j+lmmaxi-1)
  i=i+lmmaxi
  j=j+k
end do
j=j+(lradstp-1)*(lmmaxo-lmmaxi)
k=lmmaxo*lradstp
do irc=nrci+1,nrc
  zfcmt(i:i+lmmaxo-1)=zfmt(j:j+lmmaxo-1)
  i=i+lmmaxo
  j=j+k
end do
end subroutine

