
! Copyright (C) 2026 BCSDiel modification. This file is distributed under the terms of
! the GNU General Public License. See the file COPYING for license details.

! BCSDiel modification (task 181, write_eps): writes EPSQ_<iq>_exp.OUT, binary (stream,
! native byte order), eps_ext(G,G',w) for one irreducible q-point:
!   integer(4)  version (= 1), ngrf, nwrf, iq, nqpt
!   real(8)     vql(3)
!   integer(4)  ivg(3,ngrf)
!   complex(8)  wrf(nwrf)               w + i swidth (Ha)
!   complex(8)  eps(ngrf,ngrf,nwrf)
! It replaces the text files EPS_<G>_<G'>_exp.OUT of elk-9.5.14_mod.
subroutine putepsq(iq,eps)
use modmain
implicit none
! arguments
integer, intent(in) :: iq
complex(8), intent(in) :: eps(ngrf,ngrf,nwrf)
! local variables
integer u
character(64) fname
write(fname,'("EPSQ_",I0,"_exp.OUT")') iq
open(newunit=u,file=trim(fname),form='UNFORMATTED',access='STREAM', &
 status='REPLACE',action='WRITE')
write(u) 1,ngrf,nwrf,iq,nqpt
write(u) vql(1:3,iq)
write(u) ivg(1:3,1:ngrf)
write(u) wrf(1:nwrf)
write(u) eps
close(u)
end subroutine
