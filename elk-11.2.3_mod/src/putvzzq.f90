
! Copyright (C) 2026 BCSDiel modification. This file is distributed under the terms of
! the GNU General Public License. See the file COPYING for license details.

! BCSDiel modification (task 181, write_vzz): writes VZZQ_<iq>.OUT, binary (stream,
! native byte order), for one irreducible q-point:
!   integer(4)  version (= 1), ngrf, nstates, nkptnr, iq, nqpt
!   integer(4)  idx(nstates)            ELK indices of the window states
!   real(8)     vql(3)                  q (lattice coordinates)
!   integer(4)  ivg(3,ngrf)             G-vectors (integer coordinates)
!   real(8)     vkl(3,nkptnr)           k-points (lattice coordinates, non-reduced order)
!   complex(8)  vzz(ngrf,ngrf,nstates,nstates,nkptnr)
!               = v^1/2(q+G) rho_ij(k,q+G) rho_ij(k,q+G')* v^1/2(q+G')
! It replaces the text files VZZ_<G>_<G'>.OUT of elk-9.5.14_mod (5x smaller, full
! precision, no ambiguity in the file names, one q-point in memory).
subroutine putvzzq(iq,nstates,idx,vzzq)
use modmain
implicit none
! arguments
integer, intent(in) :: iq,nstates,idx(nstates)
complex(8), intent(in) :: vzzq(ngrf,ngrf,nstates,nstates,nkptnr)
! local variables
integer u
character(64) fname
write(fname,'("VZZQ_",I0,".OUT")') iq
open(newunit=u,file=trim(fname),form='UNFORMATTED',access='STREAM', &
 status='REPLACE',action='WRITE')
write(u) 1,ngrf,nstates,nkptnr,iq,nqpt
write(u) idx(1:nstates)
write(u) vql(1:3,iq)
write(u) ivg(1:3,1:ngrf)
write(u) vkl(1:3,1:nkptnr)
write(u) vzzq
close(u)
end subroutine
