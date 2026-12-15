
! Copyright (C) 2025 Wenhan Chen, J. K. Dewhurst and S. Sharma.
! This file is distributed under the terms of the GNU General Public License.
! See the file COPYING for license details.

subroutine writemomqu
use modmain
use modulr
implicit none
! local variables
integer idm,is,ia,ias,iq,ifq
open(50,file='MOMENTQU.OUT',form='FORMATTED')
do ifq=1,nfqrz
  iq=iqrzf(ifq)
  write(50,*)
  write(50,'("Q-point number : ",I6)') iq
  write(50,'("Q-point (lattice coordinates) :")')
  write(50,'(3G18.10)') vql(:,iq)
  write(50,'("Q-point (Cartesian coordinates) :")')
  write(50,'(3G18.10)') vqc(:,iq)
  write(50,'("Moments (complex):")')
  write(50,'(" interstitial :")')
  do idm=1,ndmag
    write(50,'(2G18.10)') momirqu(idm,ifq)
  end do
  write(50,'(" muffin-tins")')
  do is=1,nspecies
    write(50,'("  species : ",I0," (",A,")")') is,trim(spsymb(is))
    do ia=1,natoms(is)
      ias=idxas(ia,is)
      write(50,'("   atom ",I0," :")') ia
      do idm=1,ndmag
        write(50,'(2G18.10)') mommtqu(idm,ias,ifq)
      end do
    end do
  end do
  write(50,'(" total moment :")')
  do idm=1,ndmag
    write(50,'(2G18.10)') momtotqu(idm,ifq)
  end do
end do
close(50)
end subroutine

