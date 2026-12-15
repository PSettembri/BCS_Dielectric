
! Copyright (C) 2009 J. K. Dewhurst, S. Sharma and E. K. U. Gross
! This file is distributed under the terms of the GNU Lesser General Public
! License. See the file COPYING for license details.

subroutine genbs
use modmain
use modomp
implicit none
! local variables
integer idm,jdm,is,ia,ias
integer nrc,nrci,npc,nthd
real(8) cb,t1
! coupling constant of the external field (gₑ/4c)
cb=gfacte/(4.d0*solsc)
!------------------------------------!
!     muffin-tin Kohn-Sham field     !
!------------------------------------!
call holdthd(natmtot+ndmag,nthd)
!$OMP PARALLEL DEFAULT(SHARED) &
!$OMP PRIVATE(ias,is,ia,nrc,nrci) &
!$OMP PRIVATE(npc,idm,jdm,t1) &
!$OMP NUM_THREADS(nthd)
!$OMP DO SCHEDULE(DYNAMIC)
do ias=1,natmtot
  is=idxis(ias)
  ia=idxia(ias)
  nrc=nrcmt(is)
  nrci=nrcmti(is)
  npc=npcmt(is)
! exchange-correlation magnetic field in spherical coordinates
  do idm=1,ndmag
    call rfmtftoc(nrc,nrci,bxcmt(:,ias,idm),bsmt(:,ias,idm))
    call rbshtip(nrc,nrci,bsmt(:,ias,idm))
  end do
! add the external magnetic field
  do idm=1,ndmag
    jdm=merge(idm,3,ncmag)
    t1=cb*(bfcmt(jdm,ia,is)+bfieldc(jdm))
    bsmt(1:npc,ias,idm)=bsmt(1:npc,ias,idm)+t1
  end do
end do
!$OMP END DO NOWAIT
!-----------------------------------------------!
!     interstitial Kohn-Sham magnetic field     !
!-----------------------------------------------!
!$OMP DO SCHEDULE(DYNAMIC)
do idm=1,ndmag
  jdm=merge(idm,3,ncmag)
  t1=cb*bfieldc(jdm)
  bsir(1:ngtot,idm)=bxcir(1:ngtot,idm)+t1
end do
!$OMP END DO
!$OMP END PARALLEL
call freethd(nthd)
! add the magnetic dipole field if required
if (tbdip) call bdipole
! multiply interstitial part by characteristic function and store on coarse grid
do idm=1,ndmag
  call rfirftoc(bsir(:,idm),bsirc(:,idm))
end do
end subroutine

