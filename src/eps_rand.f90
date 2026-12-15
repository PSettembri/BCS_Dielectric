!----------------------------------------------------------------------
! eps_rand.f90: tasks 13-19 - eps on the dense q grid from random points
! Part 2 (random k-points). Merged from the former single-routine files
! (eps_gg_rand.f90, eps_gg_file_rand.f90, eps_gg1_rand.f90, eps_gg1_file_rand.f90, combine_rand.f90, interpolation.f90, symmetrization.f90, istogram_rand.f90) WITHOUT changes of logic: the known issues are listed
! in doc/BCSDiel_documentation.tex (P2-x) and are addressed in phase 3.
!----------------------------------------------------------------------

!==================================================== from eps_gg_rand.f90
        subroutine eps_gg_rand
        use modmain
        use modrand
        implicit none
        !local variables
        integer iw,iq,ik,ist,jst,ig
        integer taskwrite,gloop
        real (8) ei,ej,eij,t1
        !real (8) vkql(3),vqpl(3)
        complex (8) etasm,t2
        complex (8) a(ngrf,nw,qgr%nfinqpt)
        character(256) fname
        real (8) occi,occj,qrand(3),wk,wk1
        integer iqdens,iq1,iq2,iq3,irand,jrand
       
        etasm=complex(0,eta)
        taskwrite=13

        qgr%eps(:,:)=0.0d0
        a(:,:,:)=0.0d0

        do irand=1,el%nktot
            if (mod(irand,2000) == 0) then
                write(*,*)'Step',irand,'out of',el%nktot
            end if

            ei  = el%energy(irand)
            ist = el%istrand(irand)
            occi= el%kocc(irand)

            do jrand=1,el%nktot
                            
                    jst=el%istrand(jrand)
                    iq=el%ikmap(irand,jrand,1)
                    ik=el%ikmap(irand,jrand,2)

                    ! qrand = k'rand-krand
                    qrand(:) = el%k(jrand,:)-el%k(irand,:)

                    iq1=modulo(nint(qrand(1)*qgr%nfinq(1)),qgr%nfinq(1))
                    iq2=modulo(nint(qrand(2)*qgr%nfinq(2)),qgr%nfinq(2))
                    iq3=modulo(nint(qrand(3)*qgr%nfinq(3)),qgr%nfinq(3))

                    iqdens=qgr%ivfinqiq(iq1,iq2,iq3)

                    ! energy difference
                    ej = el%energy(jrand)
                    eij = ei-ej
                    occj = el%kocc(jrand)
                    wk = el%weight(irand)
                    wk1 = el%weight(jrand)

                    t1=omega*(occi-occj)*(wk*wk1)

                    if (abs(t1) < 1.d-8) cycle

                    do gloop=1,ngrf
                        
                      ig = el%igmap(irand,jrand,gloop)

                        do iw=1,nw
                          
                        t2=t1/(w(iw)+(eij)+etasm)
        a(gloop,iw,iqdens) = a(gloop,iw,iqdens)+ & 
                               & t2*vzzkq(ig,ig,ist,jst,iq,ik)

                        ! end loop over iw
                          end do 
                ! end loop over gloop           
                end do 
        ! end loop over jrand
          end do 
        ! end loop over irand
          end do 

        a(:,:,:)=1.d0-a(:,:,:)

        if (task.eq.taskwrite) then

        do ig=1,ngrf

        qgr%eps(:,:) = a(ig,:,:)

        write(fname,'("EPS/eps_gg_",3I0,"_",3I0,"_rand.dat")') &
          &  ivg(:,ig),ivg(:,ig)
        open(50,file=trim(fname))
          do iqdens=1,qgr%nfinqpt
                write(50,*)'#',iqdens,qgr%vfinql(:,iqdens) 
                do iw=1,nw
                   write(50,*)wplt(iw),dble(qgr%eps(iw,iqdens)), &
                               & aimag(qgr%eps(iw,iqdens))   
                end do
           write(50,*)
           end do 
         close(50)
         end do 

         end if 

         qgr%totaleps(:,:,:)= a(:,:,:)

         !call symmetrization

         invers=.false.
         !call istogram_rand

        end subroutine

!==================================================== from eps_gg_file_rand.f90
        subroutine eps_gg_file_rand
        use modmain
        use modrand
        implicit none
        !local variables
        integer iw,iq,ig
        real (8) xxx,yyy,skip
        complex (8) a(ngrf,nw,qgr%nfinqpt)
        complex (8) epsrand(nw,qgr%nfinqpt)
        character(256) fname
       
        do ig=1,ngrf

        write(fname,'("EPS/eps_gg_",3I0,"_",3I0,"_rand.dat")') & 
          &  ivg(:,ig),ivg(:,ig)
        open(50,file=trim(fname))

        epsrand(:,:)=(1.d0,0.d0)
        do iq=1,qgr%nfinqpt
         read(50,*)
         do iw=1,nw
         read(50,*)skip,xxx,yyy
         epsrand(iw,iq)=complex(xxx,yyy)
         end do
         read(50,*)
       end do
       close(50)

        a(ig,:,:)=epsrand(:,:)

        ! end loop over ig
       end do
                
       qgr%totaleps(:,:,:)= a(:,:,:)

      ! call symmetrization

       invers=.false.
       call istogram_rand

       end subroutine

!==================================================== from eps_gg1_rand.f90
        subroutine eps_gg1_rand
        use modmain
        use m_utils, only: inv_lfe
        use modrand
        implicit none
        !local variables
        integer iw,iq,ik,ist,jst,ig,jg
        integer taskwrite,gloop,g1loop
        real (8) ei,ej,eij,t1
        !real (8) vkql(3),vqpl(3)
        complex (8) etasm,t2
        real (8) totalloss
        complex (8) a(ngrf,ngrf,nw,qgr%nfinqpt)
        character(256) fname
        real (8) occi,occj,qrand(3),wk,wk1
        integer iqdens,iq1,iq2,iq3,irand,jrand
       
        etasm=complex(0,eta)
        taskwrite=16

        qgr%eps(:,:)=0.0d0
        a(:,:,:,:)=0.0d0

        do irand=1,el%nktot
              
            ei  = el%energy(irand)
            ist = el%istrand(irand)
            occi= el%kocc(irand)

            do jrand=1,el%nktot
                            
                    jst=el%istrand(jrand)
                    iq=el%ikmap(irand,jrand,1)
                    ik=el%ikmap(irand,jrand,2)

                    ! qrand = k'rand-krand
                    qrand(:) = el%k(jrand,:)-el%k(irand,:)

                    iq1=modulo(nint(qrand(1)*qgr%nfinq(1)),qgr%nfinq(1))
                    iq2=modulo(nint(qrand(2)*qgr%nfinq(2)),qgr%nfinq(2))
                    iq3=modulo(nint(qrand(3)*qgr%nfinq(3)),qgr%nfinq(3))

                    iqdens=qgr%ivfinqiq(iq1,iq2,iq3)

                    ! energy difference
                    ej = el%energy(jrand)
                    eij = ei-ej
                    occj = el%kocc(jrand)
                    wk = el%weight(irand)
                    wk1 = el%weight(jrand)

                    t1=omega*(occi-occj)*(wk*wk1)

                    if (abs(t1) < 1.d-8) cycle

                    do gloop=1,ngrf
                        
                      ig = el%igmap(irand,jrand,gloop)

                      do g1loop=1,ngrf

                        jg = el%igmap(irand,jrand,g1loop)

                        do iw=1,nw
                          
                        t2=t1/(w(iw)+(eij)+etasm)
        a(gloop,g1loop,iw,iqdens) = a(gloop,g1loop,iw,iqdens)+ & 
                               & t2*vzzkq(ig,jg,ist,jst,iq,ik)

                        ! end loop over iw
                          end do 
                ! end loop over g1loop
                  end do 
                ! end loop over gloop           
                end do 
        ! end loop over jrand
          end do 
        ! end loop over irand
          end do 

        a(:,:,:,:)=-a(:,:,:,:)
        do ig=1,ngrf
          a(ig,ig,:,:)=1.d0+a(ig,ig,:,:)
        end do 

        if (task.eq.taskwrite) then

        do ig=1,ngrf
        do jg=1,ngrf

        qgr%eps(:,:) = a(ig,jg,:,:)

        write(fname,'("EPS/eps_gg1_",3I0,"_",3I0,"_rand.dat")') &
          &  ivg(:,ig),ivg(:,jg)
        open(50,file=trim(fname))
          do iqdens=1,qgr%nfinqpt
                write(50,*)'#',iqdens,qgr%vfinql(:,iqdens) 
                do iw=1,nw
                   write(50,*)wplt(iw),dble(qgr%eps(iw,iqdens)), &
                               & aimag(qgr%eps(iw,iqdens))   
                end do
           write(50,*)
           end do 
         close(50)
         end do 
         end do 

         end if 

        if (.not.combination) then
          !inversion of a 
        
          do iq=1,qgr%nfinqpt
          do iw=1,nw
             call inv_lfe(ngrf,a(:,:,iw,iq)) 
          end do 
          end do 

          ! for the istogram of the loss function
          ! we use epsgg=1/(epsgg^-1) to include LFEs
       
          do ig=1,ngrf

          qgr%totaleps(ig,:,:)= 1.d0/(a(ig,ig,:,:))
         
          end do 

          open(unit=50,file='epsgg_frominverse.dat',status='unknown')
          do ig=1,ngrf
          do iq=1,qgr%nfinqpt
          do iw=1,nw  

          totalloss=aimag(qgr%totaleps(ig,iw,iq))/&
                &(zabs(qgr%totaleps(ig,iw,iq))**2)

          write(50,*)wplt(iw),dble(qgr%totaleps(ig,iw,iq)), & 
                 & aimag(qgr%totaleps(ig,iw,iq)),totalloss
          end do 
                  write(50,*)
          end do
                  write(50,*)
          end do 
          close(50)

          call symmetrization

          invers=.true.
          call istogram_rand

        end if 

        end subroutine

!==================================================== from eps_gg1_file_rand.f90
        subroutine eps_gg1_file_rand
        use modmain
        use m_utils, only: inv_lfe
        use modrand
        implicit none
        !local variables
        integer iw,iq,ig,jg
        real (8) xxx,yyy,skip
        complex (8) a(ngrf,ngrf,nw,qgr%nfinqpt)
        complex (8) epsrand(nw,qgr%nfinqpt)
        character(256) fname
       
        do ig=1,ngrf
        do jg=1,ngrf

        write(fname,'("EPS/eps_gg1_",3I0,"_",3I0,"_rand.dat")') & 
          &  ivg(:,ig),ivg(:,jg)
        open(50,file=trim(fname))

        epsrand(:,:)=(1.d0,0.d0)
        do iq=1,qgr%nfinqpt
         read(50,*)
         do iw=1,nw
         read(50,*)skip,xxx,yyy
         epsrand(iw,iq)=complex(xxx,yyy)
         end do
         read(50,*)
       end do
       close(50)

        a(ig,jg,:,:)=epsrand(:,:)

        ! end loop over jg
       end do
        ! end loop over ig
       end do 
                
        !inversion of a 
        
        do iq=1,qgr%nfinqpt
        do iw=1,nw
          call inv_lfe(ngrf,a(:,:,iw,iq)) 
        end do 
        end do 

        ! for the istogram of the loss function
        ! we use epsgg=1/(epsgg^-1) to include LFEs
       
        do ig=1,ngrf

        qgr%totaleps(ig,:,:)= 1.d0/(a(ig,ig,:,:))
         
        end do 

        call symmetrization

        invers=.true.
        call istogram_rand

        end subroutine

!==================================================== from combine_rand.f90
        subroutine combine_rand
        use modmain
        use m_utils, only: inv_lfe
        use modrand
        implicit none
        !local variables
        integer :: iw,iq,jq,ig,jg
        integer :: igindex,jgindex,isym
        !integer :: iq1,iq2,iq3,iqgrid
        real (8) xxx,yyy,skip
        complex (8) epsgrid(nw,nqpt),epsrand(nw,qgr%nfinqpt)
        complex (8) a(ngrf,ngrf,nw,nqpt)
        complex (8) abz(ngrf,ngrf,nw,nqptnr)
        complex (8) ainter(ngrf,ngrf,nw,qgr%nfinqpt)
        complex (8) b(ngrf,ngrf,nw,qgr%nfinqpt)
        complex (8) c(ngrf,ngrf,nw,qgr%nfinqpt)
        character(256) fname,fname2
       
        ! External bands contributions from Elk files

        a(:,:,:,:)=(0.d0,0.d0)

        do ig=1,ngrf
        do jg=1,ngrf

        write(fname,'("EPSELK/EPS_",3I0,"_",3I0,"_exp.OUT")') & 
          &  ivg(:,ig),ivg(:,jg)
        open(50,file=trim(fname))

        epsgrid(:,:)=(1.d0,0.d0)
        do iq=1,nqpt 
         read(50,*)
         do iw=1,nw
           !write(*,*)iw
           read(50,*)skip,xxx,yyy
           epsgrid(iw,iq)=complex(xxx,yyy)
         end do
         read(50,*)
       end do 
       close(50)

        a(ig,jg,:,:)=epsgrid(:,:)

       end do
       end do 

       ! Passing from the elk dielectric function on the IBZ to the full BZ

       do iq=1,nqptnr
        do ig=1,ngrf
          do jg=1,ngrf

              jq=ivqiq(ivq(1,iq),ivq(2,iq),ivq(3,iq))
              isym=mapqirrtoq(iq)

              igindex=rotg(isym,ig)
              jgindex=rotg(isym,ig)

              abz(igindex,jgindex,:,iq)=a(ig,jg,:,jq)

           end do 
         end do 
       end do  

        ! Internal bands contribution computed using VZZ and random
                
        do ig=1,ngrf
        do jg=1,ngrf

        write(fname2,'("EPS/eps_gg1_",3I0,"_",3I0,"_rand.dat")') &
          &  ivg(:,ig),ivg(:,jg)
        open(50,file=trim(fname2))

        epsrand(:,:)=(1.d0,0.d0)
        do iq=1,qgr%nfinqpt
         read(50,*)
         do iw=1,nw
         read(50,*)skip,xxx,yyy
         epsrand(iw,iq)=complex(xxx,yyy)
         end do
         read(50,*)
       end do
       close(50)

        b(ig,jg,:,:)=epsrand(:,:)

       end do
       end do


       ! Interpolation 
       ! abz(ngrf,ngrf,nw,nqptnr)
       ! ainter(ngrf,ngrf,nw,qgr%nfinqpt)
       ! b(ngrf,ngrf,nw,qgr%nfinqpt)
       ! c(ngrf,ngrf,nw,qgr%nfinqpt)

       ! call interpolation(nqsp,ngridsp,nqde,ngridde,qde,epssp,epsde)

         ainter(:,:,:,:)=0.d0

         ! P2-6: the former call also passed qgr%nfinq, shifting all the
         ! following arguments; interpolation does not use it
         call interpolation(nqptnr,ngridq,qgr%nfinqpt, &
                                & qgr%vfinql,abz,ainter) 

         c(:,:,:,:)=ainter(:,:,:,:)+b(:,:,:,:)


      ! Nearest neighbor 
      ! abz(ngrf,ngrf,nw,nqptnr)
      ! b(ngrf,ngrf,nw,qgr%nfinqpt)
      ! c(ngrf,ngrf,nw,qgr%nfinqpt) 

      ! do iq=1,qgr%nfinqpt
      !
      !  iq1=modulo(nint(qgr%vfinql(1,iq)*ngridq(1)),ngridq(1))
      !  iq2=modulo(nint(qgr%vfinql(2,iq)*ngridq(2)),ngridq(2))
      !  iq3=modulo(nint(qgr%vfinql(3,iq)*ngridq(3)),ngridq(3))
      !
      !  iqgrid = ivqiqnr(iq1,iq2,iq3)
      !
      !  closest elk-grid q vector to the dense grid
      !  c(:,:,iq,:)=abz(:,:,iqgrid,:)+b(:,:,iq,:)
      !
      ! end do 


        do ig=1,ngrf
          c(ig,ig,:,:)=c(ig,ig,:,:)-1.d0
        end do

        !inversion of c
        
        do iq=1,qgr%nfinqpt
        do iw=1,nw
        call inv_lfe(ngrf,c(:,:,iw,iq)) 
        end do 
        end do 

        ! for the istogram of the loss function
        ! we use epsgg=1/(epsgg^-1) to include LFEs
       
        do ig=1,ngrf

        qgr%totaleps(ig,:,:)= 1.d0/(c(ig,ig,:,:))
         
        end do 

        do ig=1,ngrf
        do iq=1,qgr%nfinqpt
        do iw=1,nw
        
        write(1024,*)wplt(iw),dble(qgr%totaleps(ig,iw,iq)), & 
                              & aimag(qgr%totaleps(ig,iw,iq))

        end do
        write(1024,*)
        end do
        end do

        call symmetrization

        invers=.true.
        call istogram_rand

        end subroutine

!==================================================== from interpolation.f90
        subroutine interpolation(nqsp,ngridsp,nqde,qde,epssp,epsde)
        use modmain
        use modrand
        implicit none
        ! implicit none
        integer :: iq,jq,is1,is2,is3,j
        integer :: iis(3),ik(3)
        real (8) :: kbox(3),kboxc(3),qdec(3)
        real (8) :: dist,norm
        ! input variables
        integer :: nqsp,ngridsp(3),nqde
        real (8) :: qde(3,nqde)
        complex (8) :: epssp(ngrf,ngrf,nw,nqsp)
        complex (8) :: epsde(ngrf,ngrf,nw,nqde)
 
      ! nqsp dimension of the sparse grid
      ! ngridsp(3) dimensions of the sparse grid in each direction
      ! nqde dimension of the dense grid
      ! qde(3,nqde) vector in lattice coordinates of the dense grid
      ! epssp(ngrf,ngrf,nw,nqsp) original dielectric function on the sparse grid
      ! epsde(ngrf,ngrf,nw,nqde) interpolated dielectric function on the dense grid

      ! Interpolate of the dielectric function from a sparse grid
      ! onto a denser grid


      do iq=1,nqde
       
        qdec(:)=0.d0
        do j=1,3
                qdec(:)=qdec(:)+bvec(:,j)*qde(j,iq)
        end do

        do is1=0,1 
         do is2=0,1 
          do is3=0,1
           
           iis(1) = is1 
           iis(2) = is2 
           iis(3) = is3

           ik(:) = int(ngridsp(:)*qde(:,iq)) + iis(:)
             
           if (ik(1).gt.ngridsp(1)) ik(1)=0
           if (ik(2).gt.ngridsp(2)) ik(2)=0
           if (ik(3).gt.ngridsp(3)) ik(3)=0

           kbox(1)=float(ik(1))/float(ngridsp(1)) 
           kbox(2)=float(ik(2))/float(ngridsp(2)) 
           kbox(3)=float(ik(3))/float(ngridsp(3))

           kboxc(:)=0.d0
           do j=1,3
                kboxc(:)=kboxc(:)+bvec(:,j)*kbox(j)
           end do

           dist=sqrt(dot_product(kboxc-qdec,kboxc-qdec))+1d-14
           norm=norm+1.d0/dist

           jq=ivqiqnr(ik(1),ik(2),ik(3))

           epsde(:,:,:,iq) = epsde(:,:,:,iq) + epssp(:,:,:,jq)/dist
         
          end do 
         end do 
        end do

        epsde(:,:,:,iq) = epsde(:,:,:,iq)/norm

        end do 

        end subroutine

!==================================================== from symmetrization.f90
        subroutine symmetrization
        use modmain
        use modrand
        implicit none
        complex (8) symeps(ngrf,nw,qgr%nfinqpt) 
        integer :: iq,ig,isym,i1,i2,i3,irq,irg
        real (8) :: q(3),Rq(3)

        symeps(:,:,:)=0.0d0

        write(*,*) qgr%nfinqpt
        write(*,*) qgr%nfinq(1)        
        

        do iq=1,qgr%nfinqpt

           q(:)=qgr%vfinql(:,iq)
                
           do isym=1,nsymcrys

           Rq(:) = symlatspa(1,:,isym)*q(1)    &
                  +symlatspa(2,:,isym)*q(2)    &
                  +symlatspa(3,:,isym)*q(3)

           i1 = int(Rq(1)*dble(qgr%nfinq(1)))
           i2 = int(Rq(2)*dble(qgr%nfinq(2)))
           i3 = int(Rq(3)*dble(qgr%nfinq(3)))

           write(*,*) i1,i2,i3
           irq = qgr%ivfinqiq(i1,i2,i3)

                do ig=1,ngrf

                irg = rotg(isym,ig) 

                symeps(ig,:,iq)=symeps(ig,:,iq) + & 
                                    & qgr%totaleps(irg,:,irq)

                end do
            end do 
        end do

        symeps(:,:,:)=symeps(:,:,:)/dble(nsymcrys)

        qgr%totaleps(:,:,:)=symeps(:,:,:)

       end subroutine

!==================================================== from istogram_rand.f90
        subroutine istogram_rand
        use modmain
        use modrand
        integer ibin,ig,iq,iw,nbin
        real (8) veclen, kmax
        real (8) vgqc(3), vgql(3)
        integer, dimension(:), allocatable :: countbin
        real(8), dimension(:), allocatable :: k
        complex(8), dimension(:,:), allocatable :: epsisto
        real(8), dimension(:,:), allocatable :: lossisto

        ! takes the eps_gg(w,q) functions 
        ! with or without the LFE inclusion
        ! creates an istogram for the isotropic
        ! and angular dependent total loss function
        ! this will be used in the python code for
        ! DM detection rate computation 


        ! totaleps(ig,iw,iq) in input
        ! kmax and nbin from input.in

        do ig=1,ngrf
        do iq=1,qgr%nfinqpt

        vgql(:)=ivg(:,ig)+qgr%vfinql(:,iq)

        vgqc(:)=vgql(1)*bvec(:,1)+vgql(2)*bvec(:,2)+vgql(3)*bvec(:,3)

        veclen=sqrt(sum((vgqc(:))**2.d0)) 
        veclen=veclen*(hbarc_ev/br_ang)

        if (veclen.gt.kmax) then
                kmax=veclen
        end if

        end do 
        end do


        if (kisto.eq.0)then
                kisto=kmax
        end if 
        if (kisto.gt.kmax) then
                kisto = kmax  
                write(*,*)'Value of kisto changed to',kmax
        end if 


        nbin=int(kisto/dbin)+1

        allocate (k(nbin),countbin(nbin))
        allocate (epsisto(nw,nbin),lossisto(nw,nbin))

        k(:)=0.0d0
        epsisto(:,:)=0.0d0
        countbin(:)=0
        lossisto(:,:)=0.0d0

        do ibin=1,nbin
       
         k(ibin)=dbin*(ibin-1)
        
        end do 


        do ig=1,ngrf
        do iq=1,qgr%nfinqpt

        vgql(:)=ivg(:,ig)+qgr%vfinql(:,iq)
        vgqc(:)=vgql(1)*bvec(:,1)+vgql(2)*bvec(:,2)+vgql(3)*bvec(:,3)

        veclen=sqrt(sum((vgqc(:))**2.0))
        veclen=veclen*(hbarc_ev/br_ang)

        do ibin=1,nbin-1
        if ((veclen.ge.k(ibin)).and.(veclen.lt.k(ibin+1))) then 

                countbin(ibin)=countbin(ibin)+1
                
                epsisto(:,ibin)=epsisto(:,ibin)+qgr%totaleps(ig,:,iq)
                
        end if
        if (veclen.eq.k(nbin))then 
                countbin(nbin)=countbin(nbin)+1

                epsisto(:,nbin)=epsisto(:,nbin)+qgr%totaleps(ig,:,iq)
        end if
        end do
        
        end do
        end do 
               

        do ibin=1,nbin
        if (countbin(ibin).eq.0)then
           epsisto(:,ibin) =0
        else
        epsisto(:,ibin) = epsisto(:,ibin)/countbin(ibin)
        end if
        end do 

        ! This file can be read by DarkELF as input

        if (invers) then 
        open(50,file='eps_iso_lfe_rand.dat')
        else
        open(50,file='eps_iso_rand.dat')
        end if

        write(50,*)'# P.Settembri et al., ELK code & BCSDiel'
        !write(50,*)'#','Max k',kisto,'Number of k',nbin
        !write(50,*)'#','Max w',wplt(nw),'Number of w',nw
        do ibin=1,nbin
        do iw=1,nw
        write(50,*)wplt(iw),k(ibin)*kev_ev,dble(epsisto(iw,ibin)),  & 
                                    & aimag(epsisto(iw,ibin))
        end do
        end do
        close(50)
        

        ! Loss function for direct plot

        lossisto(:,:) = aimag(epsisto(:,:))/(zabs(epsisto(:,:))**2)

        if (invers) then
        open(50,file='loss_iso_lfe_rand.dat')
        else
        open(50,file='loss_iso_rand.dat')
        end if

        write(50,*)'#','Max k',kisto,'Number of k',nbin
        write(50,*)'#','Max w',wplt(nw),'Number of w',nw
        do ibin=1,nbin
        if (countbin(ibin).eq.0)then
           lossisto(:,ibin) =0
        end if
        do iw=1,nw
        write(50,*)wplt(iw),k(ibin),lossisto(iw,ibin)
        end do 
        end do
        close(50)


        end subroutine
