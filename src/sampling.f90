!----------------------------------------------------------------------
! sampling.f90: tasks 11, 12 - FFT interpolation, Saxon-Woods Monte-Carlo sampling, pair maps
! Part 2 (random k-points). Merged from the former single-routine files
! (montecarlo.f90, set_mesh_and_el.f90, fft_interpolation.f90, random_kp.f90, read_rand.f90, grid.f90) WITHOUT changes of logic: the known issues are listed
! in doc/BCSDiel_documentation.tex (P2-x) and are addressed in phase 3.
!----------------------------------------------------------------------

!==================================================== from montecarlo.f90
        subroutine montecarlo
        use modmain
        use m_elkio, only: read_gap
        use m_utils, only: errstop
        use modrand
        implicit none
        integer :: ik,istate,is,nmax
        integer :: jk(3)


        ! states of interest
        if (el%n1.eq.0) then
                el%n1=nstminrf
        end if 
        if (el%nob.eq.0) then
                el%nob=nstates
                allocate(el%nkib(el%nob))
        end if 

        nmax=el%n1+el%nob-1

        ! initial k point grid
        el%nk(:)=ngridk(:)

        ! eigenvalues assignment
        allocate(el%emat(0:el%nk(1)-1,0:el%nk(2)-1,0:el%nk(3)-1,el%nob))

        ! el%n1 is an absolute state index; elkeig holds the window
        ! nstminrf..nstmaxrf (fixed: the former loop compared window
        ! indices with n1, leaving bands nob-n1+2..nob unset)
        if ((el%n1.lt.nstminrf).or.(nmax.gt.nstmaxrf)) then
                call errstop('montecarlo','states n1..n1+nob-1 must lie in nstminrf..nstmaxrf')
        end if
        do ik=1,nkptnr
              jk(:)=ivk(:,ik)
              do istate=el%n1,nmax
                 is=istate-el%n1+1
                 el%emat(jk(1),jk(2),jk(3),is)=elkeig(istate-nstminrf+1,ik)
              enddo
        enddo

        ! Eigenvalues are shifted at the fermi level and by the
        ! additional fe_shift, which is 0 if not specified
        
        call read_gap
        write(*,*) '### GAP.OUT read ###'
        
        el%emat=el%emat-elkfermi-el%fe_shift

        if (samp%width.lt.elkgap) then
                samp%width=2*elkgap
                write(*,*) '!Saxon-Wood width changed to 2*Egap'
                write(*,*) samp%width,'Ry'
        end if


        ! Setting of the final dense q grid
        qgr%nfinq(:)=30

        call set_mesh_and_el
        
        call grid

        end subroutine

!==================================================== from set_mesh_and_el.f90
        subroutine set_mesh_and_el
        use modmain
        use m_utils, only: fermi
        use modrand
        implicit none
        integer :: ib,i,j
        real,dimension(:,:,:,:), allocatable :: vr_vkf
        real,dimension(:,:,:), allocatable :: vr
        real(8), allocatable :: energy(:),velocity(:,:),weight(:)
        real(8), allocatable :: k_rec(:,:),k_cart(:,:)
        integer :: ind,ik,ne,ie,i1,i2,i3
        real(8) :: e0,e1,xi,samp_dist,exp1,exp2

        ! fft of the starting grid to a denser one
        allocate(vr(inp%nr(1),inp%nr(2),inp%nr(3)))
        allocate(vr_vkf(inp%nr(1),inp%nr(2),inp%nr(3),3))

        ! set up the number of random kp for each band
        if (inp%autokp) call set_nkib

        write(*,*) '! Total number of points, and per band'
        write(*,*) el%nktot, el%nkib(:) ! kp : total and for each band 
        allocate (el%k(el%nktot,3))
        allocate (el%energy(el%nktot))
        allocate (el%weight(el%nktot))
        allocate (el%istrand(el%nktot))
        allocate (el%ikmap(el%nktot,el%nktot,2))
        allocate (el%kocc(el%nktot)) 
        allocate (el%igmap(el%nktot,el%nktot,ngrf))

        call random_seed(size=i)
        allocate(inp%iseed(i))
        inp%iseed = (/ (j, j=1+inp%irand, i+inp%irand) /)  
        call random_seed (PUT=inp%iseed)

        open(801,file='kp_random.dat')
        open(803,file='kp_random_cart.dat')
        open(804,file='fv_random.dat')
        write(801,*) '#  ', el%nktot, 1 
        write(803,*) '#  ', el%nktot, 1 
        
        ind=0
        ! loop on the bands
        do ib=1,el%nob
           allocate(energy(el%nkib(ib)),velocity(el%nkib(ib),3))
           allocate(weight(el%nkib(ib)))
           allocate(k_rec(el%nkib(ib),3),k_cart(el%nkib(ib),3))

           ! read eigenvalues on a grid and perform a FFT to a denser one
           call fft_interpolation(ib,vr,vr_vkf) 

           ! Generate Random kp and interpolate energies and velocities.
           call random_kp(vr,vr_vkf,el%nkib(ib),k_rec,k_cart, &
                             & energy,velocity,weight) 

           do ik=1,el%nkib(ib)
              ind=ind+1
              el%k(ind,:)=k_rec(ik,:)
              el%energy(ind)=energy(ik)
              el%weight(ind)=weight(ik)
              el%istrand(ind)=ib

              write(801,*) k_rec(ik,:),energy(ik),weight(ik),ib      
              write(803,*) k_cart(ik,:),energy(ik),weight(ik),ib      
              write(804,*) velocity(ik,:),energy(ik),weight(ik),ib      
           enddo
           deallocate(energy,velocity,weight)
           deallocate(k_rec,k_cart)
        enddo

        close(801)
        close(803)
        close(804)
      
        do ik=1,el%nktot
                call fermi(el%energy(ik),el%kocc(ik))
        end do
        
        open(100,file='el_bands.dat')
            call write_bands_r4(real(el%emat,4),el%nk(:),el%nob,100)
        close(100)

        open(100,file='el_full_eig.dat')
             do i1=0,el%nk(1)-1
             do i2=0,el%nk(2)-1
             do i3=0,el%nk(3)-1
             do ib=1,el%nob
                write(100,*) real(i1)/el%nk(1),el%emat(i1,i2,i3,ib)
             enddo
             enddo
             enddo
             enddo
        close(100)

        open(100,file='random_bands.dat')
            call random_bands(real(el%k,4),real(el%energy,4),el%nktot,100)
        close(100)

        open(100,file='sampling_dist.dat')
        ne=1000
        do ie=1,ne
        e0=minval(el%emat)-0.05
        e1=maxval(el%emat)+0.05
        xi=e0+ie*(e1-e0)/real(ne)
        exp1=exp((abs(xi)-samp%width)/samp%skin)
        exp2=exp(-samp%width/samp%skin) 
        samp_dist=(1d0-samp%Pmin)*(1d0+exp2)/(1d0+exp1) + samp%Pmin
        write(100,*)xi,samp_dist
        end do 
        close(100)

        end subroutine

        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

        subroutine set_nkib 
        use modrand
        implicit none
        integer :: ib
        real(8) :: totw,p 
        real(8) :: band_min(el%nob),band_max(el%nob),band_avg(el%nob)

        p=0.5d0  ! this power setst the distribution function 

        do ib=1,el%nob
           band_min(ib)=minval(abs(el%emat(:,:,:,ib)))
           band_max(ib)=maxval(abs(el%emat(:,:,:,ib)))
           band_avg(ib)=(band_max(ib)+band_min(ib))/2.0
        enddo

        totw=sum( 1d0 / (  band_avg(:)+ inp%ef_window  )**p ) ! this sets the distribution function 

        el%nkib=0.0d0
        do ib=1,el%nob
           el%nkib(ib)=el%nkib(ib) + nint ( el%nktot*1d0/ & 
                      & (band_avg(ib) + inp%ef_window)**p/totw )
        enddo
        el%nkib(el%nob)=el%nkib(el%nob) - (sum(el%nkib(:)) - el%nktot)  
        ! adjust total number (for rare cases of rounding up problems)

        if (any(el%nkib.eq.0)) stop 'too few points for autokp'

        end subroutine set_nkib

        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


        !generic band plotting routine
        subroutine write_bands_r4(mat,np,ne,io)
        implicit none
        ! io = file to write to
        ! mat= data ; np(3)=its dimension; ne=number of bands
        integer :: io,np(3),ne
        real(4) :: mat(np(1),np(2),np(3),ne)
        integer :: i
        do i=1,np(1)
           write(io,'(1000f12.6)') float(i-1)/float(np(1)),mat(i,1,1,:)
        enddo
        write(io,*)
        do i=1,np(1)
           write(io,'(1000f12.6)') float(i-1)/float(np(1)),mat(i,i,1,:)
        enddo
        write(io,*)
        do i=1,np(1)
           write(io,'(1000f12.6)') float(i-1)/float(np(1)),mat(i,i,i,:)
        enddo
        write(io,*)
        end subroutine write_bands_r4

        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

        !band plotting routine for random kp
        subroutine random_bands(k,energy,nk,io)
        implicit none
        ! io = file to write to
        ! energy= random points eigenvalues 
        ! k = direct lattice coordinates of k points
        ! nk = number of k points
        integer :: io,nk
        real(4) :: k(nk,3),energy(nk)
        integer :: ik
        real(4) :: width

        width=0.03

        do ik=1,nk
            if (abs(k(ik,2)).le.width.or.abs(1-k(ik,2)).le.width) then 
            if (abs(k(ik,3)).le.width.or.abs(1-k(ik,3)).le.width) then
                    write(io,*) k(ik,1), energy(ik)
            end if 
            end if 
        end do 
        write(io,*)
        do ik=1,nk
            if (abs(k(ik,1)-k(ik,2)).le.width) then
            if (abs(k(ik,3)).le.width.or.abs(1-k(ik,3)).le.width) then
                    write(io,*) k(ik,1), energy(ik)
            end if 
            end if 
        end do
        write(io,*)
        do ik=1,nk
            if (abs(k(ik,1)-k(ik,2)).le.width) then
            if (abs(k(ik,1)-k(ik,3)).le.width) then    
                    write(io,*) k(ik,1), energy(ik)
            end if 
            end if 
        end do

        end subroutine

!==================================================== from fft_interpolation.f90
        subroutine fft_interpolation(ib,vr,vr_vkf)  
        ! double Fourier transform to interpolate the eigen_grid 
        !eigenvalues to a large set nr(1),nr(2),nr(3)
        !inp%nk(:) is the input grid of eigenvalues
        !inp%nr(:) is the chosen FFT grid (120 or something like that) 
        use modmain
        use modrand
        implicit none
        real :: vr(inp%nr(1),inp%nr(2),inp%nr(3))
        real :: vr_vkf(inp%nr(1),inp%nr(2),inp%nr(3),3)
        real, dimension(:,:,:), allocatable :: MATOUT2
        real, dimension(:,:,:), allocatable :: MAT1,MAT2
        real, dimension(:,:,:,:), allocatable :: MATV
        real :: fact,Rvec
        integer :: i1,i2,i3,ii1,ii2,ii3,ib,j

        allocate(MAT1(el%nk(1),el%nk(2),el%nk(3)))
        allocate(MAT2(el%nk(1),el%nk(2),el%nk(3)))
        if (inp%fermi_velocity) then 
                allocate(MATV(el%nk(1),el%nk(2),el%nk(3),3))
        end if 

        MAT2=0.0d0
        !emat is the matrix of eigenvalues from elk
        MAT1(:,:,:)=real(el%emat(:,:,:,ib),4)

        call fft3d(el%nk(1),el%nk(2),el%nk(3),MAT1,MAT2,-1)

        allocate(MATOUT2(inp%nr(1),inp%nr(2),inp%nr(3)))
        vr_vkf=0.0d0
        vr=0.0d0

        ! the matrix is reorganized for the back transform
        do i1=1,el%nk(1)
           if(i1.le.1+el%nk(1)/2) then
              ii1=i1
           else
              ii1=i1-el%nk(1)+inp%nr(1)
           endif
           do i2=1,el%nk(2)
              if(i2.le.1+el%nk(2)/2) then
                 ii2=i2
              else
                 ii2=i2-el%nk(2)+inp%nr(2)
              endif
              do i3=1,el%nk(3)
                 if(i3.le.1+el%nk(3)/2) then
                    ii3=i3
                 else
                    ii3=i3-el%nk(3)+inp%nr(3)
                 endif
         
                   vr(ii1,ii2,ii3)=MAT1(i1,i2,i3)
                   do j=1,3
            Rvec=float(ii1-1)/inp%nr(1)*real(avec(j,1),4)+   &
                 float(ii2-1)/inp%nr(2)*real(avec(j,2),4)+   &
                 float(ii3-1)/inp%nr(3)*real(avec(j,3),4)
                    if (inp%fermi_velocity) then               
                        vr_vkf(ii1,ii2,ii3,j)=MAT1(i1,i2,i3)*Rvec
                    end if 
                   enddo
            enddo
           enddo
        enddo

        fact=real(el%nk(1)*el%nk(2)*el%nk(3))
        vr=vr/fact

        MATOUT2=0.0d0
        
        call fft3d(inp%nr(1),inp%nr(2),inp%nr(3),vr,MATOUT2,1)
       
        !     CHECK QUALITY PRINT FFT FITTED EIGENVALUES
             open(1770,file='FFT_bands.dat',position='append')
             do i1=1,inp%nr(1)
                write(1770,*) i1,vr(i1,1,1),vr(i1,i1,1),vr(i1,i1,i1)
             enddo
             write(1770,*) 
             write(1770,*) 
             close(1770)

             !open(1771,file='FFT_full_eig.dat',position='append')
             !do i1=1,inp%nr(1)
             !do i2=1,inp%nr(2)
             !do i3=1,inp%nr(3)
             !   write(1771,*) i1,vr(i1,i2,i3)
             !enddo
             !enddo
             !enddo
             !write(1771,*)
             !write(1771,*)
             !close(1771)


      
        if (inp%fermi_velocity) then
           vr_vkf=vr_vkf/fact
           MATOUT2=0.0d0
           do j=1,3
           call fft3d(inp%nr(1),inp%nr(2),inp%nr(3), MATOUT2, &
                                &vr_vkf(:,:,:,j) ,1 )
           vr_vkf(:,:,:,j)=MATOUT2
           enddo
        endif   

        deallocate(MATOUT2,MAT1,MAT2)
        if(inp%fermi_velocity) deallocate(MATV)

        end subroutine

        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine fft3d(nx,ny,nz,x,y,sgn)
      implicit none 
      integer :: nx,ny,nz,sgn
      real    :: x(nx,ny,nz),y(nx,ny,nz)
      
!	calculates the discrete fouriertransform f(i1,i2,i3)=
!	sum_(j1,j2,j3) exp(isign*i*2*pi*(j1*i1/n+j2*i2/n+j3*i3/n)) r(j1,j2,j3)
!	input:
!		n:physical dimension of the transform. it must be a product
!		  of the prime factors 2,3,5
!		n1:first dimension of x,y. n1 must always be greater or 
!		   equal than n. it is recomended to chose n1=n if n is odd
!		   and n1=n+1 if n is even to obtain optimal execution speed.
!		x(i1,i2,i3)=real(r(i1,i2,i3))
!		y(i1,i2,i3)=imag(r(i1,i2,i3))
!	output:
!		real(f(i1,i2,i3))=x(i1,i2,i3)
!		imag(f(i1,i2,i3))=y(i1,i2,i3)

      call cft(x,y,nx*ny*nz,nx ,nx                  ,sgn)
      call cft(x,y,nx*ny*nz,ny ,nx*ny               ,sgn)
      call cft(x,y,nx*ny*nz,nz ,nx*ny*nz            ,sgn)

      return
      end subroutine

!==================================================== from random_kp.f90
        subroutine random_kp(ene_grid,vel_grid,nkgoal,k_rec,k_cart, & 
                                & energy,velocity,weight)
        ! for a given band this routine selects the random points according to a Monte Carlo
        ! distribution and interpolates the energy and velocity from a FFT grid to the random points.
        use modmain
        use modrand
        implicit none
        integer :: iran,ntotran,nkgoal
        real(8) :: energy(nkgoal),velocity(nkgoal,3),weight(nkgoal) 
        real(8) :: k(3),ene,xxx,Prbl_Model,Vk(3)
        real    :: ene_grid(inp%nr(1),inp%nr(2),inp%nr(3))
        real    :: vel_grid(inp%nr(1),inp%nr(2),inp%nr(3),3)
        real(8) :: k_rec(nkgoal,3),k_cart(nkgoal,3)
        real(8) :: weightsum,kc(3)
        integer :: nk
        
        nk=0
        weightsum=0.d0
        ntotran=0

        do iran=1,10**8 
           ntotran=ntotran+1
           call random_number(k(:))
           call get_eneofk(k,ene,ene_grid,vel_grid,Vk(:),kc)
           
           call random_number(xxx)
           ! Pruning by a Metropolis algorithm with a smooth distribution
           if (xxx.gt.Prbl_model(ene)) cycle 
           nk=nk+1
           k_rec(nk,:)=k(:)
           k_cart(nk,:)=kc(:)
           energy(nk)=ene
           velocity(nk,:)=Vk(:)
           weight(nk)=1d0/Prbl_model(ene)
           if (nk.eq.nkgoal) exit
        enddo

        weight=weight/sum(weight)

        end subroutine

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!1

        subroutine get_eneofk(k,ene,ene_grid,vel_grid,Vk,kc)
        ! calculates the energy and velocity for the k point k(:),
        ! k (input) internal-kp
        ! ene (out) energy-kp
        ! ene_grid (input) FFT energy
        ! vel_grid (input) FFT velocity
        ! Vk (out) velocity-kp
        use modmain
        use modrand
        implicit none
        real(8) :: k(3),ene,dist,norm
        integer :: iis(3),is1,is2,is3,ik(3),j
        real(8) :: kbox(3),kboxc(3),Vk(3)
        real    :: ene_grid(inp%nr(1),inp%nr(2),inp%nr(3))
        real    :: vel_grid(inp%nr(1),inp%nr(2),inp%nr(3),3)
        real(8) :: kc(3) ! cartesian k

        ene=0.0d0
        Vk(:)=0.0d0
        norm=0.0d0
        
        kc(:)=0.0
        do j=1,3
           kc(:)=kc(:)+bvec(:,j)*k(j)
        end do
        
        ! runs over the corners of the box containing k to interpolate its energy
        do is1=0,1 ; do is2=0,1 ; do is3=0,1
           iis(1)=is1 ; iis(2)=is2 ; iis(3)=is3
           ik(:)=1+int(inp%nr(:)* k(:)) + iis(:)
           if (ik(1).gt.inp%nr(1)) ik(1)=1
           if (ik(2).gt.inp%nr(2)) ik(2)=1
           if (ik(3).gt.inp%nr(3)) ik(3)=1
           kbox(1)=float(ik(1)-1)/float(inp%nr(1))
           kbox(2)=float(ik(2)-1)/float(inp%nr(2))
           kbox(3)=float(ik(3)-1)/float(inp%nr(3))

           kboxc(:)=0.0
           do j=1,3
           kboxc(:)=kboxc(:)+bvec(:,j)*kbox(j)
           end do 

           dist=sqrt(dot_product(kboxc-kc,kboxc-kc))+1d-14
           norm=norm+1d0/dist
           ene=ene+ene_grid(ik(1),ik(2),ik(3))/dist
           Vk(:)=Vk(:)+vel_grid(ik(1),ik(2),ik(3),:)/dist
        enddo ; enddo ; enddo
        ene=ene/norm

        end subroutine

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!1

! this routine sets the Monte Carlo acceptance distribution.
!samp%width sets the width of the Fermi level region
!sam%skin sets how abruptily this ends 
!samp%Pmin sets the asymptotic value. 
! For semiconductors the width should be of the order of the gap or 
! slightly larger, similarly the skin.

        real(8) function Prbl_model(xi)
        use modrand, only: samp  
        implicit none
        real(8) :: xi
        real(8) :: exp1,exp2

        exp1=exp((abs(xi)-samp%width)/samp%skin)
        exp2=exp(-samp%width/samp%skin)
        Prbl_model=(1d0-samp%Pmin)*(1d0+exp2)/(1d0+exp1) + samp%Pmin

        end function

!==================================================== from read_rand.f90
        subroutine read_rand
        use modmain, only: T,beta,kb,ngrf
        use m_utils, only: fermi
        use modrand,  only : el
        implicit none
        integer :: ik,iik
        character(len=1) :: skip
        logical :: MBgap=.false.
        real(8) ::  eps=1d-6, ee, Delt
        character(len=3) :: dummy

        open(unit=50,file='kp_random.dat',status='OLD')

        read(50,*)skip,el%nktot
        
        allocate (el%k(el%nktot,3))     ! kpoints internal coordinates
        allocate (el%energy(el%nktot))  ! Normal KS eigenvalues
        allocate (el%Delta(el%nktot))   ! Superconducting gap (KS or MB depending on 'MBgap' flag)
        allocate (el%weight(el%nktot))  ! kp weight in the random mesh 
        allocate (el%istrand(el%nktot)) ! band index (it might not match elk band indices !!!) 
        allocate (el%ikmap(el%nktot,el%nktot,2))
        allocate (el%kocc(el%nktot))
        allocate (el%igmap(el%nktot,el%nktot,ngrf))

        
        do ik=1,el%nktot
                read(50,*) el%k(ik,:),el%energy(ik),el%weight(ik),el%istrand(ik)
        end do 

        close(50)

        if (MBgap) then ! reading the physical many body gap
                open(unit=51,file='Gap_and_Z_ofk_at_wn1.dat',status='OLD')
                read(51,*) dummy,dummy,dummy,T
                el%Delta=0.0d0
                do ik=1,el%nktot
                        read(51,*,end=100) ee,Delt,iik
                        el%Delta(iik)=Delt  ! not all k points are included in this file. Those excluded are far from EF and Delta=0
                        if (abs(ee-el%energy(iik)).gt.eps) stop 'inconsistent energies in kp and gapMB files'
                end do
        !else !reading the Kohn Sham gap
        !        open(unit=51,file='gap_of_k.dat',status='OLD')
        !        read(51,*) dummy,T
        !        do ik=1,el%nktot
        !                read(51,*) ee,el%Delta(ik)
        !                if (abs(ee-el%energy(ik)).gt.eps) stop 'inconsistent energies in kp and gapKS files'
        !        end do
        endif

        100 continue
        beta=1d0/kb/T
        close(51)


        do ik=1,el%nktot
                call fermi(el%energy(ik),el%kocc(ik))
        end do 

        call grid
        
        end subroutine

!==================================================== from grid.f90
        subroutine grid
        use modmain
        use m_utils, only: findkpt
        use modrand
        implicit none
        ! local variables
        real (8) :: vpl(3),q(3),Rk(3)
        integer :: irand,jrand,isym,irrq
        integer :: i1,i2,i3,iq,ik,ind
        integer :: indIBZq(0:ngridq(1)-1,0:ngridq(2)-1,0:ngridq(3)-1,2)
        ! el%nktot number of random k points
        ! el%k(el%nktot,3) random k points vectors
        ! vql(j,i) j=1,3 i=1,nqptnr q-point vectors
        ! el%ikmap(el%nktot,el%nktot,2) mapping in output

        do iq=1,nqptnr
                vpl(:)=vql(:,iq)
                call findkpt(vpl,isym,ik) 
                indIBZq(ivq(1,iq),ivq(2,iq),ivq(3,iq),1) = ik
                indIBZq(ivq(1,iq),ivq(2,iq),ivq(3,iq),2) = isym
        end do 

        ! run on the random points
        do irand=1,el%nktot 
        if (mod(irand,2000) == 0) then
                write(*,*)'Step',irand,'out of',el%nktot
        end if
                do jrand=1,el%nktot 

                        ! q = k'-k
                        q(:)=el%k(jrand,:)-el%k(irand,:) 

                        ! shift of the grid is given only on kgrid
                        ! but kgrid=qgrid so it is equivalent

                        q(:)=q(:)-vkloff(:)/dble(ngridk(:))
                        i1=modulo(nint(q(1)*ngridq(1)),ngridq(1))
                        i2=modulo(nint(q(2)*ngridq(2)),ngridq(2))
                        i3=modulo(nint(q(3)*ngridq(3)),ngridq(3))

                        ! get the irreducible q index
                        irrq = indIBZq(i1,i2,i3,1)   

                        ! rotate k accordingly 
                        isym = indIBZq(i1,i2,i3,2)
                        
                        Rk(:)=symlatspa(1,:,isym)*el%k(irand,1)    &
                                +symlatspa(2,:,isym)*el%k(irand,2) &
                                +symlatspa(3,:,isym)*el%k(irand,3)

                        Rk(:)=Rk(:)-vkloff(:)/dble(ngridk(:))
                        i1=modulo(nint(Rk(1)*ngridk(1)),ngridk(1))
                        i2=modulo(nint(Rk(2)*ngridk(2)),ngridk(2))
                        i3=modulo(nint(Rk(3)*ngridk(3)),ngridk(3))

                        ik=ivkiknr(i1,i2,i3)

                        el%igmap(irand,jrand,:)=rotg(isym,:)

                        !the irand and jrand pair corresponds to the 
                        !the following indices in the matrix element list
                        el%ikmap(irand,jrand,1) = irrq
                        el%ikmap(irand,jrand,2) = ik 
                end do
        end do   

        
        ! We defined the dense q-grid

        qgr%nfinqpt = qgr%nfinq(1)*qgr%nfinq(2)*qgr%nfinq(3)

        allocate (qgr%vfinql(3,qgr%nfinqpt))
        allocate (qgr%ivfinq(3,qgr%nfinqpt))
        allocate (qgr%ivfinqiq(0:qgr%nfinq(1)-1, & 
                        & 0:qgr%nfinq(2)-1,0:qgr%nfinq(3)-1))
        allocate (qgr%eps(nw,qgr%nfinqpt))
        allocate (qgr%totaleps(ngrf,nw,qgr%nfinqpt))

        ind=0

        do i1=0,qgr%nfinq(1)-1
        do i2=0,qgr%nfinq(2)-1
        do i3=0,qgr%nfinq(3)-1
        
        ind=ind+1

        qgr%vfinql(1,ind)=i1/dble(qgr%nfinq(1))
        qgr%vfinql(2,ind)=i2/dble(qgr%nfinq(2))
        qgr%vfinql(3,ind)=i3/dble(qgr%nfinq(3))

        qgr%ivfinq(1,ind)=i1
        qgr%ivfinq(2,ind)=i2
        qgr%ivfinq(3,ind)=i3

        qgr%ivfinqiq(i1,i2,i3)=ind

        end do 
        end do 
        end do 

        end subroutine
