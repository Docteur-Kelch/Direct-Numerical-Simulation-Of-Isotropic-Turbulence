

!=======================================================================
!
!                    Program to simulate
!
!                  Navier Stokes equations
!
!
!                   *** December 2010 ***
!
!=======================================================================
!
!   d U_i / dt - Pij (U x W })_j =    nu*d_jj U_i + g
!
! Where:
!         U                                 is the velocity
!         Pij = delta_ij - k_i k_j / k^2   is the projector 
!
!***********************************************************************

program navisto


use, intrinsic :: iso_c_binding
implicit none 
include 'fftw3.f03'

!-------------------------------------------------------
!        resolution of the DNS
!-------------------------------------------------------

INTEGER :: n1,n2,n3,n,nh,nw

parameter( n1  = 256 )    ! Resolution in X direction
parameter( n2  = 256 )    ! Resolution in Y direction
parameter( n3  = 256 )    ! Resolution in Z direction
parameter( n   = 256 )    ! max(n1,n2,n3)
parameter( nh  = 256 )    ! Size of spectra to be computed  nh >= max[n1,n2,n3]
      
INTEGER :: ktrunk
parameter(ktrunk = 256/3)    ! 2/3*(n/2)

!-------------------------------------------------------

! --- time parameters and  statistics

INTEGER :: itmax,it,nstat,nfield
REAL ::    time,dt,cfl

REAL :: eners(0:nh)

REAL :: reynolds,reynolds_taylor
REAL :: integral_scale,taylor_scale,kol_scale
REAL :: vrms,energy,enstrophy,dissipation
REAL :: turnover_time,inj_energy

! --- dissipation parameters

REAL ::  nu

! --- wavenumbers

REAL :: kx(0:nh),ky(0:nh),kz(0:nh)
REAL :: k2x(0:nh),k2y(0:nh),k2z(0:nh),cz(0:nh)
REAL :: eev1(0:nh),eev2(0:nh),eev3(0:nh)

! --- FFT arrays

type(C_PTR) :: planfft,planifft

! --- 3D arrays

REAL(C_DOUBLE) :: vx(0:n1+1,0:n2-1,0:n3-1)
REAL(C_DOUBLE) :: vy(0:n1+1,0:n2-1,0:n3-1)
REAL(C_DOUBLE) :: vz(0:n1+1,0:n2-1,0:n3-1)

REAL(C_DOUBLE) :: vox(0:n1+1,0:n2-1,0:n3-1)
REAL(C_DOUBLE) :: voy(0:n1+1,0:n2-1,0:n3-1)
REAL(C_DOUBLE) :: voz(0:n1+1,0:n2-1,0:n3-1)

REAL(C_DOUBLE) :: fx(0:n1+1,0:n2-1,0:n3-1)
REAL(C_DOUBLE) :: fy(0:n1+1,0:n2-1,0:n3-1)
REAL(C_DOUBLE) :: fz(0:n1+1,0:n2-1,0:n3-1)

INTEGER ::  i,nb_procs,OMP_GET_NUM_THREADS
REAL :: t1,t2

INTEGER :: nb_periodes_initial
INTEGER :: nb_periodes_final
INTEGER :: nb_periodes_max
INTEGER :: nb_periodes_sec
INTEGER :: nb_periodes     
REAL ::  temps_elapsed  

      
 CHARACTER :: it_char
 INTEGER :: k
 CHARACTER(len=100) filename
      
!=================================================================
!                        Initialisations.
!=================================================================

nb_procs = 1

!$OMP PARALLEL
!$      nb_procs = OMP_GET_NUM_THREADS()
!$OMP END PARALLEL


write(*,*)'---------------------------'
write(*,*)'Number of processors :',nb_procs
write(*,*)'---------------------------'


!--------------FFTW OpenMP------------------------------
 itmax = fftw_init_threads()
 CALL fftw_plan_with_nthreads(nb_procs)
!-------------------------------------------------------

!-------------------------------------------------------
!        parameters of the DNS
!-------------------------------------------------------

 nu    = (1.0E-02)/4.0  ! viscosity
 dt    = 0.80E-03        ! time step        
 itmax = 10000        ! number of time step   

!-------------------------------------------------------
!       initialization of all constant and parameters
!-------------------------------------------------------

 time       = 0
 it         = 0
 nstat      = 0
 nfield     = 0
 inj_energy = 0.

 nw = (n1+2)*n2*n3
      
!-------------------------------------------------------
!          initialisation of wavenumbers
!-------------------------------------------------------

 CALL defk(n1,n2,n3,nh,kx,ky,kz,k2x,k2y,k2z,cz)

 CALL precal(n1,n2,n3,nh,nu,dt,k2x,k2y,k2z,eev1,eev2,eev3)

!-------------------------------------------------------
!          initialization of random number generator
!-------------------------------------------------------

 CALL randini

!-------------------------------------------------------
!                initialization of  FFTs
!-------------------------------------------------------

 CALL initfftw(n1,n2,n3,vx,vx,planfft,planifft,nb_procs)

!-------------------------------------------------------
!              initialization of arrays
!-------------------------------------------------------

 CALL initial(vox,nw,0.)
 CALL initial(voy,nw,0.)
 CALL initial(voz,nw,0.)
 CALL initial(fx,nw,0.)
 CALL initial(fy,nw,0.)
 CALL initial(fz,nw,0.)

!-------------------------------------------------------
!              Open files
!-------------------------------------------------------
      
 open(1, file="Results/results.txt", form="formatted", action="write")
      
 write(1,104) 'time','Re','Re_taylor','L','Lambda',&
              'eta','vrms','energy','dissipation','inj'
      
104   format(A,7x,A,9x,A,2x,A,10x,A,5x,A,8x,A,7x,A,2x,A,1x,A)


!-------------------------------------------------------
!   get velocity initial conditions 
!-------------------------------------------------------

 CALL rdmfld(n1,n2,n3,nh,vox,voy,voz,&
    kx,ky,kz,k2x,k2y,k2z)

 CALL divergence(n1,n2,n3,nh,vx,vy,vz,vox,voy,voz,&
                 kx,ky,kz,k2x,k2y,k2z)

 CALL trunck(n1,n2,n3,nh,vox,voy,voz,k2x,k2y,k2z,ktrunk)

 CALL dcopy(nw,vox,1,vx,1)
 CALL dcopy(nw,voy,1,vy,1)
 CALL dcopy(nw,voz,1,vz,1)

!-------------------------------------------------------
!            computation of non-linear term
!-------------------------------------------------------


 CALL nonlidns(n1,n2,n3,n,nh,vox,voy,voz,fx,fy,fz,dt,ktrunk,&
               k2x,k2y,k2z,kx,ky,kz,cfl,it,planfft,planifft)

 CALL dcopy(nw,vx,1,vox,1)
 CALL dcopy(nw,vy,1,voy,1)
 CALL dcopy(nw,vz,1,voz,1)

!=================================================================
!                         time stepping
!=================================================================


 CALL CPU_TIME(t1)
 CALL SYSTEM_CLOCK(COUNT_RATE=nb_periodes_sec, &
                   COUNT_MAX=nb_periodes_max)
 CALL SYSTEM_CLOCK(COUNT=nb_periodes_initial)

 DO WHILE (it.le.itmax)

   write(*,102)'time =',time,'it =',it,'dt =',dt,&
               'CFL adv =',cfl

!-------------------------------------------------------
!                  check divergence
!-------------------------------------------------------

  if (mod(it,20) .eq. 0) then
  CALL divergence(n1,n2,n3,nh,vox,voy,voz,vx,vy,vz,&
                  kx,ky,kz,k2x,k2y,k2z)
  endif

!-------------------------------------------------------
!               save field (in NetCDF)
!-------------------------------------------------------

!  if (mod(it,1000) .eq. 0) then
!    call ifft(vx,vx,planifft,n1,n2,n3)
!    call ifft(vy,vy,planifft,n1,n2,n3)
!    call ifft(vz,vz,planifft,n1,n2,n3)
!    call write_field(n1,n2,n3,nfield,time,vx,vy,vz)
!    call dcopy(nw,vox,1,vx,1)
!    call dcopy(nw,voy,1,vy,1)
!    call dcopy(nw,voz,1,vz,1)
!    nfield = nfield + 1
!  endif

!-------------------------------------------------------
!                     compute statistics
!-------------------------------------------------------

 if (mod(it,20) .eq. 0) then
         
   CALL  statistics(n1,n2,n3,nh,vx,vy,vz,&
               k2x,k2y,k2z,cz,nu,ktrunk,&
               eners,reynolds,reynolds_taylor,&
               integral_scale,taylor_scale,kol_scale,&
               vrms,energy,inj_energy,dissipation,&
               turnover_time)
               
   write(1, 103) time,reynolds,reynolds_taylor,integral_scale,taylor_scale,kol_scale,&
                 vrms,energy,dissipation,inj_energy

   write(filename,'(A,I4.4,A)') 'Results/energy_spectrum_',nstat,'.txt'
   open(2, file=TRIM(filename),form="formatted", status="new", action="write")

   do k=0,ktrunk
         write(2,200) real(k),eners(k)
   enddo
   nstat = nstat+1

  endif

!-------------------------------------------------------
!                     Runge-Kutta integration
!-------------------------------------------------------

  CALL runge(n1,n2,n3,n,nh,nw,vox,voy,voz,vx,vy,vz,&
           fx,fy,fz,dt,ktrunk,cfl,it,inj_energy,&
           kx,ky,kz,k2x,k2y,k2z,cz,eev1,eev2,eev3,eners,&
           planfft,planifft,time)

!-------------------------------------------------------
!                     time incrementation
!-------------------------------------------------------

  it    = it + 1
  time  = dt + time

!-------------------------------------------------------
!                     adapting time step
!-------------------------------------------------------

  if (it  .gt. 50) then
    dt = dt*0.5/cfl
    CALL precal(n1,n2,n3,nh,nu,dt,k2x,k2y,k2z,eev1,eev2,eev3)
  endif

 END DO

!=================================================================
!                    end  time stepping
!=================================================================

 CALL fftw_destroy_plan(planfft)
 CALL fftw_destroy_plan(planifft)


2 continue

 CALL CPU_TIME(t2)
 CALL SYSTEM_CLOCK(COUNT=nb_periodes_final)
 nb_periodes = nb_periodes_final - nb_periodes_initial
 IF (nb_periodes_final < nb_periodes_initial) THEN
   nb_periodes = nb_periodes + nb_periodes_max
 ENDIF
 temps_elapsed   =real(nb_periodes) / nb_periodes_sec
 write(*,*)'ELAPSED TIME :',temps_elapsed
 write(*,*)'CPU TIME :',t2-t1

 write(*,*)' '
 write(*,*)'END PROGRAM'
 write(*,*)' '

 stop

102 format(A6,e13.5,3x,A4,i7,3x,A9,e11.5,3x,A9,e11.5)

103 format(13(E10.4,X))

200 format(E15.9,x,E15.9) 

end
