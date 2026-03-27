
subroutine statistics(n1,n2,n3,nh,vx,vy,vz,&
               k2x,k2y,k2z,cz,nu,ktrunk,&
               eners,reynolds,reynolds_taylor,&
               integral_scale,taylor_scale,kol_scale,&
               vrms,energy,inj_energy,dissipation,&
               turnover_time)

implicit none
INTEGER :: n1,n2,n3,nh,ktrunk
REAL :: inj_energy

COMPLEX :: vx(0:n1/2,0:n2-1,0:n3-1)
COMPLEX :: vy(0:n1/2,0:n2-1,0:n3-1)
COMPLEX :: vz(0:n1/2,0:n2-1,0:n3-1)

REAL ::   eners(0:nh)

REAL :: reynolds,reynolds_taylor
REAL :: integral_scale,taylor_scale,kol_scale,resolution
REAL :: vrms,energy,dissipation
REAL :: turnover_time

REAL ::  k2x(0:nh),k2y(0:nh),k2z(0:nh),cz(0:nh)
REAL ::  nu
REAL :: ks

INTEGER :: ix,iy,iz,id
REAL :: pi
REAL :: epsilon
REAL :: mod_ks,val,energy_sec,rh




epsilon = 1.E-22
pi = acos(-1.)

eners(:)=0.

energy_sec=0.

energy         = 0.
integral_scale = 0.
dissipation    = 0.
resolution     = 0.
taylor_scale   = 0.
vrms           = 0.
kol_scale      = 0.
resolution     = 0.
reynolds       = 0.
reynolds_taylor= 0.
turnover_time  = 0.
      
!+++++++++++++++++++++++++++++++++++++++++++++++++++++++
!  TO DO : program the computation of the statistics
!+++++++++++++++++++++++++++++++++++++++++++++++++++++++


!$OMP PARALLEL PRIVATE(ks,val,mod_ks,id)
!$OMP DO REDUCTION(+:energy,energy_sec,dissipation,eners)

do iz=0,n3-1
  do iy=0,n2-1
    do ix=0,n1/2-1

      ks=k2x(ix)+k2y(iy)+k2z(iz)
      mod_ks=sqrt(ks) + 1E-22
      id=int(mod_ks+0.5)
      
      val =cz(ix)*(&
     real(vx(ix,iy,iz))*real(vx(ix,iy,iz)) +&
      imag(vx(ix,iy,iz))*imag(vx(ix,iy,iz)) +&
     real(vy(ix,iy,iz))*real(vy(ix,iy,iz)) +&
      imag(vy(ix,iy,iz))*imag(vy(ix,iy,iz)) +&
     real(vz(ix,iy,iz))*real(vz(ix,iy,iz)) +&
      imag(vz(ix,iy,iz))*imag(vz(ix,iy,iz)) )
       
      energy  = energy + val
      energy_sec=energy_sec + val/mod_ks
      dissipation =dissipation + 2*nu*ks*val
      eners(id)=  eners(id) + val
      
    enddo
  enddo

enddo

!$OMP END PARALLEL 
!-------------------------------------------------------
! integral scale : 
!-------------------------------------------------------

integral_scale = (3.0*pi*energy_sec)/(4*energy)

!-------------------------------------------------------
! Taylor micro scale : 
!-------------------------------------------------------

  taylor_scale= sqrt(10.0*nu*energy/dissipation)
!-------------------------------------------------------
! Vrms:  
!-------------------------------------------------------

vrms=sqrt(2.0*energy/3.0)

!-------------------------------------------------------
! Turnover time:
!-------------------------------------------------------

 turnover_time=integral_scale/vrms
!-------------------------------------------------------
! Reynolds number (based on integral scale)
!-------------------------------------------------------

 reynolds=vrms*integral_scale/nu

!-------------------------------------------------------
! Reynolds number (based on Taylor scale)
!-------------------------------------------------------

 reynolds_taylor=vrms*taylor_scale/nu

!-------------------------------------------------------
! Kolmogorov scale: 
!-------------------------------------------------------

 kol_scale=((nu**3.0)/dissipation)**(0.25)

!-------------------------------------------------------
! Resolution check
!-------------------------------------------------------
rh=kol_scale*ktrunk
! -------------------------------------------------------------

print *,' '
write(*,13)'Viscosity....................:',nu
flush(6)
write(*,13)'Reynolds Number..............:',reynolds
write(*,13)'Taylor Reynolds Number.......:',reynolds_taylor
write(*,13)'integral scale...............:',integral_scale
write(*,13)'Taylor micro-scale...........:',taylor_scale
write(*,13)'Kolmogorov scale (1/kd)......:',kol_scale
write(*,13)'rms velocity.................:',vrms
write(*,13)'total kenetic energy.........:',energy
write(*,13)'energy dissipation ..........:',dissipation
write(*,13)'energy injection.............:',inj_energy
write(*,13)'turnover time................:',turnover_time
write(*,13)' Resolution check............:',rh

print *,' '

13    format(a30,1x,E15.9)

return
end
