  subroutine runge(n1,n2,n3,n,nh,nw,vox,voy,voz,vx,vy,vz,&
           fx,fy,fz,dt,ktrunk,cfl,it,inj_energy,&
           kx,ky,kz,k2x,k2y,k2z,cz,eev1,eev2,eev3,eners,&
           planfft,planifft,time)

use, intrinsic :: iso_c_binding 
implicit none

INTEGER :: n1,n2,n3,n,nh,nw,ktrunk,it
REAL :: dt,cfl,inj_energy,time

REAL :: k2x(0:nh),k2y(0:nh),k2z(0:nh)
REAL :: kx(0:nh),ky(0:nh),kz(0:nh),cz(0:nh)
REAL :: eners(0:nh)

REAL ::  eev1(0:nh),eev2(0:nh),eev3(0:nh)

REAL :: vx(0:n1+1,0:n2-1,0:n3-1)
REAL :: vy(0:n1+1,0:n2-1,0:n3-1)
REAL :: vz(0:n1+1,0:n2-1,0:n3-1)

REAL :: vox(0:n1+1,0:n2-1,0:n3-1)
REAL :: voy(0:n1+1,0:n2-1,0:n3-1)
REAL :: voz(0:n1+1,0:n2-1,0:n3-1)

REAL :: fx(0:n1+1,0:n2-1,0:n3-1)
REAL :: fy(0:n1+1,0:n2-1,0:n3-1)
REAL :: fz(0:n1+1,0:n2-1,0:n3-1)

type(C_PTR) :: planfft,planifft

!----------------------------------------------------------------
!
!   Step 1a (Euler) :  (V(t+dt/2)-V(t))/(dt/2)  =  F(t)
!
! input:   vo = V(k,t)          output : vo = V(k,t+dt/2) 
!          f  = F(k,t)                   f  = F(k,t)   
!         [v  = V(k,t)]                 [v  = V(k,t)]   
!
!----------------------------------------------------------------

 CALL eulero(n1,n2,n3,nh,vox,voy,voz,fx,fy,fz,eev1,eev2,eev3,dt,k2x,k2y,k2z,eners,ktrunk)

!-----------------------------------------------------------------
!
!   Step 1b : computation of  F(t+dt/2)
!
! input:   vo = V(k,t+dt/2)       output : vo = dummy      
!          f  = F(k,t)                     f  = F(k,t+dt/2) 
!         [v  = V(k,t)]                   [v  = V(k,t)]   
!
!-----------------------------------------------------------------

 CALL nonlidns(n1,n2,n3,n,nh,vox,voy,voz,fx,fy,fz,dt,ktrunk,&
      k2x,k2y,k2z,kx,ky,kz,cfl,it,&
      planfft,planifft)

!------------------------------------------------------------------------
!
!   Step 2a (leap-frog) :  ( V(t+dt)-V(t) )/(dt)  =  F(t+dt/2) 
!
!  input: v  = V(k,t)              output :  v  = V(k,t+dt) 
!        [vo = dummy]                       [vo = dummy]
!        f  = F(k,t+dt/2)                    f  = F(k,t+dt/2)
!
!------------------------------------------------------------------------

 CALL leapfo(n1,n2,n3,nh,vx,vy,vz,fx,fy,fz,eev1,eev2,eev3,dt,k2x,k2y,k2z,eners,ktrunk)

!------------------------------------------------------------------------
!
!   Step 2b : put  V(k,t+dt) into  vo
!
! input:  v  = V(k,t+dt)            output : v  = V(k,t+dt) 
!        [f  = F(k,t+dt/2)]                 [f  = F(k,t+dt/2)]
!        [vo = dummy]                       [vo = V(k,t+dt)]
!------------------------------------------------------------------------

 CALL dcopy(nw,vx,1,vox,1)
 CALL dcopy(nw,vy,1,voy,1)
 CALL dcopy(nw,vz,1,voz,1)

!-------------------------------------------------------------------------
!
!   Step 2c  :  computation of  F(t+dt) for next time step
!
! input: vo = V(k,t+dt)                 output : vo = dummy
!        f  = F(k,t+dt/2)                        f  = F(k,t+dt) 
!       [v  = V(k,k+dt)]                        [v  = V(k,t+dt)]           
!
!-------------------------------------------------------------------------

 CALL nonlidns(n1,n2,n3,n,nh,vox,voy,voz,fx,fy,fz,dt,ktrunk,&
      k2x,k2y,k2z,kx,ky,kz,cfl,it,&
      planfft,planifft)

!-------------------------------------------------------------------------
!
!   Step 3a  :  force  V(k,t+dt)  
!
! input: v  = V(k,t+dt)                 Output : v  = V(k,t+dt) + forcing        
!       [f  = F(k,t+dt)]                        [f  = F(k,t+dt)]
!       [vo = dummy]                            [vo = dummy]
!
!-------------------------------------------------------------------------

 CALL force_velocity(n1,n2,n3,nh,vx,vy,vz,&
	             dt,cz,k2x,k2y,k2z,inj_energy,1.0)
                     
!-------------------------------------------------------------------------
!
!   Step 3b  :  put  V(k,t+dt)+forcing  into v
!
! input: vo = dummy                     output : vo = V(k,t+dt) + forcing
!       [v  = V(k,t+dt) + forcing]              [v  = V(k,t+dt) + forcing]        
!       [f  = F(k,t+dt)]                        [f  = F(k,t+dt)] 
!
!-------------------------------------------------------------------------

 CALL dcopy(nw,vx,1,vox,1)
 CALL dcopy(nw,vy,1,voy,1)
 CALL dcopy(nw,vz,1,voz,1)

return
end




