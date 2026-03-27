
subroutine eulero(n1,n2,n3,nh,vx,vy,vz,&
      fx,fy,fz,eev1,eev2,eev3,dt,&
      k2x,k2y,k2z,eners,ktrunk)

!******************************************
!
!  Euler at t with dt/2
!
!   ( v(n+1/2)-v(n) ) / (dt/2)  =  f( v(n) )
!
!******************************************

implicit none

INTEGER :: n1,n2,n3,nh,ktrunk

COMPLEX :: vx(0:n1/2 ,0:n2-1,0:n3-1)
COMPLEX :: vy(0:n1/2 ,0:n2-1,0:n3-1)
COMPLEX :: vz(0:n1/2 ,0:n2-1,0:n3-1)

COMPLEX :: fx(0:n1/2 ,0:n2-1,0:n3-1)
COMPLEX :: fy(0:n1/2 ,0:n2-1,0:n3-1)
COMPLEX :: fz(0:n1/2 ,0:n2-1,0:n3-1)

REAL :: eev1(0:nh),eev2(0:nh),eev3(0:nh)
REAL :: eners(0:nh)
REAL :: k2x(0:nh),k2y(0:nh),k2z(0:nh)

REAL :: dt

INTEGER :: ix,iy,iz 
REAL ::    expv,dth

dth = dt/2.

!$OMP  PARALLEL PRIVATE(expv)
!$OMP DO SCHEDULE(RUNTIME)

do iz=0,n3-1
  do iy=0,n2-1
    do ix=0,n1/2-1
      expv  = eev1(ix)*eev2(iy)*eev3(iz)
      vx(ix,iy,iz)=(vx(ix,iy,iz)+fx(ix,iy,iz)*dth)*expv
      vy(ix,iy,iz)=(vy(ix,iy,iz)+fy(ix,iy,iz)*dth)*expv
      vz(ix,iy,iz)=(vz(ix,iy,iz)+fz(ix,iy,iz)*dth)*expv

    enddo
  enddo
enddo

!$OMP END DO
!$OMP END PARALLEL 


return
end
