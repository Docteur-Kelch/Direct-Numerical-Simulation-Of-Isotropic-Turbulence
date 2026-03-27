subroutine nonlidns(n1,n2,n3,n,nh,vx,vy,vz,fx,fy,fz,dt,ktrunk,&
      k2x,k2y,k2z,kx,ky,kz,cfl,it,&
      planfft,planifft)


!*****************************************************************
! Computation of non-linear term :
!
!           F(k,t) = Pij [V x W](k,t)
!
!*****************************************************************

use, intrinsic :: iso_c_binding 
implicit none

INTEGER :: n1,n2,n3,n,nh,ktrunk,it
REAL :: dt,cfl
INTEGER :: t,OMP_GET_THREAD_NUM

REAL :: kx(0:nh),ky(0:nh),kz(0:nh)
REAL :: k2x(0:nh),k2y(0:nh),k2z(0:nh)

REAL(C_DOUBLE) :: vx(0:n1+1,0:n2-1,0:n3-1)
REAL(C_DOUBLE) :: vy(0:n1+1,0:n2-1,0:n3-1)
REAL(C_DOUBLE) :: vz(0:n1+1,0:n2-1,0:n3-1)

REAL(C_DOUBLE) :: fx(0:n1+1,0:n2-1,0:n3-1)
REAL(C_DOUBLE) :: fy(0:n1+1,0:n2-1,0:n3-1)
REAL(C_DOUBLE) :: fz(0:n1+1,0:n2-1,0:n3-1)

type(C_PTR) :: planfft,planifft

REAL :: vmax(3),vvmax(0:n3-1,3),vlimit(3),vcfl(3)
INTEGER :: iz

! --> f = w(k)

 CALL rotv(n1,n2,n3,nh,vx,vy,vz,fx,fy,fz,kx,ky,kz)

! --> v =  u(x)

 CALL ifft(vx,vx,planifft,n1,n2,n3)
 CALL ifft(vy,vy,planifft,n1,n2,n3)
 CALL ifft(vz,vz,planifft,n1,n2,n3)

! --> check CFL

 if (mod(it,1) .eq. 0) then

!$OMP  PARALLEL SHARED(vvmax)
!$OMP DO SCHEDULE(RUNTIME)

 do iz=0,n3-1

  vvmax(iz,1) = maxval(abs(vx(:,:,iz:iz)))
  vvmax(iz,2) = maxval(abs(vy(:,:,iz:iz)))
  vvmax(iz,3) = maxval(abs(vz(:,:,iz:iz)))

 enddo

!$OMP END DO
!$OMP END PARALLEL 

 vmax(1) = maxval(vvmax(:,1))
 vmax(2) = maxval(vvmax(:,2))
 vmax(3) = maxval(vvmax(:,3))

 vlimit(1) = 2./(float(n1/2)*dt)
 vlimit(2) = 2./(float(n2/2)*dt)
 vlimit(3) = 2./(float(n3/2)*dt)

 vcfl(:) = vmax(:)/vlimit(:)

 cfl = maxval(vcfl)

 if (cfl .gt. 1.0) then
  write(*,*)' '
  write(*,*)'=================================='
  write(*,*)'  CFL advection too large :',cfl
  write(*,*)'=================================='
  write(*,*)' '
  stop
 endif

endif

! --> f =  w(x)

 CALL ifft(fx,fx,planifft,n1,n2,n3)
 CALL ifft(fy,fy,planifft,n1,n2,n3)
 CALL ifft(fz,fz,planifft,n1,n2,n3)

! --> f =  (u x w)(x)

 CALL vecpro(n1,n2,n3,vx,vy,vz,fx,fy,fz)

! --> f =  (u x w)(k)

 CALL fft(fx,fx,planfft,n1,n2,n3)
 CALL fft(fy,fy,planfft,n1,n2,n3)
 CALL fft(fz,fz,planfft,n1,n2,n3)

! --> truncation in Fourier space for k > ktrunc

 CALL trunck(n1,n2,n3,nh,fx,fy,fz,k2x,k2y,k2z,ktrunk)

! --> projection to remove pressure

 CALL project(n1,n2,n3,nh,fx,fy,fz,&
              kx,ky,kz,k2x,k2y,k2z)

102   format(A9,e11.5)

return
end
