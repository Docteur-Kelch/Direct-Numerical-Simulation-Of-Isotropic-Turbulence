subroutine ifft(ac,a,plan,n1,n2,n3)

!**********************************************
! inverse fft 3D 
!***********************************************

 use, intrinsic :: iso_c_binding 
 implicit none
 include 'fftw3.f03'

 INTEGER :: n1,n2,n3
 type(C_PTR) :: plan
 REAL(C_DOUBLE)            :: a(0:n1+1,0:n2-1,0:n3-1)
 COMPLEX(C_DOUBLE_COMPLEX) :: ac(0:n1/2,0:n2-1,0:n3-1)
 REAL ::    fnorm

 CALL zerkam(ac,n1,n2,n3)
 CALL fftw_execute_dft_c2r(plan,ac,a)

return
end
