subroutine initfftw(n1,n2,n3,a,ac,planfft,planifft,nb_procs)

use, intrinsic :: iso_c_binding 
implicit none
include 'fftw3.f03'

INTEGER n1,n2,n3,t,nb_procs
REAL(C_DOUBLE) :: a(0:n1+1,0:n2-1,0:n3-1)
COMPLEX(C_DOUBLE_COMPLEX) :: ac(0:n1/2,0:n2-1,0:n3-1)


type(C_PTR) :: planfft,planifft

!t = fftw_init_threads()
!CALL fftw_plan_with_nthreads(nb_procs)

planifft = fftw_plan_dft_c2r_3d(n3,n2,n1,ac,a, FFTW_MEASURE+FFTW_UNALIGNED)
planfft = fftw_plan_dft_r2c_3d(n3,n2,n1,a,ac, FFTW_MEASURE+FFTW_UNALIGNED)


return
end
