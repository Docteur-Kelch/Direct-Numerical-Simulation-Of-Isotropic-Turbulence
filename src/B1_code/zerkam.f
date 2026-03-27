
subroutine zerkam(z,l1,l2,l3)

IMPLICIT NONE

INTEGER :: l1,l2,l3
COMPLEX :: z(0:l1/2,0:l2-1,0:l3-1)
INTEGER :: i,j,k

!$OMP PARALLEL DO SCHEDULE(RUNTIME)
do j = 0,l2-1
  do i = 0,l1/2 
!    z(i,j,l3) =cmplx(0.,0.)
    z(i,j,l3/2)=cmplx(0.,0.)
  enddo
enddo
!$OMP END PARALLEL DO

!$OMP PARALLEL DO SCHEDULE(RUNTIME)
do k=0,l3-1
  do i=0,l1/2 
!    z(i,l2, k)=cmplx(0.,0.)
    z(i,l2/2,k)=cmplx(0.,0.)
  enddo
enddo
!$OMP END PARALLEL DO

!$OMP PARALLEL DO SCHEDULE(RUNTIME)
do k=0,l3-1
  do j=0,l2-1
    z(l1/2,j,k)=cmplx(0.,0.)
  enddo
enddo
!$OMP END PARALLEL DO

return
end
