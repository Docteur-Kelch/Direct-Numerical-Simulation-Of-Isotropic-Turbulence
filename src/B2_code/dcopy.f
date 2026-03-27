subroutine dcopy(n,a,incx,b,incy)

implicit none

REAL ::    a(n),b(n)
INTEGER :: n,incx,incy,i,m

m = mod(n,7)
if (M/=0) then
  do i=1,m
    b(i) = a(i)
  end do
  if (n<7) return
endif
m = m+1
!$OMP PARALLEL DO SCHEDULE(AUTO)
do i=m,n,7
  b(i)=a(i)
  b(i+1)=a(i+1)
  b(i+2)=a(i+2)
  b(i+3)=a(i+3)
  b(i+4)=a(i+4)
  b(i+5)=a(i+5)
  b(i+6)=a(i+6)
enddo
!$OMP END PARALLEL DO

return
end
