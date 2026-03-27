subroutine initial(a,n,val)

implicit none

REAL ::   val
REAL ::    a(n)
INTEGER :: n,i

!$OMP PARALLEL DO SCHEDULE(RUNTIME)

do i=1,n
  a(i)=val
enddo

!$OMP END PARALLEL DO

return
end
