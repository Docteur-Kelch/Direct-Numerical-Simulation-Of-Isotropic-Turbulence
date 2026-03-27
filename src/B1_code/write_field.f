
subroutine write_field(n1,n2,n3,nfield,time,vx,vy,vz)

use netcdf
implicit none


INTEGER :: n1,n2,n3,nfield
REAL :: time,argsave
REAL :: vx(n1+2,n2,n3),vy(n1+2,n2,n3),vz(n1+2,n2,n3)


INTEGER :: nid,field(3),status
INTEGER :: start(3),count(3),imap(3),stride(3)
INTEGER :: iddimx,iddimy,iddimz,idvx,idvy,idvz
character(len=3) numf


!====================================================================== 
!                         CREATE NetCDF FILE
!====================================================================== 

11   format(i3.3)

write(numf,11)nfield

status = nf90_create('FIELD-'//numf//'.nc',&
                   nf90_write,nid)
!status = nf90_create('testfield.nc',&
!                   nf90_write,nid)

if (status.ne.nf90_noerr) call handle_err(status)

write(*,*)'===> CREATE FILE : ',&
           'FIELD-'//numf//'.nc'
write(*,*)' '

! =============================== Dimension ===========================

status = nf90_def_dim(nid,'resolution_x',n1,iddimx)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_def_dim(nid,'resolution_y',n2,iddimy)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_def_dim(nid,'resolution_z',nf90_unlimited,iddimz)
if (status.ne.nf90_noerr) call handle_err(status)

! =============================== Variable ===========================

field(1)=iddimx
field(2)=iddimy
field(3)=iddimz

status = nf90_def_var(nid,'velocity_x',nf90_double,field,idvx)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_def_var(nid,'velocity_y',nf90_double,field,idvy)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_def_var(nid,'velocity_z',nf90_double,field,idvz)
if (status.ne.nf90_noerr) call handle_err(status)

! =============================== Attribut ===========================

status = nf90_put_att(nid,nf90_global,'Time',&
                        time)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_enddef(nid)

!====================================================================== 
!                         SAVE Velocity field
!====================================================================== 

stride(1)=1
stride(2)=1
stride(3)=1

imap(1)=1
imap(2)=imap(1)*(n1+2)
imap(3)=imap(2)*n2

start(1) = 1
start(2) = 1
start(3) = 1

count(1) = n1
count(2) = n2
count(3) = n3

status=nf90_put_var(nid,idvx,vx,start,count,stride,imap)
if (status.ne.nf90_noerr) call handle_err(status)

status=nf90_put_var(nid,idvy,vy,start,count,stride,imap)
if (status.ne.nf90_noerr) call handle_err(status)

status=nf90_put_var(nid,idvz,vz,start,count,stride,imap)
if (status.ne.nf90_noerr) call handle_err(status)


status = nf90_close(nid)

return
end subroutine write_field

!====================================================================== 

subroutine handle_err(status)
INTEGER :: status
print *,'NetCDF error: ',status
stop
return
end
