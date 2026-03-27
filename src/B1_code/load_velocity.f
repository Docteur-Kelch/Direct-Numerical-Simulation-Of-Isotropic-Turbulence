

subroutine load_velocity(vx,vy,vz,l1,l2,l3,nfield,time)
 

use netcdf
implicit none

integer l1,l2,l3,nfield
real vx(l1+2 ,l2,l3)
real vy(l1+2 ,l2,l3)
real vz(l1+2 ,l2,l3)
real time,argsave

integer status,iivx,iivy,iivz
integer iidimfx,iidimfy,iidimfz
integer lenghtx,lenghty,lenghtz
integer nncid
integer start(3),count(3),imap(3),stride(3)
 character(len=3) numf

! =============================== Open files =============================
11   format(i3.3)

write(numf,11)nfield

status = nf90_open('FIELD-'//numf//'.nc',nf90_nowrite,nncid)
if (status.ne.nf90_noerr) call handle_err(status)
print *,' '
print *,'---> READ VELOCITY FIELD #',&
 ' FROM FILE : FIELD-'//numf//'.nc'
print *,' '

! ============================= Check dimension ===========================

status = nf90_inq_dimid(nncid,'resolution_x',iidimfx)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_inquire_dimension(nncid,iidimfx,len = lenghtx)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_inq_dimid(nncid,'resolution_y',iidimfy)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_inquire_dimension(nncid,iidimfy,len = lenghty)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_inq_dimid(nncid,'resolution_z',iidimfz)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_inquire_dimension(nncid,iidimfz,len = lenghtz)
if (status.ne.nf90_noerr) call handle_err(status)

! =============================== Read field ==============================

stride(1)=1
stride(2)=1
stride(3)=1

imap(1)=1
imap(2)=imap(1)*(l1+2)
imap(3)=imap(2)*l2

start(1) = 1
start(2) = 1
start(3) = 1

count(1) = l1
count(2) = l2
count(3) = l3


status = nf90_inq_varid(nncid,'velocity_x',iivx)
if (status.ne.nf90_noerr) call handle_err(status)
status = nf90_get_var(nncid,iivx,vx,start,&
count,stride,imap)
if (status.ne.nf90_noerr) call handle_err(status)


status = nf90_inq_varid(nncid,'velocity_y',iivy)
if (status.ne.nf90_noerr) call handle_err(status)
status = nf90_get_var(nncid,iivy,vy,start,&
 count,stride,imap)
if (status.ne.nf90_noerr) call handle_err(status)


status = nf90_inq_varid(nncid,'velocity_z',iivz)
if (status.ne.nf90_noerr) call handle_err(status)
status = nf90_get_var(nncid,iivz,vz,start,&
 count,stride,imap)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_get_att(nncid,nf90_global,"Time",time)
if (status.ne.nf90_noerr) call handle_err(status)



status = nf90_close(nncid)



return
end

