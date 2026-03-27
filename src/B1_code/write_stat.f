subroutine write_stat(nh,eners,enert,enerf,&
   reynolds,reynolds_taylor,&
   integral_scale,taylor_scale,kol_scale,&
   vrms,energy,inj_energy,dissipation,&
   turnover_time,time,nstat,&
   nsid,iddims,idtims,idtime,idreyn,idreyn_tay,idinteg_sc,&
   idtayl_sc,idkolm_sc,idrms_vel,iddissip,idinj,idturn,idener,&
   idener_sp,idener_tr,idener_fl)

use netcdf
implicit none



INTEGER :: nh,nstat

REAL ::   eners(0:nh)
REAL ::   enert(0:nh)
REAL ::   enerf(0:nh)

REAL :: reynolds,reynolds_taylor
REAL :: integral_scale,taylor_scale,kol_scale
REAL :: vrms,energy,enstrophy,dissipation
REAL :: turnover_time,time,inj_energy

REAL ::   wavenumbers(0:nh)

INTEGER :: status,k
INTEGER :: spectr(2)
INTEGER :: start_sc(1),count_sc(1)
INTEGER :: start_sp(2),count_sp(2)

INTEGER :: nsid,iddims,idtims,idtime,idreyn,idreyn_tay,idinteg_sc
INTEGER :: idtayl_sc,idkolm_sc,idrms_vel,iddissip,idinj,idturn,idener
INTEGER :: idener_sp,idener_tr,idener_fl,idwn

character(len=10) :: buff

if (nstat .eq. 0) then 

!====================================================================== 
!                         CREATE NetCDF FILE
!====================================================================== 

status = nf90_create('STAT.nc',nf90_write,nsid)
if (status.ne.nf90_noerr) call handle_err(status)

! ---------------------------- Dimensions ----------------------------

status = nf90_def_dim(nsid,'dim_spectra',nh,iddims)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_def_dim(nsid,'dim_time',nf90_unlimited,idtims)
if (status.ne.nf90_noerr) call handle_err(status)

! --------------------------- Scalar Statistics -----------------------

status = nf90_def_var(nsid,'time',&
                    nf90_float,idtims,idtime)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_def_var(nsid,'reynolds',nf90_float,idtims,idreyn)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_def_var(nsid,'reynolds_taylor',nf90_float,idtims,&
                    idreyn_tay)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_def_var(nsid,'integral_scale',nf90_float,idtims,&
                    idinteg_sc)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_def_var(nsid,'taylor_scale',nf90_float,idtims,&
                    idtayl_sc)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_def_var(nsid,'kolmogorov_scale',nf90_float,idtims,&
                    idkolm_sc)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_def_var(nsid,'rms_velocity',nf90_float,idtims,&
                   idrms_vel)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_def_var(nsid,'energy',nf90_float,idtims,&
                    idener)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_def_var(nsid,'energy_dissipation',nf90_float,idtims,&
                   iddissip)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_def_var(nsid,'energy_injection',nf90_float,idtims,&
                     idinj)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_def_var(nsid,'turnover_time',&
                    nf90_float,idtims,idturn)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_def_var(nsid,'wavenumbers',nf90_float,&
                    iddims,idwn)
if (status.ne.nf90_noerr) call handle_err(status)


! --------------------------- Vector Statistics -----------------------

spectr(1)=iddims
spectr(2)=idtims


status = nf90_def_var(nsid,'energy_spectra',nf90_float,&
                    spectr,idener_sp)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_def_var(nsid,'energy_transfer',nf90_float,&
                    spectr,idener_tr)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_def_var(nsid,'energy_flux',nf90_float,&
                   spectr,idener_fl)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_enddef(nsid)

do k=0,nh 
wavenumbers(k) = float(k)
enddo

start_sc(1) = 1
count_sc(1) = nh

status = nf90_put_var(nsid,idwn,wavenumbers,start_sc,count_sc)
if (status.ne.nf90_noerr) call handle_err(status)

else

!====================================================================== 
!                         APPEND to NetCDF FILE
!====================================================================== 

!status = nf90_open('STAT.nc',nf90_write,nsid)
!if (status.ne.nf90_noerr) call handle_err(status)
! ---------------------------- Dimensions ----------------------------

status = nf90_inq_dimid(nsid,'dim_spectra',iddims)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_inq_dimid(nsid,'dim_time',idtims)
if (status.ne.nf90_noerr) call handle_err(status)


!status = nf90_inquire_dimension(nsid,idtims,buff,nstat)
!if (status.ne.nf90_noerr) call handle_err(status)


! --------------------------- Scalar Statistics -----------------------

status = nf90_inq_varid(nsid,'time',idtime)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_inq_varid(nsid,'reynolds',idreyn)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_inq_varid(nsid,'reynolds_taylor',idreyn_tay)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_inq_varid(nsid,'integral_scale',idinteg_sc)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_inq_varid(nsid,'taylor_scale',idtayl_sc)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_inq_varid(nsid,'kolmogorov_scale',idkolm_sc)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_inq_varid(nsid,'rms_velocity',idrms_vel)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_inq_varid(nsid,'energy',idener)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_inq_varid(nsid,'energy_dissipation',iddissip)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_inq_varid(nsid,'energy_injection',idinj)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_inq_varid(nsid,'turnover_time',idturn)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_inq_varid(nsid,'wavenumbers',idwn)
if (status.ne.nf90_noerr) call handle_err(status)

! --------------------------- Vector Statistics -----------------------

status = nf90_inq_varid(nsid,'energy_spectra',idener_sp)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_inq_varid(nsid,'energy_transfer',idener_tr)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_inq_varid(nsid,'energy_flux',idener_fl)
if (status.ne.nf90_noerr) call handle_err(status)

endif

!====================================================================== 
!                       WRITE in  NetCDF FILE
!====================================================================== 

nstat = nstat+1

start_sc(1) = nstat
count_sc(1) = 1

status = nf90_put_var(nsid,idtime,time,start_sc)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_put_var(nsid,idreyn,reynolds,start_sc)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_put_var(nsid,idreyn_tay,reynolds_taylor,start_sc)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_put_var(nsid,idinteg_sc,integral_scale,start_sc)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_put_var(nsid,idtayl_sc,taylor_scale,start_sc)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_put_var(nsid,idkolm_sc,kol_scale,start_sc)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_put_var(nsid,idrms_vel,vrms,start_sc)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_put_var(nsid,idener,energy,start_sc)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_put_var(nsid,iddissip,dissipation,start_sc)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_put_var(nsid,idinj,inj_energy,start_sc)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_put_var(nsid,idturn,turnover_time,start_sc)
if (status.ne.nf90_noerr) call handle_err(status)

start_sp(1) = 1
start_sp(2) = nstat

count_sp(1) = nh
count_sp(2) = 1

status = nf90_put_var(nsid,idener_sp,eners,&
                          start_sp,count_sp)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_put_var(nsid,idener_tr,enert,&
                          start_sp,count_sp)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_put_var(nsid,idener_fl,enerf,&
                          start_sp,count_sp)
if (status.ne.nf90_noerr) call handle_err(status)

status = nf90_sync(nsid)
if (status.ne.nf90_noerr) call handle_err(status)

return
end

!====================================================================== 

!subroutine handle_err(status)
!INTEGER :: status
!print *,'NetCDF error: ',status
!stop
!return
!end
