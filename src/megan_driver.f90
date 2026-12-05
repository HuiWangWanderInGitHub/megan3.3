program main
   ! program:        MEGAN v3.3
   ! description:    biogenic VOCs emission model (by Alex Guenther)
   ! authors:        Alex Guenther, Ling Huang, Xuemei Wang, Jeff Willison, Hui Wang among others.
   ! programmed by:  Ramiro A. Espada (from Lakes Environmental Software), Hui Wang (UC Irvine)

   use netcdf   
   use ioapi_output_mod, only: write_output_file_ioapi
   use datetime_module, only: datetime, timedelta, strptime
   use megan_time, only: lai_period, weather_history, history_length
   use voc_mod   !megan module: (megan_voc)
   !use nox_mod   !megan module: (megan_nox)
   !use bdsnp    !megan module: (bdsnp_nox)
   use prep_megan
   use mcip_input
   
   implicit none

   !INCLUDE 'tables/MEGAN.EXT'           
   !tables to map megan species to chemical mechanism species
   INCLUDE 'SPC_NOCONVER.EXT'
   INCLUDE 'SPC_CB05.EXT'
   INCLUDE 'SPC_CB6.EXT'
   INCLUDE 'SPC_CBMZ.EXT'
   INCLUDE 'SPC_SAPRC99.EXT'
   INCLUDE 'SPC_SAPRC99Q.EXT'
   INCLUDE 'SPC_SAPRC99X.EXT'
   INCLUDE 'SPC_SAPRCII.EXT'
   INCLUDE 'SPC_SOAX.EXT'
   INCLUDE 'SPC_RADM2.EXT'
   INCLUDE 'SPC_RACM.EXT'
   INCLUDE 'SPC_CB6X.EXT'         ! new in MEGAN3
   INCLUDE 'SPC_CRIv2.EXT'        ! new in MEGAN3
   INCLUDE 'SPC_RACM2.EXT'        ! new in MEGAN3
   INCLUDE 'SPC_SAPRC07.EXT'      ! new in MEGAN3
   INCLUDE 'SPC_CB6r3ae7.EXT'     ! new in MEGAN3.2
   INCLUDE 'SPC_CB7.EXT'          ! new in MEGAN3.2
   INCLUDE 'SPC_SAPRC07T.EXT'     ! new in MEGAN3.3
   INCLUDE 'SPC_CB6_AE7.EXT'      ! new in MEGAN3.3
   INCLUDE 'SPC_CRACMM.EXT'       ! new in MEGAN3.3

   INCLUDE 'MAP_CV2CB05.EXT'
   INCLUDE 'MAP_CV2CB6.EXT'      
   INCLUDE 'MAP_CV2CBMZ.EXT'
   INCLUDE 'MAP_CV2SAPRC99.EXT'
   INCLUDE 'MAP_CV2SAPRC99Q.EXT'
   INCLUDE 'MAP_CV2SAPRC99X.EXT'
   INCLUDE 'MAP_CV2SAPRCII.EXT'
   INCLUDE 'MAP_CV2SOAX.EXT'
   INCLUDE 'MAP_CV2RADM2.EXT'
   INCLUDE 'MAP_CV2RACM.EXT'
   INCLUDE 'MAP_CV2CB6X.EXT'
   INCLUDE 'MAP_CV2CRIv2.EXT'
   INCLUDE 'MAP_CV2RACM2.EXT'
   INCLUDE 'MAP_CV2SAPRC07.EXT'
   INCLUDE 'MAP_CV2CB7.EXT'
   INCLUDE 'MAP_CV2CB6r3ae7.EXT'
   INCLUDE 'MAP_CV2SAPRC07T.EXT'     
   INCLUDE 'MAP_CV2CB6_AE7.EXT'      
   INCLUDE 'MAP_CV2CRACMM.EXT'       

   !Strucs/Extended Types
   type grid_type
       integer  :: gx0,gy0,nx,ny,nz,nt  !number of cells in x-y direction (ncols, nrows, nlevs, ntimes)
       real     :: dx,dy     
   end type grid_type

   !Variables: 
   integer :: iostat
   integer :: t,s
   integer :: ierr,lai_num

   type(grid_type) :: grid
   type(mcip_grid) :: cross_grid
   type(mcip_stream) :: surface_stream, layer_stream
   type(weather_history) :: history
   integer :: lai_days
   logical :: use_mcip

   !date-time vars:
   character(4) :: YYYY,current_year                           
   character(3) :: DDD,current_jday                            
   character(2) :: MM,DD,HH,current_day="99",current_month="99"
   character(len=19) :: current_date
   type(datetime)    :: current_date_s, end_date_s

   !input variables:
   character(19), allocatable, dimension(:) :: times                         !(t)     <- from wrfout
   real,    allocatable, dimension(:,:)     :: lon,lat                       ! grid cell centers
   real,    allocatable, dimension(:,:)     :: tmp,ppfd,u10,v10,pre,hum      ! current hourly fields
   real   , allocatable, dimension(:,:)     :: cell_area                     !(x,y)   <- from prep_megan
   integer, allocatable, dimension(:,:)     :: arid,non_arid,landtype        !(x,y)   <- from prep_megan
   real,    allocatable, dimension(:,:,:)   :: ctf,ef,ldf_in                 !(x,y,*) <- from prep_megan
   real,    allocatable, dimension(:,:)     :: laip,laic,ndep,fert                 !(x,y,t) <- from prep_megan

   !intermediate vars:
   logical :: dynamicExists= .false.
   logical :: staticExists = .false.
   logical :: griddescExists = .false.
   character(250)                      :: met_file                                  !path to current met file beeing reading
   real, allocatable, dimension(:,:)   :: wind                                      !(x,y,t) windspeed (from wrfout)
   real, allocatable, dimension(:,:)   :: tmp_min,tmp_max,wind_max,tmp_avg,ppfd_avg !(x,y) daily meteo vars
   real, allocatable :: tmp_240(:,:)

   !output vars:
   real,    allocatable, dimension(:,:,:,:) :: out_buffer,out_buffer_all,out_buffer_emis   !(x,y,nclass,t)

   !megan namelist variables:
   character(len=19) :: start_date, end_date

   character(len=20) :: mechanism='CB05'
   character(16)     :: met_format='WRF'
   character(250)    :: met_files=''          ! WRF files or MCIP METCRO2D
   character(250)    :: mcip_met3d_files='', mcip_grid_file='', wrf_static_file=''
   character(16)     :: mcip_temp_var='TEMP2'
   character(250)    :: grid_file, times_file=''
   character(250)    :: static_file ='prep_mgn_static.nc'  !prep-megan file1
   character(250)    :: dynamic_file='prep_mgn_dynamic.nc' !prep-megan file2
   logical           :: prep_megan_flag=.false.
   logical           ::       run_bdsnp=.false.
   character(len=16)  :: output_format='NETCDF'    ! NETCDF or IOAPI
   character(len=250) :: griddesc_file=''           ! IOAPI GRIDDESC path; required for IOAPI output
   character(len=16)  :: ioapi_gridname=''         ! grid name defined in griddesc_file
   character(len=250) :: output_dir='.'             ! output directory for both formats
   logical            :: write_megan_group=.true.   ! optional MEGAN-group diagnostic NetCDF
   !flower and litter emission flag; Hui Wang
   logical           :: run_flower=.false., run_litter=.false.

   !prep-megan namelist variables:
   character(200) :: eco_glb,ctf_glb='',lai_glb,clim_glb,land_glb,fert_glb,ndep_glb,GtEcoEF
   character(3)   :: nlai='12'
   real           :: lai_scale_factor=0.1
   !region defined parameters
   integer        :: x0=0,y0=0,ncolsin=0,nrowsin=0
   integer        :: idxs(4)

   !---read namelist variables and parameters
   namelist/megan_nl/start_date,end_date,met_format,met_files,wrf_static_file,&
                     mcip_grid_file,mcip_met3d_files,mcip_temp_var,&
                     mechanism,static_file,dynamic_file,prep_megan_flag,&
                     run_flower,run_litter,run_bdsnp,&
                     output_format,griddesc_file,ioapi_gridname,output_dir,write_megan_group
   namelist/prep_megan_nl/ nlai,lai_scale_factor,&
                          eco_glb,ctf_glb,lai_glb,&
                          GtEcoEF,ndep_glb,fert_glb,clim_glb,land_glb
   namelist/windowdefs/ x0,y0,ncolsin,nrowsin
   !reading megan namelist
   read(*,nml=megan_nl, iostat=iostat)
   if (iostat /= 0) error stop "Failed to read &megan_nl"
   !reading prep_megan namelist
   read(*,nml=prep_megan_nl, iostat=iostat)
   if (iostat /= 0) error stop "Failed to read &prep_megan_nl"

   select case (trim(adjustl(met_format)))
   case ('WRF','wrf')
      use_mcip = .false.
      grid_file = wrf_static_file
   case ('MCIP','mcip')
      use_mcip = .true.
      grid_file = mcip_grid_file
      if (grid_file == '') error stop "MCIP requires mcip_grid_file (GRIDCRO2D)"
   case default
      error stop "met_format must be WRF or MCIP"
   end select

   if (has_namelist_input()) then
      read(*,nml=windowdefs,iostat=iostat)
      if (iostat /= 0) error stop "Failed to read &windowdefs"
      if (min(x0,y0,ncolsin,nrowsin) < 1) error stop "&windowdefs requires positive x0, y0, ncolsin and nrowsin"
   else
      if (.not.use_mcip) error stop "WRF requires &windowdefs"
      call read_mcip_grid_size(grid_file,ncolsin,nrowsin)
      x0 = 1
      y0 = 1
   end if
   print '(" Meteorological input: ",a)', trim(met_format)
   print '(" Grid window (x0, y0, columns, rows):",4(1x,i0))', x0,y0,ncolsin,nrowsin

   ! Validate output configuration before doing the expensive MEGAN calculation.
   select case (trim(adjustl(output_format)))
   case ('NETCDF','netcdf','NetCDF')
      continue
   case ('IOAPI','ioapi','Ioapi')
      if (len_trim(griddesc_file) == 0) then
         write(*,*) 'megan: griddesc_file must be set when output_format=IOAPI.'
         stop
      end if
      inquire(file=trim(griddesc_file), exist=griddescExists)
      if (.not. griddescExists) then
         write(*,*) 'megan: GRIDDESC file not found: ', trim(griddesc_file)
         stop
      end if
      if (len_trim(ioapi_gridname) == 0) then
         write(*,*) 'megan: ioapi_gridname must be set when output_format=IOAPI.'
         stop
      end if
   case default
      write(*,*) 'megan: unknown output_format: ', trim(output_format)
      write(*,*) '       valid choices are NETCDF or IOAPI.'
      stop
   end select

   print '(/" Output settings:" )'
   print '("   format       : ",A)', trim(output_format)
   print '("   output_dir   : ",A)', trim(output_dir)
   if (trim(adjustl(output_format)) == 'IOAPI' .or. trim(adjustl(output_format)) == 'ioapi' .or. &
       trim(adjustl(output_format)) == 'Ioapi') then
      print '("   GRIDDESC     : ",A)', trim(griddesc_file)
      print '("   IOAPI grid   : ",A)', trim(ioapi_gridname)
   end if

   !prepare variables
   lai_num = atoi(nlai)
   if (lai_num < 1 .or. lai_num > 366) error stop 'nlai must be between 1 and 366'
   grid%gx0 = x0 
   grid%gy0 = y0 
   grid%nx  = ncolsin 
   grid%ny  = nrowsin
   idxs(1)  = x0 
   idxs(2)  = y0
   idxs(3)  = ncolsin 
   idxs(4)  = nrowsin
   !PREP-MEGAN-------------------------------------------------------------
   inquire(file=trim(static_file ), exist=staticExists) !check if prep_megan files already present
   inquire(file=trim(dynamic_file), exist=dynamicExists) !check if prep_megan files already present

   !if ( prep_megan_flag .or. (.not. fileExists) ) then
   if ( prep_megan_flag .or. .not. (staticExists .and. dynamicExists)) then
   
     print '("========================",/," Runing PREP-MEGAN")'
     if (ctf_glb == '') error stop "PREP requires ctf_glb with six canopy cover fields"
     call prep(grid_file,lai_num,lai_scale_factor,&
              eco_glb,ctf_glb,lai_glb,GtEcoEF,run_bdsnp,ndep_glb,fert_glb,clim_glb,land_glb,idxs, &
              use_mcip,static_file,dynamic_file)
   
     print '("Created ",a," and ",a)',trim(static_file),trim(dynamic_file)
     print '(a)', "Run again with prep_megan_flag=.false. to calculate emissions."
     stop
   end if

!MAIN ------------------------------------------------------------------
   print '(" ==========================" )' 
   print '("     ╔╦╗╔═╗╔═╗╔═╗╔╗╔       " )'
   print '("     ║║║║╣ ║ ╦╠═╣║║║       " )'
   print '("     ╩ ╩╚═╝╚═╝╩ ╩╝╚╝ (v3.3)" )'
   print '(" ==========================" )'
   !--------------------------------------------------------------------
   print '(/" Select chemical mechanism and species.. ")'
   call select_megan_mechanism(mechanism)
   print '("  - Mechanism: ",a,/,"  - Species: ",i0)', trim(mechanism), size(megan_names)
   print '(8(1x,a16))', megan_names
   !---
   print '(/" Read meteo grid parameters, coordinates, and times.. ")'
   if (met_files == '') error stop "Set met_files to the meteorology filename or template"
   if (use_mcip) then
      if (mcip_met3d_files == '') error stop "MCIP requires mcip_met3d_files (METCRO3D)"
      call read_mcip_grid(grid_file,idxs,cross_grid,lat,lon)
      grid%dx = real(cross_grid%cell(1))
      grid%dy = real(cross_grid%cell(2))
      call check_prep_grid(static_file)
      call check_prep_grid(dynamic_file)
   else
      met_file=update_filename(met_files,start_date)
      call get_grid_parameters(met_file,grid,lat,lon,times)
      times_file = met_file
   end if
   !--- 
   print '(/" Get static data.. ")'
   call get_static_data(grid)
   !print*,ldf_in
   !stop

   !--- Allocate output buffers
   allocate(out_buffer_all(grid%nx,grid%ny,NMGNSPC,0:23))       ! mechanism-species output [mol/s/cell]
   allocate(out_buffer(grid%nx,grid%ny,NCLASS,0:23))        !24)) !non-dimensional emision rates of each megan species categories
   allocate(out_buffer_emis(grid%nx,grid%ny,NCLASS,0:23))        !24)) !emission rates of each megan species categories
   !=== 
   print '(/" Init. temporal loop.. ")'

   current_date_s = strptime(start_date,'%Y-%m-%d %H:%M:%S')
   end_date_s     = strptime(  end_date,'%Y-%m-%d %H:%M:%S')
   allocate(tmp_avg(grid%nx,grid%ny),tmp_240(grid%nx,grid%ny),ppfd_avg(grid%nx,grid%ny))
   allocate(tmp_min(grid%nx,grid%ny),tmp_max(grid%nx,grid%ny),wind_max(grid%nx,grid%ny))
   call load_weather_history(current_date_s)
   
   do while ( current_date_s <= end_date_s )                                                !temporal loop
      current_date=current_date_s%strftime("%Y %m %d %j %H")
      read(current_date ,*) yyyy,mm,dd,ddd,hh                      !

      current_date=YYYY//"-"//MM//"-"//DD//" "//HH//":00:00"                              !get current date in format: %Y-%m-%d %H:%M:%S

      print*,"  Current date: ",current_date

      met_file=update_filename(met_files,current_date)                                    !update meteo file name/path according to current date-time

      if ( current_day /= DD .or. current_date_s == end_date_s ) then                     !when new day begins:

         if ( current_day /= "99" ) then
            !calculate the emission rates for MEGAN groups
            do s = 0,23
                out_buffer_emis(:,:,:,s) = out_buffer(:,:,:,s)*ef
            end do 
            if (write_megan_group) then
               call write_output_file_megan(grid,current_year,current_month,current_day)  !optional MEGAN-group diagnostic
            end if

            call mgn2mech(grid%nx,grid%ny,24,ef,out_buffer,out_buffer_all,cell_area)       !mechanism species [mol/s/cell]

            select case (trim(adjustl(output_format)))
            case ('NETCDF','netcdf','NetCDF')
               call write_output_file(grid,current_year,current_month,current_day,MECHANISM)
            case ('IOAPI','ioapi','Ioapi')
               call write_output_file_ioapi(grid%nx,grid%ny,grid%dx,grid%dy, &
                    current_year,current_jday,current_month,current_day, &
                    MECHANISM,griddesc_file,ioapi_gridname,output_dir,NMGNSPC,mech_spc, &
                    out_buffer_all)
            case default
               write(*,*) 'Unknown output_format: ', trim(output_format)
               write(*,*) 'Valid choices are NETCDF or IOAPI.'
               stop
            end select
            if ( current_date_s == end_date_s ) then
                 !deallocate(out_buffer)
                 deallocate(out_buffer_all)
                 deallocate(out_buffer_emis)
                 call close_stream(surface_stream)
                 call close_stream(layer_stream)
                 stop 'MEGAN finished succesfully.'
            end if
         endif

         if (run_bdsnp) call get_daily_soil_data(grid,DDD)
         call get_vegetation_data(grid,current_date_s,lai_num)
         out_buffer=0.0;out_buffer_all=0.0;out_buffer_emis=0.0!;times_array=""
      endif    
      current_day=DD;current_jday=DDD;current_month=MM;current_year=YYYY  !update current date
 
      if (.not.use_mcip) t = met_record(current_date_s,.true.)
      call get_hourly_data(grid,atoi(HH)+1,.false.)
      call history%averages(tmp,ppfd,wind,tmp_avg,tmp_240,ppfd_avg,tmp_min,tmp_max,wind_max)

      !----------------------                                                             !run megan_voc
      call megan_voc(atoi(yyyy),atoi(ddd),atoi(hh),      & !date: year, julian day, hour.
             grid%nx,grid%ny,lat,lon,                    & !dimensions (ncols,nrows) & coordinates
             tmp,ppfd,wind,pre,hum,                      & !Tmp.[ºK], Photosynthetic Photon Flux Density [W/m2], Wind spd.[m/s], Press.[Pa], Humdty.[m3/m3]
             laip, laic,                                 & !LAI (past) [1], LAI (current) [1]
             ctf, ef, ldf_in,                            & !Canopy type frac. [1], Emission Factors [ug m-2 h-1], light-dependent fraction [1]
             tmp_max,tmp_min,wind_max,tmp_avg,ppfd_avg,tmp_240,lai_days, &
             out_buffer(:,:,:,atoi(HH)),                 &
             run_flower,run_litter                  ) !Emis Flux array [mole m-2 s-1]
      call history%append(tmp,ppfd,wind)

      ! Soil NOx emissions are currently disabled and under development.

      current_date_s  = current_date_s + timedelta(hours=1)               !Define next expected date

   enddo!time loop

contains

   logical function has_namelist_input()
      ! Peek without backspacing stdin (it may be a pipe). Only blank lines
      ! and comments may precede EOF when the optional group is omitted.
      character :: c
      integer :: status
      has_namelist_input = .false.
      do
         read(*,'(a1,tl1)',advance='no',iostat=status) c
         if (is_iostat_end(status)) return
         if (is_iostat_eor(status)) cycle
         if (status /= 0) error stop "Error reading namelist input"
         select case (c)
         case (' ',achar(9),achar(13))
            read(*,'(a1)',advance='no') c
         case ('!')
            read(*,'()',iostat=status)
            if (is_iostat_end(status)) return
            if (status /= 0) error stop "Error reading namelist comment"
         case default
            has_namelist_input = .true.
            return
         end select
      end do
   end function

!UTILITIES -------------------------------------------------------------
   subroutine check(status)            !netcdf error-check function
     integer, intent(in) :: status
     if (status /= nf90_noerr) then
       write(*,*) nf90_strerror(status)
       error stop "netcdf error"
     end if
   end subroutine check
   
   integer function atoi(str)               !string -> int
     implicit none
     character(len=*), intent(in) :: str
     read(str,*) atoi
   end function
   character(len=20) function itoa(i)       !int -> string
      implicit none
      integer, intent(in) :: i
      !character(len=20) :: itoa
      write(itoa, '(i0)') i
      itoa = adjustl(itoa)
   end function
   character(len=16) function rtoa(r)       !real -> string
      implicit none
      real, intent(in) :: r
      !character(len=16) :: rtoa
      write(rtoa, '(F16.3)') r
      rtoa = adjustl(rtoa)
   end function
   
   !INPUT -----------------------------------------------------------------
   subroutine get_grid_parameters(meteo_file,g,lat,lon,times)
      implicit none
      character(250) ,intent(in)    :: meteo_file
      type(grid_type),intent(inout) :: g
      real, allocatable, dimension(:,:),intent(inout) :: lat,lon
      character(19), allocatable, intent(inout), dimension(:) :: times
      integer :: ncid,dimid,varid,time_len,i,t
      integer :: x_num,y_num
   
      !get parameters from meteo (WRF) file:
      call check(nf90_open(trim(meteo_file), nf90_nowrite, ncid ))
         !grid dimensions
         call check (nf90_inq_dimid(ncid,'west_east'  ,  dimId   ))
         call check (nf90_inquire_dimension(ncid, dimId,len=x_num ))
         if ((g%gx0 + g%nx -1) .gt. x_num) stop "Sub-domain exceeds the grid boundary on X (west_east) direction"
         call check (nf90_inq_dimid(ncid,'south_north',  dimId   ))
         call check (nf90_inquire_dimension(ncid, dimId,len=y_num ))
         if ((g%gy0 + g%ny -1) .gt. y_num) stop "Sub-domain exceeds the grid boundary on Y (south_north) direction"
         
   
         call check (nf90_inq_dimid(ncid,'bottom_top' ,  dimId   ))
         call check (nf90_inquire_dimension(ncid, dimId,len=g%nz ))
     
         call check (nf90_get_att(ncid, nf90_global, "DX", g%dx) )
         call check (nf90_get_att(ncid, nf90_global, "DY", g%dy) )
   
         !lat lon coordinates
         if (.not. allocated(lat)  ) allocate(lat(g%nx,g%ny))
         if (.not. allocated(lon)  ) allocate(lon(g%nx,g%ny))
         call check( nf90_inq_varid(ncId,'XLAT' , varId))
         call check( nf90_get_var(ncId, varId, lat, start=[g%gx0,g%gy0], count=[g%nx,g%ny]))
         call check( nf90_inq_varid(ncId,'XLONG', varId))
         call check( nf90_get_var(ncId, varId, lon, start=[g%gx0,g%gy0], count=[g%nx,g%ny]))
      call check(nf90_close(ncid))
      !Times array:
      call get_Times(meteo_file, Times)
      !print*,"nx, ny, nt, dx, dy, times: ",g%nx,g%ny,g%nt,g%dy,g%dy,times
   end subroutine
   
   subroutine get_Times(meteo_file,times)
      implicit none
      integer :: ncid,dimId,varId,nt,i,t
      character(250) ,intent(in)                              :: meteo_file
      character(19), allocatable, intent(inout), dimension(:) :: times
   
      call check(nf90_open(trim(meteo_file), nf90_nowrite, ncid ))
          !date and time data
          call check (nf90_inq_dimid(ncid,'Time'       ,  dimId   ))
          call check (nf90_inquire_dimension(ncid, dimId, len=nt ))
          if (allocated(times)) deallocate(times)
          allocate(times(nt))
          call check( nf90_inq_varid(ncId,'Times', varId)); call check(nf90_get_var(ncId, varId, times ))
          do t=1,nt
             i=scan(Times(t),'_')!index(Times(t),'_')
             if (i > 0) Times(t)(i:i)=' '
          enddo
      call check(nf90_close(ncid))
   end subroutine
   
   character(250) function update_filename(file_names, idate)
       !update file name according to flags. if no flags do nothing
       implicit none
       character(len=*),intent(in) :: file_names
       character(len=*),intent(in) :: idate
       update_filename = file_names
       call substitute(update_filename,'<date>',idate(1:10))
       call substitute(update_filename,'<time>',idate(12:19))
       call substitute(update_filename,'<YYYYMMDD>',idate(1:4)//idate(6:7)//idate(9:10))
   end function
   
   subroutine substitute(path,token,value)
      character(*), intent(inout) :: path
      character(*), intent(in) :: token,value
      integer :: pos
      do
         pos = index(path,token)
         if (pos == 0) exit
         if (len_trim(path)-len(token)+len(value) > len(path)) error stop "Expanded met filename too long"
         path = path(:pos-1)//value//path(pos+len(token):)
      end do
   end subroutine

   subroutine check_prep_grid(path)
      character(*), intent(in) :: path
      integer :: ncid,id,length
      real, allocatable :: coord(:,:)
      call check(nf90_open(path,nf90_nowrite,ncid))
      call check(nf90_inq_dimid(ncid,'west_east',id))
      call check(nf90_inquire_dimension(ncid,id,len=length))
      if (length /= grid%nx) error stop "PREP column count differs from the MCIP window"
      call check(nf90_inq_dimid(ncid,'south_north',id))
      call check(nf90_inquire_dimension(ncid,id,len=length))
      if (length /= grid%ny) error stop "PREP row count differs from the MCIP window"
      allocate(coord(grid%nx,grid%ny))
      call check(nf90_inq_varid(ncid,'lat',id))
      call check(nf90_get_var(ncid,id,coord))
      if (.not.all(abs(coord-lat) < 0.001)) then
         write(*,*) trim(path),' latitude differs from GRIDCRO2D window'
         error stop 1
      end if
      call check(nf90_inq_varid(ncid,'lon',id))
      call check(nf90_get_var(ncid,id,coord))
      if (.not.all(abs(modulo(coord-lon+180.,360.)-180.) < 0.001)) then
         write(*,*) trim(path),' longitude differs from GRIDCRO2D window'
         error stop 1
      end if
      call check(nf90_close(ncid))
   end subroutine

   subroutine get_static_data(g) 
     implicit none
     type(grid_type) :: g
     integer         :: i,j,k
     integer         :: ncid, var_id
     character(len=10),dimension(19) :: ef_vars=["EF_ISOP   ", "EF_MBO    ", "EF_MT_PINE",&
                                                 "EF_MT_ACYC", "EF_MT_CAMP", "EF_MT_SABI",&
                                                 "EF_MT_AROM", "EF_NO     ", "EF_SQT_HR ",&
                                                 "EF_SQT_LR ", "EF_MEOH   ", "EF_ACTO   ",&
                                                 "EF_ETOH   ", "EF_ACID   ", "EF_LVOC   ",&
                                                 "EF_OXPROD ", "EF_STRESS ", "EF_OTHER  ",&
                                                 "EF_CO     "]
     character(len=5),dimension(4)   :: ldf_vars=["LDF03","LDF04","LDF05","LDF06"]
   
     !Allocation of variables to use
     allocate(      cell_area(g%nx,g%ny)        )
     allocate(      ef(g%nx,g%ny,size( ef_vars)))
     allocate(  ldf_in(g%nx,g%ny,size(ldf_vars)))
     allocate(     ctf(g%nx,g%ny,NRTYP         ))
   
     if ( run_bdsnp ) then
        allocate(    arid(g%nx,g%ny            ))
        allocate(non_arid(g%nx,g%ny            ))
        allocate(landtype(g%nx,g%ny            ))
        print '("   Reading: ",A50)',trim(static_file)//":LAND" !static_file !land_file !debug
        !LAND                                                                               
        call check(nf90_open(trim(static_file), nf90_nowrite, ncid ))
           call check( nf90_inq_varid(ncid,'LANDTYPE', var_id ))
           call check( nf90_get_var(ncid, var_id, LANDTYPE ))

           call check( nf90_inq_varid(ncid,'ARID'    , var_id ))
           call check( nf90_get_var(ncid, var_id, ARID     ))

           call check( nf90_inq_varid(ncid,'NONARID' , var_id ))
           call check( nf90_get_var(ncid, var_id, NON_ARID ))
        call check(nf90_close(ncid))
     endif
     !CTS, EFS, LDF 
      print '("   Reading: ",A50)',trim(static_file) !debug
     call check(nf90_open(trim(static_file), nf90_nowrite, ncid ))
         call check( nf90_inq_varid(ncid,'cell_area', var_id ))
         call check( nf90_get_var(ncid,var_id,cell_area))

         call check( nf90_inq_varid(ncid,'CTF', var_id ))
         call check( nf90_get_var(ncid,var_id,CTF,[1,1,1],[g%nx,g%ny,NRTYP]))

         call check( nf90_inq_varid(ncid,"EFS", var_id ))
         call check( nf90_get_var(ncid, var_id , ef ))   !new v3.3
       
         call check( nf90_inq_varid(ncid,"LDF", var_id ))
         call check( nf90_get_var(ncid, var_id , ldf_in ))  !new v3.3
     call check(nf90_close(ncid))
   
   end subroutine
   
   integer function met_record(stamp,required) result(record)
      type(datetime), intent(in) :: stamp
      logical, intent(in) :: required
      logical :: exists
      character(19) :: at_time
      at_time = stamp%strftime('%Y-%m-%d %H:%M:%S')
      met_file = update_filename(met_files,at_time)
      if (.not.required) then
         inquire(file=met_file,exist=exists)
         record = 0
         if (.not.exists) return
      end if
      if (use_mcip) then
         record = surface_record(surface_stream,met_file,cross_grid,stamp%getYear()*1000+stamp%yearday(), &
                                 stamp%getHour()*10000,required)
      else
         if (met_file /= times_file) then
            call get_Times(met_file,times)
            times_file = met_file
         end if
         record = findloc(times == at_time,.true.,dim=1)
         if (record == 0 .and. required) then
            write(*,*) 'Missing WRF time ',at_time,' in ',trim(met_file)
            error stop 1
         end if
      end if
   end function

   subroutine load_weather_history(start)
      type(datetime), intent(in) :: start
      type(datetime) :: stamp
      integer :: lag, available
      ! Probe consecutive surface timestamps, then read them oldest first.
      do lag=1,history_length
         stamp = start - timedelta(hours=lag)
         if (met_record(stamp,.false.) == 0) exit
      end do
      available = lag-1
      do lag=available,1,-1
         stamp = start - timedelta(hours=lag)
         t = met_record(stamp,.true.)
         call get_hourly_data(grid,stamp%getHour()+1,.true.)
         call history%append(tmp,ppfd,wind)
      end do
      print '(a,i0,a)', 'Meteorological history: ',history%count,' consecutive hours before start'
   end subroutine

   subroutine get_hourly_data(g,h,history_only)
     type(grid_type), intent(in) :: g
     integer,intent(in) :: h
     logical,intent(in) :: history_only
     integer :: ncid,var_id

     if (.not. allocated(tmp)  ) allocate(  tmp(g%nx,g%ny))
     if (.not. allocated(ppfd) ) allocate( ppfd(g%nx,g%ny))
     if (.not. allocated(pre)  ) allocate(  pre(g%nx,g%ny))
     if (.not. allocated(hum)  ) allocate(  hum(g%nx,g%ny))
     if (.not. allocated(wind) ) allocate( wind(g%nx,g%ny))
     if (use_mcip) then
        if (history_only) then
           call read_surface_fields(surface_stream,t,trim(mcip_temp_var),g%gx0,g%gy0,tmp,ppfd,wind)
        else
           call read_mcip_hour(surface_stream,layer_stream,met_file,update_filename(mcip_met3d_files,current_date), &
                trim(mcip_temp_var),cross_grid,g%gx0,g%gy0,atoi(yyyy)*1000+atoi(ddd),(h-1)*10000, &
                tmp,ppfd,wind,pre,hum)
        end if
     else
        if (.not.allocated(u10)) allocate(u10(g%nx,g%ny),v10(g%nx,g%ny))
        call check(nf90_open(trim(met_file), nf90_nowrite, ncid ))
          print*, '(Reading: U10)'
          call check( nf90_inq_varid(ncid,'U10'   , var_id))
          call check( nf90_get_var(ncid, var_id,  U10, start=[g%gx0,g%gy0,t], count=[g%nx,g%ny,1]  ))

          print*, '(Reading: V10)'
          call check( nf90_inq_varid(ncid,'V10'   , var_id))
          call check( nf90_get_var(ncid, var_id,  V10, start=[g%gx0,g%gy0,t], count=[g%nx,g%ny,1]  ))

          print*, '(Reading: T2)'
          call check( nf90_inq_varid(ncid,'T2'    , var_id))
          call check( nf90_get_var(ncid, var_id,  TMP, start=[g%gx0,g%gy0,t], count=[g%nx,g%ny,1]  ))

          print*, '(Reading: SWDOWN)'
          call check( nf90_inq_varid(ncid,'SWDOWN', var_id))
          call check( nf90_get_var(ncid, var_id,  PPFD, start=[g%gx0,g%gy0,t], count=[g%nx,g%ny,1]  ))

          if (.not.history_only) then
             call check(nf90_inq_varid(ncid,'PSFC',var_id))
             call check(nf90_get_var(ncid,var_id,pre,start=[g%gx0,g%gy0,t],count=[g%nx,g%ny,1]))
             call check(nf90_inq_varid(ncid,'Q2',var_id))
             call check(nf90_get_var(ncid,var_id,hum,start=[g%gx0,g%gy0,t],count=[g%nx,g%ny,1]))
          end if

        call check(nf90_close(ncid))
        wind = sqrt(u10*u10 + v10*v10)
     end if

     ! Incident shortwave [W m-2] to PPFD [umol photons m-2 s-1].
     ppfd=ppfd*4.5*0.5
   
   end subroutine
   
   subroutine get_daily_soil_data(g,DDD)
      implicit none
      type(grid_type), intent(in) :: g
      character(len=3),intent(in) :: DDD                      
      integer ::ncid,var_id
      !@DEBUG   integer :: t_dim_id,x_dim_id,y_dim_id,k !debug
     
      if (.not.allocated(fert)) allocate(fert(g%nx,g%ny))
      call check(nf90_open(trim(dynamic_file),nf90_nowrite,ncid))
      call check(nf90_inq_varid(ncid,'FERT'//DDD,var_id))
      call check(nf90_get_var(ncid,var_id,fert))
      call check(nf90_close(ncid))
   end subroutine
   
   subroutine get_vegetation_data(g,stamp,nlai)
     implicit none
     type(grid_type)   :: g
     type(datetime), intent(in) :: stamp
     integer, intent(in) :: nlai
     integer :: ncid,var_id,indx,previous,ndims,dimids(nf90_max_var_dims),records
     call lai_period(stamp,nlai,indx,previous,lai_days)
   
     print '(a,i0,a,i0,a,i0)', 'LAI record ',indx,', previous ',previous,', period days ',lai_days
     if (.not. allocated(laip) ) then; allocate( laip(g%nx,g%ny));endif
     if (.not. allocated(laic) ) then; allocate( laic(g%nx,g%ny));endif
     call check(nf90_open( trim(dynamic_file), nf90_nowrite, ncid ))
          call check( nf90_inq_varid(ncid,'LAI', var_id ))
          call check(nf90_inquire_variable(ncid,var_id,ndims=ndims,dimids=dimids))
          if (ndims /= 3) error stop 'PREP LAI must have three dimensions'
          call check(nf90_inquire_dimension(ncid,dimids(3),len=records))
          if (records /= nlai) error stop 'nlai differs from the LAI record count in dynamic_file'
          call check( nf90_get_var(ncid, var_id, laic, [1,1,indx], [g%nx,g%ny,1]   ))
          call check(nf90_get_var(ncid,var_id,laip,[1,1,previous],[g%nx,g%ny,1]))
     call check(nf90_close(ncid))
     if ( run_bdsnp ) then
        if (.not. allocated(ndep)) then; allocate(ndep(g%nx,g%ny));endif
        call check(nf90_open( trim(dynamic_file), nf90_nowrite, ncid ))
           call check( nf90_inq_varid(ncid,'NITROGEN'//MM, var_id ))
           call check( nf90_get_var(ncid, var_id , NDEP ))
        call check(nf90_close(ncid))
     endif
   end subroutine
   
   !OUTPUT ----------------------------------------------------------------
   subroutine write_output_file_megan(g, yyyy, mm, dd)
     implicit none
     type(grid_type), intent(in) :: g
     character(len=4), intent(in) :: yyyy
     character(len=2), intent(in) :: mm, dd
   
     integer :: ncid, t_dim_id, x_dim_id, y_dim_id, str_dim_id
     integer :: var_id_lat, var_id_lon, var_id_area, var_id_time, k,t
     integer, allocatable :: var_id_mech(:)
     character(len=50) :: out_file
     character(len=10) :: current_date
     real, allocatable :: temp(:,:,:)
   
     allocate(temp(g%nx, g%ny,24))
     allocate(var_id_mech(nclass))
   
     current_date = yyyy // "-" // mm // "-" // dd
     if (trim(output_dir) == '' .or. trim(output_dir) == '.') then
       out_file = "emis_bio_" // current_date // "_MEGAN_Group.nc"
     else
       out_file = trim(output_dir)//"/emis_bio_" // current_date // "_MEGAN_Group.nc"
     end if
     print '(/" writing out file: ",a/)', trim(out_file)
   
     temp = 0.0
     ! create and define netcdf file
     call check(nf90_create(trim(out_file), nf90_clobber, ncid))
   
     call check(nf90_def_dim(ncid, "datestrlen", 19, str_dim_id))
     call check(nf90_def_dim(ncid, "time", 24, t_dim_id))
     call check(nf90_def_dim(ncid, "west_east", g%nx, x_dim_id))
     call check(nf90_def_dim(ncid, "south_north", g%ny, y_dim_id))
   
     ! define variables explicitly
     call check(nf90_def_var(ncid, "lat", nf90_float, [x_dim_id, y_dim_id], var_id_lat))
     call check(nf90_put_att(ncid, var_id_lat, "units", "degrees_north"))
     call check(nf90_put_att(ncid, var_id_lat, "long_name", "latitude"))
   
     call check(nf90_def_var(ncid, "lon", nf90_float, [x_dim_id, y_dim_id], var_id_lon))
     call check(nf90_put_att(ncid, var_id_lon, "units", "degrees_east"))
     call check(nf90_put_att(ncid, var_id_lon, "long_name", "longitude"))
   
     call check(nf90_def_var(ncid, "cell_area", nf90_float, [x_dim_id, y_dim_id], var_id_area))
     call check(nf90_put_att(ncid, var_id_area, "units", "m2"))
     call check(nf90_put_att(ncid, var_id_area, "long_name", "longitude"))
   
   
     call check(nf90_def_var(ncid, "time", nf90_int, [t_dim_id], var_id_time))
     call check(nf90_put_att(ncid, var_id_time, "units", &
                "seconds since "//current_date//" 00:00:00 utc"))
     call check(nf90_put_att(ncid, var_id_time, "long_name", "time"))
     call check(nf90_put_att(ncid, var_id_time, "axis", "t"))
     call check(nf90_put_att(ncid, var_id_time, "calendar", "standard"))
     call check(nf90_put_att(ncid, var_id_time, "standard_name", "time"))
   
     do k = 1, nclass
       call check(nf90_def_var(ncid, trim(mgn_spc(k)), nf90_float, &
                               [x_dim_id, y_dim_id, t_dim_id], var_id_mech(k)))
       call check(nf90_put_att(ncid, var_id_mech(k), "units", "nmole m-2 s-1"))
       call check(nf90_put_att(ncid, var_id_mech(k), "var_desc", &
                               trim(mgn_spc(k))//" emission rate"))
     end do
   
     call check(nf90_enddef(ncid))
   
     ! write data directly (no reopening)
     call check(nf90_put_var(ncid, var_id_lat,  lat))
     call check(nf90_put_var(ncid, var_id_lon,  lon))
     call check(nf90_put_var(ncid, var_id_area, cell_area))
     call check(nf90_put_var(ncid, var_id_time, [(3600*(k-1), k=1,24)]))
   
     do k = 1, nclass
       print*, "writing species:", trim(mgn_spc(k))
       temp(:,:,:) = out_buffer_emis(:,:,k,:)
       call check(nf90_put_var(ncid, var_id_mech(k), temp))
     end do
   
     call check(nf90_close(ncid))
   
     deallocate(var_id_mech)
     deallocate(temp)
   end subroutine write_output_file_megan
   
   subroutine write_output_file(g, yyyy, mm, dd, mechanism)
     implicit none
     type(grid_type), intent(in) :: g
     character(len=20), intent(in) :: mechanism
     character(len=4), intent(in) :: yyyy
     character(len=2), intent(in) :: mm, dd
   
     integer :: ncid, t_dim_id, x_dim_id, y_dim_id, str_dim_id
     integer :: var_id_lat, var_id_lon, var_id_area, var_id_time, k,t
     integer, allocatable :: var_id_mech(:)
     character(len=50) :: out_file
     character(len=10) :: current_date
     real, allocatable :: temp(:,:,:)
   
     allocate(temp(g%nx, g%ny,24))
     allocate(var_id_mech(nmgnspc))
   
     current_date = yyyy // "-" // mm // "-" // dd
     if (trim(output_dir) == '' .or. trim(output_dir) == '.') then
       out_file = "emis_bio_" // current_date // "_" // trim(mechanism) // ".nc"
     else
       out_file = trim(output_dir)//"/emis_bio_" // current_date // "_" // trim(mechanism) // ".nc"
     end if
     print '(/" writing out file: ",a/)', trim(out_file)
   
     temp = 0.0
     ! create and define netcdf file
     call check(nf90_create(trim(out_file), nf90_clobber, ncid))
   
     call check(nf90_def_dim(ncid, "datestrlen", 19, str_dim_id))
     call check(nf90_def_dim(ncid, "time", 24, t_dim_id))
     call check(nf90_def_dim(ncid, "west_east", g%nx, x_dim_id))
     call check(nf90_def_dim(ncid, "south_north", g%ny, y_dim_id))
   
     ! define variables explicitly
     call check(nf90_def_var(ncid, "lat", nf90_float, [x_dim_id, y_dim_id], var_id_lat))
     call check(nf90_put_att(ncid, var_id_lat, "units", "degrees_north"))
     call check(nf90_put_att(ncid, var_id_lat, "long_name", "latitude"))
   
     call check(nf90_def_var(ncid, "lon", nf90_float, [x_dim_id, y_dim_id], var_id_lon))
     call check(nf90_put_att(ncid, var_id_lon, "units", "degrees_east"))
     call check(nf90_put_att(ncid, var_id_lon, "long_name", "longitude"))
   
     call check(nf90_def_var(ncid, "cell_area", nf90_float, [x_dim_id, y_dim_id], var_id_area))
     call check(nf90_put_att(ncid, var_id_area, "units", "m2"))
     call check(nf90_put_att(ncid, var_id_area, "long_name", "longitude"))
   
   
     call check(nf90_def_var(ncid, "time", nf90_int, [t_dim_id], var_id_time))
     call check(nf90_put_att(ncid, var_id_time, "units", &
                "seconds since "//current_date//" 00:00:00 utc"))
     call check(nf90_put_att(ncid, var_id_time, "long_name", "time"))
     call check(nf90_put_att(ncid, var_id_time, "axis", "t"))
     call check(nf90_put_att(ncid, var_id_time, "calendar", "standard"))
     call check(nf90_put_att(ncid, var_id_time, "standard_name", "time"))
   
     do k = 1, nmgnspc
       call check(nf90_def_var(ncid, trim(mech_spc(k)), nf90_float, &
                               [x_dim_id, y_dim_id, t_dim_id], var_id_mech(k)))
       call check(nf90_put_att(ncid, var_id_mech(k), "units", "mole s-1"))
       call check(nf90_put_att(ncid, var_id_mech(k), "var_desc", &
                               trim(mech_spc(k))//" emission rate"))
     end do
   
     call check(nf90_enddef(ncid))
   
     ! write data directly (no reopening)
     call check(nf90_put_var(ncid, var_id_lat,  lat))
     call check(nf90_put_var(ncid, var_id_lon,  lon))
     call check(nf90_put_var(ncid, var_id_area, cell_area))
     call check(nf90_put_var(ncid, var_id_time, [(3600*(k-1), k=1,24)]))
   
     do k = 1, nmgnspc
       print*, "writing species:", trim(mech_spc(k))
       temp(:,:,:) = out_buffer_all(:,:,k,:)
       call check(nf90_put_var(ncid, var_id_mech(k), temp))
     end do
   
     call check(nf90_close(ncid))
   
     deallocate(var_id_mech)
     deallocate(temp)
   end subroutine write_output_file
   
   
   !CHEM MECHANISM --------------------------------------------------------
   subroutine select_megan_mechanism(name)
     character(len=*), intent(in) :: name

     select case (trim(name))
     case ('CB05')
       call set_mechanism_tables(spmh_map_cb05, mech_map_cb05, conv_fac_cb05, &
                                 mech_spc_cb05, mech_mwt_cb05)
     case ('CB6')
       call set_mechanism_tables(spmh_map_cb6, mech_map_cb6, conv_fac_cb6, &
                                 mech_spc_cb6, mech_mwt_cb6)
     case ('CB6_ae7')
       call set_mechanism_tables(spmh_map_cb6_ae7, mech_map_cb6_ae7, conv_fac_cb6_ae7, &
                                 mech_spc_cb6_ae7, mech_mwt_cb6_ae7)
     case ('CB6r3ae7')
       call set_mechanism_tables(spmh_map_cb6r3ae7, mech_map_cb6r3ae7, conv_fac_cb6r3ae7, &
                                 mech_spc_cb6r3ae7, mech_mwt_cb6r3ae7)
     case ('CB6X')
       call set_mechanism_tables(spmh_map_cb6x, mech_map_cb6x, conv_fac_cb6x, &
                                 mech_spc_cb6x, mech_mwt_cb6x)
     case ('CB7')
       call set_mechanism_tables(spmh_map_cb7, mech_map_cb7, conv_fac_cb7, &
                                 mech_spc_cb7, mech_mwt_cb7)
     case ('CBMZ')
       call set_mechanism_tables(spmh_map_cbmz, mech_map_cbmz, conv_fac_cbmz, &
                                 mech_spc_cbmz, mech_mwt_cbmz)
     case ('SAPRC07')
       call set_mechanism_tables(spmh_map_saprc07, mech_map_saprc07, conv_fac_saprc07, &
                                 mech_spc_saprc07, mech_mwt_saprc07)
     case ('SAPRC07T')
       call set_mechanism_tables(spmh_map_saprc07t, mech_map_saprc07t, conv_fac_saprc07t, &
                                 mech_spc_saprc07t, mech_mwt_saprc07t)
     case ('SAPRC99')
       call set_mechanism_tables(spmh_map_saprc99, mech_map_saprc99, conv_fac_saprc99, &
                                 mech_spc_saprc99, mech_mwt_saprc99)
     case ('SAPRC99Q')
       call set_mechanism_tables(spmh_map_saprc99_q, mech_map_saprc99_q, conv_fac_saprc99_q, &
                                 mech_spc_saprc99_q, mech_mwt_saprc99_q)
     case ('SAPRC99X')
       call set_mechanism_tables(spmh_map_saprc99_x, mech_map_saprc99_x, conv_fac_saprc99_x, &
                                 mech_spc_saprc99_x, mech_mwt_saprc99_x)
     case ('SAPRCII')
       call set_mechanism_tables(spmh_map_saprcii, mech_map_saprcii, conv_fac_saprcii, &
                                 mech_spc_saprcii, mech_mwt_saprcii)
     case ('RACM')
       call set_mechanism_tables(spmh_map_racm, mech_map_racm, conv_fac_racm, &
                                 mech_spc_racm, mech_mwt_racm)
     case ('RACM2')
       call set_mechanism_tables(spmh_map_racm2, mech_map_racm2, conv_fac_racm2, &
                                 mech_spc_racm2, mech_mwt_racm2)
     case ('RADM2')
       call set_mechanism_tables(spmh_map_radm2, mech_map_radm2, conv_fac_radm2, &
                                 mech_spc_radm2, mech_mwt_radm2)
     case ('CRACMM')
       call set_mechanism_tables(spmh_map_cracmm, mech_map_cracmm, conv_fac_cracmm, &
                                 mech_spc_cracmm, mech_mwt_cracmm)
     case ('CRIv2')
       call set_mechanism_tables(spmh_map_criv2, mech_map_criv2, conv_fac_criv2, &
                                 mech_spc_criv2, mech_mwt_criv2)
     case ('SOAX')
       call set_mechanism_tables(spmh_map_soax, mech_map_soax, conv_fac_soax, &
                                 mech_spc_soax, mech_mwt_soax)
     case default
       write(*,'(2a)') 'Unknown chemical mechanism: ', trim(name)
       error stop 'Invalid mechanism in &megan_nl'
     end select
   end subroutine select_megan_mechanism

   subroutine set_mechanism_tables(source_ids, target_ids, factors, names, weights)
     integer, intent(in) :: source_ids(:), target_ids(:)
     real, intent(in) :: factors(:), weights(:)
     character(len=*), intent(in) :: names(:)

     n_scon_spc = size(source_ids)
     nmgnspc = size(names)
     spmh_map = source_ids
     mech_map = target_ids
     conv_fac = factors
     mech_spc = names
     mech_mwt = weights
     megan_names = mech_spc
   end subroutine set_mechanism_tables

   subroutine mgn2mech(ncols,nrows,ntimes,efmaps,non_dim_emis,emis,area)
       implicit none
       integer, intent(in) :: ncols,nrows,ntimes
       real, intent(in)    :: non_dim_emis(ncols,nrows,nclass,ntimes)
       real, intent(inout) :: emis(ncols,nrows,NMGNSPC,ntimes)
       real, intent(in)    :: efmaps(ncols,nrows,19) !only 19
       real, intent(in)    :: area(ncols,nrows)
       !mgn2mech variables:
       integer :: nmpmg,nmpsp,nmpmc,s,t
       real, allocatable :: tmper(:,:,:,:)
       !real    :: tmper(ncols, nrows, n_spca_spc, ntimes)       ! Temp emission buffer
   
       allocate(tmper(ncols, nrows, n_spca_spc, ntimes))
       print*, '   > Exec. mgn2mech'
       tmper(:,:,:,:) = 0.
       emis(:,:,:,:) = 0.
       
       do s = 1, n_smap_spc
         nmpmg = mg20_map(s) !megan category  [1-19]
         nmpsp = spca_map(s) !megan specie    [1~200]
   
         do t=1,ntimes
            !tmper(:,:,nmpsp,t) = non_dim_emis(:,:,nmpmg,t) * efmaps(:,:,nmpmg)  * effs_all(s)              ! [mole/m2.s]
            tmper(:,:,nmpsp,t) = non_dim_emis(:,:,nmpmg,t) * efmaps(:,:,nmpmg)  * effs_all(s) * area(:,:)   ! [mole/s]
         enddo
       enddo ! end species loop
       tmper = tmper * nmol2mol
   
       !3) Conversion from speciated species to MECHANISM species
        do s = 1, n_scon_spc
          nmpsp = spmh_map(s)         ! Mapping value for SPCA
          nmpmc = mech_map(s)         ! Mapping value for MECHANISM
          if ( nmpmc .ne. 999 ) then
             emis(:,:,nmpmc,:) = emis(:,:,nmpmc,:) +  (tmper(:,:,nmpsp,:) * conv_fac(s)) 
          endif
        enddo ! End species loop
        deallocate(tmper)
   end subroutine mgn2mech
end program main
