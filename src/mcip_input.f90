! Read the cross-point MCIP fields used by the MEGAN vegetation driver.
! The layer and variable choices follow MEGAN 3.21 MET2MGN/readmcip.f.
module mcip_input
   use netcdf
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none
   private
   public :: mcip_grid, mcip_stream, read_mcip_grid, read_mcip_hour, close_stream
   public :: read_mcip_grid_size, surface_record, read_surface_fields

   type mcip_grid
      integer :: nx, ny, projection
      real(8) :: cell(2), origin(2), center(2), angles(3)
   end type

   type mcip_stream
      private
      character(:), allocatable :: path
      integer :: ncid
      integer, allocatable :: flags(:,:)
   end type
contains
   subroutine check_nc(status, context)
      integer, intent(in) :: status
      character(*), intent(in) :: context
      if (status /= nf90_noerr) then
         write(*,'(a)') trim(context)//': '//trim(nf90_strerror(status))
         error stop 1
      end if
   end subroutine

   integer function dim_length(ncid, path, name)
      integer, intent(in) :: ncid
      character(*), intent(in) :: path, name
      integer :: id
      call check_nc(nf90_inq_dimid(ncid,name,id), trim(path)//' '//name)
      call check_nc(nf90_inquire_dimension(ncid,id,len=dim_length), trim(path)//' '//name)
   end function

   subroutine read_mcip_grid_size(path,nx,ny)
      character(*), intent(in) :: path
      integer, intent(out) :: nx,ny
      integer :: ncid
      call check_nc(nf90_open(path,nf90_nowrite,ncid),path)
      nx = dim_length(ncid,path,'COL')
      ny = dim_length(ncid,path,'ROW')
      call check_nc(nf90_close(ncid),path)
   end subroutine

   subroutine geometry(ncid, path, grid)
      integer, intent(in) :: ncid
      character(*), intent(in) :: path
      type(mcip_grid), intent(out) :: grid
      grid%nx = dim_length(ncid,path,'COL')
      grid%ny = dim_length(ncid,path,'ROW')
      call check_nc(nf90_get_att(ncid,nf90_global,'GDTYP',grid%projection), trim(path)//' GDTYP')
      call attribute('XCELL',grid%cell(1))
      call attribute('YCELL',grid%cell(2))
      call attribute('XORIG',grid%origin(1))
      call attribute('YORIG',grid%origin(2))
      call attribute('XCENT',grid%center(1))
      call attribute('YCENT',grid%center(2))
      call attribute('P_ALP',grid%angles(1))
      call attribute('P_BET',grid%angles(2))
      call attribute('P_GAM',grid%angles(3))
   contains
      subroutine attribute(name, value)
         character(*), intent(in) :: name
         real(8), intent(out) :: value
         call check_nc(nf90_get_att(ncid,nf90_global,name,value), trim(path)//' '//name)
      end subroutine
   end subroutine

   ! NetCDF Fortran returns dimension IDs in memory order (COL varies fastest).
   integer function variable(ncid, path, name, dimensions) result(id)
      integer, intent(in) :: ncid
      character(*), intent(in) :: path, name, dimensions(:)
      integer :: rank, dimids(nf90_max_var_dims), n
      character(nf90_max_name) :: dim
      call check_nc(nf90_inq_varid(ncid,name,id), trim(path)//' '//name)
      call check_nc(nf90_inquire_variable(ncid,id,ndims=rank,dimids=dimids), trim(path)//' '//name)
      if (rank == size(dimensions)) then
         do n=1,rank
            call check_nc(nf90_inquire_dimension(ncid,dimids(n),name=dim), trim(path)//' '//name)
            if (dim /= dimensions(n)) exit
         end do
         if (n > rank) return
      end if
      write(*,*) trim(path),' ',name,' has unexpected dimensions, expected ', dimensions
      error stop 1
   end function

   subroutine check_units(ncid, id, path, name, accepted)
      integer, intent(in) :: ncid,id
      character(*), intent(in) :: path,name,accepted
      character(80) :: units, key
      character :: c
      integer :: i,n
      call check_nc(nf90_get_att(ncid,id,'units',units),trim(path)//' '//name//' units')
      key = ''
      n = 0
      do i=1,len_trim(units)
         c = units(i:i)
         if (index(' *^',c) /= 0) cycle
         if (c >= 'A' .and. c <= 'Z') c = achar(iachar(c)+32)
         n = n + 1
         key(n:n) = c
      end do
      if (index(accepted,'|'//trim(key)//'|') == 0) then
         write(*,*) trim(path),' ',name,' has incompatible units ',trim(units),' expected ',accepted
         error stop 1
      end if
   end subroutine

   subroutine read_field(ncid, path, name, x0, y0, record, field, units)
      integer, intent(in) :: ncid, x0, y0, record
      character(*), intent(in) :: path, name
      real, intent(out) :: field(:,:)
      character(*), optional, intent(in) :: units
      integer :: id, n, status, length, k
      character(16), parameter :: missing_attrs(2) = [character(16) :: '_FillValue','missing_value']
      real, allocatable :: missing(:)
      id = variable(ncid,path,name,[character(5) :: 'COL','ROW','LAY','TSTEP'])
      if (present(units)) call check_units(ncid,id,path,name,units)
      call check_nc(nf90_get_var(ncid,id,field,start=[x0,y0,1,record],count=[shape(field),1,1]),trim(path)//' '//name)
      ! I/O API BADVAL3 and the default NetCDF fill value may be undeclared.
      if (any(.not.ieee_is_finite(field)) .or. any(abs(field) >= 1.e35)) then
         write(*,*) trim(path),' ',name,' has missing data at record ',record
         error stop 1
      end if
      do n=1,size(missing_attrs)
         status = nf90_inquire_attribute(ncid,id,missing_attrs(n),len=length)
         if (status == nf90_enotatt) cycle
         call check_nc(status,trim(path)//' '//name//' '//trim(missing_attrs(n)))
         allocate(missing(length))
         call check_nc(nf90_get_att(ncid,id,missing_attrs(n),missing),trim(path)//' '//name//' '//trim(missing_attrs(n)))
         do k=1,length
            if (any(field == missing(k))) then
               write(*,*) trim(path),' ',name,' has missing data at record ',record
               error stop 1
            end if
         end do
         deallocate(missing)
      end do
   end subroutine

   subroutine read_mcip_grid(path, window, grid, lat, lon)
      character(*), intent(in) :: path
      integer, intent(in) :: window(4)  ! starting column, starting row, width, height
      type(mcip_grid), intent(out) :: grid
      real, allocatable, intent(out) :: lat(:,:), lon(:,:)
      integer :: ncid
      call check_nc(nf90_open(path,nf90_nowrite,ncid), path)
      call geometry(ncid,path,grid)
      if (any(window < 1) .or. window(1)+window(3)-1 > grid%nx .or. window(2)+window(4)-1 > grid%ny) then
         write(*,*) 'Window outside ',trim(path),': ',window,' grid dimensions ',grid%nx,grid%ny
         error stop 1
      end if
      allocate(lat(window(3),window(4)),lon(window(3),window(4)))
      call read_field(ncid,path,'LAT',window(1),window(2),1,lat)
      call read_field(ncid,path,'LON',window(1),window(2),1,lon)
      call check_nc(nf90_close(ncid),path)
   end subroutine

   subroutine close_stream(stream)
      type(mcip_stream), intent(inout) :: stream
      if (.not.allocated(stream%path)) return
      call check_nc(nf90_close(stream%ncid),stream%path)
      deallocate(stream%path,stream%flags)
   end subroutine

   subroutine open_stream(stream, path, reference)
      type(mcip_stream), intent(inout) :: stream
      character(*), intent(in) :: path
      type(mcip_grid), intent(in) :: reference
      type(mcip_grid) :: grid
      integer :: id, nt, nv, n
      integer, allocatable :: flags(:,:,:)
      if (allocated(stream%path)) then
         if (stream%path == path) return
         call close_stream(stream)
      end if
      call check_nc(nf90_open(path,nf90_nowrite,stream%ncid),path)
      stream%path = trim(path)
      call geometry(stream%ncid,path,grid)
      if (grid%nx /= reference%nx .or. grid%ny /= reference%ny .or. grid%projection /= reference%projection .or. &
          any(abs(grid%cell-reference%cell) > 1.d-6) .or. any(abs(grid%origin-reference%origin) > 1.d-6) .or. &
          any(abs(grid%center-reference%center) > 1.d-6) .or. any(abs(grid%angles-reference%angles) > 1.d-6)) then
         write(*,*) trim(path),' horizontal grid differs from GRIDCRO2D'
         error stop 1
      end if
      id = variable(stream%ncid,path,'TFLAG',[character(9) :: 'DATE-TIME','VAR','TSTEP'])
      nt = dim_length(stream%ncid,path,'TSTEP')
      nv = dim_length(stream%ncid,path,'VAR')
      if (dim_length(stream%ncid,path,'DATE-TIME') /= 2 .or. nv < 1 .or. nt < 1) then
         write(*,*) trim(path),' invalid TFLAG dimensions'
         error stop 1
      end if
      allocate(flags(2,nv,nt))
      call check_nc(nf90_get_var(stream%ncid,id,flags), trim(path)//' TFLAG')
      stream%flags = flags(:,1,:)
      do n=2,nv
         if (any(flags(:,n,:) /= stream%flags)) then
            write(*,*) trim(path),' inconsistent timestamps between variables in TFLAG'
            error stop 1
         end if
      end do
   end subroutine

   integer function hour_record(stream, jdate, jtime, required) result(record)
      type(mcip_stream), intent(in) :: stream
      integer, intent(in) :: jdate, jtime
      logical, intent(in) :: required
      logical :: matches(size(stream%flags,2))
      matches = stream%flags(1,:) == jdate .and. stream%flags(2,:) == jtime
      record = findloc(matches,.true.,dim=1)
      if (record == 0 .and. .not.required) return
      if (count(matches) /= 1) then
         write(*,*) stream%path,' expected one TFLAG for ',jdate,jtime,' found ',count(matches)
         error stop 1
      end if
   end function

   integer function surface_record(stream, path, grid, jdate, jtime, required) result(record)
      type(mcip_stream), intent(inout) :: stream
      character(*), intent(in) :: path
      type(mcip_grid), intent(in) :: grid
      integer, intent(in) :: jdate, jtime
      logical, intent(in) :: required
      call open_stream(stream,path,grid)
      record = hour_record(stream,jdate,jtime,required)
   end function

   subroutine read_surface_fields(stream, record, temp_name, x0, y0, temp, radiation, wind)
      type(mcip_stream), intent(in) :: stream
      integer, intent(in) :: record, x0, y0
      character(*), intent(in) :: temp_name
      real, intent(out) :: temp(:,:), radiation(:,:), wind(:,:)
      call read_field(stream%ncid,stream%path,temp_name,x0,y0,record,temp,'|k|degk|kelvin|')
      call read_field(stream%ncid,stream%path,'RGRND',x0,y0,record,radiation,'|w/m2|wm-2|watts/m2|watt/m2|')
      call read_field(stream%ncid,stream%path,'WSPD10',x0,y0,record,wind,'|m/s|ms-1|m/sec|msec-1|')
   end subroutine

   subroutine read_mcip_hour(surface, layers, file2d, file3d, temp_name, grid, x0, y0, jdate, jtime, &
                             temp, radiation, wind, pressure, humidity)
      type(mcip_stream), intent(inout) :: surface, layers
      character(*), intent(in) :: file2d, file3d, temp_name
      type(mcip_grid), intent(in) :: grid
      integer, intent(in) :: x0, y0, jdate, jtime
      real, intent(out) :: temp(:,:), radiation(:,:), wind(:,:), pressure(:,:), humidity(:,:)
      integer :: s, l
      s = surface_record(surface,file2d,grid,jdate,jtime,.true.)
      call open_stream(layers,file3d,grid)
      l = hour_record(layers,jdate,jtime,.true.)
      call read_surface_fields(surface,s,temp_name,x0,y0,temp,radiation,wind)
      call read_field(layers%ncid,file3d,'PRES',x0,y0,l,pressure,'|pa|pascal|pascals|')
      call read_field(layers%ncid,file3d,'QV',x0,y0,l,humidity,'|kg/kg|kgkg-1|')
   end subroutine
end module mcip_input
