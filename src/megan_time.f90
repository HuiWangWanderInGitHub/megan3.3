module megan_time
   use datetime_module, only: datetime, daysInMonth, daysInYear
   use iso_fortran_env, only: real64
   implicit none
   private
   public :: lai_period, weather_history, history_length
   integer, parameter :: history_length = 240

   type weather_history
      integer :: count = 0, next_day = 1, next_long = 1
      real, allocatable :: day_temp(:,:,:), day_light(:,:,:), day_wind(:,:,:), long_temp(:,:,:)
      real(real64), allocatable :: long_sum(:,:)
   contains
      procedure :: append, averages
   end type
contains
   subroutine lai_period(date, nlai, current, previous, length)
      type(datetime), intent(in) :: date
      integer, intent(in) :: nlai
      integer, intent(out) :: current, previous, length
      integer :: year, month, day, doy, year_days, month_days, width, first, k

      if (nlai < 1 .or. nlai > 366) error stop 'nlai must be between 1 and 366'
      year = date%getYear()
      month = date%getMonth()
      day = date%getDay()
      doy = date%yearday()
      year_days = daysInYear(year)
      month_days = daysInMonth(month,year)
      select case (nlai)
      case (1,2,3,4,6,12)  ! whole calendar months
         width = 12/nlai
         current = (month-1)/width + 1
         first = (current-1)*width + 1
         length = 0
         do k=first,first+width-1
            length = length + daysInMonth(k,year)
         end do
      case (24,36)  ! half months or calendar dekads
         width = 30/(nlai/12)
         k = min((day-1)/width+1, nlai/12)
         current = (month-1)*(nlai/12) + k
         length = width
         if (k == nlai/12) length = month_days - (k-1)*width
      case (23,46)  ! 16-day or 8-day composites beginning on January 1
         width = (365 + nlai-1)/nlai
         current = (doy-1)/width + 1
         length = min(width, year_days-(current-1)*width)
      case (365,366)
         current = doy
         if (nlai == 365 .and. year_days == 366 .and. doy >= 60) current = doy-1
         if (nlai == 366 .and. year_days == 365 .and. month > 2) current = doy+1
         length = 1
      case default  ! other counts divide the year evenly
         current = (doy-1)*nlai/year_days + 1
         first = ((current-1)*year_days+nlai-1)/nlai
         length = (current*year_days+nlai-1)/nlai - first
      end select
      previous = modulo(current-2,nlai) + 1
      if (nlai == 365 .and. month == 2 .and. day == 29) previous = current
      if (nlai == 366 .and. year_days == 365 .and. month == 3 .and. day == 1) previous = current-2
   end subroutine

   subroutine append(self, temp, light, wind)
      class(weather_history), intent(inout) :: self
      real, intent(in) :: temp(:,:), light(:,:), wind(:,:)
      integer :: n, m, short, long
      if (.not.allocated(self%long_sum)) then
         n = size(temp,1)
         m = size(temp,2)
         allocate(self%day_temp(n,m,24),self%day_light(n,m,24),self%day_wind(n,m,24))
         allocate(self%long_temp(n,m,history_length),self%long_sum(n,m))
         self%long_sum = 0._real64
      end if
      short = self%next_day
      long = self%next_long
      if (self%count == history_length) self%long_sum = self%long_sum - self%long_temp(:,:,long)
      self%long_sum = self%long_sum + temp
      self%long_temp(:,:,long) = temp
      self%day_temp(:,:,short) = temp
      self%day_light(:,:,short) = light
      self%day_wind(:,:,short) = wind
      self%count = min(history_length,self%count+1)
      self%next_day = mod(short,24)+1
      self%next_long = mod(long,history_length)+1
   end subroutine

   subroutine averages(self, temp, light, wind, t24, t240, light24, tmin, tmax, wmax)
      class(weather_history), intent(in) :: self
      real, intent(in) :: temp(:,:), light(:,:), wind(:,:)
      real, intent(out) :: t24(:,:), t240(:,:), light24(:,:), tmin(:,:), tmax(:,:), wmax(:,:)
      integer :: n
      n = min(24,self%count)
      if (n == 0) then
         t24 = temp
         t240 = temp
         light24 = light
         tmin = temp
         tmax = temp
         wmax = wind
         return
      end if
      t24 = sum(self%day_temp(:,:,:n),dim=3)/n
      t240 = self%long_sum/self%count
      light24 = sum(self%day_light(:,:,:n),dim=3)/n
      tmin = minval(self%day_temp(:,:,:n),dim=3)
      tmax = maxval(self%day_temp(:,:,:n),dim=3)
      wmax = maxval(self%day_wind(:,:,:n),dim=3)
   end subroutine
end module megan_time
