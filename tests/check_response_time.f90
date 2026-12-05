program check_response_time
   use datetime_module, only: datetime
   use megan_time, only: lai_period, weather_history
   use voc_mod, only: megan_voc
   implicit none
   type(weather_history) :: hist
   real :: forcing(1,1), t24(1,1), t240(1,1), light(1,1), tmin(1,1), tmax(1,1), wind(1,1)
   integer :: h, short, long
   real :: baseline, new_leaves, mature_leaves, age8, age31

   call check_date(2021,6,10,36,16,15,10)
   call check_date(2021,6,11,36,17,16,10)
   call check_date(2021,6,20,36,17,16,10)
   call check_date(2021,6,21,36,18,17,10)
   call check_date(2020,2,29,36,6,5,9)
   call check_date(2021,2,28,36,6,5,8)
   call check_date(2021,1,31,36,3,2,11)
   call check_date(2021,1,1,36,1,36,10)
   call check_date(2020,2,29,12,2,1,29)
   call check_date(2020,12,31,46,46,45,6)
   call check_date(2021,12,31,46,46,45,5)
   call check_date(2020,2,29,365,59,59,1)
   call check_date(2021,3,1,366,61,59,1)
   call check_date(2021,1,1,1,1,1,365)
   call check_date(2020,1,16,24,2,1,16)
   call check_date(2021,12,31,7,7,6,52)

   do h=1,500
      forcing = h
      call hist%averages(forcing,forcing*2,-forcing,t24,t240,light,tmin,tmax,wind)
      if (h == 1) then
         if (t24(1,1) /= h .or. t240(1,1) /= h .or. light(1,1) /= 2*h) error stop 'cold start'
      else
         short = max(1,h-24)
         long = max(1,h-240)
         if (abs(t24(1,1)-(short+h-1)*0.5) > 1.e-4 .or. abs(t240(1,1)-(long+h-1)*0.5) > 1.e-4) then
            print *, h,t24,t240,(short+h-1)*0.5,(long+h-1)*0.5
            error stop 'temperature history'
         end if
         if (abs(light(1,1)-(short+h-1)) > 2.e-4 .or. tmin(1,1) /= short .or. tmax(1,1) /= h-1 .or. &
             wind(1,1) /= -short) error stop '24-hour fields'
      end if
      call hist%append(forcing,forcing*2,-forcing)
   end do
   baseline = isoprene(297.,8)
   ! Reference from evaluating both leaf populations with the canopy-depth coefficient.
   ! The sunlit-only expression gives 1.132696 for the same grid and forcing.
   if (abs(baseline-1.1199262) > 2.e-4) error stop 'canopy-depth response'
   if (abs(isoprene(286.,8)-baseline) < 0.001) error stop 'T240 response'
   ! At T24=300 K, ti=5 days and tm=11.5 days. LAI doubles from 1 to 2.
   new_leaves = .5*5./8.
   age8 = .05*new_leaves + .6*(.5-new_leaves) + .5
   new_leaves = .5*5./31.
   mature_leaves = .5 + .5*(31.-11.5)/31.
   age31 = .05*new_leaves + .6*(1.-new_leaves-mature_leaves) + mature_leaves
   if (abs(isoprene(297.,31)/baseline - age31/age8) > 1.e-5) error stop 'leaf-age interval'
   print *, 'LAI calendar, rolling meteorology, temperature acclimation and leaf age passed'
contains
   real function isoprene(long_temp, days)
      real, intent(in) :: long_temp
      integer, intent(in) :: days
      real :: one(1,1), cover(1,1,6), factors(1,1,19), ldf(1,1,4), activity(1,1,19)
      one = 1.
      cover = 0.
      cover(:,:,3) = 1.
      factors = 1.
      ldf = .5
      activity = 0.
      call megan_voc(2021,161,20,1,1,34.*one,-118.*one,303.*one,1500.*one,2.*one,100000.*one,.01*one, &
           one,2.*one,cover,factors,ldf,310.*one,290.*one,4.*one,300.*one,400.*one,long_temp*one,days, &
           activity,.false.,.false.)
      isoprene = activity(1,1,1)
   end function
   subroutine check_date(y,m,d,n,expected,prior,days)
      integer, intent(in) :: y,m,d,n,expected,prior,days
      integer :: record,previous,length
      call lai_period(datetime(y,m,d),n,record,previous,length)
      if (any([record,previous,length] /= [expected,prior,days])) then
         print *, y,m,d,n,record,previous,length
         error stop 'LAI period'
      end if
   end subroutine
end program
