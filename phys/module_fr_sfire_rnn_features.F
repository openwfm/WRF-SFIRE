! Standalone feature preparation; the WRF driver does not call this yet.
module module_fr_sfire_rnn_features
  use iso_fortran_env, only: real32
  implicit none
  private
  public :: make_rnn_features
contains
  subroutine make_rnn_features(names, t, q, p, &
      solar, u10, v10, elev, lon, lat, rain, hour, day, features, ierr)
    character(*), intent(in) :: names(:)
    real(real32), intent(in) :: t, q, p
    real(real32), intent(in) :: solar, u10, v10, elev, lon, lat, rain
    integer, intent(in) :: hour, day
    real(real32), intent(out) :: features(:)
    integer, intent(out) :: ierr
    real(real32) :: pw, pws, rh, term, ed, ew, r, ha, da
    real(real32), parameter :: pi = acos(-1.0_real32)
    integer :: i

    ierr = 1
    features = 0.0_real32
    if (size(features) /= size(names) .or. hour < 0 .or. hour > 23 .or. day < 1 .or. day > 366) return
    if (t <= 0 .or. q < 0 .or. p <= 0) return
    pw = q*p/(0.622_real32 + 0.378_real32*q)
    pws = exp(54.842763_real32 - 6763.22_real32/t - 4.210_real32*log(t) + 0.000367_real32*t + &
      tanh(0.0415_real32*(t-218.8_real32))*(53.878_real32-1331.22_real32/t-9.44523_real32*log(t)+0.014025_real32*t))
    rh = min(1.0_real32, pw/pws)*100.0_real32
    term = 0.18_real32*(294.25_real32-t)*(1.0_real32-exp(-0.115_real32*rh))
    ed = 0.924_real32*rh**0.679_real32 + 0.000499_real32*exp(0.1_real32*rh) + term
    ew = 0.618_real32*rh**0.753_real32 + 0.000454_real32*exp(0.1_real32*rh) + term
    r = rain
    if (r < 0.01_real32 .or. r > 1.e10_real32) r = 0.0_real32
    ha = 2*pi*hour/24; da = 2*pi*(day-1)/365
    do i=1,size(names)
      select case(trim(names(i)))
      case('Ed'); features(i)=ed
      case('Ew'); features(i)=ew
      case('rh'); features(i)=rh
      case('temp'); features(i)=t
      case('solar'); features(i)=solar
      case('wind'); features(i)=sqrt(u10*u10+v10*v10)
      case('elev'); features(i)=elev
      case('lon'); features(i)=lon
      case('lat'); features(i)=lat
      case('lograin'); features(i)=log(1.0_real32+r)
      case('hod_sin'); features(i)=sin(ha)
      case('hod_cos'); features(i)=cos(ha)
      case('doy_sin'); features(i)=sin(da)
      case('doy_cos'); features(i)=cos(da)
      case default
        ierr = i+1
        return
      end select
    end do
    ierr = 0
  end subroutine
end module
