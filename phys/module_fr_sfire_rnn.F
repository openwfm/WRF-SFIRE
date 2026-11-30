! Idealized single-domain RNN prototype. State belongs to the local patch.
module module_fr_sfire_rnn
  use iso_fortran_env, only: real32
  use fuel_moisture_rnn, only: fuel_moisture_predictor
  use module_fr_sfire_rnn_features, only: make_rnn_features
  implicit none
  private
  public :: advance_rnn
  type(fuel_moisture_predictor), save :: model
  real(real32), allocatable, save :: previous_rain(:)
  integer, save :: saved_its, saved_ite, saved_jts, saved_jte
contains
  subroutine advance_rnn(ims,ime,jms,jme,its,ite,jts,jte,nfmc, &
      t2,q2,psfc,swdown,u10,v10,ht,xlong,xlat,rainc,rainnc, &
      hour,day,ideal_coords,ideal_lat,ideal_lon,fmc_gc,ierr)
    integer, intent(in) :: ims,ime,jms,jme,its,ite,jts,jte,nfmc,hour,day
    real, intent(in) :: t2(ims:ime,jms:jme),q2(ims:ime,jms:jme),psfc(ims:ime,jms:jme)
    real, intent(in) :: swdown(ims:ime,jms:jme),u10(ims:ime,jms:jme),v10(ims:ime,jms:jme)
    real, intent(in) :: ht(ims:ime,jms:jme),xlong(ims:ime,jms:jme),xlat(ims:ime,jms:jme)
    real, intent(in) :: rainc(ims:ime,jms:jme),rainnc(ims:ime,jms:jme)
    logical, intent(in) :: ideal_coords
    real, intent(in) :: ideal_lat,ideal_lon
    real, intent(inout) :: fmc_gc(ims:ime,nfmc,jms:jme)
    integer, intent(out) :: ierr
    real(real32), allocatable :: inputs(:,:), outputs(:,:), current_rain(:)
    real(real32) :: rain,lat,lon
    integer :: i,j,n,locations,rc
    logical :: first

    ierr=1
    if (nfmc < 4 .or. ite < its .or. jte < jts) return
    locations=(ite-its+1)*(jte-jts+1)
    first=.not.allocated(previous_rain)
    if (first) then
      call model%load('fm10_model.txt','warps.txt')
      call model%reset(locations)
      allocate(previous_rain(locations))
      previous_rain=0
      saved_its=its; saved_ite=ite; saved_jts=jts; saved_jte=jte
    else
      if (its /= saved_its .or. ite /= saved_ite .or. jts /= saved_jts .or. jte /= saved_jte) return
    endif
    allocate(inputs(model%classes(2)%nfeatures,locations),outputs(4,locations),current_rain(locations))
    n=0
    do j=jts,jte
      do i=its,ite
        n=n+1
        current_rain(n)=rainc(i,j)+rainnc(i,j)
        rain=0
        if (.not.first) rain=current_rain(n)-previous_rain(n)
        lat=xlat(i,j); lon=xlong(i,j)
        if (ideal_coords) then
          lat=ideal_lat; lon=ideal_lon
        endif
        if (abs(lat)>90 .or. abs(lon)>180) then
          ierr=2
          return
        endif
        call make_rnn_features(model%classes(2)%feature_names,t2(i,j),q2(i,j),psfc(i,j), &
          swdown(i,j),u10(i,j),v10(i,j),ht(i,j),lon,lat,rain,hour,day,inputs(:,n),rc)
        if (rc /= 0) then
          ierr=rc+1
          return
        endif
      enddo
    enddo
    call model%predict(inputs,outputs)
    previous_rain=current_rain
    n=0
    do j=jts,jte
      do i=its,ite
        n=n+1
        fmc_gc(i,1:4,j)=outputs(:,n)*0.01_real32
      enddo
    enddo
    ierr=0
  end subroutine
end module
