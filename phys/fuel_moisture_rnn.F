module fuel_moisture_rnn
  use iso_fortran_env, only: real32
  use rnn_model, only: rnn_predictor
  implicit none
  private
  public :: fuel_moisture_predictor
  type :: fuel_moisture_predictor
    type(rnn_predictor) :: classes(4) ! FM1, FM10, FM100, FM1000
  contains
    procedure :: load => load_fuel_models
    procedure :: reset => reset_fuel_models
    procedure :: predict => predict_fuel_models
  end type
contains
  subroutine load_fuel_models(self, model_path, warp_path)
    class(fuel_moisture_predictor), intent(inout) :: self
    character(*), intent(in) :: model_path, warp_path
    real(real32) :: bi, bf
    integer :: f, i, ios
    call self%classes(2)%load(model_path)
    do i=1,4
      if (i /= 2) self%classes(i) = self%classes(2)
    end do
    open(newunit=f, file=warp_path, status='old', action='read')
    do i=1,4
      if (i == 2) cycle
      read(f,*,iostat=ios) bi, bf
      if (ios /= 0) error stop 'Invalid warp parameters'
      call self%classes(i)%warp_lstm(bi, bf)
    end do
    close(f)
  end subroutine
  subroutine reset_fuel_models(self, locations)
    class(fuel_moisture_predictor), intent(inout) :: self
    integer, intent(in) :: locations
    integer :: i
    do i=1,4
      call self%classes(i)%reset(locations)
    end do
  end subroutine
  subroutine predict_fuel_models(self, features, output)
    class(fuel_moisture_predictor), intent(inout) :: self
    real(real32), intent(in) :: features(:,:)
    real(real32), intent(out) :: output(:,:)
    real(real32) :: result(1,size(features,2))
    integer :: i
    if (size(output,1) /= 4 .or. size(output,2) /= size(features,2)) error stop 'Invalid fuel output shape'
    do i=1,4
      call self%classes(i)%predict(features, result)
      output(i,:) = result(1,:)
    end do
  end subroutine
end module
