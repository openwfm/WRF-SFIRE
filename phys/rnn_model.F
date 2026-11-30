module rnn_model
  use iso_fortran_env, only: real32, real64
  implicit none
  private
  public :: rnn_predictor

  type :: layer
    character(8) :: kind, activation
    integer :: inputs, units
    real(real32), allocatable :: kernel(:,:), recurrent(:,:), bias(:)
    real(real32), allocatable :: hidden(:,:), cell(:,:)
  end type

  type :: rnn_predictor
    integer :: nfeatures
    character(len=64), allocatable :: feature_names(:)
    real(real32), allocatable :: mean(:), scale(:)
    type(layer), allocatable :: layers(:)
  contains
    procedure :: load => load_model
    procedure :: reset => reset_states
    procedure :: set_states
    procedure :: get_states
    procedure :: warp_lstm
    procedure, private :: predict_real32, predict_real64
    generic :: predict => predict_real32, predict_real64
  end type
contains
  subroutine warp_lstm(self, bi, bf)
    class(rnn_predictor), intent(inout) :: self
    real(real32), intent(in) :: bi, bf
    integer :: i, index, count, n
    count = 0
    index = 0
    do i=1,size(self%layers)
      if (self%layers(i)%kind == 'lstm') then
        count = count + 1
        index = i
      end if
    end do
    if (count /= 1) error stop 'Time warp requires exactly one LSTM'
    n = self%layers(index)%units
    self%layers(index)%bias(1:n) = self%layers(index)%bias(1:n) + bi
    self%layers(index)%bias(n+1:2*n) = self%layers(index)%bias(n+1:2*n) + bf
  end subroutine

  subroutine load_model(self, path)
    class(rnn_predictor), intent(inout) :: self
    character(*), intent(in) :: path
    integer :: f, i, count, previous, width
    if (allocated(self%layers)) deallocate(self%layers, self%mean, self%scale, self%feature_names)
    open(newunit=f, file=path, status='old', action='read')
    read(f,*) self%nfeatures, count
    if (self%nfeatures <= 0 .or. count <= 0) error stop 'Invalid model dimensions'
    allocate(self%mean(self%nfeatures), self%scale(self%nfeatures), self%layers(count), &
             self%feature_names(self%nfeatures))
    do i=1,self%nfeatures
      read(f,'(a)') self%feature_names(i)
    end do
    read(f,*) self%mean
    read(f,*) self%scale
    if (any(self%scale <= 0)) error stop 'Invalid scaler'
    previous = self%nfeatures
    do i=1,count
      associate(l => self%layers(i))
        read(f,*) l%kind, l%activation, l%inputs, l%units
        if (l%inputs /= previous .or. l%units <= 0) error stop 'Invalid layer dimensions'
        select case (l%kind)
        case ('dense')
          if (l%activation /= 'relu' .and. l%activation /= 'linear') error stop 'Unsupported dense activation'
          width = l%units
        case ('lstm')
          if (l%activation /= 'tanh') error stop 'Unsupported LSTM activation'
          width = 4*l%units
        case default
          error stop 'Unsupported layer'
        end select
        allocate(l%kernel(l%inputs,width), l%bias(width))
        read(f,*) l%kernel
        if (l%kind == 'lstm') then
          allocate(l%recurrent(l%units,width))
          read(f,*) l%recurrent
        end if
        read(f,*) l%bias
        previous = l%units
      end associate
    end do
    close(f)
  end subroutine

  subroutine reset_states(self, locations)
    class(rnn_predictor), intent(inout) :: self
    integer, intent(in) :: locations
    integer :: i
    if (locations <= 0) error stop 'Invalid number of locations'
    do i=1,size(self%layers)
      associate(l => self%layers(i))
        if (l%kind /= 'lstm') cycle
        if (allocated(l%hidden)) deallocate(l%hidden, l%cell)
        allocate(l%hidden(l%units,locations), l%cell(l%units,locations))
        l%hidden = 0
        l%cell = 0
      end associate
    end do
  end subroutine

  subroutine set_states(self, layer_index, hidden, cell)
    class(rnn_predictor), intent(inout) :: self
    integer, intent(in) :: layer_index
    real(real32), intent(in) :: hidden(:,:), cell(:,:)
    if (layer_index < 1 .or. layer_index > size(self%layers)) error stop 'Invalid layer index'
    associate(l => self%layers(layer_index))
      if (l%kind /= 'lstm') error stop 'Layer has no recurrent state'
      if (size(hidden,1) /= l%units .or. size(hidden,2) == 0 .or. &
          any(shape(hidden) /= shape(cell))) error stop 'Invalid states'
      l%hidden = hidden
      l%cell = cell
    end associate
  end subroutine

  subroutine get_states(self, layer_index, hidden, cell)
    class(rnn_predictor), intent(in) :: self
    integer, intent(in) :: layer_index
    real(real32), allocatable, intent(out) :: hidden(:,:), cell(:,:)
    if (layer_index < 1 .or. layer_index > size(self%layers)) error stop 'Invalid layer index'
    associate(l => self%layers(layer_index))
      if (l%kind /= 'lstm') error stop 'Layer has no recurrent state'
      if (.not. allocated(l%hidden)) error stop 'States not initialized'
      hidden = l%hidden
      cell = l%cell
    end associate
  end subroutine

  subroutine predict_real32(self, features, output)
    class(rnn_predictor), intent(inout) :: self
    real(real32), intent(in) :: features(:,:) ! (features, locations), unscaled
    real(real32), intent(out) :: output(:,:)   ! (outputs, locations)
    real(real32), allocatable :: x(:), y(:), gates(:)
    integer :: j, i, n, locations
    locations = size(features,2)
    if (size(features,1) /= self%nfeatures .or. locations == 0) error stop 'Invalid input shape'
    if (size(output,1) /= self%layers(size(self%layers))%units .or. &
        size(output,2) /= locations) error stop 'Invalid output shape'
    do i=1,size(self%layers)
      associate(l => self%layers(i))
        if (l%kind /= 'lstm') cycle
        if (.not. allocated(l%hidden)) then
          allocate(l%hidden(l%units,locations), l%cell(l%units,locations))
          l%hidden = 0
          l%cell = 0
        end if
        if (size(l%hidden,2) /= locations) error stop 'State batch size mismatch'
      end associate
    end do
    do j=1,locations
      x = (features(:,j)-self%mean)/self%scale
      do i=1,size(self%layers)
        associate(l => self%layers(i))
          if (l%kind == 'dense') then
            y = matmul(x,l%kernel) + l%bias
            if (l%activation == 'relu') y = max(0.0_real32,y)
          else
            n = l%units
            gates = matmul(x,l%kernel) + matmul(l%hidden(:,j),l%recurrent) + l%bias
            ! Keras gate order: input, forget, candidate, output.
            l%cell(:,j) = sigmoid(gates(n+1:2*n))*l%cell(:,j) + &
                sigmoid(gates(1:n))*tanh(gates(2*n+1:3*n))
            l%hidden(:,j) = sigmoid(gates(3*n+1:4*n))*tanh(l%cell(:,j))
            y = l%hidden(:,j)
          end if
          call move_alloc(y,x)
        end associate
      end do
      output(:,j) = x
    end do
  end subroutine

  subroutine predict_real64(self, features, output)
    class(rnn_predictor), intent(inout) :: self
    real(real64), intent(in) :: features(:,:)
    real(real32), intent(out) :: output(:,:)
    call self%predict_real32(real(features, real32), output)
  end subroutine

  elemental real(real32) function sigmoid(x)
    real(real32), intent(in) :: x
    if (x >= 0) then
      sigmoid = 1.0_real32/(1.0_real32+exp(-x))
    else
      sigmoid = exp(x)/(1.0_real32+exp(x))
    end if
  end function
end module
