! Convert an aligned XYZ export in metres (EPSG:32654) to local field inputs.
! The inversion launcher checks the three files against inputs.sha256.
program xyz_to_dem
  use iso_fortran_env, only: dp => real64, iostat_end
  use ieee_arithmetic, only: ieee_is_finite
  implicit none
  integer, parameter :: nx = 435, ny = 869
  real(dp), parameter :: west = 548002.973344078_dp, south = 4389986.61338512_dp
  real(dp), parameter :: step = 30._dp, tol = 0.001_dp
  character(*), parameter :: crlf = achar(13)//achar(10)
  character(8), parameter :: names(3) = ['Xdem.csv','Ydem.csv','Zdem.csv']
  character(2048) :: source, folder
  character(512) :: line
  character(24*nx) :: row
  character(24) :: cells(nx)
  real(dp) :: east(nx), north(ny), x, y, z
  real(dp), allocatable :: height(:,:)
  integer :: i, j, k, unit, ios
  logical :: exists

  if (command_argument_count() /= 2) error stop 'Usage: xyz_to_dem INPUT.csv EXISTING_OUTPUT_DIRECTORY'
  call get_command_argument(1, source, status=ios)
  if (ios /= 0 .or. len_trim(source)==0) error stop 'Invalid input path.'
  call get_command_argument(2, folder, status=ios)
  if (ios /= 0 .or. len_trim(folder)==0) error stop 'Invalid output path.'
  do k=1,3
    inquire(file=trim(folder)//'/'//names(k), exist=exists)
    if (exists) error stop 'A terrain matrix already exists. Choose a fresh output directory.'
  end do

  east = [(west + (i-1)*step, i=1,nx)]
  north = [(south + (j-1)*step, j=1,ny)]
  allocate(height(nx,ny), source=huge(1._dp))
  open(newunit=unit, file=trim(source), status='old', action='read')
  read(unit,'(a)',iostat=ios) line
  if (ios /= 0) error stop 'Missing CSV header.'
  if (line(:3) == achar(239)//achar(187)//achar(191)) line=line(4:)
  if (line /= 'X,Y,VALUE' .and. line /= 'X,Y,Z') error stop 'Expected CSV header X,Y,VALUE or X,Y,Z.'
  do
    read(unit,'(a)',iostat=ios) line
    if (ios == iostat_end) exit
    if (ios /= 0) error stop 'Cannot read the XYZ export.'
    if (len_trim(line)==0) cycle
    if (len_trim(line)==len(line)) error stop 'XYZ row exceeds the input buffer.'
    i = index(line,',')
    j = index(line,',',back=.true.)
    if (i<2 .or. j<=i+1 .or. j>=len_trim(line)) error stop 'Expected three CSV fields.'
    x = number(line(:i-1))
    y = number(line(i+1:j-1))
    z = number(line(j+1:))
    if (x<west-tol .or. x>east(nx)+tol .or. y<south-tol .or. y>north(ny)+tol) cycle
    i = 1+nint((x-west)/step)
    j = 1+nint((y-south)/step)
    if (abs(east(i)-x)>tol .or. abs(north(j)-y)>tol) error stop 'Misaligned 30 m grid. Check EPSG:32654.'
    if (height(i,j) < 1500) error stop 'Duplicate terrain point.'
    z = anint(z*1.e8_dp)/1.e8_dp
    if (z < -500 .or. z >= 1500) error stop 'Invalid elevation. Check units and NoData.'
    height(i,j) = z
  end do
  close(unit)
  if (any(height >= 1500)) error stop 'Missing terrain points in the target area.'

  ! Keep the archived coordinate precision and explicit CRLF on both platforms.
  do k=1,3
    open(newunit=unit, file=trim(folder)//'/'//names(k), status='new', access='stream', form='unformatted', action='write')
    do j=1,ny
      select case(k)
      case(1)
        write(row,'(*(f0.9,:,","))') east
      case(2)
        write(row,'(*(f0.8,:,","))') (north(j),i=1,nx)
      case(3)
        do i=1,nx
          z = height(i,j)
          if (z == aint(z)) then
            write(cells(i),'(i0)') int(z)
          else
            write(cells(i),'(f20.8)') z
            cells(i) = adjustl(cells(i)(:verify(cells(i),'0',back=.true.)))
          end if
        end do
        write(row,'(*(a,:,","))') (trim(cells(i)),i=1,nx)
      end select
      write(unit) trim(row)//crlf
    end do
    close(unit)
    print '(a)', 'Wrote '//names(k)
  end do
contains
  function number(field) result(value)
    character(*), intent(in) :: field
    character(len(field)) :: token
    real(dp) :: value
    integer :: status
    token = adjustl(field)
    if (len_trim(token)==0 .or. verify(trim(token),'0123456789+-.Ee')/=0) error stop 'Invalid XYZ field.'
    read(token,*,iostat=status) value
    if (status/=0) error stop 'Invalid XYZ value.'
    if (.not.ieee_is_finite(value)) error stop 'Nonfinite XYZ value.'
  end function number
end program xyz_to_dem
