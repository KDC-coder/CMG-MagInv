module synthetic_metrics
  use magnetic_ops, only: dp,cell_center
  use terrain, only: mesh
  use ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
  implicit none
  private
  public :: write_synthetic_metrics
  integer, parameter :: n_thresholds=20, report_index=4

  type :: body
    real(dp) :: lower(3), upper(3), magnetization
  end type
contains
  subroutine write_synthetic_metrics(case_dir,out_dir,level,g,m,initial_state)
    character(*), intent(in) :: case_dir,out_dir
    integer, intent(in) :: level
    type(mesh), intent(in) :: g
    real(dp), intent(in) :: m(:)
    logical, optional, intent(in) :: initial_state
    type(body), allocatable :: bodies(:)
    type(body) :: source
    character(1024) :: line
    character(8) :: suffix
    integer :: unit,ios,i,b,t,polarity
    real(dp) :: values(7),center(3),lower(3),upper(3),cell_volume,overlap,projected,volume
    real(dp) :: truth_volume,recovered_volume,intersection,union_volume,error_sq,reference_sq,relative_error
    real(dp) :: truth_sq,floor_sq,threshold(n_thresholds),truth(2),occupied(2)
    real(dp) :: recovered(2,n_thresholds),matched(2,n_thresholds),both(n_thresholds)

    suffix=''
    if(present(initial_state)) then
      if(initial_state) suffix='_initial'
    end if
    if(size(m)/=size(g%full).or..not.all(ieee_is_finite(m))) error stop 'Invalid synthetic model.'
    threshold=[(real(t,dp)/n_thresholds,t=1,n_thresholds)]
    open(newunit=unit,file=case_dir//'/bodies.txt',status='old',action='read')
    allocate(bodies(0))
    truth=0
    truth_sq=0
    do
      read(unit,'(a)',iostat=ios) line
      if(is_iostat_end(ios)) exit
      if(ios/=0) error stop 'Unable to read synthetic truth file bodies.txt.'
      i=index(line,'#')
      if(i>0) line(i:)=' '
      if(len_trim(line)==0) cycle
      values=ieee_value(0.0_dp,ieee_quiet_nan)
      read(line,*,iostat=ios) values
      if(ios/=0) error stop 'Expected six prism bounds and one magnetization in bodies.txt.'
      if(.not.all(ieee_is_finite(values))) error stop 'Nonfinite value in bodies.txt.'
      source=body(values(1:5:2),values(2:6:2),values(7))
      if(any(source%upper<=source%lower)) error stop 'Invalid prism bounds in bodies.txt.'
      if(source%magnetization==0) error stop 'A source prism in bodies.txt must have nonzero magnetization.'
      if(any(source%lower<g%edge(1,:)).or.any(source%upper>g%edge(2,:))) &
        error stop 'A synthetic prism extends beyond the model domain.'
      do b=1,size(bodies)
        if(all(min(source%upper,bodies(b)%upper)>max(source%lower,bodies(b)%lower))) &
          error stop 'The prescribed synthetic prisms must have disjoint interiors.'
      end do
      bodies=[bodies,source]
      volume=product(source%upper-source%lower)
      polarity=merge(1,2,source%magnetization>0)
      truth(polarity)=truth(polarity)+volume
      truth_sq=truth_sq+volume*source%magnetization**2
    end do
    close(unit)
    if(size(bodies)==0) error stop 'No synthetic prisms in bodies.txt.'

    cell_volume=product(g%h)
    truth_volume=sum(truth)
    recovered=0
    matched=0
    both=0
    error_sq=0
    reference_sq=0
    do i=1,size(m)
      center=cell_center(g%full(i),g%n,g%edge)
      lower=center-0.5_dp*g%h
      upper=center+0.5_dp*g%h
      occupied=0
      projected=0
      do b=1,size(bodies)
        overlap=product(max(0.0_dp,min(upper,bodies(b)%upper)-max(lower,bodies(b)%lower)))
        polarity=merge(1,2,bodies(b)%magnetization>0)
        occupied(polarity)=occupied(polarity)+overlap
        projected=projected+bodies(b)%magnetization*(overlap/cell_volume)
      end do
      ! The paper uses absolute magnetization for IoU. The signed IoUs are separate diagnostics.
      polarity=merge(1,2,m(i)>0)
      do t=1,n_thresholds
        if(abs(m(i))<threshold(t)) exit
        recovered(polarity,t)=recovered(polarity,t)+cell_volume
        matched(polarity,t)=matched(polarity,t)+occupied(polarity)
        both(t)=both(t)+sum(occupied)
      end do
      error_sq=error_sq+(m(i)-projected)**2
      reference_sq=reference_sq+projected**2
    end do
    recovered_volume=sum(recovered(:,report_index))
    intersection=both(report_index)
    union_volume=truth_volume+recovered_volume-intersection
    ! Column 8 uses cell averages as the reference. The paper uses column 9, the error against the true cubes.
    ! L2 orthogonality lets us add the squared projection error to the squared error against cell averages.
    relative_error=ieee_value(0.0_dp,ieee_quiet_nan)
    if(reference_sq>0) relative_error=100*sqrt(error_sq/reference_sq)
    floor_sq=max(0.0_dp,truth_sq-cell_volume*reference_sq)
    call open_table('synthetic_metrics','level,threshold_Am,true_volume_m3,recovered_volume_m3,'// &
      'intersection_volume_m3,union_volume_m3,iou_percent,relative_l2_percent,'// &
      'relative_l2_continuous_percent,geometry_floor_percent')
    write(unit,'(i0,9(",",es24.16e3))') level,threshold(report_index),truth_volume,recovered_volume,intersection, &
      union_volume,100*intersection/union_volume,relative_error, &
      100*sqrt((cell_volume*error_sq+floor_sq)/truth_sq),100*sqrt(floor_sq/truth_sq)
    close(unit)
    call open_table('synthetic_iou','level,threshold_Am,iou_abs_percent,iou_positive_percent,iou_negative_percent')
    do t=1,n_thresholds
      union_volume=truth_volume+sum(recovered(:,t))-both(t)
      write(unit,'(i0,4(",",es24.16e3))') level,threshold(t),100*both(t)/union_volume, &
        signed_iou(1,t),signed_iou(2,t)
    end do
    close(unit)
  contains
    subroutine open_table(name,header)
      character(*), intent(in) :: name,header
      character(:), allocatable :: path
      path=trim(out_dir)//'/'//name//trim(suffix)//'.csv'
      if(level==1) then
        open(newunit=unit,file=path,status='new',action='write')
        write(unit,'(a)') header
      else
        open(newunit=unit,file=path,status='old',action='write',position='append')
      end if
    end subroutine

    real(dp) function signed_iou(sign_id,k) result(score)
      integer, intent(in) :: sign_id,k
      real(dp) :: denom
      denom=truth(sign_id)+recovered(sign_id,k)-matched(sign_id,k)
      score=ieee_value(0.0_dp,ieee_quiet_nan)
      if(denom>0) score=100*matched(sign_id,k)/denom
    end function
  end subroutine
end module
