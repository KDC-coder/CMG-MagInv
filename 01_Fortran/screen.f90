program screen
  ! Screen three synthetic parameter pairs or six field pairs on the coarsest grid.
  use magnetic_ops, only: dp, sensitivity_weights, cell_center
  use terrain, only: mesh, read_dem, build_mesh, weights, terrain_kernel
  use inversion, only: solve_level, admm_converged
  use ieee_arithmetic, only: ieee_is_finite
  use iso_fortran_env, only: output_unit
  implicit none
  type trial
    real(dp) :: lambda, rho, wrms, score, withheld
    integer :: steps, cgnr
    logical :: admissible
  end type
  type(trial) :: results(6)
  type(mesh) :: g
  character(1024) :: survey, root, out, arg
  character(96) :: failure
  character(2) :: id
  integer :: n(3), maxit, maxcg, nr, nd, nv, nc, row, j, t, u, last, best, stat
  integer, allocatable :: block(:), train(:), withheld(:)
  real(dp) :: edges(2,3), direction(3), lower, upper, initial, tol, beta, volume, sref
  real(dp), allocatable :: obs(:,:), wd(:), tw(:), x(:), y(:), dem(:,:), a(:,:), va(:,:), w0(:), density(:)
  real(dp), allocatable :: data(:), mref(:), state(:,:), hist(:,:), pred(:), fitted(:), valid(:)
  logical :: field

  if(command_argument_count()/=4) error stop 'Usage: mag_screen synthetic|field input_dir output_dir beta_m'
  call get_command_argument(1,survey)
  call get_command_argument(2,root)
  call get_command_argument(3,out)
  call get_command_argument(4,arg)
  read(arg,*) beta
  select case(survey)
  case('synthetic')
    field=.false.; nd=1681; nv=0; nr=3
    results(1:3)%lambda=0.000225_dp
    results(1:3)%rho=[100.0_dp,150.0_dp,200.0_dp]/27000.0_dp
  case('field')
    field=.true.; nd=1287; nv=144; nr=6
    results(1:3)%lambda=2.0e-8_dp
    results(4:6)%lambda=1.8e-8_dp
    results(1:3)%rho=[5.0e-7_dp,8.5e-7_dp,1.2e-6_dp]
    results(4:6)%rho=results(1:3)%rho
  case default
    error stop 'Unknown screening problem.'
  end select
  open(newunit=u,file=trim(root)//'/grid.txt',status='old',action='read')
  read(u,*) n
  do j=1,3
    read(u,*) edges(:,j)
  end do
  read(u,*) direction
  read(u,*) lower,upper,initial
  read(u,*) maxit,maxcg,tol
  close(u)
  if(any(n<1).or.any(edges(1,:)>=edges(2,:)).or.initial/=0) error stop 'Invalid screening mesh or starting model.'
  if(maxit<1.or.maxcg<1.or.tol/=1.e-4_dp) error stop 'Invalid screening tolerances.'
  if(beta/=merge(500._dp,30._dp,field)) error stop 'Incorrect TV reference length.'
  if(any(abs((edges(2,:)-edges(1,:))/n-beta)>1.e-8_dp)) error stop 'Expected h1 equal to beta.'
  allocate(obs(nd+nv,6),block(nd+nv),wd(nd+nv),data(nd),pred(nd),fitted(nd+nv),valid(nv))
  open(newunit=u,file=trim(root)//'/observations.txt',status='old',action='read')
  do row=1,nd+nv
    read(u,*) obs(row,:)
  end do
  read(u,*,iostat=stat) arg
  if(.not.is_iostat_end(stat)) error stop 'Unexpected extra observation.'
  close(u)
  if(.not.all(ieee_is_finite(obs)).or.any(obs(:,5)<=0)) error stop 'Invalid input survey.'

  block=0
  if(field) then
    call split_survey()
    call read_dem(trim(root),x,y,dem)
  else
    allocate(x(2),y(2),dem(2,2))
    x=edges(:,1); y=edges(:,2); dem=-edges(1,3)
  end if
  train=pack([(j,j=1,nd+nv)],block==0)
  withheld=pack([(j,j=1,nd+nv)],block/=0)
  if(size(train)/=nd.or.size(withheld)/=nv) error stop 'Incorrect screening station split.'
  if(field) then
    ! Compute training weights on the training set alone.
    call weights(obs,wd)
    allocate(tw(nd))
    call weights(obs(train,:),tw)
    wd(train)=tw
    data=wd(train)*obs(train,4)
  else
    wd=obs(:,5); data=wd*obs(:,6)
  end if

  call build_mesh(n,edges,x,y,dem,g,beta)
  nc=size(g%full); volume=product(g%h)
  allocate(a(nd,nc),va(nv,nc),w0(nc),density(nc),mref(nc),state(nc,9),hist(14,maxit))
  call terrain_kernel(g,obs(train,1:3),direction,wd(train),a)
  if(field) call terrain_kernel(g,obs(withheld,1:3),direction,wd(withheld),va)
  sref=0; mref=0
  call sensitivity_weights(a,volume,sref,density,w0)
  open(newunit=u,file=trim(out)//'/tv_scaling.csv',status='new',action='write')
  write(u,'(a)') 'level,tv_length_m,hx_m,hy_m,hz_m,cx,cy,cz'
  write(u,'(*(g0,:,","))') 1,beta,g%h,beta/g%h
  close(u)
  best=0
  do t=1,nr
    write(id,'(i2.2)') t
    associate(r=>results(t))
      write(*,'(a,i0,2(a,es16.8))') 'Screen candidate ',t,' lambda=',r%lambda,' rho=',r%rho
      flush(output_unit)
      state=0
      ! Screening keeps the relative CGNR tolerance fixed at 1e-4 for every ADMM iteration.
      call solve_level(g%op,volume,w0,a,data,mref,lower,upper,r%rho,r%lambda,maxit,maxcg,tol,state,pred, &
                       hist,last,failure=failure,screening=.true.,data_weights=wd(train),equilibrate=.true., &
                       check_original=.true.,adaptive=.false.)
      call save_history()
      if(failure/=''.or.last<1) then
        write(*,'(a)') trim(failure)
        error stop 'Screening solver failure. No parameters will be exported.'
      end if
      r%steps=last
      r%cgnr=nint(sum(hist(6,:last)))
      r%wrms=hist(2,last)
      r%score=imbalance(hist(:,:last))
      r%admissible=admm_converged(hist(:,last),tol).and.all(hist(7,:last)<=tol)
      ! Check both ADMM ratios at termination and CGNR accuracy at every step. WRMS does not affect selection.
      if(r%admissible) then
        if(best==0) then
          best=t
        else if(prefer(r,results(best))) then
          best=t
        end if
      end if
      fitted(train)=pred
      if(field) then
        ! Evaluate the validation WRMS on the 144 withheld stations after fitting the other 1,287.
        valid=matmul(va,state(:,1))
        fitted(withheld)=valid
        r%withheld=norm2(valid-wd(withheld)*obs(withheld,4))/sqrt(real(nv,dp))
      end if
      if(.not.all(ieee_is_finite(fitted))) error stop 'Nonfinite candidate prediction.'
      call save_solution()
      write(*,'(a,i0,2(a,es16.8),a,l1)') 'Candidate ',t,' training WRMS=',r%wrms,' S=',r%score,' admissible=',r%admissible
      flush(output_unit)
    end associate
  end do
  call save_trials()
  if(best==0) error stop 'No admissible candidate. Inspect trials.csv before running inversions.'
  open(newunit=u,file=trim(out)//'/selected_parameters.txt',status='new',action='write')
  write(u,'(es24.16e3,1x,es24.16e3)') results(best)%lambda,results(best)%rho
  close(u)
  write(*,'(a,i0,2(a,es24.16e3))') 'Selected candidate ',best,' lambda=',results(best)%lambda,' rho=',results(best)%rho
contains
  subroutine split_survey()
    ! Grid indices start at zero, with northing varying fastest. Only screening excludes the nine 4 by 4 blocks.
    ! The final field inversions use all 1,431 stations.
    integer :: ie,inorth,bi,bj,f,i
    integer,parameter :: east(3)=[2,11,20], north(3)=[4,24,44]
    open(newunit=f,file=trim(out)//'/split.csv',status='new',action='write')
    write(f,'(a)') 'original_row_1based,east_index_0based,north_index_0based,block_0_means_training'
    do i=1,size(block)
      ie=(i-1)/53; inorth=mod(i-1,53)
      if(any(abs(obs(i,1:2)-obs(1,1:2)-500._dp*[ie,inorth])>1.e-7_dp)) error stop 'Incorrect field survey order.'
      do bi=1,3
        do bj=1,3
          if(ie>=east(bi).and.ie<east(bi)+4.and.inorth>=north(bj).and.inorth<north(bj)+4) block(i)=3*(bi-1)+bj
        end do
      end do
      write(f,'(*(g0,:,","))') i,ie,inorth,block(i)
    end do
    close(f)
    do i=1,9
      if(count(block==i)/=16) error stop 'A validation block is incomplete.'
    end do
  end subroutine

  real(dp) function imbalance(history)
    real(dp),intent(in) :: history(:,:)
    real(dp) :: samples(size(history,2)), p, d
    integer :: i,m,info
    external dlasrt
    m=0
    ! Compute the median imbalance over iterations with at least one ADMM residual ratio above one.
    do i=1,size(history,2)
      p=history(3,i); d=history(4,i)
      if(max(p,d)<=1._dp) cycle
      m=m+1
      samples(m)=abs(log10(max(p,tiny(p)))-log10(max(d,tiny(d))))
    end do
    if(m==0) then
      m=1
      samples(1)=abs(log10(max(p,tiny(p)))-log10(max(d,tiny(d))))
    end if
    call dlasrt('I',m,samples,info)
    if(info/=0) error stop 'Cannot sort imbalance scores.'
    imbalance=0.5_dp*(samples((m+1)/2)+samples((m+2)/2))
  end function

  logical function prefer(a0,b0)
    type(trial),intent(in) :: a0,b0
    ! Prefer the largest admissible lambda, then the rho with the smallest median imbalance.
    if(a0%lambda/=b0%lambda) then
      prefer=a0%lambda>b0%lambda
    else if(a0%score/=b0%score) then
      prefer=a0%score<b0%score
    else if(a0%cgnr/=b0%cgnr) then
      prefer=a0%cgnr<b0%cgnr
    else if(a0%steps/=b0%steps) then
      prefer=a0%steps<b0%steps
    else
      prefer=a0%rho<b0%rho
    end if
  end function

  subroutine save_history()
    integer :: f,i
    open(newunit=f,file=trim(out)//'/trial'//id//'_history.csv',status='new',action='write')
    write(f,'(a)') 'iteration,wrms,rms_nT,primal_norm,dual_norm,primal_tolerance,dual_tolerance,'// &
                   'primal_ratio,dual_ratio,cgls_steps,cgls_relative_residual,cgls_target'
    do i=1,last
      write(f,'(i0,8(",",es24.16e3),",",i0,2(",",es24.16e3))') i,hist(2,i),hist(9:13,i),hist(3:4,i), &
            nint(hist(6,i)),hist(7,i),hist(14,i)
    end do
    close(f)
  end subroutine

  subroutine save_solution()
    integer :: f,i,col
    real(dp) :: residual
    open(newunit=f,file=trim(out)//'/trial'//id//'_model.txt',status='new',action='write')
    do i=1,nc
      write(f,'(sp,5(es24.16e3,1x),ss,i0)') cell_center(g%full(i),n,edges),state(i,1),g%rock(i),g%full(i)
    end do
    close(f)
    col=merge(4,6,field)
    open(newunit=f,file=trim(out)//'/trial'//id//'_survey.csv',status='new',action='write')
    write(f,'(a)') 'row,block,x_m,y_m,z_m,observed_T,predicted_T,residual_T,sigma_T,weighted_residual'
    do i=1,size(block)
      residual=obs(i,col)*wd(i)-fitted(i)
      write(f,'(*(g0,:,","))') i,block(i),obs(i,1:3),obs(i,col),fitted(i)/wd(i),residual/wd(i),1/wd(i),residual
    end do
    close(f)
  end subroutine

  subroutine save_trials()
    integer :: f,i
    character(32) :: hold
    open(newunit=f,file=trim(out)//'/trials.csv',status='new',action='write')
    write(f,'(a)') 'lambda,rho,V1_m3,lambda_V1,rho_V1,wrms_inversion,wrms_withheld,score,admissible,selected,ADMM,CGNR_total'
    do i=1,nr
      associate(r=>results(i))
        hold=''
        if(field) write(hold,'(es24.16e3)') r%withheld
        write(f,'(*(g0,:,","))') r%lambda,r%rho,volume,r%lambda*volume,r%rho*volume,r%wrms,trim(adjustl(hold)), &
          r%score,trim(merge('True ','False',r%admissible)),trim(merge('True ','False',i==best)),r%steps,r%cgnr
      end associate
    end do
    close(f)
  end subroutine
end program
