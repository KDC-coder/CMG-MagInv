program magnetic_inversion
  use magnetic_ops
  use inversion
  use synthetic_metrics, only: write_synthetic_metrics
  use terrain
  use omp_lib, only: omp_get_wtime, omp_get_max_threads
  use iso_fortran_env, only: int64,output_unit
  use ieee_arithmetic, only: ieee_is_finite
  implicit none
  character(1024)::job,arg,root,out,params,dest
  character(96)::failure
  character(20)::tag
  logical::known_bodies,model_only
  type(optimality_trace)::trace
  integer::ios,tvlog
  real(dp)::tv_length
  character(16)::survey_name,method_name,stop_status
  integer::stats_unit
  real(dp)::run_start,level_start,phase_start,setup_s,assembly_s,solve_s,transfer_s,level_end,level_s
  integer::n(3),maxit,maxcg,level,levels,u,j,i,nc,nd,last,tab,ic,ntruncated
  real(dp)::edge(2,3),tol,lambda,rho,dir(3),lo,hi,initial,z0,rmse0,sref,penalty
  real(dp),allocatable::density(:)
  real(dp),allocatable::x(:),y(:),dem(:,:),obs(:,:),wd(:),data(:),pred(:),a(:,:),hist(:,:),s(:,:),fine(:,:),w0(:),ref(:)
  type(mesh)::g
  logical::field,conventional
  run_start=omp_get_wtime()
  if(command_argument_count()/=6) &
     error stop 'Usage: mag_cmg mode levels case_dir output_dir parameter_file tv_length_m'
  call get_command_argument(1,job);call get_command_argument(2,arg);call get_command_argument(3,root)
  call get_command_argument(4,out);call get_command_argument(5,params)
  read(arg,*) levels
  ! For each example, tv_length is the TV coefficient beta, fixed at the coarsest grid spacing.
  call get_command_argument(6,arg)
  if(len_trim(arg)==0.or.verify(trim(adjustl(arg)),'0123456789.+-EeDd')/=0) error stop 'Expected a TV length in metres.'
  read(arg,*,iostat=ios) tv_length
  if(ios/=0) error stop 'Invalid TV length.'
  if(.not.ieee_is_finite(tv_length).or.tv_length<=0) error stop 'TV length must be positive.'
  ! Both surveys support all controls. The paper compares only cases A and C for the field data.
  select case(job)
  case('conventional-synthetic','cmg-triquadric','cmg-model','cmg-last-model')
    field=.false.
  case('conventional-field','field-cmg-triquadric','field-cmg-model','field-cmg-last-model')
    field=.true.
  case default
    error stop 'Unknown paper method.'
  end select
  conventional=index(job,'conventional-')==1
  if(levels<1.or.levels>3) error stop 'Choose one to three levels.'
  if(index(job,'cmg-last-model')>0.and.levels/=3) error stop 'cmg-last-model requires three levels.'
  open(newunit=u,file=trim(root)//'/grid.txt',status='old',action='read')
  read(u,*) n
  do j=1,3
    read(u,*) edge(:,j)
  end do
  ! Grid axes and direction components follow (north, east, down) for synthetic data
  ! and (east, north, down) for field data. The paper uses x north and y east.
  read(u,*) dir;read(u,*) lo,hi,initial;read(u,*) maxit,maxcg,tol;close(u)
  if(any(n<1).or.product(real(n,dp))*8.0_dp**(levels-1)>huge(1)/9) error stop 'Invalid grid size.'
  if(.not.all(ieee_is_finite(edge)).or.any(edge(2,:)<=edge(1,:))) error stop 'Invalid domain.'
  if(.not.all(ieee_is_finite(dir)).or.abs(norm2(dir)-1)>1.e-8_dp) error stop 'Expected unit direction in grid axes.'
  if(.not.all(ieee_is_finite([lo,hi,initial,tol])).or.lo>=initial.or.initial>=hi) error stop 'Invalid starting model.'
  if(maxit<1.or.maxcg<1.or.tol<=0.or.tol>=1) error stop 'Invalid iteration budget.'
  open(newunit=tab,file=trim(params),status='old',action='read')
  read(tab,*) lambda,rho
  close(tab)
  call read_obs(trim(root)//'/observations.txt',obs)
  nd=size(obs,1);allocate(data(nd),wd(nd),pred(nd),hist(14,maxit))
  known_bodies=.false.
  if(.not.field) then
    inquire(file=trim(root)//'/bodies.txt',exist=known_bodies)
    if(.not.known_bodies) error stop 'Synthetic comparison requires bodies.txt.'
  end if
  if(any(obs(:,5)<=0)) error stop 'Survey column 5 must be inverse standard deviation.'
  if(field) then
    call read_dem(trim(root),x,y,dem)
    z0=-maxval(dem)
    do i=1,nd
      if(obs(i,3)<z0) cycle
      if(obs(i,1)<x(1).or.obs(i,1)>x(size(x)).or.obs(i,2)<y(1).or.obs(i,2)>y(size(y))) &
        error stop 'Low-altitude station outside DEM.'
      if(obs(i,3)>=ground(x,y,dem,obs(i,1),obs(i,2))) error stop 'Station at or below local terrain.'
    end do
    call weights(obs,wd)
    data=wd*obs(:,4)
  else
    ! A horizontal surface at the model top leaves every synthetic cell active.
    allocate(x(2),y(2),dem(2,2));x=edge(:,1);y=edge(:,2);dem=-edge(1,3)
    z0=obs(1,3)
    if(maxval(abs(obs(:,3)-z0))>1.e-7_dp.or.z0>=-maxval(dem)) error stop 'Expected supplied observation plane above DEM.'
    wd=obs(:,5)
    data=wd*obs(:,6)
  end if
  sref=0
  method_name=''
  write(*,'(a,es16.8)') 'Fixed TV length (m) = ',tv_length
  write(*,'(a)') 'Stop: primal and dual ratios <= 1, confirmed strict CGNR tolerance. WRMS diagnostic only.'
  survey_name='synthetic'
  if(field) survey_name='field'
  if(index(job,'cmg-')==1) method_name=job
  if(index(job,'field-cmg-')==1) method_name=job(7:)
  if(conventional) method_name='conventional'
  write(*,'(4a,3(a,i0),2(a,es14.6))') 'Survey=',trim(survey_name),' method=',trim(method_name), &
    ' threads=',omp_get_max_threads(),' ADMM_limit=',maxit,' CGLS_limit=',maxcg,' lambda=',lambda,' rho=',rho
  write(*,'(a,2es14.6)') 'Model bounds (A/m) = ',lo,hi
  if(.not.conventional.and.levels>1) then
    select case(method_name)
    case('cmg-triquadric')
      write(*,'(a)') 'CMG transfer=triquadric model=logit auxiliary=4 multipliers=4 boundary=one-sided'
     case('cmg-model')
       write(*,'(a)') 'CMG transfer=triquadric model=logit auxiliary=recomputed multipliers=zero'
     case('cmg-last-model')
       write(*,'(a)') 'CMG transfer=triquadric model=logit M2=full-state M3=model-only'
    end select
  end if
  flush(output_unit)
  open(newunit=stats_unit,file=trim(out)//'/level_statistics.csv',status='new',action='write')
  write(stats_unit,'(a)') 'survey,method,level,nx,ny,nz,active_cells,observations,omp_max_threads,lambda,rho,'// &
    'initial_wrms,final_wrms,final_rms_nT,primal_ratio,dual_ratio,admm_steps,cgls_steps,cgls_capped_above_tol,status,'// &
    'setup_s,assembly_s,solve_s,transfer_in_s,other_s,level_wall_s,cumulative_wall_s'
  open(newunit=tvlog,file=trim(out)//'/tv_scaling.csv',status='new',action='write')
  write(tvlog,'(a)') 'level,tv_length_m,hx_m,hy_m,hz_m,cx,cy,cz'
  setup_s=omp_get_wtime()-run_start
  do level=1,levels
    level_start=omp_get_wtime()
    ! Case B prolongs only the transformed model at both refinements. The separate reset control
    ! follows full CMG (case C) through M2 and resets the auxiliary variables only on entry to M3.
    model_only=level>1.and.(method_name=='cmg-model'.or.(method_name=='cmg-last-model'.and.level==3))
    write(*,'(a,i0,a,i0,a)') 'Starting level ',level,'/',levels, &
      merge(' transferring state',' initializing grid ',level>1.and..not.conventional)
    flush(output_unit)
    transfer_s=0
    tag='';if(level>1) write(tag,'(a,i0)') '_l',level
    if(level>1) then
      ! Charge the transfer to the level that receives the state.
      if(.not.conventional) then
        phase_start=omp_get_wtime()
        if(model_only) then
          call transfer(g,s(:,1:1),lo,hi,fine,'cmg-triquadric')
        else if(method_name=='cmg-last-model') then
          call transfer(g,s,lo,hi,fine,'cmg-triquadric')
        else
          call transfer(g,s,lo,hi,fine,method_name)
        end if
        transfer_s=omp_get_wtime()-phase_start
      end if
      deallocate(s)
      n=2*n
    end if
    phase_start=omp_get_wtime()
    call build_mesh(n,edge,x,y,dem,g,tv_length);nc=size(g%full)
    write(tvlog,'(*(g0,:,","))') level,tv_length,g%h,tv_length/g%h
    flush(tvlog)
    allocate(a(nd,nc),w0(nc),ref(nc),s(nc,9));ref=0;s=0;s(:,1)=initial
    assembly_s=omp_get_wtime()-phase_start
    if(level>1.and..not.conventional) then
      phase_start=omp_get_wtime()
      if(model_only) then
        s(:,1)=fine(g%full,1)
      else
        call gather_fine_state(g,fine,s)
      end if
      deallocate(fine)
      transfer_s=transfer_s+(omp_get_wtime()-phase_start)
    end if
    write(*,'(a,i0,a,3i6,a,i0)') 'Level ',level,' grid ',n,' active ',nc
    write(*,'(a,i0,a,f10.3)') 'Level ',level,' assembling kernel and weights, interpolation_s=',transfer_s
    flush(output_unit)
    phase_start=omp_get_wtime()
    call terrain_kernel(g,obs(:,1:3),dir,wd,a)
    allocate(density(nc));call sensitivity_weights(a,product(g%h),sref,density,w0)
    assembly_s=assembly_s+(omp_get_wtime()-phase_start)
    if(model_only) then
      ! Recompute the slack variable with the fine grid weights and active faces, then set the multiplier to zero.
      phase_start=omp_get_wtime()
      call reg_forward(g%op,w0,s(:,1),s(:,2:5))
      s(:,6:9)=0
      transfer_s=transfer_s+(omp_get_wtime()-phase_start)
    end if
    open(newunit=u,file=trim(out)//'/model_weights'//trim(tag)//'.txt',status='new')
    do j=1,nc
      write(u,'(i0,3(1x,es24.16e3))') g%full(j),density(j),w0(j),sref
    end do
    close(u);deallocate(density)
    dest=out
    if(min(lambda,rho)<=0.or..not.all(ieee_is_finite([lambda,rho]))) error stop 'Invalid lambda or rho.'
    open(newunit=u,file=trim(dest)//'/history'//trim(tag)//'.txt',status='new',action='write')
    call data_forward(a,s(:,1),pred);rmse0=norm2(pred-data)/sqrt(real(nd,dp))
    if(known_bodies) call write_synthetic_metrics(trim(root),trim(out),level,g,s(:,1),initial_state=.true.)
    if(level>1) then
      call model(trim(tag)//'_I')
      if(.not.conventional) call save_state(trim(tag)//'_I')
    end if
    trace=optimality_trace()
    trace%level_start=level_start;trace%run_start=run_start
    open(newunit=trace%unit,file=trim(dest)//'/optimality'//trim(tag)//'.csv',status='new',action='write')
    write(*,'(a,i0,a,f10.3,2(a,es12.4),a,l1)') 'Level ',level,' starting solve, assembly_s=',assembly_s, &
      ' initial_WRMS=',rmse0,' Jacobi CGLS base_tol=',tol,' adaptive=',.true.
    flush(output_unit)
    phase_start=omp_get_wtime()
    trace%solve_start=phase_start
    call solve_level(g%op,product(g%h),w0,a,data,ref,lo,hi,rho,lambda,maxit,maxcg,tol,s,pred,hist,last, &
                     penalty=penalty,failure=failure,screening=.false.,data_weights=wd,level=level, &
                     equilibrate=.true.,check_original=.true.,adaptive=.true.,trace=trace)
    solve_s=omp_get_wtime()-phase_start
    close(trace%unit)
    if(failure/='') then
      close(u)
      open(newunit=ic,file=trim(dest)//'/failed.txt',status='new')
      write(ic,'(a,i0,2a)') 'Level ',level,': ',trim(failure);close(ic)
      print '(2a)','Numerical failure: ',trim(failure)
      flush(output_unit)
      error stop 'Numerical failure at a production level.'
    end if
    ntruncated=0
    ntruncated=count(hist(6,:last)==maxcg.and.hist(7,:last)>hist(14,:last))
    write(*,'(a,i0,a,f12.3)') 'Level ',level,' writing results, solve_s=',solve_s
    flush(output_unit)
    open(newunit=ic,file=trim(dest)//'/diagnostics'//trim(tag)//'.txt',status='new')
    write(ic,'(2(es24.16e3,1x))') sum((pred-data)**2),penalty;close(ic)
    call model(trim(tag))
    call save_state(trim(tag))
    open(newunit=ic,file=trim(dest)//'/basic_data'//trim(tag)//'.txt',status='new')
    write(ic,'(sp,es24.16e3)') edge;write(ic,'(i0)') n;close(ic)
    open(newunit=ic,file=trim(dest)//'/survey'//trim(tag)//'.txt',status='new')
    do i=1,nd
      write(ic,'(sp,8(es24.16e3,1x))') obs(i,1:3),data(i)/wd(i),pred(i)/wd(i),(data(i)-pred(i))/wd(i),1/wd(i),obs(i,4)
    end do
    close(ic)
    open(newunit=ic,file=trim(dest)//'/summary'//trim(tag)//'.txt',status='new')
    write(ic,'(sp,13(es24.16e3,1x))') real(level,dp),real(product(n),dp),real(nc,dp),lambda,rho,lambda,lambda, &
      rmse0,real(last,dp),hist(2:4,last),real(ntruncated,dp)
    close(ic)
    do i=1,last
      write(u,'(i0,sp,7(1x,es24.16e3))') i,hist(2:8,i)
    end do
    close(u)
    write(*,'(a,i0,a,i0,a,3es13.4)') 'Done level ',level,' iterations ',last,' RMSE, primal, dual ',hist(2:4,last)
    call save_iteration_history()
    if(known_bodies) call write_synthetic_metrics(trim(root),trim(out),level,g,s(:,1))
    if(ntruncated>0) print '(a,i0)','CGLS updates reaching the cap above tolerance: ',ntruncated
    open(newunit=ic,file=trim(dest)//'/status'//trim(tag)//'.txt',status='new')
    if(admm_converged(hist(:,last),tol)) then
      stop_status='converged'
    else
      stop_status='max_iterations'
      print '(a,i0,a)','ADMM budget reached on level ',level,' before meeting the ADMM and CGNR tolerances.'
    end if
    write(ic,'(a)') trim(stop_status)
    close(ic)
    deallocate(a,w0,ref)
    level_end=omp_get_wtime()
    level_s=level_end-level_start
    write(stats_unit,'(*(g0,:,","))') trim(survey_name),trim(method_name),level,n,nc,nd,omp_get_max_threads(),lambda,rho, &
      rmse0,hist(2,last),hist(9,last),hist(3:4,last),last, &
      nint(sum(hist(6,:last)),kind=int64),ntruncated,trim(stop_status),setup_s,assembly_s,solve_s,transfer_s, &
      level_s-assembly_s-solve_s-transfer_s,level_s,level_end-run_start
    flush(stats_unit)
    write(*,'(a,i0,2a,a,i0,2(a,f12.3))') 'Level ',level,' status=',trim(stop_status), &
      ' CGLS_capped_above_tol=',ntruncated,' level_s=',level_s,' cumulative_s=',level_end-run_start
    flush(output_unit)
  end do
  deallocate(s)
  close(stats_unit)
  close(tvlog)
contains
  subroutine save_iteration_history()
    integer::f,k
    open(newunit=f,file=trim(dest)//'/iteration_history'//trim(tag)//'.csv',status='new',action='write')
    write(f,'(a)') 'iteration,wrms,rms_nT,primal_norm,dual_norm,primal_tolerance,dual_tolerance,'// &
                   'primal_ratio,dual_ratio,cgls_steps,cgls_relative_residual,cgls_target'
    do k=1,last
      write(f,'(i0,8(",",es24.16e3),",",i0,2(",",es24.16e3))') k,hist(2,k),hist(9:13,k),hist(3:4,k), &
            nint(hist(6,k)),hist(7,k),hist(14,k)
    end do
    close(f)
  end subroutine
  subroutine save_state(suffix)
    character(*),intent(in)::suffix
    integer::f
    open(newunit=f,file=trim(dest)//'/state'//suffix//'.bin',status='new',action='write', &
         access='stream',form='unformatted')
    write(f) s
    close(f)
  end subroutine
  subroutine model(suffix)
    character(*),intent(in)::suffix
    integer::f,jj
    open(newunit=f,file=trim(dest)//'/Inverse_solution_magnetic'//suffix//'.txt',status='new')
    do jj=1,nc
      write(f,'(sp,5(es24.16e3,1x),ss,i0)') cell_center(g%full(jj),n,edge),s(jj,1),g%rock(jj),g%full(jj)
    end do
    close(f)
  end subroutine
  subroutine read_obs(path,v)
    character(*),intent(in)::path
    real(dp),allocatable,intent(out)::v(:,:)
    character(1024)::line
    integer::f,i,total,ios,pass
    open(newunit=f,file=path,status='old',action='read')
    do pass=1,2
      i=0
      do
        read(f,'(a)',iostat=ios) line
        if(is_iostat_end(ios)) exit
        if(ios/=0) error stop 'Unreadable survey file.'
        if(index(line,achar(13))>0) line(index(line,achar(13)):)=' '
        if(len_trim(line)==0) cycle
        i=i+1
        if(pass==2) then
          if(i>total) error stop 'Survey changed while reading.'
          read(line,*,iostat=ios) v(i,:)
          if(ios/=0) error stop 'Invalid survey row.'
        end if
      end do
      if(pass==1) then
        if(i<1) error stop 'No observations.'
        total=i;allocate(v(i,6));rewind(f)
      end if
    end do
    close(f)
    if(i/=total.or..not.all(ieee_is_finite(v))) error stop 'Invalid survey.'
  end subroutine
end program
