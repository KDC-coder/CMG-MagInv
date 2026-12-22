module inversion
  use magnetic_ops
  use omp_lib, only: omp_get_wtime
  use iso_fortran_env, only: output_unit
  use ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: solve_level, admm_converged, optimality_trace
  type :: optimality_trace
    integer :: unit=0,budget=0,original_stop=0
    real(dp) :: solve_start=0,level_start=0,run_start=0,target=0,relative_gap=0
    logical :: reached=.false.
  end type
contains
  pure logical function admm_converged(row,tol)
    real(dp),intent(in)::row(:),tol
    ! Require both ADMM residual ratios <= 1 and a CGNR relative residual <= tol. WRMS only monitors the fit.
    admm_converged=all(row(3:4)<=1._dp).and.row(7)<=tol
    ! In adaptive solves, the CGNR target must also reach the final tolerance.
    if(size(row)==14) admm_converged=admm_converged.and.row(14)<=tol
  end function

  subroutine solve_level(op,volume,w0,a,data,mref,lo,hi,rho,lambda,maxit,maxcg,tol,state,pred,hist,last, &
                         penalty,failure,screening,data_weights,equilibrate,check_original,level,adaptive,trace)
    type(stencil),intent(in)::op
    integer,intent(in)::maxit,maxcg
    real(dp),intent(in)::volume,w0(:),lo,hi,rho,lambda,tol,mref(:)
    real(dp),intent(in),contiguous::a(:,:),data(:)
    real(dp),intent(inout),contiguous::state(:,:) ! m, four slack components, four multiplier components
    real(dp),intent(out),contiguous::pred(:),hist(:,:)
    integer,intent(out)::last
    real(dp),intent(out),optional::penalty
    character(*),intent(out),optional::failure
    logical,intent(in),optional::screening,equilibrate,check_original,adaptive
    real(dp),intent(in),optional::data_weights(:)
    integer,intent(in),optional::level
    type(optimality_trace),intent(inout),optional::trace
    logical::reject_on_cap,detailed_history,jacobi,guard,progress,adapt,tracing,original_ok,target_mode
    character(96)::reason
    real(dp),allocatable::acol(:),rcol(:),pre(:),d(:),step(:),work(:),grad(:),search(:)
    real(dp),allocatable::r1(:),q1(:),r2(:,:),q2(:,:)
    real(dp),allocatable::original_col(:),norm_ratio(:)
    real(dp)::original_norm0,step_start,cg_tol
    real(dp)::scale,rmse,rpri,rdual,epsp,epsd,bnorm,den,g0,g1,g2,alpha,relcg
    integer::nc,nd,i,k,j,it,used,limit
    if(present(failure)) failure=''
    reject_on_cap=.false.
    if(present(screening)) reject_on_cap=screening
    tracing=.false.;target_mode=.false.;limit=maxit
    if(present(trace)) tracing=trace%unit/=0.and..not.reject_on_cap
    if(tracing) then
      target_mode=trace%target>0
      if(target_mode) limit=trace%budget
      if(limit<1.or.limit>size(hist,2)) error stop 'Invalid optimality trace budget.'
      trace%original_stop=0;trace%reached=.false.
      write(trace%unit,'(a)') 'iteration,solve_s,level_s,cumulative_s,wrms,data_term,amplitude_term,jump_term,'// &
        'objective,primal_norm,primal_ratio,multiplier_violation_fraction,multiplier_max_ratio,gap_l1,gap_box,'// &
        'gap,relative_gap,original_stop,gap_target,gap_reached'
    end if
    progress=present(level).and..not.reject_on_cap
    jacobi=.false.
    if(present(equilibrate)) jacobi=equilibrate
    guard=.false.
    if(present(check_original)) guard=jacobi.and.check_original
    last=0
    nc=size(a,2); nd=size(a,1)
    detailed_history=size(hist,1)==14
    adapt=.false.
    if(present(adaptive)) adapt=adaptive.and..not.reject_on_cap
    if(adapt.and..not.detailed_history) error stop 'Adaptive CGLS requires the target in the history.'
    if(detailed_history) then
      if(.not.present(data_weights)) error stop 'Physical RMS needs observation weights.'
      if(size(data_weights)/=nd.or.any(data_weights<=0)) error stop 'Invalid observation weights for physical RMS.'
    else if(size(hist,1)/=8) then
      error stop 'ADMM history requires 8 or 14 fields.'
    end if
    allocate(acol(nc),rcol(nc),pre(nc),d(nc),step(nc),work(nc),grad(nc),search(nc), &
             r1(nd),q1(nd),r2(nc,4),q2(nc,4))
    scale=sqrt(rho*volume)
    if(guard) then
      allocate(original_col(nc),norm_ratio(nc))
      call reg_colsum(op,w0,original_col)
    end if
    !$omp parallel do schedule(static)
    do i=1,nc
      if(jacobi) then
        acol(i)=sum(a(:,i)**2)
        if(guard) original_col(i)=sum(abs(a(:,i)))+scale*original_col(i)
      else
        acol(i)=sum(abs(a(:,i)))
      end if
    end do
    !$omp end parallel do
    if(jacobi) then
      ! The diagonal of Psi_h^T Psi_h starts at w^2 per cell. Each incident active face adds (beta/h)^2.
      call reg_colsum(op,w0,rcol,squared=.true.)
      acol=1/sqrt(acol+scale**2*rcol)
    else
      call reg_colsum(op,w0,rcol)
    end if
    call data_forward(a,state(:,1),pred)
    if(tracing) then
      work=state(:,1)-mref
      call reg_forward(op,w0,work,q2)
      r2=state(:,2:5)-q2
      rpri=sqrt(sum(r2*r2))
      epsp=1.e-4_dp*(2*sqrt(real(nc,dp))+max(sqrt(sum(state(:,2:5)**2)),sqrt(sum(q2*q2))))
      call record_optimality(0,.false.)
      if(.not.ieee_is_finite(trace%relative_gap)) then
        call report_failure('Nonfinite initial optimality certificate.');return
      end if
    end if
    do k=1,limit
      if(progress) step_start=omp_get_wtime()
      cg_tol=tol
      if(adapt.and.k>1.and.k<maxit) then
        ! Use the larger of the two preceding ADMM residual ratios to set the CGNR tolerance.
        ! The first step and steps at or beyond maxit use the final tolerance.
        cg_tol=max(tol,min(1.e-2_dp,tol*min(10._dp,maxval(hist(3:4,k-1))/1.5_dp)**3))
      end if
      d=(state(:,1)-lo)*(hi-state(:,1))/(hi-lo)
      if(jacobi) then
        ! Near a bound, the derivative of the inverse logit can be too small to divide by safely.
        pre=acol
        where(d>sqrt(epsilon(1.0_dp))*(hi-lo)) pre=pre/d
        ! Recover the original scaled gradient from the Jacobi gradient without a second adjoint.
        if(guard) norm_ratio=(1/sqrt(100.0_dp+d*original_col))/pre
      else
        pre=1/sqrt(100.0_dp+d*(acol+scale*rcol))
      end if
      d=d*pre
      ! Scale the regularization block and its right-hand side by sqrt(rho * V_h) in the CGNR solve.
      work=state(:,1)-mref
      call reg_forward(op,w0,work,q2)
      r2=scale*(state(:,2:5)-q2+state(:,6:9)/rho)
      r1=data-pred
      call normal_residual()
      search=grad; g1=dot_product(grad,grad); g0=g1
      if(.not.ieee_is_finite(g1)) then
        call report_failure('Nonfinite initial CGLS residual.');return
      end if
      step=0; used=0; relcg=0
      if(g0>0) then
        if(guard) then
          original_norm0=norm2(norm_ratio*grad)
          if(original_norm0<=0.or..not.ieee_is_finite(original_norm0)) then
            call report_failure('Invalid original CGLS residual scale.');return
          end if
        end if
        do it=1,maxcg
          work=d*search
          call data_forward(a,work,q1)
          call reg_forward(op,w0,work,q2)
          q2=scale*q2
          den=dot_product(q1,q1)+sum(q2*q2)
          if(den<=0 .or. .not.ieee_is_finite(den)) then
            call report_failure('CGLS search direction broke down.');return
          end if
          alpha=g1/den; step=step+alpha*search
          r1=r1-alpha*q1; r2=r2-alpha*q2
          call normal_residual()
          g2=dot_product(grad,grad)
          if(.not.ieee_is_finite(g2)) then
            call report_failure('Nonfinite CGLS residual.');return
          end if
          relcg=sqrt(g2)/sqrt(g0); used=it
          if(progress.and.it<maxcg.and.(it==1.or.mod(it,50)==0)) then
            write(*,'(4(a,i0),2(a,es12.4),a,f10.2)') 'Level ',level,' ADMM ',k,' CGLS ',it,'/',maxcg, &
              ' scaled_rel=',relcg,' target=',cg_tol,' elapsed_s=',omp_get_wtime()-step_start
            flush(output_unit)
          end if
          if(guard.and.(relcg<=cg_tol.or.it==maxcg)) &
            relcg=max(relcg,norm2(norm_ratio*grad)/original_norm0)
          if(relcg<=cg_tol) exit
          search=grad+(g2/g1)*search; g1=g2
        end do
      end if
      ! One missed inner tolerance already disqualifies a screening candidate.
      if(reject_on_cap.and.used==maxcg.and.relcg>tol) then
        write(reason,'(a,i0,a,i0,a,es10.3,a,es10.3)') 'ADMM ',k,', CGLS ',used,': relative residual ',relcg,' > ',tol
        call report_failure(trim(reason));return
      end if
      state(:,1)=physical(logit(state(:,1),lo,hi)+pre*step,lo,hi)
      work=state(:,1)-mref
      call reg_forward(op,w0,work,q2)
      ! After the model update, q2 = Psi_h(m - mref) without the least squares factor sqrt(rho * V_h).
      r2=state(:,2:5)
      do j=1,4
        work=q2(:,j)-state(:,5+j)/rho
        state(:,1+j)=sign(max(abs(work)-lambda/rho,0.0_dp),work)
      end do
      r2=r2-state(:,2:5)
      call reg_adjoint(op,w0,r2,work)
      rdual=rho*norm2(work)
      r2=state(:,2:5)-q2
      rpri=sqrt(sum(r2*r2))
      state(:,6:9)=state(:,6:9)+rho*r2
      call reg_adjoint(op,w0,state(:,6:9),work)
      bnorm=max(sqrt(sum(state(:,2:5)**2)),sqrt(sum(q2*q2)))
      epsp=1.e-4_dp*(2*sqrt(real(nc,dp))+bnorm)
      epsd=1.e-4_dp*(sqrt(real(nc,dp))+norm2(work))
      call data_forward(a,state(:,1),pred)
      rmse=sqrt(sum((pred-data)**2)/real(nd,dp))
      ! History fields 5 and 8 both store lambda, which stays fixed throughout the solve.
      hist(1:8,k)=[real(k,dp),rmse,rpri/epsp,rdual/epsd,lambda,real(used,dp),relcg,lambda]
      if(detailed_history) then
        hist(9:13,k)=[1.e9_dp*norm2((pred-data)/data_weights)/sqrt(real(nd,dp)),rpri,rdual,epsp,epsd]
        hist(14,k)=cg_tol
      end if
      if(.not.all(ieee_is_finite(hist(:,k)))) then
        call report_failure('Nonfinite ADMM history.');return
      end if
      last=k
      original_ok=admm_converged(hist(:,k),tol)
      if(tracing) then
        call record_optimality(k,original_ok)
        if(.not.ieee_is_finite(trace%relative_gap)) then
          call report_failure('Nonfinite optimality certificate.');return
        end if
      end if
      if(progress) then
        write(*,'(2(a,i0),3(a,es12.4),2(a,i0),2(a,es12.4),a,l1,a,f10.2)') 'ADMM ',k,' Level ',level, &
          ' WRMS=',rmse,' primal_ratio=',hist(3,k),' dual_ratio=',hist(4,k),' CGLS=',used,'/',maxcg, &
          ' rel=',relcg,' target=',cg_tol,' capped_above_tol=',used==maxcg.and.relcg>cg_tol,' step_s=',omp_get_wtime()-step_start
        flush(output_unit)
      else if(k==1.or.mod(k,10)==0) then
        write(*,'(a,i0,a,3es13.4)') 'ADMM ',k,'  RMSE, primal, dual ',hist(2:4,k)
      end if
      if(target_mode) then
        if(trace%reached) exit
      else if(original_ok) then
        exit
      end if
    end do
    if(present(penalty)) penalty=volume*sum(abs(q2))
  contains
    subroutine record_optimality(iter,passes)
      ! q2 is Psi(m-mref). Scratch arrays here are refreshed before the next CGNR solve.
      integer,intent(in)::iter
      logical,intent(in)::passes
      real(dp)::now,fit,amp,jump,obj,l1_gap,box_gap,gap,frac,vmax
      logical::first_stop
      r1=pred-data
      fit=0.5_dp*dot_product(r1,r1)
      amp=lambda*volume*sum(abs(q2(:,1)))
      jump=lambda*volume*sum(abs(q2(:,2:4)))
      obj=fit+amp+jump
      ! The multiplier is per unit volume. Clip only the copy used in the certificate.
      frac=real(count(abs(state(:,6:9))>lambda*(1+1.e-10_dp)),dp)/(4._dp*nc)
      vmax=maxval(abs(state(:,6:9)))/lambda
      r2=max(-lambda,min(lambda,state(:,6:9)))
      l1_gap=volume*sum(abs(q2)*(lambda+sign(1._dp,q2)*r2))
      call data_adjoint(a,r1,grad)
      call reg_adjoint(op,w0,r2,work)
      grad=grad-volume*work
      box_gap=sum(grad*(state(:,1)-merge(lo,hi,grad>=0)))
      gap=l1_gap+box_gap
      trace%relative_gap=gap/max(1._dp,abs(obj))
      first_stop=passes.and.trace%original_stop==0.and.iter<=maxit
      if(first_stop) trace%original_stop=iter
      trace%reached=target_mode.and.passes.and.trace%relative_gap<=trace%target
      now=omp_get_wtime()
      write(trace%unit,'(i0,16(",",es24.16e3),",",i0,",",es24.16e3,",",i0)') iter,now-trace%solve_start, &
        now-trace%level_start,now-trace%run_start,sqrt(2*fit/nd),fit,amp,jump,obj,rpri,rpri/epsp,frac,vmax, &
        l1_gap,box_gap,gap,trace%relative_gap,merge(1,0,first_stop),trace%target,merge(1,0,trace%reached)
      flush(trace%unit)
    end subroutine

    subroutine report_failure(reason)
      character(*),intent(in)::reason
      if(present(failure)) then
        failure=reason
      else
        print '(a)',reason
        error stop 'ADMM numerical failure.'
      end if
    end subroutine
    subroutine normal_residual()
      call data_adjoint(a,r1,grad)
      call reg_adjoint(op,w0,r2,work)
      grad=d*(grad+scale*work)
    end subroutine
  end subroutine
end module
