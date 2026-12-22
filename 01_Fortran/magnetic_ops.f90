module magnetic_ops
  use iso_fortran_env, only: real64
  use ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  integer, parameter, public :: dp=real64
  public :: corner, data_forward, data_adjoint, reg_forward, reg_adjoint, reg_colsum, &
            physical, logit, prolong, cell_center, stencil, make_stencil, sensitivity_weights
  type stencil
    integer, allocatable :: l(:,:), r(:,:)
    real(dp), allocatable :: c(:,:)
  end type
contains
  pure function cell_center(k,n,edge) result(c)
    integer,intent(in)::k,n(3)
    real(dp),intent(in)::edge(2,3)
    real(dp)::c(3)
    integer::i(3)
    i=[mod((k-1)/n(2),n(1)),mod(k-1,n(2)),(k-1)/(n(1)*n(2))]
    c=edge(1,:)+(real(i,dp)+0.5_dp)*(edge(2,:)-edge(1,:))/n
  end function

  elemental real(dp) function physical(eta,lo,hi)
    real(dp),intent(in)::eta,lo,hi
    real(dp)::t
    t=exp(-abs(eta))
    if(eta>=0) then
      physical=hi-(hi-lo)*t/(1+t)
    else
      physical=lo+(hi-lo)*t/(1+t)
    end if
    ! Keep the next logarithm finite even when the logistic rounds to an endpoint.
    physical=max(nearest(lo,1.0_dp),min(nearest(hi,-1.0_dp),physical))
  end function

  elemental real(dp) function logit(m,lo,hi)
    real(dp),intent(in)::m,lo,hi
    logit=log(m-lo)-log(hi-m)
  end function

  pure real(dp) function logplus(x,r,other2)
    real(dp),intent(in)::x,r,other2
    if(x < -0.9_dp*r) then
      logplus=log(other2/(r-x))
    else
      logplus=log(r+x)
    end if
  end function

  pure real(dp) function angle(a,b)
    real(dp),intent(in)::a,b
    if(b/=0) then
      angle=atan(a/b)
    else if(a/=0) then
      angle=sign(acos(0.0_dp),a)
    else
      angle=0
    end if
  end function

  pure real(dp) function corner(x,y,z,g)
    real(dp),intent(in)::x,y,z,g(5)
    real(dp)::r
    r=sqrt(x*x+y*y+z*z)
    corner=g(1)*logplus(x,r,y*y+z*z)+g(2)*logplus(y,r,x*x+z*z)+g(3)*logplus(z,r,x*x+y*y) &
          +g(4)*angle(x*z,r*y)+g(5)*angle(y*z,r*x)
  end function

  subroutine data_forward(a,x,y)
    real(dp),intent(in),contiguous::a(:,:),x(:)
    real(dp),intent(out),contiguous::y(:)
    integer::j,k,chunk,nd
    external dgemv
    nd=size(a,1); chunk=max(1,huge(1)/nd/2)
    ! Each BLAS call fits LP64 even when the complete matrix has over 2^31 entries.
    y=0
    do j=1,size(x),chunk
      k=min(chunk,size(x)-j+1)
      call dgemv('N',nd,k,1.0_dp,a(:,j:j+k-1),nd,x(j:j+k-1),1,1.0_dp,y,1)
    end do
  end subroutine

  subroutine data_adjoint(a,y,x)
    real(dp),intent(in),contiguous::a(:,:),y(:)
    real(dp),intent(out),contiguous::x(:)
    integer::j,k,chunk,nd
    external dgemv
    nd=size(a,1);chunk=max(1,huge(1)/nd/2)
    do j=1,size(x),chunk
      k=min(chunk,size(x)-j+1)
      call dgemv('T',nd,k,1.0_dp,a(:,j:j+k-1),nd,y,1,0.0_dp,x(j:j+k-1),1)
    end do
  end subroutine

  subroutine make_stencil(n,h,id,full,op,tv_length)
    integer,intent(in)::n(3),id(:),full(:)
    real(dp),intent(in)::h(3)
    type(stencil),intent(out)::op
    real(dp),intent(in),optional::tv_length
    real(dp)::ell
    integer::s(3),i,j,t,ij,right
    if(any(h<=0).or..not.all(ieee_is_finite(h))) error stop 'Invalid finite difference spacing.'
    ell=1.0_dp
    if(present(tv_length)) ell=tv_length
    if(.not.ieee_is_finite(ell).or.ell<=0) error stop 'Invalid TV length.'
    s=[n(2),1,n(1)*n(2)]
    allocate(op%l(size(full),3),op%r(size(full),3),op%c(size(full),3))
    do j=1,3
      do i=1,size(full)
        ! ell denotes the fixed TV coefficient beta. Use beta/h(j) only for pairs of active neighbours.
        t=full(i);ij=mod((t-1)/s(j),n(j));right=i
        if(ij<n(j)-1) then
          if(id(t+s(j))>0) right=id(t+s(j))
        end if
        op%l(i,j)=i;op%r(i,j)=right
        op%c(i,j)=merge(ell/h(j),0.0_dp,right/=i)
      end do
    end do
  end subroutine

  subroutine sensitivity_weights(a,volume,reference,density,w)
    real(dp),intent(in),contiguous::a(:,:)
    real(dp),intent(in)::volume
    real(dp),intent(inout)::reference
    real(dp),intent(out)::density(:),w(:)
    real(dp),allocatable::positive(:)
    integer::j,n,info
    external dlasrt
    if(volume<=0.or.reference<0.or..not.ieee_is_finite(reference)) error stop 'Invalid sensitivity normalization.'
    !$omp parallel do schedule(static)
    do j=1,size(a,2)
      density(j)=norm2(a(:,j))/volume
    end do
    !$omp end parallel do
    if(.not.all(ieee_is_finite(density))) error stop 'Nonfinite sensitivity density.'
    ! Use the median positive sensitivity per unit volume on M1 as the reference on all grids.
    if(reference==0) then
      positive=pack(density,density>0);n=size(positive)
      if(n==0) error stop 'No positive coarse sensitivity.'
      call dlasrt('I',n,positive,info)
      if(info/=0) error stop 'Cannot sort coarse sensitivity.'
      reference=(positive((n+1)/2)+positive((n+2)/2))/2
    end if
    w=max(density/reference,1.e-6_dp)
  end subroutine

  subroutine reg_forward(op,w,x,y)
    type(stencil),intent(in)::op
    real(dp),intent(in)::w(:),x(:)
    real(dp),intent(out)::y(:,:)
    integer::i,j
    y(:,1)=w*x
    do j=1,3
      do i=1,size(x)
        y(i,j+1)=op%c(i,j)*(x(op%r(i,j))-x(op%l(i,j)))
      end do
    end do
  end subroutine

  subroutine reg_adjoint(op,w,y,x)
    type(stencil),intent(in)::op
    real(dp),intent(in)::w(:),y(:,:)
    real(dp),intent(out)::x(:)
    real(dp)::v
    integer::i,j,l,r
    x=w*y(:,1)
    do j=1,3
      do i=1,size(x)
        l=op%l(i,j); r=op%r(i,j); v=op%c(i,j)*y(i,j+1)
        x(l)=x(l)-v;x(r)=x(r)+v
      end do
    end do
  end subroutine

  subroutine reg_colsum(op,w,x,squared)
    type(stencil),intent(in)::op
    real(dp),intent(in)::w(:)
    real(dp),intent(out)::x(:)
    logical,intent(in),optional::squared
    logical::sq
    real(dp)::c
    integer::i,j,l,r
    sq=.false.
    if(present(squared)) sq=squared
    x=abs(w)
    if(sq) x=w**2
    do j=1,3
      do i=1,size(x)
        l=op%l(i,j);r=op%r(i,j)
        c=abs(op%c(i,j))
        if(sq) c=c*c
        x(l)=x(l)+c;x(r)=x(r)+c
      end do
    end do
  end subroutine
  subroutine prolong(n,coarse,fine,method)
    character(*),intent(in)::method
    integer,intent(in)::n(3)
    real(dp),intent(in)::coarse(:,:)
    real(dp),allocatable,intent(out)::fine(:,:)
    real(dp),allocatable::a(:,:),b(:,:)
    integer::nc,nf
    nc=size(coarse,1);nf=size(coarse,2)
    allocate(a(2*nc,nf),b(4*nc,nf))
    call double_axis(n(2),1,coarse,a,method)
    call double_axis(n(1),2*n(2),a,b,method);deallocate(a)
    allocate(fine(8*nc,nf))
    call double_axis(n(3),4*n(1)*n(2),b,fine,method)
  end subroutine

  subroutine double_axis(na,s,x,y,method)
    character(*),intent(in)::method
    integer,intent(in)::na,s
    real(dp),intent(in)::x(:,:)
    real(dp),intent(out)::y(:,:)
    integer::j,l,k,f,b,o,base,st,num
    real(dp)::u,w(0:2)
    ! Child centres lie a quarter coarse spacing either side of the parent.
    do j=0,2*na-1
      u=0.5_dp*j-0.25_dp
      select case(method)
      case('cmg-triquadric')
        ! Use three coarse cell centres per axis for triquadratic interpolation and one-sided extrapolation.
        num=min(na,3)
        st=max(0,min(nint(u)-1,na-num))
      case default
        error stop 'Unknown CMG transfer method.'
      end select
      u=u-st; w=1
      do l=0,num-1
        do k=0,num-1
          if(k/=l) w(l)=w(l)*(u-k)/real(l-k,dp)
        end do
      end do
      do f=1,size(x,2)
        do b=0,size(x,1)-1,na*s
          o=2*b+j*s+1; base=b+st*s+1
          y(o:o+s-1,f)=w(0)*x(base:base+s-1,f)
          do l=1,num-1
            y(o:o+s-1,f)=y(o:o+s-1,f)+w(l)*x(base+l*s:base+(l+1)*s-1,f)
          end do
        end do
      end do
    end do
  end subroutine
end module
