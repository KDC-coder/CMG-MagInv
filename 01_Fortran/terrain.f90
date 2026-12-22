module terrain
  use magnetic_ops
  use ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: mesh,read_dem,build_mesh,terrain_kernel,prism,transfer,gather_fine_state,weights,ground
  type mesh
    integer :: n(3)
    real(dp) :: h(3),edge(2,3)
    integer,allocatable :: id(:),full(:)
    real(dp),allocatable :: rock(:),surface(:,:)
    type(stencil) :: op
  end type
contains
  subroutine read_dem(path,x,y,z)
    character(*),intent(in)::path
    real(dp),allocatable,intent(out)::x(:),y(:),z(:,:)
    real(dp),allocatable::xx(:,:),yy(:,:)
    integer::i,u,nx,ny,ios
    character(32768)::line
    open(newunit=u,file=path//'/Xdem.csv',status='old',action='read')
    read(u,'(a)') line
    nx=1
    do i=1,len_trim(line)
      if(line(i:i)==',') nx=nx+1
    end do
    ny=1
    do
      read(u,'(a)',iostat=ios) line
      if(is_iostat_end(ios)) exit
      if(ios/=0) error stop 'Invalid DEM file.'
      if(line/='') ny=ny+1
    end do
    close(u)
    if(min(nx,ny)<2) error stop 'DEM too small.'
    allocate(xx(nx,ny),yy(nx,ny),z(nx,ny),x(nx),y(ny))
    call matrix('Xdem.csv',xx);call matrix('Ydem.csv',yy);call matrix('Zdem.csv',z)
    x=xx(:,1);y=yy(1,:)
    if(any(x(2:)<=x(:nx-1)).or.any(y(2:)<=y(:ny-1))) error stop 'DEM axes not increasing.'
    do i=1,ny
      if(any(abs(xx(:,i)-x)>1.e-6_dp).or.any(abs(yy(:,i)-y(i))>1.e-6_dp)) error stop 'DEM not rectilinear.'
    end do
  contains
    subroutine matrix(name,v)
      character(*),intent(in)::name
      real(dp),intent(out)::v(:,:)
      integer::f,j,s
      open(newunit=f,file=path//'/'//name,status='old',action='read')
      do j=1,ny
        read(f,'(a)',iostat=s) line
        if(s/=0) error stop 'Missing DEM row.'
        read(line,*,iostat=s) v(:,j)
        if(s/=0) error stop 'Invalid DEM row.'
      end do
      close(f)
      if(.not.all(ieee_is_finite(v))) error stop 'Nonfinite DEM.'
    end subroutine
  end subroutine

  pure integer function interval(axis,x) result(l)
    real(dp),intent(in)::axis(:),x
    integer::r,m
    l=1;r=size(axis)
    do while(r-l>1)
      m=(l+r)/2
      if(x>=axis(m)) then
        l=m
      else
        r=m
      end if
    end do
  end function

  pure real(dp) function ground(ax,ay,z,x,y)
    real(dp),intent(in)::ax(:),ay(:),z(:,:),x,y
    integer::i,j
    real(dp)::tx,ty
    i=interval(ax,x);j=interval(ay,y)
    tx=(x-ax(i))/(ax(i+1)-ax(i));ty=(y-ay(j))/(ay(j+1)-ay(j))
    if(tx+ty<=1) then
      ground=-((1-tx-ty)*z(i,j)+tx*z(i+1,j)+ty*z(i,j+1))
    else
      ground=-((1-ty)*z(i+1,j)+(1-tx)*z(i,j+1)+(tx+ty-1)*z(i+1,j+1))
    end if
  end function

  subroutine build_mesh(n,edge,x,y,z,g,tv_length)
    integer,intent(in)::n(3)
    real(dp),intent(in)::edge(2,3),x(:),y(:),z(:,:)
    type(mesh),intent(out)::g
    real(dp),intent(in),optional::tv_length
    integer::nxy,i,j,k,p,t,hx,hy,hz,ii,na,ns
    real(dp)::lo(3),frac(product(n))
    if(edge(1,1)<x(1)-1.e-6_dp.or.edge(2,1)>x(size(x))+1.e-6_dp.or. &
       edge(1,2)<y(1)-1.e-6_dp.or.edge(2,2)>y(size(y))+1.e-6_dp) error stop 'DEM does not cover model.'
    g%n=n;g%edge=edge;g%h=(edge(2,:)-edge(1,:))/n;nxy=n(1)*n(2)
    allocate(g%id(product(n)),g%surface(16,nxy));g%id=0
    do i=1,n(1)
      do j=1,n(2)
        p=(i-1)*n(2)+j;lo=edge(1,:)+[i-1,j-1,0]*g%h
        do hx=1,4
          do hy=1,4
            g%surface(4*(hx-1)+hy,p)=ground(x,y,z,lo(1)+(hx-0.5_dp)*g%h(1)/4,lo(2)+(hy-0.5_dp)*g%h(2)/4)
          end do
        end do
      end do
    end do
    na=0
    do k=1,n(3)
      do p=1,nxy
        t=(k-1)*nxy+p;ns=0
        do hz=1,4
          ns=ns+count(edge(1,3)+(k-1+(hz-0.5_dp)/4)*g%h(3)>=g%surface(:,p))
        end do
        frac(t)=ns/64.0_dp
        if(ns>=32) then
          na=na+1;g%id(t)=na
        end if
      end do
    end do
    if(na==0.or.any(g%id((n(3)-1)*nxy+1:)==0)) error stop 'Model bottom must be below the terrain.'
    allocate(g%full(na),g%rock(na))
    do t=1,product(n)
      ii=g%id(t)
      if(ii>0) then
        g%full(ii)=t;g%rock(ii)=frac(t)
      end if
    end do
    call make_stencil(n,g%h,g%id,g%full,g%op,tv_length)
  end subroutine

  pure real(dp) function prism(lo,hi,f) result(v)
    real(dp),intent(in)::lo(3),hi(3),f(5)
    real(dp)::b(2,3)
    integer::i,j,k
    b(1,:)=lo;b(2,:)=hi;v=0
    do k=1,2
      do i=1,2
        do j=1,2
          v=v+(-1)**(i+j+k)*corner(b(i,1),b(j,2),b(k,3),f)
        end do
      end do
    end do
    v=v*1.e-7_dp
  end function

  subroutine terrain_kernel(g,xyz,direction,wd,a)
    type(mesh),intent(in)::g
    real(dp),intent(in)::xyz(:,:),direction(3),wd(:)
    real(dp),intent(out),contiguous::a(:,:)
    real(dp)::f(5),p,q,r,obs(3)
    integer::i
    p=direction(1);q=direction(2);r=direction(3);f=[2*q*r,2*p*r,2*p*q,r*r-q*q,r*r-p*p]
    !$omp parallel do private(obs) schedule(static)
    do i=1,size(wd)
      obs=xyz(i,:)
      call row(i,obs)
    end do
    !$omp end parallel do
  contains
    recursive subroutine row(d,observer)
      integer,intent(in)::d
      real(dp),intent(in)::observer(3)
      real(dp)::plane(0:g%n(2),0:g%n(1),0:1),z,x,y,org(3),lo(3),hi(3),c(3),val
      integer::k,i,j,p0,p1,t,id,col,hx,hy
      org=g%edge(1,:)-observer
      do k=0,g%n(3)
        p1=mod(k,2);p0=1-p1;z=org(3)+k*g%h(3)
        if(z>0) then
          do i=0,g%n(1)
            x=org(1)+i*g%h(1)
            do j=0,g%n(2)
              y=org(2)+j*g%h(2);plane(j,i,p1)=corner(x,y,z,f)
            end do
          end do
        end if
        if(k==0) cycle
        do i=1,g%n(1)
          do j=1,g%n(2)
            col=(i-1)*g%n(2)+j;t=(k-1)*g%n(1)*g%n(2)+col;id=g%id(t)
            if(id==0) cycle
            if(g%rock(id)==1.and.org(3)+(k-1)*g%h(3)>0) then
              val=1.e-7_dp*((plane(j,i,p1)-plane(j-1,i,p1))-(plane(j,i-1,p1)-plane(j-1,i-1,p1)) &
                   -(plane(j,i,p0)-plane(j-1,i,p0))+(plane(j,i-1,p0)-plane(j-1,i-1,p0)))
            else
              c=org+[i-1,j-1,k-1]*g%h;val=0
              do hx=1,4
                do hy=1,4
                  lo=c+[(hx-1)/4.0_dp,(hy-1)/4.0_dp,0.0_dp]*g%h
                  hi=c+[hx/4.0_dp,hy/4.0_dp,1.0_dp]*g%h
                  lo(3)=max(lo(3),g%surface((hx-1)*4+hy,col)-observer(3))
                  if(lo(3)>=hi(3)) cycle
                  ! Check that the observation lies outside the rock prism after clipping its top to the terrain.
                  if(all(lo<=0).and.all(hi>=0)) error stop 'Observation intersects a rock prism.'
                  val=val+prism(lo,hi,f)
                end do
              end do
            end if
            a(d,id)=val*wd(d)
          end do
        end do
      end do
    end subroutine
  end subroutine

  subroutine transfer(g,s,lo,hi,fine,method)
    character(*),intent(in)::method
    type(mesh),intent(in)::g
    real(dp),intent(in)::s(:,:),lo,hi
    real(dp),allocatable,intent(out)::fine(:,:)
    real(dp),allocatable::extension(:,:)
    integer::t,k,p,id,nxy
    ! Prolong the transformed magnetization alone or together with four slack and four multiplier components.
    nxy=g%n(1)*g%n(2);allocate(extension(product(g%n),size(s,2)))
    do p=1,nxy
      id=g%id((g%n(3)-1)*nxy+p)
      do k=g%n(3),1,-1
        t=(k-1)*nxy+p
        if(g%id(t)>0) id=g%id(t)
        extension(t,:)=s(id,:)
      end do
    end do
    extension(:,1)=logit(extension(:,1),lo,hi)
    call prolong(g%n,extension,fine,method)
    fine(:,1)=physical(fine(:,1),lo,hi)
  end subroutine

  subroutine gather_fine_state(g,fine,s)
    type(mesh),intent(in)::g
    real(dp),intent(in)::fine(:,:)
    real(dp),intent(out)::s(:,:)
    integer::j
    s=fine(g%full,:)
    ! Zero the directional slack and multiplier components where no active fine grid neighbour exists.
    do j=1,3
      where(g%op%c(:,j)==0)
        s(:,j+2)=0
        s(:,j+6)=0
      end where
    end do
  end subroutine

  subroutine weights(obs,wd)
    real(dp),intent(in)::obs(:,:)
    real(dp),intent(out)::wd(:)
    real(dp)::floor0,edge(2,2),dist(2),taper(2),pi
    integer::i
    floor0=.001_dp*maxval(abs(obs(:,4)));pi=acos(-1.0_dp)
    edge(1,:)=minval(obs(:,1:2),dim=1);edge(2,:)=maxval(obs(:,1:2),dim=1)
    if(any(obs(:,5)<=0).or.floor0<=0) error stop 'Invalid source uncertainty.'
    do i=1,size(wd)
      dist=min(obs(i,1:2)-edge(1,:),edge(2,:)-obs(i,1:2))
      taper=(1-cos(pi*min(dist/2000.0_dp,1.0_dp)))/2
      wd(i)=max(product(taper),.05_dp)/max(1/obs(i,5),floor0)
    end do
  end subroutine
end module
