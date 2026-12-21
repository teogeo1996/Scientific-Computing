! ABM2 | Theotokis Georgatos | portfolio edition of the MSc integrator
! Equal masses in three dimensions. All quantities use code units with G = 1.
program abm2
   use iso_fortran_env, only: dp => real64
   implicit none
   real(dp), allocatable :: x(:,:), xprev(:,:), v(:,:,:), a(:,:,:), m(:)
   real(dp) :: dt, t, kin, potential, energy0, maxix, errorv, errora
   real(dp), parameter :: relerr=0.01_dp
   integer :: n, i, k, step, timestep, steps, stride, out, halves, doubles
   character(32) :: mode
   logical :: binary

   call get_command_argument(1,mode)
   binary = mode == 'binary'
   if (.not.binary .and. mode /= '' .and. mode /= 'cluster') error stop 'Use cluster or binary'
   n=merge(2,75,binary)
   allocate(x(3,n),xprev(3,n),v(3,n,7),a(3,n,7),m(n))
   v=0
   a=0
   m=1
   if (binary) then
      ! Unit separation, unit masses, angular speed sqrt(2).
      steps=2048
      stride=128
      dt=2*acos(-1.0_dp)/(sqrt(2.0_dp)*steps)
      x=0
      x(1,:)=[0.5_dp,-0.5_dp]
      v(2,:,1)=sqrt(2.0_dp)*x(1,:)
   else
      steps=5000
      stride=250
      dt=1.e-10_dp
      call plummer(x,v(:,:,1),5000)
      x=x*0.5_dp/1.3_dp
      x=x-spread(sum(x,dim=2)/n,2,n)
      v(:,:,1)=v(:,:,1)-spread(sum(v(:,:,1),dim=2)/n,2,n)
      call energy(x,v(:,:,1),kin,potential)
      v(:,:,1)=v(:,:,1)*sqrt(-0.5_dp*potential/kin)
   end if

   t=0
   halves=0
   doubles=0
   call energy(x,v(:,:,1),kin,potential)
   energy0=kin+potential
   open(newunit=out,file=trim(merge('binary ','cluster',binary))//'.csv',status='replace')
   write(out,'(a)') 'step,time,body,x,y,z,vx,vy,vz'
   call snapshot(0,x,v(:,:,1))
   call gravity(x,a(:,:,1))

   ! Three velocity-Verlet steps supply four evenly spaced samples.
   do k=2,4
      x=x+v(:,:,k-1)*dt+0.5_dp*a(:,:,k-1)*dt**2
      call gravity(x,a(:,:,k))
      v(:,:,k)=v(:,:,k-1)+0.5_dp*(a(:,:,k)+a(:,:,k-1))*dt
      t=t+dt
   end do
   xprev=x
   timestep=5
   do step=4,steps
      ! Fourth-order Adams-Bashforth prediction.
      do i=1,n
         x(:,i)=xprev(:,i)+(dt/24.0)*(-9.0*v(:,i,timestep-4)&
            & + 37.0*v(:,i,timestep-3) - 59.0*v(:,i,timestep-2) + &
            &  55.0*v(:,i,timestep-1))
         v(:,i,timestep)=v(:,i,timestep-1)+&
            & (dt/24.0)*(-9.0*a(:,i,timestep-4) + 37.0*a(:,i,timestep-3) -&
            &  59.0*a(:,i,timestep-2) + 55.0*a(:,i,timestep-1))
      end do
      call gravity(x,a(:,:,timestep))

      ! One Adams-Moulton correction, followed by force re-evaluation.
      do i=1,n
         xprev(:,i)= xprev(:,i)+(dt/24.0)*(v(:,i,timestep-3) &
            & -  5*v(:,i,timestep-2) + 19*v(:,i,timestep-1) + 9*v(:,i,timestep))
         v(:,i,timestep)= v(:,i,timestep-1)+(dt/24.0)*&
            & (a(:,i,timestep-3) -  5*a(:,i,timestep-2) + 19*a(:,i,timestep-1)&
            & + 9*a(:,i,timestep))
      end do
      call gravity(xprev,a(:,:,timestep))
      t=t+dt
      if (mod(step,stride)==0) call snapshot(step,xprev,v(:,:,timestep))

      ! Fractional-change heuristic from ABM2. No rejected steps.
      if (.not.binary) then
         maxix=0
         do i=1,n
            do k=1,3
               errorv=19.*abs(v(k,i,timestep-1) - &
                  & v(k,i,timestep-2))/(abs(v(k,i,timestep-1)) + 1.d-5)/270.
               errora=19.*abs(a(k,i,timestep-1) - &
                  & a(k,i,timestep-2))/(abs(a(k,i,timestep-1)) + 1.d-5)/270.
               maxix=max(maxix,errorv)
               maxix=max(maxix,errora)
            end do
         end do
         if (maxix>relerr) then
            dt=dt/2
            halves=halves+1
            call refine(v,timestep)
            call refine(a,timestep)
            timestep=5
         else if (maxix<relerr*0.01_dp .and. timestep==7) then
            dt=2*dt
            doubles=doubles+1
            v(:,:,1:4)=v(:,:,1:7:2)
            a(:,:,1:4)=a(:,:,1:7:2)
            timestep=4
         end if
      end if
      if (timestep==7) then
         v(:,:,1:6)=v(:,:,2:7)
         a(:,:,1:6)=a(:,:,2:7)
      else
         timestep=timestep+1
      end if
   end do
   close(out)
   write(*,'(a,i0,a,i0)') 'Halvings: ',halves,'  doublings: ',doubles
contains
   subroutine refine(h,last)
      ! Interpolate half steps from five samples, discarding older coarse history.
      real(dp), intent(inout) :: h(:,:,:)
      integer, intent(in) :: last
      real(dp) :: f(3,n), y(3,n)
      f(:,:)=(-5.*h(:,:,last-4) + 28.*h(:,:,last-3) - &
         &    70.*h(:,:,last-2) + 140.*h(:,:,last-1) + 35.*h(:,:,last))/128.
      y(:,:)=(3.*h(:,:,last-4) - 20.*h(:,:,last-3) + &
         &    90.*h(:,:,last-2) + 60.*h(:,:,last-1) - 5.*h(:,:,last))/128.
      h(:,:,1:5:2)=h(:,:,last-2:last)
      h(:,:,2)=y
      h(:,:,4)=f
   end subroutine

   subroutine gravity(pos,acc)
      real(dp), intent(in) :: pos(:,:)
      real(dp), intent(out) :: acc(:,:)
      real(dp) :: dr(3), rad2
      integer :: i,j
      !$omp parallel do default(shared) private(j,dr,rad2) schedule(static)
      do i=1,n
         acc(:,i)=0
         do j=1,n
            if (i==j) cycle
            dr=pos(:,i)-pos(:,j)
            rad2=dot_product(dr,dr)
            acc(:,i)=acc(:,i)-m(j)*dr/(sqrt(rad2)*rad2)
         end do
      end do
      !$omp end parallel do
   end subroutine

   subroutine energy(pos,vel,ke,pe)
      real(dp), intent(in) :: pos(:,:),vel(:,:)
      real(dp), intent(out) :: ke,pe
      integer :: i,j
      real(dp) :: dr(3)
      ke=0.5_dp*sum(m*sum(vel**2,dim=1))
      pe=0
      !$omp parallel do private(j,dr) reduction(+:pe)
      do i=1,n-1
         do j=i+1,n
            dr=pos(:,i)-pos(:,j)
            pe=pe-m(i)*m(j)/sqrt(dot_product(dr,dr))
         end do
      end do
      !$omp end parallel do
   end subroutine

   subroutine snapshot(index,pos,vel)
      integer, intent(in) :: index
      real(dp), intent(in) :: pos(:,:),vel(:,:)
      real(dp) :: ke,pe
      integer :: i
      call energy(pos,vel,ke,pe)
      write(*,'(a,i5,a,es12.4,a,es12.4)') 'Step ',index,'  time ',t,'  |dE/E0| ',abs((ke+pe-energy0)/energy0)
      do i=1,n
         write(out,'(i0,",",es25.16e3,",",i0,6(",",es25.16e3))') index,t,i,pos(:,i),vel(:,i)
      end do
   end subroutine

   subroutine plummer(r,v,seed)
      real(dp), intent(out) :: r(:,:),v(:,:)
      integer, intent(in) :: seed
      integer :: p,length
      integer, allocatable :: seeds(:)
      real(dp) :: a(8),ri,twopi
      call random_seed(size=length)
      allocate(seeds(length))
      seeds=seed
      call random_seed(put=seeds)
      twopi=2*acos(-1.0_dp)
      ! Isotropic Plummer sample with a finite radial cut.
      do p=1,n
         30   call random_number(a(1))
         if (a(1)<1.0e-10) go to 30
         ri=(a(1)**(-2.0_dp/3) - 1.0)**(-0.5)
         if (ri>14.6154) go to 30
         call random_number(a(2))
         call random_number(a(3))
         r(3,p)=(1.0 - 2.0*a(2))*ri
         r(1,p)=sqrt(ri**2 - r(3,p)**2)*cos(twopi*a(3))
         r(2,p)=sqrt(ri**2 - r(3,p)**2)*sin(twopi*a(3))
         32   call random_number(a(4))
         call random_number(a(5))
         a(6)=a(4)**2*(1.0 - a(4)**2)**3.5
         if (0.1*a(5)>a(6)) go to 32
         a(8) = a(4)*sqrt(2.0_dp)/(1.0 + ri**2)**0.25
         call random_number(a(6))
         call random_number(a(7))
         v(3,p) = (1.0 - 2.0*a(6))*a(8)
         v(1,p) = sqrt(a(8)**2 - v(3,p)**2)*cos(twopi*a(7))
         v(2,p) = sqrt(a(8)**2 - v(3,p)**2)*sin(twopi*a(7))
      end do
   end subroutine
end program abm2
