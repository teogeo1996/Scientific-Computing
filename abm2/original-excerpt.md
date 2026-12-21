# Original MSc implementation

Theotokis Georgatos, ABM2.f90, lines 226-279. This excerpt contains the prediction, two parallel force evaluations and the correction. It uses declarations from the surrounding program. The runnable edition is in [src/ABM2.f90](src/ABM2.f90).

```fortran
	Do i=1,n
		x(1:dim,i)=xprev(1:dim,i)+(dt/24.0)*(-9.0*v(1:dim,i,timestep-4)&
		& + 37.0*v(1:dim,i,timestep-3) - 59.0*v(1:dim,i,timestep-2) + &
&  55.0*v(1:dim,i,timestep-1))
!move objects use 3 dimensions in the code
		v(1:dim,i,timestep)=v(1:dim,i,timestep-1)+& 
& (dt/24.0)*(-9.0*a(1:dim,i,timestep-4) + 37.0*a(1:dim,i,timestep-3) -& 
&  59.0*a(1:dim,i,timestep-2) + 55.0*a(1:dim,i,timestep-1))
 !change velocity
	end do 
!===================!
!Now we calculate the new accelaration
!$omp parallel do default(shared) private(j, dr, rad2) schedule(dynamic)
	Do i=1,n
		Do j=1,n
			IF (i==j) THEN 
	 			cycle
			end if 
			dr(1:dim)=x(1:3,i)-x(1:3,j)
!! distance of the two objects in x and y coordinates
			rad2= dr(1)*dr(1)+dr(2)*dr(2) +dr(3)*dr(3)
!! distance of the two objects
			a(1:dim,i,timestep)=a(1:dim,i,timestep)-G*m(j)* & 
& dr(1:dim)/(sqrt(rad2)*rad2)
!calculate the new acceleration of the objects
		end do
	end  do
!$omp end parallel do
	!Corector!
	Do i=1,n
	xprev(1:dim,i)= xprev(1:dim,i)+(dt/24.0)*(v(1:dim,i,timestep-3) &
& -  5*v(1:dim,i,timestep-2) + 19*v(1:dim,i,timestep-1) + 9*v(1:dim,i,timestep))
	v(1:dim,i,timestep)= v(1:dim,i,timestep-1)+(dt/24.0)*& 
& (a(1:dim,i,timestep-3) -  5*a(1:dim,i,timestep-2) + 19*a(1:dim,i,timestep-1)&
& + 9*a(1:dim,i,timestep))
	end do 
!$omp parallel do default(shared) private(j, dr, rad2) schedule(dynamic)
			Do i=1,n
			a(1:3,i,timestep)=0

		Do j=1,n
			IF (i==j) THEN 
	 			cycle
			end if 
			dr(1:dim)=xprev(1:dim,i)-xprev(1:dim,j)
!! distance of the two objects in x and y coordinates
			rad2= dr(1)*dr(1)+dr(2)*dr(2)+dr(3)*dr(3) 
!! distance of the two objects
		a(1:dim,i,timestep)=a(1:dim,i,timestep)-G*m(j)*dr(1:dim )&
& /(sqrt(rad2)*rad2)!calculate the new acceleration of the objects
		end do

	end do 
!$omp end parallel do
```
