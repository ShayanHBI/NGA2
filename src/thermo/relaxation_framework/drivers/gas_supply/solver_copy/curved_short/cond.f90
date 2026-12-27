program cond
   use precision, only: WP
   use gas_supply_tools
   implicit none
   real(WP), dimension(4), parameter :: qs=[0.5_WP,1.0_WP,2.0_WP,3.0_WP]
   real(WP), dimension(3) :: n,xI,xf,xa,xb
   real(WP) :: q,ha,hb,dga,num,dT,K0,K1,u(12),s0(2),s1(2),sd(2)
   integer :: i,it,d,t,m(2)
   logical :: ok,ina
   real(WP), allocatable :: rr(:,:)
   allocate(rr(200000,2))
   call random_seed()
   print '(a)','hk=0 conductance ratio num/dT: flat (unit slab along n) and curved code (3x3x3 cube), realistic faces'
   do i=1,4
      q=qs(i); m=0; s0=0; s1=0; sd=0
      do it=1,200000
         call random_number(u)
         n=abs(u(1:3)-0.5_WP); n=n/sqrt(sum(n**2))
         xI=n*(u(4)-0.5_WP)
         d=1+int(3*u(5))
         ! cell a next to the plane, b its neighbour into the gas
         xa=0.0_WP; if (u(6).gt.0.5_WP) xa(1+mod(d,3))=1.0_WP
         if (u(7).gt.0.7_WP) xa(d)=1.0_WP
         xb=xa; xb(d)=xb(d)+1.0_WP; xf=xa; xf(d)=xf(d)+0.5_WP
         ha=dot_product(n,xa-xI); hb=dot_product(n,xb-xI)
         if (n(d).lt.0.2_WP) cycle
         if (ha.lt.-0.45_WP) cycle
         ina=ha.lt.0.6_WP; t=merge(1,2,ina); dga=max(0.5_WP*(ha+0.5_WP),0.05_WP)
         gs_curved=.false.; call gs_cond(d,xf,n,xI,q,xa,xb,ina,dga,.false.,dga,num,dT,ok,0.0_WP)
         if (.not.ok.or.abs(dT).lt.1.0e-6_WP) cycle
         K0=num/dT
         gs_curved=.true.; call gs_cond(d,xf,n,xI,q,xa,xb,ina,dga,.false.,dga,num,dT,ok,0.0_WP)
         if (abs(dT).lt.1.0e-6_WP) cycle
         K1=num/dT
         m(t)=m(t)+1; s0(t)=s0(t)+K0; s1(t)=s1(t)+K1; rr(m(t),t)=abs(K1/K0-1.0_WP)
      end do
      do t=1,2
         call sort(rr(1:m(t),t))
         print '(a,f4.1,a,i0,a,i0,a,es9.1,a,es9.1,a,f7.3,a,f7.3)',' q=',q,' type ',t,' faces ',m(t),' |curved/flat-1|: median ',rr(m(t)/2,t),' 90% ',rr(9*m(t)/10,t),' | mean K flat ',s0(t)/m(t),' curved ',s1(t)/m(t)
      end do
   end do
contains
   subroutine sort(x)
      real(WP), intent(inout) :: x(:)
      integer :: g,i,j
      real(WP) :: v
      g=size(x)/2
      do while (g.gt.0)
         do i=g+1,size(x)
            v=x(i); j=i
            do while (j.gt.g)
               if (x(j-g).le.v) exit
               x(j)=x(j-g); j=j-g
            end do
            x(j)=v
         end do
         g=g/2
      end do
   end subroutine sort
end program cond
