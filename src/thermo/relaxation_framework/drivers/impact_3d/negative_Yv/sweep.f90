program t
   use precision, only: WP
   use gas_supply_tools
   implicit none
   real(WP) :: n(3),xf(3),h,W,q,r,hat,es,ex,res,u(8),rmax(2),emax(2),lin
   integer :: v,c,m,k,nb(2),nn
   integer, parameter :: vv(4)=[0,1,2,3]
   real(WP), parameter :: qmin=1.0e-4_WP
   do v=1,1
      nb=0; emax=0; rmax=0; nn=0
      call random_seed(size=k); call random_seed(put=[(17*m,m=1,k)])
      do m=1,200000
         call random_number(u)
         n=u(1:3)-0.5_WP; n=n/sqrt(sum(n**2))
         c=1; if (u(4).gt.0.5_WP) c=2
         ! interfacial: d_g in (0,0.5); pure: centre height 0.05 to 1.2
         h=merge(0.5_WP*u(5),0.05_WP+1.15_WP*u(5),c.eq.1)
         es=3.0_WP
         W=1.0_WP-10.0_WP**(-14.0_WP*u(6))
         if (W.le.0.0_WP) cycle
         xf=h*n; xf(1)=xf(1)+0.5_WP*sign(1.0_WP,n(1))*merge(1.0_WP,-1.0_WP,u(7).gt.0.5_WP)
         call gs_two_values(n,h,c.eq.1,es,W,1.0_WP,ex,q,0.0_WP)
         call gs_ratio2(1,xf,n,[0.0_WP,0.0_WP,0.0_WP],c.eq.1,h,ex,q,0.5_WP,r,hat,0.0_WP)
         if (ex.ge.1.0_WP) cycle
         nn=nn+1
         if (ex*r.gt.1.0_WP+1.0e-10_WP) then; nb(c)=nb(c)+1; emax(c)=max(emax(c),ex*r-1.0_WP); end if
         lin=gs_mean(qmin,n,h,c.eq.1,0.0_WP)/gs_mean(qmin,n,es,.false.,0.0_WP)
         if (ex.gt.lin) then
            res=abs(gs_mean(q,n,h,c.eq.1,0.0_WP)/gs_mean(q,n,es,.false.,0.0_WP)-ex)
            rmax(c)=max(rmax(c),res)
         end if
      end do
      print '(a,i8,a,2i7,a,2es10.2,a,2es10.2)','n',nn,' beyond outer interf,pure',nb,' max excess',emax,' residual of gf_ell',rmax
   end do
end program t
