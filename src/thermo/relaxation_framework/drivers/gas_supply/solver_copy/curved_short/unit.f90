program unit
   use precision, only: WP
   use gas_supply_tools
   implicit none
   real(WP), parameter :: C=0.712072942688729395977214179754_WP
   real(WP), dimension(9), parameter :: qs=[1.0e-4_WP,0.01_WP,0.1_WP,0.5_WP,1.0_WP,2.0_WP,3.0_WP,10.0_WP,100.0_WP]
   real(WP), dimension(3) :: n,xI,xf,xa,xb,p,e,ep,x
   real(WP) :: q,h,es,a,b,r0,r1,h0,h1,num,dT,K0,K1,hk,zeta,rho,dz,g,gfd,u(20),W0,W1,q0,q1,W
   real(WP), dimension(9) :: emean,edeff,erat,econd,eq2,ehat
   integer :: i,it,k,d,m,nc(9),nsk
   logical :: ok
   emean=0; edeff=0; erat=0; econd=0; eq2=0; ehat=0; nc=0; nsk=0
   call random_seed()
   do it=1,4000
      call random_number(u)
      n=u(1:3)-0.5_WP; n=n/sqrt(sum(n**2))
      xI=(u(4:6)-0.5_WP)*0.5_WP
      d=1+int(3*u(7))
      h=0.05_WP+0.85_WP*u(8); es=1.5_WP+2.0_WP*u(9)
      xf=xI+(u(10:12)-0.5_WP)*2.0_WP+n
      xa=xf; xb=xf; xa(d)=xa(d)-0.5_WP; xb(d)=xb(d)+0.5_WP
      do i=1,9
         q=qs(i)
         ! means: interfacial (slab), pure (cube)
         gs_curved=.false.; a=gs_mean(q,n,h,.true.,0.0_WP); b=gs_mean(q,n,es,.false.,0.0_WP)
         gs_curved=.true.;  r0=gs_mean(q,n,h,.true.,0.0_WP); r1=gs_mean(q,n,es,.false.,0.0_WP)
         edeff(i)=max(edeff(i),abs(gs_deff(q,h,0.0_WP)*q/a-1.0_WP),abs(r0/a-1.0_WP))
         emean(i)=max(emean(i),abs(r1/b-1.0_WP))
         ! face ratio with a given W
         W=0.3_WP
         gs_curved=.false.; call gs_ratio2(d,xf,n,xI,.true.,h,W,q,1.0_WP,r0,h0,0.0_WP)
         gs_curved=.true.;  call gs_ratio2(d,xf,n,xI,.true.,h,W,q,1.0_WP,r1,h1,0.0_WP)
         if (r0.gt.0.0_WP) then
            erat(i)=max(erat(i),abs(r1/r0-1.0_WP)); ehat(i)=max(ehat(i),abs(h1-h0))
         end if
         ! conductance, both cells pure (far) and one interfacial
         do m=1,2
            gs_curved=.false.; call gs_cond(d,xf,n,xI,q,xa,xb,m.eq.2,h,.false.,h,num,dT,ok,0.0_WP)
            K0=-1.0_WP; if (ok.and.abs(dT).ge.1.0e-6_WP) K0=num/dT
            gs_curved=.true.;  call gs_cond(d,xf,n,xI,q,xa,xb,m.eq.2,h,.false.,h,num,dT,ok,0.0_WP)
            K1=-1.0_WP; if (ok.and.abs(dT).ge.1.0e-6_WP) K1=num/dT
            ! Physical faces only: positive conductance, direction with a normal component
            if (K0.gt.0.0_WP.and.K0.lt.5.0_WP.and.abs(n(d)).gt.0.2_WP.and.dot_product(n,xa-xI).gt.1.0_WP.and.dot_product(n,xb-xI).gt.1.0_WP.and.m.eq.1) econd(i)=max(econd(i),abs(K1/K0-1.0_WP))
         end do
         ! two-value thickness
         gs_curved=.false.; call gs_two_values(n,h,.true.,es,0.6_WP,1.0_WP,W0,q0,0.0_WP)
         gs_curved=.true.;  call gs_two_values(n,h,.true.,es,0.6_WP,1.0_WP,W1,q1,0.0_WP)
         if (i.eq.1.and.q0.gt.2.0e-4_WP) eq2(1)=max(eq2(1),abs(q1/q0-1.0_WP))
      end do
   end do
   print '(a)','max relative difference curved(hk=0) - flat, per q = 1e-4 .01 .1 .5 1 2 3 10 100'
   print '(a,9es9.1)','slab mean (d_eff)   ',edeff
   print '(a,9es9.1)','cube mean           ',emean
   print '(a,9es9.1)','face ratio r        ',erat
   print '(a,9es9.1)','slope hat (abs)     ',ehat
   print '(a,9es9.1)','conductance, pure   ',econd
   print '(a,es9.1)','two-value q (W=0.6): ',eq2(1)
   ! gradient of Theta by finite differences
   gs_curved=.true.; g=0.0_WP; gfd=0.0_WP; dz=0.0_WP; nsk=0
   do it=1,20000
      call random_number(u)
      n=u(1:3)-0.5_WP; n=n/sqrt(sum(n**2))
      hk=(u(4)-0.5_WP)*0.6_WP; q=0.05_WP+4.0_WP*u(5)
      p=(u(6:8)-0.5_WP)*3.0_WP+1.6_WP*n
      call gs_zeta(p,n,hk,zeta,e,rho)
      if (zeta.le.0.01_WP.or.rho.le.0.1_WP) cycle
      nsk=nsk+1
      dz=max(dz,abs(zeta-merge((1.0_WP-1.0_WP/rho)/hk,zeta,abs(hk).gt.0.01_WP)))
      do k=1,3
         x=p; x(k)=x(k)+1.0e-5_WP; call gs_zeta(x,n,hk,r0,ep,a); r0=gs_psi(q*r0)/q
         x=p; x(k)=x(k)-1.0e-5_WP; call gs_zeta(x,n,hk,r1,ep,a); r1=gs_psi(q*r1)/q
         b=exp(-C*(q*zeta)**3)/rho**2*e(k)
         g=max(g,abs((r0-r1)/2.0e-5_WP-b))
      end do
   end do
   print '(a,es9.1,a,es9.1,a,i0)','grad Theta: max |FD-analytic| ',g,'  |zeta-(1-1/rho)/hk| ',dz,'  points ',nsk
   ! slab mean against a fine midpoint rule, curved
   print '(a)','slab mean, 8 points against 20000-point rule (rel. err), dg=0.8, q=0.01 1 3, hk=-0.2 0 0.2 0.4'
   do i=1,4
      hk=-0.2_WP+0.2_WP*real(i-1,WP)
      do k=1,3
         q=0.01_WP; if (k.eq.2) q=1.0_WP; if (k.eq.3) q=3.0_WP
         a=0.0_WP
         do it=1,20000
            h=1.6_WP*(real(it,WP)-0.5_WP)/20000.0_WP
            a=a+gs_psi(q*h/(1.0_WP+hk*h))/q/20000.0_WP
         end do
         qs_out: block
            print '(a,f5.2,a,f5.2,a,f9.6,a,es9.1,a,f9.6)',' hk=',hk,' q=',q,' d_eff=',a,' err=',gs_deff(q,0.8_WP,hk)/a-1.0_WP,' flat d_eff=',gs_deff(q,0.8_WP,0.0_WP)
         end block qs_out
      end do
   end do
end program unit
