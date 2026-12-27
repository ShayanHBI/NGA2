module m
   use, intrinsic :: iso_fortran_env, only: WP=>real64,QP=>real128
   implicit none
   interface
      pure function expm1(x) bind(C,name='expm1')
         use, intrinsic :: iso_c_binding, only: c_double
         real(c_double), value :: x
         real(c_double) :: expm1
      end function
   end interface
contains
include 'body.inc'
end module
program t
   use m
   implicit none
   real(WP) :: u(10),a,b,c,d,ST,rT,r1,r2,dt,X1(2,2),X2(2,2),dX,e1,e2,e3,emax(3)
   real(QP) :: Z(6,6),E(6,6),P(6,6),S(2,2),Y1(2,2),Y2(2,2),nrm
   integer :: i,k,n,q
   emax=0; call random_seed(put=[(i,i=1,64)])
   do i=1,20000
      call random_number(u)
      a=10**(4*u(1)-2); d=10**(4*u(2)-2); b=sqrt(a*d)*0.9_WP*u(3)*u(8); c=sqrt(a*d)*0.9_WP*u(4)*u(8)
      rT=10**(8*u(5)-4); r1=10**(6*u(6)-3); r2=10**(6*u(7)-3); dt=1
      if (u(9)<0.1) r1=0; if (u(10)<0.1) r2=0; if (mod(i,11)==0) rT=0
      if (mod(i,7)==0) then; b=0; c=0; d=a; r2=r1*(1+1e-5_WP*u(9)); end if
      ST=a+d-b-c
      call cf_response(a,b,c,d,a*d-b*c,ST,rT,r1,r2,dt,X1,X2,dX)
      S=reshape(real([a,c,b,d],QP),[2,2]); Z=0
      Z(1:2,1:2)=-matmul(S,reshape(real([r1+rT,-rT,-rT,r2+rT],QP),[2,2])); Z(1,3)=1; Z(2,4)=1; Z(3,5)=1; Z(4,6)=1
      nrm=maxval(sum(abs(Z),2)); q=max(0,ceiling(log(real(nrm,WP))/log(2.0_WP))+3); Z=Z/2.0_QP**q
      E=0; do k=1,6; E(k,k)=1; end do; P=E
      do n=1,28; P=matmul(P,Z)/n; E=E+P; end do
      do n=1,q; E=matmul(E,E); end do
      Y1=matmul(E(1:2,3:4),S); Y2=matmul(E(1:2,5:6),S)
      emax(1)=max(emax(1),real(maxval(abs(X1-Y1))/maxval(abs(Y1)),WP)); emax(2)=max(emax(2),real(maxval(abs(X2-Y2))/maxval(abs(Y2)),WP))
      emax(3)=max(emax(3),real(abs(dX/(Y1(1,1)*Y1(2,2)-Y1(1,2)*Y1(2,1))-1),WP))
   end do
   print '(a,3es10.2)','max relative error of X1, X2, det X1 against quadruple exponential:',emax
end program
