!> Gas-branch verification: (1) gas_act counts/moments/exponent on a tension sweep; (2) 0D strain-rate ramp s=K*(edot*tm-alpha) with the
!> solver's update (activation at step start, then exact growth), gate (4pi/3)*(mg+3)*G3>=smax/K logged
program gas_check
   use precision, only: WP
   use step3_mod
   implicit none
   real(WP) :: T,p0,psat,rho,K,s,dG(0:3),mg,G(0:3),Gn(0:3),smax,tm,dt,v,edot,alpha,sg
   logical :: conv,gated
   integer :: n,ic
   integer, parameter :: ncase=7
   character(len=8), dimension(ncase) :: nm=['mono    ','b4      ','b6p2    ','b4r3    ','b4r4    ','b6r3    ','b6r4    ']
   real(WP), dimension(ncase) :: Nc=[1.0e9_WP,1.0e12_WP,1.0e12_WP,1.0e10_WP,1.0e10_WP,1.0e12_WP,1.0e12_WP]
   real(WP), dimension(ncase) :: bc=[0.0_WP,4.0_WP,6.2_WP,4.0_WP,4.0_WP,6.2_WP,6.2_WP]
   real(WP), dimension(ncase) :: Rl=[1.3e-6_WP,0.1e-6_WP,0.1e-6_WP,1.0e-8_WP,1.0e-8_WP,1.0e-8_WP,1.0e-8_WP]
   real(WP), dimension(ncase) :: Rh=[1.7e-6_WP,100.0e-6_WP,100.0e-6_WP,1.0e-5_WP,1.0e-5_WP,1.0e-5_WP,1.0e-5_WP]
   real(WP), dimension(ncase) :: ed=[2.0e3_WP,2.0e3_WP,2.0e3_WP,1.0e3_WP,1.0e4_WP,1.0e3_WP,1.0e4_WP]
   call setup(1.0_WP)
   T=293.15_WP; p0=101325.0_WP
   call rm%get_psat(T,psat,conv)
   call liq_state(p0,T,rho,K)
   sg=235.8e-3_WP*(1.0_WP-T/647.096_WP)**1.256_WP*(1.0_WP-0.625_WP*(1.0_WP-T/647.096_WP))
   open(10,file='gas_check_sweep.txt'); open(11,file='gas_check_ramp.txt')
   write(10,'("# psat rho K S p0 =",5es23.15)') psat,rho,K,sg,p0
   write(11,'("# psat rho K S p0 =",5es23.15)') psat,rho,K,sg,p0
   do ic=1,ncase
      rm%cav_gas_N=Nc(ic); rm%cav_gas_b=bc(ic); rm%cav_gas_Rlo=Rl(ic); rm%cav_gas_Rhi=Rh(ic); rm%cav_gas_p0=p0
      write(10,'("# case ",a," N b Rlo Rhi ",4es14.6)') nm(ic),Nc(ic),bc(ic),Rl(ic),Rh(ic)
      do n=0,80
         s=1.0e3_WP*10.0_WP**(real(n,WP)/20.0_WP)
         call rm%gas_act(T,s,0.0_WP,dG,mg)
         write(10,'(a,7es23.15)') trim(nm(ic)),s,dG,mg
      end do
      ! Ramp: tension from saturation at rate K*edot, relieved by the activated bubbles only
      edot=ed(ic); dt=1.0e-10_WP/max(1.0_WP,ed(ic)/2.0e3_WP); tm=0.0_WP; G=0.0_WP; smax=0.0_WP; gated=.false.; s=0.0_WP
      write(11,'("# case ",a," N b Rlo Rhi edot ",5es14.6)') nm(ic),Nc(ic),bc(ic),Rl(ic),Rh(ic),edot
      do n=1,4000000
         alpha=4.0_WP*Pi/3.0_WP*G(3)
         s=K*(edot*tm-alpha)
         if (s.le.0.0_WP.and.tm.gt.0.0_WP.and.smax.gt.0.0_WP) exit
         if (s.gt.0.0_WP) then
            call rm%gas_act(T,s,smax,dG,mg)
            v=sqrt(2.0_WP*s/(3.0_WP*rho))
            Gn=G+dG
            G(0)=Gn(0)
            G(1)=Gn(1)+v*dt*Gn(0)
            G(2)=Gn(2)+2.0_WP*v*dt*Gn(1)+(v*dt)**2*Gn(0)
            G(3)=Gn(3)+3.0_WP*v*dt*Gn(2)+3.0_WP*(v*dt)**2*Gn(1)+(v*dt)**3*Gn(0)
            smax=max(smax,s)
            if (.not.gated.and.4.0_WP*Pi/3.0_WP*(mg+3.0_WP)*G(3).ge.smax/K) then
               gated=.true.
               write(11,'("# gate t s mg ",3es23.15)') tm,s,mg
            end if
         end if
         tm=tm+dt
         if (mod(n,200).eq.0) write(11,'(a,4es23.15)') trim(nm(ic)),tm,s,4.0_WP*Pi/3.0_WP*G(3),G(0)
         if (s.lt.0.5_WP*smax) exit
      end do
   end do
end program gas_check
