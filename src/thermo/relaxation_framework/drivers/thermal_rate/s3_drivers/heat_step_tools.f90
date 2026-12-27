!> Heat step tools: face conductivity, capped face conductance and the closed-form interphase exchange
module heat_step_tools
   use precision, only: WP
   implicit none
   private

   public :: lr_kface,lr_Hface,lr_exchange

contains

   !> Harmonic mean of the conductivities of two cells; zero if either is not positive
   pure real(WP) function lr_kface(k1,k2) result(kf)
      real(WP), intent(in) :: k1,k2
      if (k1.le.0.0_WP.or.k2.le.0.0_WP) then
         kf=0.0_WP
      else
         kf=2.0_WP*k1*k2/(k1+k2)
      end if
   end function lr_kface

   !> Conductance of a face over the step per unit cell volume (eq. lr_Hf); C1,C2 are the phase heat capacities per unit cell volume
   pure real(WP) function lr_Hface(dt,kf,w,d,dx,C1,C2,dim) result(H)
      real(WP), intent(in) :: dt,kf,w,d,dx,C1,C2
      integer,  intent(in) :: dim
      if (w.le.0.0_WP.or.min(C1,C2).le.0.0_WP) then
         H=0.0_WP
      else
         H=min(dt*kf*w/(d*dx),min(C1,C2)/(2.0_WP*real(dim,WP)))
      end if
   end function lr_Hface

   !> Heat given by the liquid per unit cell volume (eq. lr_heat_sol) from the temperatures after conduction and HI=R_T*dt
   pure real(WP) function lr_exchange(Cl,Cg,Tl,Tg,HI) result(Q)
      real(WP), intent(in) :: Cl,Cg,Tl,Tg,HI
      if (HI.le.0.0_WP.or.Cl.le.0.0_WP.or.Cg.le.0.0_WP) then
         Q=0.0_WP
      else
         Q=(Tl-Tg)/(1.0_WP/HI+1.0_WP/Cl+1.0_WP/Cg)
      end if
   end function lr_exchange

end module heat_step_tools
