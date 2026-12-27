import sys
p=sys.argv[1]; s=open(p).read()
def rep(a,b,n=1):
    global s
    assert s.count(a)==n,(s.count(a),a); s=s.replace(a,b)
rep("   logical  :: mass_step=.false.\n","   logical  :: mass_step=.false.,test_nochem=.false.\n   real(WP) :: test_Yv=1.0_WP\n")
rep("            rhoG=gas%get_rho_from_p_T(p=psat,T=TG,y=[1.0_WP,0.0_WP])","            rhoG=gas%get_rho_from_p_T(p=psat,T=TG,y=[test_Yv,1.0_WP-test_Yv])")
rep("gas%get_e_from_p_T(p=psat,T=TG,y=[1.0_WP,0.0_WP])","gas%get_e_from_p_T(p=psat,T=TG,y=[test_Yv,1.0_WP-test_Yv])")
rep("            pQ(i,j,k,solver%Yg_lo)=pQ(i,j,k,2)\n","            pQ(i,j,k,solver%Yg_lo)=test_Yv*pQ(i,j,k,2)\n")
rep("         call param_read('Mass step',mass_step,default=.false.)\n","         call param_read('Mass step',mass_step,default=.false.)\n         call param_read('Test Yv',test_Yv,default=1.0_WP)\n         call param_read('Test no chemistry',test_nochem,default=.false.)\n")
rep("      call apply_heat_step(fs=fs,dt=time%dt,time=time%t,R_T=R_T,stats=hs,coupled=.true.,rates=RA,mstats=ms)\n","""      if (test_nochem) then
         ms=0.0_WP
         call apply_heat_step(fs=fs,dt=time%dt,time=time%t,R_T=R_T,stats=hs,coupled=.true.)
      else
         call apply_heat_step(fs=fs,dt=time%dt,time=time%t,R_T=R_T,stats=hs,coupled=.true.,rates=RA,mstats=ms)
      end if
""")
open(p,'w').write(s)
