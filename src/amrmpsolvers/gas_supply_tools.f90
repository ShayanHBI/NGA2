!> Gas supply tools: outer-flow fit, model and solver edge values, convected face ratio and donor values
!> Frame: index coordinates x=(X-plo)/dx; cell (i,j,k) spans [i,i+1], node (i,j,k) sits at (i,j,k); lengths in dx
module gas_supply_tools
   use precision, only: WP
   implicit none
   private

   public :: gs_psi,gs_Ipsi,gs_G,gs_ramp,gs_tangents,gs_fit,gs_Umod,gs_edge_model,gs_strip,gs_ratio
   public :: gs_donor_test,gs_donor_Y,gs_donor_T
   public :: gs_surf,gs_candidates,gs_ul,gs_nsmax
   public :: gs_depth,gs_wmin
   public :: gs_cond
   public :: gs_mean,gs_two_values,gs_ratio2
   public :: gs_curved,gs_zeta,gs_deff

   ! Curved layer profile in gs_mean, gs_two_values, gs_ratio2 and gs_cond (key Layer shape); false gives the flat forms
   logical :: gs_curved=.false.

   ! Length of a strip below the higher end of its edge: T=max(0,max(eta_a,eta_b)+gs_depth)
   real(WP), parameter :: gs_depth=2.5_WP
   ! Floor of rho/R=1+kappa*eta/2 on a concave interface, only reached near the centre of curvature
   real(WP), parameter :: gs_wmin=0.05_WP
   ! Largest number of candidate faces of a fit
   integer, parameter :: gs_nsmax=3*10*11*11

   ! C=Gamma(4/3)**3 and lim x-Ipsi(x)
   real(WP), parameter :: gs_C=0.712072942688729395977214179754_WP
   real(WP), parameter :: gs_Jinf=0.566046680363159700449670550463_WP
   real(WP), parameter :: pi=3.14159265358979323846264338327950288_WP

   ! psi and J=x*psi-Ipsi on [1,3.75] (width 0.25, local variable in [-1,1]); series in y=-C x^3 below 1 (gen_coef.py)
   real(WP), dimension(0:13,0:10), parameter :: gs_cpsi=reshape([ &
      9.06171380544293137e-01_WP,4.53515454586184627e-02_WP,-7.66342465677599411e-03_WP,2.95640291383850217e-04_WP,5.51756226272914733e-05_WP, &
      -3.86243137246037548e-06_WP,-4.58296959023123154e-07_WP,3.47342839297387987e-08_WP,3.65924626394989004e-09_WP,-2.31674746627214455e-10_WP, &
      -2.78646321794809479e-11_WP,1.16947155781485402e-12_WP,1.87543487987050518e-13_WP,-3.72567361832657338e-15_WP,9.69321015048599355e-01_WP, &
      1.96328118360353243e-02_WP,-4.95579868880308139e-03_WP,5.33624558144618426e-04_WP,1.63992897400321558e-06_WP,-5.44513606928202390e-06_WP, &
      2.15446554405713383e-07_WP,4.33115835704295278e-08_WP,-2.82361563469902114e-09_WP,-3.03036392801761617e-10_WP,2.42773691589687970e-11_WP, &
      2.01783341174852908e-12_WP,-1.64175270202725584e-13_WP,-1.27692966428910356e-14_WP,9.92902917624206571e-01_WP,5.88730073941966421e-03_WP, &
      -2.07562411517591078e-03_WP,3.81411810733914909e-04_WP,-3.17549188838782087e-05_WP,-8.62111963558727664e-07_WP,4.01481291974110114e-07_WP, &
      -1.66899842687280325e-08_WP,-2.87414004400353507e-09_WP,2.61610385014104772e-10_WP,1.46831936968862465e-11_WP,-2.39056851838076658e-12_WP, &
      -5.41714561367787946e-14_WP,1.69470019057274961e-14_WP,9.98913617548711885e-01_WP,1.14393438885644324e-03_WP,-5.36944521873225218e-04_WP, &
      1.44157917766029524e-04_WP,-2.30289735667812466e-05_WP,1.84118544854449627e-06_WP,3.61139825487892940e-08_WP,-2.31280456275098682e-08_WP, &
      1.54376620669396589e-09_WP,1.07867076721204704e-10_WP,-1.97931486133914745e-11_WP,1.16102853745908870e-13_WP,1.45089371433956205e-13_WP, &
      -6.18865288888045527e-15_WP,9.99897207784510633e-01_WP,1.34724028781577402e-04_WP,-8.12248066281357254e-05_WP,2.94615460137652153e-05_WP, &
      -7.00758964920119031e-06_WP,1.09692866544309071e-06_WP,-1.00192887123665278e-07_WP,1.51861383027369327e-09_WP,8.85316128996899501e-10_WP, &
      -1.04720133016648283e-10_WP,9.67863235221676333e-13_WP,8.40437093596092950e-13_WP,-6.29330878374011916e-14_WP,-2.66744949324786191e-15_WP, &
      9.99994386764851528e-01_WP,8.99613432565426947e-06_WP,-6.77499400486641665e-06_WP,3.16378220177018780e-06_WP,-1.01542460932851671e-06_WP, &
      2.33472018855894633e-07_WP,-3.84635933409976029e-08_WP,4.27304945217273513e-09_WP,-2.38094253007386046e-10_WP,-1.26464560461821761e-11_WP, &
      3.87447085223466259e-12_WP,-2.94062488851674092e-13_WP,-6.63054123054724034e-15_WP,2.91548244906478267e-15_WP,9.99999834839982893e-01_WP, &
      3.18596939356719794e-07_WP,-2.93106851722890390e-07_WP,1.70465792390751385e-07_WP,-6.99639011231319109e-08_WP,2.13880243131564554e-08_WP, &
      -4.99536630462670607e-09_WP,8.94671740480135404e-10_WP,-1.19950711941623674e-10_WP,1.10174893561225851e-11_WP,-4.49055175072519817e-13_WP, &
      -4.64741838890292836e-14_WP,9.91267253086135618e-15_WP,-6.91406050521660749e-16_WP,9.99999997555192088e-01_WP,5.59770411462852853e-09_WP, &
      -6.17748063358419858e-09_WP,4.36581386786912227e-09_WP,-2.21334247675755955e-09_WP,8.53925383069243181e-10_WP,-2.59305144713053258e-10_WP, &
      6.31294206339374379e-11_WP,-1.24028347087912225e-11_WP,1.95386016375123105e-12_WP,-2.40216865956891548e-13_WP,2.12726381145704933e-14_WP, &
      -9.18999169870038416e-16_WP,-6.29437161934265465e-17_WP,9.99999999982997156e-01_WP,4.56424367870648159e-11_WP,-5.95106401292610241e-11_WP, &
      5.01414634796157065e-11_WP,-3.06350689749171120e-11_WP,1.44331358175935335e-11_WP,-5.44164822785611423e-12_WP,1.68088601654261466e-12_WP, &
      -4.31656502866197432e-13_WP,9.28680997396349697e-14_WP,-1.67494541723846950e-14_WP,2.51855074114568294e-15_WP,-3.15296556013959401e-16_WP, &
      2.94403719969337169e-17_WP,9.99999999999948153e-01_WP,1.61557128386717521e-13_WP,-2.45696760399261645e-13_WP,2.43037863300225774e-13_WP, &
      -1.75636632678759902e-13_WP,9.87324394273146137e-14_WP,-4.48758006285593261e-14_WP,1.69209180445657037e-14_WP,-5.38764069158326749e-15_WP, &
      1.46555947721851489e-15_WP,-3.42185460532402594e-16_WP,6.94370918270259602e-17_WP,-1.30285088030484735e-17_WP,1.92690489957704996e-18_WP, &
      9.99999999999999889e-01_WP,2.32214705797926664e-16_WP,-4.07409765855125754e-16_WP,4.67155216302377165e-16_WP,-3.93450889556041755e-16_WP, &
      2.59328654986324318e-16_WP,-1.39154286646290878e-16_WP,6.24415384301306750e-17_WP,-2.38923585619854023e-17_WP,7.89066766600290806e-18_WP, &
      -2.25154862284588652e-18_WP,5.73099568579293472e-19_WP,-1.45665450726175134e-19_WP,2.81718267714307582e-20_WP],[14,11])
   real(WP), dimension(0:13,0:10), parameter :: gs_cj=reshape([ &
      4.40902743234031835e-01_WP,5.10204886409457714e-02_WP,-5.78688114770933414e-03_WP,-3.06023393591167518e-04_WP,8.97888527728560890e-05_WP, &
      1.17232696870761278e-06_WP,-9.17920679702330475e-07_WP,-1.00271761762835996e-08_WP,7.91571293279397476e-09_WP,1.45948807629852064e-10_WP, &
      -5.74090390531752602e-11_WP,-1.85076346949929504e-12_WP,3.43474816312765543e-13_WP,1.74431731185214972e-14_WP,5.18764154590453330e-01_WP, &
      2.69951162745485709e-02_WP,-5.58717245735201092e-03_WP,3.20750543381926440e-04_WP,5.22822046650287382e-05_WP,-7.32306919785940407e-06_WP, &
      -2.70962659873689388e-07_WP,8.26369867994736119e-08_WP,8.54728092303554051e-10_WP,-7.30410093161860515e-10_WP,-7.03079018669737942e-13_WP, &
      5.53329892256593426e-12_WP,2.81645577895437935e-16_WP,-3.64967857287372155e-14_WP,5.53566969798165442e-01_WP,9.56686370155695499e-03_WP, &
      -3.00493289094714948e-03_WP,4.46825516177952410e-04_WP,-1.58443859296211051e-05_WP,-4.57642382917036614e-06_WP,5.62603767661725460e-07_WP, &
      1.58946282735013617e-08_WP,-6.49593814688315123e-09_WP,1.05767984082119389e-10_WP,5.32818919464199211e-11_WP,-2.21613087402127516e-12_WP, &
      -3.55063327493422618e-13_WP,2.12888700711167809e-14_WP,5.63892095129378212e-01_WP,2.14487697910583112e-03_WP,-9.35275079208761138e-04_WP, &
      2.25550718988536928e-04_WP,-2.96645206472870319e-05_WP,1.14932535934023104e-06_WP,2.59503868993856437e-07_WP,-3.94957302696699241e-08_WP, &
      3.64929290281572065e-10_WP,3.73780332664853331e-10_WP,-2.49736507945494092e-11_WP,-2.03151681663883130e-12_WP,2.82831955982753399e-13_WP, &
      5.13373718471923828e-15_WP,5.65819109649134955e-01_WP,2.86288561160851992e-04_WP,-1.64182462285936115e-04_WP,5.58370513935728632e-05_WP, &
      -1.21291080658213081e-05_WP,1.63021444914839454e-06_WP,-9.86464821318724256e-08_WP,-7.50789780915941127e-09_WP,2.04739414584048629e-09_WP, &
      -1.24161812768678755e-10_WP,-9.72281553251902230e-12_WP,1.89590439230231028e-12_WP,-3.85163914953882237e-14_WP,-1.29271052082743467e-14_WP, &
      5.66032934312557745e-01_WP,2.13658190234288906e-05_WP,-1.55283523662083968e-05_WP,6.94939989546539722e-06_WP,-2.11502886567450427e-06_WP, &
      4.52953583849344834e-07_WP,-6.70310326093305910e-08_WP,6.02739316427089090e-09_WP,-9.81079567091902586e-11_WP,-5.64902532696847719e-11_WP, &
      7.77751343136010894e-12_WP,-2.58115105662082306e-13_WP,-4.82577917838073370e-14_WP,6.15843108742434387e-15_WP,5.66046236562158134e-01_WP, &
      8.36316965811389340e-07_WP,-7.49493177061832565e-07_WP,4.23047134048819273e-07_WP,-1.67674072426946129e-07_WP,4.91471737096869673e-08_WP, &
      -1.08849172582059531e-08_WP,1.81329550052953988e-09_WP,-2.17016160535255052e-10_WP,1.55930524737538103e-11_WP,6.10839109034944799e-14_WP, &
      -1.73023566776495737e-13_WP,2.04147221791383715e-14_WP,-6.71221202557617877e-16_WP,5.66046673205298667e-01_WP,1.60933993295572516e-08_WP, &
      -1.74104003143028282e-08_WP,1.20369248173185727e-08_WP,-5.95406457196432514e-09_WP,2.23370122870008417e-09_WP,-6.56551721920370395e-10_WP, &
      1.53714390068677180e-10_WP,-2.87533933841024304e-11_WP,4.23925552120297007e-12_WP,-4.70779056384826502e-13_WP,3.38612267663039583e-14_WP, &
      -2.30205331506956057e-16_WP,-2.86928722115618495e-16_WP,5.66046680309255090e-01_WP,1.42632614959551715e-10_WP,-1.83118098145629009e-10_WP, &
      1.51732853363750336e-10_WP,-9.10338276913262915e-11_WP,4.20400425267060880e-11_WP,-1.55017029888299071e-11_WP,4.66973508281531939e-12_WP, &
      -1.16506845071566140e-12_WP,2.42250945010992761e-13_WP,-4.19108283113341458e-14_WP,5.96715041511208517e-15_WP,-6.84757635527640108e-16_WP, &
      5.56126644603640747e-17_WP,5.66046680362982557e-01_WP,5.45255308301707770e-13_WP,-8.19129248499963531e-13_WP,7.99778058702031664e-13_WP, &
      -5.69988792784838137e-13_WP,3.15658319022665345e-13_WP,-1.41171454923196518e-13_WP,5.22999795681142351e-14_WP,-1.63318279450100309e-14_WP, &
      4.34763205161647897e-15_WP,-9.91076932409879430e-16_WP,1.95469026612372503e-16_WP,-3.52320495648071527e-17_WP,4.99892110361053068e-18_WP, &
      5.66046680363159416e-01_WP,8.41778308448325343e-16_WP,-1.46234702126032139e-15_WP,1.65948684721382872e-15_WP,-1.38246304687567145e-15_WP, &
      9.00721269842871272e-16_WP,-4.77424644347826826e-16_WP,2.11441242230035788e-16_WP,-7.97695241427582395e-17_WP,2.59488749353550434e-17_WP, &
      -7.28990280779012088e-18_WP,1.82169925107559035e-18_WP,-4.50923943043996391e-19_WP,8.52934300236209101e-20_WP],[14,11])
   real(WP), dimension(0:15), parameter :: gs_s0=[ &
      1.00000000000000000e+00_WP,2.50000000000000000e-01_WP,7.14285714285714246e-02_WP,1.66666666666666664e-02_WP, &
      3.20512820512820502e-03_WP,5.20833333333333326e-04_WP,7.30994152046783639e-05_WP,9.01875901875901875e-06_WP, &
      9.92063492063492020e-07_WP,9.84189972285210371e-08_WP,8.88945781418899771e-09_WP,7.36826717218874124e-10_WP, &
      5.64236675347786455e-11_WP,4.01476095920540334e-12_WP,2.66761525528598237e-13_WP,1.66242689822169934e-14_WP]
   real(WP), dimension(0:15), parameter :: gs_s2=[ &
      5.00000000000000000e-01_WP,5.00000000000000028e-02_WP,8.92857142857142808e-03_WP,1.51515151515151515e-03_WP, &
      2.28937728937728938e-04_WP,3.06372549019607839e-05_WP,3.65497076023391828e-06_WP,3.92119957337348655e-07_WP, &
      3.81562881562881536e-08_WP,3.39375852512141524e-09_WP,2.77795556693406179e-10_WP,2.10521919205392594e-11_WP, &
      1.48483335617838543e-12_WP,9.79209990050098513e-14_WP,6.06276194383177862e-15_WP,3.53707850685467939e-16_WP]
   real(WP), dimension(0:15), parameter :: gs_s3=[ &
      3.33333333333333315e-01_WP,4.16666666666666644e-02_WP,7.93650793650793607e-03_WP,1.38888888888888894e-03_WP, &
      2.13675213675213675e-04_WP,2.89351851851851863e-05_WP,3.48092453355611265e-06_WP,3.75781625781625764e-07_WP, &
      3.67430922986478524e-08_WP,3.28063324095070146e-09_WP,2.69377509520878715e-10_WP,2.04674088116353923e-11_WP, &
      1.44676070601996522e-12_WP,9.55895466477477051e-14_WP,5.92803390063551689e-15_WP,3.46338937129520663e-16_WP]

   ! Gauss-Legendre rules on [0,1]
   real(WP), dimension(2),  parameter :: x2=[2.11324865405187134e-01_WP,7.88675134594812866e-01_WP]
   real(WP), dimension(2),  parameter :: w2=[5.00000000000000000e-01_WP,5.00000000000000000e-01_WP]
   real(WP), dimension(4),  parameter :: x4=[6.94318442029737137e-02_WP,3.30009478207571871e-01_WP,6.69990521792428129e-01_WP,9.30568155797026231e-01_WP]
   real(WP), dimension(4),  parameter :: w4=[1.73927422568726786e-01_WP,3.26072577431273325e-01_WP,3.26072577431273325e-01_WP,1.73927422568726786e-01_WP]
   real(WP), dimension(6),  parameter :: x6=[3.37652428984239750e-02_WP,1.69395306766867759e-01_WP,3.80690406958401562e-01_WP,6.19309593041598494e-01_WP,8.30604693233132241e-01_WP,9.66234757101576025e-01_WP]
   real(WP), dimension(6),  parameter :: w6=[8.56622461895851783e-02_WP,1.80380786524069359e-01_WP,2.33956967286345546e-01_WP,2.33956967286345546e-01_WP,1.80380786524069359e-01_WP,8.56622461895851783e-02_WP]
   real(WP), dimension(8),  parameter :: x8=[1.98550717512319119e-02_WP,1.01666761293186636e-01_WP,2.37233795041835505e-01_WP,4.08282678752175110e-01_WP,5.91717321247824946e-01_WP,7.62766204958164495e-01_WP,8.98333238706813364e-01_WP,9.80144928248768088e-01_WP]
   real(WP), dimension(8),  parameter :: w8=[5.06142681451881848e-02_WP,1.11190517226687088e-01_WP,1.56853322938943718e-01_WP,1.81341891689181023e-01_WP,1.81341891689181023e-01_WP,1.56853322938943718e-01_WP,1.11190517226687088e-01_WP,5.06142681451881848e-02_WP]
   real(WP), dimension(16), parameter :: x16=[5.29953250417503074e-03_WP,2.77124884633836999e-02_WP,6.71843988060841224e-02_WP,1.22297795822498501e-01_WP,1.91061877798678115e-01_WP,2.70991611171386315e-01_WP,3.59198224610370542e-01_WP,4.52493745081181287e-01_WP, &
   &                                          5.47506254918818769e-01_WP,6.40801775389629458e-01_WP,7.29008388828613629e-01_WP,8.08938122201321885e-01_WP,8.77702204177501555e-01_WP,9.32815601193915933e-01_WP,9.72287511536616300e-01_WP,9.94700467495824969e-01_WP]
   real(WP), dimension(16), parameter :: w16=[1.35762297058769511e-02_WP,3.11267619693239121e-02_WP,4.75792558412463581e-02_WP,6.23144856277669940e-02_WP,7.47979944082883541e-02_WP,8.45782596975013234e-02_WP,9.13017075224618058e-02_WP,9.47253052275342511e-02_WP, &
   &                                          9.47253052275342511e-02_WP,9.13017075224618058e-02_WP,8.45782596975013234e-02_WP,7.47979944082883541e-02_WP,6.23144856277669940e-02_WP,4.75792558412463581e-02_WP,3.11267619693239121e-02_WP,1.35762297058769511e-02_WP]

contains

   !> psi(x)=int_0^x exp(-C t^3) and Ipsi(x)=int_0^x psi, zero for x<=0
   pure subroutine gs_prof(x,psi,Ipsi)
      real(WP), intent(in) :: x
      real(WP), intent(out) :: psi,Ipsi
      real(WP) :: y,s0,s2,t,p,q
      integer :: i,k
      if (x.le.0.0_WP) then
         psi=0.0_WP
         Ipsi=0.0_WP
      else if (x.le.1.0_WP) then
         y=-gs_C*x*x*x
         s0=gs_s0(15)
         s2=gs_s2(15)
         do k=14,0,-1
            s0=s0*y+gs_s0(k)
            s2=s2*y+gs_s2(k)
         end do
         psi=x*s0
         Ipsi=x*x*s2
      else if (x.lt.3.75_WP) then
         i=min(int((x-1.0_WP)*4.0_WP),10)
         t=(x-(1.125_WP+0.25_WP*real(i,WP)))*8.0_WP
         p=gs_cpsi(13,i)
         q=gs_cj(13,i)
         do k=12,0,-1
            p=p*t+gs_cpsi(k,i)
            q=q*t+gs_cj(k,i)
         end do
         psi=p
         Ipsi=x*p-q
      else
         psi=1.0_WP
         Ipsi=x-gs_Jinf
      end if
   end subroutine gs_prof

   !> Leveque profile psi(x)=P(1/3,C x^3)
   pure elemental real(WP) function gs_psi(x) result(psi)
      real(WP), intent(in) :: x
      real(WP) :: y,t
      integer :: i,k
      if (x.le.0.0_WP) then
         psi=0.0_WP
      else if (x.le.1.0_WP) then
         y=-gs_C*x*x*x
         psi=gs_s0(15)
         do k=14,0,-1
            psi=psi*y+gs_s0(k)
         end do
         psi=x*psi
      else if (x.lt.3.75_WP) then
         i=min(int((x-1.0_WP)*4.0_WP),10)
         t=(x-(1.125_WP+0.25_WP*real(i,WP)))*8.0_WP
         psi=gs_cpsi(13,i)
         do k=12,0,-1
            psi=psi*t+gs_cpsi(k,i)
         end do
      else
         psi=1.0_WP
      end if
   end function gs_psi

   !> Ipsi(x)=int_0^x psi
   pure elemental real(WP) function gs_Ipsi(x) result(Ip)
      real(WP), intent(in) :: x
      real(WP) :: psi
      call gs_prof(x,psi,Ip)
   end function gs_Ipsi

   !> G(x)=Ipsi(x)/x, series for small x
   pure elemental real(WP) function gs_G(x) result(G)
      real(WP), intent(in) :: x
      real(WP) :: y,s2,psi,Ip
      integer :: k
      if (x.le.0.0_WP) then
         G=0.0_WP
      else if (x.le.1.0_WP) then
         y=-gs_C*x*x*x
         s2=gs_s2(15)
         do k=14,0,-1
            s2=s2*y+gs_s2(k)
         end do
         G=x*s2
      else
         call gs_prof(x,psi,Ip)
         G=Ip/x
      end if
   end function gs_G

   !> K2(x)=int_0^x t psi(t) dt, given psi(x)
   pure real(WP) function gs_K2(x,psi) result(K2)
      real(WP), intent(in) :: x,psi
      real(WP) :: y,s3
      integer :: k
      if (x.le.0.0_WP) then
         K2=0.0_WP
      else if (x.le.1.0_WP) then
         y=-gs_C*x*x*x
         s3=gs_s3(15)
         do k=14,0,-1
            s3=s3*y+gs_s3(k)
         end do
         K2=x*x*x*s3
      else
         K2=0.5_WP*x*x*psi-(1.0_WP-exp(-gs_C*min(x,4.0_WP)**3))/(6.0_WP*gs_C)
      end if
   end function gs_K2

   !> Cut-off of N eq. (6): 1 for eta<=2, cosine down to 0 at eta=4
   pure elemental real(WP) function gs_ramp(eta) result(w)
      real(WP), intent(in) :: eta
      if (eta.le.2.0_WP) then
         w=1.0_WP
      else if (eta.ge.4.0_WP) then
         w=0.0_WP
      else
         w=0.5_WP*(1.0_WP+cos(0.5_WP*pi*(eta-2.0_WP)))
      end if
   end function gs_ramp

   !> Tangents (t1,t2=n x t1) at the plane point, same choice as lr_fit in 3D
   pure subroutine gs_tangents(n,t1,t2)
      real(WP), dimension(3), intent(in) :: n
      real(WP), dimension(3), intent(out) :: t1,t2
      real(WP), dimension(3) :: hh
      hh=0.0_WP
      hh(minloc(abs(n),dim=1))=1.0_WP
      t1=hh-dot_product(hh,n)*n
      t1=t1/sqrt(dot_product(t1,t1))
      t2=[n(2)*t1(3)-n(3)*t1(2),n(3)*t1(1)-n(1)*t1(3),n(1)*t1(2)-n(2)*t1(1)]
   end subroutine gs_tangents

   !> Surface coordinates of point x about the sphere of radius 2/kappa tangent at xI (plane for kappa=0)
   pure subroutine gs_surf(x,n,xI,hk,t1,t2,eta,s1,s2,tf1,tf2,nf,rho_R,arc)
      real(WP), dimension(3), intent(in) :: x,n,xI,t1,t2
      real(WP), intent(in) :: hk                             !< kappa/2
      real(WP), intent(out) :: eta,s1,s2,rho_R,arc
      real(WP), dimension(3), intent(out) :: tf1,tf2,nf
      real(WP), dimension(3) :: p,v,pt
      real(WP) :: en,f,a,c,fac,cn
      p=x-xI
      en=dot_product(n,p)
      f=en+0.5_WP*hk*dot_product(p,p)
      v=n+hk*p
      rho_R=sqrt(dot_product(v,v))
      ! Signed normal distance, free of cancellation for small kappa
      eta=2.0_WP*f/(1.0_WP+rho_R)
      nf=n
      if (rho_R.gt.1.0e-12_WP) nf=v/rho_R
      ! Arc length along the surface from xI to the foot of x
      pt=p-en*n
      c=1.0_WP+hk*en
      a=abs(hk)*sqrt(dot_product(pt,pt))
      if (a.gt.1.0e-7_WP*abs(c)) then
         fac=atan2(a,c)/abs(hk)/sqrt(dot_product(pt,pt))
      else if (c.ne.0.0_WP) then
         fac=1.0_WP/c
      else
         fac=0.0_WP
      end if
      s1=fac*dot_product(pt,t1)
      s2=fac*dot_product(pt,t2)
      arc=abs(fac)*sqrt(dot_product(pt,pt))
      ! Minimal rotation taking n to nf, applied to the tangents
      cn=1.0_WP+dot_product(n,nf)
      if (cn.gt.1.0e-12_WP) then
         tf1=t1-dot_product(t1,nf)/cn*(n+nf)
         tf2=t2-dot_product(t2,nf)/cn*(n+nf)
      else
         tf1=t1
         tf2=t2
      end if
   end subroutine gs_surf

   !> Curved layer at p=x-xI: zeta=eta/rho (eta floored at zero), e=v/rho with v=n+hk*p
   pure subroutine gs_zeta(p,n,hk,zeta,e,rho)
      real(WP), dimension(3), intent(in) :: p,n
      real(WP), intent(in) :: hk                             !< kappa/2
      real(WP), intent(out) :: zeta,rho
      real(WP), dimension(3), intent(out) :: e
      real(WP), dimension(3) :: v
      real(WP) :: eta
      v=n+hk*p
      rho=max(sqrt(dot_product(v,v)),gs_wmin)
      eta=2.0_WP*(dot_product(n,p)+0.5_WP*hk*dot_product(p,p))/(1.0_WP+rho)
      zeta=max(eta,0.0_WP)/rho
      e=v/rho
   end subroutine gs_zeta

   !> Effective distance of the curved layer: mean of Theta=psi(q*zeta)/q over eta in [0,2*dg] along the normal
   pure real(WP) function gs_deff(q,dg,hk) result(t)
      real(WP), intent(in) :: q,dg,hk
      real(WP) :: qq,h,eta
      integer :: k
      qq=max(q,1.0e-6_WP)
      h=2.0_WP*max(dg,1.0e-12_WP)
      t=0.0_WP
      do k=1,8
         eta=h*x8(k)
         t=t+w8(k)*gs_psi(qq*eta/max(1.0_WP+hk*eta,gs_wmin))
      end do
      t=t/qq
   end function gs_deff

   !> <psi(q*zeta)> over the unit cube centred at xI+p, 3x3x3 Gauss points
   pure real(WP) function gs_cube(q,p,n,hk) result(t)
      real(WP), intent(in) :: q,hk
      real(WP), dimension(3), intent(in) :: p,n
      real(WP), dimension(3), parameter :: xc=[-0.387298334620742_WP,0.0_WP,0.387298334620742_WP]
      real(WP), dimension(3), parameter :: wc=[5.0_WP/18.0_WP,8.0_WP/18.0_WP,5.0_WP/18.0_WP]
      real(WP), dimension(3) :: e
      real(WP) :: zeta,rho
      integer :: i,j,k
      t=0.0_WP
      do k=1,3; do j=1,3; do i=1,3
         call gs_zeta(p+[xc(i),xc(j),xc(k)],n,hk,zeta,e,rho)
         t=t+wc(i)*wc(j)*wc(k)*gs_psi(q*zeta)
      end do; end do; end do
   end function gs_cube

   !> int_0^e psi(q x)/(1+hk x)^2 dx for hk>0, directly or as the full integral minus the wall deficit
   pure real(WP) function gs_potint(e,q,hk) result(s)
      real(WP), intent(in) :: e,q,hk
      real(WP) :: b,xm,len,xq,pq
      integer :: np,kp,k
      logical :: deficit
      deficit=q*e.gt.1.5_WP
      b=e
      if (deficit) b=min(e,3.75_WP/q)
      np=max(1,min(8,ceiling(max(q*b/1.25_WP,b*hk))))
      len=b/real(np,WP)
      s=0.0_WP
      do kp=1,np
         xm=real(kp-1,WP)*len
         do k=1,8
            xq=xm+len*x8(k)
            pq=gs_psi(q*xq)
            if (deficit) pq=1.0_WP-pq
            s=s+len*w8(k)*pq/(1.0_WP+hk*xq)**2
         end do
      end do
      if (deficit) s=e/(1.0_WP+hk*e)-s
   end function gs_potint

   !> U-factor (R/rho) int_0^eta (rho'/R) h psi(q eta'); h is the potential decay for kappa>0, else 1
   pure real(WP) function gs_layer(eta,q,hk,pot) result(F)
      real(WP), intent(in) :: eta,q,hk                       !< q=1/lu>0, hk=kappa/2
      real(WP), intent(in), optional :: pot                  !< gs_potint(eta,q,hk) if already known
      real(WP) :: e,x,psi,Iq,s
      F=0.0_WP
      if (eta.le.0.0_WP) return
      e=eta
      if (hk.lt.0.0_WP) e=min(eta,(1.0_WP-gs_wmin)/(-hk))
      x=q*e
      call gs_prof(x,psi,Iq)
      if (hk.eq.0.0_WP) then
         F=Iq/q
      else if (hk.lt.0.0_WP) then
         F=(Iq/q+hk*gs_K2(x,psi)/q**2)/(1.0_WP+hk*e)
      else
         if (present(pot)) then
            s=pot
         else
            s=gs_potint(e,q,hk)
         end if
         F=((2.0_WP/3.0_WP)*(Iq/q+hk*gs_K2(x,psi)/q**2)+s/3.0_WP)/(1.0_WP+hk*e)
      end if
   end function gs_layer

   !> U-factor with the erf(eta/2) profile, used for the first guess of 1/lu
   pure real(WP) function gs_layer_erf(eta,hk) result(F)
      real(WP), intent(in) :: eta,hk
      real(WP) :: x,a,weight
      integer :: k
      F=0.0_WP
      do k=1,16
         x=eta*x16(k)
         a=1.0_WP+hk*x
         if (hk.gt.0.0_WP) then
            weight=(2.0_WP/3.0_WP)*a+1.0_WP/(3.0_WP*a*a)
         else
            weight=a
         end if
         F=F+w16(k)*erf(0.5_WP*x)*weight
      end do
      F=eta*F/(1.0_WP+hk*eta)
   end function gs_layer_erf

   !> 1/lu of the laminar layer, stronger of the stagnation-point and flat-plate values
   pure real(WP) function gs_inv_lu(trL,Us,nu,kappa) result(q)
      use heat_rate_tools, only: lr_L
      real(WP), intent(in) :: trL,Us,nu,kappa
      q=0.928_WP*sqrt(max(trL,0.0_WP)/nu)
      if (kappa.ne.0.0_WP) q=max(q,0.332_WP*sqrt(max(Us,0.0_WP)/(nu*lr_L(kappa,1.0_WP,3))))
   end function gs_inv_lu

   !> Laminar outer-flow fit F4 in the frame of the liquid to gas faces at 1.5<eta<=3.5, |s|<=2.5
   pure subroutine gs_fit(ns,xf,ef,uf,ul,n,xI,kappa,nu,Us,La,trL,inv_lu,nfit,ok)
      integer, intent(in) :: ns                              !< Number of candidate faces (both cells pure gas)
      real(WP), dimension(3,ns), intent(in) :: xf            !< Face centres
      integer, dimension(ns), intent(in) :: ef               !< Face direction, 1 to 3
      real(WP), dimension(ns), intent(in) :: uf              !< Face normal velocity
      real(WP), dimension(3), intent(in) :: ul,n,xI          !< Liquid velocity, unit normal, plane point
      real(WP), intent(in) :: kappa,nu                       !< Sum of curvatures [1/dx], kinematic viscosity [velocity*dx]
      real(WP), dimension(3), intent(out) :: Us              !< Outer tangential velocity at xI
      real(WP), dimension(2,2), intent(out) :: La            !< Surface gradient in (t1,t2) [velocity/dx]
      real(WP), intent(out) :: trL,inv_lu
      integer, intent(out) :: nfit
      logical, intent(out) :: ok
      real(WP), dimension(ns) :: eta,s1,s2,a1,a2,ne,uc,dec
      real(WP), dimension(3) :: t1,t2,tf1,tf2,nf
      real(WP), dimension(5) :: sol
      real(WP) :: hk,et,c1,c2,rho_R,arc,q,qt
      integer :: i,e,it
      logical :: good,conv
      Us=0.0_WP
      La=0.0_WP
      trL=0.0_WP
      inv_lu=0.0_WP
      nfit=0
      ok=.false.
      if (kappa.le.-0.8_WP) return
      hk=0.5_WP*kappa
      call gs_tangents(n,t1,t2)
      ! Collect the samples of the window
      do i=1,ns
         call gs_surf(xf(:,i),n,xI,hk,t1,t2,et,c1,c2,tf1,tf2,nf,rho_R,arc)
         if (et.le.1.5_WP.or.et.gt.3.5_WP.or.arc.gt.2.5_WP.or.rho_R.lt.gs_wmin) cycle
         nfit=nfit+1
         e=ef(i)
         eta(nfit)=et
         s1(nfit)=c1
         s2(nfit)=c2
         a1(nfit)=tf1(e)
         a2(nfit)=tf2(e)
         ne(nfit)=nf(e)
         uc(nfit)=uf(i)-ul(e)
         dec(nfit)=1.0_WP
         if (hk.gt.0.0_WP) dec(nfit)=(2.0_WP/3.0_WP)*(1.0_WP+0.5_WP/(1.0_WP+hk*et)**3)
      end do
      if (nfit.lt.10) return
      ! First guess of 1/lu from the erf profile, then fixed-point iteration with the laminar one
      call solve_ls(.false.,0.0_WP,sol,good)
      if (.not.good) return
      q=gs_inv_lu(sol(3)+sol(5),sqrt(sol(1)**2+sol(2)**2),nu,kappa)
      conv=.false.
      do it=1,100
         if (q.le.0.0_WP) return
         call solve_ls(.true.,q,sol,good)
         if (.not.good) return
         qt=gs_inv_lu(sol(3)+sol(5),sqrt(sol(1)**2+sol(2)**2),nu,kappa)
         if (abs(qt-q).le.1.0e-6_WP*q) then
            conv=.true.
            exit
         end if
         q=0.5_WP*(q+qt)
      end do
      if (.not.conv) return
      Us=sol(1)*t1+sol(2)*t2
      La(1,1)=sol(3)
      La(1,2)=sol(4)
      La(2,1)=sol(4)
      La(2,2)=sol(5)
      trL=sol(3)+sol(5)
      inv_lu=q
      ok=.true.

   contains

      !> Least squares for (us1,us2,L11,L12,L22) at a given profile
      pure subroutine solve_ls(lam,qq,x,fine)
         logical, intent(in) :: lam
         real(WP), intent(in) :: qq
         real(WP), dimension(5), intent(out) :: x
         logical, intent(out) :: fine
         real(WP), dimension(5,5) :: M
         real(WP), dimension(5) :: c,rhs
         real(WP) :: g,un,psi,F,pot,xq,len
         real(WP), dimension(0:3) :: node
         integer :: k,l,j,i0
         M=0.0_WP
         rhs=0.0_WP
         ! Potential integral at the nodes 1.5, 2, 2.5, 3 shared by all samples
         node=0.0_WP
         if (lam.and.hk.gt.0.0_WP) then
            node(0)=gs_potint(1.5_WP,qq,hk)
            do j=1,3
               node(j)=node(j-1)
               do l=1,8
                  xq=1.0_WP+0.5_WP*(real(j,WP)+x8(l))
                  node(j)=node(j)+0.5_WP*w8(l)*gs_psi(qq*xq)/(1.0_WP+hk*xq)**2
               end do
            end do
         end if
         do k=1,nfit
            if (lam) then
               psi=gs_psi(qq*eta(k))
               if (hk.gt.0.0_WP) then
                  i0=max(0,min(3,int((eta(k)-1.5_WP)*2.0_WP)))
                  len=eta(k)-(1.5_WP+0.5_WP*real(i0,WP))
                  pot=node(i0)
                  do l=1,6
                     xq=eta(k)-len*x6(l)
                     pot=pot+len*w6(l)*gs_psi(qq*xq)/(1.0_WP+hk*xq)**2
                  end do
                  F=gs_layer(eta(k),qq,hk,pot)
               else
                  F=gs_layer(eta(k),qq,hk)
               end if
            else
               psi=erf(0.5_WP*eta(k))
               F=gs_layer_erf(eta(k),hk)
            end if
            ! Normal velocity from continuity for unit trace
            un=-F/(1.0_WP+hk*eta(k))
            g=dec(k)*psi
            c(1)=a1(k)*g
            c(2)=a2(k)*g
            c(3)=s1(k)*a1(k)*g+un*ne(k)
            c(4)=(s2(k)*a1(k)+s1(k)*a2(k))*g
            c(5)=s2(k)*a2(k)*g+un*ne(k)
            do l=1,5
               M(:,l)=M(:,l)+c*c(l)
            end do
            rhs=rhs+c*uc(k)
         end do
         call gs_chol(M,rhs,x,fine)
      end subroutine solve_ls

   end subroutine gs_fit

   !> Cholesky solve of the 5x5 normal equations, flags a singular matrix (as lr_chol_solve)
   pure subroutine gs_chol(M,rhs,x,ok)
      real(WP), dimension(5,5), intent(in) :: M
      real(WP), dimension(5), intent(in) :: rhs
      real(WP), dimension(5), intent(out) :: x
      logical, intent(out) :: ok
      real(WP), dimension(5,5) :: Lc
      real(WP), dimension(5) :: y
      real(WP) :: dmax,piv
      integer :: i,j
      Lc=0.0_WP
      y=0.0_WP
      x=0.0_WP
      ok=.false.
      dmax=0.0_WP
      do i=1,5
         dmax=max(dmax,M(i,i))
      end do
      do j=1,5
         piv=M(j,j)-sum(Lc(j,1:j-1)**2)
         if (piv.le.1.0e-12_WP*dmax) return
         Lc(j,j)=sqrt(piv)
         do i=j+1,5
            Lc(i,j)=(M(i,j)-sum(Lc(i,1:j-1)*Lc(j,1:j-1)))/Lc(j,j)
         end do
      end do
      do i=1,5
         y(i)=(rhs(i)-sum(Lc(i,1:i-1)*y(1:i-1)))/Lc(i,i)
      end do
      do i=5,1,-1
         x(i)=(y(i)-sum(Lc(i+1:5,i)*x(i+1:5)))/Lc(i,i)
      end do
      ok=.true.
   end subroutine gs_chol

   !> Model U=int_0^eta u_t of F eq. (2) in the (t1,t2) frame transported to the foot point
   pure function gs_Umod(eta,s1,s2,kappa,us,La,inv_lu) result(U)
      real(WP), intent(in) :: eta,s1,s2,kappa,inv_lu
      real(WP), dimension(2), intent(in) :: us
      real(WP), dimension(2,2), intent(in) :: La
      real(WP), dimension(2) :: U
      real(WP) :: F
      U=0.0_WP
      if (inv_lu.le.0.0_WP.or.eta.le.0.0_WP) return
      F=gs_layer(eta,inv_lu,0.5_WP*kappa)
      U(1)=(us(1)+La(1,1)*s1+La(1,2)*s2)*F
      U(2)=(us(2)+La(2,1)*s1+La(2,2)*s2)*F
   end function gs_Umod

   !> Model edge value of one cell, int over the part with eta>0 of (U x nf).dl (F eq. (2)), edge from xa to xb
   pure real(WP) function gs_edge_model(xa,xb,n,xI,kappa,Us,La,inv_lu) result(A)
      real(WP), dimension(3), intent(in) :: xa,xb,n,xI,Us
      real(WP), intent(in) :: kappa,inv_lu
      real(WP), dimension(2,2), intent(in) :: La
      real(WP), dimension(3) :: t1,t2,tf1,tf2,nf,d,p,x
      real(WP), dimension(2) :: usl,U
      real(WP), dimension(4) :: br
      real(WP) :: hk,c0,c1,c2,disc,qr,r1,r2,al,len,am,eta,s1,s2,rho_R,arc
      integer :: nb,i,k
      A=0.0_WP
      if (inv_lu.le.0.0_WP) return
      hk=0.5_WP*kappa
      call gs_tangents(n,t1,t2)
      usl=[dot_product(Us,t1),dot_product(Us,t2)]
      d=xb-xa
      p=xa-xI
      ! eta has the sign of f(alpha)=c0+c1*alpha+c2*alpha^2
      c0=dot_product(n,p)+0.5_WP*hk*dot_product(p,p)
      c1=dot_product(n,d)+hk*dot_product(p,d)
      c2=0.5_WP*hk*dot_product(d,d)
      r1=-1.0_WP
      r2=-1.0_WP
      if (abs(c2).gt.1.0e-14_WP) then
         disc=c1*c1-4.0_WP*c2*c0
         if (disc.gt.0.0_WP) then
            qr=-0.5_WP*(c1+sign(sqrt(disc),c1))
            r1=qr/c2
            if (qr.ne.0.0_WP) r2=c0/qr
         end if
      else if (c1.ne.0.0_WP) then
         r1=-c0/c1
      end if
      ! Break points of the edge
      nb=1
      br(1)=0.0_WP
      if (min(r1,r2).gt.0.0_WP.and.min(r1,r2).lt.1.0_WP) then
         nb=nb+1
         br(nb)=min(r1,r2)
      end if
      if (max(r1,r2).gt.0.0_WP.and.max(r1,r2).lt.1.0_WP) then
         nb=nb+1
         br(nb)=max(r1,r2)
      end if
      nb=nb+1
      br(nb)=1.0_WP
      do i=1,nb-1
         len=br(i+1)-br(i)
         am=br(i)+0.5_WP*len
         if (c0+am*(c1+am*c2).le.0.0_WP) cycle
         do k=1,4
            al=br(i)+len*x4(k)
            x=xa+al*d
            call gs_surf(x,n,xI,hk,t1,t2,eta,s1,s2,tf1,tf2,nf,rho_R,arc)
            U=gs_Umod(eta,s1,s2,kappa,usl,La,inv_lu)
            A=A+len*w4(k)*(U(2)*dot_product(tf1,d)-U(1)*dot_product(tf2,d))
         end do
      end do
   end function gs_edge_model

   !> Cross product
   pure function gs_cross(u,v) result(c)
      real(WP), dimension(3), intent(in) :: u,v
      real(WP), dimension(3) :: c
      c=[u(2)*v(3)-u(3)*v(2),u(3)*v(1)-u(1)*v(3),u(1)*v(2)-u(2)*v(1)]
   end function gs_cross

   !> Cell layers from the edge (xa,xb) to cell ic
   pure subroutine gs_mark(xa,xb,ic,reach)
      real(WP), dimension(3), intent(in) :: xa,xb
      integer, dimension(3), intent(in) :: ic
      integer, dimension(3), intent(inout) :: reach
      integer :: k
      do k=1,3
         reach(k)=max(reach(k),ceiling(max(min(xa(k),xb(k))-real(ic(k),WP),real(ic(k)+1,WP)-max(xa(k),xb(k)))-1.0e-9_WP))
      end do
   end subroutine gs_mark

   !> Solver edge value A_e=int w.dS over the ruled strip below the edge (F eqs. (6),(7)), dS=(N x dl) dt
   !> fx,fy,fz are volume fluxes per dx^2, positive along the axes; cells outside lo:hi count as liquid (inside=.false.)
   pure subroutine gs_strip(xa,xb,na,nb,T,lo,hi,fx,fy,fz,A,inside,m,reach)
      real(WP), dimension(3), intent(in) :: xa,xb,na,nb      !< End nodes of the edge and their unit normals
      real(WP), intent(in) :: T                              !< Length of the strip
      integer, dimension(3), intent(in) :: lo,hi             !< Cell box on which the three flux arrays are defined
      real(WP), dimension(lo(1):hi(1)+1,lo(2):hi(2),lo(3):hi(3)), intent(in) :: fx
      real(WP), dimension(lo(1):hi(1),lo(2):hi(2)+1,lo(3):hi(3)), intent(in) :: fy
      real(WP), dimension(lo(1):hi(1),lo(2):hi(2),lo(3):hi(3)+1), intent(in) :: fz
      real(WP), intent(out) :: A
      logical, intent(out) :: inside
      integer, intent(in), optional :: m                     !< Gauss points along the edge: 2,4,6(default),8,16
      integer, dimension(3), intent(inout), optional :: reach !< Furthest cell layer with non-zero flux, from the edge
      real(WP), dimension(16) :: xg,wg
      real(WP), dimension(3) :: D,E,P,Nr,tn,dtn,DxE,M0,dM,Mm,xm,xi
      real(WP) :: tc,tnext,h,tm,val,f0,de,G
      integer, dimension(3) :: ic
      integer :: ng,q,d0,it
      ng=6
      if (present(m)) ng=m
      select case (ng)
       case (2)
         xg(1:2)=x2; wg(1:2)=w2
       case (4)
         xg(1:4)=x4; wg(1:4)=w4
       case (8)
         xg(1:8)=x8; wg(1:8)=w8
       case (16)
         xg=x16; wg=w16
       case default
         ng=6
         xg(1:6)=x6; wg(1:6)=w6
      end select
      A=0.0_WP
      inside=.true.
      D=xb-xa
      E=nb-na
      do q=1,ng
         P=xa+xg(q)*D
         Nr=na+xg(q)*E
         ! M=N x (D-t E)=M0-t*DxE
         M0=gs_cross(Nr,D)
         DxE=gs_cross(Nr,E)
         ! First crossing of a grid plane along each axis
         do d0=1,3
            if (Nr(d0).gt.1.0e-12_WP) then
               tn(d0)=(P(d0)-real(ceiling(P(d0))-1,WP))/Nr(d0)
               dtn(d0)=1.0_WP/Nr(d0)
            else if (Nr(d0).lt.-1.0e-12_WP) then
               tn(d0)=(real(floor(P(d0))+1,WP)-P(d0))/(-Nr(d0))
               dtn(d0)=-1.0_WP/Nr(d0)
            else
               tn(d0)=huge(1.0_WP)
               dtn(d0)=0.0_WP
            end if
         end do
         tc=0.0_WP
         G=0.0_WP
         do it=1,1000
            if (tc.ge.T) exit
            tnext=min(tn(1),tn(2),tn(3),T)
            h=tnext-tc
            if (h.gt.1.0e-12_WP) then
               tm=tc+0.5_WP*h
               xm=P-tm*Nr
               ic=floor(xm)
               if (all(ic.ge.lo).and.all(ic.le.hi)) then
                  xi=xm-real(ic,WP)
                  Mm=M0-tm*DxE
                  dM=-h*DxE
                  ! Exact integral of the product of two linear functions over the piece
                  f0=fx(ic(1),ic(2),ic(3))
                  de=fx(ic(1)+1,ic(2),ic(3))-f0
                  val=(f0+de*xi(1))*Mm(1)-de*h*Nr(1)*dM(1)/12.0_WP
                  if (present(reach)) then
                     if (abs(f0)+abs(f0+de).gt.0.0_WP) call gs_mark(xa,xb,ic,reach)
                  end if
                  f0=fy(ic(1),ic(2),ic(3))
                  de=fy(ic(1),ic(2)+1,ic(3))-f0
                  val=val+(f0+de*xi(2))*Mm(2)-de*h*Nr(2)*dM(2)/12.0_WP
                  if (present(reach)) then
                     if (abs(f0)+abs(f0+de).gt.0.0_WP) call gs_mark(xa,xb,ic,reach)
                  end if
                  f0=fz(ic(1),ic(2),ic(3))
                  de=fz(ic(1),ic(2),ic(3)+1)-f0
                  val=val+(f0+de*xi(3))*Mm(3)-de*h*Nr(3)*dM(3)/12.0_WP
                  if (present(reach)) then
                     if (abs(f0)+abs(f0+de).gt.0.0_WP) call gs_mark(xa,xb,ic,reach)
                  end if
                  G=G+h*val
               else
                  inside=.false.
               end if
            end if
            tc=tnext
            do d0=1,3
               if (tn(d0).le.tnext) tn(d0)=tn(d0)+dtn(d0)
            end do
         end do
         A=A+wg(q)*G
      end do
   end subroutine gs_strip

   !> r_f=<Theta>_f/<Theta>_U (N eqs. (8),(9)) with the plane (n,xI) of the upwind cell U
   pure real(WP) function gs_ratio(d,xf,n,xI,inter,hU,inv_ell,inv_lu) result(r)
      integer, intent(in) :: d                               !< Face direction
      real(WP), dimension(3), intent(in) :: xf,n,xI          !< Face centre, unit normal and point of the plane
      logical, intent(in) :: inter                           !< U is an interfacial cell
      real(WP), intent(in) :: hU                             !< d_g of U if interfacial, else eta of its centre
      real(WP), intent(in) :: inv_ell,inv_lu
      real(WP), dimension(3) :: p
      real(WP) :: q,qu,e0,eta,w,num,den,cm
      integer :: a,b,j,k
      ! Floors keep the linear limit of an unbounded layer
      q=max(inv_ell,1.0e-8_WP)
      qu=max(inv_lu,1.0e-8_WP)
      j=mod(d,3)+1
      k=mod(d+1,3)+1
      e0=dot_product(n,xf-xI)
      num=0.0_WP
      den=0.0_WP
      do b=1,6
         do a=1,6
            p=0.0_WP
            p(j)=(real(a,WP)-0.5_WP)/6.0_WP-0.5_WP
            p(k)=(real(b,WP)-0.5_WP)/6.0_WP-0.5_WP
            eta=e0+dot_product(n,p)
            if (eta.le.0.0_WP) cycle
            w=gs_psi(qu*eta)
            num=num+w*gs_psi(q*eta)
            den=den+w
         end do
      end do
      if (inter) then
         cm=gs_G(2.0_WP*max(hU,1.0e-12_WP)*q)
      else
         cm=(gs_Ipsi(q*(hU+0.5_WP))-gs_Ipsi(q*max(hU-0.5_WP,0.0_WP)))/q
      end if
      r=0.0_WP
      if (den.gt.0.0_WP.and.cm.gt.0.0_WP) r=num/den/cm
   end function gs_ratio

   !> Profile conductance of a gas face of normal d over k_f*w_f*A: num/dT, num=n(d)*<Theta'>_f, dT=<Theta>_b-<Theta>_a
   pure subroutine gs_cond(d,xf,n,xI,q,xa,xb,ina,dga,inb,dgb,num,dT,ok,hk)
      integer, intent(in) :: d                               !< Face direction, a is the lower cell
      real(WP), dimension(3), intent(in) :: xf,n,xI,xa,xb    !< Face centre, plane, cell centres
      real(WP), intent(in) :: q,dga,dgb                      !< 1/ell of the face and d_g of interfacial cells
      logical, intent(in) :: ina,inb                         !< a, b are interfacial cells
      real(WP), intent(out) :: num,dT
      logical, intent(out) :: ok                             !< The face has a gas part
      real(WP), intent(in) :: hk                             !< kappa/2, used by the curved layer
      real(WP), dimension(3) :: p,e
      real(WP) :: zeta,rho,qc
      ! Gauss points on [-1,1]
      real(WP), dimension(6), parameter :: xg=[-0.9324695142031521_WP,-0.6612093864662645_WP,-0.2386191860831969_WP, &
      &                                         0.2386191860831969_WP, 0.6612093864662645_WP, 0.9324695142031521_WP]
      real(WP), dimension(6), parameter :: wg=[ 0.1713244923791704_WP, 0.3607615730481386_WP, 0.4679139345726910_WP, &
      &                                         0.4679139345726910_WP, 0.3607615730481386_WP, 0.1713244923791704_WP]
      real(WP), dimension(4) :: br
      real(WP) :: e0,no,ni,po,pi_,lo,hi,cut,eta,w,sw,sf,tmp,ol,om
      integer :: j,k,a,b,s,nb,m
      ! Inner direction of the face quadrature: the transverse one along which eta varies faster
      j=mod(d,3)+1
      k=mod(d+1,3)+1
      if (abs(n(k)).gt.abs(n(j))) then
         m=j; j=k; k=m
      end if
      ni=n(j); no=n(k)
      e0=dot_product(n,xf-xI)
      ! Outer intervals split where the plane crosses a side of the face
      br=[-0.5_WP,-0.5_WP,0.5_WP,0.5_WP]; nb=2
      if (abs(no).gt.1.0e-12_WP) then
         br(2)=max(-0.5_WP,min(-(e0-0.5_WP*ni)/no,0.5_WP))
         br(3)=max(-0.5_WP,min(-(e0+0.5_WP*ni)/no,0.5_WP))
         if (br(2).gt.br(3)) then
            tmp=br(2); br(2)=br(3); br(3)=tmp
         end if
      end if
      sw=0.0_WP; sf=0.0_WP
      qc=max(q,1.0e-6_WP)
      do s=1,3
         ol=br(s); om=br(s+1)
         if (om-ol.le.1.0e-12_WP) cycle
         do b=1,6
            po=0.5_WP*(ol+om)+0.5_WP*(om-ol)*xg(b)
            ! Gas part eta>0 of the inner direction
            lo=-0.5_WP; hi=0.5_WP
            if (abs(ni).gt.1.0e-12_WP) then
               cut=-(e0+no*po)/ni
               if (ni.gt.0.0_WP) then
                  lo=max(lo,cut)
               else
                  hi=min(hi,cut)
               end if
            else if (e0+no*po.le.0.0_WP) then
               hi=lo
            end if
            if (hi.le.lo) cycle
            do a=1,6
               pi_=0.5_WP*(lo+hi)+0.5_WP*(hi-lo)*xg(a)
               eta=max(e0+ni*pi_+no*po,0.0_WP)
               w=wg(a)*wg(b)*(hi-lo)*(om-ol)
               sw=sw+w
               if (gs_curved) then
                  ! grad Theta.e_d = exp(-C (q zeta)^3)/rho^2 e_d at the face point
                  p=xf-xI
                  p(j)=p(j)+pi_; p(k)=p(k)+po
                  call gs_zeta(p,n,hk,zeta,e,rho)
                  sf=sf+w*exp(-gs_C*min(qc*zeta,10.0_WP)**3)/rho**2*e(d)
               else
                  sf=sf+w*exp(-gs_C*min(q*eta,10.0_WP)**3)
               end if
            end do
         end do
      end do
      ok=sw.gt.0.0_WP
      num=0.0_WP
      if (gs_curved) then
         if (ok) num=sf/sw
      else
         if (ok) num=n(d)*q*sf/sw
      end if
      dT=theta(xb,inb,dgb)-theta(xa,ina,dga)
   contains
      !> <Theta> of a cell: Leveque mean at d_g if interfacial, else the slab mean about its centre
      pure real(WP) function theta(xc,inter,dg) result(t)
         real(WP), dimension(3), intent(in) :: xc
         logical, intent(in) :: inter
         real(WP), intent(in) :: dg
         real(WP) :: h
         ! Curved: Theta as a length, pure cells at their own centre
         if (gs_curved) then
            if (inter) then
               t=gs_deff(qc,dg,hk)
            else
               t=gs_cube(qc,xc-xI,n,hk)/qc
            end if
         else if (inter) then
            t=gs_G(2.0_WP*max(dg,1.0e-12_WP)*q)
         else
            h=dot_product(n,xc-xI)
            t=(gs_Ipsi(q*(h+0.5_WP))-gs_Ipsi(q*max(h-0.5_WP,0.0_WP)))/q
         end if
      end function theta
   end subroutine gs_cond

   !> <Theta> of a cell: Leveque mean at d_g if interfacial, else the mean over the cube, exact along the largest component of n, 2x2 Gauss points across
   pure real(WP) function gs_mean(q,n,h,inter,hk) result(t)
      real(WP), intent(in) :: q                              !< 1/ell
      real(WP), dimension(3), intent(in) :: n                !< Unit normal
      real(WP), intent(in) :: h                              !< d_g if interfacial, else height of the centre
      logical, intent(in) :: inter
      real(WP), intent(in) :: hk                             !< kappa/2, used by the curved layer
      real(WP), parameter :: g=0.288675134594813_WP
      real(WP) :: b,e,qc,vol
      integer :: d,i,j
      ! Curved: same normalisation <psi(q*zeta)>, pure cell centred at xI+h*n
      if (gs_curved) then
         qc=max(q,1.0e-6_WP)
         if (inter) then
            t=qc*gs_deff(qc,h,hk)
         else
            t=gs_cube(qc,h*n,n,hk)
         end if
         return
      end if
      if (inter) then
         t=gs_G(2.0_WP*max(h,1.0e-12_WP)*q)
         return
      end if
      d=maxloc(abs(n),dim=1)
      b=0.5_WP*abs(n(d))
      t=0.0_WP
      vol=0.0_WP
      do j=-1,1,2
         do i=-1,1,2
            e=h+g*(real(i,WP)*n(mod(d,3)+1)+real(j,WP)*n(mod(d+1,3)+1))
            t=t+0.25_WP*(gs_Ipsi(q*max(e+b,0.0_WP))-gs_Ipsi(q*max(e-b,0.0_WP)))/(2.0_WP*b*q)
            vol=vol+0.25_WP*(max(e+b,0.0_WP)-max(e-b,0.0_WP))/(2.0_WP*b)
         end do
      end do
      ! Mean over the gas part eta>0 of a cell cut by the plane
      if (vol.gt.0.0_WP) t=t/vol
   end function gs_mean

   !> 1/ell from the cell value yU and the outer value ys at height es, both less the plane value (B eq. (ell)); W=yU/ys, 2 if yU is not between plane and outer gas
   pure subroutine gs_two_values(n,hU,inter,es,yU,ys,W,q,hk)
      real(WP), dimension(3), intent(in) :: n
      real(WP), intent(in) :: hU,es,yU,ys
      logical, intent(in) :: inter
      real(WP), intent(out) :: W,q
      real(WP), intent(in) :: hk
      real(WP) :: a,b,c
      integer :: it
      real(WP), parameter :: qmin=1.0e-4_WP,qmax=100.0_WP
      W=2.0_WP; q=qmin
      if (yU*ys.le.0.0_WP.or.abs(yU).ge.abs(ys)) return
      W=yU/ys
      ! Thicker than a linear profile: linear profile
      if (W.le.gs_mean(qmin,n,hU,inter,hk)/gs_mean(qmin,n,es,.false.,hk)) return
      a=log(qmin); b=log(qmax)
      ! The root grows as 1/(1-W): extend the bracket until it holds the root
      do it=1,40
         if (gs_mean(exp(b),n,hU,inter,hk).ge.W*gs_mean(exp(b),n,es,.false.,hk)) exit
         b=b+log(10.0_WP)
      end do
      do it=1,45
         c=0.5_WP*(a+b)
         if (gs_mean(exp(c),n,hU,inter,hk).lt.W*gs_mean(exp(c),n,es,.false.,hk)) then
            a=c
         else
            b=c
         end if
      end do
      q=exp(0.5_WP*(a+b))
   end subroutine gs_two_values

   !> r=y_f/y_U and slope (y_s-y_f)/(y_s-y_U) for the thickness of the cell (B eqs. (val), (hat))
   pure subroutine gs_ratio2(d,xf,n,xI,inter,hU,W,q,inv_lu,r,hat,hk)
      integer, intent(in) :: d
      real(WP), dimension(3), intent(in) :: xf,n,xI
      logical, intent(in) :: inter
      real(WP), intent(in) :: hU,W,q,inv_lu
      real(WP), intent(out) :: r,hat
      real(WP), intent(in) :: hk
      real(WP), dimension(3) :: p,e
      real(WP) :: zeta,rho,pj,pk
      real(WP) :: qu,e0,eta,wt,num,den
      integer :: a,b,j,k
      r=1.0_WP; hat=1.0_WP
      if (W.ge.1.0_WP) return
      qu=max(inv_lu,1.0e-8_WP)
      j=mod(d,3)+1
      k=mod(d+1,3)+1
      e0=dot_product(n,xf-xI)
      num=0.0_WP
      den=0.0_WP
      do b=1,6
         do a=1,6
            eta=e0+n(j)*((real(a,WP)-0.5_WP)/6.0_WP-0.5_WP)+n(k)*((real(b,WP)-0.5_WP)/6.0_WP-0.5_WP)
            if (eta.le.0.0_WP) cycle
            wt=gs_psi(qu*eta)
            if (gs_curved) then
               ! psi(q*zeta) on the face points, velocity weight unchanged
               pj=(real(a,WP)-0.5_WP)/6.0_WP-0.5_WP
               pk=(real(b,WP)-0.5_WP)/6.0_WP-0.5_WP
               p=xf-xI
               p(j)=p(j)+pj; p(k)=p(k)+pk
               call gs_zeta(p,n,hk,zeta,e,rho)
               num=num+wt*gs_psi(max(q,1.0e-6_WP)*zeta)
            else
               num=num+wt*gs_psi(q*eta)
            end if
            den=den+wt
         end do
      end do
      r=0.0_WP
      if (den.gt.0.0_WP) r=num/den/gs_mean(q,n,hU,inter,hk)
      ! No face value beyond the outer value
      hat=(1.0_WP-W*r)/(1.0_WP-W)
   end subroutine gs_ratio2

   !> L eq. (4): the start value is the donor value; Mc is positive out of the cell
   pure logical function gs_donor_test(nf,dt,m0,m1,Mc,r) result(start)
      integer, intent(in) :: nf
      real(WP), intent(in) :: dt,m0,m1
      real(WP), dimension(nf), intent(in) :: Mc,r
      real(WP) :: s
      integer :: f
      s=0.0_WP
      do f=1,nf
         s=s+max(Mc(f),0.0_WP)*max(1.0_WP,r(f))
      end do
      start=dt*s.le.min(m0,m1)
   end function gs_donor_test

   !> L eq. (5): donor value at the end of the step; r,YI used on outflow faces, Yc on inflow faces
   pure subroutine gs_donor_Y(nf,dt,m1,NY,Mc,r,YI,Yc,Yb,ok)
      integer, intent(in) :: nf
      real(WP), intent(in) :: dt,m1,NY
      real(WP), dimension(nf), intent(in) :: Mc,r,YI,Yc
      real(WP), intent(inout) :: Yb                          !< Left unchanged if the cell has no gas to define it
      logical, intent(out) :: ok
      real(WP) :: num,den
      integer :: f
      num=NY
      den=m1
      do f=1,nf
         if (Mc(f).gt.0.0_WP) then
            num=num-dt*Mc(f)*(1.0_WP-r(f))*YI(f)
            den=den+dt*Mc(f)*r(f)
         else
            num=num-dt*Mc(f)*Yc(f)
         end if
      end do
      ok=den.gt.0.0_WP
      if (ok) Yb=num/den
   end subroutine gs_donor_Y

   !> L eq. (7): donor temperature, species (1) vapor (2) air, e=e0+cv*T, h=h0+cp*T
   pure subroutine gs_donor_T(nf,dt,m1,NE,Yb,Mc,rY,YI,rT,TI,Yc,Tc,e0,cv,h0,cp,Tb,ok)
      integer, intent(in) :: nf
      real(WP), intent(in) :: dt,m1,NE,Yb
      real(WP), dimension(nf), intent(in) :: Mc,rY,YI,rT,TI,Yc,Tc  !< Yc,Tc used on inflow faces only
      real(WP), dimension(2), intent(in) :: e0,cv,h0,cp
      real(WP), intent(inout) :: Tb
      logical, intent(out) :: ok
      real(WP) :: num,den,Yf,h0f,cpf
      integer :: f
      num=NE-m1*(e0(2)+Yb*(e0(1)-e0(2)))
      den=m1*(cv(2)+Yb*(cv(1)-cv(2)))
      do f=1,nf
         if (Mc(f).gt.0.0_WP) then
            Yf=rY(f)*Yb+(1.0_WP-rY(f))*YI(f)
         else
            Yf=Yc(f)
         end if
         h0f=h0(2)+Yf*(h0(1)-h0(2))
         cpf=cp(2)+Yf*(cp(1)-cp(2))
         if (Mc(f).gt.0.0_WP) then
            num=num-dt*Mc(f)*(h0f+cpf*(1.0_WP-rT(f))*TI(f))
            den=den+dt*Mc(f)*rT(f)*cpf
         else
            num=num-dt*Mc(f)*(h0f+cpf*Tc(f))
         end if
      end do
      ok=den.gt.0.0_WP
      if (ok) Tb=num/den
   end subroutine gs_donor_T

   !> Faces with both cells pure gas within reach of the fit window of cell ic (spec, decision 2)
   pure subroutine gs_candidates(ic,lo,vf,u,v,w,vfgas,ns,xf,ef,uf)
      integer, dimension(3), intent(in) :: ic,lo                !< Cell and lower bounds of the arrays
      real(WP), dimension(lo(1):,lo(2):,lo(3):), intent(in) :: vf,u,v,w
      real(WP), intent(in) :: vfgas                             !< A cell below this liquid fraction is pure gas
      integer, intent(out) :: ns
      real(WP), dimension(3,gs_nsmax), intent(out) :: xf
      integer, dimension(gs_nsmax), intent(out) :: ef
      real(WP), dimension(gs_nsmax), intent(out) :: uf
      integer, dimension(3) :: flo,fhi,fc,fm
      integer :: d,i,j,k
      ns=0
      do d=1,3
         flo=ic-5
         fhi=ic+5
         flo(d)=ic(d)-4
         fm=0
         fm(d)=1
         do k=flo(3),fhi(3); do j=flo(2),fhi(2); do i=flo(1),fhi(1)
            fc=[i,j,k]
            if (vf(i,j,k).ge.vfgas.or.vf(i-fm(1),j-fm(2),k-fm(3)).ge.vfgas) cycle
            ns=ns+1
            xf(:,ns)=real(fc,WP)+0.5_WP*real(1-fm,WP)
            ef(ns)=d
            select case (d)
            case (1); uf(ns)=u(i,j,k)
            case (2); uf(ns)=v(i,j,k)
            case (3); uf(ns)=w(i,j,k)
            end select
         end do; end do; end do
      end do
   end subroutine gs_candidates

   !> Liquid velocity of an interfacial cell: faces with both cells liquid within 2.5 dx of xI, else the cell velocity (decision 3)
   pure subroutine gs_ul(ic,lo,vf,u,v,w,vfliq,xI,ul)
      integer, dimension(3), intent(in) :: ic,lo
      real(WP), dimension(lo(1):,lo(2):,lo(3):), intent(in) :: vf,u,v,w
      real(WP), intent(in) :: vfliq                             !< A cell above this liquid fraction is liquid
      real(WP), dimension(3), intent(in) :: xI                  !< Plane point, index frame
      real(WP), dimension(3), intent(out) :: ul
      integer, dimension(3) :: fm
      real(WP), dimension(3) :: xf
      real(WP) :: s,f
      integer :: d,i,j,k,n
      do d=1,3
         fm=0
         fm(d)=1
         s=0.0_WP
         n=0
         do k=ic(3)-3,ic(3)+3+fm(3); do j=ic(2)-3,ic(2)+3+fm(2); do i=ic(1)-3,ic(1)+3+fm(1)
            xf=real([i,j,k],WP)+0.5_WP*real(1-fm,WP)
            if (sum((xf-xI)**2).gt.6.25_WP) cycle
            if (vf(i,j,k).le.vfliq.or.vf(i-fm(1),j-fm(2),k-fm(3)).le.vfliq) cycle
            select case (d)
            case (1); f=u(i,j,k)
            case (2); f=v(i,j,k)
            case (3); f=w(i,j,k)
            end select
            s=s+f
            n=n+1
         end do; end do; end do
         if (n.gt.0) then
            ul(d)=s/real(n,WP)
         else
            select case (d)
            case (1); ul(d)=0.5_WP*(u(ic(1),ic(2),ic(3))+u(ic(1)+1,ic(2),ic(3)))
            case (2); ul(d)=0.5_WP*(v(ic(1),ic(2),ic(3))+v(ic(1),ic(2)+1,ic(3)))
            case (3); ul(d)=0.5_WP*(w(ic(1),ic(2),ic(3))+w(ic(1),ic(2),ic(3)+1))
            end select
         end if
      end do
   end subroutine gs_ul

end module gas_supply_tools
