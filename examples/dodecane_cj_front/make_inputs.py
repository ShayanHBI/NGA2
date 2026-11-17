"""Write input_T<K> files for the Simoes-Moreira & Shepherd (1999) dodecane evaporation-front tests with the CJ front model.

Setup of Pelanti (2022) Sec. 8.2.3: T_test everywhere, liquid at p_sat(T_test) on the left, vapor at 1 mbar on the right.
Stiffened-gas dodecane of Pelanti & Shyue (2014) Table 2; g(p,T) as in src/thermo/stiffened_gas_class.f90.
Interface location and grid spacing as in Pelanti (2022) Sec. 8.2.2 (not given for 8.2.3); the chamber is 0.65 m long so that
no wave reaches a boundary before 500 us."""
import numpy as np
from pathlib import Path
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
LIQ = dict(gamma=2.35, pinf=4.0e8, q=-775.269e3, qp=0.0, cv=1077.7)
VAP = dict(gamma=1.025, pinf=0.0, q=-237.547e3, qp=-24.4e3, cv=1956.45)
T_TESTS = [453.0, 473.0, 489.0, 503.0, 523.0, 543.0, 563.0, 573.0]
P_CHAMBER = 100.0
# Energy datum: the same constant added to q of both phases (saturation, latent heat and CJ states unchanged) keeps the
# internal energy of liquid-rich products positive, as amrmpcompstag's get_primitive requires
E_SHIFT = 1.0e6


def g(m, p, T):
    cp = m["gamma"]*m["cv"]; R = cp-m["cv"]
    return (cp-m["qp"])*T-T*(cp*np.log(T)-R*np.log(p+m["pinf"]))+m["q"]


def rho(m, p, T):
    return (p+m["pinf"])/((m["gamma"]-1.0)*m["cv"]*T)


def psat(T):
    # Lowest root of g_l=g_v (the pair also has a spurious upper root where the vapor is denser than the liquid)
    f = lambda lp: g(LIQ, np.exp(lp), T)-g(VAP, np.exp(lp), T)
    lp = np.linspace(np.log(1.0), np.log(1.0e8), 2001); fv = f(lp)
    i = np.where(np.sign(fv[:-1]) != np.sign(fv[1:]))[0][0]
    return np.exp(brentq(f, lp[i], lp[i+1]))


def write(T, path):
    ps = psat(T)
    text = f"""# Simoes-Moreira & Shepherd dodecane evaporation front with the CJ front model, T_test = {T:.1f} K (Pelanti 2022 Sec. 8.2.3 setup), SI units
# AMR grid
Base nx       : 2800
Base ny       : 1
Base nz       : 1
Max level     : 0
Domain length : 1.4

# Regridding parameters (inert at Max level 0)
Regrid nsteps      : 10
Tag density error  : 0.6
Tag pressure error : 0.3
Tag Ducros value   : 0.5

# Liquid at p_sat(T_test) on the left, vapor at 1 mbar on the right, both at T_test and at rest
Left pressure      : {ps:.6e}
Left density       : {rho(LIQ, ps, T):.6e}
Right pressure     : {P_CHAMBER:.6e}
Right density      : {rho(VAP, P_CHAMBER, T):.6e}
Interface location : 0.75025
# Liquid pressure ramp toward the interface along the left-state isentrope, width in cells (0: sharp)
Interface ramp width : 4

# EOS: Pelanti & Shyue 2014 Table 2 (stiffened gas = NASG with zero covolume), q of both phases shifted by +1e6 J/kg;
# products are their equilibrium mixture
Liquid gamma    : {LIQ['gamma']}
Liquid pinf     : {LIQ['pinf']}
Liquid covolume : 0
Liquid cv       : {LIQ['cv']}
Liquid q        : {LIQ['q']+E_SHIFT}
Liquid qp       : {LIQ['qp']}
Vapor gamma     : {VAP['gamma']}
Vapor cv        : {VAP['cv']}
Vapor q         : {VAP['q']+E_SHIFT}
Vapor qp        : {VAP['qp']}
# Saturation table of the products (K)
Saturation table Tmin   : 150
Saturation table Tmax   : 650
Saturation table points : 4001

# Transport properties and subgrid models (physical transport off)
Liquid viscosity                 : 0
Gas viscosity                    : 0
Liquid thermal conductivity      : 0
Gas thermal conductivity         : 0
Artificial bulk viscosity coefficient : 5
Artificial viscosity coefficient : 0
Max viscous CFL                  : 0.5
Use Vreman                       : .false.
Surface tension                  : 0

# Time integration
Max dt     : 1e-7
Max CFL    : 0.5
Subiterations : 3
CTU alpha     : 0.5
Max time   : 5e-4

# Output
Output period     : 1e-5
Checkpoint period : 1
Restart from      :
"""
    path.write_text(text)
    return ps


if __name__ == "__main__":
    for T in T_TESTS:
        ps = write(T, HERE/f"input_T{T:.0f}")
        print(f"T={T:.1f} K  psat={ps:.5e} Pa  rho_l={rho(LIQ, ps, T):.3f}  rho_v(psat)={rho(VAP, ps, T):.4f}  rho_v(chamber)={rho(VAP, P_CHAMBER, T):.4e}")
    write(523.0, HERE/"input")
