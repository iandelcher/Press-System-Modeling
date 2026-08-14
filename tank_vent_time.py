import CoolProp.CoolProp as CP
from CoolProp.CoolProp import PropsSI
import numpy as np
import math 

# Conversion factors
PSI_TO_PA = 6894.76
PA_TO_PSI = 1 / PSI_TO_PA
K_TO_R = 1.8 # Kelvin to Rankine conversion factor (T_R = T_K * 1.8)

#Initial Conditions 
V = 40 / 1000                                                  #L --> m^3
P0 = 4500 * PSI_TO_PA                                          #psi --> pa 
T0 = 303.5                                                     #K - balmy georgia day  
FLUID = "Nitrogen"
N2 = 22.67                                                     #units of q in std ft^3 / min for temperature in R and pressure in psia
RHO_0 = PropsSI("Dmass", "P", P0, "T", T0, FLUID)
M0 = RHO_0 * V
G = 0.967                                                      #dimensionless
S = PropsSI("S", "P", P0, "T", T0, "Nitrogen")                 #isentropic assumption

rho_std = PropsSI("Dmass", "P", 101352.9, "T", 288.706, FLUID) 
CV = 0.06                                                       #dimensionless number, represents how much fluid is restircted throgh an orifice

dt = 0.01  #seconds 
time = 0   #seconds

#swagelok definition
def q_std(P_pa, T_k):
    P_psia = P_pa * PA_TO_PSI
    T_rankine = T_k * K_TO_R
    q = 0.471 * N2 * CV * P_psia * math.sqrt(1/(G * T_rankine))
    return q    #units of std ft^3/min

def blowdown(): 
    global time
    Pi = P0 
    Ti = T0 
    rho_i = RHO_0
    Mi = M0

    while Pi > (100 * PSI_TO_PA): 
        # mdot = density_std (kg/m^3) * q_std (ft^3/min)
        # Note: You need a conversion factor for ft^3/min to m^3/s
        # 1 std ft^3/min = 0.0004719 m^3/s
        mdot = rho_std * q_std(Pi, Ti) * 0.0004719
        Mi -= mdot*dt
        rho_i = Mi / V
        Ti = PropsSI("T", "S", S, "Dmass", rho_i, FLUID)
        Pi = PropsSI("P", "Dmass", rho_i, "T", Ti, FLUID)
        time += dt 

        # Print status every 100 iterations to avoid console spam
        if int(time / dt) % 100 == 0:
            print(f"Time: {time:.2f}s | Pressure: {Pi * PA_TO_PSI:.2f} psi | Temp: {Ti:.2f} K | Mass Flow Rate: {mdot:.6f} kg/s")
        
    print("------------------------------------------")
    print(f"Vent from {P0 * PA_TO_PSI:.2f} psi to {Pi * PA_TO_PSI:.2f} psi complete.")
    print(f"Total time taken: {time/60:.2f} min")

    

if __name__ == "__main__":
    blowdown()
    




