import CoolProp.CoolProp as CP
import math
import sys
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq


#Considering Switch Valve (True for use, false for no use)
SV = False

#CONSTANTS
PSI_TO_PA = 6894.76
L_TO_M3 = 1 / 1000


#Initialize Abstract State ('HEOS' is standard Helmholtz EOS backend)
fluid = 'Nitrogen'
copv_state = CP.AbstractState('HEOS', fluid)
fuel_state = CP.AbstractState('HEOS', fluid)
lox_state  = CP.AbstractState('HEOS', fluid)


#PERFORMANCE PARAMETERS
FUEL_MDOT_REQ = 1.791    #kg/s
LOX_MDOT_REQ = 3.934     #kg/s
P_SET = 150 * PSI_TO_PA   #psi --> Pa
UPPER_DEAD = 3 * PSI_TO_PA #deadband upper limit
LOWER_DEAD = 2 * PSI_TO_PA #deadband lower limit
BURN_DURATION = 41       #s


#SWITCH LINE SIZE
OD = (0.125) / 39.37  #in → m
ID = (0.125) / 39.37  #in → m 
LINE_A = (math.pi * (ID / 2)**2 )


#COPV#
V_COPV = 40 * L_TO_M3             #L --> m^3
R = 296.80                        #J/kg*K
P_0 = 4500 * PSI_TO_PA            #psi --> Pa
T_0 = 305                         #K


copv_state.update(CP.PT_INPUTS, P_0, T_0)
RHO_PRESS = copv_state.rhomass()
S_CONSTANT = copv_state.smass()
GAMMA_0 = copv_state.cpmass() / copv_state.cvmass()
M_0_COPV = RHO_PRESS * V_COPV




#FUEL TANK
V_FPROP = 92 / 1000             #L --> m^3
V_FTANK = V_FPROP / 0.9         #L
T_FTANK = 305                   #K
V_FULL = V_FTANK - V_FPROP      #L --> m^3
RHO_RP1 = 810                   #kg/m^3;
FCD = 0.6
F_ORF_D = 0.05  / 39.37         #in --> m
F_ORF_A = (math.pi * (F_ORF_D / 2)**2 ) * FCD    #m^2


fuel_state.update(CP.PT_INPUTS, P_SET, T_FTANK)
VDOT_F = FUEL_MDOT_REQ / RHO_RP1                                        
M0_FTANK = fuel_state.rhomass() * V_FULL


#LOX TANK
V_OPROP = 145 / 1000              #L --> m^3
V_OTANK = V_OPROP / 0.9           #L --> m^3
T_OTANK = 110                     #K                              
V_OULL = V_OTANK - V_OPROP        #L --> m^3
RHO_LOX = 1141                    #kg/m^3
OCD = 0.6
O_ORF_D = 0.08  / 39.37           #in --> m  
LOX_ORF_A = (math.pi * (O_ORF_D / 2)**2 ) * OCD  #m^2
CF_LOX = 2.5






lox_state.update(CP.PT_INPUTS, P_SET, T_OTANK)
VDOT_LOX = LOX_MDOT_REQ / RHO_LOX #constant
M0_OTANK = lox_state.rhomass() * V_OULL


#time step (seconds)
t_step = 0.01


# ==========================================================================
# ANIMATION HISTORY  (added for blowdown_viz.py)
# Populated by blowdown(). Every key maps to a per-timestep list, all the
# same length as HISTORY["t"]. Purely diagnostic -- no physics is affected.
# ==========================================================================
HISTORY = {}


"""
########################################################################
#HELPER FUNCTIONS#
########################################################################
"""


def calc_choked(A, P, T, gamma, R):
    #Using choked flow equation
    mdot = (A * P)/(math.sqrt(T)) * math.sqrt(gamma/R) * ((gamma + 1)/2) ** (-(gamma + 1)/(2 * (gamma-1)))
    return mdot


def entropy_residual(T, rho, s_target, fluid="Nitrogen"):
    st = CP.AbstractState("HEOS", fluid)
    st.update(CP.DmassT_INPUTS, rho, T)
    return st.smass() - s_target


def solve_T_isentrope(rho, s_target, T_prev, fluid="Nitrogen"):
    #bracket ranges for initial temperature guesses
    T_lo = max(80.0, 0.7*T_prev)
    T_hi = min(600.0, 1.3*T_prev)


    f_lo = entropy_residual(T_lo, rho, s_target, fluid)
    f_hi = entropy_residual(T_hi, rho, s_target, fluid)


    #expand bracket if needed
    n_expand = 0
    while f_lo * f_hi > 0 and n_expand < 20:
        T_lo = max(60.0, T_lo - 20.0)
        T_hi = min(800.0, T_hi + 20.0)
        f_lo = entropy_residual(T_lo, rho, s_target, fluid)
        f_hi = entropy_residual(T_hi, rho, s_target, fluid)
        n_expand += 1


    if f_lo * f_hi > 0:
        raise ValueError(f"Could not bracket isentropic T at rho={rho:.6f}")
   
    return brentq(entropy_residual, T_lo, T_hi, args=(rho, s_target, fluid))


#still need to test this and then update my assumptions for my thing
#another thign I need to do is fix the relief valve sizing calculations
#and then complete a first version of the CAD.
#and then review time to vent calcs 

def ullage_update(m_old, T_old, V_old, V_new, dm, h_in, P_old, state):
    state.update(CP.DmassT_INPUTS, m_old / V_old, T_old)
    U = m_old * state.umass() + dm * h_in - P_old * (V_new - V_old)
    m_new = m_old + dm
    state.update(CP.DmassUmass_INPUTS, m_new / V_new, U / m_new)
    return state.T(), state.p()


"""
########################################################################
# MAIN SIMULATION #
########################################################################
"""
def blowdown():


    #Tank Data Tables
    fueltank_pressure_data = []
    loxtank_pressure_data = []

    copv_pressure_data = []
    copv_temperature_data = []

    time_data = []

    f_supply_data = []
    f_demand_data = []
    f_demand_pc_data = []   # pressure-hold demand, incl. the dT/dt term  [kg/s]
    f_Tdot_data = []        # smoothed ullage temperature slope           [K/s]

    o_supply_data = []
    o_demand_data = []
    o_demand_pc_data = []
    o_Tdot_data  = []

    

    # --- extra per-step logs for the animation ---
    h_copv_mass, h_copv_rho = [], []
    h_f_ull_T, h_f_ull_rho, h_f_ull_P = [], [], []
    h_o_ull_T, h_o_ull_rho, h_o_ull_P = [], [], []
    h_v_prop_f, h_v_prop_o = [], []
    h_v_gas_f, h_v_gas_o = [], []
    h_fvalve, h_ovalve = [], []
    h_fstarve, h_ostarve = [], []
    h_facts, h_oacts = [], []



    #INTIAL CONDITIONS OF COPV
    COPV_Pi, COPV_Ti, COPV_Mi = P_0, T_0, M_0_COPV
    rho_press = RHO_PRESS


    #INITIAL CONDITIONS OF FUEL TANK
    v_gas_ftank, v_prop_ftank = V_FULL, V_FPROP
    ftank_pressure = P_SET
    F_tank_Mi = M0_FTANK
    F_tank_Ti = T_FTANK
    Tdot_f = 0.0


    #INITIAL CONDITIONS OF LOX TANK
    v_gas_otank, v_prop_otank = V_OULL, V_OPROP
    otank_pressure = P_SET  
    O_tank_Mi = M0_OTANK
    O_tank_Ti = T_OTANK
    Tdot_o = 0.0


    time = 0


    # VALVE STATES
    FBANG_BANG_OPEN = False
    OBANG_BANG_OPEN = False
    fuel_delay = 0
    lox_delay = 0


    f_starve_timer = 0
    o_starve_timer = 0
    STARVE_TIME_LIMIT = 0.2
    F_STARVE = False
    O_STARVE = False    


    f_starve_times = []
    o_starve_times = []


    fbng_bng_actuations, fdrop_pressure, fabove_pressure = 0, 0, 0
    obng_bng_actuations, odrop_pressure, oabove_pressure = 0, 0, 0


    gamma = GAMMA_0
    F_mdot_through_orf = calc_choked(F_ORF_A, P_0, T_0, GAMMA_0, R)
    F_mdot_through_switch = calc_choked(LINE_A, P_0, T_0, GAMMA_0, R)


    O_mdot_through_orf = calc_choked(LOX_ORF_A, P_0, T_0, GAMMA_0, R)
    O_mdot_through_switch = calc_choked(LINE_A, P_0, T_0, GAMMA_0, R)

    # Enthalpy of gas leaving the COPV. Seeded at the initial COPV state so
    # that the first timestep (both valves still closed) has a defined value.
    copv_state.update(CP.PT_INPUTS, P_0, T_0)
    h_copv_out = copv_state.hmass()

            




    #START BLOWDOWN LOOP
    while time <= BURN_DURATION:

        total_dm, F_dm, O_dm = 0, 0, 0
        # COPV DEPLETION LOGIC#
        if FBANG_BANG_OPEN or OBANG_BANG_OPEN:
   
            if FBANG_BANG_OPEN:
                F_mdot_total = F_mdot_through_orf
                #Activate switch valve
                if F_STARVE and SV:
                    F_mdot_total += F_mdot_through_switch

                F_dm = F_mdot_total * t_step

            if OBANG_BANG_OPEN:
                O_mdot_total = O_mdot_through_orf
                #Activate switch valve
                if O_STARVE and SV:
                    O_mdot_total += O_mdot_through_switch

                O_dm = O_mdot_total * t_step
            
            total_dm = F_dm + O_dm

            if total_dm >= COPV_Mi: 
                raise RuntimeError(
                    f"Requested {total_dm:.6f} kg from COPV, "
                    f"but only {COPV_Mi:.6f} kg remains at t={time:.3f}s"
                )

            F_tank_Mi += F_dm
            O_tank_Mi += O_dm

            #Substepping for COPV convergence
            n_substeps = 20
            dm_per_substep = total_dm / n_substeps


            for _ in range(n_substeps):
                COPV_Mi -= dm_per_substep
                rho_press = COPV_Mi / V_COPV


                try:  
                    T_new = solve_T_isentrope(rho_press, S_CONSTANT, COPV_Ti, fluid)
                    copv_state.update(CP.DmassT_INPUTS, rho_press, T_new)
                except ValueError:
                    print(f"Convergence error at t={time:.3f}s")
                    print(f"Mass: {COPV_Mi:.3f}kg, Rho: {rho_press:.3f}kg/m^3")
                    raise # Re-raises the error so the script stops




            COPV_Ti = copv_state.T()
            COPV_Pi = copv_state.p()
            gamma = copv_state.cpmass() / copv_state.cvmass()
            h_copv_out = copv_state.hmass()


            # Recalculate choked flow for next step based on new upstream conditions
            F_mdot_through_orf = calc_choked(F_ORF_A, COPV_Pi, COPV_Ti, gamma, R)
            O_mdot_through_orf = calc_choked(LOX_ORF_A, COPV_Pi, COPV_Ti, gamma, R)


            F_mdot_through_switch = calc_choked(LINE_A, COPV_Pi, COPV_Ti, gamma, R)
            O_mdot_through_switch = calc_choked(LINE_A, COPV_Pi, COPV_Ti, gamma, R)


       
        #---------------#
        #FUEL SIDE UPDATE
        #---------------#
        v_fgas_old = v_gas_ftank
        T_f_old = F_tank_Ti
        v_prop_ftank -= VDOT_F * t_step
        v_gas_ftank += VDOT_F * t_step
        f_ullage_density = F_tank_Mi / v_gas_ftank

        #updates temperature in the fuel tank ullage based on incoming gas
        F_tank_Ti, ftank_pressure = ullage_update(m_old=F_tank_Mi - F_dm, T_old=F_tank_Ti, V_old=v_fgas_old,V_new = v_gas_ftank, dm=F_dm, h_in=h_copv_out, P_old=ftank_pressure, state = fuel_state)


        fuel_state.update(CP.DmassT_INPUTS, f_ullage_density, F_tank_Ti)
        ftank_pressure = fuel_state.p()

        #------- pressure hold demand -------
        #raw slope of ullage temperature K/s
        Tfdot_raw = (F_tank_Ti - T_f_old) / t_step

        #first order smooth to make tdot raw less spiky 
        SMOOTH = 0.05 
        Tdot_f = SMOOTH * Tfdot_raw + (1.0 - SMOOTH) * Tdot_f

        # d rho / d T at constant pressure
        fdrho_dT_P = fuel_state.first_partial_deriv(CP.iDmass, CP.iT, CP.iP)

        #two demands 
        f_demand_iso = f_ullage_density * VDOT_F
        f_demand_pc = f_demand_iso + v_gas_ftank * fdrho_dT_P * Tdot_f




        #--------------#
        #LOX SIDE UPDATE
        #--------------#
        v_ogas_old = v_gas_otank
        T_o_old = O_tank_Ti
        v_prop_otank -= VDOT_LOX * t_step
        v_gas_otank += VDOT_LOX * t_step
        o_ullage_density = O_tank_Mi / v_gas_otank

        #updates temperature in the LOX tank ullage based on incoming gas
        O_tank_Ti, otank_pressure = ullage_update(m_old=O_tank_Mi - O_dm, T_old=O_tank_Ti, V_old=v_ogas_old,V_new = v_gas_otank, dm=O_dm, h_in=h_copv_out, P_old=otank_pressure, state=lox_state)

        lox_state.update(CP.DmassT_INPUTS, o_ullage_density, O_tank_Ti)
        otank_pressure = lox_state.p()

        #-------Pressure hold demand--------#
        #raw slope of ullage temperature K/s 
        Todot_raw = (O_tank_Ti - T_o_old) / t_step

        #first order smooth to make tdot less spiky 
        SMOOTH = 0.05
        Tdot_o = SMOOTH * Todot_raw + (1.0 - SMOOTH) * Tdot_o

        # d rho / d T at constant pressure
        odrho_dT_P = lox_state.first_partial_deriv(CP.iDmass, CP.iT, CP.iP)

        #three demands
        o_demand_iso = o_ullage_density * VDOT_LOX
        o_demand_pc = o_demand_iso + v_gas_otank * odrho_dT_P * Tdot_o
        #conservative collapse factor demand
        o_demand_cf = o_demand_pc * CF_LOX


######################################
######### STARVATION CHECK ###########
       
        if len(fueltank_pressure_data) > 0:
            fpast_pressure = fueltank_pressure_data[-1] * PSI_TO_PA
            opast_pressure = loxtank_pressure_data[-1] * PSI_TO_PA


            #Fuel Tank starvation check
            if ftank_pressure < (P_SET - LOWER_DEAD) and FBANG_BANG_OPEN and ftank_pressure < fpast_pressure:
                f_starve_timer += t_step
                if f_starve_timer >= STARVE_TIME_LIMIT and not F_STARVE:
                    F_STARVE = True
                    f_starve_times.append(time)
            else:
                f_starve_timer = 0


            #LOX Tank starvation check
            if otank_pressure < (P_SET-LOWER_DEAD) and OBANG_BANG_OPEN and otank_pressure < opast_pressure:
                o_starve_timer += t_step
                if o_starve_timer >= STARVE_TIME_LIMIT and not O_STARVE:
                    O_STARVE = True
                    o_starve_times.append(time)
            else:
                o_starve_timer = 0




        ### DATA LOGGING ###
        time_data.append(time)

        fueltank_pressure_data.append(ftank_pressure / PSI_TO_PA)
        loxtank_pressure_data.append(otank_pressure / PSI_TO_PA)

        copv_pressure_data.append(COPV_Pi / PSI_TO_PA)
        copv_temperature_data.append(COPV_Ti)
        f_supply_data.append(F_mdot_through_orf)
        f_demand_data.append(f_demand_iso)
        f_demand_pc_data.append(f_demand_pc)
        f_Tdot_data.append(Tdot_f)
        o_supply_data.append(O_mdot_through_orf)
        o_demand_data.append(o_demand_iso)
        o_demand_pc_data.append(o_demand_pc)
        o_Tdot_data.append(Tdot_o)

        # --- animation logs ---
        h_copv_mass.append(COPV_Mi)
        h_copv_rho.append(rho_press)
        h_f_ull_T.append(F_tank_Ti)
        h_f_ull_rho.append(f_ullage_density)
        h_f_ull_P.append(ftank_pressure)
        h_o_ull_T.append(O_tank_Ti)
        h_o_ull_rho.append(o_ullage_density)
        h_o_ull_P.append(otank_pressure)
        h_v_prop_f.append(v_prop_ftank)
        h_v_prop_o.append(v_prop_otank)
        h_v_gas_f.append(v_gas_ftank)
        h_v_gas_o.append(v_gas_otank)
        h_fvalve.append(FBANG_BANG_OPEN)
        h_ovalve.append(OBANG_BANG_OPEN)
        h_fstarve.append(F_STARVE)
        h_ostarve.append(O_STARVE)
        h_facts.append(fbng_bng_actuations)
        h_oacts.append(obng_bng_actuations)

        ### BANG BANG CONTROL LOGIC ####


        #Fuel Valve
        if ftank_pressure <= (P_SET - LOWER_DEAD) and not FBANG_BANG_OPEN:
            fuel_delay += t_step
            if fuel_delay >=  0.075:
                FBANG_BANG_OPEN = True
                fbng_bng_actuations += 1
                fdrop_pressure += 1
                fuel_delay = 0
        elif ftank_pressure >= (P_SET + UPPER_DEAD) and FBANG_BANG_OPEN:
            fuel_delay += t_step    #we've started this signal
            if fuel_delay >= 0.075:
                FBANG_BANG_OPEN = False
                F_STARVE = False
                f_starve_timer = 0

                fbng_bng_actuations += 1
                fabove_pressure += 1
                fuel_delay = 0
        else:
            fuel_delay = 0


        #LOX Valve
        if otank_pressure <= (P_SET - LOWER_DEAD) and not OBANG_BANG_OPEN:
            lox_delay += t_step
            if lox_delay >= 0.075:
                OBANG_BANG_OPEN = True
                obng_bng_actuations += 1
                odrop_pressure += 1
                lox_delay = 0
        elif otank_pressure >= (P_SET + UPPER_DEAD) and OBANG_BANG_OPEN:
            lox_delay += t_step
            if lox_delay >= 0.075:
                OBANG_BANG_OPEN = False
                O_STARVE = False
                o_starve_timer = 0

                obng_bng_actuations += 1
                oabove_pressure += 1
                lox_delay = 0
        else:
            lox_delay = 0      


        # TERMINATION CHECKERS #
       
       #COPV Volume Checker
        if COPV_Mi <= 0 and (v_prop_ftank > 0 or v_prop_otank > 0):
            if v_prop_ftank > 0:
                print(f"### WARNING ### COPV tank ran out of nitrogen while your fuel tank still has {v_prop_ftank} L left.")
            if v_prop_otank > 0:
                print(f"### WARNING ### COPV tank ran out of nitrogen while your oxygen tank still has {v_prop_otank} L left.")
            break


        #Remaining Propellant Checker
        if v_prop_ftank <= 0 or v_prop_otank <= 0:
            print(f"There is no more propellant left at time t = {time:.3f}")
            print(f"Final COPV mass: {COPV_Mi:.3f} kg | Temp: {COPV_Ti:.3f} K | Pressure: {(COPV_Pi / PSI_TO_PA):.3f} psi")
            break


        # CONSOLE OUTPUT #
        #if round(time % 1, 2) == 0:
        print(f"### TIME {time:.3f} | COPV: {COPV_Mi:.2f} kg, {COPV_Ti:.1f} K, {(COPV_Pi/PSI_TO_PA):.1f} psi")
        print(f"    FUEL: {v_prop_ftank * 1000:.1f}L | Valve acts: {fbng_bng_actuations} | P: {ftank_pressure / PSI_TO_PA:.1f} psi")
        print(f"    LOX : {v_prop_otank * 1000:.1f}L | Valve acts: {obng_bng_actuations} | P: {otank_pressure / PSI_TO_PA:.1f} psi")
        print(f"t={time:.3f}, rho={rho_press:.6f}, s={S_CONSTANT:.6f}")
        time += t_step


    # ======================================================================
    # PACK ANIMATION HISTORY
    # ======================================================================
    HISTORY.clear()
    HISTORY.update({
        "t":            np.array(time_data),
        "copv_P":       np.array(copv_pressure_data),      # psi
        "copv_T":       np.array(copv_temperature_data),   # K
        "copv_m":       np.array(h_copv_mass),             # kg
        "copv_rho":     np.array(h_copv_rho),              # kg/m^3
        "f_P":          np.array(fueltank_pressure_data),  # psi
        "f_T":          np.array(h_f_ull_T),               # K
        "f_rho":        np.array(h_f_ull_rho),             # kg/m^3
        "o_P":          np.array(loxtank_pressure_data),   # psi
        "o_T":          np.array(h_o_ull_T),               # K
        "o_rho":        np.array(h_o_ull_rho),             # kg/m^3
        "v_prop_f":     np.array(h_v_prop_f),              # m^3
        "v_prop_o":     np.array(h_v_prop_o),              # m^3
        "v_gas_f":      np.array(h_v_gas_f),               # m^3
        "v_gas_o":      np.array(h_v_gas_o),               # m^3
        "f_valve":      np.array(h_fvalve, dtype=bool),
        "o_valve":      np.array(h_ovalve, dtype=bool),
        "f_starve":     np.array(h_fstarve, dtype=bool),
        "o_starve":     np.array(h_ostarve, dtype=bool),
        "f_acts":       np.array(h_facts),
        "o_acts":       np.array(h_oacts),
        "f_supply":     np.array(f_supply_data),           # kg/s
        "f_demand":     np.array(f_demand_data),           # kg/s  isothermal, rho*Vdot
        "f_demand_pc":  np.array(f_demand_pc_data),        # kg/s  pressure-hold, incl. dT/dt
        "f_Tdot":       np.array(f_Tdot_data),             # K/s   smoothed
        "o_supply":     np.array(o_supply_data),           # kg/s
        "o_demand":     np.array(o_demand_data),           # kg/s  isothermal, rho*Vdot
        "o_demand_pc":  np.array(o_demand_pc_data),        # kg/s  pressure-hold, incl. dT/dt
        "o_Tdot":       np.array(o_Tdot_data),             # K/s   smoothed
        "f_starve_times": list(f_starve_times),
        "o_starve_times": list(o_starve_times),
    })

    print("\n" + "="*50)
    print("Simulation Summary Report")
    print("="*50)


    # --- COPV TANK ---
    print("\n[ COPV TANK ]")
    print(f"Starting Temperature : {T_0:.2f} K")
    print(f"Ending Temperature   : {COPV_Ti:.2f} K")
    print(f"Starting Pressure    : {P_0 / PSI_TO_PA:.2f} psi")
    print(f"Ending Pressure      : {COPV_Pi / PSI_TO_PA:.2f} psi")
    print(f"Starting Mass        : {M_0_COPV:.3f} kg")
    print(f"Ending Mass          : {COPV_Mi:.3f} kg")


    # --- FUEL TANK ---
    # Note: fueltank_pressure_data was appended in psi, so no conversion needed for mean/max/min
    print("\n[ FUEL TANK ]")
    print(f"Nominal Ullage Press : {P_SET / PSI_TO_PA:.2f} psi")
    print(f"Average Ullage Press : {np.mean(fueltank_pressure_data):.2f} psi")
    print(f"Maximum Pressure     : {max(fueltank_pressure_data):.2f} psi")
    print(f"Minimum Pressure     : {min(fueltank_pressure_data):.2f} psi")
    print(f"Valve Actuations     : {fbng_bng_actuations}")
    print(f"Orifice Size         : {F_ORF_D * 39.37:.3f} in") # Converted back to inches
    print(f"Orifice Cd           : {FCD:.2f}")
    print(f"Tank Volume          : {V_FTANK * 1000:.2f} L") # Converted back to 
    print(f"Fuel Volume          : {V_FPROP * 1000:.2f} L") # Converted back to liters
    first_f_starve = (
        f"{f_starve_times[0]:.3f} s"
        if f_starve_times
        else "No starvation detected"
    )

    print(f"Starvation Time      : {first_f_starve}")


    # --- LOX TANK ---
    # Note: loxtank_pressure_data was appended in psi
    print("\n[ LOX TANK ]")
    print(f"Nominal Ullage Press : {P_SET / PSI_TO_PA:.2f} psi")
    print(f"Average Ullage Press : {np.mean(loxtank_pressure_data):.2f} psi")
    print(f"Maximum Pressure     : {max(loxtank_pressure_data):.2f} psi")
    print(f"Minimum Pressure     : {min(loxtank_pressure_data):.2f} psi")
    print(f"Valve Actuations     : {obng_bng_actuations}")
    print(f"Orifice Size         : {O_ORF_D * 39.37:.3f} in")
    print(f"Orifice Cd           : {OCD:.2f}")
    print(f"Tank Volume          : {V_OTANK * 1000:.2f} L")
    print(f"Oxidizer Volume      : {V_OPROP * 1000:.2f} L")
    print("="*50 + "\n")
    first_o_starve = (
        f"{o_starve_times[0]:.3f} s"
        if o_starve_times
        else "No starvation detected"
    )

    print(f"Starvation Time      : {first_o_starve}")
    # ==========================================
    return np.array(time_data), np.array(fueltank_pressure_data), np.array(loxtank_pressure_data), np.array(copv_pressure_data), np.array(copv_temperature_data), f_starve_times, o_starve_times, np.array(f_supply_data), np.array(f_demand_data)




# ==========================================
# PLOTTING FUNCTION
# ==========================================
def plot_results(time_array, fuel_pressure, lox_pressure, copv_pressure, copv_temperature, f_starves, o_starves, f_supply, f_demand):

    # ==========================================================
    # FUEL TANK PRESSURE PLOT
    # ==========================================================
    plt.figure(figsize=(10, 6))

    plt.plot(
        time_array,
        fuel_pressure,
        color='blue',
        linewidth=1.5,
        label='Fuel Pressure'
    )

    plt.axhline(
        y=(P_SET + UPPER_DEAD) / PSI_TO_PA,
        color='green',
        linestyle='--',
        linewidth=1,
        label='Upper Deadband'
    )

    plt.axhline(
        y=(P_SET - LOWER_DEAD) / PSI_TO_PA,
        color='green',
        linestyle='--',
        linewidth=1,
        label='Lower Deadband'
    )

    plt.axhline(
        y=P_SET / PSI_TO_PA,
        color='black',
        linestyle=':',
        linewidth=1,
        alpha=0.3,
        label='Set Pressure'
    )

    # Mark only the first fuel switch-valve activation
    if f_starves:
        first_f_starve = f_starves[0]

        # Find the pressure data point closest to the starvation time
        f_starve_index = np.argmin(
            np.abs(time_array - first_f_starve)
        )

        f_starve_pressure = fuel_pressure[f_starve_index]
        actual_f_starve_time = time_array[f_starve_index]

        plt.axvline(
            x=actual_f_starve_time,
            color='orange',
            linestyle='--',
            linewidth=1
        )

        plt.scatter(
            actual_f_starve_time,
            f_starve_pressure,
            marker='*',
            s=250,
            color='yellow',
            edgecolor='black',
            linewidth=1,
            zorder=5,
            label='Switch Valve Activated'
        )

    plt.xlim(0, 42)
    plt.ylim(50, 150)
    plt.xlabel('Time (seconds)')
    plt.ylabel('Pressure (psi)')
    plt.title('Pressure in Fuel Ullage Over Time')
    plt.legend(loc='upper right')
    plt.grid(
        True,
        which='both',
        linestyle=':',
        alpha=0.5
    )
    plt.show()

    # ==========================================================
    # LOX TANK PRESSURE PLOT
    # ==========================================================
    plt.figure(figsize=(10, 6))

    plt.plot(
        time_array,
        lox_pressure,
        color='red',
        linewidth=1.5,
        label='LOX Pressure'
    )

    plt.axhline(
        y=(P_SET + UPPER_DEAD) / PSI_TO_PA,
        color='green',
        linestyle='--',
        linewidth=1,
        label='Upper Deadband'
    )

    plt.axhline(
        y=(P_SET - LOWER_DEAD) / PSI_TO_PA,
        color='green',
        linestyle='--',
        linewidth=1,
        label='Lower Deadband'
    )

    plt.axhline(
        y=P_SET / PSI_TO_PA,
        color='black',
        linestyle=':',
        linewidth=1,
        alpha=0.3,
        label='Set Pressure'
    )

    # Mark only the first LOX switch-valve activation
    if o_starves:
        first_o_starve = o_starves[0]

        # Find the pressure data point closest to the starvation time
        o_starve_index = np.argmin(
            np.abs(time_array - first_o_starve)
        )

        o_starve_pressure = lox_pressure[o_starve_index]
        actual_o_starve_time = time_array[o_starve_index]

        plt.axvline(
            x=actual_o_starve_time,
            color='orange',
            linestyle='--',
            linewidth=1
        )

        plt.scatter(
            actual_o_starve_time,
            o_starve_pressure,
            marker='*',
            s=250,
            color='yellow',
            edgecolor='black',
            linewidth=1,
            zorder=5,
            label='Switch Valve Activated'
        )

        plt.annotate(
            f'{actual_o_starve_time:.2f} s\n'
            f'{o_starve_pressure:.2f} psi',
            xy=(actual_o_starve_time, o_starve_pressure),
            xytext=(10, 15),
            textcoords='offset points',
            arrowprops=dict(
                arrowstyle='->',
                color='black'
            ),
            fontsize=9
        )

    plt.xlim(0, 42)
    plt.ylim(50, 150)
    plt.xlabel('Time (seconds)')
    plt.ylabel('Pressure (psi)')
    plt.title('Pressure in Oxidizer Ullage Over Time')
    plt.legend(loc='upper right')
    plt.grid(
        True,
        which='both',
        linestyle=':',
        alpha=0.5
    )
    plt.show()


    # ==========================================================
    # COPV PRESSURE AND TEMPERATURE PLOT
    # ==========================================================
    fig, ax_pressure = plt.subplots(figsize=(10, 6))

    # COPV pressure on the left y-axis
    pressure_line = ax_pressure.plot(
        time_array,
        copv_pressure,
        color='blue',
        linewidth=1.5,
        label='COPV Pressure'
    )

    minimum_pressure_line = ax_pressure.axhline(
        y=600,
        color='red',
        linestyle='--',
        linewidth=1,
        label='Minimum Required Pressure'
    )

    ax_pressure.set_xlim(0, 42)
    ax_pressure.set_xlabel('Time (seconds)')
    ax_pressure.set_ylabel('Pressure (psi)', color='blue')
    ax_pressure.tick_params(axis='y', labelcolor='blue')
    ax_pressure.grid(
        True,
        which='both',
        linestyle=':',
        alpha=0.5
    )

    # COPV temperature on the right y-axis
    ax_temperature = ax_pressure.twinx()

    temperature_line = ax_temperature.plot(
        time_array,
        copv_temperature,
        color='orange',
        linewidth=1.5,
        label='COPV Temperature'
    )

    ax_temperature.set_ylabel(
        'Temperature (K)',
        color='orange'
    )

    ax_temperature.tick_params(
        axis='y',
        labelcolor='orange'
    )

    # Combine the legends from both y-axes
    lines = (
        pressure_line
        + temperature_line
        + [minimum_pressure_line]
    )

    labels = [
        line.get_label()
        for line in lines
    ]

    ax_pressure.legend(
        lines,
        labels,
        loc='upper right'
    )

    plt.title('COPV Pressure and Temperature Over Time')
    fig.tight_layout()
    plt.show()

    # ==========================================================
    # FUEL DEMAND vs SUPPLY
    # ==========================================================
    fig, ax = plt.subplots(figsize=(10, 6))
    ax.plot(time_array, f_supply, color='blue', linewidth=1.5, label='Supply (orifice, wide open)')
    ax.plot(time_array, f_demand, color='red', linewidth=1.5, label='Demand (rho_ullage x Vdot)')

    # shade where supply falls below demand
    ax.fill_between(time_array, f_supply, f_demand, where=(f_supply < f_demand),
                    color='red', alpha=0.2, label='Starved')

    ax.set_xlim(0, 42)
    ax.set_xlabel('Time (seconds)')
    ax.set_ylabel('Mass flow (kg/s)')
    ax.set_title('Fuel Tank: Demand vs Orifice Supply')
    ax.legend(loc='upper right')
    ax.grid(True, which='both', linestyle=':', alpha=0.5)

    # duty cycle on twin axis
    ax2 = ax.twinx()
    duty = 100 * f_demand / f_supply
    ax2.plot(time_array, duty, color='gray', linewidth=1, linestyle='--', alpha=0.7)
    ax2.axhline(y=100, color='black', linestyle=':', linewidth=1, alpha=0.5)
    ax2.set_ylabel('Duty cycle (%)', color='gray')
    ax2.tick_params(axis='y', labelcolor='gray')
    ax2.set_ylim(0, 200)

    plt.tight_layout()
    plt.show()



# ==========================================
# EXECUTION
# ==========================================
if __name__ == "__main__":
    t_data, f_data, l_data, copv_p_data, copv_t_data, f_starve_times, o_starve_times, f_supply, f_demand = blowdown()
    plot_results(t_data, f_data, l_data, copv_p_data, copv_t_data, f_starve_times, o_starve_times, f_supply, f_demand)








## NOTE This simulation is assuming a few things
# 1. The mass flow rate is followed exaclty as needed and is independent of tank pressure, in reality these two are dependent on each other
# 2. No temperature effects inside the propellant tanks are considered, in reality colder temperature gas contributes to tank starvation
# 3. No collapse factor is considered. In reality, the isothermal and isentropic collapse factors contribute to tank starvation (adjacent to #2)
# 4. No line losses are considered. In reality, line losses downstream of orifice contribute to tank starvation however upstream losses allow for bigger orifice
# 5. COPV blowdown is modeled as an adiabatic, reversible isentropic process.


#SIMULATION REQUIREMENTS
# 1. Must have enough pressure in the tank for pneumatics and RCS (600 psi) at the end of blowdown (when propellant is completely exhausted)

