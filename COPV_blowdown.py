import CoolProp.CoolProp as CP
import math
import sys
import matplotlib.pyplot as plt
import numpy as np


"""Intializing Variables"""


#Tank Data Tables
fueltank_pressure_data = []
loxtank_pressure_data = []
time_data = []

#PERFORMANCE PARAMETERS
fluid = 'Nitrogen'
FUEL_MDOT_REQ = 1.791    #kg/s
LOX_MDOT_REQ = 3.934     #kg/s
P_SET = 150 * 6894.76    #psi --> Pa
UPPER_DEAD = 3 * 6894.76 #deadband upper limit
LOWER_DEAD = 2 * 6894.76 #deadband lower limit
BURN_DURATION = 41       #s


#COPV#
V_COPV = 22 / 1000                #L --> m^3
R = 296.80                        #J/kg*K
P_0 = 6000 * 6894.76              #psi --> Pa
T_0 = 305                         #K
RHO_PRESS = CP.PropsSI('D', 'P', P_0, 'T', T_0, fluid)
M_0_COPV = RHO_PRESS * V_COPV
 
#FUEL TANK
V_FPROP = 85 / 1000             #L --> m^3
V_FTANK = V_FPROP / 0.9         #L
T_FTANK = 305                   #K
V_FULL = V_FTANK - V_FPROP      #L --> m^3
RHO_RP1 = 810                   #kg/m^3;


VDOT_F = FUEL_MDOT_REQ / RHO_RP1                                         #this is the constant volume change in the tank
M0_FTANK = CP.PropsSI('Dmass', 'T', T_FTANK, 'P', P_SET, fluid) * V_FULL #need to calculate the ullage mass from my intial V and P.


#LOX TANK
V_OPROP = 145 / 1000             #L --> m^3
V_OTANK = V_OPROP / 0.9           #L --> m^3
"""
Find LOX Temperature using saturation temperature at given pressure
in Cool Prop. What does saturation pressure even mean?


"""
T_OTANK = 110                   #K                                 #have to do some heat transfer stuff because nitrogen liquifies at 150 psi at 100K 
V_OULL = V_OTANK - V_OPROP      #L --> m^3
RHO_LOX = 1141                  #kg/m^3;


VDOT_LOX = LOX_MDOT_REQ / RHO_LOX                                          #this is the constant volume change in the tank
M0_OTANK = CP.PropsSI('Dmass', 'T', T_OTANK, 'P', P_SET, fluid) * V_OULL #need to calculate the ullage mass from my intial V and P.


#######
#LINES#
#######
line_OD = 1 * 0.0254          
line_ID = 1 * 0.0254


#time step (seconds)
t_step = 0.001


###########
##ORIFICE##
###########


#intial gamma for orifice sizing
cp = CP.PropsSI('Cpmass', 'T', T_0, 'P', P_0, fluid)
cv = CP.PropsSI('Cvmass', 'T', T_0, 'P', P_0, fluid)
GAMMA_0 = cp/cv


"""
########################################################################
#WARNING LOOK HERE NEXT: Can I make this assumption with Ideal Gas Law?#
########################################################################


Look at optimal_orf_mdot
"""

#maximum optimal m_dot that bang-bang handles
def optimal_orf_mdot(Vdot, T_tank):                                  #Vdot out of propellant tank, -Vdot_tank = Vdot_pressurant
    mdot_in = P_SET * Vdot / (R * T_tank) #I think this is wrong     #isothermal in the propellant tank - defined as 1.5 times                      #ideal mass flow rate that replaces the volume in the tank perfectly
    orf_mdot = (mdot_in) * 1.5
    return orf_mdot


def calc_orifice_A(max_orf_mdot, P, T, gamma, R):
    Area = (max_orf_mdot * math.sqrt(T)) / (P * math.sqrt(gamma/R) * ((gamma + 1)/2) ** (-(gamma + 1)/(2 * (gamma - 1))))
    return Area


#maximum orifice needed for intial flow to still be capable of being handled by the bang bang valve
#this is the orifice area that has the choked flow at our 1.5 x ideal mdot at the maximum upstream pressure and intial temperature  
#FOR FUELSIDE ORIFICE
"""
Does my pressure upstream pressure split at all? If we are going through two different lines at some t_step, will it be 6000 psi
or look like 3000 psi? Matters for orifice sizing
"""
F_ORF_A = calc_orifice_A(optimal_orf_mdot(VDOT_F, T_FTANK), P_0, T_0, GAMMA_0, R) * 2
LOX_ORF_A = calc_orifice_A(optimal_orf_mdot(VDOT_LOX, T_OTANK), P_0, T_0, GAMMA_0, R) * 3


#Cool Prop crahses when this I multiplied by 1.3, but didn't crash when I multiplied by 3
#what makes cool prop crash? 
#what the hell am i doing with this 1.5 optimal mass flow rate stuff? 

#calculates mass flow rate given new temperature and pressure
def calc_choked(A, P, T, gamma, R):
    mdot = (A * P)/(math.sqrt(T)) * math.sqrt(gamma/R) * ((gamma + 1)/2) ** (-(gamma + 1)/(2 * (gamma-1)))
    return mdot


############
#START HERE#
############
def blowdown():


    #INTIAL CONDITIONS OF COPV
    COPV_Pi = P_0
    COPV_Ti = T_0
    COPV_Mi = M_0_COPV


    rho_press = RHO_PRESS


    #INITIAL CONDITIONS OF FUEL TANK
    v_gas_ftank = V_FULL
    v_prop_ftank = V_FPROP
    ftank_pressure = P_SET
    F_tank_Mi = M0_FTANK

    #INITIAL CONDITIONS OF LOX TANK
    v_gas_otank = V_OULL
    v_prop_otank = V_OPROP
    otank_pressure = P_SET         #same set pressure assumption
    O_tank_Mi = M0_OTANK

    time = 0


    #i need to initialize states where we are checking whether one, the other, or both are open at the same time
    FBANG_BANG_OPEN = False
    OBANG_BANG_OPEN = False
    fuel_delay = 0
    lox_delay = 0

    fbng_bng_actuations = 0
    fdrop_pressure = 0
    fabove_pressure = 0

    obng_bng_actuations = 0
    odrop_pressure = 0
    oabove_pressure = 0
   

    #caluculate intial constant entropy based on our initial P and T
    s_constant = CP.PropsSI('S', 'P', COPV_Pi, 'T', COPV_Ti, fluid)


    #intial gamma
    gamma = GAMMA_0


    #intial mdot
    F_mdot_through_orf = optimal_orf_mdot(VDOT_F, T_FTANK)
    O_mdot_through_orf = optimal_orf_mdot(VDOT_LOX, T_FTANK)            


    #start blowdown
    while time <= BURN_DURATION:


        if FBANG_BANG_OPEN or OBANG_BANG_OPEN:
        #on first iteration, this will be same as optimal_mdot_orf since we designed it to choke at max COPV pressure
        #if something messes up check here first
            if FBANG_BANG_OPEN and OBANG_BANG_OPEN:
                F_orf_dm = F_mdot_through_orf * t_step
                O_orf_dm = O_mdot_through_orf * t_step
                total_dm = F_orf_dm + O_orf_dm

                F_tank_Mi = F_tank_Mi + F_orf_dm
                O_tank_Mi = O_tank_Mi + O_orf_dm

            elif not FBANG_BANG_OPEN and OBANG_BANG_OPEN:
                O_orf_dm = O_mdot_through_orf * t_step
                total_dm = O_orf_dm

                O_tank_Mi = O_tank_Mi + O_orf_dm

            elif FBANG_BANG_OPEN and not OBANG_BANG_OPEN:
                F_orf_dm = F_mdot_through_orf * t_step
                total_dm = F_orf_dm

                F_tank_Mi = F_tank_Mi + F_orf_dm



            #new changes in system: mass decrease in COPV, mass increase in tank
            COPV_Mi = COPV_Mi - total_dm
            rho_press = COPV_Mi / V_COPV  #calculate new density, COPV volume constant


            #Two state postulate: finding T and P based on our new density an entropy from before (s_constant)
            COPV_T_new = CP.PropsSI('T', 'Dmass', rho_press, 'S', s_constant, fluid)
            COPV_P_new = CP.PropsSI('P', 'Dmass', rho_press, 'S', s_constant, fluid)


            #update P and T
            COPV_Ti = COPV_T_new
            COPV_Pi = COPV_P_new
       
            #update gamma and mdot_through_orf with new temperature and pressure
            cpi = CP.PropsSI('Cpmass', 'T', COPV_Ti, 'P', COPV_Pi, fluid)
            cvi = CP.PropsSI('Cvmass', 'T', COPV_Ti, 'P', COPV_Pi, fluid)
            gamma = cpi/cvi


            F_mdot_through_orf = calc_choked(F_ORF_A, COPV_Pi, COPV_Ti, gamma, R)
            O_mdot_through_orf = calc_choked(LOX_ORF_A, COPV_Pi, COPV_Ti, gamma, R)
       


        #UPDATING FUEL SIDE
        v_prop_ftank = v_prop_ftank - VDOT_F * t_step
        v_gas_ftank = v_gas_ftank + VDOT_F * t_step
        f_ullage_density = F_tank_Mi / v_gas_ftank
        ftank_pressure = CP.PropsSI('P', 'Dmass', f_ullage_density, 'T', T_FTANK, fluid) #updating pressure


        #UPDATING LOX SIDE
        v_prop_otank  = v_prop_otank - VDOT_LOX * t_step
        v_gas_otank = v_gas_otank + VDOT_LOX * t_step
        o_ullage_density = O_tank_Mi / v_gas_otank
        otank_pressure = CP.PropsSI('P', 'Dmass', o_ullage_density, 'T', T_OTANK, fluid) #updating pressure

        ### DATA APPENDING ###
        time_data.append(time)
       
        fueltank_pressure_data.append(ftank_pressure / 6894.76)

        loxtank_pressure_data.append(otank_pressure / 6894.76)

        ### VALVE STATE LOGIC ####

        #two of these things could happen at the same time, need to figure out what happens then

        #if the tank pressure is below the deadband and the bang bang valve is stil closed, command open
        if ftank_pressure <= (P_SET - LOWER_DEAD) and not FBANG_BANG_OPEN:
            fuel_delay += 1
            if fuel_delay == 75:
                FBANG_BANG_OPEN = True
                fbng_bng_actuations += 1
                fdrop_pressure += 1
                fuel_delay = 0
        #if the tank pressure is above the deadband and the bang bang valve is still open, close it
        elif ftank_pressure >= (P_SET + UPPER_DEAD) and FBANG_BANG_OPEN:
            fuel_delay += 1
            if fuel_delay == 75: 
                FBANG_BANG_OPEN = False
                fbng_bng_actuations += 1
                fabove_pressure += 1
                fuel_delay == 0

        #evaluated separately - same as fuel logic
        if otank_pressure <= (P_SET - LOWER_DEAD) and not OBANG_BANG_OPEN:
            lox_delay += 1
            if lox_delay == 75: 
                OBANG_BANG_OPEN = True
                obng_bng_actuations += 1
                odrop_pressure += 1
                fuel_delay = 0

        elif otank_pressure >= (P_SET + UPPER_DEAD) and OBANG_BANG_OPEN:
            lox_delay += 1
            if lox_delay == 75:
                OBANG_BANG_OPEN = False
                obng_bng_actuations += 1
                oabove_pressure += 1
                lox_delay == 0; 
                
           
        #bang bang is closed at the start. We drop below our set pressure and command bang bang open, thats one actuation
        #bang bang valve intially release massive amounts of pressure into the system, we are way past our deadband.
        #we are above P_SET and bang bang is open. We close it, now its false. Now the correction stuff doesnt run and COPV isn't changing.

        #Nitrogen Liquification Checker

        o_phase = CP.PhaseSI('P', otank_pressure, 'T', T_OTANK, fluid)

        if o_phase in ['liquid', 'twophase', 'supercritical_liquid']:
            print("\n" + "!"*30)
            print("SIMULATION HALTED: Nitrogen Liquefaction Detected")
            print(f"Time: {time:.3f}s")
            print(f"Phase: {o_phase}")
            print(f"Pressure: {otank_pressure / 6894.76:.2f} psi")
            print(f"Temperature: {T_OTANK} K")
            print("!"*30 + "\n")
            break 
       
       #COPV Volume Checker
        if COPV_Mi <= 0 and (v_prop_ftank > 0 or v_prop_otank > 0):
            if v_prop_ftank > 0: 
                print(f"### WARNING ### COPV tank ran out of nitrogen while your fuel tank still has {v_prop_ftank} L left.")
            if v_prop_otank > 0: 
                print(f"### WARNING ### COPV tank ran out of nitrogen while your oxygen tank still has {v_prop_otank} L left.")
            break

        #Remaining Propellant Checker
        if v_prop_ftank <= 0 or v_prop_otank <= 0:
       
            if v_prop_otank <= 0:
                print(f"There is no more propellant left in the LOX tank at time t = {time:.3f}")
            else:
                print(f"There is no more propellant left in the LOX tank at time t = {time:.3f}")
            print (f"Final COPV {fluid} mass: {COPV_Mi:.3f} kg")
            print(f"Final COPV temperature: {COPV_Ti:.3f} K")
            print(f"Final COPV pressure: {(COPV_Pi / 6894.76):.3f} psi")

            print("### FUEL ###")
            print(f"Total Bang Bang Actuations: {fbng_bng_actuations}")
            print(f"Final Ullage Pressure: {ftank_pressure / 6894.76} psi")

            print("### LOX ###")
            print(f"Total Bang Bang Actuations: {obng_bng_actuations}")
            print(f"Final Ullage Pressure: {otank_pressure / 6894.76} psi")
            break


        if round(time % 1, 2) == 0:
            print(f"### CONDITIONS AT TIME {time:.3f}: ")
            print(f"COPV MASS: {COPV_Mi:.3f} kg")
            print(f"COPV Temperature: {COPV_Ti:.3f} K")
            # Note: If COPV_Pi is in Pascals, (COPV_Pi / 6894.76) for PSI
            print(f"COPV Pressure: {(COPV_Pi/6894.76):.3f} psi")


            print("### FUEL ###")
            print(f"RP1 left: {(v_prop_ftank * 1000):.3f} L")
            print(f"Bang Bang Actuations: {fbng_bng_actuations}")
            print(f"Tank Pressure: {ftank_pressure / 6894.76}")
            print(f"Tank Mass: {F_tank_Mi} kg")
            print(f"Dropped Below Set Pressure {fdrop_pressure} times")
            print(f"Shot Above Set Pressure {fabove_pressure} times")


            print("### OXIDIZER ###")
            print(f"{o_phase}")
            print(f"LOX left: {(v_prop_otank * 1000):.3f} L")
            print(f"Bang Bang Actuations: {obng_bng_actuations}")
            print(f"Tank Pressure: {otank_pressure / 6894.76}")
            print(f"Tank Mass: {O_tank_Mi} kg")
            print(f"Dropped Below Set Pressure {odrop_pressure} times")
            print(f"Shot Above Set Pressure {oabove_pressure} times")


        time += t_step



    #after loop is broken
    time_array = np.array(time_data)
    fuel_tank_pressure_array = np.array(fueltank_pressure_data)
    loxtank_pressure_array = np.array(loxtank_pressure_data)

    #fuel tank pressure plot
    plt.figure(figsize=(10,6))
    plt.plot(time_array, fuel_tank_pressure_array, color='blue', linewidth=1.5)


    #adding deadband reference lines
    plt.axhline(y=153, color='green', linestyle = '--', linewidth=1, label='Upper Deadband')
    plt.axhline(y=148, color='green', linestyle='--', linewidth=1, label='Lower Deadband')
    plt.axhline(y=150, color='black', linestyle=':', alpha=0.3)


    plt.xlim(0,42)
    plt.ylim(100,200)


    plt.xlabel('Time (seconds)')
    plt.ylabel('Pressure (psi)')
    plt.title('Pressure in fuel ullage over time')
    plt.legend(loc='upper right')
    plt.grid(True, which='both', linestyle=':', alpha=0.5)
    plt.show()


    # Oxidizer Pressure Plot
    plt.figure(figsize=(10,6))
    plt.plot(time_array, loxtank_pressure_array, color='red', linewidth=1.5, label='Pressure in oxidizer ullage over time ')

    # Adding deadband reference lines (using the same setpoints as fuel)
    plt.axhline(y=153, color='green', linestyle='--', linewidth=1, label='Upper Deadband')
    plt.axhline(y=148, color='green', linestyle='--', linewidth=1, label='Lower Deadband')
    plt.axhline(y=150, color='black', linestyle=':', alpha=0.3)

    # Axis limits - matching the fuel graph for comparison
    plt.xlim(0, 42)
    plt.ylim(100, 200)

    # Labels and Title
    plt.xlabel('Time (seconds)')
    plt.ylabel('Pressure (psi)')
    plt.title('Pressure in oxidizer ullage over time')
    plt.legend(loc='upper right')
    plt.grid(True, which='both', linestyle=':', alpha=0.5)

    plt.show()




       




#ONLY INCORPORATE LATER
       
def temp_mass_average(SET_PRESSURE, V_GAS_TANK, dm, COPV_Ti, TANK_Ti):
   
    ullage_mass = (SET_PRESSURE * V_GAS_TANK) / (R * TANK_Ti)
   
    Tf = (dm * (COPV_Ti) + ullage_mass * (TANK_Ti)) / (ullage_mass + dm)


#AND THIS WILL AFFECT OUR EFFECTIVE VOLUME OR OUR PRESSURE. I DONT HAVE CONSISTENT DENSITY, HOW SHOULD I USE TWO STATE


#want to do a mass average calculation for fuel tank temperature
# Tf = (dm(Tnew) + (ullage_mass)(Tf)) / (ullage_mass + dm)






if __name__ == "__main__":
    # This block runs when the script is executed directly
    blowdown()




#New notes: the mass flow rate out of the propellant tanks WILL be the same no matter what. We need to design around this parameter.
#this means that the change in volume will always be constant in my fuel tank, since my mass flow rate out is always constant.
#My new design is as follows:


#Bang bang valve that reacts to a pressure transducer in the tank. The mass flow rate begins and the valve is opened a fed through an orifice
#of a designed area. The CONSTANT mass flow rate out of the tank is a CONSTANT volume change. The dm into the tank will increase the pressure
#in the tank. I need to record this pressure and temperature at some time t. No collapse factor for now.
