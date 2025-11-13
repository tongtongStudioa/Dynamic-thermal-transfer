import numpy as np
from simulation_house_temp_class import SimulationRoomTemp
from room_class import Room
from material_class import Material
from wall_class import Wall

# Données du problème
h_ext = 20
h_int = 6
air_flow = 10 / 3600
powers_entry = {"power":[160, 100], "times":[8, 16]} # W et h  Nombre de watt pendant un nombre d'heures

adobe = Material("adobe", e = 0.125,k = 1.5,Cp = 900,p = 1500, n_layer = 4)
isolant = Material("isolant", e = 0.125, k = 0.05, Cp = 1200, p = 90, n_layer = 3)
isolant_sol = Material("isolant sol", e = 0.125*3, k = 0.05, Cp = 1200, p = 90, n_layer = 3)

# Parois avec leurs propriétés thermiques (exemple: adobe, isolant)
wall1 = Wall([isolant,adobe],3,3,h_int,h_ext)
floor = Wall([adobe, isolant_sol],3,3,h_int,h_ext,is_floor=True)

walls = [wall1, wall1, wall1, wall1, wall1, floor]

# Discretisation temporelle
dt = 60   # pas de temps (s)
t_max = 60 * 60 * 24 * 5 # Durée de la simulation (s)

# Conditions initiales et limites
T_int_init = 10  # °C
T_ext_init = 10   # °C

room = Room(walls,air_flow,powers_entry, [])
print(room)
simulation = SimulationRoomTemp(room, dt, t_max, T_int_init, T_ext_init)

temp_steady_condition = simulation.solve_explicit()
ref = simulation.room.verification_calculation(T_ext_init, powers_entry)
simulation.calculate_erreur(temp_steady_condition,ref)
simulation.plot_temp_evolution("jours")
