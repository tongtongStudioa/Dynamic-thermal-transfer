from collections import Counter
from operator import index

import numpy as np

from material_class import Material


class Room:
    """
        Classe définissant une pièce composée de plusieurs murs/parois, un débit de ventilation, de charges internes et de chauffages.

        :param tab_walls: Liste des murs (type Wall) composant la pièce, doit posséder un mur avec attribut "is_floor=True";
        :param air_flow: Débit de ventilation de la pièce en kg/s;
        :param heating_flux: Données de chauffage de la pièce (dict {"power":[],"times":[]}). Puissances en W et durées de délivrances en heures;
        :param internal_loads: Todo: Not yet implemented
    """
    def __init__(self, tab_walls, air_flow, heating_flux, internal_loads):
        self.tab_walls = tab_walls
        self.air_flow = air_flow
        self.heating_flux = heating_flux
        self.internal_loads = internal_loads
        self.ambiant_air = Material("ambiant_air", Cp=1005, p=1.25, k=0.02)
        self.H = self.air_flow * self.ambiant_air.Cp
        self.U = sum([wall.U * wall.S for wall in self.tab_walls])
        self.D = self.H + self.U

    def get_room_volume(self):  # todo : ajouter la possibilité de faire des pièce autre que cubique
        return list(filter(lambda wall: wall.is_floor, self.tab_walls))[0].S * self.tab_walls[0].h

    def calculate_next_T_int(self, T_int_prev, T_ext, n, dt, debug=False):
        """Fonction qui calcul la témpérature ambiante de la pièce en °C. """
        heat_f = self.get_heating_flux(n * dt)  # W
        loss_vent_f = self.air_flow * self.ambiant_air.Cp * (T_int_prev - T_ext)  # W
        cond_f = self.calculate_total_cond_flux(T_int_prev, n)
        dTdt = (heat_f - loss_vent_f - cond_f) / (self.ambiant_air.p * self.ambiant_air.Cp * self.get_room_volume())
        if debug:
            print(f"charges internes : {heat_f} W")
            print(f"flux ventilation : {loss_vent_f:.2f} W")
            print(f"flux conduction : {cond_f:.2f} W")
            print(f"stockage = {self.ambiant_air.p * self.ambiant_air.Cp * self.get_room_volume()}")
            print(f"dTdt = {dTdt}")
            print(f"T[{n}] = {T_int_prev:.2f} + {dTdt} * {dt} = {(T_int_prev + dTdt * dt):.2f}°C")
        return T_int_prev + dTdt * dt  # °C

    def get_heating_flux(self, t):  # TODO: modifier la fonction pour prendre en compte plus de scénario de puissance
        hour = (t / 3600) % 24
        if 8 <= hour < 16:
            return 160
        else:
            return 100

    def calculate_total_cond_flux(self, T_int_prev, n):
        """
            Calcul du flux de conduction dans les murs de la pièce en prenant en compte l'évolution de température au sein des murs (inertie) calculé précédemment.
        """
        cond_f = 0.
        #print()
        #print(n)
        for i,wall in enumerate(self.tab_walls):
            T_wall = wall.T_history[n-1, 1]
            cond_f += (T_int_prev - T_wall) / (
                    wall.material_int.R + wall.tab_wall_composition[0].dx / 2 / wall.tab_wall_composition[
                0].k) * wall.S
            #print(f"T_int_prev - T_wall = {T_int_prev - T_wall}°C")
            #print(f"U = {1/(wall.material_int.R + wall.tab_wall_composition[0].dx / 2 / wall.tab_wall_composition[0].k) * wall.S} W/°C")
            #print(f"con_f{i} = {(T_int_prev - T_wall) / (wall.material_int.R + wall.tab_wall_composition[0].dx / 2 / wall.tab_wall_composition[0].k) * wall.S}")
        #print(f"cond_f_tot = {cond_f}")
        return cond_f

    def verification_calculation(self, T_ext, powers_entry): #todo: update to take in account T_ext not constant value (find min and max for more interval temp precision)
        """
            Calcul de vérification qui affiche la température à l'état stable.
            :param T_ext: Température extérieure en °C (fixe)
            :param powers_entry: Dictionnaire avec valeur des puissances en W et durées de délivrance en heures
        """
        print("\nVérification du calcul en régime permanent pour la pièce :")
        puissance_equ = np.sum([power * powers_entry["times"][i] for i,power in enumerate(powers_entry["power"])]) / 24  # W
        print(f"Puissance eq = {puissance_equ} W")
        T_int_theoretical = puissance_equ / self.D + T_ext
        T_int_theoretical_max = np.max(powers_entry["power"]) / self.D + T_ext
        T_int_theoretical_min = np.min(powers_entry["power"]) / self.D + T_ext
        print(f"T int (régime permanent, min et max selon puissance) : {T_int_theoretical_min:.2f}°C - {T_int_theoretical_max:.2f}°C")
        print(f"T int (régime permanent, moyenne pondéré des puissances) = {T_int_theoretical:.3f} °C")
        return (T_int_theoretical_min, T_int_theoretical, T_int_theoretical_max)

    def get_different_wall(self):
        prev_wall = None
        list_different_walls = [[],Counter()]
        for i,wall in enumerate(self.tab_walls):
            list_different_walls[1][wall] += 1
            if prev_wall is not None:
                if wall != prev_wall:
                    list_different_walls[0].append(wall)
            else : list_different_walls[0].append(wall)
            prev_wall = wall
        return list_different_walls

    def __str__(self):
        string = "Propriétés de la pièce :\n"
        string += f"--> D = H({self.H/self.D * 100:.2f}%) + U({self.U/self.D*100:.2f}%) = {self.D:.2f} W/°C; V = {self.get_room_volume()} m3; Stot = {self.get_S_total()} m2"
        different_walls = self.get_different_wall()
        for i,wall in enumerate(different_walls[0]):
            string += f"\nMur {i+1} : (x{different_walls[1][wall]})\n{str(wall)}\n"
        return string

    def get_S_total(self):
        return sum([wall.S for wall in self.tab_walls])