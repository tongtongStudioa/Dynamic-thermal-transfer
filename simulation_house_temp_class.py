# -*- coding: utf-8 -*-
"""
Created on Thu Oct  9 12:15:03 2025

@author: vaissada
"""

import numpy as np
from room_class import Room
import matplotlib.pyplot as plt 


class SimulationRoomTemp():
    """
    Une classe pour simuler l'évolution de la température à l'intérieur d'une pièce en fonction de :
        * de la ventilation (débit d'air massique)
        * de la composition des parois (k, Cp, rho)
        
        Limites : 
            Pas de prise en compte du rayonnement

        :param room: Pièce simulée de type Room;
        :param dt: Pas de temps en s;
        :param t_max: Durée de simulation en s;
        :param T_int_init: Température initiale en °C;
        :param T_ext_init: Température extérieure initiale en °C;
        :param T_ext_is_constant: Booléen notifiant la variation de la température extérieure (sinusoïde)
    """
            
    def __init__(self, room, dt = 60, t_max = 3 * 24 * 3600, T_int_init = 5, T_ext_init = 10, T_ext_is_constant = True):
        self.T_ext_is_constant = T_ext_is_constant
        self.T_ext_init = T_ext_init
        self.room: Room = room
        self.T_int_init = T_int_init # Température initiale en °C
        self.dt = dt # pas de temps en secondes
        self.nt = int(t_max / dt)
        self.t_max = t_max
        self.T_int = np.ones(self.nt) * T_int_init # Tableau de température
        self.time = np.arange(0, t_max, dt) # Tableau des durées
        
    def calculate_T_ext(self,t): #°C
        if self.T_ext_is_constant:
            return 10
        else:
            return 10 - 10 * np.sin(2 * np.pi * t / (24 * 3600)) # variation sinusoïdale 0→20°C

    def solve_explicit(self, debug = False):
        """
            Cette fonction lance la résolution de manière explicite.

            :param debug: Booléen pour le débugage
            :return: Float, Valeur moyenne en condition stable
        """
        print("Résolution par schéma explicite...")
        total_nx = sum([wall.nx for wall in self.room.tab_walls])
        print(f"Nombre de calculs : {self.nt * total_nx}")

        for wall in self.room.tab_walls:
            wall.init_temp_history(self.nt, self.dt, self.T_int_init, self.T_ext_init)

        for n in range(1, self.nt):

            # Prise en compte des conditions limites
            T_ext = self.calculate_T_ext(self.time[n])

            # Calculer la valeur de T intérieur (bilan énergie dans une pièce)
            self.T_int[n] = self.room.calculate_next_T_int(self.T_int[n-1],T_ext, n,self.dt,debug)

            for wall in self.room.tab_walls:
                wall.calculate_int_nodes_temp(self.T_int[n], T_ext, n)
        print(f"\nT_final (paroi 1) = {self.room.tab_walls[0].T_history[-1,:]}")
        print(
            f"Température finale expérimentale (au bout de 60% de {self.t_max/3600}h)- Min: {np.min(self.T_int[int(self.t_max / self.dt * 0.6):]):.2f}°C, Max: {np.max(self.T_int):.2f}°C")
        print(f"Température exp ambiante moyenne finale (75% t_max): {np.mean(self.T_int[int(self.nt * 0.75):]):.2f}°C")
        return np.mean(self.T_int[int(self.nt * 0.75):])

    def calculate_erreur(self, temp_steady_state, temp_ref):
        relative_error = (temp_steady_state - temp_ref[1])/temp_ref[1]
        print(f"\nErreur relative = {relative_error*100:.2f} %")
        is_in_interval = temp_steady_state < temp_ref[2] and temp_steady_state > temp_ref[0]
        print(f"La valeur expérimentale est elle comprise dans l'intervalle {temp_ref[0]:.2f}°C - {temp_ref[2]:.2f}°C ? {is_in_interval}")
        if is_in_interval and relative_error < 0.2:
            print("Voila une belle modélisation physique d'évolution de la température ! ")
        else:
            print("Problème de modélisation... les calculs sont à revoir !")
    def plot_temp_evolution(self,x_label="hours"):
        """
            Affiche un graphique représentant l'évolution de la température intérieure et extérieure dans le temps.

            :param x_label: Label des abscisses
        """
        print("Affichage du graph...")
        plt.figure(figsize=(10,5))
        time_divider = 3600
        if x_label == "hours":
            plt.xlabel("Temps [h]")
        else:
            plt.xlabel("Temps [jours]")
            time_divider = 3600 * 24
        plt.plot(self.time / time_divider,self.T_int, label="Température intérieure", linewidth=2)
        plt.plot(self.time / time_divider, [self.calculate_T_ext(t) for t in self.time], '--', label="Température extérieure", alpha=0.7)
        plt.ylabel("Température [°C]")
        plt.title(f"Évolution de la température intérieure sur {self.t_max / 3600:.0f} h")
        plt.legend()
        plt.grid(True)
        plt.tight_layout()
        plt.show()
