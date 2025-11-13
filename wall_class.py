import numpy as np

from material_class import Material
import matplotlib.pyplot as plt


class Wall:
    """
    Classe définissant un mur d'une pièce.

    Paramètres :
    :param tab_wall_composition: Tableaux de matériaux (Material class) composant le mur;
    :param h: hauteur du mur en m;
    :param l: largeur du mur en m;
    :param h_int: coef global d'échange thermique intérieur du mur en W/m2/K;
    :param h_ext: coef global d'échange thermique extérieur du mur en W/m2/K
    """

    def __init__(self, tab_wall_composition, h, l, h_int= 6, h_ext = 20, is_floor = False):
        self.dt = None
        self.T_history = None
        self.tab_wall_composition = tab_wall_composition
        self.h = h
        self.l = l
        self.S = h * l
        self.material_int = Material("air layer start", Cp=1005, p=1.25, R=1 / h_int)
        self.is_floor = is_floor
        if is_floor:
            self.material_ext = Material("ground layer end", Cp = 900,p = 1700, R= 1.1)
        else :
            self.material_ext = Material("air layer end", Cp=1005, p=1.25, R=1 / h_ext)

        self.U = self.get_U_wall()
        self.R = 1/self.U
        self.e = sum([wall_layer.e for wall_layer in tab_wall_composition])
        self.p = np.sum([wall_layer.p * wall_layer.e for wall_layer in tab_wall_composition]) / self.e
        self.Cp = np.sum([wall_layer.Cp * wall_layer.p * wall_layer.e for wall_layer in tab_wall_composition]) / np.sum(
            [wall_layer.e * wall_layer.p for wall_layer in tab_wall_composition])

        # Discretisation spatiale + propriétés de chaque couche (Cp, k, p, ...)
        self.x = np.array([-0.01])
        #self.x = np.concatenate((self.x, tab_wall_composition[0].x))
        position_shift = 0
        self.nodes_informations = np.array([self.material_int])
        for i in range(len(tab_wall_composition)):
            wall_layer_spatial_shift = np.array(
                self.tab_wall_composition[i].x) + position_shift  # Ajouter l'épaisseur de la paroi totale précédente
            self.x = np.concatenate((self.x, wall_layer_spatial_shift))
            for j in range(len(wall_layer_spatial_shift)):
                self.nodes_informations = np.concatenate((self.nodes_informations, np.array([tab_wall_composition[i]])))
            position_shift += tab_wall_composition[i-1].e
        self.x = np.concatenate((self.x, np.array([self.e+0.01]))) # noeud sur la paroi extérieur et dans l'air extérieur
        self.nodes_informations = np.concatenate((self.nodes_informations, np.array([self.material_ext])))
        self.nx = len(self.x)


    def get_U_wall(self):
        R_eq = sum([wall_layer.R for wall_layer in self.tab_wall_composition])
        R_eq += self.material_int.R + self.material_ext.R
        if R_eq != 0:
            return 1 / R_eq
        else:
            return "Problem"


    def init_temp_history(self, nt,dt, T_init, T_ext):
        self.T_history = np.zeros((nt, self.nx))
        self.T_history[0, :] = np.ones(len(self.x)) * T_init  # Tableau avec T_initial à chaque noeud
        self.T_history[:, -1] = T_ext
        self.dt = dt

    def update_T_ext(self, T_ext, n):
        self.T_history[n-1,-1] = T_ext

    def calculate_int_nodes_temp(self, T_int, T_ext, n):
        """
        Cette fonction calcul la température aux nœuds, précédemment définit, dans le mur pour un pas de temps.
        Attention : définir avant le tableau d'historique des températures !

        :param T_int: Température intérieure ambiante en °C
        :param T_ext: Température extérieure en °C
        :param n: Pas de temps actuel (Int)

        """
        self.T_history[n-1,-1] = T_ext
        self.T_history[n, 0] = T_int  # Température ambiante changeante en fonction de la puissance injectée dans la pièce
        # et de la température extérieure

        # Points intérieurs des murs
        for i in range(1, self.nx-1):
            #todo: update this method and separate task, create tests
            # print(f"Current material : {materials[i].name} - noeud N°{i}")
            # print(f"R_prev {materials[i-1].name} = {R[i-1]} R - {materials[i].name}  ={R[i]} R")
            R_f_ent = self.get_equivalent_R_node(self.nodes_informations[i - 1], self.nodes_informations[i])
            flux_entrant = (self.T_history[n - 1, i - 1] - self.T_history[n - 1, i]) / R_f_ent
            # if i == 1:
            # print(f"T_history[{n - 1},{i-1}] = {T_history[n-1,i-1]}°C")
            # print(f"Flux_in : {flux_entrant} W")
            # print(f"R_next {materials[i].name} = {R[i]} R - {materials[i+1].name}  ={R[i+1]} R")
            R_f_sort = self.get_equivalent_R_node(self.nodes_informations[i], self.nodes_informations[i + 1])
            flux_sortant = (self.T_history[n - 1, i] - self.T_history[n - 1, i + 1]) / R_f_sort
            # print(f"Flux_out : {flux_sortant} W")
            # Hypothèse propriétés non changeantes avec le temps (et la température)
            stockage = self.nodes_informations[i].Cp * self.nodes_informations[i].p * self.nodes_informations[i].dx
            #print(f"Stockage paroi {i}({self.nodes_informations[i].name}) : {stockage} J/m3/°C")
            # Mise à jour de l'historique avec les nouvelles valeurs
            self.T_history[n, i] = 1 / stockage * (flux_entrant - flux_sortant) * self.dt + self.T_history[n - 1, i]
            # if (i == 1):
            #print(f"T_history[{n},{i}] = {T_history[n,i]}°C")
            # print()
        #print(f"T_history[{n},:] = {self.T_history[n, :]}")

    def get_equivalent_R_node(self, material_i, material_i1):
        R_i = material_i.R
        if material_i.dx is not None and material_i.k is not None:
            R_i = material_i.dx / material_i.k / 2
        R_i1 = material_i1.R
        if material_i1.dx is not None and material_i1.k is not None:
            R_i1 = material_i1.dx / material_i1.k / 2
        return  R_i + R_i1

    def solve_explicit(self,t_max,dt, T_int_init, T_ext):
        nt = int(t_max/dt)
        self.init_temp_history(nt,dt, T_int_init,T_ext)
        for n in range(1,nt):
            self.calculate_int_nodes_temp(T_int_init,T_ext,n)
        #todo: change this sub lines in separate method or in init method
        tab_nt = np.linspace(0, t_max, nt)  # Création d'un tableau
        self.plot_temp_wall_evolution(nt,tab_nt,6,20)


    def __str__(self):
        string = "Composition du mur :\n"
        for wall_layer in self.tab_wall_composition:
            string += f"* Nom de la couche : {wall_layer.name}; e= {wall_layer.e * 100} cm; Cp = {wall_layer.Cp} J/kg/K; p = {wall_layer.p} kg/m3; k = {wall_layer.k} W/m2/K; R= {wall_layer.R:.4f} m2.K/W\n"
        string += f"==> R= {self.R:.1f} m2.K/W; U= {self.get_U_wall():.1f} W/m2/K; Cp= {self.Cp:.1f} J/kg/K; e= {self.e * 100} cm; p= {self.p:.1f} kg/m3"
        string += "\nAbscisse des noeuds : " + str(self.x)
        string += "\n Informations des matières aux noeuds : " + str([info.name for info in self.nodes_informations])
        return string

    def plot_temp_wall_evolution(self, nt, tab_nt, h_int, h_ext, times_to_plot=None):
        """Visualisation de l'évolution de la température dans le mur à plusieurs temps dans un graphique"""
        if times_to_plot is None:
            times_to_plot = [0.1, 0.25, 0.5, 0.75, 1.0]

        plt.figure(figsize=(12, 8))

        # Conversion des temps en indices
        time_indices = [int(t * nt) for t in times_to_plot]
        time_indices = [min(idx, nt - 1) for idx in time_indices]

        for idx in time_indices:
            time = tab_nt[idx]
            plt.plot(self.x * 100, self.T_history[idx, :],
                     label=f't = {time / 60 / 60:.2f} h', linewidth=2)
        shift = 0
        plt.axvline(0)
        # Affiche les séparations entre les matériaux
        for i in range(0, len(self.tab_wall_composition)):
            plt.axvline((self.tab_wall_composition[i].e + shift) * 100)
            shift += self.tab_wall_composition[i].e

        # Affiche la séparation entre les nœuds
        for i in range(1,len(self.x)-1):
            plt.plot((self.x[i]) * 100, np.mean(self.T_history[-1, :]) + 3, "r+")
            x_label = self.x[i] - self.nodes_informations[i].dx / 2
            plt.axvline(x_label * 100, linestyle="-.", alpha=0.3)

        plt.xlabel('Position (cm)')
        plt.ylabel('Température (°C)')
        plt.title(
            f'Évolution de la température dans la paroi au cours du temps (nx = {self.nx}, dt = {self.dt}s, h_ext = {h_ext} W/m²/K, h_int = {h_int} W/m²/K)')
        plt.legend()
        plt.grid(True, alpha=0.3)
        plt.show()