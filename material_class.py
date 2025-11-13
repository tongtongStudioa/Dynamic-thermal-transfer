import numpy as np

class Material:
    def __init__(self, name, Cp, p, k = None, e = 0, n_layer=0, R= None):
        """
        Classe définissant un matériau composant une paroi.
        
        Paramètres:
        e : epaisseur de la paroi (m)
        k : Conductivité thermique (W/K/m)
        Cp : Capacité thermique (J/K/kg)
        p : masse volumique (kg/m3)
        nx : nombre de points de discrétisation spatiale pour le matériau

        """
        self.name = name
        self.e = e
        self.k = k
        self.Cp = Cp
        self.p = p
        self.R = self.get_R(R)
        
        # Grille spatiale à l'intérieur du matériau
        self.dx = e
        if n_layer > 1:
            self.dx = e / (n_layer) 
        self.wall_cutting = np.linspace(0, e, n_layer+1)
        self.x = self.create_nodes(self.wall_cutting,self.dx) # Création d'un tableau
    
    def __str__(self):
        string = f"{self.name} : \n"
        string += f"e = {self.e} m; "
        if self.R is None:
            string += f"k = {self.k} W/m/K;"
        else :
            string += f"R = {self.R} m².K/W;"
        string += f"Cp = {self.Cp} J/K/kg; p = {self.p} kg/m3"
        return string
    
    def create_nodes(self, lines, dx):
        nodes=np.array([])
        for i in range(len(lines)-1):
            #print(lines[i])
            nodes = np.append(nodes,lines[i] + dx/2)
        return nodes
        
    def get_R(self,R):
        if R is not None and R != 0:
                return R
        elif self.k is None:
            print("Set k or R (different from 0) !")
        return self.e/self.k
    
    def get_U(self):
        return 1/self.R
    
    def get_alpha(self):
        return self.k / self.p / self.Cp