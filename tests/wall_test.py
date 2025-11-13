from material_class import Material
from wall_class import Wall

def test_should_return_correct_U():
    material1 = Material("material1", 900, 2500,R=1.2, e = 0.15)
    wall = Wall([material1], 2,2)
    u = 1/ material1.R
    assert wall.get_U_wall() == u

