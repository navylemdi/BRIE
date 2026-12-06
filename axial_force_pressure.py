from src.brie import *
# from src.brie.core.Bearing import Bearing
# from src.brie.core.Load import BearingLoads

loads = BearingLoads(100, 0, 0)
bearing = Bearing_loader.create_bearing("default")
displacement = disp_solve_axial(bearing, loads).res
# ball_force = Bearing.Q(bearing, displacement, 0, 0, 0, Stiffness(bearing, bearing.alpha0).K_n)