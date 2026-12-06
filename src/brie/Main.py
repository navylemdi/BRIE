
import sys
from pathlib import Path
sys.path.append(str(Path(__file__).parent.parent.parent))
import numpy as np
import matplotlib.pyplot as plt
from core import *#.Material import Material
# from core.Ball import Ball
# from core.Raceway import Raceway
# from core.Bearing import Bearing
# from core.Load import BearingLoads
from mechanics import *
from visualization import *
from io.loaders import *
# from mechanics.Displacement_solver import disp_solve_static, Stiffness
# from visualization.Display import Display
# from src.brie.io.loaders import Bearing_loader

if __name__ == "__main__":
    # Ceramic = Material('Steel')
    # AMS5898 = Material('Steel')
    # ball = Ball(Ceramic, 6.35/1000)
    # inner_raceway = Raceway(AMS5898, 'Inner', 3.397/1000, 25/1000, d_fit=20/1000, b=12/1000, ds=27.96/1000)
    # outer_raceway = Raceway(AMS5898, 'Outer', 3.429/1000, 38/1000, d_fit=42/1000, b=12/1000, ds=34.97/1000)
    # bearing = Bearing(outer_raceway, inner_raceway, ball, Z=10)
    loads = BearingLoads(0, 100, 0)
    bearing=Bearing_loader.create_bearing("default")
    Display().Display(bearing)



    print('Alpha0:', np.degrees(bearing.alpha0), '°')
    print('A:', bearing.A*1000,'mm')
    print('Pd:', bearing._Pd*1_000_000,'µm')
    print('Pe:', bearing._Pe*1_000_000,'µm')
    print('Theta:', np.degrees(bearing._Theta),'°')

    print('Pd/A:', bearing._Pd/bearing.A)
    print('Pe/A:', bearing._Pe/bearing.A)
    print('Theta/A:', bearing._Theta/bearing.A)

    print('Kn:', Stiffness(bearing, bearing.alpha0).K_n, 'N/m1.5;', Stiffness(bearing, bearing.alpha0).K_n*1000**-1.5, 'N/mm1.5')
    print('Ke:', Stiffness(bearing, bearing.alpha0).K_e)
    print('Ki:', Stiffness(bearing, bearing.alpha0).K_i)

    disp=disp_solve_static(bearing, loads).solve()

    # print('Force maximale:', np.round(bearing.Q_max(disp[0], disp[1], disp[2]),2), 'N' )
    # print('Déplacement max outer:', np.round(bearing.deltaE(bearing.Q_max(disp[0], disp[1], disp[2]))*1000000,2), 'µm' )
    # print('Déplacement max inner:', np.round(bearing.deltaI(bearing.Q_max(disp[0], disp[1], disp[2]))*1000000,2), 'µm' )

    # display = Display()
    # display.Display_ball_load(bearing, disp)
    # display.Display_ball_pressure(bearing, disp)
    # display.Display_ball_angle(bearing, disp)
    # display.Display_contact_deformation(bearing, disp)
    plt.show()