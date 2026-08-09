import numpy as np
from .Material import Material


class Ball():
    """Ball object class
    """
    def __init__(self, material: Material, D: float):
        """Initialization of the Ball object

        Args:
            material (Material): Ball material
            D (float): Ball diameter in meters
        """
        self.Mat = material
        self.D = D
    
    def mass(self):
        """To calculate the ball's mass

        Returns:
            float: Ball's mass
        """
        return self.Mat.Rho * np.pi * (self.D**3)/6

