from .Material import Material


class Shaft():
    def __init__(self, d: float, tolmin: float, tolmax: float, material: Material):
        self.d = d
        self.tolmin = tolmin
        self.tolmax = tolmax
        self.Mat = material
        