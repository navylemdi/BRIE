from scipy.optimize import fsolve, root, brentq
import numpy as np
from Bearing import Bearing
from Load import BearingLoads
from scipy import integrate

class Stiffness():
    def __init__(self, bearing: Bearing, alpha:float):
        self.bearing = bearing
        self.alpha = alpha
        self._gamma = self.gamma(self.alpha)
        self._Rx_i = self.Rx(self.bearing.inner, self.alpha)
        self._Rx_e = self.Rx(self.bearing.outer, self.alpha)
        self._Ry_i = self.Ry(self.bearing.inner)
        self._Ry_e = self.Ry(self.bearing.outer)
        self._R_i = 1/self.inverse_R(self._Rx_i, self._Ry_i)
        self._R_e = 1/self.inverse_R(self._Rx_e, self._Ry_e)
        self._GAMMA_i = self.GAMMA(self._Rx_i, self._Ry_i)
        self._GAMMA_e = self.GAMMA(self._Rx_e, self._Ry_e)
        self._kappa_i = self.solve_kappa(self._GAMMA_i)
        self._kappa_e = self.solve_kappa(self._GAMMA_e)
        self.K_i = self.K(self._kappa_i, self._R_i)
        self.K_e = self.K(self._kappa_e, self._R_e)
        self.K_n = self.Kn()

    def gamma(self, alpha):
        return self.bearing.ball.D * np.cos(alpha)/self.bearing._dm
    
    def Rx(self, part, alpha):
        #Verified
        if part.type =='Inner':
            Rx = (1-self.gamma(alpha)) * self.bearing.ball.D/2
        elif part.type == 'Outer':
            Rx = (1+self.gamma(alpha)) * self.bearing.ball.D/2
        return Rx
    
    def Ry(self, part):
        #Verified
        if part.type =='Inner':
            Ry = self.bearing.fi*self.bearing.ball.D/(2*self.bearing.fi -1)
        elif part.type == 'Outer':
            Ry = self.bearing.fo*self.bearing.ball.D/(2*self.bearing.fo -1)
        return Ry
    
    def GAMMA(self, Rx, Ry):
        """Curvature difference computation
        Verified

        Args:
            Rx (float): X curvature radius (shaft axis)
            Ry (float): Y curvature radius (ball rolling direction)

        Returns:
            float: Major gamma function ie curvature difference
        """
        return (1/self.inverse_R(Rx, Ry)) * ( 1/Rx - 1/Ry)
    
    def inverse_R(self, Rx, Ry):
        #Verified
        return 1/Rx + 1/Ry
    
    def F(self, k):
        
        """F(k) function. Elliptic integral of first kind
        Verified

        Args:
            k (float): Ellipse elongation

        Returns:
            float: F(k)
        """
        integrand = lambda t: 1/(np.sqrt(1-(1-1/k**2)*np.sin(t)**2))
        res, abs = integrate.quad(integrand, 0, np.pi/2, limit=200)
        return res

    def S(self, k):
        """S(k) function. Elliptic integral of first kind
        Verified

        Args:
            k (float): Ellipse elongation

        Returns:
            float: S(k)
        """
        integrand = lambda t: np.sqrt(1 - (1 - (1/k)**2)*np.sin(t)**2)
        res, abs = integrate.quad(integrand, 0, np.pi/2, limit=200)
        return res
    
    def H1(self, k, GAMMA):
        """Function to solve for k 
        Verified
        Args:
            k (float): Ellipse elongation
            GAMMA (float): Curvature difference [1/m]

        Returns:
            float: Gap with zero
        """         
        return 1 - 2/(float(k[0])**2-1) * ((self.F(float(k[0]))/self.S(float(k[0])))-1) - GAMMA
    
    def solve_kappa(self, GAMMA):
        """Résout H1(k, GAMMA) = 0 pour k avec fsolve.
        Verified
        """
        try:
            res, infodict, ier, mesg = fsolve(
                self.H1,
                x0=2,  # Valeur initiale
                args=(GAMMA,),
                full_output=True)
            if ier == 1:  # Succès
                # print(f"Solution pour k: {res[0]}")
                return res[0]
            else:
                print(f"fsolve pour le calcul de kappa n'a pas convergé: {mesg}")
                return None
        except Exception as e:
            print(f"Erreur lors de la résolution: {e}")
            return None
        
    def equiv_E(self, part1, part2):
        """Equivalent modulus of elasticity
        Verified
        Args:
            part1 (Ball or Raceway): First part
            part2 (Ball or Raceway): Second part

        Returns:
            float: Equivalent modulus of elasticity [MPa]
        """
        return 2/( (1-part1.Mat.Nu**2)/part1.Mat.E + (1-part2.Mat.Nu**2)/part2.Mat.E)
    
    def K(self, kappa, R):
        return np.pi/3 * kappa * self.equiv_E(self.bearing.ball, self.bearing.outer) * np.sqrt(2*self.S(kappa) * R / self.F(kappa)**3)

    def Kn(self):
        """Computation of Kn, the ball stiffness

        Returns:
            float: Ball stiffness [N / m^(3/2)]
        """
        # print('GAMMAi', GAMMAi)
        # print('GAMMAe', GAMMAe)
        # print('Exact Ki', Ki)
        # print('Exact Ke', Ke)
        Kn = (1/(self.K_i**(2/3)) + 1/(self.K_e**(2/3)))**(-3/2)
        return Kn

class disp_solve_radial():
    def __init__(self, bearing: Bearing, loads:BearingLoads):
        self.__bearing = bearing
        self.__loads = loads
        self.__Kn = Stiffness(self.__bearing, self.__bearing.alpha0).K_n
        self.res = self.solve_radial(self.__loads.Fr, self.__bearing.Z, self.__Kn, self.__bearing._Pd)

    def delta_psi(self, deltar, psi, Pd):
        return deltar*np.cos(psi) - 0.5 * Pd

    def Qmax(self, Kn, deltar, Pd):
        return Kn*(deltar - 0.5*Pd)**1.5

    def Qmax_approx(self, Fr, Z, alpha):
        return 5*Fr/(Z*np.cos(alpha))

    def Qpsi(self, Kn, deltar, Pd, epsilon, psi):
        return self.Qmax(Kn, deltar, Pd) * (1-1/2/epsilon * (1- np.cos(psi)))**1.5

    def Jr(self, epsilon):
        #Verified
        if np.abs(epsilon)>1:
            psil=np.pi
        else:
            psil = np.arccos(1-2*epsilon)
        integrand = lambda p: 1/(2*np.pi) * (1-1/(2*epsilon)*(1-np.cos(p)))**1.5 * np.cos(p)
        result, abserr = integrate.quad(integrand, -psil , psil, limit=200)
        return result

    def psil(self, Pd, deltar):
        #Verified
        return np.arccos(Pd/(2*deltar))

    def eps(self, Pd, deltar):
        #Verified
        return 0.5 * (1-Pd/(2*deltar))

    def func(self, deltar, Fr, Z, Kn, Pd):
        deltar=deltar[0]
        epsilon = self.eps(Pd, deltar)
        return Fr-Z*Kn*(deltar-0.5*Pd)**1.5 * self.Jr(epsilon)#Fr - Z*Kn*(deltar-0.5*Pd)**1.5 * Jr(epsilon)

    def eps_prim(self, Deltar, Pd):
        return Pd/(4*Deltar**2)

    def Jrprime(self, Deltar, Pd):
        epsilon = self.eps(Deltar, Pd)
        if np.abs(epsilon)>1:
            psil=np.pi
        else:
            psil = np.arccos(1-2*epsilon)
        integrand = lambda p: self.eps_prim(Deltar, Pd)*1/(2*np.pi) * 1.5 * (1-1/(2*epsilon)*(1-np.cos(p)))**0.5 *(1-np.cos(p))/(2*epsilon**2) * np.cos(p)
        result, abserr = integrate.quad(integrand, -psil , psil, limit=200)
        print(result)
        return result

    def funcprim(self, Deltar, Fr, Z, Kn , Pd):
        epsilon = self.eps(Pd, Deltar)
        return -Z*Kn*1.5*(Deltar-Pd/2)**0.5*self.Jr(epsilon) - Z*Kn*(Deltar-Pd/2)**1.5 * self.Jrprime(Deltar, Pd)

    def solve_radial(self, Fr, Z, Kn, Pd):
        x0 = Pd
        res, infodict, ier, mesg = fsolve(self.func, x0, args=(Fr, Z, Kn, Pd), full_output=True)
        # print('x0', x0)
        # print('f(res)', func(res[0], Fr, Z, Kn, Pd))
        # print('result', res)
        # print('result mm', res[0] * self.A *1000, res[1] * self.A*1000, np.degrees(res[2] * self.A))
        # print(mesg)
        # print(infodict)
        if ier == 1: 
            return res[0]
        else:
            raise Exception("\n No solution has been found")

class disp_solve_axial():
    def __init__(self, bearing: Bearing, loads:BearingLoads):
        self.__bearing = bearing
        self.__loads = loads
        self.axial_disp = self.deltaa3()
        self.Kn = Stiffness(bearing, self.alpha).K_n
    
    def func(self, alpha, bearing, loads):
        alpha0= bearing.alpha0
        Kn = Stiffness(bearing, alpha0).K_n
        Fa=loads.Fa
        Z = bearing.Z
        B=bearing.B
        D=bearing.ball.D

        # print('alpha=',np.degrees(alpha))
        # print('alpha0=',np.degrees(alpha0))
        return Fa/(Z*Kn*(B*D)**1.5) - np.sin(alpha)*(np.cos(alpha0)/np.cos(alpha) - 1)**1.5
    
    def deltaa(self):
        compteur=0
        alpha_old=self.__bearing.alpha0
        K_n = Stiffness(self.__bearing, alpha_old).K_n
        residus=10
        while compteur<100:
            res_alpha = fsolve(self.func, alpha_old, args=(self.__bearing.alpha0, self.__loads.Fa, self.__bearing.Z, K_n, self.__bearing.B, self.__bearing.ball.D))
            alpha = res_alpha[0]
            K_n = Stiffness(self.__bearing, alpha).K_n
            residus=alpha-alpha_old
            compteur+=1
            alpha_old = alpha
            if np.abs(residus)<1e-6:
                return self.__bearing.B*self.__bearing.ball.D*np.sin(alpha-self.__bearing.alpha0)/np.cos(alpha)
        return None
    
    def deltaa2(self):
        x0 = self.__bearing.alpha0
        res, infodict, ier, mesg  = fsolve(self.func, x0, args=(self.__bearing, self.__loads), full_output=True)
        self.alpha = res
        if ier ==1:
            print(mesg)
            return self.__bearing.B*self.__bearing.ball.D*np.sin(self.alpha-self.__bearing.alpha0)/np.cos(self.alpha)
        elif ier!=1:
            print(mesg)
            return None

    def deltaa3(self):
        x0 = self.__bearing.alpha0
        res = brentq(self.func, x0, np.pi/2, args=(self.__bearing, self.__loads))
        self.alpha=res
        return self.__bearing.B*self.__bearing.ball.D*np.sin(self.alpha-self.__bearing.alpha0)/np.cos(self.alpha)
    
class disp_solve_static():
    def __init__(self, bearing: Bearing, loads : BearingLoads):
        self.__bearing = bearing
        self.__psi_array = self.__bearing.psi_array
        self.__Z = self.__bearing.Z
        self.__A = self.__bearing.A
        self.__alpha0 = self.__bearing.alpha0
        self.__Ri = self.__bearing._Ri
        self._Stiffness = Stiffness(self.__bearing, self.__alpha0)
        self.__Kn = self._Stiffness.K_n
        self.__dm = self.__bearing._dm
        self.__Fa = loads.Fa
        self.__Fr = loads.Fr
        self.__M = loads.M

    def __denom(self, DeltaAbar, DeltaRbar, Thetabar, psi):
        "Verified"
        return np.sqrt((np.sin(self.__alpha0) + DeltaAbar + self.__Ri*Thetabar*np.cos(psi))**2 + (np.cos(self.__alpha0) + DeltaRbar*np.cos(psi))**2)

    def __Ddenom_DdeltaAbar(self, DeltaAbar, DeltaRbar, Thetabar, psi):
        "Verified"
        return (np.sin(self.__alpha0) + DeltaAbar + self.__Ri*Thetabar*np.cos(psi))/self.__denom(DeltaAbar, DeltaRbar, Thetabar, psi)

    def __Ddenom_DdeltaRbar(self, DeltaAbar, DeltaRbar, Thetabar, psi):
        "Verified"
        return np.cos(psi)*(np.cos(self.__alpha0) + DeltaRbar*np.cos(psi))/self.__denom(DeltaAbar, DeltaRbar, Thetabar, psi)
    
    def __Ddenom_DThetabar(self, DeltaAbar, DeltaRbar, Thetabar, psi):
        "Verified"
        return self.__Ri * np.cos(psi)*(np.sin(self.__alpha0) + DeltaAbar + self.__Ri*Thetabar*np.cos(psi))/self.__denom(DeltaAbar, DeltaRbar, Thetabar, psi)
    
    def __u1(self, DeltaAbar, DeltaRbar, Thetabar, psi):
        "Verified"
        return ((self.__denom(DeltaAbar, DeltaRbar, Thetabar, psi)-1)**1.5) * (np.sin(self.__alpha0) + DeltaAbar + self.__Ri*Thetabar*np.cos(psi))
    
    def __Du1_DdeltaAbar(self, DeltaAbar, DeltaRbar, Thetabar, psi):
        "Verified"
        return 1.5 * self.__Ddenom_DdeltaAbar(DeltaAbar, DeltaRbar, Thetabar, psi) * np.sqrt(self.__denom(DeltaAbar, DeltaRbar, Thetabar, psi) - 1) * (np.sin(self.__alpha0) + DeltaAbar + self.__Ri*Thetabar*np.cos(psi)) + (self.__denom(DeltaAbar, DeltaRbar, Thetabar, psi) - 1)**1.5

    def __Du1_DdeltaRbar(self, DeltaAbar, DeltaRbar, Thetabar, psi):
        "Verified"
        return 1.5 * self.__Ddenom_DdeltaRbar(DeltaAbar, DeltaRbar, Thetabar, psi) * np.sqrt(self.__denom(DeltaAbar, DeltaRbar, Thetabar, psi) - 1) * (np.sin(self.__alpha0) + DeltaAbar + self.__Ri*Thetabar*np.cos(psi))

    def __Du1_Dthetabar(self, DeltaAbar, DeltaRbar, Thetabar, psi):
        "Verified"
        return 1.5 * self.__Ddenom_DThetabar(DeltaAbar, DeltaRbar, Thetabar, psi) * np.sqrt(self.__denom(DeltaAbar, DeltaRbar, Thetabar, psi) - 1) * (np.sin(self.__alpha0) + DeltaAbar + self.__Ri*Thetabar*np.cos(psi)) + self.__Ri*np.cos(psi)*(self.__denom(DeltaAbar, DeltaRbar, Thetabar, psi) - 1)**1.5
    
    def __u2(self, DeltaAbar, DeltaRbar, Thetabar, psi):
        "Verified"
        return ((self.__denom(DeltaAbar, DeltaRbar, Thetabar, psi)-1)**1.5) * (np.cos(self.__alpha0) + DeltaRbar*np.cos(psi))*np.cos(psi)
    
    def __Du2_DdeltaAbar(self, DeltaAbar, DeltaRbar, Thetabar, psi):
        "Verified"
        return 1.5 * self.__Ddenom_DdeltaAbar(DeltaAbar, DeltaRbar, Thetabar, psi) * np.sqrt(self.__denom(DeltaAbar, DeltaRbar, Thetabar, psi) - 1) * (np.cos(self.__alpha0) + DeltaRbar*np.cos(psi))*np.cos(psi)

    def __Du2_DdeltaRbar(self, DeltaAbar, DeltaRbar, Thetabar, psi):
        "Verified"
        return 1.5 * self.__Ddenom_DdeltaRbar(DeltaAbar, DeltaRbar, Thetabar, psi) * np.sqrt(self.__denom(DeltaAbar, DeltaRbar, Thetabar, psi) - 1) * (np.cos(self.__alpha0) + DeltaRbar*np.cos(psi))*np.cos(psi) + (np.cos(psi)**2)*(self.__denom(DeltaAbar, DeltaRbar, Thetabar, psi) -1)**1.5
    
    def __Du2_Dthetabar(self, DeltaAbar, DeltaRbar, Thetabar, psi):
        "Verified"
        return 1.5 * self.__Ddenom_DThetabar(DeltaAbar, DeltaRbar, Thetabar, psi) * np.sqrt(self.__denom(DeltaAbar, DeltaRbar, Thetabar, psi) - 1) * (np.cos(self.__alpha0) + DeltaRbar*np.cos(psi))*np.cos(psi)
    
    def __Df1_DdeltaAbar(self, DeltaAbar, DeltaRbar, Thetabar):
        sum=0
        for psi in self.__psi_array:
            sum += (self.__Du1_DdeltaAbar(DeltaAbar, DeltaRbar, Thetabar, psi) * self.__denom(DeltaAbar, DeltaRbar, Thetabar, psi) - self.__u1(DeltaAbar, DeltaRbar, Thetabar, psi)*self.__Ddenom_DdeltaAbar(DeltaAbar, DeltaRbar, Thetabar, psi))/self.__denom(DeltaAbar, DeltaRbar, Thetabar, psi)**2
        return -self.__Kn * self.__A**1.5 * sum
    
    def Df1_DdeltaRbar(self, DeltaAbar, DeltaRbar, Thetabar):
        sum=0
        for psi in self.__psi_array:
            sum += (self.__Du1_DdeltaRbar(DeltaAbar, DeltaRbar, Thetabar, psi) * self.__denom(DeltaAbar, DeltaRbar, Thetabar, psi) - self.__u1(DeltaAbar, DeltaRbar, Thetabar, psi)*self.__Ddenom_DdeltaRbar(DeltaAbar, DeltaRbar, Thetabar, psi))/self.__denom(DeltaAbar, DeltaRbar, Thetabar, psi)**2
        return -self.__Kn * self.__A**1.5 * sum
        
    def Df1_Dthetabar(self, DeltaAbar, DeltaRbar, Thetabar):
        sum=0
        for psi in self.__psi_array:
            sum += (self.__Du1_Dthetabar(DeltaAbar, DeltaRbar, Thetabar, psi) * self.__denom(DeltaAbar, DeltaRbar, Thetabar, psi) - self.__u1(DeltaAbar, DeltaRbar, Thetabar, psi)*self.__Ddenom_DThetabar(DeltaAbar, DeltaRbar, Thetabar, psi))/self.__denom(DeltaAbar, DeltaRbar, Thetabar, psi)**2
        return -self.__Kn * self.__A**1.5 * sum

    def Df2_DdeltaAbar(self, DeltaAbar, DeltaRbar, Thetabar):
        sum=0
        for psi in self.__psi_array:
            sum += (self.__Du2_DdeltaAbar(DeltaAbar, DeltaRbar, Thetabar, psi) * self.__denom(DeltaAbar, DeltaRbar, Thetabar, psi) - self.__u2(DeltaAbar, DeltaRbar, Thetabar, psi)*self.__Ddenom_DdeltaAbar(DeltaAbar, DeltaRbar, Thetabar, psi))/self.__denom(DeltaAbar, DeltaRbar, Thetabar, psi)**2
        return -self.__Kn * self.__A**1.5 * sum
    
    def Df2_DdeltaRbar(self, DeltaAbar, DeltaRbar, Thetabar):
        sum=0
        for psi in self.__psi_array:
            sum += (self.__Du2_DdeltaRbar(DeltaAbar, DeltaRbar, Thetabar, psi) * self.__denom(DeltaAbar, DeltaRbar, Thetabar, psi) - self.__u2(DeltaAbar, DeltaRbar, Thetabar, psi)*self.__Ddenom_DdeltaRbar(DeltaAbar, DeltaRbar, Thetabar, psi))/self.__denom(DeltaAbar, DeltaRbar, Thetabar, psi)**2
        return -self.__Kn * self.__A**1.5 * sum
    
    def Df2_Dthetabar(self, DeltaAbar, DeltaRbar, Thetabar):
        sum=0
        for psi in self.__psi_array:
            sum += (self.__Du2_Dthetabar(DeltaAbar, DeltaRbar, Thetabar, psi) * self.__denom(DeltaAbar, DeltaRbar, Thetabar, psi) - self.__u2(DeltaAbar, DeltaRbar, Thetabar, psi)*self.__Ddenom_DThetabar(DeltaAbar, DeltaRbar, Thetabar, psi))/self.__denom(DeltaAbar, DeltaRbar, Thetabar, psi)**2
        return -self.__Kn * self.__A**1.5 * sum
    
    def Df3_DdeltaAbar(self, DeltaAbar, DeltaRbar, Thetabar):
        sum=0
        for psi in self.__psi_array:
            sum += np.cos(psi)*(self.__Du1_DdeltaAbar(DeltaAbar, DeltaRbar, Thetabar, psi) * self.__denom(DeltaAbar, DeltaRbar, Thetabar, psi) - self.__u1(DeltaAbar, DeltaRbar, Thetabar, psi)*self.__Ddenom_DdeltaAbar(DeltaAbar, DeltaRbar, Thetabar, psi))/self.__denom(DeltaAbar, DeltaRbar, Thetabar, psi)**2
        return -self.__Kn * self.__A**1.5 * sum
    
    def Df3_DdeltaRbar(self, DeltaAbar, DeltaRbar, Thetabar):
        sum=0
        for psi in self.__psi_array:
            sum += np.cos(psi)*(self.__Du1_DdeltaRbar(DeltaAbar, DeltaRbar, Thetabar, psi) * self.__denom(DeltaAbar, DeltaRbar, Thetabar, psi) - self.__u1(DeltaAbar, DeltaRbar, Thetabar, psi)*self.__Ddenom_DdeltaRbar(DeltaAbar, DeltaRbar, Thetabar, psi))/self.__denom(DeltaAbar, DeltaRbar, Thetabar, psi)**2
        return -self.__Kn * self.__A**1.5 * sum
    
    def Df3_Dthetabar(self, DeltaAbar, DeltaRbar, Thetabar):
        sum=0
        for psi in self.__psi_array:
            sum += np.cos(psi)*(self.__Du1_Dthetabar(DeltaAbar, DeltaRbar, Thetabar, psi) * self.__denom(DeltaAbar, DeltaRbar, Thetabar, psi) - self.__u1(DeltaAbar, DeltaRbar, Thetabar, psi)*self.__Ddenom_DThetabar(DeltaAbar, DeltaRbar, Thetabar, psi))/self.__denom(DeltaAbar, DeltaRbar, Thetabar, psi)**2
        return -(self.__dm/2)*self.__Kn * self.__A**1.5 * sum
    
    def __Jacobian(self, X):
        DeltaAbar, DeltaRbar, Thetabar = X[0], X[1], X[2]
        return np.array([[self.Df1_DdeltaAbar(DeltaAbar, DeltaRbar, Thetabar), self.Df1_DdeltaRbar(DeltaAbar, DeltaRbar, Thetabar), self.Df1_Dthetabar(DeltaAbar, DeltaRbar, Thetabar)],
                         [self.Df2_DdeltaAbar(DeltaAbar, DeltaRbar, Thetabar), self.Df2_DdeltaRbar(DeltaAbar, DeltaRbar, Thetabar), self.Df2_Dthetabar(DeltaAbar, DeltaRbar, Thetabar)],
                         [self.Df3_DdeltaAbar(DeltaAbar, DeltaRbar, Thetabar), self.Df3_DdeltaRbar(DeltaAbar, DeltaRbar, Thetabar), self.Df3_Dthetabar(DeltaAbar, DeltaRbar, Thetabar)]])
    
    def f1(self, DeltaAbar, DeltaRbar, Thetabar):
        sum=0
        for psi in self.__psi_array:
            sum += (self.__denom(DeltaAbar, DeltaRbar, Thetabar, psi) -1)**1.5 * (np.sin(self.__alpha0) + DeltaAbar + self.__Ri*Thetabar*np.cos(psi)) / self.__denom(DeltaAbar, DeltaRbar, Thetabar, psi)
        return self.__Fa - self.__Kn * self.__A**1.5 * sum
    
    def f2(self, DeltaAbar, DeltaRbar, Thetabar):
        sum=0
        for psi in self.__psi_array:
            sum += (self.__denom(DeltaAbar, DeltaRbar, Thetabar, psi) -1)**1.5 * (np.cos(self.__alpha0) + DeltaRbar*np.cos(psi))*np.cos(psi) / self.__denom(DeltaAbar, DeltaRbar, Thetabar, psi)
        return self.__Fr - self.__Kn * self.__A**1.5 * sum
    
    def f3(self, DeltaAbar, DeltaRbar, Thetabar):
        sum=0
        for psi in self.__psi_array:
            sum += (self.__denom(DeltaAbar, DeltaRbar, Thetabar, psi) -1)**1.5 * (np.sin(self.__alpha0) + DeltaAbar + self.__Ri*Thetabar*np.cos(psi))*np.cos(psi) / self.__denom(DeltaAbar, DeltaRbar, Thetabar, psi)
        return (self.__M - (self.__dm/2)*self.__Kn * self.__A**1.5 * sum)
    
    def system(self, X):
            DeltaAbar, DeltaRbar, Thetabar = X[0], X[1], X[2]
            return [self.f1(DeltaAbar, DeltaRbar, Thetabar),#/self.__f1(self.__bearing._Pe/self.__bearing.A, self.__bearing._Pd/self.__bearing.A, self.__bearing._Theta/self.__bearing.A), 
                    self.f2(DeltaAbar, DeltaRbar, Thetabar),#/self.__f2(self.__bearing._Pe/self.__bearing.A, self.__bearing._Pd/self.__bearing.A, self.__bearing._Theta/self.__bearing.A),
                    self.f3(DeltaAbar, DeltaRbar, Thetabar)]#/self.__f3(self.__bearing._Pe/self.__bearing.A, self.__bearing._Pd/self.__bearing.A, self.__bearing._Theta/self.__bearing.A)]
    
    def solve(self, x0):
        """Compute the displacement of inner ring

        Args:
            Fa (float): Axial force applied on the inner ring [N]
            Fr (float): Radial force applied on the inner ring [N]
            M (float): Moment applied on the inner ring [Nm]
        """
        x0 = [self.__bearing._Pe/self.__bearing.A, self.__bearing._Pd/self.__bearing.A, -self.__bearing._Theta/self.__bearing.A/2]
        res, infodict, ier, mesg = fsolve(self.__system, x0, fprime=self.__Jacobian, full_output=True)
        # print('x0', x0)
        print('f(res)', self.__system(res))
        # print('result', res)
        # print('result mm', res[0] * self.A *1000, res[1] * self.A*1000, np.degrees(res[2] * self.A))
        print(mesg)
        # print(infodict)
        return res[0], res[1], res[2], ier
    
    def solve_extended(self):
        lim=5
        values = np.linspace(-lim, lim, lim*2+1)
        compt = 0
        for i in values:
            for j in values:
                for k in values:
                    solution = self.solve([i, j, k])
                    compt += 1
                    print('Displacement calculation in progress: ', np.round(compt/(lim*2+1)**3*100,2), '%', end="\r")
                    if solution[3] == 1:
                        print('', end="\n")
                        return solution[:3]
        raise Exception("\n No solution has been found")
        return None

class disp_solve_dynamic():
    def __init__(self, bearing: Bearing, loads : BearingLoads):
        self.__bearing = bearing
        self.__D = self.__bearing.ball.D
        self.__fi = self.__bearing.fi
        self.__fo = self.__bearing.fo
        self.__psi_array = self.__bearing.psi_array
        self.__Z = self.__bearing.Z
        self.__A = self.__bearing.A
        self.__alpha0 = self.__bearing.alpha0
        self.__Ri = self.__bearing.Ri
        self.__Kn = self.__bearing.K_n
        self.__dm = self.__bearing.dm
        self.__Fa = loads.Fa
        self.__Fr = loads.Fr
        self.__M = loads.M
        self.__wi = loads.wi
        self.__wo = loads.wo
    
    def Mg(self):
        return (2*np.pi)**2/60**3 * self.__bearing.ball.Mat.Rho*np.pi*self.__bearing.ball.D**5 * nR * nm*np.sin(beta)

    def A1j(self, deltaA, theta, psi):
        return self.__bearing.B*self.__bearing.ball.D*np.sin(self.__bearing.alpha0) + deltaA + theta*self.__bearing.Ri*np.cos(psi)
    
    def A2j(self, deltaR, psi):
        return self.__bearing.B*self.__bearing.ball.D*np.cos(self.__bearing.alpha0) + deltaR*np.cos(psi)

    def cos_alphaoj(self, X2j, deltaoj):
        return X2j/((self.__bearing.fo - 0.5)*self.__bearing.ball.D + deltaoj)
    
    def sin_alphaoj(self, X1j, deltaoj):
        return X1j/((self.__bearing.fo - 0.5)*self.__bearing.ball.D + deltaoj)
    
    def cos_alphaij(self, A2j, X2j, deltaij):
        return (A2j-X2j)/((self.__bearing.fi - 0.5)*self.__bearing.ball.D + deltaij)
    
    def sin_alphaij(self, A1j, X1j, deltaij):
        return (A1j-X1j)/((self.__bearing.fi - 0.5)*self.__bearing.ball.D + deltaij)
    
    def wm_wj(self):
        return
    
    def wr_wj(self):
        return
    
    def Mgj(self):
        return self.ball.J * self.wr_wj() * self.loads.w**2 * self.wm_wj() * np.sin(beta)
    
    def Fcj(self):
        return 0.5 * self.__bearing.ball.mass() * self.__bearing.dm * self.loads.w**2 * self.wm_wj()**2
    
    def solve_X_delta(self, x, A1j, A2j, psi):
        lambdaoj = 2 #For outer raceway control
        lambdaij = 0 #For outer raceway control
        X1j, X2j, deltaij, deltaoj = x[0], x[1], x[2], x[3]
        eq1 = (A1j - X1j)**2 + (A2j - X2j)**2 - ((self.__fi - 0.5)*self.__D + deltaij)**2
        eq2 = X1j**2 + X2j**2 - ((self.__fo - 0.5)*self.__D + deltaoj)**2
        eq3 = ((lambdaoj*self.Mgj()*X2j/self.__D) - self.Koj*deltaoj**1.5*X1j)/((self.__fo-0.5)*self.__D+deltaoj) + (self.Kij*deltaij**1.5*(A1j-X1j)-lambdaij*self.Mgj()/self.__D*(A2j-X2j))/((self.__fi-0.5)*self.__D+deltaij)
        eq4 = ((lambdaoj*self.Mgj()*X2j/self.__D) - self.Koj*deltaoj**1.5*X1j)/((self.__fo-0.5)*self.__D+deltaoj) + (self.Kij*deltaij**1.5*(A2j-X2j)-lambdaij*self.Mgj()/self.__D*(A1j-X1j))/((self.__fi-0.5)*self.__D+deltaij) - self.Fcj()

        return [eq1, eq2, eq3, eq4]

# Ceramic = Material('Steel')
# AMS5898 = Material('Steel')
# ball = Ball(Ceramic, 12.7/1000)
# inner_raceway = Raceway(AMS5898, 'Inner', 6.604/1000, 52.291/1000, 20/1000, b=20/1000, ds=60/1000)
# outer_raceway = Raceway(AMS5898, 'Outer', 6.604/1000, 77.706/1000, 70/1000, b=20/1000, ds=70/1000)
# bearing = Bearing(outer_raceway, inner_raceway, ball, Z=9, alpha0=0)
# loads = BearingLoads(500, 1000, 10)
# disp_solve(bearing, loads).solve_extended()
