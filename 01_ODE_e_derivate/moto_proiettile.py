import numpy as np
import matplotlib.pyplot as plt#importiamo il modulo pyplot di matplotlib
import math

#Vogliamo calcolare la gittata di un cannone tipico medioevale considerando anche la resistenza dell’aria. Valuteremo la differenza
#rispetto al caso ideale senza attrito al variare dell’angolo di lancio θ (alzo) e della velocit`a iniziale v0. Consideriamo tipici proiettili
#sferici di raggio r = 5 cm e di densit`a 2.7 g/cm3 (granito)
#con ρaria = 1.22 kg/m3 (valore tipico), Cd = 0.47 coefficiente di resistenza aerodinamica per una sfera, A = πr2 area della
#sezione trasversale del proiettile, v velocit`a del proiettile.
def forza_generalizzata_EE (y0,m,g,f0):
   forzaist=np.zeros(4)
   forzaist[2]=-f0*((y0[2])*(y0[2])+(y0[3])*(y0[3]))*(y0[2]/math.sqrt((y0[2])*(y0[2])+(y0[3])*(y0[3])))/m
   forzaist[3]=-(f0*((y0[2])*(y0[2])+(y0[3])*(y0[3]))*(y0[3]/math.sqrt((y0[2])*(y0[2])+(y0[3])*(y0[3])))+m*g)/m
   forzaist[0]=y0[2]
   forzaist[1]=y0[3]
   return forzaist


def runge_kutta_4(y, f, m, g, f0, dt):
    k1 = f(y, m, g, f0)
    k2 = f(y + k1 * (dt / 2.0), m, g, f0)
    k3 = f(y + k2 * (dt / 2.0), m, g, f0)
    k4 = f(y + k3 * dt, m, g, f0)
    y1 = y + (dt / 6.0) * (k1 + 2.0*k2 + 2.0*k3 + k4)
    return y1


def eulero_esplicito(x,y,f,dt):
    y1=y+f(y)*dt 
    return y1   
        

def main ():
  r=0.05 #cm
  rhop=2700 #Kg/cm^3
  rhoa=1.22 #Kg/m3
  Cd=0.47
  A=math.pi*r*r
  theta=math.pi/4
  v0=100 #m/s
  delta= 0.001 #s
  dt=np.array([delta,delta,delta,delta])
  g=9.81 #m/s^2
  mp=(4/3*math.pi*r*r*r*rhop)
  dideal=2*v0*v0/g*math.sin(theta)*math.cos(theta)
  fatt0=1/2*rhoa*Cd*A
  #fatt0=0
  y0 = np.array([0.0, 0.0, v0 * np.cos(theta), v0 * np.sin(theta)])
  found=False
  print("La gittata ideale è: ")
  print(dideal)
  while (not found) :
      y1=y0+forza_generalizzata_EE(y0,mp,g,fatt0)*dt

      if (y0[1] * y1[1] < 0):
         gitt = y0[0] - (y1[0] - y0[0]) / (y1[1] - y0[1]) * y0[1]
         found=True
      y0=y1
  print("La gittata reale Esplicit Euler è: ")
  print(gitt)
  y0 = np.array([0.0, 0.0, v0 * np.cos(theta), v0 * np.sin(theta)])
  found=False
  while (not found) :
      y1=runge_kutta_4(y0, forza_generalizzata_EE, mp, g, fatt0, dt)

      if (y0[1] * y1[1] < 0):
         gitt = y0[0] - (y1[0] - y0[0]) / (y1[1] - y0[1]) * y0[1]
         found=True
      y0=y1
  print("La gittata reale Runge Kutta è: ")
  print(gitt)





 
if __name__ == "__main__":
    main()