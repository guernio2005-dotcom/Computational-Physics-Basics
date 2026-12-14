import numpy as np
import matplotlib.pyplot as plt
from matplotlib import cm
from numba import jit


@jit(nopython=True)
def m_tilda(phi0:np.ndarray,phi1:np.ndarray, hx:float,hy:float,nx:int,ny:int,mask,epsr)-> None:
    #phi0 e phi1 e mask sono stati definiti come np.zeros((n,n),dtype=np.float64)
    #hx,hy spaziatura di griglia
    #nx,ny numero di punti griglia
    #nx,ny=phi0.shape()
    #mask è diverso da 0 per i punti che stanno sui bordi e sulle pistre 
    for ix in range(nx):
        for iy in range(ny):
                if(mask[ix,iy]==0):
                    eE = 0.5 * (epsr[ix,   iy-1] + epsr[ix,   iy])    # verso (ix+1, iy)
                    eW = 0.5 * (epsr[ix-1, iy-1] + epsr[ix-1, iy])    # verso (ix-1, iy)
                    eN = 0.5 * (epsr[ix-1, iy]   + epsr[ix,   iy])    # verso (ix, iy+1)
                    eS = 0.5 * (epsr[ix-1, iy-1] + epsr[ix,   iy-1])  # verso (ix, iy-1)
                    phi1[ix,iy]=-((eE*phi0[ix+1,iy]+eW*phi0[ix-1,iy])/hx**2+(eN*phi0[ix,iy+1]+eS*phi0[ix,iy-1])/hy**2)/(-1*(eW+eE)/hx**2-(eN+eS)/hy**2)
            
                else:
                    phi1[ix,iy]=0


def costruzione_geometrica(n,h,plarg,plato,mask,effe_tilda,ppot1,ppot2):
     xlat=round(plarg/h)
     ylat=round(plato/h)
     i1=30
     i2=i1+xlat
     j1=30
     j2=j1+ylat
     mask[i1:i2+1, j1:j2+1] = 1 
     effe_tilda[i1:i2+1, j1:j2+1]=ppot1
     i3=n-1-i2
     i4=n-1-i1
     j3=n-1-j2
     j4=n-1-j1
     mask[i3:i4+1, j3:j4+1] = 1 
     effe_tilda[i3:i4+1, j3:j4+1]=ppot2
     mask[:,0] = 1 
     mask[:,-1] = 1 
     mask[0,:] = 1 
     mask[-1,:] = 1
     return mask, effe_tilda

def Jacobi (phi0,phi1,hx:float,hy:float,nx:int,ny:int,mask,effe_tilda,sigma,esprel):
     phi0=effe_tilda.copy()
     i=0
     check=True
     while(check):
       m_tilda(phi0,phi1,hx,hy,nx,ny,mask,esprel)
       phi1+=effe_tilda
       i+=1
       delta=np.max(abs(phi0-phi1))
       #print(i)
       #print("Scostamento con l'iterazione precedente: ")
       #print(delta)
       if (delta<=sigma or i>1e5):
            check=False
       phi0,phi1=phi1,phi0
     return phi0 


     
def dens_carica (phi,rho,hx,hy,eps0):
    rho[1:-1, 1:-1]=(-eps0)*((phi[2:,1:-1]+phi[:-2,1:-1]-2*phi[1:-1,1:-1])/(hx**2)+(phi[1:-1,2:]+phi[1:-1,:-2]-2*phi[1:-1,1:-1])/(hy**2))
    return rho




def grafico_potenziale(phi, h, lato):
    n = phi.shape[0]
    x = np.arange(n) * h
    X, Y = np.meshgrid(x, x, indexing='ij')   # X[i,j] = h*i, Y[i,j] = h*j (come nel template)

    fig = plt.figure(figsize=(13, 5.5))

    # --- Sinistra: superficie 3D ---
    ax1 = fig.add_subplot(1, 2, 1, projection='3d')
    ax1.plot_surface(X, Y, phi, cmap=cm.coolwarm, vmin=-100, vmax=100,
                     rstride=2, cstride=2, linewidth=0)
    ax1.set_xlabel('x (m)')
    ax1.set_ylabel('y (m)')
    ax1.set_zlabel(r'$\phi$ (V)')
    ax1.set_title('Potenziale elettrostatico')

    # --- Destra: mappa 2D con equipotenziali ---
    ax2 = fig.add_subplot(1, 2, 2)
    im = ax2.imshow(phi.T, origin='lower', extent=[0, lato, 0, lato],
                    cmap='coolwarm', vmin=-100, vmax=100)
    livelli = np.arange(-90, 100, 10)          # una linea ogni 10 V
    cs = ax2.contour(X, Y, phi, levels=livelli, colors='k', linewidths=0.6)
    ax2.clabel(cs, fmt='%d V', fontsize=7)
    ax2.set_xlabel('x (m)')
    ax2.set_ylabel('y (m)')
    ax2.set_title('Mappa del potenziale ed equipotenziali')
    ax2.set_aspect('equal')
    fig.colorbar(im, ax=ax2, label=r'$\phi$ (V)')

    plt.tight_layout()
    plt.show()



def grafico_carica(rho, h, lato, i_faccia):
    n = rho.shape[0]
    y = np.arange(n) * h
    rmax = np.abs(rho).max()

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5.5))

    # --- Sinistra: mappa 2D di rho ---
    lim = 0.3 * rmax          # scala saturata: altrimenti si vedono solo gli spigoli
    im = ax1.imshow(rho.T, origin='lower', extent=[0, lato, 0, lato],
                    cmap='coolwarm', vmin=-lim, vmax=lim)
    ax1.set_xlabel('x (m)')
    ax1.set_ylabel('y (m)')
    ax1.set_title(r'Densità di carica $\rho = -\varepsilon_0 \nabla^2\phi$')
    ax1.set_aspect('equal')
    fig.colorbar(im, ax=ax1, label=r'$\rho$ (C/m$^3$)', extend='both')

    # --- Destra: profilo lungo la faccia interna della piastra sinistra ---
    ax2.plot(y, rho[i_faccia, :], color='tab:red')
    ax2.set_xlabel('y (m)')
    ax2.set_ylabel(r'$\rho$ (C/m$^3$)')
    ax2.set_title(f'Profilo di $\\rho$ sulla faccia interna (x = {i_faccia*h:.3f} m)')
    ax2.grid(alpha=0.3)

    plt.tight_layout()
    plt.show()




def calcolo_capacita(rho, h, ppot1, ppot2, eps0, epsrel, i1, i2, j1, j2, id1, id2):
    # id1, id2 = indici delle facce sinistra e destra del dielettrico (70 e 129 con n=200)
    n = rho.shape[0]
    dV = ppot1 - ppot2

    # Carica libera per unità di lunghezza: solo la zona d'aria intorno alle piastre,
    # escludendo il dielettrico (che ha carica di polarizzazione)
    lam_sx = h**2 * np.sum(rho[1:id1, 1:-1])
    lam_dx = h**2 * np.sum(rho[id2+1:-1, 1:-1])
    lam_int = h**2 * np.sum(rho[i2, j1+1:j2])      # solo faccia interna della piastra sinistra

    C_num = lam_sx / dV
    C_int = lam_int / dV

    # Condensatore ideale: aria e dielettrico in serie
    ell = (j2 - j1) * h                               # lunghezza delle piastre
    d_aria = ((id1 - i2) + (n - 1 - i2 - id2)) * h    # due fasce d'aria
    d_diel = (id2 - id1) * h                          # spessore del dielettrico
    C_id = eps0 * ell / (d_aria + d_diel / epsrel)

    print(f"lambda piastra sinistra : {lam_sx: .4e} C/m")
    print(f"lambda piastra destra   : {lam_dx: .4e} C/m   (deve essere circa -lambda sx)")
    print(f"l = {ell:.4f} m,  d_aria = {d_aria:.4f} m,  d_diel = {d_diel:.4f} m,  eps_r = {epsrel}")
    print(f"C' numerica (totale)    : {C_num:.4e} F/m   ({C_num/C_id:.2f} x ideale)")
    print(f"C' solo faccia interna  : {C_int:.4e} F/m   ({C_int/C_id:.2f} x ideale)")
    print(f"C' ideale               : {C_id:.4e} F/m")
    return C_num, C_int, C_id






     
     






def main():
    lato=1#float(input("Lunghezza lato (m):\t"))
    n=200#int(input("Numero punti griglia:\t"))
    plato=0.7#float(input("Lunghezza lato piastre (m):\t"))  
    plarg=0.1#float(input("Larghezza piastre (m):\t"))  
    pdist=0.5#float(input("Distanza piastre (m):\t"))  
    ppot1=100e0#float(input("Potenziale piastra 1 (V):\t"))  
    ppot2=-100e0#float(input("Potenziale piastra 2 (V):\t"))  
    sigma=1e-8#float(input('Soglia convergenza: '))
    alpha=1e-8#float(input('Parametro SD alpha: '))
    epsrel=1.5
   
    vb=0#potenziale elettrico ai bordi
    h=lato/(n-1)
    eps0=8.854e-12#constants.epsilon_0

    #definisco matrici potenziale
    phi0=np.zeros((n,n),dtype=np.float64)
    phi1=np.zeros((n,n),dtype=np.float64)
    epsr=np.ones((n-1,n-1),dtype=np.float64)
    epsr[70:129, 30:169]=epsrel




    rho=np.zeros((n,n),dtype=np.float64)

    #definisco condizioni al contorno
    bordi = np.zeros((n, n), dtype=bool)
    mask = np.zeros((n, n), dtype=np.float64)
    effe_tilda= np.zeros((n, n), dtype=np.float64)

    mask,effe_tilda=costruzione_geometrica(n,h,plarg,plato,mask,effe_tilda,ppot1,ppot2)

    phi1=Jacobi(phi0,phi1,h,h,n,n,mask,effe_tilda,sigma,epsr)

    rho=(dens_carica(phi1,rho,h,h,eps0))

    grafico_potenziale(phi1,h,lato)

    grafico_carica(rho,h,lato,50)

    calcolo_capacita(rho, h, ppot1, ppot2, eps0, epsrel, 30, 50, 30, 169, 70, 129)




    '''X=np.zeros((n,n),dtype=np.float64)
    Y=np.zeros((n,n),dtype=np.float64)
    for i in range(n):
         for j in range(n):
              X[i,j]=h*i
              Y[i,j]=h*j
    fig, ax = plt.subplots(subplot_kw={"projection": "3d"})
    ax.plot_surface(X, Y, phi1, vmin=phi1.min() * 2, cmap=cm.Blues)
    plt.show()

    #plt.imshow(mask.T, origin='lower', extent=[0, lato, 0, lato])
    plt.imshow(effe_tilda.T, origin='lower', extent=[0, lato, 0, lato])
    plt.colorbar()
    plt.show()'''



if __name__ == "__main__":
    main()




