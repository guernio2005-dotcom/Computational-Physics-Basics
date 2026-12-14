import numpy as np
import scipy as sp
import matplotlib.pyplot as plt
import matplotlib.animation as animation
from scipy.integrate import simpson




def normalizzazione (vctr:np.ndarray):
    norm=np.sum(np.abs(vctr)**2)
    vctr/=np.sqrt(norm)
    return vctr
def evoluzione_temporale (psi,ab,Nt,dt,v,x):
    norma=np.zeros(Nt)
    frames=np.zeros((len(psi),Nt//10))
    psi=psi.copy()
    for i in range(Nt):
        F=-psi[2:]+2*psi[1:-1]-psi[:-2]+1j*4*m*h**2/(hbar*dt)*psi[1:-1]+2*m*h**2*v[1:-1]/hbar**2*psi[1:-1]
        psi[1:-1]=sp.linalg.solve_banded((1,1), ab, F)
        norma[i]=np.sum(np.abs(psi)**2)
        if i%10==0:
            frames[:,i//10]=np.abs(psi)**2
    return psi,frames,norma

def grafico_norma(norma,dt):
    t=np.arange(len(norma))*dt
    fig,ax=plt.subplots()
    ax.plot(t,norma-1,'r-')
    ax.set(xlabel='t (unità atomiche)',ylabel=r'$\int|\psi|^2dx-1$',title='Conservazione della norma')
    ax.ticklabel_format(axis='y',style='sci',scilimits=(0,0))
    plt.show()




def animazione(dt,n_punti,n_frames,x,psi):
    #psi: array (n_punti,n_frames)
    #x: array(n_punti)
    fig,ax=plt.subplots()
    line=ax.plot(x,psi[:,0],'b-',alpha=0.5)[0]
    ax.set(ylim=[0,np.max(psi)])
    def update(frame):
        line.set_ydata(psi[:,frame])
        return line,line
    ani=animation.FuncAnimation(fig=fig,func=update,frames=n_frames,interval=int(dt*10),blit=True)
    plt.show()
#unita' atomiche: hbar=1, m=1






hbar=1.
m=1.
#parametri fisici
L=500.
x0=200.
q=2.
sigma=20.
a=250.
b=260.
V0=1.7
#parametri di simulazione
Nx=1001   
dt=0.1
Nt=2000
h=(L)/(Nx-1)
x=np.linspace(0,L,Nx)
def main():
    '''Matrice M in forma a bande per sp.linalg.solve_banded((1,1), ab, F):
    ab ha forma (3, Nx−2) e tipo complesso;
    riga 0: sopradiagonale, che vale 1, con il primo elemento inutilizzato;
    riga 1: diagonale, i·4mh²/(ℏΔt) − 2 − 2mh²Vᵢ/ℏ²;
    riga 2: sottodiagonale, che vale 1, con l'ultimo elemento inutilizzato.'''
    v=np.zeros(Nx)
    v[(x>=a)&(x<=b)]=V0
    psi=np.exp(1j*q*x)*np.exp(-(x-x0)**2/(2*sigma**2))
    psi[0]=0
    psi[-1]=0
    psi=normalizzazione(psi)
    ab=np.zeros((3,Nx-2),dtype=complex)
    ab[0,1:]=1
    ab[2,:-1]=1
    ab[1,:]=1j*4*m*h**2/(hbar*dt)-2-2*m*h**2*v[1:-1]/hbar**2
    psi_fin,frames,norma=evoluzione_temporale(psi,ab,Nt,dt,v,x)
    grafico_norma(norma,dt)
    animazione(dt,Nx,Nt//10,x,frames)
if __name__=='__main__':
    main()