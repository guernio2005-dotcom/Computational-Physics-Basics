

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.integrate import simpson
import matplotlib.pyplot as plt


a = 10.0        # semi-larghezza della buca (Bohr)
N = 1001        # numero di punti della griglia
k = 1.0         # costante elastica per l'oscillatore (a.u.)
n_stati = 5     # quanti autovalori/autostati calcolare
tipo = 2        # 1 = buca piatta, 2 = oscillatore armonico

def costruzione_diag_e_lower(h,v):
   d=1/(h**2)+v[1:-1]
   e=np.full(len(d)-1,-1/(2*h**2))
   return d,e
def normalizzazione (eigvctrs,x,n_stati):
    normalized_vectrs=np.zeros((len(x), n_stati))
    for i in range (n_stati):
      psi=eigvctrs[:, i]   # stato fondamentale   # primo eccitato  
      psi=np.concatenate(([0],psi,[0]))
      norm=simpson(psi**2, x=x)
      psi/=np.sqrt(norm)
      normalized_vectrs[:, i] = psi
    return normalized_vectrs


def grafico(x, psi, energie,tipo):
    fig, ax = plt.subplots()

    for i in range(psi.shape[1]):
        ax.plot(x, psi[:, i], label=f"n = {i + 1},  E = {energie[i]:.4f} Ha")

    ax.set_xlabel("x (Bohr)")
    ax.set_ylabel(r"$\psi(x)$")
    ax.set_title("Buca piatta" if tipo == 1 else "Oscillatore armonico")
    ax.axhline(0, color="gray", lw=0.5)   # linea dello zero
    ax.legend()
    plt.show()



def main():
    # Griglia: N punti da -a ad a
    x = np.linspace(-a, a, N)
    h = x[1] - x[0]
    if tipo==1:
        v=np.zeros(len(x))
        E_teo=np.pi**2*np.arange(1,n_stati+1)**2/(8*a**2)
    else:
        v=1/2*(k)*x*x
        E_teo=np.sqrt(k)*(np.arange(1, n_stati + 1)-0.5)
    d,e=costruzione_diag_e_lower(h,v)
    eigval,eigvectrs= eigh_tridiagonal(d, e, select='i', select_range=(0, n_stati - 1))
    print(abs(E_teo-eigval)/E_teo*100)
    normalized=normalizzazione(eigvectrs,x,n_stati)

    grafico(x, normalized, eigval, tipo)


if __name__ == "__main__":
    main()