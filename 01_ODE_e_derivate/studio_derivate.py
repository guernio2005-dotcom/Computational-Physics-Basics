

import numpy as np
import matplotlib.pyplot as plt#importiamo il modulo pyplot di matplotlib





def main():

#questo programma crea una lista di n numeri equispaziati
#tra 0 x_max e
    x_max=float(input('Dammi X massimo :'))
    n=int(input('Dammi n :'))

    x=np.linspace(0,x_max,n)#nota h=x_max/(n-1) visto che  ho n elementi e visto che x_max è incluso
    h=[0.1,0.01,0.001,0.0001,0.00001,0.000001,0.0000001]
    f=np.sin(x)
    df=np.cos(x)
    matnaif=[]
    mat2=[]
    mat4=[]
   # df=np.zeros((len(x)))
    #dfnaif=np.zeros((len(x)))
   # df2=np.zeros((len(x)))
   # df4=np.zeros ((len(x)))
    for j in h:
      xh=x+j
      fph=np.sin(xh)
      fp2h=np.sin(xh+j)
      fmh=np.sin(xh-2*j)
      fm2h=np.sin(xh-3*j)
      ernaif=np.zeros((len(x)))
      er2=np.zeros((len(x)))
      er4=np.zeros((len(x)))
      ernaif = np.cos(x) - (fph - f) / j
      er2 = np.cos(x) - (fph - fmh) / (2*j)
      er4 = np.cos(x) - (-fp2h + 8*fph - 8*fmh + fm2h) / (12*j)
      ermnaif = np.mean(np.abs(ernaif))
      erm2 = np.mean(np.abs(er2))
      erm4 = np.mean(np.abs(er4)) 
      matnaif.append(ermnaif)
      mat2.append(erm2)
      mat4.append(erm4)

    fig, ax = plt.subplots()
    plt.rcParams.update({'font.size': 14})
    
 # Plottiamo h sulle X e i vettori degli errori sulle Y usando loglog
    # Aggiungiamo i marker ('o', 's', '^') per visualizzare i singoli punti calcolati
    ax.loglog(h, matnaif, marker='o', ls='-', label="Errore naif (O(h))")
    ax.loglog(h, mat2, marker='s', ls='-', label="Errore 2° ordine (O(h²))")
    ax.loglog(h, mat4, marker='^', ls='-', label="Errore 4° ordine (O(h⁴))")

    ax.legend()
    ax.set_xlabel("Passo h")
    ax.set_ylabel("Errore Medio Assoluto")
    
    # In un grafico logaritmico la griglia aiuta moltissimo la leggibilità
    ax.grid(True, which="both", ls="--", alpha=0.6)
    
    plt.show(block=True)


if __name__ == "__main__":
    main()
