import numpy as np
import matplotlib.pyplot as plt#importiamo il modulo pyplot di matplotlib
import scipy.stats as stat
from builtins import int
from pathlib import Path

# cartella con i file .xyz, relativa a questo script
DATA_DIR = Path(__file__).resolve().parent / "data"


def legge_file_dinamica(nome_file):
    '''legge il file di dinamica molecolare in formato .xyz
       Ritorna Numero di atomo, numero configuraione e  poszioni (3,Natomi, Nconfigurazioni)
       in unità di Angstrom'''
    configurazioni=[]
    with open(file=DATA_DIR / nome_file, mode='r') as f:
        while(True):
            line=f.readline()
            if not line:#se abbiamo finito il file è vuoto
                break
            Natomi=int(line)#prima linea contiene il numero di atomi
        
            f.readline()#questa linee è un commento
            configurazioni.append(np.zeros((3,Natomi)))#configurazioni al time step
            for i in range(Natomi):
                line=f.readline()
                wordlist=line.split()
                for j in range(3):
                    configurazioni[-1][j,i]=float(wordlist[1+j])
    Nconf=len(configurazioni)
    Strutture=np.zeros((3,Natomi,Nconf))
    for i in range(Nconf):
        for j in range(Natomi):
            for k in range(3):

                Strutture[k,j,i]=configurazioni[i][k,j]
    return(Natomi,Nconf,Strutture)



def MSD (Natomi,conf,Strutture):
    distot=0.0
    for i in range (Natomi):
        distot+=(Strutture [0,i,conf]-Strutture [0,i,0])**2+ (Strutture [1,i,conf]-Strutture [1,i,0])**2+(Strutture [2,i,conf]-Strutture [2,i,0])**2
    avgdist=distot/Natomi
    return avgdist





'''def crea_g_di_erre(Conf: np.ndarray, lato, Rmax, N,sigma):
    ''''''Calcola pair correlation function per una singola configurazione
       Conf configurazione(3,Natomi), lato cella periodica, Rmax per grafico, N punti su grafico,
       sigma allargamento gaussiano'''
'''Natom=Conf.shape[1]
    x=np.linspace(0.0, Rmax,N)#asse X
    dist=np.zeros((Natom,Natom))#minima distanza tra atomic considerando PBC
    rij=np.zeros(3)

    gfact=1/np.sqrt(2*np.pi*sigma)#prefattore gaussiana

    for i in range(Natom):
        dist[i,i]=0
        for j in range(i-1):          
            rij[:]=Conf[:,i]-Conf[:,j]
            for k in range(3):
                if(rij[k]>lato/2): rij[k]-=lato
                if(rij[k]<-lato/2): rij[k]+=lato
            dist[i,j]=np.sqrt(np.dot(rij,rij))
            dist[j,i]=dist[i,j]
    gdr=np.zeros(N)

    for ix in range(1,N):
        print(ix)
        for i in range(Natom):
            for j in range(i-1):
                gdr[ix]+=2*gfact*np.exp(-( dist[i,j]-x[ix])**2/sigma**2)
        gdr[ix]/=(4*np.pi*x[ix]**2)
    gdr*=lato**3
    gdr/=Natom**2
    return x,gdr'''
    



def main():
   
    lato=34.7798#lato cella di simulazione cubica
    dt=1e-14#time step usato
    DNt=10#Numero di time steps tra ogni configuarzione salvata
    passo=1e-13


    ##QUESTA PARTE CALCOLA LA G(R) PUO' ESSERE COMMENTATA
    '''Rmax=10.0
    Nat,Nconf,Samples=legge_file_dinamica('argon_dinamica.xyz')
    x,gdr= crea_g_di_erre(Samples[:,:,-1],lato,Rmax,50,0.3)

    fig, ax = plt.subplots()#definiamo un grafico

    plt.rcParams.update({'font.size': 14})#cambiamo il font
    ax.set_xlim(0,Rmax)#definiamo gli intervalli
 
    plt.plot(x,gdr,  ls='-', label="g(r)")#grafico    

    ax.legend()
    ax.set_xlabel("X")
    ax.set_ylabel("Y")
    plt.show(block=True)'''
    #FINE PARTE CHE PUO' ESSERE COMMENTATA
    #Calcolo le coppie (t, MSD)
    Nat,Nconf,Samples=legge_file_dinamica("argon_dinamica_nopbc.xyz")
    data=np.zeros((Nconf, 2))
    for i in range (Nconf):
        temp=passo*i
        data[i, 0] = temp
        data[i, 1] = MSD(Nat,i,Samples)
    #fit lineare,grafico e risultato finale
    tempi = data[:, 0]
    valori_msd = data[:, 1]
    n_taglio = 50 #Slicing (tolgo componente nonlin)
    tempi_fit = tempi[n_taglio:]
    msd_fit = valori_msd[n_taglio:]
    slope, intercept, r_value, p_value, std_err = stat.linregress(tempi_fit, msd_fit)
    D = slope / 6.0
    err_D = std_err / 6.0
    #printing results
    print(f"Fit calcolato da t = {tempi_fit[0]:.2e} s")
    print(f"Coefficiente di diffusione (D): ({D:.4e} ± {err_D:.4e}) Angstrom^2 / s")
    print(f"Bontà del fit (R^2): {r_value**2:.5f}")
    #plot
    plt.figure(figsize=(8, 6))
    plt.plot(tempi, valori_msd, 'b-', label="MSD (Tutti i dati)", alpha=0.5)
    plt.plot(tempi_fit, msd_fit, 'g-', label="MSD (Regime Diffusivo)", linewidth=2)
    y_fit_completo = slope * tempi + intercept
    plt.plot(tempi, y_fit_completo, 'r--', label=f"Fit lineare (R²={r_value**2:.4f})")
    plt.axvline(x=tempi[n_taglio], color='k', linestyle=':', label='Taglio regime balistico')  
    plt.xlabel("Tempo (s)")
    plt.ylabel(r"MSD ($\AA^2$)")
    plt.title("Calcolo del Coefficiente di Diffusione D")
    plt.legend()
    plt.grid(True)
    plt.show()






if __name__ == "__main__":
    main()
