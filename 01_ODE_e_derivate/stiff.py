import numpy as np
import matplotlib.pyplot as plt#importiamo il modulo pyplot di matplotlib


def forza(x,y):
    f=-100*(y-np.cos(x))-np.sin(x)
    
    return f



def eulero_esplicito(x,y,f,dt):
    y1=y+f(x,y)*dt 
    return y1


def eulero_implicito(x,y,f,dt):
    eps=1e-8#soglia
    frac=0.1#frazione di aggiornamento
    yt=y
    conv= False
    while(not conv):
        y1=y+f(x+dt,yt)*dt
        err=np.sqrt(np.dot(yt-y1,yt-y1))
        print(err,yt,y1)
        if(err< eps):
            conv=True
        yt=frac*y1+(1-frac)*yt
    return y1


def propagate(n, x0, y0, metodo,forza,dt):
    y1=y0
    for i in range(n):
        y2=metodo(x0, y1,forza, dt)
        y1=y2
    return y1


funzioni = {
    "EE": eulero_esplicito,
    "EI": eulero_implicito,
}


def main():
 
    h=float(input('Dammi step h: '))
    n=int(input('Dammi il numero di passi: '))
    y0=float(input('Dammi la condzione iniziale y(0): '))
    metodo=input('EE Eulero esplicito, EI Eulero implicito: ')
    x=np.zeros((n+1))
    y=np.zeros((n+1))
    x[0]=0.0
    y[0]=y0
    for i in range(n):
        y[i+1]=propagate(1,x[i],y[i],funzioni[metodo],forza,h)
        x[i+1]=x[i]+h

    
    fig, ax = plt.subplots()#definiamo un grafico

    plt.rcParams.update({'font.size': 14})#cambiamo il font
    #ax.set_xlim(0,x_max)#definiamo gli intervalli

    plt.plot(x,y,  ls='-', label="O(h)")#grafico
   

    ax.legend()
    ax.set_xlabel("X")
    ax.set_ylabel("Y")
    plt.show(block=True)





if __name__ == "__main__":
    main()