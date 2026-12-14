# Fisica Computazionale

Programmi di base di fisica computazionale, scritti in Python. I programmi sono divisi per argomenti, ed è indicato l'algoritmo predominante per ogni simulazione. Argomenti trattati finora: metodi numerici per equazioni differenziali, elettrostatica, meccanica quantistica, processi stocastici e dinamica molecolare.

> _Introduzione da completare._

## Progetti

| Cartella | Progetto | Metodo numerico |
|---|---|---|
| [01_ODE_e_derivate](01_ODE_e_derivate/) | [Studio delle derivate numeriche](01_ODE_e_derivate/studio_derivate.py) | Differenze finite di ordine 1, 2 e 4 |
| | [Moto del proiettile con attrito](01_ODE_e_derivate/moto_proiettile.py) | Eulero esplicito, Runge-Kutta 4 |
| | [Equazioni stiff](01_ODE_e_derivate/stiff.py) | Eulero esplicito e implicito |
| [02_elettrostatica](02_elettrostatica/) | [Condensatore con dielettrico](02_elettrostatica/condensatore_dielettrico.py) | Equazione di Poisson, metodo di Jacobi |
| [03_meccanica_quantistica](03_meccanica_quantistica/) | [Schrödinger stazionaria](03_meccanica_quantistica/schrodinger_stazionaria.py) | Diagonalizzazione di matrice tridiagonale |
| | [Schrödinger dipendente dal tempo](03_meccanica_quantistica/schrodinger_dipendente_tempo.py) | Crank-Nicolson |
| [04_processi_stocastici](04_processi_stocastici/) | [Random walk](04_processi_stocastici/random_walk.py) | Self-avoiding walk su reticolo cubico |
| | [Dinamica di Langevin](04_processi_stocastici/langevin.py) | Modello di Rouse, Eulero-Maruyama |
| [05_dinamica_molecolare](05_dinamica_molecolare/) | [Coefficiente di diffusione dell'argon](05_dinamica_molecolare/coeff_diffusione.py) | MSD e relazione di Einstein |

## Come eseguire

Serve Python 3.10 o successivo.

```bash
git clone <url-della-repository>
cd fisica-computazionale
python -m venv .venv
source .venv/bin/activate        # su Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

Ogni script si avvia dalla propria cartella o dalla radice, per esempio:

```bash
python 03_meccanica_quantistica/schrodinger_stazionaria.py
```

Alcuni script (`studio_derivate.py`, `stiff.py`) chiedono i parametri da tastiera all'avvio.

## Riferimenti

Vedi [docs/riferimenti.md](docs/riferimenti.md).
