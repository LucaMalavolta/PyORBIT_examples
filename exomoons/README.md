# Simulazioni P27d per PyORBIT

I dati provengono dai pickle completi in
`~/CODE/RM_REVOLUTIONS/paper_update_P27d/notebooks/results_paper`.
I parametri di iniezione, la cadenza e le incertezze provengono da
`RMR_paper_numbers_figures.ipynb`.

Le cartelle `Jupiter_Earth` e `Kepler1708` contengono 24 casi ciascuna.
Il suffisso `moon` o `nomoon` identifica la simulazione in ingresso.
`onbaryTrue` pone il baricentro sull'orbita kepleriana e `onbaryFalse`
pone il pianeta su quell'orbita. I valori nei nomi `vsini` e `macro`
sono espressi in decimi di km/s. Le due serie RV Giove–Terra salvate
separatamente nei notebook coincidono con le corrispondenti serie complete.

## Dataset

Ogni caso conserva le 288 esposizioni da 900 s. I tempi sono espressi
in giorni rispetto al centro del transito simulato, con `reference_time: 0.0`.
Le incertezze servono a pesare le serie sintetiche, che conservano i valori
della simulazione senza estrazioni casuali di rumore.

| File | Osservabile | Incertezza per dato |
| --- | --- | --- |
| `rv.dat` | RV Rossiter–McLaughlin in m/s | 0,35 m/s |
| `photometry.dat` | Flusso relativo, calcolato come uno meno il continuo occultato | 32 ppm |
| `ccf.pkl` | CCF osservata normalizzata al continuo, con CCF master fuori transito | 0,00009 in flusso relativo |

Il pickle usa i campi dell'esempio `rossiter_mclaughlin/prepare_dataset`
per il Full Model. La griglia CCF va da −20 a +20 km/s. Conserva un campione
ogni quattro della griglia originale, con passo 0,5 km/s. Il modello RV
usa il passo originale di 0,125 km/s. I flag di offset, jitter e subset
sono disabilitati.

## Fit

Ogni caso ha due coppie di YAML. `rv_photometry_*.yaml` usa le RV e il
flusso, mentre `ccf_*.yaml` usa i profili spettrali. I suffissi
`_planet` e `_planet_moon` selezionano l'ipotesi di fit sulla stessa
simulazione in ingresso. Usa i profili e le RV in fit distinti, perché
le RV sono estratte dai profili della stessa simulazione.

I YAML lasciano liberi il tempo di congiunzione e il raggio del pianeta.
Nell'ipotesi con esoluna lasciano liberi anche il tempo di congiunzione
e il raggio della luna. Entrambi i raggi sono espressi in raggi stellari.
I periodi, le masse, la geometria orbitale, i parametri stellari e quelli
della linea sono fissati ai valori di iniezione. Questi limiti e valori
iniziali sono per il recupero dei parametri attorno all'iniezione.
Le impostazioni emcee danno un punto di partenza per il campionamento.

Dalla directory `exomoons`, con il checkout WSL di PyORBIT sul percorso Python:

```bash
source ~/CODE/others/miniconda3/etc/profile.d/conda.sh
conda activate pyorbit
cd ~/CODE/PyORBIT_examples/exomoons
export PYTHONPATH="$HOME/CODE/PyORBIT${PYTHONPATH:+:$PYTHONPATH}"
pyorbit_run emcee Jupiter_Earth/vsini20_macro40_onbaryTrue_moon/rv_photometry_planet_moon.yaml
```

Per rigenerare i file dagli stessi risultati salvati:

```bash
python prepare_datasets.py
```
