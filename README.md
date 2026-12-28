# Identificazione parametrica della meccanica respiratoria

Identificazione parametrica del modello RLC della meccanica respiratoria con fminsearch e Gauss-Newton (MATLAB).

**Autore:** Luca Fiorini  
**Corso:** Modellazione e Simulazione di Sistemi Fisiologici (MSSF), A.A. 2025/2026, Ingegneria Medica, Università di Roma Tor Vergata

## Obiettivo

Stimare i parametri del modello RLC della meccanica respiratoria da una risposta al gradino simulata e rumorosa, mostrando perché R, L e C non sono identificabili singolarmente mentre i prodotti LC e RC lo sono.

## Risultati principali

- Con tre parametri il problema è mal posto: rapporto tra i valori singolari della sensibilità 3.2e6 e stime diverse a seconda del punto di avvio.
- Con i due parametri LC e RC il rapporto scende a 3.0 e gli errori sono 0.44 % e 0.56 %.
- Gauss-Newton converge in 8 iterazioni agli stessi valori di fminsearch.

![fminsearch con due parametri](figures/fmin_fit_due_parametri.png)

![Convergenza di Gauss-Newton](figures/gn_convergenza_parametri.png)

La descrizione completa è nella [relazione](docs/relazione.pdf).

## Come eseguire il codice

**Requisiti:** MATLAB, Control System Toolbox.

Da MATLAB, partendo dalla cartella del repository:

```matlab
cd src
par_sys_id_fminsearch
par_sys_id_gauss_newton
```

Le figure vengono salvate in `src/figs/`.

I due script sono indipendenti.

## Struttura

| Percorso | Contenuto |
|---|---|
| `src/par_sys_id_fminsearch.m` | identificazione con fminsearch, tre e due parametri |
| `src/par_sys_id_gauss_newton.m` | identificazione con Gauss-Newton |
| `src/rlc_fun.m` | modello RLC a tre parametri |
| `src/rlc_fun_two_param.m` | modello RLC a due parametri (LC, RC) |
| `src/jacobian_fun.m` | Jacobiana per differenze finite |
| `src/obj_fun_rlc.m` | funzione obiettivo ai minimi quadrati |
| `figures/` | figure prodotte dal codice |
| `results/` | output dell'esecuzione |
| `docs/relazione.pdf` | relazione |

## Materiale del corso e di terzi

Non tutto il contenuto è opera dell'autore del repository:

- `rlc_fun.m`: codice fornito nel corso (prof.ssa F. Caselli, corso MSSF), con commenti aggiunti.
- `par_sys_id_gauss_newton.m`: codice fornito nel corso (prof.ssa F. Caselli, corso MSSF), con commenti, seme casuale fisso, analisi finale e salvataggio delle figure aggiunti.
- `par_sys_id_fminsearch.m` e `obj_fun_rlc.m`: sviluppati a partire dai codici di lezione.

## Riferimenti

- M. C. K. Khoo, *Physiological Control Systems*, Wiley-IEEE Press

## Licenza

Il codice dell'autore è distribuito con licenza [MIT](LICENSE). La licenza non si applica al materiale del corso e di terzi indicato sopra, che resta dei rispettivi autori.
