# Analisi Numerica e Sistemi Lineari in C++

Una suite di esercitazioni sviluppate in C++ per il corso di Algebra Lineare e Analisi Numerica. Il progetto esplora in modo empirico e analitico i limiti dell'aritmetica floating-point (IEEE 754) e la stabilità degli algoritmi risolutivi per i sistemi lineari.

Il repository include le implementazioni sorgente degli algoritmi, le esecuzioni dei test parametrizzati e le relazioni tecniche che documentano e commentano i risultati ottenuti.

## Moduli del Progetto

Il progetto è diviso in due macro-aree:

### 1. Calcolo Numerico ed Errori di Arrotondamento (`Esercitazione.cpp`)
Un'analisi pratica della propagazione degli errori macchina:
* **Catastrofi di Cancellazione e Associatività:** Dimostrazione di come l'ordine delle operazioni `(a+b)+c` contro `a+(b+c)` generi risultati completamente diversi a causa dell'arrotondamento in doppia precisione su ordini di grandezza estremi.
* **Sviluppo di Taylor e Metodo di Horner:** Approssimazione polinomiale di `exp(x)`. Valutazione dell'errore relativo al variare del numero di termini (N) e gestione ottimizzata del reciproco per esponenti negativi per prevenire la perdita di cifre significative.
* **Epsilon di Macchina:** Calcolo empirico a runtime della precisione di macchina per i tipi `float` e `double`.

### 2. Risoluzione di Sistemi Lineari (`EsercitazioneSistemi.cpp`)
Implementazione e stress-test di algoritmi per la risoluzione di sistemi `Ax = b`:
* **Eliminazione di Gauss con Pivoting Parziale:** Algoritmo sviluppato da zero per minimizzare l'amplificazione degli errori durante la risoluzione.
* **Analisi del Condizionamento:** Test condotti su matrici strutturate per misurare l'affidabilità delle soluzioni:
    * *Matrice di Pascal (10x10):* Utilizzata per dimostrare il crollo numerico in scenari di forte mal condizionamento.
    * *Matrici Tridiagonali (Diagonale Dominante):* Sfruttate per testare scenari ad alta stabilità strutturale.
* **Analisi delle Perturbazioni:** Iniezione di un rumore controllato (perturbazione dell'1%) nel termine noto per misurare empiricamente l'esplosione dell'errore (calcolato tramite norma infinito) in relazione al condizionamento della matrice.

## Autore
* **Andrea Peri** (Matricola: 5415544)
