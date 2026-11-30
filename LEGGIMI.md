# Dispensa di Matematica finanziaria

Riscrittura in LaTeX delle slide del prof. L. V. Ballestra (7 raccolte).

- `dispensa.pdf`: il risultato compilato (A4).
- `dispensa.tex`: file principale (preambolo e struttura).
- `capitoli/`: un file per capitolo, più frontespizio, premessa e appendici.
- `octave/`: codice Octave di tutti i metodi (funzioni ed esempi `es_*.m`),
  testato con GNU Octave 8.4 (serve il pacchetto `statistics`); `output/`
  contiene l'output degli esempi, incluso nell'appendice B. Per rieseguirli:
  `make octave`.
- `R/`: script che generano figure e tabelle numeriche in `figure/`
  (`comune.R`: stile, formula di Black-Scholes, differenze finite;
  `figure.R`: tutte le figure, capitolo per capitolo).

Per ricompilare tutto: `make` (richiede R con ggplot2 e una
distribuzione TeX Live con latexmk). Solo il PDF: `latexmk -pdf dispensa.tex`.
