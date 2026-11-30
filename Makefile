# Compila la dispensa: prima le figure (R), poi il PDF (LaTeX).
all: dispensa.pdf

figure/.fatto: R/figure.R R/comune.R
	Rscript R/figure.R
	touch figure/.fatto

dispensa.pdf: dispensa.tex capitoli/*.tex figure/.fatto
	latexmk -pdf -interaction=nonstopmode -halt-on-error dispensa.tex

pulisci:
	latexmk -c dispensa.tex

.PHONY: all pulisci

# Esegue gli esempi Octave e aggiorna octave/output/
octave:
	cd octave && octave --no-gui --quiet --eval "esegui_tutti"

.PHONY: octave
