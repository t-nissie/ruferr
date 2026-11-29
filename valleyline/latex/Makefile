#-*-Makefile-*-
##
all: Nishimatsu_T.pdf

Nishimatsu_T.pdf: Nishimatsu_T.tex sphere.pdf normal.pdf 
	pdflatex $<
	bibtex `basename $< .tex`
	pdflatex $<
	pdflatex $<
	pdflatex $<
#/usr/bin/osascript -e 'tell application "Preview.app" to activate' -e 'tell application "Emacs.app"   to activate'

sphere.pdf: sphere.eps
	epstopdf sphere.eps

clean:
	rm -rf *.aux *.bbl *.blg Nishimatsu_T.pdf *.log
