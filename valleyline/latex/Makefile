#-*-Makefile-*-
##
all: TakeshiNishimatsuFerro2027.pdf

TakeshiNishimatsuFerro2027.pdf: TakeshiNishimatsuFerro2027.tex sphere.pdf
	pdflatex $<
	bibtex `basename $< .tex`
	pdflatex $<
	pdflatex $<
	pdflatex $<
	#/usr/bin/osascript -e 'tell application "Preview.app" to activate'\
        #                   -e 'tell application "Emacs.app"   to activate'

sphere.pdf: sphere.eps
	epstopdf sphere.eps

clean:
	rm -rf *.aux *.bbl *.blg TakeshiNishimatsuFerro2027.pdf *.log
