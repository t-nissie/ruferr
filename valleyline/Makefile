#-*-Makefile-*-
##
all: README.html

%.html: %.ulmul
	ulmul2html5 -s style.css -n 'Takeshi Nishimatsu' $< > $@

bto.dat:
	./bto.sh

clean:
	rm *.log bto*.py *dat
