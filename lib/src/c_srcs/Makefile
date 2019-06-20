include ../Macrodefs.linux
DEST = ../../
LIBS = -lcfitsio -lm -lfftw3  

all: 
	gcc -o tphot_cutout cutout.c util.c $(LIBDIR) $(LIBS) $(COPTS)
	gcc -o tphot_convolve convolve.c util.c nrutil.c $(LIBDIR) $(LIBS) $(COPTS)
	gcc -o tphot_dance dance.c util.c nrutil.c $(LIBDIR) $(LIBS) $(COPTS)
	gcc -o tphot_psf psf.c util.c $(LIBDIR) $(LIBS) $(COPTS)
	gcc -o tphot_make_bkgd_templates bkgd.c util.c $(LIBDIR) $(LIBS) $(COPTS)

	$(CP) tphot_cutout tphot_convolve tphot_dance tphot_psf tphot_make_bkgd_templates $(DEST)

clean:
	$(RM) tphot_cutout tphot_convolve tphot_dance tphot_psf tphot_make_bkgd_templates
