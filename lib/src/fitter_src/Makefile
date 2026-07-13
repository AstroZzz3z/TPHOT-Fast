include ../Macrodefs.linux #$(OSTYPE)
DEST  = ../../
ifeq ($(OSTYPE),solaris)
	LIBS = -lcfitsio -lm -lsocket -lnsl
else
	LIBS = -lcfitsio -lm  
endif

# Used to also require -lsocket -lnsl , but these don't seem to be
# needed on Linux    
ALL   = box.o fits.o funcs_math.o funcs_walk.o fitter.o \
	nrutil.o par.o structs_gnode.o structs_grid.o structs_list.o 

STDH  = define.h
STDO  = 

tphot: $(ALL)
	$(CXX) $(ALL) -o tphot_fitter $(LIBDIR) $(LIBS)
	$(CP) tphot_fitter $(DEST)

clean:
	$(RM) $(ALL) $(MKTALL) tphot_fitter *.o

box.o:  $(STDH) $(STDO) box.cc box.h
	$(CXX) $(COPTS) -c box.cc

fits.o: $(STDH) $(STDO) fits.cc fits.h box.h 
	$(CXX) $(COPTS) -c fits.cc

funcs_walk.o: $(STDH) $(STDO) funcs_walk.cc par.h fits.h structs.h funcs.h 
	$(CXX) $(COPTS) -c funcs_walk.cc

funcs_math.o: $(STDH) $(STDO) funcs_math.cc fits.h structs.h funcs.h
	$(CXX) $(COPTS) -c funcs_math.cc

fitter.o: $(STDH) $(STDO) fitter.cc fits.h structs.h funcs.h
	$(CXX) $(COPTS) -c fitter.cc

nrutil.o: $(STDH) $(STDO) nrutil.cc
	$(CXX) $(COPTS) -c nrutil.cc

par.o: $(STDH) $(STDO) par.h par.cc
	$(CXX) $(COPTS) -c par.cc

structs_gnode.o: $(STDH) $(STDO) structs_gnode.cc fits.h structs.h box.h
	$(CXX) $(COPTS) -c structs_gnode.cc

structs_grid.o: $(STDH) $(STDO) structs_grid.cc fits.h structs.h
	$(CXX) $(COPTS) -c structs_grid.cc

structs_list.o: $(STDH) $(STDO) structs_list.cc fits.h structs.h
	$(CXX) $(COPTS) -c structs_list.cc
