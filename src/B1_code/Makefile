.SUFFIXES: .o .f .F

.F.o:
	$(CPP) $(CPPFLAGS) -P $*.F > $*.f
	$(CFT) -c $(FFLAGS) $*.f

.f.o:
	$(CFT) -c $(FFLAGS) $<

.F.f:
	$(CPP) $(CPPFLAGS) -P $*.F > $*.f

.F:
	$(CFT) -o $@ $(FFLAGS) $<

.f:
	$(CFT) -o $@ $(FFLAGS) $<

          RM = /bin/rm
         CPP = /usr/bin/cpp
    CPPFLAGS = -traditional
        CFT = gfortran -ffree-form -w -fdefault-real-8 -O3  -mcmodel=medium -I/usr/include -lfftw3 -lfftw3_threads -fopenmp
#        LIBS = -lpthread -lm -ldl -lfftw3 -lfftw3_threads
        LIBS = -lfftw3_omp -lfftw3 -lm 

RBIN = ns3d

SRCS =	dcopy.f				\
	defk.F				\
	divergence.F			\
	eulero.F			\
	fft.F				\
	force_velocity.F     		\
	ifft.F				\
	initial.F			\
	initfftw.F			\
	leapfo.F			\
	navisto.F			\
	nonlidns.F			\
	precal.F			\
	project.F			\
	rando.F				\
	rdmfld.F			\
	rotv.F				\
	runge.F				\
	statistics.F			\
	trunck.F			\
	vecpro.F			\
	zerkam.F
#	write_field.F			\
#	write_stat.F			

OBJS=$(SRCS:.F=.o)

$(RBIN): ${OBJS}
		${CFT} ${FFLAGS} -o $(RBIN) ${OBJS} ${LIBS}

clean:
		$(RM) -f *.o
		$(RM) ns3d


