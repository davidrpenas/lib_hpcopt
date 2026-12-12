# DO NOT CHANGE ANYTHING HERE!!! ##################################
# (unless you know *exactly* what you're doing...) 

#all objects
AOBJ = zygotic.o fly_io.o maternal.o integrate.o translate.o savestate.o fly_sa.o ../util/error.o ../util/ioTools.o solvers.o score.o # ../util/distributions.o ../util/random.o ../util/dSFMT.o ../util/dSFMT_str_state.o

#fly_sa objects
FOBJ = zygotic.o fly_io.o maternal.o integrate.o translate.o \
         ../util/error.o ../util/distributions.o ../util/random.o ../util/ioTools.o solvers.o score.o ../util/dSFMT.o ../util/dSFMT_str_state.o
# serial code
FSOBJ = fly_sa.o savestate.o # moves.o ../util/lsa.o
# parallel code
# FPOBJ = moves-mpi.o fly_sa-mpi.o ../util/lsa-mpi.o savestate-mpi.o


#printscore objects
POBJ = zygotic.o fly_io.o maternal.o integrate.o translate.o \
       ../util/error.o ../util/distributions.o ../util/random.o ../util/ioTools.o solvers.o score.o printscore.o ../util/dSFMT.o ../util/dSFMT_str_state.o

#unfold objects
UOBJ = zygotic.o fly_io.o maternal.o integrate.o translate.o \
	 ../util/error.o ../util/distributions.o ../util/random.o ../util/ioTools.o solvers.o score.o unfold.o ../util/dSFMT.o ../util/dSFMT_str_state.o

#scramble objects
SOBJ = zygotic.o fly_io.o maternal.o integrate.o translate.o \
	 ../util/error.o ../util/distributions.o ../util/random.o ../util/ioTools.o solvers.o score.o scramble.o ../util/dSFMT.o ../util/dSFMT_str_state.o

SOURCES = `ls *.c`

#Below here are the rules for building things

all: $(FLYEXECS)

# special cases: dependencies and flags for individual .c files

fly_sa.o: fly_sa.c
	$(CC) -c $(CFLAGS) $(VFLAGS) fly_sa.c

printscore.o: printscore.c
	$(CC) -c $(CFLAGS) $(VFLAGS) printscore.c

scramble.o: scramble.c
	$(CC) -c $(CFLAGS) $(VFLAGS) scramble.c

unfold.o: unfold.c
	$(CC) -c $(CFLAGS) $(VFLAGS) unfold.c

zygotic.o: zygotic.c
	$(CC) -c $(CFLAGS) zygotic.c

objects: $(AOBJ)	


# parallel stuff

#fly_sa-mpi.o: fly_sa.c
#	$(MPICC) -c -o fly_sa-mpi.o $(MPIFLAGS) $(CFLAGS) $(VFLAGS) fly_sa.c

#lsa-mpi.o: ../util/lsa.c
#	$(MPICC) -c -o ../util/lsa-mpi.o $(MPIFLAGS) $(CFLAGS) ../util/lsa.c

#moves-mpi.o: moves.c 
#	$(MPICC) -c -o moves-mpi.o $(MPIFLAGS) $(CFLAGS) moves.c

#savestate-mpi.o: savestate.c
#	$(MPICC) -c -o savestate-mpi.o $(MPIFLAGS) $(CFLAGS) savestate.c

# executable targets: serial ...

fly_sa: $(FOBJ) $(FSOBJ)
	$(CC) -o fly_sa $(CFLAGS) $(LDFLAGS) $(FOBJ) $(FSOBJ) $(FLIBS) 

printscore: $(POBJ)
	$(CC) -o printscore $(CFLAGS) $(LDFLAGS) $(POBJ) $(LIBS) 

unfold: $(UOBJ)
	$(CC) -o unfold $(CFLAGS) $(LDFLAGS) $(UOBJ) $(LIBS) 

scramble: $(SOBJ)
	$(CC) -o scramble $(CFLAGS) $(LDFLAGS) $(SOBJ) $(LIBS) 

# ... and parallel

#fly_sa.mpi: $(FOBJ) $(FPOBJ)
#	$(MPICC) -o fly_sa.mpi $(CFLAGS) $(LDFLAGS) $(FOBJ) $(FPOBJ) $(FLIBS)

# ... and here are the cleanup and make deps rules

clean:
	rm -f *.o core*

Makefile: ${FRC}
	rm -f $@
	cp basic.mk $@
	echo "#Automatically generated dependencies list#" >> $@
	${CC} $(INCLUDES) -M ${SOURCES} >> $@
	chmod -w $@

#Automatically generated dependencies list#
fly_io.o: fly_io.c ../util/mathLib.h fly_io.h ../util/error.h ../util/global.h maternal.h
fly_sa.o: fly_sa.c integrate.h ../lib64/gsl-1.14/include/gsl/gsl_errno.h ../lib64/gsl-1.14/include/gsl/gsl_types.h ../lib64/gsl-1.14/include/gsl/gsl_spline.h ../lib64/gsl-1.14/include/gsl/gsl_interp.h ../lib64/gsl-1.14/include/gsl/gsl_inline.h ../util/error.h ../util/global.h solvers.h ../lib64/sundials-2.5.0/include/cvode/cvode.h ../lib64/sundials-2.5.0/include/sundials/sundials_nvector.h ../lib64/sundials-2.5.0/include/sundials/sundials_types.h ../lib64/sundials-2.5.0/include/sundials/sundials_config.h ../lib64/sundials-2.5.0/include/cvode/cvode_band.h ../lib64/sundials-2.5.0/include/cvode/cvode_direct.h ../lib64/sundials-2.5.0/include/sundials/sundials_direct.h ../lib64/sundials-2.5.0/include/sundials/sundials_band.h ../lib64/sundials-2.5.0/include/cvode/cvode_spgmr.h ../lib64/sundials-2.5.0/include/cvode/cvode_spils.h ../lib64/sundials-2.5.0/include/sundials/sundials_iterative.h ../lib64/sundials-2.5.0/include/sundials/sundials_spgmr.h ../lib64/sundials-2.5.0/include/nvector/nvector_serial.h ../lib64/sundials-2.5.0/include/sundials/sundials_dense.h ../lib64/sundials-2.5.0/include/sundials/sundials_math.h maternal.h zygotic.h score.h fly_io.h ../util/ioTools.h ../util/sa.h fly_sa.h
integrate.o: integrate.c ../lib64/gsl-1.14/include/gsl/gsl_errno.h ../lib64/gsl-1.14/include/gsl/gsl_types.h ../lib64/gsl-1.14/include/gsl/gsl_spline.h ../lib64/gsl-1.14/include/gsl/gsl_interp.h ../lib64/gsl-1.14/include/gsl/gsl_inline.h integrate.h ../util/error.h ../util/global.h solvers.h ../lib64/sundials-2.5.0/include/cvode/cvode.h ../lib64/sundials-2.5.0/include/sundials/sundials_nvector.h ../lib64/sundials-2.5.0/include/sundials/sundials_types.h ../lib64/sundials-2.5.0/include/sundials/sundials_config.h ../lib64/sundials-2.5.0/include/cvode/cvode_band.h ../lib64/sundials-2.5.0/include/cvode/cvode_direct.h ../lib64/sundials-2.5.0/include/sundials/sundials_direct.h ../lib64/sundials-2.5.0/include/sundials/sundials_band.h ../lib64/sundials-2.5.0/include/cvode/cvode_spgmr.h ../lib64/sundials-2.5.0/include/cvode/cvode_spils.h ../lib64/sundials-2.5.0/include/sundials/sundials_iterative.h ../lib64/sundials-2.5.0/include/sundials/sundials_spgmr.h ../lib64/sundials-2.5.0/include/nvector/nvector_serial.h ../lib64/sundials-2.5.0/include/sundials/sundials_dense.h ../lib64/sundials-2.5.0/include/sundials/sundials_math.h maternal.h zygotic.h score.h fly_io.h ../util/ioTools.h
maternal.o: maternal.c maternal.h integrate.h ../lib64/gsl-1.14/include/gsl/gsl_errno.h ../lib64/gsl-1.14/include/gsl/gsl_types.h ../lib64/gsl-1.14/include/gsl/gsl_spline.h ../lib64/gsl-1.14/include/gsl/gsl_interp.h ../lib64/gsl-1.14/include/gsl/gsl_inline.h ../util/error.h ../util/global.h solvers.h ../lib64/sundials-2.5.0/include/cvode/cvode.h ../lib64/sundials-2.5.0/include/sundials/sundials_nvector.h ../lib64/sundials-2.5.0/include/sundials/sundials_types.h ../lib64/sundials-2.5.0/include/sundials/sundials_config.h ../lib64/sundials-2.5.0/include/cvode/cvode_band.h ../lib64/sundials-2.5.0/include/cvode/cvode_direct.h ../lib64/sundials-2.5.0/include/sundials/sundials_direct.h ../lib64/sundials-2.5.0/include/sundials/sundials_band.h ../lib64/sundials-2.5.0/include/cvode/cvode_spgmr.h ../lib64/sundials-2.5.0/include/cvode/cvode_spils.h ../lib64/sundials-2.5.0/include/sundials/sundials_iterative.h ../lib64/sundials-2.5.0/include/sundials/sundials_spgmr.h ../lib64/sundials-2.5.0/include/nvector/nvector_serial.h ../lib64/sundials-2.5.0/include/sundials/sundials_dense.h ../lib64/sundials-2.5.0/include/sundials/sundials_math.h zygotic.h score.h fly_io.h ../util/ioTools.h
printscore.o: printscore.c integrate.h ../lib64/gsl-1.14/include/gsl/gsl_errno.h ../lib64/gsl-1.14/include/gsl/gsl_types.h ../lib64/gsl-1.14/include/gsl/gsl_spline.h ../lib64/gsl-1.14/include/gsl/gsl_interp.h ../lib64/gsl-1.14/include/gsl/gsl_inline.h ../util/error.h ../util/global.h solvers.h ../lib64/sundials-2.5.0/include/cvode/cvode.h ../lib64/sundials-2.5.0/include/sundials/sundials_nvector.h ../lib64/sundials-2.5.0/include/sundials/sundials_types.h ../lib64/sundials-2.5.0/include/sundials/sundials_config.h ../lib64/sundials-2.5.0/include/cvode/cvode_band.h ../lib64/sundials-2.5.0/include/cvode/cvode_direct.h ../lib64/sundials-2.5.0/include/sundials/sundials_direct.h ../lib64/sundials-2.5.0/include/sundials/sundials_band.h ../lib64/sundials-2.5.0/include/cvode/cvode_spgmr.h ../lib64/sundials-2.5.0/include/cvode/cvode_spils.h ../lib64/sundials-2.5.0/include/sundials/sundials_iterative.h ../lib64/sundials-2.5.0/include/sundials/sundials_spgmr.h ../lib64/sundials-2.5.0/include/nvector/nvector_serial.h ../lib64/sundials-2.5.0/include/sundials/sundials_dense.h ../lib64/sundials-2.5.0/include/sundials/sundials_math.h maternal.h zygotic.h score.h fly_io.h ../util/ioTools.h
savestate.o: savestate.c ../util/random.h fly_io.h ../util/error.h ../util/global.h maternal.h
score.o: score.c score.h maternal.h fly_io.h ../util/error.h ../util/global.h integrate.h ../lib64/gsl-1.14/include/gsl/gsl_errno.h ../lib64/gsl-1.14/include/gsl/gsl_types.h ../lib64/gsl-1.14/include/gsl/gsl_spline.h ../lib64/gsl-1.14/include/gsl/gsl_interp.h ../lib64/gsl-1.14/include/gsl/gsl_inline.h solvers.h ../lib64/sundials-2.5.0/include/cvode/cvode.h ../lib64/sundials-2.5.0/include/sundials/sundials_nvector.h ../lib64/sundials-2.5.0/include/sundials/sundials_types.h ../lib64/sundials-2.5.0/include/sundials/sundials_config.h ../lib64/sundials-2.5.0/include/cvode/cvode_band.h ../lib64/sundials-2.5.0/include/cvode/cvode_direct.h ../lib64/sundials-2.5.0/include/sundials/sundials_direct.h ../lib64/sundials-2.5.0/include/sundials/sundials_band.h ../lib64/sundials-2.5.0/include/cvode/cvode_spgmr.h ../lib64/sundials-2.5.0/include/cvode/cvode_spils.h ../lib64/sundials-2.5.0/include/sundials/sundials_iterative.h ../lib64/sundials-2.5.0/include/sundials/sundials_spgmr.h ../lib64/sundials-2.5.0/include/nvector/nvector_serial.h ../lib64/sundials-2.5.0/include/sundials/sundials_dense.h ../lib64/sundials-2.5.0/include/sundials/sundials_math.h zygotic.h ../util/ioTools.h
scramble.o: scramble.c maternal.h score.h fly_io.h ../util/error.h ../util/global.h integrate.h ../lib64/gsl-1.14/include/gsl/gsl_errno.h ../lib64/gsl-1.14/include/gsl/gsl_types.h ../lib64/gsl-1.14/include/gsl/gsl_spline.h ../lib64/gsl-1.14/include/gsl/gsl_interp.h ../lib64/gsl-1.14/include/gsl/gsl_inline.h solvers.h ../lib64/sundials-2.5.0/include/cvode/cvode.h ../lib64/sundials-2.5.0/include/sundials/sundials_nvector.h ../lib64/sundials-2.5.0/include/sundials/sundials_types.h ../lib64/sundials-2.5.0/include/sundials/sundials_config.h ../lib64/sundials-2.5.0/include/cvode/cvode_band.h ../lib64/sundials-2.5.0/include/cvode/cvode_direct.h ../lib64/sundials-2.5.0/include/sundials/sundials_direct.h ../lib64/sundials-2.5.0/include/sundials/sundials_band.h ../lib64/sundials-2.5.0/include/cvode/cvode_spgmr.h ../lib64/sundials-2.5.0/include/cvode/cvode_spils.h ../lib64/sundials-2.5.0/include/sundials/sundials_iterative.h ../lib64/sundials-2.5.0/include/sundials/sundials_spgmr.h ../lib64/sundials-2.5.0/include/nvector/nvector_serial.h ../lib64/sundials-2.5.0/include/sundials/sundials_dense.h ../lib64/sundials-2.5.0/include/sundials/sundials_math.h zygotic.h ../util/ioTools.h ../util/../util/random.h
solvers.o: solvers.c solvers.h ../lib64/sundials-2.5.0/include/cvode/cvode.h ../lib64/sundials-2.5.0/include/sundials/sundials_nvector.h ../lib64/sundials-2.5.0/include/sundials/sundials_types.h ../lib64/sundials-2.5.0/include/sundials/sundials_config.h ../lib64/sundials-2.5.0/include/cvode/cvode_band.h ../lib64/sundials-2.5.0/include/cvode/cvode_direct.h ../lib64/sundials-2.5.0/include/sundials/sundials_direct.h ../lib64/sundials-2.5.0/include/sundials/sundials_band.h ../lib64/sundials-2.5.0/include/cvode/cvode_spgmr.h ../lib64/sundials-2.5.0/include/cvode/cvode_spils.h ../lib64/sundials-2.5.0/include/sundials/sundials_iterative.h ../lib64/sundials-2.5.0/include/sundials/sundials_spgmr.h ../lib64/sundials-2.5.0/include/nvector/nvector_serial.h ../lib64/sundials-2.5.0/include/sundials/sundials_dense.h ../lib64/sundials-2.5.0/include/sundials/sundials_math.h maternal.h zygotic.h integrate.h ../lib64/gsl-1.14/include/gsl/gsl_errno.h ../lib64/gsl-1.14/include/gsl/gsl_types.h ../lib64/gsl-1.14/include/gsl/gsl_spline.h ../lib64/gsl-1.14/include/gsl/gsl_interp.h ../lib64/gsl-1.14/include/gsl/gsl_inline.h ../util/error.h ../util/global.h score.h fly_io.h ../util/ioTools.h
translate.o: translate.c translate.h ../util/error.h ../util/global.h maternal.h score.h zygotic.h ../util/ioTools.h fly_io.h
unfold.o: unfold.c integrate.h ../lib64/gsl-1.14/include/gsl/gsl_errno.h ../lib64/gsl-1.14/include/gsl/gsl_types.h ../lib64/gsl-1.14/include/gsl/gsl_spline.h ../lib64/gsl-1.14/include/gsl/gsl_interp.h ../lib64/gsl-1.14/include/gsl/gsl_inline.h ../util/error.h ../util/global.h solvers.h ../lib64/sundials-2.5.0/include/cvode/cvode.h ../lib64/sundials-2.5.0/include/sundials/sundials_nvector.h ../lib64/sundials-2.5.0/include/sundials/sundials_types.h ../lib64/sundials-2.5.0/include/sundials/sundials_config.h ../lib64/sundials-2.5.0/include/cvode/cvode_band.h ../lib64/sundials-2.5.0/include/cvode/cvode_direct.h ../lib64/sundials-2.5.0/include/sundials/sundials_direct.h ../lib64/sundials-2.5.0/include/sundials/sundials_band.h ../lib64/sundials-2.5.0/include/cvode/cvode_spgmr.h ../lib64/sundials-2.5.0/include/cvode/cvode_spils.h ../lib64/sundials-2.5.0/include/sundials/sundials_iterative.h ../lib64/sundials-2.5.0/include/sundials/sundials_spgmr.h ../lib64/sundials-2.5.0/include/nvector/nvector_serial.h ../lib64/sundials-2.5.0/include/sundials/sundials_dense.h ../lib64/sundials-2.5.0/include/sundials/sundials_math.h maternal.h zygotic.h score.h fly_io.h ../util/ioTools.h
zygotic.o: zygotic.c maternal.h solvers.h ../lib64/sundials-2.5.0/include/cvode/cvode.h ../lib64/sundials-2.5.0/include/sundials/sundials_nvector.h ../lib64/sundials-2.5.0/include/sundials/sundials_types.h ../lib64/sundials-2.5.0/include/sundials/sundials_config.h ../lib64/sundials-2.5.0/include/cvode/cvode_band.h ../lib64/sundials-2.5.0/include/cvode/cvode_direct.h ../lib64/sundials-2.5.0/include/sundials/sundials_direct.h ../lib64/sundials-2.5.0/include/sundials/sundials_band.h ../lib64/sundials-2.5.0/include/cvode/cvode_spgmr.h ../lib64/sundials-2.5.0/include/cvode/cvode_spils.h ../lib64/sundials-2.5.0/include/sundials/sundials_iterative.h ../lib64/sundials-2.5.0/include/sundials/sundials_spgmr.h ../lib64/sundials-2.5.0/include/nvector/nvector_serial.h ../lib64/sundials-2.5.0/include/sundials/sundials_dense.h ../lib64/sundials-2.5.0/include/sundials/sundials_math.h integrate.h ../lib64/gsl-1.14/include/gsl/gsl_errno.h ../lib64/gsl-1.14/include/gsl/gsl_types.h ../lib64/gsl-1.14/include/gsl/gsl_spline.h ../lib64/gsl-1.14/include/gsl/gsl_interp.h ../lib64/gsl-1.14/include/gsl/gsl_inline.h ../util/error.h ../util/global.h zygotic.h score.h fly_io.h ../util/ioTools.h
