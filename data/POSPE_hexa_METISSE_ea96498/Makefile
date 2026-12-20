SHELL = /bin/bash

CC = gcc
CFLAGS = 		
ALL_CFLAGS = -Wall -Wno-unused -O $(CFLAGS) 
# ALL_CFLAGS = -Wall -Wno-unused -O3 -ffast-math -march=native $(CFLAGS)#Cheyanne changed; old was above

# OBJS =  HTI.o octupole.o bsstep.o mmid.o nrutil.o odeint.o pzextr.o rkck.o rkqs.o 
OBJS =  HTI.printRestart.o octupole.o bsstep.o mmid.o nrutil.o odeint.o pzextr.o rkck.o rkqs.o StellarEvolution.o dfridr.o ran1.o ran2.o kepler.o kicks.o
LIBS = -lm
EXE = octupole

# pattern rule to compile object files from C files
# might not work with make programs other than GNU make
%.o : %.c Makefile nrutil.h HTI.h
	$(CC) $(ALL_CFLAGS) -c $< -o $@

all: $(EXE)

$(EXE): $(OBJS) Makefile
	$(CC) $(ALL_CFLAGS) $(OBJS) -o $(EXE) $(LIBS)

.PHONY : clean
clean:
	rm -f $(OBJS) $(EXE)
